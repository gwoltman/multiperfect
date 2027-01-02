#!/usr/bin/env python3
"""Weekly merge of newly found MPFNs into data/mpfn.db (scheduled task; see README.md).

Steps: pull; copy every verified new MPFN from all search logs into new!; add missing
sigma chains; merge into mpfn.db; refit heuristics; update goldens; run ctest; commit
and push ONLY if ctest passes.  On any failure the data/ and tests/ changes are reverted
and the reason is written to <runs>/campaign/events.log.

  weekly_merge.py [--no-push]
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from campaign_lib import CAMP, REPO, RUNS, log, prefix_key, sync_new_file, terms_from_db, verified  # noqa: E402

PY = sys.executable
BUILD = REPO / "build" / "Release"
DATA = REPO / "data"
MPFN_TRAILER = "Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>"


class Fail(Exception):
    pass


def run(cmd, cwd=REPO, ok=(0,), capture=True, timeout=None):
    r = subprocess.run([str(c) for c in cmd], cwd=cwd, capture_output=capture, text=True, timeout=timeout)
    if r.returncode not in ok:
        raise Fail(f"command failed ({r.returncode}): {' '.join(map(str, cmd))[:150]}\n{(r.stdout or '')[-600:]}\n{(r.stderr or '')[-600:]}")
    return r


def find_tool(name):
    for root in (r"C:\Program Files\Microsoft Visual Studio", r"C:\Program Files (x86)\Microsoft Visual Studio"):
        hits = list(Path(root).rglob(name)) if Path(root).exists() else []
        if hits:
            return hits[0]
    raise Fail(f"cannot find {name}")


def chains_has(text, q, e):
    return re.search(rf"^sigma\({q},{e}\) =", text, re.M) is not None


def add_chain(q, e):
    """Generate the chain block for q^e, verify it, insert it in sorted position in data/chains."""
    path = DATA / "chains"
    text = path.read_bytes().decode("ascii")
    if chains_has(text, q, e):
        return False
    block = run([PY, REPO / "tools" / "make_raw_chain.py", q, e]).stdout.replace("\r", "").rstrip("\n") + "\n"
    header = block.split("\n", 1)[0]
    m = re.match(r"sigma\((\d+),(\d+)\) = (.*)$", header)
    prod = 1
    for tok in m.group(3).split("."):
        b, _, x = tok.partition("^")
        prod *= int(b) ** int(x or 1)
    if prod != (q ** (e + 1) - 1) // (q - 1):
        raise Fail(f"generated chain for {q}^{e} has the wrong product")
    lines = text.split("\n")
    idx = None
    for i, l in enumerate(lines):
        mm = re.match(r"sigma\((\d+),(\d+)\) =", l)
        if mm and (int(mm.group(1)), int(mm.group(2))) > (q, e):
            idx = i
            break
    if idx is None:
        raise Fail(f"no insertion point for sigma({q},{e})")
    lines[idx:idx] = block.rstrip("\n").split("\n")
    path.write_bytes("\n".join(lines).encode("ascii"))
    log(f"added chain sigma({q},{e})")
    return True


def rebuild_chains168():
    d = CAMP / "cb"
    shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True)
    shutil.copy2(DATA / "chains", d / "chains")
    with open(d / "chains.tmp", "w") as f:
        subprocess.run([str(BUILD / "massage.exe")], cwd=d, stdout=f, check=True, timeout=1800)
    with open(d / "chains168.db", "w") as f:
        subprocess.run([str(BUILD / "massage1.exe")], cwd=d, stdout=f, check=True, timeout=1800)
    shutil.copy2(d / "chains168.db", DATA / "chains168.db")


def refit(chains_changed):
    for tag, exe, extra, out in (
            ("layout10", "mpfn10.exe", ["--search-primes", "3,5,7,11,13,19,17,23"], "heuristics_layout10.txt"),
            ("layout12", "mpfn.exe", [], "heuristics_layout12_wac43_s19w.txt")):
        d = CAMP / f"hfit_{tag}"
        d.mkdir(parents=True, exist_ok=True)
        shutil.copy2(DATA / "mpfn.srt", d / "mpfn.srt")
        shutil.copy2(DATA / "chains", d / "chains")
        if tag == "layout10":  # the 10-word build needs a layout file, else it refuses to run
            shutil.copy2(CAMP / "assets" / "layout.txt", d / "layout.txt")
            (d / "mpfn.ini").write_text("Layout=layout.txt\nSubstFile=subst19.db\n")
        (d / "chains.db").unlink(missing_ok=True)
        subprocess.run([str(BUILD / exe), "-C", "chains.db"], cwd=d, capture_output=True, timeout=1800)
        if not (d / "chains.db").exists():
            raise Fail(f"{exe} -C produced no chains.db")
        run([PY, REPO / "tools" / "heuristic_stats.py", "--chains", d / "chains.db", *extra,
             "--fit", DATA / out])
    run([PY, REPO / "tools" / "heuristic_stats.py", "--fit", DATA / "heuristics.txt"])


def merge(args):
    if run(["git", "status", "--porcelain", "data", "tests"]).stdout.strip():
        raise Fail("data/ or tests/ has uncommitted changes; not touching them")
    run(["git", "pull", "--ff-only", "-q"])
    logs = sorted(glob.glob(str(RUNS / "logs" / "*.log")) + glob.glob(str(RUNS / "d*" / "search.log")))
    added = sync_new_file(logs)
    if added:
        log(f"copied {len(added)} MPFN(s) into new!")
    r = run([PY, REPO / "tools" / "extract_found.py", "--new-only", *logs])
    cand, seen = [], set()
    for l in r.stdout.splitlines():
        if l.startswith(" 2."):
            l = l.strip()
            if l in seen:
                continue
            seen.add(l)
            ok, why = verified(terms_from_db(l))
            if ok:
                cand.append(l)
            else:
                log(f"merge: dropped candidate failing verification ({why}): {l[:60]}")
    m = re.search(r"Missing sigma chains for medium primes: (.*)", r.stderr)
    chains_changed = False
    if m:
        for q, e in re.findall(r"(\d+)\^(\d+) \(", m.group(1)):
            chains_changed |= add_chain(int(q), int(e))
    if not cand and not chains_changed:
        log("merge: nothing new to merge")
        return
    db = DATA / "mpfn.db"
    before = sum(1 for l in db.read_bytes().splitlines() if l.strip())
    if chains_changed:
        rebuild_chains168()
    if cand:
        with open(db, "ab") as f:
            for l in cand:
                f.write((" " + l + "\r\n").encode("ascii"))
        run([PY, REPO / "tools" / "sort_mpfn.py"])
    after = sum(1 for l in db.read_bytes().splitlines() if l.strip())
    refit(chains_changed)
    cm = find_tool("cmake.exe")
    run([cm, "--build", REPO / "build", "--config", "Release", "-j", "4"], timeout=3600)
    g = run([PY, REPO / "tests" / "golden.py", "--update"], ok=(0, 1), timeout=3600)
    out = g.stdout + g.stderr
    (CAMP / "golden_last.log").write_text(out)
    if re.search(r"Traceback|OSError", out) or out.count("UPDATED") < 15:
        raise Fail("golden update looks wrong (see golden_last.log)")
    ct = find_tool("ctest.exe")
    t = run([ct, "-C", "Release", "-j", "4", "--test-dir", REPO / "build"], ok=(0, 1), timeout=3600).stdout
    mt = re.search(r"(\d+)% tests passed, (\d+) tests failed out of (\d+)", t)
    if not mt or int(mt.group(2)) != 0 or int(mt.group(3)) < 23:
        raise Fail("ctest did not pass: " + (mt.group(0) if mt else t[-300:]))
    run(["git", "add", "data", "tests"])
    msg = (f"Add {after - before} new MPFNs ({before} -> {after})"
           f"{' and new sigma chains' if chains_changed else ''}; refit heuristics, update goldens "
           f"(automated weekly merge)\n\n{MPFN_TRAILER}")
    run(["git", "commit", "-q", "-m", msg])
    if not args.no_push:
        run(["git", "push", "-q"])
    log(f"merge: committed {after - before} new MPFNs ({before} -> {after})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-push", action="store_true")
    args = ap.parse_args()
    lock = CAMP / "merge.lock"
    CAMP.mkdir(parents=True, exist_ok=True)
    try:
        fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        os.close(fd)
    except FileExistsError:
        import time
        if time.time() - lock.stat().st_mtime < 6 * 3600:
            print("another merge is running")
            return
        lock.unlink()
        os.close(os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY))
    try:
        merge(args)
    except Exception as e:  # noqa: BLE001
        log(f"merge FAILED, reverting data/ and tests/: {e}")
        subprocess.run(["git", "checkout", "--", "data", "tests"], cwd=REPO)
    finally:
        lock.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
