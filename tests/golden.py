#!/usr/bin/env python3
"""Golden-output regression tests.

Each case runs a program in a scratch directory populated from data/, then
compares its (normalized) output with tests/golden/<name>.gz.  The goldens were
captured from the original, unmodified 2022 sources; refactors must reproduce
them exactly until a behavior change is made deliberately (then --update).

mpfn uses its own random number generator (MSVC's rand() algorithm), so the
goldens do not depend on the C runtime.
"""

import argparse
import difflib
import gzip
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
GOLDEN = ROOT / "tests" / "golden"
EXE = ".exe" if os.name == "nt" else ""

SEED = "RandomSeed=12345\n"


def with_settings(ini, **settings):
    """Set ini keys, replacing existing lines.  mpfn uses the first occurrence of a key, so appending a key the ini
    already has would be silently ignored."""
    lines = ini.splitlines()
    for key, value in settings.items():
        line = f"{key}={value}"
        for i, l in enumerate(lines):
            if l.split("=", 1)[0].strip() == key:
                lines[i] = line
                break
        else:
            lines.append(line)
    return "\n".join(lines) + "\n"


PRODUCTION_INI = (ROOT / "configs" / "mpfn.ini").read_text() + SEED
# The production settings before the fitted pruning tables became the default: built-in tables, default ZPrune (99.9),
BUILTIN_INI = ("LastName=Woltman\nStrategy=4\nSearchDepth=8\nSettleCount=3000\n"
               "ConflictCheckCount=20\nPrint5=0\nPrint7=0\nMinSubst=6\nMaxSubst=11\nOverpower=0\nLinearPasses=0\n"
               "SearchWeights=0,0,2,4,4,8,8,0\nWeight2=0\nScoreMultipliers=0\nMoleWeight=1\nPerturbateLow=0\n" + SEED)   # and the original scoring
def wide_ini(strategy):
    return (f"LastName=Woltman\nStrategy={strategy}\n" + "".join(f"ZPrune{d}=99.9999\n" for d in range(1, 9)) +
            "SettleCount=3000\nConflictCheckCount=20\n" + SEED)


WIDE_INI = wide_ini(4)
# Large 2^k, where wac-a-mole and medium-prime conflicts dominate.  The power of 3
# is fixed and pruning is tight so the whole tree takes seconds.
HIGH_INI = ("LastName=Woltman\nStrategy=4\nZPrune1=66\nZPrune2=43\nZPrune3=28\nZPrune4=19\nZPrune5=12\nZPrune6=8\n"
            "ZPrune7=5\nZPrune8=0.5\nSettleCount=3000\n"
            "ConflictCheckCount=20\nMinSubst=6\nMaxSubst=11\nOnlyPow3=107\nStats=50\n" + SEED)
# data/mpfn.srt is data/mpfn.db sorted by tools/sort_mpfn.py
MPFN_DATA = ["chains168.db", "chains", "subst.db", "mpfn.srt", "heuristics.txt"]   # chains: the raw chains, for BuildChains=1

# name -> list of steps; each step runs a program and checks one output.
CASES = {
    # Check every known MPFN against the sigma chain database (no randomness).
    "verify": [dict(prog="mpfn", args=["-v"], ini=SEED, data=MPFN_DATA,
                    golden="verify.txt.gz")],
    # Re-find every known MPFN using the production pruning settings.
    "refind": [dict(prog="mpfn", args=["-r"], ini=PRODUCTION_INI, data=MPFN_DATA,
                    golden="refind.txt.gz")],
    # Re-find with pruning nearly disabled, so wac-a-mole runs on almost every entry.
    "refind_wide": [dict(prog="mpfn", args=["-r"], ini=WIDE_INI, data=MPFN_DATA,
                         golden="refind_wide.txt.gz")],
    # The same with the other wac-a-mole strategies (1: plain, 2: first-better-of,
    # 3: locked medium).  The production ini uses strategy 4.
    **{f"refind_s{s}": [dict(prog="mpfn", args=["-r"], ini=wide_ini(s), data=MPFN_DATA,
                             golden=f"refind_s{s}.txt.gz")] for s in (1, 2, 3)},
    # The built-in pruning tables with the original production multipliers.
    "refind_builtin": [dict(prog="mpfn", args=["-r"], ini=BUILTIN_INI, data=MPFN_DATA,
                            golden="refind_builtin.txt.gz")],
    # Search depth 6 (the depth normally used; the default is 8).
    "refind_d6": [dict(prog="mpfn", args=["-r"], ini=wide_ini(4) + "SearchDepth=6\n",
                       data=MPFN_DATA, golden="refind_d6.txt.gz")],
    # A complete small search (2^66..2^67) with the production settings.
    "search": [dict(prog="mpfn", args=["66", "67"], ini=with_settings(PRODUCTION_INI, Stats=500),
                    data=MPFN_DATA, golden="search.txt.gz")],
    # Every search-tree leaf of 2^373 * 3^107 under tight pruning (~1900 wac-a-mole runs).
    "search_high": [dict(prog="mpfn", args=["373", "373"], ini=HIGH_INI, data=MPFN_DATA,
                         golden="search_high.txt.gz")],
    # The same two searches on worker threads.  Each pair must match one golden: the output may depend
    # on SplitDepth and the seed, but never on the number of threads.
    **{f"search_par_t{t}": [dict(prog="mpfn", args=["66", "67"],
                                 ini=with_settings(PRODUCTION_INI, Stats=500, Threads=t),
                                 data=MPFN_DATA, golden="search_par.txt.gz")] for t in (2, 7)},
    **{f"search_high_par_t{t}": [dict(prog="mpfn", args=["373", "373"], ini=HIGH_INI + f"Threads={t}\n",
                                      data=MPFN_DATA, golden="search_high_par.txt.gz")] for t in (3, 16)},
    # The same with the subtrees listed one per thread ahead of the output (UnitWindow=1, default 256)
    "search_par_w1": [dict(prog="mpfn", args=["66", "67"],
                           ini=with_settings(PRODUCTION_INI, Stats=500, Threads=7, UnitWindow=1),
                           data=MPFN_DATA, golden="search_par.txt.gz")],
    "search_high_par_w1": [dict(prog="mpfn", args=["373", "373"], ini=HIGH_INI + "Threads=7\nUnitWindow=1\n",
                                data=MPFN_DATA, golden="search_high_par.txt.gz")],
    # Best-first: the best half of each 2^k's leaves in rank order; must not depend on the thread count either.
    **{f"search_bf_t{t}": [dict(prog="mpfn", args=["66", "67"],
                                ini=with_settings(PRODUCTION_INI, Stats=500, Threads=t, BestFirst=1,
                                                  BestFirstFraction=0.5),
                                data=MPFN_DATA, golden="search_bf.txt.gz")] for t in (2, 7)},
    # Sigma chain builder.  data/chains168.db must be exactly what it produces.
    "chainbuild": [
        dict(prog="massage", args=[], data=["chains"], stdout="chains.tmp",
             golden="chainbuild_massage.txt.gz"),
        dict(prog="massage1", args=[], data=[], stdout="chains168.db",
             golden="chainbuild_massage1.txt.gz", matches_data="chains168.db"),
    ],
}

DATE_RE = re.compile(r"\|\d{4}-\d{2}-\d{2}\|")
# Parallel output must not depend on the thread count, so cases with different counts share a golden
THREADS_RE = re.compile(r"(?m)^Using \d+ threads")


def normalize(text):
    text = text.replace("\r\n", "\n")
    return THREADS_RE.sub("Using N threads", DATE_RE.sub("|DATE|", text))


def run_step(step, bin_dir, work, timeout):
    for name in step["data"]:
        src, dst = name if isinstance(name, tuple) else (name, name)
        shutil.copy(DATA / src, work / dst)
    if "ini" in step:
        (work / "mpfn.ini").write_text(step["ini"])
    exe = bin_dir / (step["prog"] + EXE)
    proc = subprocess.run([str(exe)] + step["args"], cwd=work, capture_output=True,
                          timeout=timeout)
    output = proc.stdout + proc.stderr
    if "stdout" in step:
        (work / step["stdout"]).write_bytes(proc.stdout)
    return proc.returncode, normalize(output.decode("utf-8", errors="replace"))


def check_case(name, bin_dir, update, keep, timeout, settings=None):
    work = Path(tempfile.mkdtemp(prefix=f"mpfn_{name}_"))
    ok = True
    try:
        for step in CASES[name]:
            if settings and "ini" in step:
                step = dict(step, ini=with_settings(step["ini"], **settings))
            rc, out = run_step(step, bin_dir, work, timeout)
            want_rc = step.get("rc", 0)
            golden = GOLDEN / step["golden"]
            label = f"{name}/{step['prog']}"
            if rc != want_rc:
                print(f"FAIL {label}: exit code {rc}, expected {want_rc}")
                ok = False
            if "matches_data" in step:
                data_file = DATA / step["matches_data"]
                if normalize(data_file.read_text()) != out:
                    print(f"FAIL {label}: output differs from data/{data_file.name} "
                          "(rebuild it with massage + massage1)")
                    ok = False
            if update:
                golden.parent.mkdir(parents=True, exist_ok=True)
                # mtime=0 keeps the .gz bytes identical when the content is unchanged
                with open(golden, "wb") as raw, \
                        gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as f:
                    f.write(out.encode("utf-8"))
                print(f"UPDATED {label} ({len(out.splitlines())} lines)")
                continue
            if not golden.exists():
                print(f"FAIL {label}: no golden file {golden.name} (run with --update)")
                ok = False
                continue
            with gzip.open(golden, "rt", encoding="utf-8", newline="") as f:
                want = f.read()
            if out == want:
                print(f"PASS {label} ({len(out.splitlines())} lines)")
            else:
                ok = False
                print(f"FAIL {label}: output differs from {golden.name}")
                diff = difflib.unified_diff(want.splitlines(), out.splitlines(),
                                            "golden", "actual", lineterm="", n=2)
                for i, line in enumerate(diff):
                    if i == 60:
                        print("... (diff truncated)")
                        break
                    print(line)
    finally:
        if keep:
            print(f"work dir kept: {work}")
        else:
            shutil.rmtree(work, ignore_errors=True)
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bin-dir", type=Path, default=ROOT / "build" / "Release",
                    help="directory holding mpfn, massage, massage1 executables")
    ap.add_argument("--case", action="append", choices=sorted(CASES) + ["all"],
                    help="case to run (repeatable; default all)")
    ap.add_argument("--update", action="store_true", help="rewrite golden files")
    ap.add_argument("--keep", action="store_true", help="keep scratch directories")
    ap.add_argument("--timeout", type=int, default=600, help="per-step timeout (s)")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                    help="add an ini setting to every mpfn run, e.g. to check that an option which must not change "
                         "the output (MediumCounts=1) reproduces the goldens; never combine with --update")
    args = ap.parse_args()
    settings = dict(kv.split("=", 1) for kv in args.set)
    if settings and args.update:
        ap.error("--set cannot be combined with --update")

    names = args.case or ["all"]
    if "all" in names:
        names = list(CASES)
    results = [check_case(n, args.bin_dir.resolve(), args.update, args.keep, args.timeout, settings)
               for n in names]
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
