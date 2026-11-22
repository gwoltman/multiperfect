#!/usr/bin/env python3
"""Grow a substitution database from refind's NON-WINNER output.

When mpfn -r balances a known MPFN's leaf into some other state, it prints the substitution that turns that state into
the MPFN (Subst:/equal:/diff: lines, the diff in ID order of the search primes).  This runs refinds with several seeds,
converts each such substitution's diff to the database's convention (the changes in 2, 3, 5, 7, 11, 13, 17, 19, 23, ...
by position, whatever the layout's IDs), and appends the new ones to the database.  Repeat with new seeds (--rounds):
each round's refinds use the grown database.

Usage: harvest_subst.py --db data/subst19.db --layout configs/layouts/X.txt --heuristics H.txt [--exe mpfn8]
                        [--depth 6] [--seeds 16] [--first-seed 1] [--rounds 3] [--jobs N] [--set Key=Value ...]
"""

import argparse
import os
import re
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import bench_refind as br

ROOT = Path(__file__).resolve().parent.parent
POSITIONS = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]


def layout_primes(layout):
    out = []
    for line in Path(layout).read_text().splitlines():
        fields = line.split("#")[0].split()
        out += [int(f.split(":")[0]) for f in fields[1:]]
    return out


def read_db(path):
    lines = Path(path).read_text().replace("\r", "").split("\n")
    recs = []
    for i in range(len(lines) - 2):
        if lines[i].startswith("Subst:") and lines[i + 1].startswith("equal:") and lines[i + 2].startswith("diff:"):
            recs.append((lines[i], lines[i + 1], lines[i + 2]))
    return recs


def run_refind(exe, ini, seed):
    work = Path(tempfile.mkdtemp(prefix="mpfn_harvest_"))
    try:
        for name in ("chains", "chains168.db", "mpfn.srt", "heuristics.txt"):
            shutil.copy(ROOT / "data" / name, work / name)
        (work / "mpfn.ini").write_text(ini + f"RandomSeed={seed}\n")
        return subprocess.run([str(exe), "-r"], cwd=work, capture_output=True, text=True, errors="replace").stdout
    finally:
        shutil.rmtree(work, ignore_errors=True)


def harvest(out, id_primes):
    """The substitutions printed after NON-WINNER, with the diff converted to prime positions."""
    found = []
    lines = out.split("\n")
    for i, line in enumerate(lines):
        if line != "NON-WINNER:":
            continue
        j = i + 1
        while j < len(lines) and not lines[j].startswith("Subst:"):
            j += 1
        if j + 2 >= len(lines) or not lines[j + 1].startswith("equal:") or not lines[j + 2].startswith("diff:"):
            continue
        subst, equal, diff = lines[j].strip(), lines[j + 1].strip(), lines[j + 2].strip()
        if subst == "Subst:":
            continue
        by_id = [int(x) for x in diff.split()[1].split(",")]
        pos = [0] * len(POSITIONS)
        for ident, d in enumerate(by_id):
            pos[POSITIONS.index(id_primes[ident])] = d
        while len(pos) > 1 and pos[-1] == 0:
            pos.pop()
        found.append((subst, equal, "diff: " + ",".join(map(str, pos))))
    return found


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", type=Path, required=True)
    ap.add_argument("--layout", type=Path, required=True)
    ap.add_argument("--heuristics", type=Path, required=True)
    ap.add_argument("--exe", default="mpfn")
    ap.add_argument("--depth", type=int, default=6)
    ap.add_argument("--seeds", type=int, default=16)
    ap.add_argument("--first-seed", type=int, default=1)
    ap.add_argument("--rounds", type=int, default=1)
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    args = ap.parse_args()

    id_primes = layout_primes(args.layout)
    exe = ROOT / "build" / "Release" / (args.exe + br.EXE)
    db = args.db.resolve()
    sets = [f"SearchDepth={args.depth}", "BuildChains=1", "UnpackedStart=1", "LinearPasses=1",
            f"Layout={args.layout.resolve().as_posix()}", f"HeuristicsFile={args.heuristics.resolve().as_posix()}",
            f"SubstFile={db.as_posix()}"] + args.set
    ini = br.ini_text((ROOT / "configs" / "mpfn.ini").read_text(), sets)
    seed = args.first_seed
    for rnd in range(args.rounds):
        known = {(s, e) for s, e, _ in read_db(db)}
        seeds = list(range(seed, seed + args.seeds))
        seed += args.seeds
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            outs = list(pool.map(lambda s: run_refind(exe, ini, s), seeds))
        new, finds, subst_wins = {}, 0, 0
        for out in outs:
            m = re.search(r"Found: (\d+)", out)
            finds += int(m.group(1)) if m else 0
            m = re.search(r"Substitutions: (\d+)", out)
            subst_wins += int(m.group(1)) if m else 0
            for s, e, d in harvest(out, id_primes):
                if (s, e) not in known:
                    new[(s, e)] = d
        with open(db, "a", newline="") as f:
            for (s, e), d in new.items():
                f.write(f"{s}\r\n{e}\r\n{d}\r\n")
        print(f"round {rnd + 1}: seeds {seeds[0]}..{seeds[-1]}: found {finds / len(seeds):.1f} per seed "
              f"({subst_wins / len(seeds):.1f} by substitution); {len(new)} new substitutions, "
              f"database now {len(known) + len(new)}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
