#!/usr/bin/env python3
"""Trade-off of a pruning setup: search-tree size versus known MPFNs that survive pruning.

For each scale factor s, the depth-N prune multipliers become s * SHAPE[N] and this reports
  * leaves: the number of search-tree leaves that survive pruning, summed over a sample of powers of 2
    (mpfn with CountLeaves=1; this is what a search pays for), and
  * kept: the share of known MPFNs not pruned (mpfn -r), overall and for 2^200 and above.
A better pruning setup keeps more known MPFNs at the same number of leaves.

Usage: prune_curve.py [--heuristics FILE] [--scales 0.6,0.8,1.0] [--powers 110,150,...] [--depth D]
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
EXE = ".exe" if os.name == "nt" else ""
SHAPE = [4.4, 3.8, 3.7, 3.6, 1.6, 1.2, 1.1, 1.0]      # configs/mpfn.ini Prune1..Prune8


HEURISTICS = DATA / "heuristics.txt"


def run(exe, ini, args):
    work = Path(tempfile.mkdtemp(prefix="mpfn_curve_"))
    try:
        for name in ("chains168.db", "subst.db", "mpfn.srt"):
            shutil.copy(DATA / name, work / name)
        shutil.copy(HEURISTICS, work / "heuristics.txt")
        (work / "mpfn.ini").write_text(ini)
        return subprocess.run([str(exe)] + args, cwd=work, capture_output=True, text=True, errors="replace").stdout
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--heuristics", action="store_true", help="use data/heuristics.txt instead of the built-in tables")
    ap.add_argument("--scales", default="0.6,0.8,1.0,1.2")
    ap.add_argument("--powers", default="110,150,190,230,270,310,350,390")
    ap.add_argument("--depth", type=int, default=8)
    ap.add_argument("--window", type=float, default=2.0, help="HeuristicWindow margin (default 2.0)")
    ap.add_argument("--bin", type=Path, default=ROOT / "build" / "Release")
    ap.add_argument("--heuristics-file", type=Path, default=DATA / "heuristics.txt")
    ap.add_argument("--held-out", choices=["even", "odd"], help="count kept MPFNs only among alternate mpfn.srt entries")
    args = ap.parse_args()
    exe = args.bin.resolve() / ("mpfn" + EXE)
    global HEURISTICS
    HEURISTICS = args.heuristics_file
    powers = [int(x) for x in args.powers.split(",")]

    print(f"{'built-in' if not args.heuristics else 'fitted (heuristics.txt)'} tables, depth {args.depth}, "
          f"window {args.window}, leaves summed over 2^{', 2^'.join(map(str, powers))}")
    print(f"  {'scale':>5} {'leaves':>12} {'kept all':>9} {'kept 2^200+':>12}")
    for scale in [float(x) for x in args.scales.split(",")]:
        ini = (f"LastName=Woltman\nStrategy=4\nSearchDepth={args.depth}\nSettleCount=3000\nConflictCheckCount=20\n"
               f"MinSubst=6\nMaxSubst=11\nLinearPasses=0\nPrint3=0\nRandomSeed=1\nHeuristicWindow={args.window}\n"
               + "".join(f"Prune{d + 1}={scale * SHAPE[d]:.4f}\n" for d in range(args.depth))
               + f"DefaultPrune={scale * SHAPE[args.depth - 1]:.4f}\n"
               + ("HeuristicsFile=heuristics.txt\n" if args.heuristics else ""))
        with ThreadPoolExecutor(max_workers=os.cpu_count()) as pool:
            counts = list(pool.map(lambda k: run(exe, ini + "CountLeaves=1\n", [str(k), str(k)]), powers))
            refind = pool.submit(run, exe, ini, ["-r"]).result()
        leaves = sum(int(m) for out in counts for m in re.findall(r"Leaves of 2\^\d+: (\d+)", out))
        kept_all = kept_hi = n_all = n_hi = 0
        for index, section in enumerate(refind.split("-------------------\n")[1:]):
            m = re.match(r"\s*2\.(\d+)", section)
            if not m:
                continue
            if args.held_out and index % 2 != (0 if args.held_out == "even" else 1):
                continue
            kept = "FAIL: Pruned" not in section
            n_all += 1
            kept_all += kept
            if int(m[1]) >= 200:
                n_hi += 1
                kept_hi += kept
        print(f"  {scale:5.2f} {leaves:12,d} {100 * kept_all / n_all:8.2f}% {100 * kept_hi / n_hi:11.2f}%", flush=True)


if __name__ == "__main__":
    sys.exit(main())
