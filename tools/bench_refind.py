#!/usr/bin/env python3
"""Measure search quality: re-find the known MPFNs with several random seeds.

Runs `mpfn -r` once per seed (in parallel processes) and reports the share of
known MPFNs found, overall and by the MPFN's power of 2, as mean +- standard
deviation over the seeds.  A single run varies by about +-0.4% just from the
random seed, so compare settings with several seeds.

Usage:
  bench_refind.py [--seeds N] [--set Key=Value ...] [--ini FILE] [--bin DIR] [--exe mpfn8]

The ini defaults to configs/mpfn.ini; --set adds or overrides settings, for
example  --set ZPrune6=80 --set Strategy=2.
"""

import argparse
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
EXE = ".exe" if os.name == "nt" else ""
BANDS = [(1, 49), (50, 99), (100, 149), (150, 199), (200, 299), (300, 10**9)]


def band_name(lo, hi):
    return f"2^{lo}+" if hi >= 10**9 else f"2^{lo}-{hi}"


def ini_text(base, overrides):
    settings, order = {}, []
    for line in base.splitlines():
        if "=" in line and not line.lstrip().startswith(";"):
            k, v = line.split("=", 1)
            if k.strip() not in settings:
                order.append(k.strip())
            settings[k.strip()] = v.strip()
    for o in overrides:
        k, v = o.split("=", 1)
        if k not in settings:
            order.append(k)
        settings[k] = v
    return "".join(f"{k}={settings[k]}\n" for k in order)


def run_seed(exe, ini, seed):
    work = Path(tempfile.mkdtemp(prefix="mpfn_bench_"))
    try:
        for name in ("chains168.db", "chains", "subst.db", "mpfn.srt", "heuristics.txt"):
            shutil.copy(DATA / name, work / name)
        (work / "mpfn.ini").write_text(ini + f"RandomSeed={seed}\n")
        start = time.time()
        out = subprocess.run([str(exe), "-r"], cwd=work, capture_output=True, text=True,
                             errors="replace").stdout
        return parse(out), time.time() - start
    finally:
        shutil.rmtree(work, ignore_errors=True)


def parse(out):
    """Per known MPFN: (power of 2, found, pruned)."""
    results = []
    for section in out.split("-------------------\n")[1:]:
        first = section.split("\n", 1)[0]
        m = re.match(r"\s*2\.(\d+)", first)
        if not m:
            continue
        results.append((int(m.group(1)), "MPFN:" in section, "FAIL: Pruned" in section))
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seeds", type=int, default=8)
    ap.add_argument("--first-seed", type=int, default=1)
    ap.add_argument("--ini", type=Path, default=ROOT / "configs" / "mpfn.ini")
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    ap.add_argument("--bin", type=Path, default=ROOT / "build" / "Release")
    ap.add_argument("--exe", default="mpfn", help="program name in --bin (mpfn, mpfn8, mpfn10)")
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    args = ap.parse_args()

    ini = ini_text(args.ini.read_text(), args.set)
    exe = args.bin.resolve() / (args.exe + EXE)
    seeds = list(range(args.first_seed, args.first_seed + args.seeds))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        runs = list(pool.map(lambda s: run_seed(exe, ini, s), seeds))

    n = len(runs[0][0])
    print(f"settings: {', '.join(args.set) or '(as in ' + args.ini.name + ')'}; {len(seeds)} seeds; "
          f"{n} known MPFNs; {statistics.mean(t for _, t in runs):.1f} s per run")

    def summary(select):
        fracs, pruned = [], []
        for res, _ in runs:
            sel = [r for r in res if select(r[0])]
            if not sel:
                return None
            fracs.append(100.0 * sum(r[1] for r in sel) / len(sel))
            pruned.append(100.0 * sum(r[2] for r in sel) / len(sel))
        count = sum(1 for r in runs[0][0] if select(r[0]))
        sd = statistics.stdev(fracs) if len(fracs) > 1 else 0.0
        return count, statistics.mean(fracs), sd, statistics.mean(pruned)

    print(f"  {'band':12} {'MPFNs':>6} {'found %':>16} {'pruned %':>9}")
    for lo, hi in BANDS:
        s = summary(lambda p: lo <= p <= hi)
        if s:
            print(f"  {band_name(lo, hi):12} {s[0]:6d} {s[1]:8.2f} +- {s[2]:5.2f} {s[3]:9.2f}")
    s = summary(lambda p: True)
    print(f"  {'all':12} {s[0]:6d} {s[1]:8.2f} +- {s[2]:5.2f} {s[3]:9.2f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
