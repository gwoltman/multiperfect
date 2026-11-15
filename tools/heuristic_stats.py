#!/usr/bin/env python3
"""Pruning statistics of the known MPFNs, as mpfn's test_heuristics sees them.

For every known MPFN and search depth d, add the sigma chains of its powers of
2, 3, 5, ... (the first d primes after 2) as the search does, then for each
search prime p <= d compute

    ratio = (power of p still to generate) / (power of 2 still to generate)
    z     = (ratio - AVERAGES[p]) / STDEVS[pow2][p]

using the tables in src/mpfn/mpfn.cpp.  test_heuristics prunes a node when
z < -PruneLo or z > PruneHi for any p <= d (PruneN is the multiplier at depth N).
If the tables fit the data, z has mean ~0 and spread ~1 in every band of pow2.

Usage: heuristic_stats.py [--depth D] [--by-depth]
"""

import argparse
import re
import statistics
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SEARCH_PRIMES = [3, 5, 7, 11, 13, 17, 19, 23]          # IDs 1..8 in mpfn
BANDS = [(5, 49), (50, 99), (100, 124), (125, 149), (150, 199), (200, 299), (300, 10**9)]


def load_chains():
    """(p, e) -> {q: power of q in sigma(p^e)'s chain} for q in 2..23 (net of p^e itself)."""
    chains = {}
    wanted = {2} | set(SEARCH_PRIMES)
    for line in open(ROOT / "data" / "chains168.db"):
        m = re.match(r"Sig\((\d+),(\d+)\): (.*)", line)
        if not m:
            continue
        p, e = int(m[1]), int(m[2])
        if p not in wanted:
            continue
        v = defaultdict(int)
        for term in m[3].split("."):
            base, _, power = term.partition("^")
            if int(base) in wanted:
                v[int(base)] += int(power) if power else 1
        v[p] -= e                                         # choosing p^e requires e p's
        chains[(p, e)] = v
    return chains


def load_tables():
    """AVERAGES and a function stdev(pow2, index) reproducing init_stdevs in mpfn.cpp."""
    src = (ROOT / "src" / "mpfn" / "mpfn.cpp").read_text(encoding="utf-8")
    min_st = int(re.search(r"#define MIN_STPOW2\s+(\d+)", src)[1])
    max_st = int(re.search(r"#define MAX_STPOW2\s+(\d+)", src)[1])
    avgs = [float(x.strip().rstrip("f")) for x in re.search(r"float AVERAGES\[13\] = \{([^}]*)\}", src)[1].split(",")]
    table = [[0.0] * 13 for _ in range(max_st + 1)]
    num = lambda t: float(min_st if t == "MIN_STPOW2" else max_st if t == "MAX_STPOW2" else t.rstrip("f"))
    for m in re.finditer(r"stdev_interpolate \((\d+), ([\w.]+), ([\w.]+), ([\w.]+), ([\w.]+)\);", src):
        p, start, startval, end, endval = int(m[1]), num(m[2]), num(m[3]), num(m[4]), num(m[5])
        i = int(start)
        while i <= int(end) and i <= max_st:
            table[i][p - 1] = startval + (endval - startval) * (i - start) / (end - start)
            i += 1
    return avgs, (lambda pow2, idx: table[min(max(pow2, min_st), max_st)][idx]), max_st


def load_mpfns():
    for line in open(ROOT / "data" / "mpfn.db"):
        if line.strip():
            powers = {}
            for tok in line.split():
                b, _, e = tok.partition(".")
                powers[int(b)] = int(e) if e else 1
            yield powers


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--depth", type=int, default=8, help="search depth (default 8)")
    ap.add_argument("--by-depth", action="store_true", help="report every (prime, depth), not just depth = prime's level")
    args = ap.parse_args()

    chains = load_chains()
    avgs, stdev, max_st = load_tables()
    # z[(p_index, depth)][band] -> list of z;  ratio likewise
    zs = defaultdict(lambda: defaultdict(list))
    missing = 0
    for mp in load_mpfns():
        if (2, mp[2]) not in chains:
            missing += 1
            continue
        net = defaultdict(int, chains[(2, mp[2])])
        for d, q in enumerate(SEARCH_PRIMES[:args.depth], start=1):
            e = mp.get(q, 0)
            if e:
                if (q, e) not in chains:
                    missing += 1
                    break
                for k, v in chains[(q, e)].items():
                    net[k] += v
            pow2 = -net[2]
            if pow2 <= 0:
                continue
            band = next((b for b in BANDS if b[0] <= pow2 <= b[1]), None)
            if band is None:
                continue
            for i, p in enumerate(SEARCH_PRIMES[:d]):
                if not args.by_depth and i + 1 != d and d != args.depth:
                    continue
                ratio = -net[p] / pow2
                zs[(i, d)][band].append((ratio - avgs[i]) / stdev(pow2, i))

    print(f"z = (ratio - AVERAGES) / STDEVS for known MPFNs (STDEVS is clamped at pow2 = {max_st}); "
          f"{missing} skipped (chain missing)")
    print("Each cell: mean z / sd z.  Well-calibrated tables give about 0.0 / 1.0.")
    header = "  prime depth " + "".join(f"{('2^%d-%s' % (b[0], b[1] if b[1] < 10**9 else '')):>13}" for b in BANDS)
    print(header)
    for (i, d) in sorted(zs):
        row = f"  {SEARCH_PRIMES[i]:5d} {d:5d} "
        for b in BANDS:
            v = zs[(i, d)][b]
            row += f"{statistics.mean(v):6.2f}/{statistics.stdev(v):<6.2f}" if len(v) > 2 else f"{'':13}"
        print(row)


if __name__ == "__main__":
    main()
