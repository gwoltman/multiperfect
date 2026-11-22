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

Usage: heuristic_stats.py [--depth D] [--by-depth] [--tables FILE]
       heuristic_stats.py --fit data/heuristics.txt      (refit after changing mpfn.db)
       heuristic_stats.py --chains FILE --search-primes 3,5,7,11,13,19,17,23 --fit FILE
                         (a small-prime layout other than the original: its chain database, from mpfn -C, and the
                          primes of IDs 1..8 in the layout)
       heuristic_stats.py --check data/heuristics.txt    (exit 1 if the file is out of date)
"""

import argparse
import math
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SEARCH_PRIMES = [3, 5, 7, 11, 13, 17, 19, 23]          # IDs 1..8 in mpfn
BANDS = [(5, 49), (50, 99), (100, 124), (125, 149), (150, 199), (200, 299), (300, 10**9)]


CHAINS_FILE = ROOT / "data" / "chains168.db"


def load_chains():
    """(p, e) -> {q: power of q in sigma(p^e)'s chain} for q in 2..23 (net of p^e itself)."""
    chains = {}
    wanted = {2} | set(SEARCH_PRIMES)
    for line in open(CHAINS_FILE):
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


# --train even|odd fits on alternate entries of mpfn.srt only, so the other half can be held out for testing
TRAIN = None


def load_mpfns():
    source = "mpfn.srt" if TRAIN else "mpfn.db"
    lines = [l for l in open(ROOT / "data" / source) if l.strip()]
    if TRAIN:
        lines = lines[0 if TRAIN == "even" else 1::2]
    for line in lines:
        if line.strip():
            powers = {}
            for tok in line.split():
                b, _, e = tok.partition(".")
                powers[int(b)] = int(e) if e else 1
            yield powers


# Fitted tables: mean and sd of the ratio at these values of the remaining power of 2, per (depth, prime)
KNOTS = [5, 8, 12, 16, 20, 25, 30, 40, 50, 60, 70, 85, 100, 120, 140, 160, 180, 200, 230, 260, 300, 350, 400,
         500, 650, 800, 1000]
BANDWIDTH = 0.2          # Gaussian kernel width in ln(pow2)
MIN_EFFECTIVE_N = 40     # knots with less data are extrapolated


def collect_points(chains, max_depth):
    """(depth, prime index) -> [(remaining pow2, ratio)] over all known MPFNs."""
    pts = defaultdict(list)
    for mp in load_mpfns():
        net = defaultdict(int, chains[(2, mp[2])])
        for d, q in enumerate(SEARCH_PRIMES[:max_depth], start=1):
            e = mp.get(q, 0)
            if e:
                for k, v in chains[(q, e)].items():
                    net[k] += v
            pow2 = -net[2]
            if pow2 < KNOTS[0]:
                continue
            for i, p in enumerate(SEARCH_PRIMES[:d]):
                pts[(d, i)].append((pow2, -net[p] / pow2))
    return pts


def fit(points):
    """Kernel-weighted mean and sd at each knot; sparse knots copy the nearest fitted one (sd scaled by 1/sqrt)."""
    rows = []
    for k in KNOTS:
        lk = math.log(k)
        w = [math.exp(-0.5 * ((math.log(p2) - lk) / BANDWIDTH) ** 2) for p2, _ in points]
        sw, sw2 = sum(w), sum(x * x for x in w)
        neff = sw * sw / sw2 if sw2 else 0
        if neff < MIN_EFFECTIVE_N:
            rows.append(None)
            continue
        mean = sum(wi * r for wi, (_, r) in zip(w, points)) / sw
        var = sum(wi * (r - mean) ** 2 for wi, (_, r) in zip(w, points)) / sw * neff / (neff - 1)
        rows.append((mean, math.sqrt(var)))
    good = [j for j, r in enumerate(rows) if r]
    for j, r in enumerate(rows):
        if r is None:
            src = min(good, key=lambda g: abs(g - j))
            mean, sd = rows[src]
            rows[j] = (mean, sd * math.sqrt(KNOTS[src] / KNOTS[j]) if j > src else sd)
    return rows


def fitted_text(chains):
    pts = collect_points(chains, len(SEARCH_PRIMES))
    text = ("# Pruning statistics fitted by tools/heuristic_stats.py --fit from data/mpfn.db.\n"
            "# ratio = (power of prime still to generate) / (power of 2 still to generate) at search depth d.\n"
            "# depth prime pow2 mean sd   (mpfn interpolates linearly in pow2 between rows)\n")
    for d in range(1, len(SEARCH_PRIMES) + 1):
        for i in range(d):
            for k, (mean, sd) in zip(KNOTS, fit(pts[(d, i)])):
                text += f"{d} {SEARCH_PRIMES[i]} {k} {mean:.6f} {sd:.6f}\n"
    return text


def write_tables(path, chains):
    with open(path, "w", newline="\n") as f:
        f.write(fitted_text(chains))
    print(f"wrote {path}")


def read_tables(path):
    """Fitted tables as a function (depth, prime index, pow2) -> (mean, sd), interpolating like mpfn."""
    t = defaultdict(list)
    for line in open(path):
        if line.strip() and not line.startswith("#"):
            d, p, k, mean, sd = line.split()
            t[(int(d), SEARCH_PRIMES.index(int(p)))].append((int(k), float(mean), float(sd)))

    def lookup(d, i, pow2):
        rows = t[(d, i)]
        if pow2 <= rows[0][0]:
            return rows[0][1:]
        for (k0, m0, s0), (k1, m1, s1) in zip(rows, rows[1:]):
            if pow2 <= k1:
                f = (pow2 - k0) / (k1 - k0)
                return m0 + f * (m1 - m0), s0 + f * (s1 - s0)
        return rows[-1][1:]
    return lookup


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--depth", type=int, default=8, help="search depth (default 8)")
    ap.add_argument("--by-depth", action="store_true", help="report every (prime, depth), not just depth = prime's level")
    ap.add_argument("--fit", type=Path, metavar="FILE", help="fit tables from mpfn.db and write them to FILE")
    ap.add_argument("--tables", type=Path, metavar="FILE", help="score against fitted tables instead of mpfn.cpp's")
    ap.add_argument("--train", choices=["even", "odd"], help="use only alternate entries of mpfn.srt")
    ap.add_argument("--check", type=Path, metavar="FILE", help="exit 1 unless FILE equals a fresh --fit")
    ap.add_argument("--chains", type=Path, metavar="FILE", help="chain database (default data/chains168.db)")
    ap.add_argument("--search-primes", metavar="P,P,...", help="the primes of IDs 1..8 (default 3,5,7,11,13,17,19,23)")
    args = ap.parse_args()
    global TRAIN, CHAINS_FILE
    if args.chains:
        CHAINS_FILE = args.chains
    if args.search_primes:
        SEARCH_PRIMES[:] = [int(x) for x in args.search_primes.split(",")]
    TRAIN = args.train

    chains = load_chains()
    if args.fit:
        write_tables(args.fit, chains)
        return
    if args.check:
        ok = args.check.exists() and open(args.check, newline="").read() == fitted_text(chains)
        print(f"{args.check}: {'up to date' if ok else 'OUT OF DATE (run tools/heuristic_stats.py --fit)'}")
        sys.exit(0 if ok else 1)
    avgs, stdev, max_st = load_tables()
    fitted = read_tables(args.tables) if args.tables else None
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
                if fitted:
                    mean, sd = fitted(d, i, pow2)
                    zs[(i, d)][band].append((ratio - mean) / sd)
                else:
                    zs[(i, d)][band].append((ratio - avgs[i]) / stdev(pow2, i))

    if fitted:
        print(f"z = (ratio - mean) / sd from {args.tables}; {missing} skipped (chain missing)")
    else:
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
