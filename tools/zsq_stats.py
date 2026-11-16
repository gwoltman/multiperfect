#!/usr/bin/env python3
"""Sum of z^2 over the search primes for the known MPFNs, against the net power of 2.

For every known MPFN and search depth d, add the sigma chains of its powers of
2, 3, 5, ... (the first d primes after 2) as the search does; pow2 is the power of
2 still to generate, and for each search prime p <= d

    z = (ratio - mean) / sd,   ratio = (power of p still to generate) / pow2

with mean and sd from the fitted tables (data/heuristics.txt, interpolated as
mpfn does).  S = sum of z^2 over p <= d.  If the z's were independent standard
normals, S would follow chi-square with d degrees of freedom.

Prints, per depth, quantiles of S by band of pow2 next to the chi-square ones,
and how many known MPFNs the current box pruning (|z| <= PruneN at every depth
1..d) keeps compared with an S <= R^2 cut at depth d keeping the same number.
--csv writes one row per (MPFN, depth); --html writes a scatter plot of S
against pow2 with quantile curves.

Usage: zsq_stats.py [--tables data/heuristics.txt] [--ini configs/mpfn.ini] [--csv FILE] [--html FILE]
       [--train even|odd]   (fit is in-sample unless the tables were fitted with the other half)
"""

import argparse
import bisect
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import heuristic_stats as hs  # noqa: E402

ROOT = hs.ROOT
DEPTHS = [4, 5, 6, 7, 8]
QUANTILES = [0.5, 0.8, 0.9, 0.95, 0.98, 0.99, 0.995]
BANDS = [(5, 49), (50, 99), (100, 149), (150, 199), (200, 249), (250, 299), (300, 10**9)]


def chi2_cdf(x, k):
    """Regularized lower incomplete gamma P(k/2, x/2) by its series."""
    if x <= 0:
        return 0.0
    a, x2 = k / 2.0, x / 2.0
    term = total = 1.0 / a
    n = 1
    while term > total * 1e-15:
        term *= x2 / (a + n)
        total += term
        n += 1
    return total * math.exp(-x2 + a * math.log(x2) - math.lgamma(a))


def chi2_quantile(q, k):
    lo, hi = 0.0, 1000.0
    for _ in range(100):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if chi2_cdf(mid, k) < q else (lo, mid)
    return (lo + hi) / 2


def quantile(sorted_vals, q):
    if not sorted_vals:
        return float("nan")
    i = q * (len(sorted_vals) - 1)
    lo = int(i)
    hi = min(lo + 1, len(sorted_vals) - 1)
    return sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (i - lo)


def read_prunes(ini):
    """PruneN (symmetric) for N = 1..8 from an mpfn.ini, defaulting to DefaultPrune, then DefaultPrune.
    (mpfn ignores PruneN at the last search depth, which always uses DefaultPrune.)"""
    vals = {}
    for line in Path(ini).read_text().splitlines():
        m = re.match(r"\s*(Prune(\d+)|DefaultPrune)\s*=\s*([\d.]+)", line)
        if m:
            key = int(m[2]) if m[2] else 0
            vals.setdefault(key, float(m[3]))
    return [vals.get(n, vals.get(0, 2.0)) for n in range(1, 9)], vals.get(0, 2.0)


def collect(table):
    """Rows (mpfn index, depth, pow2, [z_1..z_d]) for depths 1..8."""
    chains = hs.load_chains()
    rows = []
    for idx, mp in enumerate(hs.load_mpfns()):
        if (2, mp[2]) not in chains:
            continue
        net = defaultdict(int, chains[(2, mp[2])])
        for d, q in enumerate(hs.SEARCH_PRIMES, start=1):
            e = mp.get(q, 0)
            if e:
                if (q, e) not in chains:
                    break
                for k, v in chains[(q, e)].items():
                    net[k] += v
            pow2 = -net[2]
            if pow2 <= 0:
                break
            zs = []
            for i, p in enumerate(hs.SEARCH_PRIMES[:d]):
                mean, sd = table(d, i, pow2)
                zs.append((-net[p] / pow2 - mean) / sd)
            rows.append((idx, d, pow2, zs))
    return rows


def html_plot(path, points, curves):
    """Self-contained page: one SVG scatter per depth, x = pow2 (log), y = S (log), with quantile curves."""
    W, H, L, R, T, B = 640, 360, 56, 16, 28, 40
    xmin, xmax, ymin, ymax = 5, 1200, 0.05, 400
    X = lambda v: L + (math.log(max(v, xmin)) - math.log(xmin)) / (math.log(xmax) - math.log(xmin)) * (W - L - R)
    Y = lambda v: T + (math.log(ymax) - math.log(min(max(v, ymin), ymax))) / (math.log(ymax) - math.log(ymin)) * (H - T - B)
    colors = {0.5: "#2a9d8f", 0.9: "#e9c46a", 0.95: "#f4a261", 0.99: "#e76f51"}
    out = ["<!doctype html><meta charset=utf-8><title>Sum of z squared</title>",
           "<style>:root{--bg:#fff;--fg:#222;--grid:#ddd;--dot:rgba(60,90,160,.35)}"
           "@media (prefers-color-scheme:dark){:root{--bg:#161616;--fg:#ddd;--grid:#333;--dot:rgba(130,170,255,.35)}}"
           "body{background:var(--bg);color:var(--fg);font:14px system-ui;margin:16px;max-width:680px}"
           "svg{width:100%;height:auto}text{fill:var(--fg);font-size:11px}.g{stroke:var(--grid)}</style>",
           "<h1 style='font-size:18px'>Sum of z&sup2; over the search primes, known MPFNs</h1>",
           "<p>x: net power of 2 still to generate at that depth (log). y: S = &Sigma; z&sup2; (log). Solid: empirical "
           "quantiles (rolling, 300 points); dashed: chi-square with d degrees of freedom.</p>"]
    for d in DEPTHS:
        pts = points[d]
        svg = [f"<h2 style='font-size:15px'>Depth {d} ({len(pts)} MPFNs)</h2><svg viewBox='0 0 {W} {H}'>"]
        for gx in [5, 10, 20, 50, 100, 200, 500, 1000]:
            svg.append(f"<line class=g x1={X(gx):.1f} x2={X(gx):.1f} y1={T} y2={H-B} /><text x={X(gx):.1f} y={H-B+14} text-anchor=middle>{gx}</text>")
        for gy in [0.1, 1, 10, 100]:
            svg.append(f"<line class=g x1={L} x2={W-R} y1={Y(gy):.1f} y2={Y(gy):.1f} /><text x={L-6} y={Y(gy)+4:.1f} text-anchor=end>{gy:g}</text>")
        svg += [f"<circle cx={X(x):.1f} cy={Y(s):.1f} r=1.6 fill='var(--dot)'/>" for x, s in pts]
        for q, col in colors.items():
            line = " ".join(f"{X(x):.1f},{Y(v):.1f}" for x, v in curves[d][q])
            svg.append(f"<polyline points='{line}' fill=none stroke='{col}' stroke-width=2 />")
            c = chi2_quantile(q, d)
            svg.append(f"<line x1={L} x2={W-R} y1={Y(c):.1f} y2={Y(c):.1f} stroke='{col}' stroke-dasharray='4 4' />"
                       f"<text x={W-R-2} y={Y(c)-3:.1f} text-anchor=end>{int(q*100)}%</text>")
        svg.append(f"<text x={(L+W-R)/2} y={H-6} text-anchor=middle>net power of 2</text></svg>")
        out += svg
    Path(path).write_text("\n".join(out), encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", type=Path, default=ROOT / "data" / "heuristics.txt")
    ap.add_argument("--ini", type=Path, default=ROOT / "configs" / "mpfn.ini")
    ap.add_argument("--train", choices=["even", "odd"], help="use only alternate entries of mpfn.srt")
    ap.add_argument("--csv", type=Path)
    ap.add_argument("--html", type=Path)
    ap.add_argument("--zprune", metavar="P1,P2,...", help="ZPrune coverages (percent) per depth: report the share of known "
                    "MPFNs a search of that depth keeps")
    ap.add_argument("--leaf-min", type=float, metavar="C", help="with --zprune: also drop leaves inside coverage C "
                    "(ZPruneLeafMin), keeping only the band between C and the last ZPrune value")
    args = ap.parse_args()
    hs.TRAIN = args.train

    rows = collect(hs.read_tables(args.tables))
    prunes, default_prune = read_prunes(args.ini)
    total = len({r[0] for r in rows if r[1] == 1})

    if args.csv:
        with open(args.csv, "w", newline="\n") as f:
            f.write("mpfn,depth,pow2,S,maxabsz," + ",".join(f"z{p}" for p in hs.SEARCH_PRIMES) + "\n")
            for idx, d, pow2, zs in rows:
                f.write(f"{idx},{d},{pow2},{sum(z*z for z in zs):.4f},{max(abs(z) for z in zs):.4f},"
                        + ",".join(f"{z:.4f}" for z in zs) + "\n")

    by_mpfn = defaultdict(dict)
    for idx, d, pow2, zs in rows:
        by_mpfn[idx][d] = (pow2, zs)

    print(f"{total} known MPFNs; tables {args.tables.name}{' (train ' + args.train + ')' if args.train else ''}")
    print(f"Box pruning from {args.ini.name}: " + ", ".join(f"Prune{n+1}={v:g}" for n, v in enumerate(prunes))
          + f", DefaultPrune={default_prune:g} (used at the last depth)")
    points, curves = {}, {}
    for d in DEPTHS:
        data = [(by_mpfn[i][d][0], sum(z * z for z in by_mpfn[i][d][1])) for i in by_mpfn if d in by_mpfn[i]]
        print(f"\nDepth {d}: {len(data)} MPFNs reach it with pow2 > 0")
        print("  pow2 band      n  " + "".join(f"{int(q*1000)/10:>7g}%" for q in QUANTILES) + "    mean S")
        for lo, hi in BANDS:
            vals = sorted(s for p2, s in data if lo <= p2 <= hi)
            if len(vals) < 20:
                continue
            print(f"  {lo:>4}-{hi if hi < 10**9 else '':<6} {len(vals):5d}  " + "".join(f"{quantile(vals, q):8.2f}" for q in QUANTILES)
                  + f"  {sum(vals)/len(vals):8.2f}")
        vals = sorted(s for _, s in data)
        print(f"  all        {len(vals):5d}  " + "".join(f"{quantile(vals, q):8.2f}" for q in QUANTILES) + f"  {sum(vals)/len(vals):8.2f}")
        print(f"  chi2({d})          " + "".join(f"{chi2_quantile(q, d):8.2f}" for q in QUANTILES) + f"  {d:8.2f}")

        # Box pruning: kept if |z| <= Prune_j for every prime at every depth j <= d
        def box_ok(i):
            return all(j in by_mpfn[i] and max(abs(z) for z in by_mpfn[i][j][1]) <= (prunes[j - 1] if j < d else default_prune)
                       for j in range(1, d + 1))
        kept = [i for i in by_mpfn if d in by_mpfn[i] and box_ok(i)]
        s_all = sorted(sum(z * z for z in by_mpfn[i][d][1]) for i in by_mpfn if d in by_mpfn[i])
        frac = len(kept) / total
        print(f"  box pruning (depth-{d} search) keeps {len(kept)} ({100*frac:.1f}% of all known); "
              f"S <= {quantile(s_all, len(kept) / len(s_all)):.2f} at depth {d} alone keeps the same number")

        points[d] = data
        srt = sorted(data)
        win = 300
        curves[d] = {}
        for q in (0.5, 0.9, 0.95, 0.99):
            pts = []
            for start in range(0, max(1, len(srt) - win), 50):
                chunk = srt[start:start + win]
                if len(chunk) < win // 2:
                    break
                pts.append((sorted(p2 for p2, _ in chunk)[len(chunk) // 2], quantile(sorted(s for _, s in chunk), q)))
            curves[d][q] = pts

    if args.zprune:
        cov = [float(x) for x in args.zprune.split(",")]
        depth = len(cov)
        r2 = [chi2_quantile(c / 100, j) for j, c in enumerate(cov, start=1)]
        leaf_min = chi2_quantile(args.leaf_min / 100, depth) if args.leaf_min else 0.0
        kept = 0
        for i in by_mpfn:
            if all(j in by_mpfn[i] and sum(z * z for z in by_mpfn[i][j][1]) <= r2[j - 1] for j in range(1, depth + 1)) \
                    and sum(z * z for z in by_mpfn[i][depth][1]) > leaf_min:
                kept += 1
        band = f", leaves above {args.leaf_min:g}% ({leaf_min:.2f})" if args.leaf_min else ""
        print(f"\nZPrune {args.zprune} (cutoffs {', '.join(f'{x:.2f}' for x in r2)}{band}): a depth-{depth} search keeps "
              f"{kept} of {total} known MPFNs ({100*kept/total:.1f}%)")
        for j in range(1, depth + 1):
            alone = sum(1 for i in by_mpfn if j in by_mpfn[i] and sum(z * z for z in by_mpfn[i][j][1]) <= r2[j - 1])
            upto = sum(1 for i in by_mpfn if all(k in by_mpfn[i] and sum(z * z for z in by_mpfn[i][k][1]) <= r2[k - 1]
                                                   for k in range(1, j + 1)))
            print(f"  depth {j}: {cov[j-1]:g}% asked, {100*alone/total:.1f}% pass this level alone, {100*upto/total:.1f}% pass levels 1..{j}")

    if args.html:
        html_plot(args.html, points, curves)
        print(f"\nwrote {args.html}")


if __name__ == "__main__":
    main()
