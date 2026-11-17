#!/usr/bin/env python3
"""Map the effective power of 2 to the multipliers of the known MPFNs.

The effective power of 2 (Ron Sorli's term) is the power of 2 still to be
generated after the sigma chain of 2^a is applied: a minus the 2s that chain
produces (chains168.db folds in the sigma of its medium and big primes).  For
each effective power, within a window of +-WINDOW, list the share of each
multiplier k = sigma(n)/n among the known MPFNs, and the ScoreMultipliers
setting the 75% rule gives: the top multiplier alone if it has more than 75%,
else a combination of the top two ("m1|m2").

Usage: multiplier_map.py [--window 8] [--threshold 0.75] [--table]
  --table prints the ranges as C initializers for mpfn.cpp's default table.
"""

import argparse
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import heuristic_stats as hs  # noqa: E402


def known():
    """(effective power of 2, multiplier) for every known MPFN."""
    chains = hs.load_chains()
    out = []
    for line in open(hs.ROOT / "data" / "mpfn.db"):
        if not line.strip():
            continue
        k = Fraction(1)
        a = 0
        for tok in line.split():
            b, _, e = tok.partition(".")
            b, e = int(b), int(e) if e else 1
            if b == 2:
                a = e
            k *= Fraction(b ** (e + 1) - 1, (b - 1) * b ** e)
        out.append((-chains[(2, a)][2], int(k)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--window", type=int, default=8)
    ap.add_argument("--threshold", type=float, default=0.75)
    ap.add_argument("--table", action="store_true")
    args = ap.parse_args()

    data = known()
    lo, hi = min(e for e, _ in data), max(e for e, _ in data)
    settings = []
    for eff in range(lo, hi + 1):
        c = Counter(k for e, k in data if abs(e - eff) <= args.window)
        n = sum(c.values())
        if n == 0:
            continue
        top = c.most_common(2)
        if top[0][1] / n > args.threshold or len(top) == 1:
            spec = (top[0][0], 0)
        else:
            spec = tuple(sorted((top[0][0], top[1][0])))
        settings.append((eff, spec, n, c))

    # Merge consecutive effective powers with the same setting into ranges
    ranges = []
    for eff, spec, n, c in settings:
        if ranges and ranges[-1][2] == spec:
            ranges[-1][1] = eff
            ranges[-1][3].update(k for e, k in data if e == eff)
        else:
            ranges.append([eff, eff, spec, Counter(k for e, k in data if e == eff)])
    for r in ranges:
        spec = f"{r[2][0]}" if not r[2][1] else f"{r[2][0]}|{r[2][1]}"
        n = sum(r[3].values())
        mix = " ".join(f"k={k}:{100 * v / n:.0f}%" for k, v in sorted(r[3].items()) if v / max(n, 1) >= 0.02)
        if args.table:
            print(f"\t{{{r[0]}, {r[1]}, {r[2][0]}, {r[2][1]}}},\t// {n} known: {mix}")
        else:
            print(f"effective 2^{r[0]:>3}..2^{r[1]:<3}  ScoreMultipliers={spec:<6}  {n:5d} known MPFNs in range: {mix}")


if __name__ == "__main__":
    main()
