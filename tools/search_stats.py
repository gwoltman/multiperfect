#!/usr/bin/env python3
"""Summarize mpfn search logs.

Reports, per power of 2 and in total: wac-a-mole runs, the share that balanced
the middle (small and medium) primes, MPFNs found (known / possible new / via
substitution), and every "Sigma chain not found" message grouped by prime,
with the highest power asked for and how often.

Usage: search_stats.py LOG [LOG ...]
"""

import re
import sys
from collections import Counter, defaultdict

SUMMARY_RE = re.compile(r"^(2\^(\d+)|Search) summary: (\d+) wac-a-mole runs, (\d+) balanced the middle primes"
                        r"(?: \(([\d.]+)%\))?, (\d+) MPFNs \((\d+) by substitution\)")
MISSING_RE = re.compile(r"^Sigma chain not found: (\d+)\^(\d+)")


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    per_k = {}
    known = new = 0
    new_lines = []
    missing = Counter()
    max_power = defaultdict(int)
    for path in sys.argv[1:]:
        lines = open(path, errors="replace").read().splitlines()
        for i, line in enumerate(lines):
            m = SUMMARY_RE.match(line)
            if m and m[2]:
                per_k[int(m[2])] = (int(m[3]), int(m[4]), int(m[6]), int(m[7]))
            if line == "MPFN:":
                known += 1
            elif line == "Possible new MPFN:":
                new += 1
                new_lines.append(lines[i + 1] if i + 1 < len(lines) else "")
            m = MISSING_RE.match(line)
            if m:
                missing[int(m[1])] += 1
                max_power[int(m[1])] = max(max_power[int(m[1])], int(m[2]))

    runs = sum(v[0] for v in per_k.values())
    bal = sum(v[1] for v in per_k.values())
    mpfns = sum(v[2] for v in per_k.values())
    subst = sum(v[3] for v in per_k.values())
    print(f"{len(per_k)} powers of 2 ({min(per_k)}..{max(per_k)}); {runs:,} wac-a-mole runs, {bal:,} balanced the middle "
          f"primes ({100 * bal / runs:.2f}%); {mpfns} MPFNs ({subst} by substitution): {known} known, {new} possible new")
    print("\nper power of 2: runs, balanced %, MPFNs")
    for k in sorted(per_k):
        r, b, w, sb = per_k[k]
        print(f"  2^{k}: {r:>9,} {100 * b / r if r else 0:6.2f}%  {w}" + (f" ({sb} subst)" if sb else ""))
    # Balanced rate in bands, weighted by runs
    print("\nbalanced % by band:")
    for lo in range(min(per_k) // 10 * 10, max(per_k) + 1, 10):
        sel = [v for k, v in per_k.items() if lo <= k < lo + 10]
        r = sum(v[0] for v in sel)
        if r:
            print(f"  2^{lo}-{lo + 9}: {100 * sum(v[1] for v in sel) / r:6.2f}% of {r:,} runs")
    if new_lines:
        print("\nPOSSIBLE NEW MPFNs:")
        for l in new_lines:
            print("  " + l)
    print(f"\nmissing sigma chains: {sum(missing.values())} messages for {len(missing)} primes")
    for p, n in sorted(missing.items(), key=lambda x: (-x[1], x[0])):
        print(f"  {p}: up to ^{max_power[p]}, {n} times")


if __name__ == "__main__":
    main()
