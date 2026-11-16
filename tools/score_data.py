#!/usr/bin/env python3
"""Analyze an mpfn DataLog for the wac-a-mole scoring function.

Balanced states (B lines): the distribution of the net powers of 2 and the search
primes when the middle primes balance.  An MPFN needs every one on target (2 in
0..3, 3 in 0..2, 5..17 in 0..1, larger search primes 0), so these distributions
give P(MPFN | balanced) and show whether -log P is closer to linear (Laplace) or
quadratic (Gaussian) in the imbalance.

Trajectories (T and E lines): for sampled wac-a-mole runs, the chance the run
still balances from a state with k wac-a-mole primes out of balance, by step;
-log of it is what a score term for the moles should approximate.

Usage: score_data.py DATALOG [DATALOG ...] [--depth 6]
"""

import argparse
import math
from collections import Counter, defaultdict
from pathlib import Path

SEARCH = [3, 5, 7, 11, 13, 17, 19, 23]
TARGET = {2: (0, 3), 3: (0, 2), 5: (0, 1), 7: (0, 1), 11: (0, 1), 13: (0, 1), 17: (0, 1)}


def read(paths, depth):
    bal, traj, ends = [], defaultdict(list), {}
    for path in paths:
        for line in open(path):
            if line.startswith("#"):
                continue
            f = line.strip().split(",")
            if f[0] == "B":
                k, leaf, cont, used = int(f[1]), f[2], int(f[3]), int(f[4])
                nets = list(map(int, f[5:5 + depth + 1]))
                bal.append((k, cont, nets, int(f[6 + depth]), int(f[7 + depth])))
            elif f[0] == "T":
                k, leaf, step, moles, score = int(f[1]), f[2], int(f[3]), int(f[4]), int(f[5])
                nets = list(map(int, f[6:6 + depth + 1]))
                traj[(k, leaf)].append((step, moles, score, nets, int(f[7 + depth]), int(f[8 + depth])))
            elif f[0] == "E":
                key = (int(f[1]), f[2])
                if key not in ends:                     # the first wac_a_mole call of the leaf
                    ends[key] = (int(f[3]), int(f[4]))
    return bal, traj, ends


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("logs", nargs="+", type=Path)
    ap.add_argument("--depth", type=int, default=6)
    args = ap.parse_args()
    d = args.depth
    primes = [2] + SEARCH[:d]
    bal, traj, ends = read(args.logs, d)

    print(f"{len(bal)} balanced states ({sum(1 for b in bal if b[1] == 0)} first per leaf), "
          f"{len(traj)} sampled trajectories")
    for k in sorted({b[0] for b in bal}):
        rows = [b for b in bal if b[0] == k and b[1] == 0]      # each leaf's first balanced state (no repeats)
        later = {(tuple(b[2]), b[3]) for b in bal if b[0] == k and b[1] > 0}
        print(f"\n2^{k}: {len(rows)} first balanced states, {sum(b[4] for b in rows)} MPFNs; "
              f"{len(later)} distinct later ones (ContinueAfterBalance)")
        print("  prime   mean    sd  mean|off|  P(on target)   P(off=1)/P(0)  P(off=2)/P(1)  P(off=3)/P(2)  P(off=4)/P(3)")
        for i, p in enumerate(primes):
            lo, hi = TARGET.get(p, (0, 0))
            offs = [max(lo - b[2][i], 0, b[2][i] - hi) for b in rows]
            c = Counter(offs)
            n = len(offs)
            vals = [b[2][i] for b in rows]
            mean = sum(vals) / n
            sd = math.sqrt(sum((v - mean) ** 2 for v in vals) / n)
            ratios = "".join(f"{(c[j + 1] / c[j]) if c[j] else float('nan'):15.2f}" for j in range(4))
            print(f"  {p:5d} {mean:6.2f} {sd:5.2f} {sum(offs) / n:10.2f} {c[0] / n:13.3f} {ratios}")
        on = sum(1 for b in rows if all(max(TARGET.get(p, (0, 0))[0] - b[2][i], 0, b[2][i] - TARGET.get(p, (0, 0))[1]) == 0
                                       for i, p in enumerate(primes)))
        indep = 1.0
        for i, p in enumerate(primes):
            lo, hi = TARGET.get(p, (0, 0))
            indep *= sum(1 for b in rows if lo <= b[2][i] <= hi) / len(rows)
        print(f"  all on target: {on} ({on / len(rows):.2e}); product of the per-prime rates {indep:.2e}; "
              f"first balanced states x product = {len(rows) * indep:.2f} expected MPFNs")
        # Exact per-multiplier matches: expected = balanced states x prod_p P(net_p = multiplier m's power of p)
        exp_total, parts = 0.0, []
        for m in range(3, 14):
            prod = 1.0
            for i, p in enumerate(primes):
                if p == 2:      # at a balanced state prod p^net = sigma(n)/n, which is near k, so 2's net follows from the rest
                    continue
                e, mm = 0, m
                while mm % p == 0:
                    mm //= p
                    e += 1
                prod *= sum(1 for b in rows if b[2][i] == e) / len(rows)
            exp_total += len(rows) * prod
            if len(rows) * prod >= 0.05:
                parts.append(f"k={m}:{len(rows) * prod:.2f}")
        print(f"  expected MPFNs by exact multiplier signature: {exp_total:.2f} ({' '.join(parts)})")
        if later:
            lp = 1.0
            for i, p in enumerate(primes):
                lo, hi = TARGET.get(p, (0, 0))
                lp *= sum(1 for nets, _ in later if lo <= nets[i] <= hi) / len(later)
            print(f"  later states: product of per-prime on-target rates {lp:.2e}, x {len(later)} = {len(later) * lp:.2f} "
                  f"expected MPFNs; per prime " + " ".join(
                      f"{p}:{sum(1 for nets, _ in later if TARGET.get(p, (0, 0))[0] <= nets[i] <= TARGET.get(p, (0, 0))[1]) / len(later):.3f}"
                      for i, p in enumerate(primes)))

    if traj:
        print("\nTrajectories: chance the first wac-a-mole call of the leaf balances, from a state with k moles out")
        for k2 in sorted({k for k, _ in traj}):
            table = defaultdict(lambda: [0, 0])
            for key, pts in traj.items():
                if key[0] != k2 or key not in ends:
                    continue
                ok, used = ends[key]
                for step, moles, *_ in pts:
                    if step >= used and not ok:
                        continue
                    bucket = (0 if step < 100 else 1 if step < 1000 else 2, min(moles, 12))
                    table[bucket][0] += 1
                    table[bucket][1] += ok
            print(f"  2^{k2}: rows = moles out, columns = step <100, 100-999, 1000+ : P(balance) [n]")
            for m in range(0, 13):
                cells = []
                for s in range(3):
                    n, ok = table[(s, m)]
                    cells.append(f"{ok / n:7.4f} [{n:6d}]" if n else f"{'':16}")
                print(f"    {m:2d}{'+' if m == 12 else ' '} " + "  ".join(cells))


if __name__ == "__main__":
    main()
