#!/usr/bin/env python3
"""Analyze a LeafLog CSV (one line per wac-a-mole run).

Reports
  * how many runs balanced the middle primes and how many steps they needed,
  * for early stopping at a checkpoint (100, 300, 1000 steps) when the score or the number of primes still needing
    work is above a threshold: the share of balanced runs that would be lost and of wac-a-mole steps saved,
  * how well each leaf feature (known before wac-a-mole starts) ranks the runs that balance: AUC, where 0.5 is no
    better than chance and 1.0 is perfect.  AUC < 0.5 means a lower value predicts balancing.

Usage: leaf_analysis.py LEAVES.csv
"""

import csv
import sys


def auc(values, labels):
    """Probability that a random positive has a higher value than a random negative (ties count half)."""
    pairs = sorted(zip(values, labels))
    pos = sum(labels)
    neg = len(labels) - pos
    if not pos or not neg:
        return float("nan")
    rank_sum, i = 0.0, 0
    while i < len(pairs):
        j = i
        while j < len(pairs) and pairs[j][0] == pairs[i][0]:
            j += 1
        avg_rank = (i + j + 1) / 2          # 1-based average rank of the tie group
        rank_sum += avg_rank * sum(l for _, l in pairs[i:j])
        i = j
    return (rank_sum - pos * (pos + 1) / 2) / (pos * neg)


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    with open(sys.argv[1], newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        col = {name: i for i, name in enumerate(header)}
        rows = [list(map(int, r)) for r in reader]
    n = len(rows)
    bal = [r[col["balanced"]] for r in rows]
    steps = [r[col["steps"]] for r in rows]
    nb = sum(bal)
    total_steps = sum(steps)
    print(f"{n:,} wac-a-mole runs, {nb:,} balanced ({100 * nb / n:.2f}%), "
          f"{sum(r[col['mpfns']] for r in rows)} MPFNs; {total_steps:,} steps ({total_steps / n:.0f} per run)")

    bsteps = sorted(s for s, b in zip(steps, bal) if b)
    if bsteps:
        q = lambda f: bsteps[min(len(bsteps) - 1, int(f * len(bsteps)))]
        print(f"steps used by balanced runs: median {q(0.5)}, 90% {q(0.9)}, 99% {q(0.99)}, max {bsteps[-1]}")
        for t in (100, 300, 1000):
            print(f"  balanced by step {t}: {100 * sum(1 for s in bsteps if s <= t) / nb:.1f}%")

    print("\nearly stopping: stop at checkpoint T if the value there is >= threshold")
    print("  (balanced runs that ended before T are never stopped)")
    print(f"  {'rule':28} {'balanced lost':>14} {'steps saved':>12}")
    for t in (50, 100, 200, 300, 500, 1000):
        lost = sum(1 for b, s in zip(bal, steps) if b and s > t)
        saved = sum(s - t for s in steps if s > t)
        print(f"  {'stop every run at ' + str(t):28} {100 * lost / max(nb, 1):13.1f}% {100 * saved / total_steps:11.1f}%")
    for t in (100, 300, 1000):
        for kind in ("need", "score"):
            c = col[f"{kind}{t}"]
            values = sorted(set(r[c] for r in rows if r[c] >= 0))
            # a few thresholds spread over the observed values
            picks = sorted(set(values[int(f * (len(values) - 1))] for f in (0.5, 0.7, 0.85, 0.95))) if values else []
            for th in picks:
                lost = saved = 0
                for r, b, s in zip(rows, bal, steps):
                    v = r[c]
                    if v >= 0 and v >= th and s > t:      # still running at T and over the threshold
                        saved += s - t
                        lost += b
                print(f"  {kind}{t} >= {th:<17} {100 * lost / max(nb, 1):13.1f}% {100 * saved / total_steps:11.1f}%")

    print("\nleaf features (known before wac-a-mole) as predictors of balancing: AUC")
    features = [h for h in header if h in ("pow2_left", "score0", "need0", "wac_abs", "semis_out", "semis_abs",
                                           "conflicted", "medium_above_one") or h.startswith("net")]
    results = []
    columns = {h: [r[col[h]] for r in rows] for h in features}
    columns["sum |net search primes|"] = [sum(abs(r[col[h]]) for h in header if h.startswith("net")) for r in rows]
    for h, values in columns.items():
        if len(set(values)) < 2:
            results.append((-1.0, h, "constant"))
            continue
        a = auc(values, bal)
        results.append((abs(a - 0.5), h, f"{a:.3f}"))
    for _, h, a in sorted(results, key=lambda x: -x[0]):
        print(f"  {h:28} {a}")


if __name__ == "__main__":
    main()
