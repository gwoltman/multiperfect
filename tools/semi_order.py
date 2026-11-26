#!/usr/bin/env python3
"""Reorder a layout's semi-small primes among its semi words so that a semi whose sigma chains disrupt another
semi's net is fixed before it.

work_on_semis fixes the semi words from the last one down, so a semi q whose fix changes the net of semi p goes in a
later word than p (in the same word the order is random).  Edges q -> p, by which sigma factors a fix of q changes:

  rule 1  p | q + 1        (e.g. q = 2p - 1): changed by the 0<->1, 1<->2, 2<->3 fixes   (weight 3)
  rule 2  p | q^2 + q + 1                    changed by the 1<->2, 2<->3 fixes           (weight 2)
  rule 3  p | q^2 + 1                        changed by the 2<->3, 3<->4 fixes           (weight 1, soft)

Rules 1 and 2 are hard constraints (word(q) > word(p)); a semi on none of their edges is a free agent, placed by
rule 3 where it has a rule-3 edge and anywhere otherwise.  Membership, field widths and the wac words are kept; the
semi words stay exactly full.  Within a word, fields keep the input layout's order.

Usage: semi_order.py IN_LAYOUT OUT_LAYOUT
"""

import sys
from collections import defaultdict


def read_layout(path):
    header, words = [], []
    for line in open(path):
        body = line.split('#')[0].split()
        if not body:
            if not words: header.append(line.rstrip('\n'))
            continue
        words.append((body[0], [(int(t.split(':')[0]), int(t.split(':')[1])) for t in body[1:]]))
    return header, words


def edges(semis, rule):
    f = {1: lambda q: q + 1, 2: lambda q: q * q + q + 1, 3: lambda q: q * q + 1}[rule]
    return [(q, p) for q in semis for p in semis if p != q and f(q) % p == 0]


def main():
    inp, out = sys.argv[1], sys.argv[2]
    header, words = read_layout(inp)
    semi_words = [i for i, (c, _) in enumerate(words) if c == 'semi']
    W = len(semi_words)
    width, order = {}, {}
    for i in semi_words:
        for p, b in words[i][1]:
            width[p] = b; order[p] = len(order)
    semis = sorted(width)
    hard = set(edges(semis, 1)) | set(edges(semis, 2))
    soft = [e for e in edges(semis, 3) if e not in hard]
    succ, pred = defaultdict(set), defaultdict(set)
    for q, p in hard: succ[q].add(p); pred[p].add(q)

    # Longest paths down (to the disrupted) and up (to the disruptors): word(q) in [down(q), W-1-up(q)]
    memo = {}
    def longest(u, nbr, seen=()):
        if u in seen: sys.exit(f"cycle through {u}")
        key = (u, id(nbr))
        if key not in memo: memo[key] = max((1 + longest(v, nbr, seen + (u,)) for v in nbr[u]), default=0)
        return memo[key]
    constrained = sorted({x for e in hard for x in e})
    down = {u: longest(u, succ) for u in constrained}
    up = {u: longest(u, pred) for u in constrained}
    if max(down.values()) >= W: sys.exit(f"a chain needs {max(down.values()) + 1} words, only {W}")

    s_succ, s_pred = defaultdict(set), defaultdict(set)
    for q, p in soft: s_succ[q].add(p); s_pred[p].add(q)
    free = [p for p in semis if p not in constrained]
    rule3 = [u for u in free if s_succ[u] | s_pred[u]]
    rest = [u for u in free if u not in rule3]
    count = lambda b: sum(1 for p in semis if width[p] == b)
    n4, n2 = count(4), count(2)
    if count(3) + n4 + n2 != len(semis) or n2 > 1: sys.exit("widths must be 3 or 4 bits, plus at most one 2-bit field")

    def place(A, tw):
        """Place every semi given each word's number of 4-bit fields A[w] and the word tw holding the 2-bit field.
        Returns (word map, rule-3 edges satisfied) or None."""
        slots = [{4: A[w], 2: int(w == tw), 3: (64 - 4 * A[w] - 2 * (w == tw)) // 3} for w in range(W)]
        word = {}
        def put(u, cands):
            cands = [w for w in cands if slots[w][width[u]]]
            if not cands: return False
            w = max(cands, key=lambda w: (slots[w][width[u]], sum(slots[w].values()), -w))
            word[u] = w; slots[w][width[u]] -= 1; return True
        # The disrupted before their disruptors (by longest path down), each in the roomiest word in
        # [above its placed successors, W-1-up]: the range is never empty, since up[u] words stay free above it
        for u in sorted(constrained, key=lambda u: (down[u], (W - 1 - up[u]) - down[u], order[u])):
            lo = max([down[u]] + [word[v] + 1 for v in succ[u]])
            if not put(u, range(lo, W - up[u])): return None
        # Free agents: rule-3 edges to placed semis set a preferred range (tightest first), then the rest
        def pref(u):
            lo = max([0] + [word[v] + 1 for v in s_succ[u] if v in word])
            hi = min([W - 1] + [word[v] - 1 for v in s_pred[u] if v in word])
            return lo, hi
        for u in sorted(rule3, key=lambda u: (width[u] == 3, pref(u)[1] - pref(u)[0], order[u])):
            lo, hi = pref(u)
            if not (put(u, range(lo, hi + 1)) or put(u, range(W))): return None
        for u in sorted(rest, key=lambda u: (width[u] == 3, order[u])):
            if not put(u, range(W)): return None
        return word, sum(word[q] > word[p] for q, p in soft)

    # Each word's 4-bit count a needs 64 - 4a (- 2 with the 2-bit field) divisible by 3; try the splits, most even first
    def splits(w, left, tw):
        if w == W:
            if left == 0: yield ()
            return
        for a in range(0, left + 1):
            if (64 - 4 * a - 2 * (w == tw)) % 3 == 0 and 64 - 4 * a - 2 * (w == tw) >= 0:
                for r in splits(w + 1, left - a, tw): yield (a,) + r
    combos = [(A, tw) for tw in (range(W) if n2 else [-1]) for A in splits(0, n4, tw)]
    combos.sort(key=lambda c: max(c[0]) - min(c[0]))
    best = None
    for A, tw in combos[:3000]:
        r = place(A, tw)
        if r and (best is None or r[1] > best[1]): best = r
    if best is None: sys.exit("no exact packing satisfies rules 1 and 2")
    word = best[0]
    soft_ok = soft_bad = 0
    free_bits = [64 - sum(width[p] for p in semis if word[p] == k) for k in range(W)]
    if any(free_bits): sys.exit(f"words not exactly full: free bits {free_bits}")
    for q, p in soft:
        if q in word and p in word:
            soft_ok += word[q] > word[p]; soft_bad += word[q] <= word[p]
    bad = [(q, p) for q, p in hard if word[q] <= word[p]]
    assert not bad, bad

    new_words = list(words)
    for k, i in enumerate(semi_words):
        new_words[i] = ('semi', sorted(((p, width[p]) for p in semis if word[p] == k), key=lambda f: order[f[0]]))
    with open(out, 'w') as f:
        f.write("# Semis ordered by tools/semi_order.py: a semi whose fix\n"
                "# disrupts another semi's net is in a later word (work_on_semis fixes the last word first).  Rule 1:\n"
                "# p | q+1 (e.g. q = 2p-1), rule 2: p | q^2+q+1 (hard); rule 3: p | q^2+1 (placing free agents).\n")
        for line in header:
            if not any(k in line for k in ('semi_order.py', "disrupts another semi's net", 'rule 2: p | q^2+q+1')):
                f.write(line + '\n')
        for c, fields in new_words:
            f.write(c + ' ' + ' '.join(f"{p}:{b}" for p, b in fields) + '\n')
    print(f"{len(semis)} semis: {len(constrained)} on {len(hard)} rule-1/2 edges (all satisfied), "
          f"{len(free)} free agents ({len(rule3)} with rule-3 edges)")
    print(f"rule-3 edges satisfied {soft_ok}, not {soft_bad}")
    for k in range(W):
        ps = [p for p in semis if word[p] == k]
        print(f"  semi word {k + 1}: {len(ps)} primes, {sum(1 for p in ps if p in constrained)} constrained, "
              f"{sum(width[p] for p in ps)} bits")


if __name__ == '__main__':
    main()
