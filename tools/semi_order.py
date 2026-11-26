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

    word = {}
    free_bits = [64] * W
    # Place the disrupted before their disruptors (by longest path down), each in the roomiest word in
    # [above its placed successors, W-1-up]: the range is never empty, since up[u] words stay free above it
    for u in sorted(constrained, key=lambda u: (down[u], (W - 1 - up[u]) - down[u], order[u])):
        lo = max([down[u]] + [word[v] + 1 for v in succ[u]])
        hi = W - 1 - up[u]
        cands = [w for w in range(lo, hi + 1) if free_bits[w] >= width[u]]
        if not cands: sys.exit(f"no word for {u} in [{lo}, {hi}]")
        w = max(cands, key=lambda w: (free_bits[w], -w))
        word[u] = w; free_bits[w] -= width[u]

    # Free agents: rule-3 edges to placed semis set a preferred range; then fill every word exactly to 64 bits
    free = [p for p in semis if p not in word]
    s_succ, s_pred = defaultdict(set), defaultdict(set)
    for q, p in soft: s_succ[q].add(p); s_pred[p].add(q)
    def pref(u):
        lo = max([0] + [word[v] + 1 for v in s_succ[u] if v in word])
        hi = min([W - 1] + [word[v] - 1 for v in s_pred[u] if v in word])
        return lo, hi
    rule3 = [u for u in free if s_succ[u] | s_pred[u]]
    rest = [u for u in free if u not in rule3]
    soft_ok = soft_bad = 0
    # Exact fill: choose how many of the free agents that are not 3 bits wide each word takes, so that what is
    # left of every word is a multiple of 3 bits; then place the free agents, rule-3 ones in their preferred range
    odd = sorted((u for u in free if width[u] != 3), key=lambda u: (pref(u)[1] - pref(u)[0], order[u]))
    import itertools
    best = None
    for combo in itertools.product(range(W), repeat=len(odd)) if len(odd) <= 8 else ():
        fb = list(free_bits)
        for u, w in zip(odd, combo): fb[w] -= width[u]
        if all(b >= 0 and b % 3 == 0 for b in fb):
            miss = sum(not (pref(u)[0] <= w <= pref(u)[1]) for u, w in zip(odd, combo) if u in rule3)
            score = (miss, max(fb) - min(fb))
            if best is None or score < best[0]: best = (score, combo)
    if best is None: sys.exit(f"cannot fill the words exactly ({len(odd)} free agents not 3 bits, free bits {free_bits})")
    for u, w in zip(odd, best[1]): word[u] = w; free_bits[w] -= width[u]
    slots = [b // 3 for b in free_bits]
    threes = [u for u in free if width[u] == 3]
    for u in sorted((u for u in threes if u in rule3), key=lambda u: (pref(u)[1] - pref(u)[0], order[u])):
        lo, hi = pref(u)
        cands = [w for w in range(W) if slots[w]]
        good = [w for w in cands if lo <= w <= hi]
        w = max(good or cands, key=lambda w: (slots[w], -w))
        word[u] = w; slots[w] -= 1
    for u in sorted((u for u in threes if u not in rule3), key=lambda u: order[u]):
        w = max(range(W), key=lambda w: (slots[w], -w))
        word[u] = w; slots[w] -= 1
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
        f.write(f"# {inp.replace(chr(92), '/').split('/')[-1]} with its semis reordered by tools/semi_order.py: a semi whose fix\n"
                "# disrupts another semi's net is in a later word (work_on_semis fixes the last word first).  Rule 1:\n"
                "# p | q+1 (e.g. q = 2p-1), rule 2: p | q^2+q+1 (hard); rule 3: p | q^2+1 (placing free agents).\n")
        for line in header:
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
