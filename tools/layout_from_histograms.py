"""Rebuild layout10's membership from histogram data (effective LO..HI).
wac: keep search primes and wac words; swap a non-search wac prime for a semi doubled >= 1.5x as often (and >= 3
points more), weakest wac for strongest semi, in the swapped prime's existing field width.
semis: every other prime ranked by doubled rate, filling the 6 semi words; the most-doubled get 4 bits (at least
all with P(power >= 5) >= 1e-4), the rest 3;
398581 2 bits (special).  usage: layout_from_histograms.py OUT [LO HI]  (wac words from $L10BASE or configs/layouts/layout10.txt; runs/*/histogram.txt)"""
import sys, glob, collections
from semirank import table
OUT = sys.argv[1]; LO, HI = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (190, 300)
L10 = __import__("os").environ.get("L10BASE") or str(__import__("pathlib").Path(__file__).resolve().parent.parent / "configs" / "layouts" / "layout10.txt")
files = glob.glob(r"C:/Users/george/multip/runs/*/histogram.txt")
t, N = table(LO, HI, files); d = lambda q: t.get(q, (0, 0, 0, 0))[1]
# P(power >= 5) for small primes (H lines); mediums have no power histogram -> use doubled rate as a proxy
tail = collections.defaultdict(collections.Counter)
for f in files:
    eff = None
    for l in open(f):
        a = l.split()
        if not a: continue
        if a[0].startswith('2^'): eff = int(a[2])
        elif a[0] == 'H' and LO <= eff <= HI:
            for j, x in enumerate(map(int, a[2:])): tail[int(a[1])][j] += x
def p5(q):
    c = tail.get(q)
    if not c: return 0.0
    s = sum(c.values()); return sum(v for j, v in c.items() if j >= 5) / s
wac, semi = [], []
for l in open(L10):
    a = l.split('#')[0].split()
    if a and a[0] == 'wac': wac.append([[int(p), int(b)] for p, b in (f.split(':') for f in a[1:])])
    if a and a[0] == 'semi': semi += [int(f.split(':')[0]) for f in a[1:]]
SEARCH = {2, 3, 5, 7, 11, 13, 19, 17, 23}
swaps = []
while True:
    cand = [(d(p), wi, fi) for wi, w in enumerate(wac) for fi, (p, b) in enumerate(w) if p not in SEARCH]
    dw, wi, fi = min(cand); s = max(semi, key=d)
    if d(s) >= 1.5 * dw and d(s) - dw >= 0.03:
        old = wac[wi][fi][0]; wac[wi][fi][0] = s; semi.remove(s); semi.append(old); swaps.append((old, s))
    else: break
inl = {p for w in wac for p, _ in w}
pool = sorted((q for q in t if q not in inl and q > 2 and q != 398581), key=d, reverse=True)
need4 = lambda q: p5(q) >= 1e-4 or (q not in tail and d(q) >= 0.05)
# 6 semi words of 64 bits, 398581 takes 2: n semis with F 4-bit fields, 3n + F = 382.  Most semis such that the
# 4-bit fields cover every prime that needs one; the 4-bit fields go to the most-doubled semis.
import itertools
for n in range(130, 0, -1):
    F = 382 - 3 * n; chosen = pool[:n]
    if F < 0: continue
    four = set(q for q in chosen if need4(q))
    if len(four) > F: continue
    for q in chosen:
        if len(four) >= F: break
        four.add(q)
    break
width = lambda q: 4 if q in four else 3
# per-word 4-bit counts a_i with 4a+3b = 62 (word 0) or 64
opts = [[a for a in range(0, 16) if (62 - 4 * a) % 3 == 0 and 62 - 4 * a >= 0]] + [[a for a in range(0, 17) if (64 - 4 * a) % 3 == 0 and 64 - 4 * a >= 0]] * 5
A = next(c for c in itertools.product(*opts) if sum(c) == F)
B = [(62 - 4 * A[0]) // 3] + [(64 - 4 * a) // 3 for a in A[1:]]
fq = [q for q in chosen if q in four]; tq = [q for q in chosen if q not in four]
words = [[(398581, 2)]] + [[] for _ in range(5)]
# deal round-robin in rank order so the words get similar mixes
for q in fq:
    i = next(i for i in sorted(range(6), key=lambda i: sum(1 for f in words[i] if f[1] == 4)) if sum(1 for f in words[i] if f[1] == 4) < A[i])
    words[i].append((q, 4))
for q in tq:
    i = next(i for i in sorted(range(6), key=lambda i: sum(1 for f in words[i] if f[1] == 3)) if sum(1 for f in words[i] if f[1] == 3) < B[i])
    words[i].append((q, 3))
assert all(sum(b for _, b in w) == 64 for w in words)
for w in words: w.sort(key=lambda f: -f[1])
nsemi = sum(len(w) for w in words)
dropped = [q for q in semi if q not in chosen and q != 398581]; added = [q for q in chosen if q not in semi]
with open(OUT, 'w') as f:
    f.write(f"# 10-word layout: layout10's wac words with {', '.join(f'{a}->{b}' for a, b in swaps)} (wac primes doubled least\n"
            f"# swapped for the semis doubled most), semis = the next {nsemi} primes by doubled rate at effective {LO}..{HI}\n"
            f"# (Nov 2026 histograms), the most-doubled semis 4 bits (all with P(power >= 5) >= 1e-4); 398581 2 bits; {len(inl) + nsemi} small primes.\n")
    for w in wac: f.write("wac " + " ".join(f"{p}:{b}" for p, b in w) + "\n")
    for w in words: f.write("semi " + " ".join(f"{p}:{b}" for p, b in w) + "\n")
print("wac swaps:", swaps)
print("semis", nsemi, "added:", " ".join(f"{q}:{100*d(q):.2f}" for q in added))
print("dropped to medium:", " ".join(f"{q}:{100*d(q):.2f}" for q in dropped))
print("last semi doubled %.3f%%, best medium %.3f%%" % (100 * min(d(q) for q in chosen), 100 * d(pool[len(chosen)])))
print("4+-bit:", " ".join(f"{q}:{w}" for w in words for q, w in w if w > 3))
