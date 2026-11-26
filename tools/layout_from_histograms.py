"""Rebuild layout10's membership from histogram data (effective LO..HI).
wac: keep search primes and wac words; swap a non-search wac prime for a semi doubled >= 1.5x as often (and >= 3
points more), weakest wac for strongest semi, in the swapped prime's existing field width.
semis: every other prime ranked by doubled rate, filling the 6 semi words; width 4 if P(power >= 5) >= 1e-4, else 3;
398581 2 bits (special).  usage: layout_from_histograms.py OUT [LO HI]  (reads configs/layouts/layout10.txt and runs/*/histogram.txt)"""
import sys, glob, collections
from semirank import table
OUT = sys.argv[1]; LO, HI = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (190, 300)
L10 = str(__import__("pathlib").Path(__file__).resolve().parent.parent / "configs" / "layouts" / "layout10.txt")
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
width = lambda q: 4 if p5(q) >= 1e-4 or (q not in tail and d(q) >= 0.05) else 3
words = [[(398581, 2)]] + [[] for _ in range(5)]; used = [2] + [0] * 5; chosen = []
for q in pool:          # place each in the emptiest word that fits
    w = width(q); i = min((i for i in range(6) if used[i] + w <= 64), key=lambda i: used[i], default=None)
    if i is None: break
    words[i].append((q, w)); used[i] += w; chosen.append(q)
spare = [64 - u for u in used]
for i in range(6):      # pad: widen the word's first 3-bit field with the highest P(power>=5)
    while spare[i]:
        j = max((j for j, (q, w) in enumerate(words[i]) if q != 398581), key=lambda j: (words[i][j][1] < 5, p5(words[i][j][0])))
        q, w = words[i][j]; words[i][j] = (q, w + 1); spare[i] -= 1
for w in words: w.sort(key=lambda f: -f[1])
nsemi = sum(len(w) for w in words)
dropped = [q for q in semi if q not in chosen and q != 398581]; added = [q for q in chosen if q not in semi]
with open(OUT, 'w') as f:
    f.write(f"# 10-word layout: layout10's wac words with {', '.join(f'{a}->{b}' for a, b in swaps)} (wac primes doubled least\n"
            f"# swapped for the semis doubled most), semis = the next {nsemi} primes by doubled rate at effective {LO}..{HI}\n"
            f"# (Nov 2026 histograms), 4 bits where P(power >= 5) >= 1e-4 (mediums: doubled >= 5%); 398581 2 bits; {len(inl) + nsemi} small primes.\n")
    for w in wac: f.write("wac " + " ".join(f"{p}:{b}" for p, b in w) + "\n")
    for w in words: f.write("semi " + " ".join(f"{p}:{b}" for p, b in w) + "\n")
print("wac swaps:", swaps)
print("semis", nsemi, "added:", " ".join(f"{q}:{100*d(q):.2f}" for q in added))
print("dropped to medium:", " ".join(f"{q}:{100*d(q):.2f}" for q in dropped))
print("last semi doubled %.3f%%, best medium %.3f%%" % (100 * min(d(q) for q in chosen), 100 * d(pool[len(chosen)])))
print("4+-bit:", " ".join(f"{q}:{w}" for w in words for q, w in w if w > 3))
print("4-bit by tail rule but 3:", [q for q in chosen if width(q) == 4 and all(not (x == q and b >= 4) for w in words for x, b in w)])
