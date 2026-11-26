"""Build a layout's membership and widths from histogram data (effective LO..HI), then order its semis by the
semi_order.py rules.

wac: layout10's wac words (search primes kept).  With --extra-wac, one more wac word holds the most-doubled semis,
as many as the 64 wac IDs allow, each at least 4 bits; spare bits widen the most-doubled of them to 5 bits.  Then a
non-search wac prime is swapped for a semi doubled >= 1.5x as often (and >= 3 points more), weakest wac for strongest
semi, in the swapped prime's existing field width (this is how weak wac primes are demoted).
semis: every other prime ranked by doubled rate, filling the semi words; the most-doubled get 4 bits (at least all
with P(power >= 5) >= 1e-4), the rest 3; 398581 2 bits (special).  Primes that do not fit are mediums.

usage: layout_from_histograms.py OUT [LO HI] [--semi-words N] [--extra-wac]
       (wac words from $L10BASE or configs/layouts/layout10.txt; histograms from runs/*/histogram.txt)"""
import sys, os, glob, collections, itertools, argparse, subprocess
from pathlib import Path
from semirank import table

ap = argparse.ArgumentParser()
ap.add_argument("out"); ap.add_argument("lo", nargs="?", type=int, default=190); ap.add_argument("hi", nargs="?", type=int, default=300)
ap.add_argument("--semi-words", type=int, default=6); ap.add_argument("--extra-wac", action="store_true")
args = ap.parse_args()
OUT, LO, HI, SW = args.out, args.lo, args.hi, args.semi_words
HERE = Path(__file__).resolve().parent
L10 = os.environ.get("L10BASE") or str(HERE.parent / "configs" / "layouts" / "layout10.txt")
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
notes = []
if args.extra_wac:
    nwac = sum(len(w) for w in wac); k = min(64 - nwac, 16)
    top = sorted((q for q in semi if q != 398581), key=d, reverse=True)[:k]
    spare = 64 - 4 * k
    new = [[q, 5 if i < spare else 4] for i, q in enumerate(top)]
    wac.append(new); semi = [q for q in semi if q not in top]
    notes.append(f"a 5th wac word with the {k} most-doubled semis ({sum(b == 5 for _, b in new)} at 5 bits, the rest 4)")
swaps = []
while True:
    cand = [(d(p), wi, fi) for wi, w in enumerate(wac) for fi, (p, b) in enumerate(w) if p not in SEARCH]
    dw, wi, fi = min(cand); s = max(semi, key=d)
    if d(s) >= 1.5 * dw and d(s) - dw >= 0.03:
        old = wac[wi][fi][0]; wac[wi][fi][0] = s; semi.remove(s); semi.append(old); swaps.append((old, s))
    else: break
inl = {p for w in wac for p, _ in w}
assert len(inl) <= 64
pool = sorted((q for q in t if q not in inl and q > 2 and q != 398581), key=d, reverse=True)
need4 = lambda q: p5(q) >= 1e-4 or (q not in tail and d(q) >= 0.05)
# SW semi words of 64 bits, 398581 takes 2: n semis with F 4-bit fields, 3n + F = 64 SW - 2.  Most semis such that
# the 4-bit fields cover every prime that needs one; the 4-bit fields go to the most-doubled semis.
BITS = 64 * SW - 2
for n in range(BITS // 3, 0, -1):
    F = BITS - 3 * n; chosen = pool[:n]
    if F < SW + 1: continue		# 64 is not a multiple of 3: every word needs a 4-bit field (2 with 398581's)
    four = set(q for q in chosen if need4(q))
    if len(four) > F: continue
    for q in chosen:
        if len(four) >= F: break
        four.add(q)
    break
# per-word 4-bit counts a_i with 4a+3b = 62 (word 0) or 64
opts = [[a for a in range(0, 16) if (62 - 4 * a) % 3 == 0]] + [[a for a in range(0, 17) if (64 - 4 * a) % 3 == 0]] * (SW - 1)
A = next(c for c in itertools.product(*opts) if sum(c) == F)
B = [(62 - 4 * A[0]) // 3] + [(64 - 4 * a) // 3 for a in A[1:]]
fq = [q for q in chosen if q in four]; tq = [q for q in chosen if q not in four]
words = [[(398581, 2)]] + [[] for _ in range(SW - 1)]
cnt = lambda i, b: sum(1 for f in words[i] if f[1] == b)
for q in fq:
    words[next(i for i in sorted(range(SW), key=lambda i: cnt(i, 4)) if cnt(i, 4) < A[i])].append((q, 4))
for q in tq:
    words[next(i for i in sorted(range(SW), key=lambda i: cnt(i, 3)) if cnt(i, 3) < B[i])].append((q, 3))
assert all(sum(b for _, b in w) == 64 for w in words)
for w in words: w.sort(key=lambda f: -f[1])
nsemi = sum(len(w) for w in words)
dropped = [q for q in semi if q not in chosen and q != 398581]; added = [q for q in chosen if q not in semi]
if swaps: notes.append("wac swaps " + ", ".join(f"{a}->{b}" for a, b in swaps))
with open(OUT, 'w') as f:
    f.write(f"# {len(wac) + SW}-word layout from tools/layout_from_histograms.py (effective {LO}..{HI} histograms): layout10's wac words"
            + (", " + "; ".join(notes) if notes else "") + f";\n# semis = the next {nsemi} primes by doubled rate, the most-doubled 4 bits (all with P(power >= 5) >= 1e-4); "
            f"398581 2 bits; {len(inl) + nsemi} small primes.\n")
    for w in wac: f.write("wac " + " ".join(f"{p}:{b}" for p, b in w) + "\n")
    for w in words: f.write("semi " + " ".join(f"{p}:{b}" for p, b in w) + "\n")
for n in notes: print(n)
print("semis", nsemi, "added:", " ".join(f"{q}:{100*d(q):.2f}" for q in added))
print("dropped to medium:", " ".join(f"{q}:{100*d(q):.2f}" for q in dropped))
print("last semi doubled %.3f%%, best medium %.3f%%" % (100 * min(d(q) for q in chosen), 100 * d(pool[len(chosen)])))
print("4+-bit semis:", " ".join(f"{q}:{w}" for w in words for q, w in w if w > 3))
subprocess.run([sys.executable, str(HERE / "semi_order.py"), OUT, OUT], check=True)
