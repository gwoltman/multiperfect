"""Per-prime present / doubled rates at the medium-prime checks, from HistogramFile blocks.

Mediums: M p n1 n2 (generated >= once in n1 samples, >= twice in n2).  Small primes: H p c0 c1 ... (power histogram).
Rates are averaged over blocks (each 2^k weighted equally) within an effective-power range.
usage: semirank.py LO HI [histogram files...]   (default: every runs/*/histogram.txt)
"""
import glob, sys, collections

def blocks(files):
    for f in files:
        cur = None
        for l in open(f):
            a = l.split()
            if not a: continue
            if a[0].startswith('2^'):
                if cur: yield cur
                cur = dict(k=int(a[0][2:]), eff=int(a[2]), S=int(a[4]), rate={}, kind={}, file=f)
            elif a[0] == 'M':
                q, n1, n2 = int(a[1]), int(a[2]), int(a[3])
                cur['rate'][q] = (n1 / cur['S'], n2 / cur['S']); cur['kind'][q] = 'M'
            elif a[0] == 'H':
                q = int(a[1]); c = list(map(int, a[2:])); s = sum(c)
                if s: cur['rate'][q] = ((s - c[0]) / s, (s - c[0] - (c[1] if len(c) > 1 else 0)) / s); cur['kind'][q] = 'S'
        if cur: yield cur

def table(lo, hi, files):
    bl = [b for b in blocks(files) if lo <= b['eff'] <= hi]
    # a 2^k can appear in several files (reruns, layouts): keep each (file, k) block
    pres, dbl, n = collections.Counter(), collections.Counter(), collections.Counter()
    always = collections.Counter()
    for b in bl:
        for q, (p1, p2) in b['rate'].items():
            if b['kind'][q] == 'M' and p1 >= 0.999999: always[q] += 1; continue   # a factor of sigma(2^k): skip
            pres[q] += p1; dbl[q] += p2; n[q] += 1
    N = len(bl)
    # primes missing from a block were generated 0 times there (mediums) -> rate 0
    return {q: (pres[q] / N, dbl[q] / N, n[q], always[q]) for q in n}, N

if __name__ == '__main__':
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    files = sys.argv[3:] or glob.glob(r"C:/Users/george/multip/runs/*/histogram.txt")
    t, N = table(lo, hi, files)
    print(f"{N} blocks, effective {lo}..{hi}")
    for q, (p1, p2, n, a) in sorted(t.items(), key=lambda kv: -kv[1][1])[:60]:
        print(f"{q:9d} present {100*p1:7.3f}%  doubled {100*p2:7.3f}%  blocks {n}  sigma-factor {a}")
