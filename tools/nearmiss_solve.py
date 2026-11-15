#!/usr/bin/env python3
"""Try to repair mpfn's near misses exactly with a CP-SAT solver (OR-Tools).

mpfn writes the final state of wac-a-mole runs that came close to an MPFN with NearMissLog=<file> (NearMissMax sets
how close).  Each line holds the power of 2, the search-prime powers, the powers of the other small primes, the medium
primes mpfn raised above one, and the net powers of the small primes.

For each near miss this script
  1. rebuilds the state from the sigma chains (chains168.db) and checks it reproduces mpfn's net powers, which
     validates the model below;
  2. builds an integer model of the same leaf: the power of 2 and the search primes stay fixed; the chosen small
     primes ("free") may take any power that has a sigma chain; the others keep their near-miss power.  A medium
     prime's power is the number of chains that generate it, and powers above one use the differenced chains, exactly
     as mpfn's work_on_queue does.  Every small prime must balance, except 2..17, which may be positive (the
     multiplier).  The objective is to change as few small-prime powers as possible;
  3. reports FEASIBLE (an MPFN within the model), INFEASIBLE (no MPFN in this leaf with these primes free, using
     only the chain data), or UNKNOWN (time limit);
  4. checks any solution with exact arithmetic: sigma(n) / n must be an integer.

The model only knows the primes and powers in chains168.db, like mpfn itself; big primes are assumed to occur once
(the exact check catches it if not).

Usage: nearmiss_solve.py NEARMISS_FILE [--chains data/chains168.db] [--free all|out|out+N] [--free-search]
                         [--time 20] [--limit N] [--workers 8] [--known data/mpfn.srt]
"""

import argparse
import random
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

from ortools.sat.python import cp_model

ROOT = Path(__file__).resolve().parent.parent


def isprime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def small_primes():
    """The 168 small primes in mpfn's ID order (prime_database::prime_database)."""
    ids = [2]

    def rng(a, b):
        ids.extend(p for p in range(a, b + 1, 2) if isprime(p))

    rng(3, 23); rng(37, 43); rng(29, 31); rng(47, 67); rng(79, 97); rng(71, 73); rng(101, 137); rng(163, 167)
    ids.append(179)
    rng(139, 157); rng(191, 193)
    ids += [199, 173, 181, 197, 211]
    rng(229, 239); rng(223, 227)
    ids += [263, 277]
    rng(241, 257)
    ids += [281, 307, 337, 379]
    rng(269, 271); rng(283, 293); rng(311, 331); rng(347, 373); rng(383, 787); rng(809, 853)
    ids += [859, 877, 881, 911, 919, 937, 941, 953, 991, 1093, 1129, 1171, 1201, 1279, 1723, 1801, 1861, 1873, 3121,
            3541, 3833, 5419]
    assert len(ids) == 168 and len(set(ids)) == 168, len(ids)
    return ids


SMALL = small_primes()
SMALL_SET = set(SMALL)
MULTIPLIER_PRIMES = set(SMALL[:7])          # IDs 0..6: 2,3,5,7,11,13,17 may have a positive net power


class Chain:
    __slots__ = ("small", "med", "big")

    def __init__(self):
        self.small = Counter()
        self.med = Counter()
        self.big = Counter()


def load_chains(path):
    chains = {}
    cur = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith("Sig("):
                head, _, rest = line.partition(":")
                p, e = head[4:-1].split(",")
                cur = chains[(int(p), int(e))] = Chain()
                for tok in rest.strip().split("."):
                    if not tok:
                        continue
                    q, _, k = tok.partition("^")
                    cur.small[int(q)] += int(k) if k else 1
            elif line.startswith("Med:"):
                for tok in line[4:].strip().split("."):
                    cur.med[int(tok)] += 1
            elif line.startswith("Big:"):
                for tok in line[4:].strip().split("."):
                    cur.big[int(tok)] += 1
    powers = defaultdict(list)
    for (p, e) in chains:
        powers[p].append(e)
    for p in powers:
        powers[p].sort()
    return chains, powers


def small_vec(chains, p, e):
    """Net small powers added by p^e's chain (for a small prime, including -e for p itself)."""
    if e == 0:
        return Counter()
    v = Counter(chains[(p, e)].small)
    if p in SMALL_SET:
        v[p] -= e
    return v


def medium_diff(chains, q, k):
    """Small powers, medium counts and big counts of medium q^k's chain less k times q^1's (as mpfn stores them)."""
    c, c1 = chains[(q, k)], chains[(q, 1)]
    s = Counter(c.small); m = Counter(c.med); b = Counter(c.big)
    for x, v in c1.small.items(): s[x] -= k * v
    for x, v in c1.med.items(): m[x] -= k * v
    for x, v in c1.big.items(): b[x] -= k * v
    return s, m, b


def parse_line(line):
    f = line.rstrip("\n").split(";")
    st = dict(two=int(f[0]), result=int(f[1]), score=int(f[2]), need=int(f[3]), semis_out=int(f[4]),
              conflicted=int(f[5]), deficit=int(f[6]))
    powers = {2: st["two"]}
    search = []
    for sec in f[7:10]:
        for tok in sec[1:].split():
            p, e = tok.split("^")
            if sec[0] == "S":
                search.append(int(p))
            if sec[0] in "SW":
                powers[int(p)] = int(e)
    st["powers"] = powers
    st["search"] = search
    st["medium_above_one"] = {int(t.split("^")[0]): int(t.split("^")[1]) for t in f[9][1:].split()}
    st["net"] = Counter({int(t.split(":")[0]): int(t.split(":")[1]) for t in f[10][1:].split()})
    return st


def rebuild(chains, powers):
    """Medium powers (to a fixed point, like work_on_queue) and net small powers for the given small-prime powers."""
    base = Counter()
    net = Counter()
    for p, e in powers.items():
        if e:
            net.update(small_vec(chains, p, e))
            base.update(chains[(p, e)].med)
    k = {}
    for _ in range(200):
        count = Counter(base)
        for q, kq in k.items():
            _, m, _ = medium_diff(chains, q, kq)
            count.update(m)
        newk = {q: c for q, c in count.items() if c >= 2}
        if newk == k:
            break
        if any((q, c) not in chains for q, c in newk.items()):
            return None, None, count       # a medium power without a chain: mpfn would fail here too
        k = newk
    else:
        return None, None, count
    for q, kq in k.items():
        s, _, _ = medium_diff(chains, q, kq)
        net.update(s)
    return k, Counter({p: v for p, v in net.items() if v}), count


def net_equal(a, b):
    keys = set(a) | set(b)
    return all(a.get(x, 0) == b.get(x, 0) for x in keys)


def solve(chains, cpowers, st, free, args):
    """Build and solve the model.  Returns (status name, solution powers or None, model size)."""
    m = cp_model.CpModel()
    powers = st["powers"]
    net = defaultdict(list)          # small prime -> [(coef, var)] ; constants under key None
    const = Counter()
    medcount = defaultdict(list)     # medium prime -> [(coef, var)]
    medconst = Counter()
    x = {}
    changed = []
    hint_k, _, hint_count = rebuild(chains, powers)
    hint_k = {q: c for q, c in hint_count.items() if c >= 1}
    for p in SMALL:
        e0 = powers.get(p, 0)
        if p not in free:
            if e0:
                const.update(small_vec(chains, p, e0))
                medconst.update(chains[(p, e0)].med)
            continue
        opts = [0] + [e for e in cpowers.get(p, []) if e > 0]
        if args.max_power_change is not None:
            opts = [e for e in opts if abs(e - e0) <= args.max_power_change or e == 0]
        vs = []
        for e in opts:
            v = m.NewBoolVar(f"x{p}_{e}")
            x[(p, e)] = v
            vs.append(v)
            if e:
                for t, c in small_vec(chains, p, e).items():
                    net[t].append((c, v))
                for q, c in chains[(p, e)].med.items():
                    medcount[q].append((c, v))
            if e != e0:
                changed.append(v)
            m.AddHint(v, e == e0)
        m.AddExactlyOne(vs)
    # Medium primes: closure of everything reachable
    todo = list(set(medcount) | set(medconst))
    seen = set()
    z = {}
    while todo:
        q = todo.pop()
        if q in seen:
            continue
        seen.add(q)
        for kq in cpowers.get(q, []):
            if kq < 2:
                continue
            _, mm, _ = medium_diff(chains, q, kq)
            for r in mm:
                if r not in seen:
                    todo.append(r)
    for q in seen:
        ks = [0, 1] + [k for k in cpowers.get(q, []) if k >= 2]
        vs = []
        for kq in ks:
            v = m.NewBoolVar(f"z{q}_{kq}")
            z[(q, kq)] = v
            vs.append(v)
            if kq >= 2:
                s, mm, _ = medium_diff(chains, q, kq)
                for t, c in s.items():
                    if c:
                        net[t].append((c, v))
                for r, c in mm.items():
                    if c:
                        medcount[r].append((c, v))
        m.AddExactlyOne(vs)
    for (q, kq), v in z.items():
        m.AddHint(v, kq == hint_k.get(q, 0))
    for q in seen:
        ks = [kq for (qq, kq) in z if qq == q]
        m.Add(sum(kq * z[(q, kq)] for kq in ks if kq) ==
              sum(c * v for c, v in medcount.get(q, [])) + medconst.get(q, 0))
    for t in SMALL:
        expr = sum(c * v for c, v in net.get(t, [])) + const.get(t, 0)
        if t in MULTIPLIER_PRIMES:
            m.Add(expr >= 0)
        else:
            m.Add(expr == 0)
    m.Minimize(sum(changed))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = args.time
    solver.parameters.num_workers = args.workers
    status = solver.Solve(m)
    name = solver.StatusName(status)
    size = (len(x), len(z))
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = {p: e for p, e in powers.items() if p not in free}
        for (p, e), v in x.items():
            if solver.Value(v) and e:
                sol[p] = e
        meds = {q: kq for (q, kq), v in z.items() if solver.Value(v) and kq}
        return name, (sol, meds, int(solver.ObjectiveValue())), size
    return name, None, size


def sigma_check(chains, sol, meds):
    """Exact check.  Returns (k or None, factorization string, problems)."""
    primes = Counter()
    bigs = Counter()
    for p, e in sol.items():
        if e:
            primes[p] = e
            bigs.update(chains[(p, e)].big)
    for q, kq in meds.items():
        primes[q] = kq
        if kq >= 2:
            _, _, b = medium_diff(chains, q, kq)
            bigs.update(b)
    problems = []
    for b, c in bigs.items():
        if c > 1:
            problems.append(f"big prime {b} occurs {c} times")
        if c == 1:
            primes[b] = 1
    n = 1
    s = 1
    for p, e in primes.items():
        n *= p ** e
        s *= (p ** (e + 1) - 1) // (p - 1)
    k = s // n if s % n == 0 else None
    fact = " ".join(f"{p}.{e}" if e > 1 else f"{p}" for p, e in sorted(primes.items()))
    return k, fact, problems


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("nearmiss")
    ap.add_argument("--chains", default=str(ROOT / "data" / "chains168.db"))
    ap.add_argument("--known", default=str(ROOT / "data" / "mpfn.srt"))
    ap.add_argument("--free", default="all", help="all | out | out+N (out-of-balance primes plus N random others)")
    ap.add_argument("--free-search", action="store_true", help="also free the search primes (not 2)")
    ap.add_argument("--max-power-change", type=int, default=None)
    ap.add_argument("--time", type=float, default=20.0)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--check-only", action="store_true", help="only check the model against mpfn's net powers")
    ap.add_argument("--select", default="", help="only lines with result=0 / result=1 (e.g. result=1)")
    args = ap.parse_args()

    chains, cpowers = load_chains(args.chains)
    known = set()
    if Path(args.known).exists():
        for line in open(args.known):
            known.add(" ".join(line.split()))
    rnd = random.Random(args.seed)
    tally = Counter()
    t0 = time.time()
    lines = [l for l in open(args.nearmiss) if l.strip()]
    if args.select:
        key, val = args.select.split("=")
        lines = [l for l in lines if str(parse_line(l)[key]) == val]
    if args.limit:
        lines = lines[: args.limit]
    for i, line in enumerate(lines):
        st = parse_line(line)
        k, net, _ = rebuild(chains, st["powers"])
        valid = k is not None and net_equal(net, st["net"])
        consistent = st["result"] == 1 and not st["conflicted"]
        if consistent:
            tally["checked"] += 1
            tally["model_matches" if valid else "MODEL_MISMATCH"] += 1
        if args.check_only:
            continue
        fixed = {2} | (set() if args.free_search else set(st["search"]))
        if args.free == "all":
            free = {p for p in SMALL if p not in fixed}
        else:
            out = {p for p, v in st["net"].items() if p in SMALL_SET and p not in fixed and v != 0}
            # also the primes whose chains generate an out-of-balance prime
            free = set(out)
            extra = int(args.free.split("+")[1]) if "+" in args.free else 0
            others = [p for p in SMALL if p not in fixed and p not in free]
            free |= set(rnd.sample(others, min(extra, len(others))))
        t1 = time.time()
        status, sol, size = solve(chains, cpowers, st, free, args)
        dt = time.time() - t1
        tally[status] += 1
        msg = (f"[{i+1}/{len(lines)}] 2^{st['two']} result={st['result']} deficit={st['deficit']} "
               f"conflicted={st['conflicted']} model={'ok' if valid else ('MISMATCH' if consistent else 'n/a')} "
               f"free={len(free)} vars={size} -> {status} in {dt:.1f}s")
        if sol:
            powers, meds, changes = sol
            kk, fact, problems = sigma_check(chains, powers, meds)
            new = "known" if fact in known else "NEW?"
            msg += f", {changes} powers changed, sigma/n={kk} {new}"
            if problems:
                msg += f" ({'; '.join(problems)})"
            tally["verified" if kk and not problems else "bad_solution"] += 1
            if kk and not problems:
                tally["new?" if new == "NEW?" else "known"] += 1
                msg += "\n    " + f"{kk}|" + fact
        print(msg, flush=True)
    print(f"\n{dict(tally)}  ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
