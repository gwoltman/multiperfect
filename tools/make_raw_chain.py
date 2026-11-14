#!/usr/bin/env python3
"""Generate a raw sigma chain entry (the format of data/chains) for p^e.

    sigma(p,e) = <factorization of sigma(p^e)>
    \tfor q ===> <factorization of q + 1>      (one line per non-small prime q met)
    leaving ?

Each `for` line lets massage replace a non-small prime q by the factors of
sigma(q) = q + 1 without having to factor them itself.  Factoring uses
Miller-Rabin and Pollard-Brent rho, which is fine for the 20-40 digit numbers
in the database but not for arbitrary large sigma values.

Usage: make_raw_chain.py p e [p e ...]
"""

import math
import random
import sys

# Must match isSmallPrime() in src/chainbuild/massage.cpp.
SMALL_PRIME_LIMIT = 795
ADDITIONAL_SMALL_PRIMES = {809, 811, 821, 823, 827, 829, 839, 853, 859, 877, 881, 911, 919,
                           937, 941, 953, 991, 1093, 1129, 1171, 1201, 1279, 1723, 1801,
                           1861, 1873, 3121, 3541, 3833, 5419}


def is_small_prime(p):
    return p < SMALL_PRIME_LIMIT or p in ADDITIONAL_SMALL_PRIMES


def is_prime(n):
    if n < 2:
        return False
    bases = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)  # deterministic below 3.3e24
    for b in bases:
        if n % b == 0:
            return n == b
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    extra = [random.randrange(2, n - 1) for _ in range(20)] if n >= 3_317_044_064_679_887_385_961_981 else []
    for a in list(bases) + extra:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    if n % 2 == 0:
        return 2
    while True:
        y, c, m = random.randrange(1, n), random.randrange(1, n), 128
        g = r = q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n)
                k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if g != n:
            return g


def factor(n, out=None):
    out = {} if out is None else out
    for p in (2, 3, 5, 7, 11, 13):
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if is_prime(m):
            out[m] = out.get(m, 0) + 1
        else:
            d = rho(m)
            stack += [d, m // d]
    return out


def fmt(f):
    return ".".join(f"{p}^{k}" if k > 1 else f"{p}" for p, k in sorted(f.items()))


def raw_entry(p, e):
    sigma = (p ** (e + 1) - 1) // (p - 1)
    f = factor(sigma)
    lines = [f"sigma({p},{e}) = {fmt(f)}"]
    seen, todo = set(), [q for q in f if not is_small_prime(q)]
    while todo:
        q = todo.pop(0)
        if q in seen:
            continue
        seen.add(q)
        g = factor(q + 1)
        lines.append(f"\tfor {q} ===> {fmt(g)}")
        todo += [r for r in g if not is_small_prime(r)]
    lines.append("leaving ?")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or len(args) % 2:
        sys.exit(__doc__)
    for i in range(0, len(args), 2):
        sys.stdout.write(raw_entry(int(args[i]), int(args[i + 1])))
