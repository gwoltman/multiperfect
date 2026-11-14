#!/usr/bin/env python3
"""Independently verify a list of multiperfect numbers.

Each line is a factorization such as " 2.5 3.3 5 7" (prime.power terms).  For
every entry this checks, with exact integer arithmetic and no use of the sigma
chain database, that

  * the primes are listed in increasing order without repeats,
  * every listed factor is prime (Miller-Rabin: deterministic below 3.3e24,
    probable-prime with 20 extra random bases above),
  * sigma(n) / n is an integer k >= 2.

It also reports duplicate entries and a count by k.

Usage: verify_mpfn.py FILE [FILE ...]   (exit 1 if any entry fails)
"""

import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_raw_chain import is_prime  # noqa: E402


def parse(line):
    terms = []
    for tok in line.split():
        base, _, power = tok.partition(".")
        terms.append((int(base), int(power) if power else 1))
    return terms


def check_entry(terms):
    problems = []
    primes = [p for p, _ in terms]
    if primes != sorted(set(primes)):
        problems.append("primes not strictly increasing")
    for p, e in terms:
        if e < 1:
            problems.append(f"bad exponent {p}^{e}")
        if not is_prime(p):
            problems.append(f"{p} is not prime")
    num = den = 1
    for p, e in terms:
        num *= (p ** (e + 1) - 1) // (p - 1)
        den *= p ** e
    k, rem = divmod(num, den)
    if rem:
        problems.append(f"sigma(n)/n = {num / den:.6f} is not an integer")
    return (k if not rem else None), problems


def verify(path):
    lines = [l for l in open(path).read().splitlines() if l.strip()]
    by_k, failures = Counter(), 0
    seen = {}
    for n, line in enumerate(lines, 1):
        key = line.strip()
        if key in seen:
            print(f"{path}:{n}: duplicate of line {seen[key]}")
        seen.setdefault(key, n)
        try:
            k, problems = check_entry(parse(line))
        except ValueError as e:
            k, problems = None, [f"unparsable ({e})"]
        if problems:
            failures += 1
            print(f"{path}:{n}: FAIL: {'; '.join(problems)}: {key[:100]}")
        else:
            by_k[k] += 1
    dups = len(lines) - len(seen)
    print(f"{path}: {len(lines)} entries, {len(lines) - failures} verified, {failures} failed, "
          f"{dups} duplicates")
    print("  by multiplier: " + ", ".join(f"k={k}: {c}" for k, c in sorted(by_k.items())))
    return failures == 0


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    results = [verify(p) for p in sys.argv[1:]]
    sys.exit(0 if all(results) else 1)
