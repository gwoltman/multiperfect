#!/usr/bin/env python3
"""Check sigma chain files for arithmetic consistency.  No factoring is needed,
only exact integer arithmetic, so a whole file checks in a few seconds.

Processed databases (chains*.db, "Sig(p,e): ..." lines):
  massage builds a chain for p^e by factoring sigma(p^e) and repeatedly
  replacing each non-small prime factor q with the factorization of
  sigma(q) = q + 1, recording q in the Med:/Big: lists.  So every chain must
  satisfy exactly

      (product of small prime powers) * prod(q) == sigma(p^e) * prod(q + 1)

  over all q in its Med: and Big: lists.

  mpfn never checks Big primes for collisions, so a Big prime must only
  appear in chains of one base prime p (an MPFN uses just one power of p, so
  those chains exclude each other).  A prime that can occur under two bases
  must be listed as Med everywhere.

Raw chains files ("sigma(p,e) = ..." lines): every sigma line must multiply
  out to sigma(p^e), every "for q ===> ..." line to q + 1, and no line may
  carry trailing whitespace (massage then fails to match `for` lines).

Usage: check_chains.py FILE [FILE ...]   (exit 1 if any problem is found)
"""

import re
import sys

SIG_RE = re.compile(r"Sig\((\d+),(\d+)\): (.*)")
RAW_SIGMA_RE = re.compile(r"\s*sigma\((\d+),(\d+)\) = (.*)")
RAW_FOR_RE = re.compile(r"\s*for (\d+) ===> (.*)")
FACTORS_RE = re.compile(r"\d+(\^\d+)?(\.\d+(\^\d+)?)*")


def product(factors):
    """Value of a factorization like 2^3.5.7^2, or None if it is malformed."""
    if not FACTORS_RE.fullmatch(factors):
        return None
    value = 1
    for term in factors.split("."):
        base, _, power = term.partition("^")
        value *= int(base) ** (int(power) if power else 1)
    return value


def sigma(p, e):
    return (p ** (e + 1) - 1) // (p - 1)


def check_db(path, lines):
    count, bad = 0, []
    big = set()
    bases = {}  # prime -> set of base primes whose chains contain it
    i = 0
    while i < len(lines):
        m = SIG_RE.match(lines[i])
        i += 1
        if not m:
            continue
        p, e = int(m[1]), int(m[2])
        lhs = product(m[3])
        rhs = sigma(p, e)
        while i < len(lines) and lines[i][:5] in ("Med: ", "Big: "):
            for q in lines[i][5:].split("."):
                if not q:
                    continue
                bases.setdefault(q, set()).add(p)
                if lines[i][:3] == "Big":
                    big.add(q)
                if lhs is not None:
                    lhs *= int(q)
                    rhs *= int(q) + 1
            i += 1
        count += 1
        if lhs != rhs:
            bad.append(f"{p}^{e}")
    print(f"{path}: {count} chains, {len(bad)} inconsistent" + (": " + " ".join(bad) if bad else ""))
    colliding = sorted((q for q in big if len(bases[q]) > 1), key=int)
    for q in colliding:
        print(f"  Big prime {q} appears in chains of {len(bases[q])} bases: "
              + " ".join(map(str, sorted(bases[q]))))
    return not bad and not colliding


def check_raw(path, lines):
    count, problems, chain = 0, [], None
    for n, line in enumerate(lines, 1):
        if line != line.rstrip():
            problems.append(f"{n}: trailing whitespace ({chain})")
        m = RAW_SIGMA_RE.match(line)
        if m:
            count += 1
            p, e = int(m[1]), int(m[2])
            chain = f"{p}^{e}"
            value = product(m[3].strip())
            if value != sigma(p, e):
                problems.append(f"{n}: sigma line {'malformed' if value is None else 'wrong'} ({chain})")
            continue
        m = RAW_FOR_RE.match(line)
        if m:
            value = product(m[2].strip())
            if value != int(m[1]) + 1:
                problems.append(f"{n}: for line {'malformed' if value is None else 'wrong'} ({chain})")
        elif line.strip() and not line.startswith("leaving "):
            problems.append(f"{n}: unrecognized line ({chain})")
    print(f"{path}: {count} raw sigma entries, {len(problems)} problems")
    for p in problems:
        print("  " + p)
    return not problems


def check(path):
    lines = open(path, encoding="latin-1").read().replace("\r", "").split("\n")
    is_raw = any(RAW_SIGMA_RE.match(line) for line in lines[:20])
    return check_raw(path, lines) if is_raw else check_db(path, lines)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    results = [check(p) for p in sys.argv[1:]]
    sys.exit(0 if all(results) else 1)
