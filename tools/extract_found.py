#!/usr/bin/env python3
"""List the MPFNs in mpfn search logs and say which are not in a known database.

Reads the winner lines ("k|date|discoverer|2^a.3^b.5.7^c...") from each log and
writes them in mpfn.db format (" 2.a 3.b 5 7.c ...") to stdout, marking each as
known or NEW by comparing the whole factorization with the database.  Run
tools/verify_mpfn.py on the output to check the new ones with exact arithmetic.

Usage: extract_found.py [--db data/mpfn.db] [--new-only] LOG [LOG ...]
"""
import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WINNER = re.compile(r"^(\d+)\|[^|]*\|[^|]*\|(2\^?\d*\..*)$")


def db_key(terms):
    return tuple(sorted(terms))


def parse_db_line(line):
    terms = []
    for tok in line.split():
        base, _, power = tok.partition(".")
        terms.append((int(base), int(power) if power else 1))
    return terms


def parse_winner(factors):
    terms = []
    for tok in factors.strip().split("."):
        base, _, power = tok.partition("^")
        terms.append((int(base), int(power) if power else 1))
    return terms


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", type=Path, default=ROOT / "data" / "mpfn.db")
    ap.add_argument("--new-only", action="store_true", help="print only the MPFNs not in the database")
    ap.add_argument("logs", nargs="+", type=Path)
    args = ap.parse_args()

    known = {db_key(parse_db_line(l)) for l in args.db.read_text().splitlines() if l.strip()}
    seen = set()
    counts = {"known": 0, "new": 0, "repeat": 0}
    for log in args.logs:
        for line in log.read_text(errors="replace").splitlines():
            m = WINNER.match(line.strip())
            if not m:
                continue
            terms = parse_winner(m.group(2))
            key = db_key(terms)
            if key in seen:
                counts["repeat"] += 1
                continue
            seen.add(key)
            status = "known" if key in known else "new"
            counts[status] += 1
            if args.new_only and status == "known":
                continue
            text = " " + " ".join(f"{p}.{e}" if e > 1 else f"{p}" for p, e in terms)
            print(text if args.new_only else f"{text}    # k={m.group(1)} {status}")
    print(f"{counts['known']} known, {counts['new']} new, {counts['repeat']} repeats", file=sys.stderr)


if __name__ == "__main__":
    main()
