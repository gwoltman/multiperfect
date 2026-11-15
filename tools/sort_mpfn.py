#!/usr/bin/env python3
"""Sort the known-MPFN list into the order mpfn expects in mpfn.srt.

Replaces the old sort.cpp: lines are ordered by the sequence of integers they
contain (prime, power, prime, ...), compared numerically, so entries group by
the power of 2, then the power of 3, and so on.  Unlike sort.cpp this compares
arbitrarily large numbers exactly.  Duplicate entries are reported.

Usage: sort_mpfn.py [INPUT [OUTPUT]]   (default data/mpfn.db -> data/mpfn.srt)
       sort_mpfn.py --check [INPUT [OUTPUT]]   exit 1 unless OUTPUT is up to date
"""

import re
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"


def key(line):
    return [int(n) for n in re.findall(r"\d+", line)]


def sorted_text(src):
    lines = [l for l in src.read_text().splitlines() if l.strip()]
    lines.sort(key=key)
    for a, b in zip(lines, lines[1:]):
        if key(a) == key(b):
            print(f"Dup: {a.strip()[:100]}", file=sys.stderr)
    return "".join(l + "\n" for l in lines), len(lines)


def main():
    args = sys.argv[1:]
    check = "--check" in args
    args = [a for a in args if a != "--check"]
    src = Path(args[0]) if args else DATA / "mpfn.db"
    dst = Path(args[1]) if len(args) > 1 else DATA / "mpfn.srt"
    text, n = sorted_text(src)
    if check:
        ok = dst.exists() and open(dst, newline="").read() == text
        print(f"{dst}: {'up to date' if ok else 'OUT OF DATE (run tools/sort_mpfn.py)'}")
        return 0 if ok else 1
    with open(dst, "w", newline="\n") as f:
        f.write(text)
    print(f"{dst}: {n} entries sorted from {src}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
