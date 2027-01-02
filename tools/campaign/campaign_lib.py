"""Shared helpers for the mpfn search campaign (conductor.py, weekly_merge.py).

Paths can be overridden with environment variables for testing:
  CAMP_DIR  campaign state directory   (default <runs>/campaign)
  NEW_FILE  the user's "new!" file      (default <multip>/new!)
  DB_FILE   database of known MPFNs     (default <repo>/data/mpfn.db)
"""
import datetime
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

TOOLS = Path(__file__).resolve().parent.parent
REPO = TOOLS.parent
MULTIP = REPO.parent
RUNS = MULTIP / "runs"
CAMP = Path(os.environ.get("CAMP_DIR", RUNS / "campaign"))
NEW_FILE = Path(os.environ.get("NEW_FILE", MULTIP / "new!"))
DB_FILE = Path(os.environ.get("DB_FILE", REPO / "data" / "mpfn.db"))

if sys.stdout is None:          # pythonw.exe has no console
    sys.stdout = open(os.devnull, "w")
if sys.stderr is None:
    sys.stderr = open(os.devnull, "w")
NOWIN = getattr(subprocess, "CREATE_NO_WINDOW", 0)


def sp_run(*a, **k):
    """subprocess.run that never opens a console window."""
    k.setdefault("stdin", subprocess.DEVNULL)
    k.setdefault("creationflags", NOWIN)
    return subprocess.run(*a, **k)


sys.path.insert(0, str(TOOLS))
from verify_mpfn import check_entry  # noqa: E402

WINNER = re.compile(r"^(\d+)\|([^|]*)\|([^|]*)\|(2\^?\d*\..*)$")
PREFIX = 12


def now():
    return datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def log(msg):
    CAMP.mkdir(parents=True, exist_ok=True)
    with open(CAMP / "events.log", "a") as f:
        f.write(f"{now()} {msg}\n")
    print(msg)


def terms_from_winner(fact):
    out = []
    for tok in fact.strip().split("."):
        if tok:
            b, _, e = tok.partition("^")
            out.append((int(b), int(e) if e else 1))
    return out


def terms_from_db(line):
    out = []
    for tok in line.split():
        b, _, e = tok.partition(".")
        out.append((int(b), int(e) if e else 1))
    return out


def prefix_key(terms):
    return ".".join(f"{p}^{e}" for p, e in terms[:PREFIX])


def db_prefixes(path=None):
    keys = set()
    for l in Path(path or DB_FILE).read_text(errors="replace").splitlines():
        if l.strip() and l.strip()[0].isdigit():
            keys.add(prefix_key(terms_from_db(l)))
    return keys


def new_file_prefixes(path=None):
    keys = set()
    p = Path(path or NEW_FILE)
    if not p.exists():
        return keys
    for l in p.read_text(errors="replace").splitlines():
        m = WINNER.match(l.strip())
        if m:
            keys.add(prefix_key(terms_from_winner(m.group(4))))
    return keys


def winners(logpath):
    """Yield (winner line, terms) for each MPFN line in a search log."""
    for line in Path(logpath).read_text(errors="replace").splitlines():
        m = WINNER.match(line.strip())
        if m:
            yield line.strip(), terms_from_winner(m.group(4))


def verified(terms):
    try:
        k, problems = check_entry(terms)
    except Exception as e:  # noqa: BLE001
        return False, str(e)
    return (not problems and k is not None and k >= 2), "; ".join(problems)


def backup_new_file():
    if not NEW_FILE.exists():
        return
    d = CAMP / "backups"
    d.mkdir(parents=True, exist_ok=True)
    dest = d / f"new!.{datetime.date.today():%Y%m%d}"
    if not dest.exists():
        shutil.copy2(NEW_FILE, dest)


def append_new_file(lines):
    """Append winner lines to new! in its format (CRLF, a blank line after each)."""
    if not lines:
        return
    backup_new_file()
    data = NEW_FILE.read_bytes() if NEW_FILE.exists() else b""
    with open(NEW_FILE, "ab") as f:
        if data and not data.endswith(b"\r\n"):
            f.write(b"\r\n")
        for l in lines:
            f.write(l.encode("ascii") + b"\r\n\r\n")


def sync_new_file(logpaths, extra_known=()):
    """Append to new! every verified MPFN in the logs that is in neither new! nor the database.

    Returns the list of winner lines appended."""
    known = db_prefixes() | new_file_prefixes() | set(extra_known)
    added, keys = [], set()
    for lp in logpaths:
        for line, terms in winners(lp):
            key = prefix_key(terms)
            if key in known or key in keys:
                continue
            ok, why = verified(terms)
            if not ok:
                log(f"REJECTED (failed verification: {why}): {line[:80]}")
                continue
            keys.add(key)
            added.append(line)
    append_new_file(added)
    return added


def powershell(cmd):
    r = sp_run(["powershell.exe", "-NoProfile", "-ExecutionPolicy", "Bypass", "-Command", cmd],
                       capture_output=True, text=True)
    return r.stdout
