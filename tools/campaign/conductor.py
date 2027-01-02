#!/usr/bin/env python3
"""Search campaign conductor.  Run from Task Scheduler every few minutes (see README.md).

Each tick: reconcile running searches, harvest finished ones into new!, update each
stream's streak of runs with no new MPFN, and launch the next run if fewer than
MAX_RUNS mpfn10 processes are running.  Never kills anything.

  conductor.py [--dry-run] [--no-launch] [--status]
"""
import argparse
import json
import os
import shutil
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from campaign_lib import CAMP, REPO, RUNS, log, now, powershell, sync_new_file  # noqa: E402

MAX_RUNS = 3            # 3 runs x 8 threads = 24 threads
THREADS = 8
STOP_STREAK = 5         # retire a stream after this many straight runs with nothing new
LO_START, HI_END, WIDTH = 150, 299, 10
ZLEVELS = {"z0_70": {}, "z70_90": {"ZPrune6": "90", "ZPruneLeafMin": "70"},
           "z90_99": {"ZPrune4": "99", "ZPrune5": "99", "ZPrune6": "99", "ZPruneLeafMin": "90"}}
BESTOF_FROM = 280       # bands starting here also get BestOf=4, SearchScale=50
GRACE = 300             # seconds after launch before a missing process means "interrupted"

BASE_INI = """LastName=Woltman
Strategy=4
SearchDepth=6
HeuristicsFile=heuristics.txt
HeuristicWindow=8
ZPrune1=99.9
ZPrune2=99.9
ZPrune3=99
ZPrune4=95
ZPrune5=90
ZPrune6=70
SettleCount=3000
ConflictCheckCount=20
Print5=0
Print7=0
MinSubst=6
MaxSubst=11
Overpower=0
LinearPasses=1
;LinearHyperpower=2
PruneStats=1
BuildChains=2
UnpackedStart=1
Threads={threads}
Layout=layout.txt
SubstFile=subst19.db
"""
ASSETS = CAMP / "assets"          # layout.txt heuristics.txt subst19.db mpfn10.exe (fixed copies)
STATE = CAMP / "state.json"
LOCK = CAMP / "lock"


def make_ini(lo, z):
    lines = dict(l.split("=", 1) for l in BASE_INI.format(threads=THREADS).splitlines() if "=" in l and not l.startswith(";"))
    lines.update(ZLEVELS[z])
    text = "\n".join(f"{k}={v}" for k, v in lines.items()) + "\n"
    text += "\nSelfFeed=2\n"
    if lo >= BESTOF_FROM:
        text += "BestOf=4\nSearchScale=50\n"
    return text


def new_state():
    st = {"streams": {}}
    for lo in range(LO_START, HI_END, WIDTH):
        for z in ZLEVELS:
            st["streams"][f"e{lo}_{lo + WIDTH - 1}_{z}"] = {
                "lo": lo, "hi": lo + WIDTH - 1, "z": z, "attempts": 0, "completed": 0,
                "streak": 0, "status": "active", "current": None, "history": []}
    return st


def load_state():
    if STATE.exists():
        return json.loads(STATE.read_text())
    return new_state()


def save_state(st):
    tmp = STATE.with_suffix(".tmp")
    tmp.write_text(json.dumps(st, indent=1))
    os.replace(tmp, STATE)


def running_exes():
    out = powershell("Get-CimInstance Win32_Process -Filter \"Name='mpfn10.exe'\" | "
                     "ForEach-Object { $_.ExecutablePath }")
    return [l.strip().lower() for l in out.splitlines() if l.strip()]


def take_lock():
    CAMP.mkdir(parents=True, exist_ok=True)
    if LOCK.exists() and time.time() - LOCK.stat().st_mtime < 1800:
        return False
    LOCK.write_text(f"{os.getpid()} {now()}\n")
    return True


def finalize(name, s, cur, complete, dry):
    d = RUNS / cur["dir"]
    logp = d / "search.log"
    added = sync_new_file([logp]) if logp.exists() and not dry else []
    n = len(added)
    rec = {"dir": cur["dir"], "end": now(), "complete": complete, "new": n}
    if complete:
        s["completed"] += 1
        s["streak"] = 0 if n else s["streak"] + 1
        if s["streak"] >= STOP_STREAK:
            s["status"] = "retired"
    log(f"{name}: run {cur['dir']} {'finished' if complete else 'INTERRUPTED'}, {n} new MPFN(s); "
        f"streak {s['streak']}/{STOP_STREAK}" + (" -> RETIRED" if s["status"] == "retired" else ""))
    for l in added:
        log(f"  NEW {l[:70]}...")
    s["history"].append(rec)
    s["current"] = None
    if not dry:
        for f in ("mpfn10.exe", "chains", "mpfn.srt", "subst19.db", "heuristics.txt", "layout.txt"):
            try:
                (d / f).unlink()
            except OSError:
                pass


def launch(name, s, dry):
    s["attempts"] += 1
    dname = f"d6_c_{name}_r{s['attempts']:03d}"
    d = RUNS / dname
    if dry:
        log(f"DRY RUN: would launch {dname} (-e {s['lo']} {s['hi']})")
        s["attempts"] -= 1
        return
    d.mkdir(parents=True)
    for f in ("heuristics.txt", "layout.txt", "subst19.db", "mpfn10.exe"):
        shutil.copy2(ASSETS / f, d / f)
    shutil.copy2(REPO / "data" / "chains", d / "chains")
    shutil.copy2(REPO / "data" / "mpfn.srt", d / "mpfn.srt")
    (d / "mpfn.ini").write_text(make_ini(s["lo"], s["z"]))
    cmd = f'cmd.exe /c "cd /d {d} && mpfn10.exe -e {s["lo"]} {s["hi"]} >> search.log 2>&1"'
    out = powershell("(Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments "
                     f"@{{CommandLine='{cmd}'; CurrentDirectory='{d}'}}).ReturnValue")
    if out.strip() != "0":
        log(f"{name}: LAUNCH FAILED ({out.strip()!r})")
        s["attempts"] -= 1
        return
    s["current"] = {"dir": dname, "start": time.time(), "started": now()}
    log(f"{name}: launched {dname} (-e {s['lo']} {s['hi']})")


def tick(args):
    st = load_state()
    dry = args.dry_run
    if (CAMP / "merge.lock").exists():      # data/ is being rewritten; don't copy chains/srt now
        args.no_launch = True
    procs = running_exes()
    nrun = len(procs)
    for name, s in st["streams"].items():
        cur = s["current"]
        if not cur:
            continue
        logp = RUNS / cur["dir"] / "search.log"
        complete = logp.exists() and "Search summary:" in logp.read_text(errors="replace")
        alive = str(RUNS / cur["dir"] / "mpfn10.exe").lower() in procs
        if complete and not alive:
            finalize(name, s, cur, True, dry)
        elif not alive and time.time() - cur["start"] > GRACE:
            finalize(name, s, cur, False, dry)
    active = [(s["attempts"], n) for n, s in st["streams"].items() if s["status"] == "active" and not s["current"]]
    active.sort()
    busy = sum(1 for s in st["streams"].values() if s["current"])
    # processes outside the campaign count too (24-thread cap covers everything)
    while active and nrun < MAX_RUNS and not args.no_launch:
        _, name = active.pop(0)
        launch(name, st["streams"][name], dry)
        if st["streams"][name]["current"] or dry:
            nrun += 1
        busy += 1
    if not dry:
        save_state(st)
    left = [n for n, s in st["streams"].items() if s["status"] == "active"]
    if not left and not any(s["current"] for s in st["streams"].values()):
        log("Campaign complete: every stream retired.")
    return st


def status(st):
    for n, s in st["streams"].items():
        print(f"{n:22} {s['status']:8} completed={s['completed']:3} streak={s['streak']} "
              f"attempts={s['attempts']} current={(s['current'] or {}).get('dir', '-')}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--no-launch", action="store_true")
    ap.add_argument("--status", action="store_true")
    args = ap.parse_args()
    if args.status:
        status(load_state())
        return
    if not args.dry_run and not take_lock():
        print("another conductor tick is running")
        return
    try:
        tick(args)
    finally:
        if not args.dry_run:
            LOCK.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
