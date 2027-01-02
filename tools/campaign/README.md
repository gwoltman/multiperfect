# mpfn search campaign (automatic, survives reboots and Claude upgrades)

Goal (set by George, 2027-01-01): search eff bands 150-159 ... 290-299 (15 bands of width 10),
each at three z levels (z0-70, z70-90, z90-99) = 45 streams.  A stream retires after 5 straight
completed runs that find nothing new.  At most 24 threads: 3 `mpfn10` runs of 8 threads.
Every new MPFN goes into `new!`; `data/mpfn.db` is updated weekly.

Nothing here needs Claude.  Two Windows scheduled tasks do the work
(register/repair them with `powershell -ExecutionPolicy Bypass -File tools\campaign\install_tasks.ps1`):

| Task | When | Script |
|---|---|---|
| `MpfnCampaignConductor` | boot, logon, every 10 min | `conductor.py` |
| `MpfnCampaignWeeklyMerge` | Sundays 23:30 (runs when next possible if missed) | `weekly_merge.py` |

## Files (all under `C:\Users\george\multip\runs\campaign`)
- `state.json` - per stream: status (active/retired), completed runs, streak, attempts, current run, history.
- `events.log` - everything the scripts did (launches, finishes, new finds, merge results and failures).
- `assets/` - fixed copies of `mpfn10.exe`, `layout.txt`, `heuristics.txt`, `subst19.db` used by every run
  (keeps z levels comparable; replace by hand only on purpose).
- `backups/new!.YYYYMMDD` - daily backup of `new!` taken before the first append of the day.
- Run dirs are `runs\d6_c_<stream>_rNNN` (so the old `runs\d*\search.log` globs still see them).
  Finished runs keep only `mpfn.ini` and `search.log`.

## What the conductor does each tick (`conductor.py`)
1. Takes a lock; reads `state.json`; lists running `mpfn10.exe` processes (all of them, campaign or not).
2. For a stream's current run: log has `Search summary:` -> finished (harvest, update streak);
   process gone without a summary (reboot/crash) -> interrupted (harvest what it found, rerun the
   stream from scratch, does not count toward the streak).
3. Harvest = every MPFN in the log that is verified (exact arithmetic) and not in `data/mpfn.db`,
   `new!`, or earlier finds is appended to `new!` (`k|date|name|factorization`, CRLF, blank line after).
   A run with none new extends the streak, otherwise the streak resets to 0.
4. While fewer than 3 `mpfn10` are running, starts the next run of the active stream with the fewest attempts.
It never stops or kills a process.

Run settings: depth 6, `SelfFeed=2`, standard ZPrune ini (z70-90: `ZPrune6=90`, `ZPruneLeafMin=70`;
z90-99: `ZPrune4/5/6=99`, `ZPruneLeafMin=90`); bands from 280 up also `BestOf=4`, `SearchScale=50`.

Commands:
- `python tools\campaign\conductor.py --status` - stream table.
- `python tools\campaign\conductor.py --dry-run` - show what it would launch, change nothing.
- To pause: disable the `MpfnCampaignConductor` task (running searches finish on their own).
- To change the thread cap, stream list, stop rule or z levels: edit the constants at the top of `conductor.py`.
  Streams already in `state.json` are kept; delete `state.json` only to start the campaign over.

## Weekly merge (`weekly_merge.py`)
Pull; copy any verified MPFN found in any search log into `new!`; add missing sigma chains
(generated with `make_raw_chain.py`, product checked, inserted in sorted position); merge into
`data/mpfn.db` and sort; rebuild `chains168.db` if chains changed; refit the three heuristics files;
build; `golden.py --update` (no Traceback/OSError, >= 15 UPDATED lines); ctest (0 failures, >= 23 tests);
then commit and push.  **If any step fails nothing is committed**: `data/` and `tests/` are reverted and the
reason is in `events.log` (search it for `merge FAILED`).  Needs the user to be logged in (git credentials).
Run by hand: `python tools\campaign\weekly_merge.py [--no-push]`.

## If something looks wrong
- `events.log` first.  `LAUNCH FAILED` = WMI could not start the run; `REJECTED` = a found MPFN failed verification.
- A lock older than 30 min (`state` dir, file `lock`) is ignored automatically.
- New sessions of Claude: read this file and `events.log`, then carry on; do not restart running searches.
