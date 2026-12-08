# MPFN cleanup — findings and plan

The pre-cleanup working directory was backed up as `starting_point/` (read-only, 1.1 GB, outside this repo).

## Which source was current (imported into this repo)

| File | Lines | Notes |
|---|---|---|
| `mpfn/mpfn.cpp` | 4881 | **Current.** Jan 2022. 168 small primes, VERY_COMPRESSED layout, strategies 1-4, semis, VS2019 project next to it. |
| `mpfn.cpp` (top level) | 3900 | Older/variant: SEARCH_DEPTH 13, 62 small primes, USE_POWER64 — the charting build. |
| `macosx/Mpfn.cpp` | 4789 | 2011 era. |
| `massage.cpp`, `massage1.cpp` (top level) | | Current chain builder (2021, 168 + 30 "additional" small primes). `mpfn/` copies are 2011. |

Data: `chains` (raw Sorli factorizations) → `massage` → `chains.tmp` → `massage1` → `chains168.db` (12,298 chains).
`mpfn.db` (top level, Sep 2022, 5880 lines) is the newest MPFN list and the master in this repo. `mpfn.srt`,
which the program reads, is generated from it by `tools/sort_mpfn.py` (a port of the old `sort.cpp` with exact
big-integer comparison; it reproduces the 2021 file's order exactly). The 2021 `mpfn.srt` (5370) was the 5366
valid entries of `mpfn.db` plus 4 entries that are **not MPFNs** (see below); the regenerated one has all 5880.

**Known MPFN verification** — `tools/verify_mpfn.py` (ctest `data_mpfn`) checks every entry with exact arithmetic,
independently of the chain database: factors prime (Miller-Rabin), primes increasing, σ(n)/n an integer.
* `mpfn.db`: all 5880 verified, no duplicates (k=3: 6, 4: 36, 5: 65, 6: 245, 7: 516, 8: 1136, 9: 2164,
  10: 1710, 11: 2). `mpfn -v` independently agrees on every entry.
* The 4 entries `mpfn -v` always rejected in the old `mpfn.srt` (lines 2324, 2326, 2693, 3385, all k=9) have
  σ(n)/n = 9·2^26/67100673 = 9·σ(8191)²/σ(8191²): each received σ(8191) twice but lists 8191 once. They
  are outputs of an old run with an undetected 8191 collision. 8191 is Medium in today's chain database.

`data/chains` is the larger raw file plus the three chains only the older file had (163^12, 260191^1,
260191^2; the last two are used by `chains168.db`), so it is a superset of both.

**Chain data integrity** — `tools/check_chains.py` (ctest `data_chains`) checks raw lines multiply out
and every processed chain satisfies small·∏q = σ(p^e)·∏(q+1) over its Med/Big primes. Fixed in phase 0:
* Raw `chains` had 23 problems: 7 lines with trailing spaces (massage failed to match their `for` lines
  and tried to trial-factor 20+ digit numbers itself — the "Num too big" abort), 4 typos (`2^2 61 …`,
  `79,126517`, `3^2 × 37`, `181 .2273`), five σ(p^6) values with lost digits (1277, 1291, 1297, 1409,
  1439), `3.337…` for `43.337…` in 1693^6, a wrong `for` line in 547^8, and a wrong σ(709^7).
  Corrections were computed with `tools/make_raw_chain.py` (Pollard rho + Miller-Rabin).
* The 2021 `chains168.db` had **14 inconsistent chains** (2^372 223^12 227^10 263^9 349^9 547^8 1171^7
  1277^6 1291^6 1297^6 1409^6 1439^6 1693^6 139921^2): 5 only had a wrong big-prime value (printing only),
  1171^7 was missing Med primes, 8 had wrong small-prime powers — notably **2^372, so any search starting
  at 2^372 used a wrong chain**. Verify mode reads the same database, so it could never have caught this.

**`chains168.db` is now exactly what `massage` + `massage1` produce from `data/chains`** (12,374
chains; the `golden_chainbuild` test fails if they ever differ, and `data_chains` checks the arithmetic
and the Big-prime rule). All mpfn goldens were byte-identical across both data changes: the known MPFNs
and the 2^61..2^70 search never touch the chains involved, so the tests do not show the effect on large
searches.

The 2021 file had been hand-edited after generation. Compared with today's rebuild, the *only*
differences were:
* 19 top-exponent chains removed (101^15 137^14 163^12 211^14 251^10 271^11 331^11 523^9 593^7 599^7
  617^8 631^8 641^7 673^8 709^7 743^7 859^7 877^7 3079^6) plus the ^1/^2 (^1–^4) chains of 26 medium primes.
* 14 primes moved Med → Big (7649 19927 27743 29077 30367 31249 36013 38047 40751 49669 70207 170603 386083,
  and formerly 39667).

**The Big-prime rule** behind those edits: mpfn never checks Big primes for collisions, and an MPFN uses
only one power of each prime, so a prime is safe as Big exactly when every chain containing it has the
same base (19927 is only in 3^53/3^107/3^161/3^215). Each demotion was enabled by removing one chain
(101^15 freed 7649, 859^7 freed 19927, …). `check_chains.py` now enforces the rule; the 2021 file
satisfied it exactly. A Med prime with no chains of its own is fine: at power 1 its σ(q) is already
folded into the parent chain, and a collision makes `work_on_queue` report "Sigma chain not found" and
mark the state conflicted, so the candidate is rejected rather than mis-reported.

Those edits are **not** in today's file: the 19 top-power chains are back and the demoted primes are
Medium again. Reintroducing such caps is the job of the chainbuild power-limit options below, which must
classify Medium/Big after capping.

Baseline (MSVC 14.44 /O2 /arch:AVX2, this machine):
* `-v` verifies all 5880 entries of `mpfn.db` in about 1 s.
* Search 2^399, depth 8, your mpfn.ini: ~270 finish_search/s on one core, ~1% "Good".

## How it actually works (corrections to fuzzy memory in bold)

1. **Prime classes** (by ID, which is *not* numeric order — VERY_COMPRESSED reorders 29/31 after 37–43 etc.):
   * *search primes* IDs 1..SEARCH_DEPTH (3,5,7,11,13,17,19,23 at depth 8) — full tree walk in `traverse()`.
   * *wac-a-mole primes* up to WAC_A_MOLE_LIMIT=43 — randomly picked & fixed, scored.
   * *semi-small primes* 43..168 — fixed greedily inside every trial (`work_on_semis`).
   * *medium primes* — appear as `Med:` in chains (massage1 calls a prime medium if ≥2 chains produce it). Assumed power 0/1; **conflicts (power ≥2) are resolved in `work_on_queue` only every CONFLICT_CHECK_COUNT iterations**, via a full std::map rebuild.
   * *big primes* — `Big:` list, never collide, only carried for printing.
2. **Pruning**: accept a search-prime power if needed-power/pow2 is within `avg ± PruneN·stdev`, stdevs interpolated from 5280 MPFNs. **pow2 is clamped to 125** (`MAX_STPOW2`) — at 2^399 the effective pow2 is ~217, so every large search uses extrapolated stats.
3. **Wac-a-mole** (strategy 4 = your ini): first-better-of-3 with 177-point MUST_FIX_SELF penalty, perturbation every PERTURBATE, "locked" small primes that fed a medium conflict, SETTLE_COUNT tries then give up.
4. Success check: `isMPFN()` (all non-search words zero, search primes ≥0) + **substitution database** (subst.db, 16k entries) tries known swaps to turn a near-miss into a winner.

## Bugs spotted while reading

* **Fixed in phase 0:** `strategy_3`/`strategy_4` read `locked_list` (uninitialized stack) before the
  first `work_on_queue` writes it, so runs with a fixed RandomSeed were *not reproducible* (ASLR changes
  the garbage). Now zero-initialized, as is `strategy_2`'s `semis_changed`. This is the only behavior
  change from the 2022 code; goldens were captured after it.
* **Fixed:** `mpfn -r` crashed (access violation) on the full 5880 list. Printing a non-winner state
  (`operator<<`) stored a prime's power in an unsigned 16-bit `ID`; a negative medium power wrapped to
  ~65535 and `get_sigma_chain` read far outside its array, with no check for a missing chain either.
  Found with `/fsanitize=address`. Also fixed an overlapping `strcpy` in the DefaultPruneLo ini lookup.
  Neither fix changes the output of any run that did not crash (checked against the previous goldens),
  and ASan is clean on every test mode.
* `STDEVS` for prime 13, segment 95.8→127.5: endpoint `0.2301245` — almost surely a typo for `0.02301245`. Combined with the pow2 clamp, **prime-13 pruning is ~10× too loose for every large-2^k search**. (Changes search behavior — will not "fix" silently.)
* `score_it` STRICT_SCORING: `#elif SEARCH_DEPTH >= 7` comes before `>= 8`, so prime 23 is never weighted at depth 8.
  (Changed deliberately in phase 3: the new default weights include prime 23, and primes 3 and 5.)
* `strategy_2`: `semis_changed` read uninitialized on first iteration.
* ~~`TRY_LARGER_POWER_FIRST`, `COUNT_SUBST`, `full_search` are dead/broken~~ (removed in phase 1); `readSubstitutionDatabase` padding has a "this does not work" comment.
* `isNewMPFN` compares by ID<20, which no longer means "first 20 primes" under the reordered layout.

## Plan

**Phase 0 — repo + safety net** ✅ done
* Layout: `src/mpfn`, `src/chainbuild`, `data/`, `configs/`, `tests/`, `docs/`; CMake (MSVC tested, gcc/clang configured).
* Sources converted to UTF-8/LF (comment-only change), license headers → MIT.
* Golden tests (`ctest`, ~16 s): verify, refind (production ini), refind with wide pruning, full 2^61..2^70
  search (finds 2 MPFNs), chain builder. Deterministic across repeated runs.
* Baseline quality metrics (seed 12345, all 5880 known MPFNs in mpfn.srt order): production-ini refind finds
  355 (5425 pruned); wide-prune refind finds **4694/5880 (79.8%)** — the number algorithm work should move.
  Just reordering the list moved this by ±0.4% (4712 in mpfn.db order), so compare algorithms over several seeds.
* Baseline speed: 2^399 depth 8 ≈ 270 finish_search/s, one core.
* `rand()` replaced by a built-in LCG with MSVC's sequence (goldens unchanged), so tests are portable.
* `search_high` golden: full 2^373·3^107 tree under tight pruning, covering wac-a-mole at large 2^k.

**Phase 1 — cleanup** (bit-exact)
* ✅ Dead configurations removed (849 lines): USE_POWER64/256, COMPRESSED_SMALL_PRIMES and the 8-bit
  layout, SSE_SCORING, TRY_LARGER_POWER_FIRST, FLTCHK, COUNT_SUBST, DEPTH_TESTING, VALIDATE_SUBSTITUTIONS,
  full_search, TIMERS (timers.c was never in the repo — use a real profiler). NET_POWER_STATS kept.
* ✅ `SearchDepth` is a runtime ini option (1..8); output is byte-identical to builds compiled at depths 8, 6
  and 4. The depth-8 scoring quirk (prime 23 never weighted) is preserved on purpose
  (until phase 3's new score weights).
* ✅ Strategies 1-4 merged into one `wac_a_mole (first_better, locked)` (−472 lines), byte-identical for
  each strategy. Invalid Strategy values are now rejected (they used to leave the result uninitialized).
* ✅ Mutable search state moved off globals: the random-table positions, all counters and finish_search's
  statics, the resume power of 3 and the refind target now live in a `search_context` (random stream +
  `search_stats`) that each `search_state` points to; one shared context keeps single-threaded output
  byte-identical. Diagnostics (`quiet_sigma_chain_failure`, the not-found dedupe) are `thread_local`.
  During a search only read-only globals remain (settings, chain database, substitutions, random tables);
  stdout is the one shared resource left for phase 2.
* Search depth: practical range is ≤ 6 (≤ 8 at most); the time is in wac-a-mole, so the
  traverse/pruning code only needs to be clear, not fast.
* Runtime config: command line + ini for SEARCH_DEPTH, strategy, prune table, settle counts, data paths. SEARCH_DEPTH becomes a runtime value ≤ a compiled max; the small-prime bit layout is generated from a table instead of hand-coded constants.
* Kill globals → `Config`, `ChainDb`, `SearchState`, `Rng` objects (prerequisite for threads). Merge strategies 1-4 into one loop with flags. Delete dead `#ifdef` paths (POWER64/256, COMPRESSED, SSE_SCORING, FLTCHK, …). Replace strstream, fixed-size buffers, `exit()` on overflow.
* Port massage/massage1 into one `chainbuild` tool; make NUM_SMALL_PRIMES a build-the-db parameter.
* **Medium vs Big must be decided automatically, after power limits are applied.** A prime q is Big
  (never collision-checked by mpfn) only if every chain containing it belongs to a single base prime p:
  an MPFN uses one power of p, so those chains exclude each other. If two different bases produce q it
  must be Medium. This becomes essential once chainbuild gets options to cap the maximum power of the
  chains it emits (per prime or per size range, generalizing massage's LIMIT_10_TO_20 etc., which only
  cover primes < 99): dropping a chain can turn a Medium prime into a Big one, and that prime's own chains
  can then go too, which can cascade.
  * massage1 already implements this rule (`is_medium`: Medium if produced by ≥2 *medium* base primes,
    if one chain lists it twice, or if it has ≥10 sources). The rule is only correct if it runs **after**
    the caps. The hand edits in the 2021 `chains168.db` came from capping by hand afterwards: dropping the 19
    top-power chains, then demoting the freed primes manually.
  * Evidence: dropping those 19 chains from `chains.tmp` *before* massage1 reproduces all the hand
    demotions automatically. The rest of the difference is raw data added after the database was built,
    plus 386083, which is correctly Medium because the newer 78031^2 chain also contains it.
  * Design: apply caps when selecting chains, then compute the classification over exactly the emitted set,
    iterating until it's stable (drop chains of primes that became Big, recheck). Never hand-edit the output.
    `tools/check_chains.py` already fails on any Big prime that appears under two bases.

**Phase 2 — performance**
* ✅ Multithreading: `Threads=N`, `SplitDepth=D` (default 5). The main thread lists the subtrees at depth D, workers
  search them with their own `search_context` (random-stream start hashed from the subtree's position, buffered
  output), and the main thread prints each subtree's output in tree order, combining stats lines. Output is
  independent of the thread count (goldens: 2 vs 7 and 3 vs 16 threads must match). ASan clean.
  Measured on a bounded 2^373·3^107 run (99.8 s on one thread, ~2 s of it loading the databases):
  16 threads/split 4: 10.5 s; 32 threads/split 4: 9.0 s; 32 threads/split 5: 7.0 s ≈ **19× on the search itself**.
  Remaining: refind (-r) is still sequential; it could split by known MPFN the same way.
* Profile (scoped `__rdtsc` timers in a scratch build), production ini at 2^399, depth 8, before any tuning:
  work_on_queue 42%, work_on_semis 32%, traverse 12% (pruned-node walking plus each leaf's first work_on_queue),
  score_it 3%, substitutions ~0%.
* ✅ `work_on_queue`: thread-local dense count array + touched-ID bitset instead of a per-call `std::map`
  rebuild; the walk reproduces the map's reverse-iterator semantics exactly. ~3× faster per call.
* ✅ Link-time optimization (`/GL /LTCG`): ~1.2×. AVX-512 (`/arch:AVX512`) was not faster than AVX2.
* Result: single-thread search ~2.3× faster; with 32 threads the bounded 2^373 run is 4.3 s versus 99.8 s for the
  original single-threaded code (~40× on the search). Startup (~1.9 s, parsing the databases) now dominates short runs.
* Now on top: work_on_semis (~47%), ~10,800 calls per finish_search (one per wac-a-mole trial, then a few chain swaps).
  Each call is already lean (~400 cycles), so the gain has to come from calling it less — algorithm work.
* ✅ Second pass (7c28877, 3a9127d; output unchanged, all goldens pass). Profiled with a sampling profiler (thread
  RIP samples resolved by DbgHelp, /Zi build) on a depth-5 2^300 bounded search (20k wac-a-mole runs, ~45 s):
  - Database reading through a `text_reader` (whole file in memory, istream's eof/fail rules) instead of
    `std::ifstream`, whose per-call locking was nearly all of start-up: 1.93 s → 0.46 s. bench_refind (16 seeds,
    depth 6) 9.4 s → 6.5 s.
  - AVX2 add/sub of the small-prime vectors; a flat sigma-chain row table (two dependent loads instead of four);
    PDEP for picking the r-th needy prime; a precomputed field table for `get`; branchless semi-block search; an
    AVX2 nonzero scan and a compact medium-list table in work_on_queue.
  - Search CPU on that benchmark 48.1 s → 42.1 s (−12%, all builds run side by side; this machine's timings drift
    by ±8% between runs, so only side-by-side numbers mean anything).
  - Per wac-a-mole step at 2^300 depth 5: ~4 trials (the first-better loop nearly always runs out of trials),
    10 semi picks, 1/20 of a work_on_queue. work_on_semis is still ~49%, mostly the dependent chain random pick →
    bit scan → chain lookup → vector update; the RNG draws are part of the output, so bit-exact changes can't skip
    any of it. Further large gains need behaviour changes judged by recall per CPU second.
  - AVX-512 retested on this Zen 5 (Ryzen 9 9955HX): `/arch:AVX512` alone is the same speed as AVX2 (40.7 s vs
    40.3 s), and hand-coded 512-bit add/sub, semi-block compare and nonzero scan are ~5% slower (42.5 s). The small-
    prime vector is 96 bytes (1.5 zmm) and these loops are latency-bound, not width-bound. Not adopted.

**Phase 3 — algorithm** (measured against refind rates on the known database)

Measurement tools:
* `tools/bench_refind.py` — `mpfn -r` over N seeds in parallel; share of known MPFNs re-found per band of 2^k,
  mean ± sd. `--set Key=Value` overrides ini settings.
* `tools/heuristic_stats.py` — recomputes what `test_heuristics` sees for every known MPFN (net powers after the
  2, 3, 5, … chains) and the z-score against the current AVERAGES/STDEVS tables, per prime, depth and 2^k band.

Findings (Nov 2026, 5880 known MPFNs, 8 seeds):
* Wac-a-mole success decays with 2^k (pruning disabled, i.e. given the right search powers):
  98% below 2^100, 88% 2^100-149, 74% 2^150-199, 71% 2^200-299, **67% above 2^300**.
* Production ini prunes 92% of known MPFNs at depth 8 (79% at depth 6) — the intended cost trade-off.
* Pruning tables are miscalibrated (good calibration: z mean 0, sd 1 in every band):
  - prime 13: z sd 0.08-0.25 for pow2 >= 100 — its stdev is ~10× too wide (the `0.2301245` typo plus the clamp at
    pow2 = 125), so pruning on 13 is effectively off for large searches;
  - other primes: z sd falls to 0.5-0.8 above 2^150 (the tables stop at pow2 = 125 while the real spread keeps
    shrinking), so a given PruneN keeps far more of the tree than intended;
  - z means of -0.2 to -0.5 at large 2^k (and -0.7 for 5 and 23 below 2^50): the bands are off-centre.
* Wac-a-mole knobs at 2^300+ (refind recall): SettleCount 3000 → 6000 → 12000 gives 67% → 75% → 79%, but on a real
  bounded 2^373 search it costs 1.7× / 3.0× the time while MPFN recall per leaf rises only 1.12× / 1.18×, so MPFNs
  per hour fall: keep 3000. Strategy 2 vs 4, ConflictCheckCount, FirstBestTrials, SemiSettleCount: within noise;
  MaxWorseScore 20 and MustFixSelf=1 are worse. Extra settle time mostly finds states where the non-search primes
  balance but the search primes (3..23) do not — the gain has to come from reaching balance in fewer steps or from
  steering the search primes, not from searching longer.

Pruning refit (done). Now the default in configs/mpfn.ini: `HeuristicsFile=heuristics.txt` with Prune1..8 =
6.16 5.32 5.18 5.04 2.24 1.68 1.54 1.4 (1.4× the earlier values). Production refind finds 1378 known MPFNs instead of
355, and the 2^61..2^70 search 29 instead of 2 (in ~8× the time — the fitted tables keep a bigger tree at small
2^k, where the built-in tables were tight; at large 2^k the tree is about the same size). The built-in tables
with the earlier multipliers stay covered by the golden_refind_builtin test.
* `CountLeaves=1` counts the search-tree leaves that survive pruning (no wac-a-mole) — the cost of a pruning setup.
* `tools/heuristic_stats.py --fit data/heuristics.txt` fits, for every (depth, search prime), the mean and sd of the
  ratio at 27 values of the remaining pow2 (Gaussian kernel in ln pow2, width 0.2; sparse ends extrapolated with sd
  ∝ 1/√pow2). The ratio's mean drifts with depth and pow2 and its sd keeps shrinking, so one table per prime cannot fit.
  Fitted tables give z ≈ 0 / 1 in every band (in-sample). ctest `data_heuristics` keeps the file in sync with mpfn.db.
* `tools/prune_curve.py` compares setups: production prune shape (4.4 3.8 3.7 3.6 1.6 1.2 1.1 1.0) × scale; leaves
  summed over 2^110, 2^150, …, 2^390; kept = known MPFNs not pruned. Cross-validated: fitted on the even entries of
  mpfn.srt, kept counted on the odd entries.
  - depth 8: built-in ×1.0 = 8.06M leaves, keeps 7.6% (2^200+: 10.1%); fitted ×1.4 = 6.19M leaves, keeps 28.5%
    (27.2%); fitted ×1.2 = 0.91M leaves, still keeps 13.9%.
  - depth 6: built-in ×1.0 = 11.7M leaves, keeps 33.6% (42.9%); fitted ×1.4 = 6.3M, 61.0% (60.5%); ×1.6 = 17.5M, 75.7%.
  - So at equal cost the fitted tables keep ~3.7× (depth 8) / ~2× (depth 6) as many known MPFNs.
* Caveat: the known MPFNs were mostly found with the old pruning, so regions the old bands excluded are under-
  represented in the data; the fitted tables concentrate the search where known MPFNs are.

**Candidate window bug** (found from 2^292's tiny depth-5 tree): the powers of the next search prime that the tree
tries are chosen from the parent node, before their sigma chains are added, within (PruneN + 2) sd
(`min/max_heuristic_power`). A chain's own 2s and small primes move a power into or out of range, so most nodes that
pass the post-chain test were never tried. Made the +2 a setting, `HeuristicWindow`; leaves converge by about 8.
* Depth 5, fitted 2.0: 2^292 5,680 → 1,465,184 leaves; 2^256 4,815 → 958,525; 2^253 0 → 129,107; 2^290 550k → 2.04M.
* Depth 8, built-in tables with the original multipliers: 8.06M → 496M leaves over the 8 sample powers, i.e. the old
  production setup searched ~1.6% of the tree its own pruning accepts.
* Comparison redone with window 8 (refind recall is unaffected; only leaf counts change): depth 8, built-in ×1.0 =
  496M leaves keeping 7.6% of held-out known MPFNs; fitted ×1.4 = 275M keeping 28.5%. Depth 6: built-in ×1.0 = 72M,
  33.6%; fitted ×1.4 = 35M, 61.0%. The fitted tables' advantage stands.
* configs/mpfn.ini now sets HeuristicWindow=8. The production test search (2^66..2^67) finds 15 known MPFNs instead
  of 9 with the window at 2.

**Where wac-a-mole time goes** (LeafLog, depth 5, fitted 2.0, window 8, 2^250..2^254, 5.11M runs, 2.70% balanced,
9 known MPFNs; run in runs/depth5_p2.0_w8_leaflog; `tools/leaf_analysis.py`):
* Leaves are ~1000x cheaper to produce than a wac-a-mole run, and 97-99% of runs fail after the full 3000 steps.
* Small 2^k (depth 8, 2^64..66): balanced runs finish in a median of 12 steps, 99.9% within 100.
* Large 2^k (excluding 2^253, an easy outlier with 46% balanced): balanced runs take a median of 1229 steps; 14.7%
  finish within 300, 42.3% within 1000. A hard cutoff alone helps little there.
* Leaf features predict balancing (AUC, lower value = better): sum of |net| of the search primes 0.87, pow2 left 0.84,
  wac-a-mole imbalance 0.84, initial number needing work 0.80. The MPFN leaves all had low values.
* Ranking leaves (sum |net search primes| + wac imbalance + pow2_left/4), excluding 2^253: best 10% of each 2^k's leaves
  hold 27% of the balanced runs in 9.8% of the steps (2.8x per step); best 20%: 44% in 19.8% (2.2x). Ranking across
  2^k: best 10% hold 44% in 9.7% (4.5x). Early stopping at 1000 steps on the best 10% across 2^k: 6.1x per step.
* Next: run wac-a-mole best-first (rank each subtree's or 2^k's leaves before running them, with an optional budget),
  then check on a range with many known MPFNs that MPFNs per hour, not just balanced states, go up.

**Best-first search** (done: `BestFirst=1`, `BestFirstFraction=F`). Evaluated on 2^160..2^169 (267 known MPFNs), depth 6,
fitted tables, window 8, 32 threads, seed 20261115; runs/bestfirst_eval_160-169. Budgets matched by leaves run:
| budget | ordinary search | best-first, rank = closeness to balance | best-first, rank = sum z^2 |
|---|---|---|---|
| ~2.0M leaves | prune 1.4: 59 MPFNs, 58 s | prune 2.0 best 9%: 11; prune 1.6 best 42%: 46 | prune 2.0 best 9%: 83 (71 s); prune 1.6 best 42%: 79 (59 s) |
| ~4.7M leaves | prune 1.6: 97 MPFNs, 130 s | prune 2.0 best 21%: 32 | prune 2.0 best 21%: 119 (145 s) |
* Ranking by closeness to balance found more balanced states but far fewer MPFNs: balancing is a poor stand-in for
  being an MPFN. A LeafLog of the ordinary prune-1.6 run (96 MPFN leaves) shows why: closeness to balance has AUC 0.52
  for MPFN leaves (chance), sum z^2 over the search primes 0.72, max |z| (what PruneN bounds) 0.65. The best 42% of
  leaves by sum z^2 hold 79% of the MPFN leaves; by max |z| (a narrower PruneN), 65%.
* best-first now ranks by sum z^2. Per hour: +31% MPFNs at prune 1.6 / best 42%; +15% at prune 2.0 / best 9%, +10% at
  best 21% — collecting leaves from a much wider tree costs time (not prep_for_search: ranking before prep was no
  faster). So widen PruneN a little and run the best ~40%.
* All MPFNs found were already known.
* Not the production default. Head to head at depth 8 on 2^160..2^165 (202 known MPFNs; 32 threads, seed 20261115;
  runs/production_old_vs_new_160-165): the production ini (prune shape x1.4, no best-first) found 45 MPFNs in 380 s;
  the same with prune x1.6 and BestFirst=1, BestFirstFraction=0.4 found 49 in 513 s — 19% fewer per hour. The depth-6
  gain does not carry over: at depth 8 collecting the wider tree (68M leaves) costs a lot, and the ranking's edge over
  the narrower box is smaller. Worth retrying with a fraction/widening tuned for depth 8 (e.g. x1.5 and 0.6), or with
  cheaper leaf collection.
* ✅ **Search-prime score weights** (now the default; `SearchWeights=w3,w5,...` overrides). `score_it` adds weight ×
  |net power| for each search prime. The original weights skipped primes 3 and 5 (and 23 at depth 8, by the #elif
  bug), so wac-a-mole moves that unbalanced 3 or 5 cost nothing and were often accepted. New default = original
  schedule + 2 for primes 3 and 5 at every depth + 8 for prime 23 at depth 8 (depth 8: 2,2,2,4,4,8,8,8; depth 6:
  2,2,2,4,4,8; depth 5: 2,2,4,8,8).
  * Refind recall (wide pruning): depth 8, 2^200..299 70.6% → 75.7%, 2^300+ 66.8% → 74.5%; depth 6, 2^200..299
    47.6% → 54.2%, 2^300+ 20.7% → 28.7%. Weighting 3 and 5 higher (8) was worse.
  * Real depth-5 search 2^250..2^259 (runs/weights_d5_250-259, same tree of 10.67M leaves): 11 MPFNs in 736 s →
    24 in 826 s, about 1.95× MPFNs per hour. Fewer runs balance the middle primes (2.76% → 2.45%) but far more of
    those that do finish as MPFNs.
  * Real depth-8 search 2^160..2^165 (runs/production_old_vs_new_160-165): 45 MPFNs in 380-400 s → 44 in 482 s, no
    gain and about 20% slower. Small 2^k are easy enough that the old weights already balance them; the gain is at
    large 2^k. Made the default anyway since searching effort is now aimed at large exponents; for small 2^k
    `SearchWeights=0,0,2,4,4,8,8,0` restores the old behavior (the refind_builtin golden uses it).
* **Sum-of-z² pruning** (`ZPrune1..N`, `PruneStats`; off by default). tools/zsq_stats.py: for the known MPFNs, Σz² over
  the search primes at depth d (z from the fitted tables) follows chi-square(d) through the 95th percentile, held out
  (fit on even entries, score odd) as well as in-sample; above 98% the tails are heavier, below pow2 50 the spread is
  5-20% wider, and at pow2 150-199 ~20% narrower. The z's are only weakly correlated (0.0-0.22 at depth 6). The cuts
  nest: an MPFN passing depth 6 almost always passes 1..5, so coverage ≈ the last level's value. (Found on the way:
  mpfn ignores PruneN at the last depth and uses DefaultPrune, so the production ini at depth 6 prunes leaves at 1.4.)
  * Cost: on a real depth-6 2^250 search the tree walk (traverse + pruning tests, ~300M nodes) is **1.3% of the CPU**;
    wac-a-mole is the rest. Pruning effort is essentially free, so cuts can be as elaborate as useful.
  * Depth 6, 2^250, 8 threads, production ini otherwise (runs/zcmp); refind recall over 4 seeds:

    | pruning | refind found | leaves | time | found per CPU vs box |
    |---------|--------------|--------|------|----------------------|
    | box (production, 1.4 at depth 6) | 30.0% | 896k | 248 s | 1.00 |
    | ZPrune 99.9,99.9,99,95,90,35 | 29.6% | 760k | 194 s | **1.26** |
    | ZPrune 99.9,99.9,99,95,90,60 | 47.2% | 2.67M | 678 s | 0.57 |

    At equal recall the z² cut needs 15% fewer leaves and 22% less time (less than the 28% the ball-vs-box volume
    suggests). Recall per CPU falls as coverage rises, so the coverage to use depends on whether the goal is MPFNs per
    hour (tighter) or completeness per 2^k (looser). Next: sweep the last level (25..45%) and the depth-5 level, and
    try the pow2 correction to the cutoffs.
  * `ZPruneLeafMin=c` runs wac-a-mole only on the shell between coverage c and ZPruneN (60-80% at depth 6 holds 17.3%
    of the known MPFNs). The known MPFNs come mostly from searches of the likely leaves, so the tables under-represent
    the shell; band searches are how to find out what is there.
* **Scoring-function data** (`DataLog`, tools/score_data.py; depth 6, production box, runs/scoredata, runs/scoresweep).
  * **Proxy metric**: expected MPFNs = (first balanced states) × Π over 2 and the search primes of P(net on target |
    balanced), target = what a multiplier allows (2: 0..3, 3: 0..2, 5..17: 0..1, else 0). Predicted 7.7 and 3.6 at
    2^200 and 2^250; 7 and 4 were found directly. Each rate comes from ~40-180k states (~3% error on the product), so
    one 2^k compares scoring variants far more sharply than counting MPFNs (2^250 base found 1 against 3.6 expected).
  * At balanced states the search primes are far from target: sd of net 10.7 (2), 5.9 (3), 4.1 (5), 4.3 (7), 2.5
    (11, 13), 1.9 (17) at 2^200; spread follows the weight. For 2, 3, 5, 7 each unit further off is ~0.9× as likely
    (geometric, so −log P is ~linear: SearchWeights' shape is right); for 11, 13, 17 the ratio falls with distance
    (closer to Gaussian).
  * P(the run still balances) by wac-a-mole primes out of balance, 2^250: 2 → 0.14, 4 → 0.094, 6 → 0.069,
    8 → 0.054, 10 → 0.043, ~0.15 nats per mole: linear, so the popcount term's shape is right too. At 2^200 it is
    flat (0.33-0.40): whether a run balances depends mostly on the leaf. States with 1-2 moles out are stuck (lower).
  * Scoring sweep (expected MPFNs, time): base 7.67/75 s and 3.59/252 s at 2^200/2^250; **ScoreBand=1** (no cost for
    net 1 of 3..17 or 2 of 3) 7.74/71 s and **4.06/241 s (+18% per CPU at 2^250)**, balanced 4.61% → 5.36%;
    ScoreQuad=1 worse (6.98, 2.68); band + quad 6.98, 3.17; band with doubled weights 7.93, 3.88 (slower); halved
    7.31/63 s, 3.53/218 s. Refind recall with ScoreBand=1 is 0.4 points lower at depths 6 and 8 (within ~1 SE).
    Not the default yet: confirm on 2^300+ with the proxy.
  * **Correction — the proxy over-credited ScoreBand.** At a balanced state the nets of 2..17 are exactly the
    exponents of sigma(n)/n, which is near k for every n at a given 2^k, so they are not independent: the union-band
    product over-predicts (65.5 expected vs 43 found over the 12 sweep runs). Summing exact multiplier signatures with 2
    left out (it follows from the rest) predicts 53.9. By that proxy the base score beats ScoreBand (7.09 vs 6.37 at
    2^200, 3.19 vs 2.85 at 2^250), as do the MPFNs found (8 vs 5). ScoreBand stays off.
  * Multiplier by 2^k in mpfn.db: 9 is 94% at 2^150-199 and 75% at 2^200-249 (10: 23%); 10 is 93% at 2^250-299 and
    94-97% above. `ScoreMultipliers=m1,...` scores 2 and the search primes against each multiplier's exact net powers
    (10: 2^1 5^1, others 0) and takes the minimum over the list.
    Sweep (depth 6, production box, 12 threads; runs/multsweep), expected (exact proxy) / MPFNs found directly:

    | score | 2^200 | 2^250 | 2^300 |
    |-------|-------|-------|-------|
    | base | 7.09 / 7 | 3.19 / 1 | 2.23 / 3 |
    | ScoreMultipliers=10 | 6.90 / 7 | 3.07 / 1 | 2.20 / 5 |
    | ScoreMultipliers=9,10 (closest of the two) | 7.02 / 9 | 3.07 / 1 | 2.09 / 6 |
    | ScoreMultipliers=9\|10 (either power per prime) | 6.88 / 8 | 3.05 / 3 | |

    The proxy sees no difference (all within 5%); the counts lean toward targeting (16 vs 11 found over the three
    exponents for 9,10) but are within Poisson noise. Moving 5's target from 0 to 1 is small next to its spread at
    balanced states (sd ~4), so the targets are not what limits the search primes; how tightly wac-a-mole steers them
    is. A decision needs a longer paired run (e.g. 2^300..2^309, base vs 9,10).
  * ✅ **`ScoreMultipliers=auto` is the default** (George's call: targeting 10 still finds 9s — at 2^200, where 9 is
    ~75%, ScoreMultipliers=10 found as many as the base). tools/multiplier_map.py maps the effective power of 2 to the
    known multipliers (window ±8): one multiplier where it has > 75%, else the top two as `m1|m2`. Bands: 6 (23-26),
    6|7, 7 (40-51), 7|8, 8 (63-104), 8|9, 9 (116-184, 98%), 9|10 (185-198), 10 (199-333, 99%), 10|11 above. Refind
    recall vs ScoreMultipliers=0: depth 6 73.67 → 74.02%, depth 8 83.41 → 83.55% (within noise). refind_builtin pins
    ScoreMultipliers=0; the strategy 2/4 goldens were regenerated.
  * `ContinueAfterBalance` (kick 1+ random moles by ±1, rebalance within the leaf's remaining SettleCount): at
    2^255..2^256, 36k extra balanced states but 949k returns to states already seen, 0 MPFNs, +6% time. Across 2^200
    and 2^250 its extra states were worth 7.6 MPFNs by the proxy and gave 0: they stay near the leaf's first state
    and miss on the same primes. Random kicks don't help; a kick would have to target the off search primes.
* ✅ **Weight for the power of 2** (`Weight2`, `Weight2Max`; now the default, Weight2=1). The score never included 2, yet in balanced
  near misses 2 is the search prime furthest off (mean |net| 6.0 at 2^250, vs 3.2 for 3), and ~40% have net 2 >= 6,
  which no realistic multiplier allows. The term is Weight2 × distance of net 2 from 0..Weight2Max (default 3).
  George's reasoning: weight a prime's imbalance by how hard it is to generate, i.e. by 1/ratio from the fitted
  pruning tables (ratio = expected power of p generated per power of 2: 3 0.33, 5 0.15, 7 0.12, 11 0.06, 13 0.06,
  17 0.028, 19 0.039, 23 0.028 at 2^250, nearly constant over 2^160..2^350), which gives 2 about 0.65 of prime 3's
  weight, so about 1 in the current scheme.
  * Refind recall, wide pruning, 16 seeds (± = spread across seeds; standard error ≈ ±/4;
    runs/weight2_d5_250-259/refind_sweep.txt):

    | band | depth | Weight2=0 | 1 | 2 | 4 |
    |------|-------|-----------|---|---|---|
    | 2^200..299 | 8 | 76.0 | **77.0** | 76.8 | 74.4 |
    | 2^300+     | 8 | 74.6 | **75.8** | 75.5 | 71.3 |
    | 2^200..299 | 6 | 54.5 | **57.4** | 55.6 | 50.8 |
    | 2^300+     | 6 | 29.3 | **33.8** | 30.8 | 24.4 |
    | 2^200..299 | 5 | 30.4 | **33.4** | 32.7 | 29.8 |
    | 2^300+     | 5 | 9.5  | **11.7** | 11.6 | 9.2  |

    Weight2Max 0..3 are the same within noise (5 slightly worse).
  * The full 1/ratio schedule for the other search primes is worse, at George's scale (Weight2=1,
    SearchWeights=3,7,8,17,17,36,26,36: depth 6 2^300+ 22.8%) and at the current scale (2,4,5,11,11,23,17,23 with
    Weight2=1: 26.1%). The ratio idea fits 2 but not the larger search primes.
  * Real depth-5 search 2^250..2^259 (runs/weight2_d5_250-259; same 10.67M leaves): Weight2=0 24 MPFNs in 830 s,
    1: 17 in 849 s, 2: 23 in 873 s, 4: 23 in 918 s, proportional 22 in 1024 s. Counts this small have a Poisson
    spread of about ±5, so this does not separate 0 from 1; refind recall is the sharper measure.
  * Second range, 2^260..2^269 (runs/weight2_d5_260-269; same settings, seed 20261116, 11.67M leaves): Weight2=0
    24 MPFNs in 910 s (2.11% balanced), Weight2=1 34 MPFNs in 948 s (2.14% balanced). Over both ranges 0 finds 48
    and 1 finds 51, about 4% slower: consistent with the refind gain, still within Poisson noise.
  * Made the default on the refind evidence (Weight2=0 restores the old scoring; the refind_builtin golden pins it).
* Refit pruning stats from the 5880-entry mpfn.db, including pow2 > 125, and model in terms of more than pow2.
* **Wac-a-mole diagnostics** (LeafLog end-of-run columns, NearMissLog, tools/nearmiss_solve.py). Depth 5, prune 2.0,
  SettleCount 3000, 32 threads (runs/nearmiss):

  |                                   | 2^250       | 2^350       |
  |-----------------------------------|-------------|-------------|
  | wac-a-mole runs                   | 1,286,162   | 3,082,509   |
  | balanced the middle primes        | 11,193 (0.87%) | 583 (0.02%) |
  | MPFNs                             | 1           | 0           |
  | medium-power changes / run (median) | 12        | 76          |
  | ... per 100 steps, failed runs    | 0.78        | 2.84        |
  | most medium primes above one at once (median) | 1 | 2       |
  | wac-a-mole primes out of balance at the end (median) | 10 | 13 |

  * Revisiting is not the problem: a failed run returns to an exact earlier state on 0.7% of steps (0.3% at 2^350).
    A tabu list would save little.
  * Failed runs are not stuck, they are in equilibrium: the mean score is 48.5 at step 100, 47.3 at 1000 and 48.9
    at 3000, with ~10 primes out of balance throughout. Balanced runs arrive at a nearly steady rate over the settle
    count (per 500 steps: 2421, 2018, 1871, 1726, 1576, 1581). So success is a rare excursion of a random walk, not
    the end of a descent; restarts would not help, a longer SettleCount gives a nearly linear gain, and a better move
    rule must lower the equilibrium number of moles, not escape traps.
  * Medium-prime collisions (George's observation) are the clearest difference at large 2^k: ~6x as many
    work_on_queue changes per run, ~3.6x per step, and 45x fewer runs balance.
  * Balanced is far from an MPFN at 2^250: 11,193 balanced runs gave 1 MPFN. A balanced state's search primes are
    typically 11 off (median deficit), 20 at 2^350.
  * **Exact repair does not work.** tools/nearmiss_solve.py models a leaf exactly with the sigma chains (each free
    small prime takes any power with a chain; medium powers equal their generator counts with the differenced chains,
    as work_on_queue does; all small primes balance except 2..17 >= 0). Checks: it reproduces mpfn's net powers on
    3505 of 3506 consistent near misses (the other is an mpfn bug, below), and it re-finds 9 of 9 known 2^250 MPFNs
    with 3 small-prime powers perturbed, each confirmed by exact sigma(n)/n. On real near misses (deficit <= 8, both
    balanced and not; 80 tried on balanced only): with the out-of-balance primes plus 20, 40 or 80 random small primes free (and every medium
    prime free) there is never an MPFN, proven in 1-3 s; with 120 of 162 free, still none in 9 of 12 (3 timed
    out at 20 s); with 140 or all free, unknown after 20-30 s (~2000 small-power and ~12000 medium-power options).
    Freeing the search primes too (leaving the leaf) did not help. Near misses are not near: they share almost
    nothing with any MPFN. Solving whole leaves is far too slow (a wac-a-mole run costs ~2-3 ms of a thread).
* ✅ **Fixed mpfn bug (found by the model check):** wac_a_mole's success test ran work_on_queue, then work_on_semis,
  and returned TRUE without checking the medium primes again, so a semi-small change could leave a medium prime at a
  stale power. Traced case at 2^350: work_on_semis moved 181^3 to 181^1; 181^3 generates 8191 and 181^1 does not, so
  8191 stayed at power 2 with one generator, and the net powers included the 8191^2 chain. It now compares the
  semi-small powers before and after and, if they moved, runs work_on_queue again and only returns balanced if
  everything still balances (otherwise it keeps working). Goldens: refind_wide now re-finds a 2^155 MPFN it used to
  list as a NON-WINNER; refind_s3 finds a different 2^155 MPFN in place of another (same count). Other goldens
  unchanged.
  At 2^350 (depth 5) the model now matches all 98 consistent near misses, and 4 of the 583 "balanced" runs
  were these false balances (579 after the fix).
* **Open (behavior change, not done):** work_on_semis returns only the number of changes made in its last pass,
  0 whenever it finishes within SemiSettleCount passes (the pass that finds nothing left resets it). wac_a_mole adds this count to the score of each trial
  move (adjusted_score), so the intended penalty for moves that disturb the semi-small primes is often missing.
  Returning the true count would change every strategy 2/4 golden; worth testing as a scoring experiment.
* Local search upgrades still open: a move rule that lowers the equilibrium number of moles (e.g. prefer fixes
  whose chains disturb fewer balanced primes or create fewer medium collisions); keep walking after a balanced
  non-MPFN state instead of returning (balanced states arrive at a steady rate, and they rarely are MPFNs).
* **Findability study (Nov 17, 2026).** 500 depth-5 refind passes with different RandomSeeds (no pruning, production
  scoring, SettleCount 3000), one outcome per known MPFN per pass (runs/findability). The chance of re-finding an MPFN
  from its own leaf is bimodal: 1611 of 5986 are found in 99%+ of passes, about 550 in none. Mean 0.71 below 2^100,
  0.17 at 2^250..299, 0.11 above 2^300. Within each 2^k band, MPFNs using self-feeding chains (sigma(p^e) contains
  p: 31^8, 17^12, 67^6, 37^10, ...; all wac-a-mole primes), mutual pairs (p^a's chain has q, q^b's has p), higher
  wac-a-mole powers and more medium primes are found less often.
  * SelfFeed=1 (choose any power that balances a self-feeding prime, not only old + net) changed nothing: 0.157 vs
    0.152 for the self-feeding MPFNs over 300 seeds. The obvious move is not what is missing.
    (That first SelfFeed never took effect: the own-prime counts were read straight from get(), which includes the field's
    zero point (and an int8 overflow for the wide fields), so almost every prime looked self-feeding and no exponent ever
    matched.  Fixed with the table-driven SelfFeed=1..3; refind recall over 2 seeds, 6819 MPFNs: SelfFeed=0 50.55%,
    1 50.19%, 2 and 3 48.64%.  There are no third alternates, so 3 equals 2.)
  * RefindTrace=1 shows two failure regimes. Below 2^150 the never-found runs balance early at another state: in
    one pass 192 of 427 found a different MPFN, 158 balanced at a non-MPFN about 11 powers from the target. Above
    2^250, 56 of 60 never balance at all (closest approach a median 32 from the target): convergence, not hiding.
  * SettleCount 10000 vs 3000 (60 seeds, 2.5x the CPU): P(find) 0.173 -> 0.334 at 2^250..299, 0.114 -> 0.248 above
    2^300, and MPFNs never found in 60 passes 180 -> 71 and 151 -> 62. Little change below 2^200. Fewer finds per
    CPU-hour, but many "unfindable" high MPFNs only need more steps: an adaptive budget (extend leaves that are
    close to balancing) is the next experiment.
  * But restarts do as well as long runs. Per MPFN, with independent seeds, the chance of finding it with an equal
    budget of 30000 steps per leaf: 30 x 1000 / 10 x 3000 / 3 x 10000 = 0.495 / 0.538 / 0.535 at 2^250..299,
    0.385 / 0.432 / 0.435 above 2^300, and 1000 steps slightly ahead below 2^200. SettleCount 3000 is about optimal
    at high 2^k; the gain above is just more steps per leaf, which repeated searches with new seeds give equally.
    Over 500 seeds only 31 MPFNs at 2^250..299 and 29 above 2^300 were never found.
  * The random stream is not the problem: wac-a-mole draws from a fixed 2048-byte table (randoms255) that a run
    cycles through several times, but giving each stream its own 64-bit LCG instead (tried, not kept) left P(find)
    unchanged in every band (0.172 vs 0.173 at 2^250..299, 60 seeds). Different RandomSeeds build different tables,
    so repeated searches are independent.
  * So the lever at high 2^k is the per-run success rate (0.17 at 2^250..299 even from the right leaf), i.e. a
    better move rule, not the budget or the randomness.
* **Wac-a-mole move-rule study, depth 6, 2^250..2^300 (Nov 17, 2026).** Bench: refind the 1108 known MPFNs there,
  80 paired seeds per setting (runs/wam6/sweep.py). Depth 6 re-finds 0.426 per pass (depth 5: 0.17), 2.4 CPU-s.
  * Every existing knob is at or near its best: FirstBestTrials 1/2/5/8 = -7.9/-1.9/-0.8/-4.4 points,
    MaxWorseScore 0/4/30/100 = -4.8/0/-13.1/-15.5, Perturbate 300/1000 0, ConflictCheckCount 5/10/60 =
    +1.1/+0.7/-0.7 (5: 27% more CPU), SemiSettleCount 1/8 -1.7/+0.3, MustFixSelf -6.6, Strategy 2 -0.6,
    Weight2 0/3 -3.5/-7.6, ScoreMultipliers=0 -0.1 (s.e. about 0.2 points).
  * How runs end: found runs sit at about 9 wac-a-mole primes out of balance (the same equilibrium as failing
    runs) and collapse to 0 in the last few steps (8.4 out 10 steps before); failing runs visit ~3000 distinct
    states (no cycling), never come closer than a median 15 to the target and end ~40 primes wrong by 1-2, half too
    high, half too low. No small set of primes is to blame.
  * Tried and dropped: (1) best single move (every K steps try every wac-a-mole prime at +-1..3 and take the best
    score): K=1 finds nothing, K=10 -6.3, K=100 0 -- greedy descent traps the walk; (2) the same, taking only a move
    that leaves no prime out of balance: +0.2..+0.5 at up to 10x CPU, so finishing moves the walk misses are rare;
    (3) work_on_semis returning all its passes' changes (the open item above): -0.4.
  * So success is entering the target's basin from a ~10-mole random walk. Ideas left: changes that lower the
    equilibrium mole count (moves chosen to disturb fewer balanced primes), or a different walk altogether.
* **The two parts of the score (Nov 17, 2026).** score = MoleWeight x (wac-a-mole primes out of balance) +
  SearchScale% x (search-prime penalty). In equilibrium the penalty is ~32 and the mole count ~10, for found and
  failed runs alike. Depth-6 bench (2^250..2^300, 80 seeds): SearchScale 0/25/50/75/125/150/200/300 = -24.4/-10.9/
  -5.1/-1.5/+0.4/-0.4/-2.3/-5.2 points, so the balance itself is about right. But MoleWeight 2 = +3.4 (0.426 ->
  0.460) and 3 = +3.6, 4 = +2.2, with slightly less CPU; MoleWeight 2 with MaxWorseScore 20 (the same as
  SearchScale 50 on a doubled scale) = -3.7, so the gain comes from the fixed-size terms of the move rule
  (MaxWorseScore, the semis change count, the +177 undo penalty) now weighing less against a mole. MoleWeight 2
  with MaxWorseScore 6/8/13/16 = +3.4/+3.6/+1.7/-0.5; with SearchScale 125/150 +3.3/+2.7; with FirstBestTrials 4
  +2.7. Other benches (40 seeds, MoleWeight 2 / 3): depth 5 at 2^250..2^300 +2.8/+3.7 (0.171 base), depth 7 there
  +1.1/+0.7 (0.710), depth 6 at 2^150..2^249 -0.1/-1.2 (0.803), depth 8 at 2^150..2^300 -1.2 (0.763). Default is
  now MoleWeight 2 for SearchDepth <= 7 and 1 at depth 8; only the refind_d6 golden changed.
* **Hard MPFNs and forced kicks (Nov 17, 2026).** Hard set: the 683 known MPFNs a depth-6 refind pass finds at most
  5% of the time (40 seeds; 479 never), every multiplier and 2^k (runs/hardset). 18 strategies on it, 40 seeds each;
  the baseline on fresh seeds (0.019) matched, so selection bias is small. Strategy 1/3 worse, Strategy 2,
  MoleWeight 1/4, ScoreMultipliers 0, MaxWorseScore 3/25, FirstBestTrials 1/6, ConflictCheckCount 5/80 within
  +-0.7 points; LinearPasses 3 (a random start) +0.7, ContinueAfterBalance 8 +0.9. Perturbate (a forced +3 move
  every N steps; the default 16383 never fires in 3000 steps) is the big one: N = 1000/400/200/100/50/25/15/10/5
  gives 0.032/0.043/0.056/0.073/0.090/0.113/0.134/0.156/0.193 per pass.
  * Two regimes. Below 2^250 kicks free the hard MPFNs (2^100..2^199: 0.013 -> 0.46 at N=5; never 137 -> 12) and long
    runs do not (SettleCount 30000: 0.043). From 2^250 up kicks do nothing and SettleCount 30000 does (0.04 -> 0.30
    per run, never 84 -> 18): there the hard ones are just rare, like the common ones.
  * On all MPFNs: N=10 at 2^150..2^249 +5.9 points (never 84 -> 18), but at 2^250..2^300 N=10/25/50/100 =
    -7.8/-2.3/-0.7/-0.5. So PerturbateLow=10 below 2^250 only. Whole database, 24 seeds: depth 5/6/7/8 +3.5/+3.3/
    +3.5/+5.2 points, never re-found 1152 -> 778, 557 -> 339, 188 -> 63, 299 -> 76, same CPU. Now the default.
  * Bug found in a search log: a kick (+3) to a power past the chain database ended the whole wac-a-mole run
    (dozens of "Sigma chain not found" lines per second at effective 2^120). Kicks to a missing chain are now
    skipped. The limit is now on the effective power of 2 (213 = 2^250), as for every 2^k-dependent setting.
    Rechecked, whole database: depth 6 +3.2 (never 557 -> 330), depth 8 +5.5 (299 -> 61).
  * Above the limit, hard set = the 192 MPFNs at effective 2^214..2^280 (2^245..2^444) a depth-6 pass finds at most
    5% of the time (73 never in 40). Perturbate 10/25/100, and PerturbateAfter 1000/2000 (no kicks before step S),
    all within +-0.6 points of no kicks (0.041, s.e. 0.3-0.5). SettleCount 10000 0.126, with kicks every 10/25/100
    after step 3000 0.119/0.125/0.130: the same as 3.3 passes of 3000 (0.13). These MPFNs are not stuck; they only
    need more tries, and kicks neither help nor (now) hurt them.
  * Kick size (PerturbateAmount, default 3; negative = random 1..|a|), depth 6, kicks every 10, effective < 213.
    Hard set (479, 40 seeds; no kicks 0.009): a = 1/2/3/4/5/6/8 = 0.108/0.185/0.208/0.215/0.198/0.195/0.197,
    random 1..3 0.187, 1..6 0.216. All 2587 MPFNs at effective 100..212 (24 seeds; no kicks 0.797): 0.849/0.861/
    0.860/0.854/0.847/0.849/0.803, random 0.862/0.859. +3, the original amount, is as good as any; kept.
  * Why kicks do nothing above effective 213 (+2 or +1 every 100, +2 every 25: +0.4/+0.3/+0.2, s.e. 0.3). Not
    missing chains: wac-a-mole primes have chains to powers 10..58 with no gaps, and +1..+3 from any known MPFN's
    powers always has one. The hard MPFNs fail differently. Below 213 (no kicks, one pass) a failing run is caught in
    a cycle: 121 distinct states in 3000 steps, 2120 revisits, 20% end balanced at another state, closest approach
    10. At 214..280 it is a free random walk: 2988 distinct states, 12 revisits, 1% balanced elsewhere, closest
    approach 23. A kick breaks a cycle; it adds nothing to a walk that never repeats.
  * Kick overflow (found from "Sigma chain not found: 193^17" in a depth-5 effective 120..213 search). A kick sets the
    move to +3 whatever the prime's net count; the prime stays out of balance, so the next kick often picks it again:
    in 730 of 1285 failing runs a prime went 0->3->6->9 by three kicks in a row. Its net count is then -9 or -10, but
    163, 167, 179, 191, 193 and 199 have 4-bit fields (-7..8): it wrapped to +7/+6 and the next move asked for power
    16/17, with no chain. With PerturbateLow=0 no run did this (0 against 1285 in 5 minutes). PerturbateGuard=1 (now
    the default) skips a kick whose result does not fit the field; 2 shrinks it to the largest that fits. Hard set
    (479, 40 seeds): old 0.208, guard 0/1/2 0.204/0.204/0.203, no kicks 0.009; also skipping kicks on over-supplied
    primes (net < 0, dropped) 0.145. All 2587 below effective 213 (24 seeds): old 0.860, guard 0/1/2 0.860/0.861/
    0.860. So the ratchet is what helps and the wrap did no measurable harm; the guard only stops the overflow. Other net counts could in principle overflow the same way (not checked).
  * Other net counts did overflow (Nov 20, 2026; found in the HistogramFile net histograms: below effective 213 the
    4- and 5-bit fields of 79..199 held counts at both field limits with empty bins between). Swapping the kicked
    prime's chain changes other primes' nets too. PerturbateGuard now checks every field the chain swap changes
    (AVX2 compare of the two chains' wide copies). 2^218 at depth 6: 6193 of 233M kicks guarded (2.6% of leaves),
    balanced share unchanged (9.48%), leaf time +5.3% (a full 168-field check was +24%). With kicks every 10 at 2^290:
    58929 of 657M guarded (~10% of leaves). Whole-database refind, 8 seeds, kicks every 10 at every 2^k
    (PerturbateLowLimit=1000) vs default: old binary 2^200-299 -3.0, 2^300+ -7.3 points; new -3.0/-8.5. So the
    harm from kicks at large 2^k is real, not the overflow. Ordinary moves also overflow, rarely (OverflowCheck=1:
    356 of 2.1G moves at 2^218, 9095 of 5.9G at 2^290 with kicks every 10); not guarded (a check on every move
    costs ~30%).
  * Retuned by effective power (Nov 20, 2026; `mpfn -t` lists each 2^k's effective power). Whole-database refind,
    depth 6, 64 seeds, paired by seed. Kicks every 10 vs none, effective bands of 5: +0 below 30, +0.5..+1.9 at 55-74,
    +2.6..+9.3 at 75-179, -0.1 at 180-184, -2.2..-5.0 at 190-214, -6..-12 above 220. Interval grid 5/7/10/13/16/20/25/
    50/100/200 (bands of 10): below 150 more frequent is better (5 beats 10 by 0.3-0.9); at 150-179 13 is best (+5.2,
    +3.8, +4.5 vs +5.2, +3.7, +3.9 for 10); at 180-209 all within noise of none; from 210 every interval hurts, less
    the rarer it is (200: -0.1..-0.9). New defaults PerturbateLow=13, PerturbateLowLimit=180. Against the old 10/213:
    190-199 +3.1, 200-209 +3.9, 210-219 +1.1 (only 210-212 changed), 170-179 +0.6, 90-149 -0.1..-0.5. A schedule (5
    below 150, 13 at 150-179) would gain those back but the searches now run at effective 190 and up, where kicks
    are off.
  * Left: the ~18 MPFNs above 2^250 not found in 40 x 30000 steps, and the ~100 below 2^100 still never found at
    N=5 (many share their leaf with another MPFN that wins).

**Phase 4 — GPU** (experimental)
* Only after phase 2's dense, map-free state: one warp per walker, chain DB in L2/shared. Search tree branchiness makes this a research item, not a sure win.
* **Table-driven small-prime layouts (Nov 22, 2026).** `Layout=<file>` sets the small primes, their IDs and bit fields
  (configs/layouts/); `mpfn8`/`mpfn10` are built for 8/10 words. Refind, depth 5, 4 seeds, BuildChains=1,
  UnpackedStart=1, LinearPasses=1 (default layout 49.74%):
  - the original 168 primes in the original order, wide wac fields and 3-bit semis: 49.95% (3-bit semis are fine);
  - the 33 least-used small primes dropped (made medium): 48.04% with data/heuristics.txt but 50.05% with heuristics
    refitted for the layout's own chains (`mpfn -C`, `heuristic_stats.py --chains`) - the loss was all extra pruning;
  - 8 words, original 43 wac-a-mole IDs, 84 most-used semis at 3 bits (layout8_wac43.txt, 127 small primes), refitted:
    49.74% (2^300+ 8.9% vs 11.4%, within about 2 s.e.), and about 5% faster than the 12-word default;
  - wac-a-mole primes chosen by usage (chain appearances weighted by held powers: 181, 211, 223, 271, 367, ... in;
    149, 163, 167, 179, 191, 193 out) with 19 as ID 6 (layout8.txt): 46.32% refitted; layout10.txt 45.88%;
  - more wac-a-mole primes in the original order (first 51 IDs): 48.27%; the usage-chosen 51 with all 168 primes: 46.3%.
  So the compact layouts cost nothing, but the wac-a-mole set matters: usage is the wrong criterion. Not yet tested:
  19 as the 6th search prime at depth 6 with the original wac-a-mole set; timing at depth 6 production settings.
  - **Depth 6 by effective band (16 seeds, Nov 22):** the 8-word layouts lost 8-9 points above effective 256. Cause:
    the effective power of 2 (which picks the ScoreMultipliers band, PerturbateLow, and -e's 2^k) was read from 2's
    *packed* sigma chain, and a 9-bit field holds only -255..256, so it wrapped. Now read from the chain's exact wide
    copy. After the fix layout8_wac43 matches the default to within about 1 point below 260 (-3.0 at 260-279);
    layout12_wac43 (since deleted; 12 words, original 43 wac-a-mole IDs, 211 small primes = 125 original semis + 43 mediums most
    often doubled) is within noise everywhere and +1.5 to +2 at effective 160-239. 19 as the 6th search prime costs
    10-15 points at effective 60-179 and 3 at 200-259 (16 seeds; independent of the wrap).
  - **19 as the 6th search prime (Nov 22):** the 8-14 point refind loss is all substitutions. Direct finds are the
    same (2646 with 17 searched, 2645 with 19, one seed, depth 6); substitution wins fall from 798 to 380. subst.db is
    built for 17 searched: its diff lists are by position (2,3,5,7,11,13,17,19,...), 2182 of the 4216 depth-6
    substitutions swap 19, and 3009 change 17's net. Layout= now maps diff positions to IDs and drops substitutions that
    swap a search prime or change a wac-a-mole prime, leaving 2171 usable with 19 searched. SearchWeights on the 6th
    prime (0/4/8/16) changes little. A fair test of 19 needs a substitution database harvested for that search set.
    (Refind forces MinSubst=4/MaxSubst=13, so MinSubst/MaxSubst do not turn substitutions off there.)
  - **subst19.db (Nov 22):** 10925 entries of subst.db touching neither 17 nor a power of 19, plus 1896 harvested by
    tools/harvest_subst.py from depth-6 refinds with 19 searched (60 seeds, 5 rounds; new entries per round 1231, 275,
    171, 120, 99). Depth-6 refind on 16 held-out seeds, by effective band, layout8_s19 + subst19.db vs the default:
    +1 to +4 points at 40-239 (+7.8 at 180-199), -2 to -4 at 240-299 (as layout8_wac43 with 17 searched), and -20 at
    effective 0-19 (18 small MPFNs, pruned every seed). So with matching substitutions 19 is at least as good as 17.
    Caveat: substitutions are harvested from the known MPFNs, so they inflate refind recall for either order; searches
    find few new MPFNs by substitution.
  - **Layouts for high effective powers (Nov 25):** histogram data (default-layout 70-90% shells, effective
    190-300, and the 12-word 19-first 280-289 run) ranks primes by how often they are doubled (power >= 2 at the
    medium-prime checks). At effective 250-300, 62 primes are doubled >= 10% of the time (51 at 190-249). Two 12-word
    layouts kept layout10's wac words: w4 (50 wac IDs, 156 semis ranked by that rate) and w5 (one more wac word of the
    14 most-doubled semis, 64 wac IDs, 142 semis). Search slice at 2^329 (effective 288): w4 costs 1.16x layout10 per
    slice (more semis to fix), w5 0.96x; nothing skipped, so 2:9 and the search fields are wide enough there.
    Refind of the 936 known MPFNs at effective 240-299 (32 seeds) at equal time: layout10 with SettleCount 3500 17.8%,
    w4 16.8%, w5 (SettleCount 3600) 15.4%. At equal SettleCount w5 is 2.6 points below layout10. So neither more semis
    nor a fifth wac word pays at high effective powers; the time is better spent settling. A sixth wac word needs more
    than 64 wac IDs (the needs-work mask is one 64-bit word) and was not tried.
    layout10 review: its 4-bit semis are right (no semi overflows at 2^290). 179 (doubled 9.3% at 190-249) is in no
    layout10 word; adding it as a 4-bit semi (with 398581 at 2 bits) and swapping 557/739 for 569/643 changed
    effective 170-249 refind by -0.2 (28.1% vs 28.3%, 32 seeds), within noise, so layout10 stays.
    Found while testing: a prime above 16384 hashes by its last 5 digits, and prime_database::add(int) returned the
    first ID in a bucket for primes <= 16384, so a layout listing 398581 before 277 credited every chain's 277 to
    398581 (fixed; no shipped layout was affected).
  * Layout10 membership from the histograms (Nov 25, supersedes "layout10 stays" above). 179 had been a medium since
    layout8 picked small primes by chain usage, but the search doubles it 9.4% of the time at effective 190-300.
    tools/layout_from_histograms.py now classifies every prime by its doubled rate there: 431, 499, 631, 433 (wac,
    doubled 7-11%) swapped with 271, 229, 191, 281 (semis, 19-31%); semis are the next 122 primes by doubled rate
    (179, 569, 821, 643, 5167, 2017 in; 3541, 809, 839, 463, 823, 557, 541, 739, 1117, 2437 out to medium); 4 bits
    where P(power >= 5) >= 1e-4; 398581 2 bits. Every wac prime except search prime 17 is now doubled more often than
    every semi, and every semi more than every medium. Refind at effective 200-299 (2052 MPFNs, 16 seeds): 21.60%
    against 21.08%. Rerun the tool as new histograms arrive.
    Width fix: that version padded spare bits into 5-bit fields (419, doubled 6.9%, got 5) while 197, 601, 433 and
    631 (doubled 11-13%) stayed at 3. Now 3n + F = 382 with the most semis whose F 4-bit fields cover every prime with
    P(power >= 5) >= 1e-4, the rest going to the most-doubled: 124 semis, 13 at 4 bits, none at 5. Refind 21.46%
    against 21.60% (same 16 seeds, within noise).
  * Wrapped semi nets (Nov 26). The 230-249 0-70% run asked for 521^20..23, 523^18..21 (23M times at 2^305), 1009^17..20,
    193^21..24 and 373^18..20; no known MPFN has any of them above the 4th power. Exact sums at 2^305 (debug build): 523's
    net was -6..-10 while its 3-bit field read +2/-2, and the field above it was off by one. The packed words add exactly
    as integers, so an overflowed field only decodes wrong while it is out of range: a semi over-held by 4 reads +4, the
    fix raises it by 4 (true net -8, reads 0, "balanced"), and later steps ratchet it up the chain table. About 0.15% of
    leaves at 2^305, each spinning for the rest of its settle count. Fix: a semi fix or wac-a-mole move that reads a net at
    its field's limit (the first wrap always lands there) sums that prime's exact net from the wide chains in use and uses
    it. At 2^305 (ZPrune6 8): 2741 limit reads per 148561 leaves, 292 wrapped and corrected, and the per-step overflow trace
    found no semi overflows left (only 17 at leaf start needing 17^17, which the first move now corrects). The exact sum
    agreed with every in-range packed net in 13.6M samples, trial moves included. Goldens unchanged. Many chains added in
    Nov from "missing" lists (521^15+, 1009^12+, 193^16+, ...) were requested only by wrapped nets.

## Chains requested by wrapped nets removed (Nov 26)

The 219 semi-small chains added Nov 23-25 (149^12.. through 2243^6..8, plus 191^12..13 and 271^12..14, semis when
added) were all at powers above any known MPFN's (max 5) and were requested only because of wrapped packed nets
(fixed in 0a3c456).  They are moved to `data/chains.unused`; `data/chains` is again its Nov 22 self plus the medium
chains the effective 330-339 run lacked: 92723, 103231, 170641, 225289 at powers 1..3 and 26041^3, 26041^4.
chains168.db rebuilt; 21491 is no longer a medium prime (it was met only in a removed chain), which changes the
refind goldens' substitution lines only -- the same MPFNs are found.

Missing chains are now checked before they are reported: a semi fix or unkicked wac-a-mole move that wants a
missing chain compares the read net with the exact one (a wrap could in theory skip the field's limit if a net
changed by 2 or more in one step).  On a mismatch the request is counted as "wraps found by a missing chain" and not
reported; a semi fix takes the exact power if that chain exists.  Kicks past the database are still reported.

**Chains trimmed to known powers (Nov 26).**  `data/chains` now keeps p^e only if e <= (highest power of p in a
known MPFN) + 2, or + 3 for p < 300; 2's chains (the searched 2^k) are all kept.  Known powers come from
`data/mpfn.srt` plus the not-yet-merged finds in the run logs.  5055 chains of 2308 primes moved to
`data/chains.unused` (967 of primes below 100, e.g. 3^151..250, 89^10..50; most of the rest powers 3..4 of
primes above 1000 that no MPFN contains).  16333 raw entries left; chains168.db 5650 chains.  Goldens updated:
search finds the same 23 MPFNs; refind finds -25..+25 of 6484 by configuration, pruning unchanged.  A search that
needs a moved chain reports it (missing chains are now checked against the exact net).
Search primes never report a missing chain, so primes below 25 keep every power under 1.33x their highest known
power (3^..195, 5^..99, 7^..74, 11^..53, 13^..41, 17^..25, 19^..29, 23^..23): 107 chains back from chains.unused;
chains168.db 6051 chains.  Goldens updated (search the same; refind -12..+21 of 6484, pruning unchanged).

## Semi order rules; layout10 reordered; layout12 and layout12w (Nov 26)

work_on_semis fixes the semi words from the last down (random order within a word), so a semi q whose fix changes
semi p's net belongs in a later word than p.  `tools/semi_order.py` places the semis by George's rules -- rule 1:
p | q+1 (e.g. q = 2p-1), rule 2: p | q^2+q+1 (both hard; the 1<->2 and 2<->3 fixes change these factors); rule 3:
p | q^2+1 places the free agents -- packing every word exactly (each word's 4-bit count chosen so the rest is a
multiple of 3 bits).  `tools/layout_from_histograms.py` now runs it on every layout it writes and takes
`--semi-words N` and `--extra-wac`.  (q = 2p+1 never disrupts p at small powers: sigma(q^e) = e+1 mod p.)

* **layout10** (official): same membership and widths, semis reordered: 66 semis on 44 rule-1/2 edges, all
  satisfied; 58 free agents, 25 on rule-3 edges (26 of 34 rule-3 edges satisfied).
* **layout12**: layout10's wac words + 8 semi words, 167 semis (43 more mediums promoted, down to 0.168% doubled);
  95 semis on 68 rule-1/2 edges, all satisfied; 72 free agents.
* **layout12w**: layout10's wac words + a 5th wac word with the 14 most-doubled semis (the 64-ID limit; 8 of them
  5 bits with the spare bits, 6 at 4) + 7 semi words, 147 semis (down to 0.199% doubled).  No wac/semi swap met the
  1.5x rule, so nothing was demoted.  63 semis on 43 rule-1/2 edges, all satisfied; 84 free agents.
Both 12-word layouts run in `mpfn` (12 words) with heuristics_layout10.txt.  Not yet benchmarked.

**Chains back for effective 340-349 (Nov 26).**  Its first three powers (2^383, 391, 393; new exe, so every
request was checked against the exact net) wanted 85 chains, all of them trimmed earlier: powers 1-4 above the
highest known (e.g. 227^7..10, 313^6..8, 337^6..8, 487^6..8, 17^26..27, 41^15..16).  All moved back from
chains.unused; chains168.db 6187 chains.  The keep rule (known + 2, + 3 below 300) is too tight at these powers.

**More chains back from the full 340-349 run (Nov 26).**  All 13 powers (0 MPFNs) wanted 48 more trimmed chains,
most often 563^6, 439^6, 419^8, 619^5, 757^6, 523^8, 431^6, 821^5.  All moved back from chains.unused (data/chains
16573 raw entries).  From now on every missing chain a checked run (missing-chain requests verified against the exact
net) reports is added back, exactly the powers asked for.

**"Sigma chain not found" chains back too (Nov 27).**  Besides the per-power "wanted but missing" summary, threads print
"Sigma chain not found: p^e" (medium-power correction and other carefully_get lookups), which the summary never
counts.  The four runs on the trimmed chains printed 25 such chains, none before the trim: wac primes 1-3 powers
above the kept range (29^19, 31^22..23, 41^17..18, 53^13..14, 59^10..12, 61^13..14, 67^13, 73^11, 79^12, 101^10,
157^10) and 547^7, 797^5, 907^5, 1117^5, 1699^5, 2341^4, 2887^4, 2939^4.  All moved back from chains.unused.
Harvests now check both messages.

**Chains from the 330-340 and 210-229 (l10o) runs (Nov 27).**  27 more (both reports): 67^14 83^10 137^9 137^10 139^10 151^10 193^9 257^9 331^7 337^9 373^8 433^8 439^7 619^6 631^7 631^8 641^6 683^6 769^6 811^6 883^5 919^5 929^4 1087^5 1171^7 1471^6 2657^4 
All moved back from chains.unused.

**15 more chains from the running 230-249, 350-359 (layout12) and 250-269 runs (Nov 27):** 23^24 37^18 37^19 79^13
149^9 281^8 389^5 463^5 661^7 709^6 757^7 967^6 1609^5 2851^5 4861^4.  All moved back from chains.unused.
