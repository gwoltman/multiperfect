# multiperfect

Search for multiperfect numbers (MPFNs): integers n with σ(n) = k·n for some integer k ≥ 3.

`mpfn` starts from a power of two and builds candidate factorizations out of
*sigma chains*, the precomputed factorizations of σ(p^e). It then tries to
balance every prime's exponent:

* **Search primes** (3, 5, … up to the search depth) are enumerated exhaustively,
  pruned by how far each exponent strays from the statistics of known MPFNs.
* **Wac-a-mole primes** are repeatedly re-balanced by randomized local search.
* **Semi-small primes** are fixed greedily during each trial.
* **Medium primes** are assumed to appear once; conflicts are resolved periodically.
* **Big primes** never collide and are only carried along for output.

A state in which every non-search prime balances is checked for being an MPFN,
directly or through a known *substitution* (`subst.db`).

See [docs/PLAN.md](docs/PLAN.md) for a detailed description, known issues and the
modernization roadmap.

## Building

Requires CMake ≥ 3.20, a C++ compiler, and an x86-64 CPU with AVX2/BMI2
(Haswell or Zen 2 and later). Python 3 is needed for the tests.

```bash
cmake -S . -B build
cmake --build build --config Release
```

With Visual Studio, run these from a *Developer Command Prompt*. GCC/Clang
builds are configured but not yet tested.

This builds `mpfn` (small primes packed into 12 64-bit words) and `mpfn8` and `mpfn10`, the
same program compiled for 8 and 10 words (`MPFN_WORDS`) to run the smaller layouts
(`Layout=`, below) faster.

## Running

`mpfn` reads `chains168.db`, `subst.db`, `mpfn.srt` and `mpfn.ini` from the
current directory, so run it from a directory holding copies of the files in
`data/` and `configs/`.

```bash
mpfn 61 70        # search starting powers of two 2^61 .. 2^70
mpfn -e 300 320   # search 2^k whose sigma chain needs 300..320 more twos
mpfn -v           # verify every MPFN in mpfn.srt
mpfn -r           # try to re-find every known MPFN (measures search quality)
mpfn -t           # list each 2^k's effective power
mpfn -L           # print the small-prime layout in use (Layout= file format)
mpfn -C file      # write the chain database built for the layout (from chains) to file
```

`SearchDepth` in `mpfn.ini` sets how many primes after 2 are searched exhaustively
(1 to 8, default 8; `ZPruneN` sets the pruning at level N, below). The number of
small primes and their bit layout are still compile-time constants in
`src/mpfn/mpfn.cpp`.

`HeuristicsFile=heuristics.txt` (copy `data/heuristics.txt`) replaces the
built-in pruning tables with ones fitted from all known MPFNs, per search depth
and prime and without the old cap at 2^125. `configs/mpfn.ini` uses them.
Without `HeuristicsFile` the built-in tables are used. See docs/PLAN.md.

`HeuristicWindow` (default 2.0; `configs/mpfn.ini` uses 8) is how many extra
standard deviations beyond the largest |z| the ZPrune cutoff allows the search uses when choosing which powers
of the next search prime to try. Those powers are chosen before their sigma
chains are added, and a chain can move a power into range, so a margin of 2
skipped most nodes that pass the pruning test (about 98% at depth 8). With 8,
the search tries everything the pruning accepts. `CountLeaves=1` only counts the leaves
of the search tree that survive pruning, to measure a pruning setup.

`BestFirst=1` collects all the leaves of each power of 2 first (cheap compared
with wac-a-mole), ranks them by the sum over the search primes of z², how far
each prime's remaining power is from what the pruning statistics expect, and
runs wac-a-mole on the most promising first. `BestFirstFraction=F` (default
1.0) runs only the best fraction F. Progress
lines (`3^N`) are not printed in this mode. `LeafLog=<file>` writes one CSV
line per wac-a-mole run (leaf features, score along the way, outcome, and how
the run ended: how far from an MPFN, how often it returned to an earlier state,
how many medium-prime powers work_on_queue changed) for analysis with
`tools/leaf_analysis.py`. `NearMissLog=<file>` writes the final state of every
run that ended within `NearMissMax` (default 6) of an MPFN, for
`tools/nearmiss_solve.py`, which tries to repair it exactly with OR-Tools'
CP-SAT solver (`pip install ortools`).

`SearchWeights=w3,w5,w7,...` sets how heavily wac-a-mole's score penalizes
each search prime being out of balance (one weight per search prime, starting
with 3). The default for depth 8 is `2,2,2,4,4,8,8,8`; the original program used
`0,0,2,4,4,8,8,0`, never weighting 3, 5 or 23. The new weights find about twice
as many MPFNs per hour at large 2^k (a depth-5 search of 2^250..2^259) but are
no better and about 20% slower at small 2^k (2^160..2^165); see docs/PLAN.md.
`Weight2=w` (default 1) adds w times how far the net power of 2 lies outside
0..`Weight2Max` (default 3, the multiplier's power of 2). It raises refind
recall at depths 5, 6 and 8; `Weight2=0` is the original scoring (docs/PLAN.md).
`ScoreMultipliers=m1,m2,...` scores 2 and the search primes by their distance
from the net powers each listed multiplier leaves (10: one 2 and one 5, others
0; 9: two 3s), using the closest; `m1|m2` is one target allowing either
multiplier's power for each prime. The default, `ScoreMultipliers=auto`, picks
by the effective power of 2 (the power of 2 still to generate after 2's sigma
chain), from `tools/multiplier_map.py`: the known MPFNs' multiplier when one has
more than 75% of them nearby (9 for effective 2^116..184, 10 for 199..333), else
the top two combined (`9|10` for 185..198, `10|11` above 333).
`ScoreMultipliers=0` restores the original scoring. `ScoreBand=1` and
`ScoreQuad=q` are experimental shapes (docs/PLAN.md); neither helped.
The score adds `MoleWeight` times the number of wac-a-mole primes out of balance to `SearchScale`% (default 100) of
the search-prime terms above. `MoleWeight` defaults to 2 at `SearchDepth` 7 or less, which re-finds 8-17% more known
MPFNs at 2^250..2^300 at depths 5 and 6 and uses slightly less CPU, and to 1 (the original) at depth 8, where 2 is
slightly worse.
`Perturbate=N` forces a random overshoot (+3 powers) every N wac-a-mole steps (default 16383, never within
SettleCount; a kick to a power with no sigma chain is skipped). `PerturbateLow=N` (default 13; 0 turns it off) uses N
instead below effective power of 2 `PerturbateLowLimit` (default 180; the effective power is what is left to generate
after 2's sigma chain). Frequent kicks free MPFNs that wac-a-mole otherwise almost never reaches at small 2^k:
refind recall at depth 6 (kicks every 10 against none, by effective power) rises 1-2 points at 60-79, 3-9 points at
80-179, is unchanged at 180-189, and falls 2-5 points at 190-212 and 7-10 points above 230. The best interval is 5
below about 150 and 13 at 150-179; above 180 every interval from 5 to 200 is no better than none, and the frequent
ones are much worse. So kicks are on below effective 180 only (they were on below 213 until Nov 20, 2026, which
cost 3-4 points at effective 190-212). `PerturbateAmount=a` (default 3; negative means a
random 1..|a|) sets the size of a kick; no other size did better. A kick ignores the prime's own net count, and the
next kick often picks the same prime again; `PerturbateGuard` (default 1) skips a kick that would push any prime's
net count out of its bit field (the kicked prime's own, or one its new sigma chain changes: 79..199 hold only -15..16
or -7..8, and an overflow sent them to powers 15-19); 2 shrinks such a kick to the largest that fits instead; 0 is the
old behavior. Recall is the same either way; the check costs about 5% of leaf time where kicks are on. It is skipped
for about 1 kick in 40,000. `OverflowCheck=1` (a diagnostic, about 30% slower) also counts the ordinary wac-a-mole
moves that overflow a field, which are not guarded: about 1 in 6 million below effective 2^213, 1 in 600,000 at 2^290.
With `PruneStats=1` the summary reports the kicks made, wanted and guarded.

`ZPrune1=c1` … `ZPruneN=cN` (percent) set the pruning, a sum-of-z²
cut: a node at depth d is kept when Σz² over the search primes up to d is at
most the chi-square quantile with d degrees of freedom for coverage c_d. The
known MPFNs' Σz² follow that distribution closely, so c_d is about the share of
them a search keeps through depth d (`tools/zsq_stats.py --zprune c1,...,cN`
reports it exactly). Levels left out use 99.9. The older per-prime box pruning
(`PruneN`, `DefaultPrune`: every search prime within N standard deviations) has
been removed; mpfn prints a note if an ini still sets it. `PruneStats=1` adds a line per 2^k with
the nodes kept/tested at each depth, the share of CPU spent walking the tree, and the
share of leaf time spent in the medium-prime conflict checks (work_on_queue).
`ZPruneLeafMin=c` also drops leaves at or inside coverage c, so wac-a-mole runs only on
the band between c and the last ZPrune value, e.g. `ZPrune6=80` with `ZPruneLeafMin=60` searches the 60-80% shell
that searches of the most likely leaves skipped (`zsq_stats.py --zprune ... --leaf-min 60` gives its share).

`MediumCounts=1` (the default) keeps the medium-prime counts of the conflict checks between
calls and updates them from the sigma chains whose power changed, visiting only the medium
primes out of balance; `MediumCounts=0` rebuilds them on every check, as earlier builds did.
The results are identical (every golden case reproduces bit-exactly either way;
`tests/golden.py --set MediumCounts=0` checks it), the checks take about half the time (14% of
leaf time to 7% at 2^290), and a search uses 4-5% less CPU.
`MediumCountsCheck=1` compares the counts with a full rebuild on every check (debugging).
Two experiments build on it, neither of which changed how many known MPFNs `-r` re-finds
(8 seeds, within noise at every 2^k band): `ConflictWeight=w` adds w times the number of
medium primes out of balance to each first-better-of trial's score (and costs about 60% more
time), and `RepairNow=1` repairs a medium conflict right after the step that created it
rather than at the next `ConflictCheckCount` check.

`BuildChains=1` builds the sigma chains database in memory at startup from the raw chains
(copy `data/chains` next to mpfn as `chains`), running the massage and massage1 steps
(src/chainbuild/chainbuild.cpp, shared with the two programs), instead of reading
chains168.db; the result is the same database (every golden case is bit-exact).
`BuildChains=2` also rebuilds it before each 2^k with only that power of two's chain, as
`massage k` does. A prime met in only one of the remaining chains is then a big prime that
can never conflict: about 2230 medium primes instead of 2958, 34% fewer medium-list
entries. The rebuild takes about a second; 2^60..2^70 finds the same MPFNs with the same
statistics, and 2^290 runs at the same speed.

`Layout=<file>` replaces the original layout of the 168 small primes (which primes are
small, their IDs and their packed bit fields). The file has one line per 64-bit word, `wac`
or `semi` followed by `prime:bits` fields from bit 0 up (`#` starts a comment). IDs follow
the fields in order: the first must be 2, IDs 1..SearchDepth are the search primes, the
`wac` words come first and hold the search and wac-a-mole primes (at most 64), and each
`semi` word is one block of semi-small primes. Fields are 2..16 bits; a field holding n bits
counts -(2^(n-1)-1) .. 2^(n-1). Packed add/sub use 64-bit lanes when a field crosses bit 32.
IDs 0..6 may be left positive in an MPFN (the multiplier); every other small prime must be
zero. The layout may use fewer words than the program was built for (`mpfn8` for 8 words,
`mpfn10` for 10, `mpfn` for 12). A layout needs `BuildChains=1` or `2` (the chain database
is built for its small primes) and `UnpackedStart=1` (its fields for 2 and the search
primes are sized for wac-a-mole, not the search tree), and pruning statistics fitted to its
chains: `mpfn -C chains_x.db` in a directory holding `chains` and an `mpfn.ini` with the
`Layout=`, then `tools/heuristic_stats.py --chains chains_x.db --search-primes
3,5,7,11,13,17,19,23 --fit heuristics_x.txt` (the primes of IDs 1..8) and
`HeuristicsFile=heuristics_x.txt`. Layout files are in `configs/layouts/`: `layout168.txt`
is the original layout, `layout8_wac43.txt` an 8-word one that keeps the original 43
wac-a-mole IDs and re-finds as many known MPFNs as the original at depth 5 (refitted
statistics), about 5% faster. Choosing the wac-a-mole primes by how often the chains
generate them (`layout8.txt`, `layout10.txt`) re-finds 3-4 points fewer.

`SubstFile=<file>` (default `subst.db`) names the substitution database. Its `diff:` lines give the changes in
2, 3, 5, 7, 11, 13, 17, 19, 23, ... by position; with `Layout=` they are mapped to the layout's IDs, and a
substitution is used only when it changes nothing but search primes and swaps no search prime. `subst.db` was
built with 17 as the 6th search prime; `data/subst19.db` is for 19 as the 6th (`configs/layouts/layout8_s19.txt`):
the 10925 entries of subst.db that touch neither 17 nor a power of 19, plus substitutions harvested from refinds with
19 searched by `tools/harvest_subst.py` (60 seeds, 12803 entries). Refind forces substitutions on (MinSubst=4,
MaxSubst=13); they find few new MPFNs in searches (2 of 457 in the week to Nov 22).

`HistogramFile=<file>` appends, after each 2^k, a block starting
`2^k effective E samples S net samples S0 S1` (S = medium-prime checks sampled, one in
four), then `M p n1 n2` for each medium prime p generated at least once in n1 samples (at
least twice in n2), `H p c0 c1 ...` the number of samples in which small prime p had power
0, 1, ... (the last of 64 bins counts 63 and higher), `T p c0 c1 ...` the powers wac-a-mole
tried for wac-a-mole prime p, and the small primes' net powers: `NS p v c c ...` at the start
of wac-a-mole (S0 samples) and `NW p v c c ...` every `NetHistogramEvery` (default 64) steps
during it (S1 samples), each the counts of nets v, v+1, ... (clamped to -64..63; -2048..2047 for 2 and 3). It costs
about 2% CPU, does not change the search, and gives the same file for any number of threads.

`UnpackedStart=1` builds each leaf in unpacked net powers (a signed 16-bit lane for 2 and the
search primes, 8-bit for the rest, so nothing can overflow): the search primes' chains, the
medium repair at the leaf, and the first linear pass. Then every small prime whose net would
not fit its packed bit field has its power changed by its net, as a linear-pass step does,
repeated until all fit (at most 8 rounds), and only then are the nets copied into the packed
fields; a leaf whose 2 or search prime would not fit is skipped. Use it with
`LinearPasses=1`: without corrections it gives exactly the packed `LinearPasses=1` results,
and one linear pass does not change how many known MPFNs `-r` re-finds (8 seeds). The search
tree's pruning reads the unpacked nets, which are exact. `PruneStats=1` reports, per 2^k,
the leaves packed, corrected (and the number of corrections) and skipped.

LeafLog, NearMissLog and DataLog also work with `-r`.

`ContinueAfterBalance=N` (default 0): when wac-a-mole balances the middle primes
but the result is not an MPFN (and no substitution makes one), change the power
of k random wac-a-mole primes by one and rebalance, up to N more times, using the
steps of the leaf's SettleCount that are left (k grows when it lands on a
balanced state it has already seen). A line per 2^k reports the extra balanced
states and MPFNs. `DataLog=file` writes every balanced state (B lines: net
powers of 2 and the search primes) and, for 1 leaf in `DataTrajSample` (default
64), its wac-a-mole trajectory every `DataTrajEvery` (10) steps (T lines) and
outcome (E lines), for fitting the scoring function.

`RefindTrace=1` (with `-r`) adds a line per known MPFN after wac-a-mole: whether it found it, whether it balanced,
the closest it came to the MPFN's small-prime powers (sum of |difference|) and when, and the primes still different at
the end. `SelfFeed` changes how a wac-a-mole move picks the power of a prime whose sigma chains feed back into it
(sigma(127^6) contains 127, so 127^5 and 127^6 can both balance it). 0 (default) moves to old + net; 1 moves to the smallest power
that really balances the prime (old + net corrected for the old power's own feed); 2 and 3 use the first and second alternate
power when there is one. The earlier random choice among balancing powers made no difference to refind recall (docs/PLAN.md).

`Threads=N` in `mpfn.ini` runs the search on N worker threads (default 1, the
original sequential search). Each node of the search tree at depth `SplitDepth`
(default 5, capped below `SearchDepth`) is a separate unit of work with its own
random stream, and output is printed in tree order. With a fixed `RandomSeed`
the output depends on `SplitDepth` but not on the number of threads; it differs
from the sequential search, whose random stream runs through the whole tree.
On a 16-core/32-thread Ryzen 9 9955HX, `Threads=32` searches about 19× faster
than one thread. `Threads` affects searches only, not `-v` or `-r`. The subtrees are listed as the search goes, at
most `UnitWindow` (default 256) per thread ahead of the output, because each holds a copy of the search state:
listing all of a 2^k's subtrees up front, as earlier builds did, took 15-18 GB at depth 7 with ZPrune.

## Data

| File | Contents |
|---|---|
| `data/chains` | Raw sigma chain factorizations (much of it from Ron Sorli). |
| `data/chains168.db` | Processed sigma chains for 168 small primes, read by `mpfn`. Exactly the output of `massage` + `massage1` on `data/chains` (checked by the tests). |
| `data/chains.unused` | Raw sigma chains (data/chains format) removed from `data/chains`: the 219 semi chains added Nov 23-25, 2026 only because wrapped packed nets asked for them, then (Nov 26) every chain more than 2 powers above the prime's highest power in a known MPFN (3 for primes below 300; 2's chains are kept; primes below 25 keep powers under 1.33x the highest known). Not read by any program. |
| `data/subst.db` | Substitutions that convert near-misses into MPFNs. |
| `data/mpfn.db` | Known MPFNs (5986 entries: 5880 from 2022, 106 found Nov 2026), the master list; add new MPFNs here. |
| `data/mpfn.srt` | `mpfn.db` sorted by `tools/sort_mpfn.py` (by power of 2, then 3, …), read by `mpfn`. |
| `data/heuristics.txt` | Pruning statistics fitted from `mpfn.db` by `tools/heuristic_stats.py --fit` (optional, `HeuristicsFile=`). |

`tools/verify_mpfn.py` checks every known MPFN with exact arithmetic, without
using the chain database. `tools/check_chains.py` verifies the arithmetic of
both chain files. Both run under `ctest`. `tools/make_raw_chain.py p e`
computes a new raw chain entry. After editing `data/mpfn.db`, run
`tools/sort_mpfn.py` to regenerate `data/mpfn.srt` (a test checks it is current).

The list of known multiperfect numbers builds on Achim Flammenkamp's
database (<https://wwwhomes.uni-bielefeld.de/achim/mpn.html>).

## Tests

```bash
ctest --test-dir build -C Release
```

`tests/golden.py` runs verify, refind (two pruning settings), a complete small
search, a tightly pruned 2^373 search and the chain builder, and compares their
output with `tests/golden/*.gz`. The goldens were captured from the 2022
sources (plus fixes for an uninitialized read that made runs nondeterministic
and a crash). The program has its own random number generator (the same
sequence as MSVC's `rand()`), so the goldens should hold on any platform.
Refactors must reproduce them exactly. After an intentional behavior change,
regenerate them with `python tests/golden.py --update`.

## History

The program was developed from 1997 onward. `docs/history/` holds the
original design notes and timing experiments.

## License

MIT, see [LICENSE](LICENSE).
