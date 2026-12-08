// MPFN.CPP - Find MultiPerfect Numbers
// Author: George Woltman
// Address: woltman@alum.mit.edu
// Copyright 1997-2026 George Woltman.  MIT License, see LICENSE.
//
// Thanks to Ron Sorli for much of the Sigma Chains Database
//

// Linux compile:
// g++ -g -O2 -o a4c.out -march=native mpfn.cpp

// IDEAS/QUESTIONS:
// 1) How can we improve the success rate in finish_search?
// 2) Can we systematically generate more substitutions?
// 3) Are the wide substitutions worthless?
// 4) Should we loop trying to find a second solution?
// 5) Sometimes there are multiple solutions in the bigger primes, can these be identified and searched?
// 6) Analyze the assembly code to see if it can be improved.
// 8) Should we adjust the number of medium primes?

// 9) Are small power arrays allocated on 16-byte boundaries for best xmm loading?
//	How about 64-bytes to minimize cache faults (esp. num_small_primes == 62)?

// 12)  Improve TRY_LARGER_POWER_FIRST code.

// 13)  Implement "combo small primes".  Like 37/73, 547/1093 where a change to 1093 always 
//      affects 547.  Implement smarter fixes to small powers that are out of whack
//      where for each current-powers/desired-changes we pre-compute which new sigma
//      chains would cure our deficit.

// 14)  Change scoring to take into account how close pow2 and pow3 are to a good result.
//      Fewer good/bad ratio but the goods that are produced are more likely MPFN.
// 15)  With larger num_small_primes, an option to work on lrger ones first?  Maybe upper half then next quarter, then last quarter.
// 16)  Create a DB of prime small prime groups ???  Would tell us what works well in fixing two (or more) primes at once?
// 17)  AVX2 support
// 18)  Score_it could use SSE/AVX instructions to find 0x7F powers
// 19)  Support WAC_A_MOLE_SMALL_PRIMES = 70 if SEARCH_DEPTH >= 6?
// 22)  When semi-small primes cannot be fixed, work on a wac-a-mole prime that will change a semi-small that is out of balance

// 24)  Poor man combos.  In score_it don't flag 31 if 61 is broken, 37/73, etc.

// 26)  Desupport  !POPCNT
// 27)  AVX2 for 8-bit compare and scoring
// 28)  Swap 17 and 19 in search_depth...19 is a little more volatile than 17
// 33)  Profile.  Pick best conflict counter.
// 34)  Merge big_prime_database and prime_database -- we'll still have 16-bit IDs.
// 37)  Can we come up with a better semi-small strategy/implementation?
// 38)  Can we make "Sigma chain not found: 2695411^2" a big prime because only 5390821 can be in a conflict?   I'm sure there are others (8104980127).
// 40)  Linear search pass 1 should use the fact that net_powers is always positive
// 41)  Reimplement full_search
// 42)  Reimplement true in-place wac-a-mole rather than first-better.  Saves having to copy trial_powers
// 43)  Speed up semi-primes by keeping n^2 sigma chains (subtracting p^x and adding p^y)
// 44)  Different finish_search schemes?  Like after applying a wac-a-mole change, don't change it again for a certain period of time?  Or, keep a map
//	of small power combos tried and make sure we don't try it again?  Or score based on how many other primes will be changed by a new sigma chain?
//	Create bitmap of all powers currently in balance, each sigma chain also has a bitmap, then for each wac-a-mole prime needing work or old-sigma-chain
//	bitmap and new sigma-chain bitmap, AND with currently-in-balance bitmap, popcnt for a "devastation index".
//	Or rather than doing work-on-semis for each trial_powers, do the add/sub sigma chains and count the out-of-whackness, then do the semis on the best one.
//	Or score based on whether two-power, three-power, etc. are on track for a solution?  
//   Try a breadth-first recursive search, where subsequent levels are aborted if they get a previous level out of whack
// 45)  Output message is STRICT SCORING in effect.  Make the STRICT_SCORING multiplier settable.  Make 19s more important than 11s?
// 46) To help outlier search, option to NOT search from 0.0 to 2.x sigmas, but do search 2.x to 4.x sigmas
// 47) Make SEARCH_DEPTH (and more compile time options) available from mpfn.ini
// 48) Print out stddev when an MPFN is found:  Handy to see if new MPFN is due to expanded search range
// 49) Option to keep looking for a solution after a non-winner is found.  Possibly banning certain sigma chains so that we hamper refinding the same solution.
// 50) Semi-strict scoring.  Only add to score if power is "severely" out of whack.  Lets the scoring code find medium-power solutions while also increasing
//    the chance that the solution leads to an MPFN.  I think current STRICT code makes it too hard to find a medium-powers solution.
// 51) Thoughts on how to find a hard medium-power solution when an easily found one is "in the way".
// 52)  Option to not create negative net_powers on SEARCH_DEPTH primes.  We'd like to to a focused high-depth search with sigma from -1.5 to 1.2, but not
//   include any search_depth powers that require getting lucky in big conflicts to make net_powers zero.
// 53) Implement a max pow2 option for high power-of-two searches.  Effectively this will let us only search the powers-of-3,5,7 that knock off a good number
//   of the needed powers-of-2.
// 54) *** Change big prime handling.  Once bigs are in balance, mark all sigma chains that would put the bigs out of balance as "no go".  For some time period
//	only play with "go" sigma chains.  Then shuffle bigs a little bit and try again.  May make finding bif MPFNs easier.

// Primes 2,3 need 16 bits
// Primes 5,7,11,13 need 8 bits		  -- first 64-bit word	(6 total)
// Primes 17,19,23,29,31,37,41,43	  -- 2nd 64-bit word	(14 total)
// Primes 47,53,59,61,67,71,73,79	  -- 3rd 64-bit word	(22 total)
// Primes 83,89,97,101,103,107,109,113	  -- 4th 64-bit word	(30 total)
// Primes 127,131,137,139,149,151,157,163 -- 5th 64-bit word	(38 total)
// Primes 167,173,179,181,191,193,197,199 -- 6th 64-bit word	(46 total)
// Primes 211,223,227,229,233,239,241,251 -- 7th 64-bit word	(54 total)
// Primes 257,263,269,271,277,281,283,293 -- 8th 64-bit word	(62 total)
// Primes 307,311,313,317,331,337,347,349 -- 9th 64-bit word	(70 total)
// Primes 353,359,367,373,379,383,389,397 -- 10th 64-bit word	(78 total)
//
// As of 2021-01-09 massage.cpp limits and chains database, we could change
// to 6 bits at prime 41, 5 bits at prime 101, 4 bits at prime 839.
//
// Suggesting this layout (12 bits for 2&3, 8 for 5-17, 7 for 19-41, 6 for 43-127, 5 for higher.
// There are 4 wasted bits in the 10 6-bit values & 12 5-bit values in a 64-bit word.  Maybe use that for combos???
// Primes 2,3,5, 7,11,13,17		  		  -- 1st 64-bit word (7 total)		12 12 8 = 32, 8 8 8 8 = 32
// Primes 19,23,29,31, 37,41,43,47,53		 	  -- 2nd 64-bit word (16 total)		7 7 7 7, 7 7 6 6 6 = 32
// Primes 59,61,67,71,73, 79,83,89,97,101		  -- 3rd 64-bit word (26 total)		6 6 6 6 6, 6 6 6 6 6 = 30
// Primes 103,107,109,113,127 131,137,139,149,151,157	  -- 4th 64-bit word (37 total)		6 6 6 6 6, 5 5 5 5 5 5 = 30
// Primes 163,167,173,179,181,191,193,197,199,211,223,227 -- 5th 64-bit word (49 total)		5 5 5 5 5 5 = 30
// Primes 229,233,239,241,251,257,263,269,271,277,281,283 -- 6th 64-bit word (61 total)
// Primes 293,307,311,313,317,331,337,347,349,353,359,367 -- 7th 64-bit word (73 total)
// Primes 373,379,383,389,397,401,409,419,421,431,433,439 -- 8th 64-bit word (85 total)
// Primes 443,449,457,461,463,467,479,487,491,499,503,509 -- 9th 64-bit word (97 total)
// Primes 521,523,541,547,557,563,569,571,577,587,593,599 -- 10th 64-bit word (109 total)

// Or really cram bits in, by figuring out the smallest and largest values we're likely to see (use NET_POWER_STATS).
// The first linear pass in finish_search only sees positive values, we'll need to cope with that.
// This layout here should work except for very large powers of two.
// Primes 2,3,5, 7,11,13,17						   -- 1st 64-bit word (7 total)		12 12 8 = 32, 8 8 8 8 = 32
// Primes 19,23,37,41,43, 29,31,47,53,59				   -- 2nd 64-bit word (17 total)	7 7 6 6 6, 7 7 6 6 6 = 32
// Primes 61,67,79,83,89,97, 71,73,101,103,107,109			   -- 3rd 64-bit word (29 total)	6 6 5 5 5 5, 6 6 5 5 5 5 = 32
// Primes 113,127,131,137,163,167,179, 139,149,151,157,191,193,199	   -- 4th 64-bit word (43 total)	5 5 5 5 4 4 4 = 32, 5 5 5 5 4 4 4 = 32
// Primes 173,181,197,211,229,233,239, 223,227,263,277,241,251,257	   -- 5th 64-bit word (57 total)	5 5 5 5 4 4 4 = 32, 5 5 5 5 4 4 4 = 32
// Primes 281,307,337,379,269,271,283, 293,311,313,317,331,347,349,353     -- 6th 64-bit word (72 total)	5 5 5 5 4 4 4 = 32, 4 4 4 4 4 4 4 4 = 32
// Primes 359,367,373,383,389,397,401,409, 419,421,431,433,439,443,449,457 -- 7th 64-bit word (88 total)	4 4 4 4 4 4 4 4 = 32, 4 4 4 4 4 4 4 4 = 32
// Primes 461,463,467,479,487,491,499,503, 509,521,523,541,547,557,563,569 -- 8th 64-bit word (104 total)
// Primes 571,577,587,593,599,601,607,613, 617,619,631,641,643,647,653,659 -- 9th 64-bit word (120 total)
// Primes 661,673,677,683,691,701,709,719, 727,733,739,743,751,757,761,769 -- 10th 64-bit word (136 total)
// Primes 773,787,809,811,821,823,827,829, 839,853,859,877,881,911,919,937 -- 11th 64-bit word (152 total)
// Primes 941,953,991,1093,1129,1171,1201,1279 1723,1801,1861,1873,3121,3541,3833,5419 -- 12th 64-bit word (168 total)
// NOTE:  Some of the primes above 795 were replaced with larger primes that conflict more frequently.  For example 1723 appears in 41^2 chain,
// 1093 appears in 3^6 and 151^2, 1279 appears in 71^2, etc.
// Can we safely switch to 3 bits at some point???

// We could completely eliminate negative values by having net_powers track the powers added which we compare/subtract from
// the sigma chain power.
// DANGER: Added powers can be negative!!! Happens when a medium prime power is added which subtracts
// multiple prime^1 chains, then later the chains that generated the medium prime are subtracted.

//
// Standard include files
//

#include "assert.h"
#include "ctype.h"
#include <fstream>
#include "fcntl.h"
#include <iostream>
#include <map>
#include <iterator>
#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <deque>
#include <memory>
#include <mutex>
#include <iomanip>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>
#include "emmintrin.h"
#include "xmmintrin.h"
#include "smmintrin.h"
#include "immintrin.h"
#include "chainbuild.h"
#if defined (__linux__) || defined (__APPLE__)
#include <x86intrin.h>
#define _rotr64(a,b)		__rorq(a,b)
#define _BitScanForward64(a,b)	*(a) = __bsfq(b)
#define _BitScanReverse64(a,b)	*(a) = __bsrq(b)
#include "stdlib.h"
#include "inttypes.h"
#include "unistd.h"
#include <strstream>
using std::strstreambuf;
using std::istrstream;
using std::ostrstream;
using std::strstream;
#define _O_CREAT O_CREAT
#define _O_TRUNC O_TRUNC
#define _O_WRONLY O_WRONLY
#define _O_TEXT 0
#define _open open
#define _write write
#define _close close
#define stricmp strcasecmp
#define TRUE 1
#define FALSE 0
#define __cdecl
#else
#include "io.h"
#include <strstream>
#include "windows.h"
#define stricmp _stricmp
#endif
#include "math.h"
#include "memory.h"
#include "stdio.h"
#include "stdlib.h"
#include "string.h"
#include "time.h"
#undef small

#define INI_FILE	"mpfn.ini"
#include "inifiles.c"

#define STRINGIFY(x) STRINGIFY2(x)
#define STRINGIFY2(x) #x

// At present the world is divided into several groups of primes:
// The searched small primes - a complete search is done on these primes.
//	This is the first 14 primes (less than 44 based on SEARCH_DEPTH).
// The wac-a-mole small primes - (less than a few hundred based on WAC_A_MOLE_LIMIT).  The sigma chains for
//	these primes are changed one at a time usually taking the best of severiveral using a scoring function.
//      Conflicts are likely in this group of primes.
// The semi-small primes - (less than a few hundred based on NUM_SMALL_PRIMES).  These are worked on
//	before the wac-a-mole small primes.  Conflicts are possible.
// The medium-sized primes - conflicts are possible.  Conflicts are resolved occasionally by work_on_queue.
// The big-sized primes - conflicts are not possible.

// Although there is no requirement to do so, I've used the definitions above to determine storage requirements.
// The small primes are stored in a dense array.  The rest are stored as a zero-terminated list in a sigma chain.
// I need to study the tradeoffs of dense vs. sparse storage and where the breakeven point should be.

//
// #defines
//

#define MAX_SEARCH_DEPTH		8		// Search depth is set at run time (SearchDepth in mpfn.ini); the prime ID
						// ordering of the packed small-prime layout only works up to 8
// The packed small-prime powers occupy NUM_SMALL_PRIME_WORDS 64-bit words, fixed at compile time (cmake -DMPFN_WORDS=n,
// default 12, any of 4..16).  Which primes are small, their IDs and their bit fields come from the layout table at run
// time (Layout=<file> in mpfn.ini, default the original 168-prime layout; see init_layout).  The layout may use fewer words
// than compiled: the words left over stay zero.  A field is at least 3 bits, so at most MAX_SMALL_PRIMES small primes fit.
#ifndef MPFN_WORDS
#define MPFN_WORDS			12
#endif
#define NUM_SMALL_PRIME_WORDS		MPFN_WORDS
static_assert (NUM_SMALL_PRIME_WORDS >= 4 && NUM_SMALL_PRIME_WORDS <= 16 && NUM_SMALL_PRIME_WORDS % 2 == 0,
	       "MPFN_WORDS must be an even number of words from 4 to 16");
#define MAX_SMALL_PRIMES		((NUM_SMALL_PRIME_WORDS * 64 / 3 + 31) / 32 * 32 > 256 ? 256 : (NUM_SMALL_PRIME_WORDS * 64 / 3 + 31) / 32 * 32)
int	NUM_SMALL_PRIMES = 168;		// Small primes in the layout (IDs 0 .. NUM_SMALL_PRIMES-1)
int	WAC_A_MOLE_LIMIT = 43;		// IDs below this are in the wac-a-mole words (at most 64)
int	NUM_WAC_A_MOLE_WORDS = 4;	// Words holding the search and wac-a-mole primes; the rest hold semi-small primes
#define NUM_WAC_A_MOLE_PRIMES		(WAC_A_MOLE_LIMIT-SEARCH_DEPTH-1)
#define NUM_SEMI_SMALL_PRIMES		(NUM_SMALL_PRIMES-WAC_A_MOLE_LIMIT)
#define NUM_LINEAR_SMALL_PRIMES		(NUM_SMALL_PRIMES-SEARCH_DEPTH-1)
#define NUM_SEMIS_PER_BLOCK		16

int	SEARCH_DEPTH = 8;		// Number of small primes after 2 searched exhaustively (1..MAX_SEARCH_DEPTH)

#define MAX_PRIME_DATABASE_SIZE		5000
#define PRIME_DATABASE_SIZE		prime_database.get_num_ids()
#define BIG_PRIME_DATABASE_SIZE		30000
#define SIGMA_CHAIN_DATABASE_SIZE	15000
#define LIST_SIZE			120000
#define BIG_LIST_SIZE			10000
#define SUBST_HASH_SIZE			32768
//#define NET_POWER_STATS					// Output stats on min/max net powers

// Sum-of-z^2 pruning (ZPrune1..ZPruneN, percentages; levels left out use 99.9): a node at depth d is kept when the sum
// over the search primes p <= d of z^2 is at most ZPRUNE_R2[d], the chi-square quantile with d degrees of freedom for
// that coverage (the known MPFNs' sums follow it closely; tools/zsq_stats.py).
float	ZPRUNE_COVERAGE[MAX_SEARCH_DEPTH+1];
float	ZPRUNE_R2[MAX_SEARCH_DEPTH+1];
// ZPruneLeafMin=c: at the last search depth also drop leaves with sum z^2 at or below the chi-square quantile for c, so
// wac-a-mole runs only on the band of leaves between coverage c and ZPruneN (the less likely ones past searches skipped)
float	ZPRUNE_LEAF_MIN = 0.0f;
float	ZPRUNE_LEAF_MIN_R2 = 0.0f;
int	PRUNE_STATS = FALSE;
// MediumCounts=1 (default): keep work_on_queue's medium-prime counts between calls and update them from the sigma chains that changed,
// instead of rebuilding them on every call (same results; MediumCounts=0 rebuilds).  MediumCountsCheck=1 compares them with a full rebuild each call.
int	MEDIUM_COUNTS = 1;
int	MEDIUM_COUNTS_CHECK = 0;
// ConflictWeight=w (needs MediumCounts=1): first-better-of trials add w times the number of medium primes out of balance
// (generated a different number of times than their power: a conflict the next medium check will have to repair)
int	CONFLICT_WEIGHT = 0;
// RepairNow=1 (needs MediumCounts=1): repair medium conflicts right after the wac-a-mole step that created them
int	REPAIR_NOW = 0;
// BestOf=n (Strategy 2 and 4): score n trials (different primes) and take the best, instead of the first better of
// FirstBestTrials.  If the best is more than MaxWorseScore worse, keep trying single trials as first-better does.
int	BEST_OF = 0;
// BrokenWeight=b: a trial's score adds b for each wac-a-mole prime it moves out of balance (balanced before the trial)
int	BROKEN_WEIGHT = 0;
// LeafSample=n (benchmarks): run wac-a-mole on 1 leaf in n only, chosen by a hash of the leaf's search powers (the same
// leaves whatever the other options).  BalanceStats=1: add to each 2^k's summary the deficits of the balanced runs
// and how close the others came (the fewest wac-a-mole primes out of balance after an accepted move).
int	LEAF_SAMPLE = 0;
int	BALANCE_STATS = 0;
// ConflictStats=1 (needs Threads=1): follow every medium conflict wac-a-mole creates and how it ends, and whether each
// first-better-of trial creates one; print a summary with each stats line.  Does not change the search.  ConflictStats=2
// also lists every medium's count of conflicts born (not just the 12 most conflicted).
int	CONFLICT_STATS = 0;
// HistogramFile=<file> (needs MediumCounts=1): append, after each 2^k, how often each medium prime was generated, how
// often each small prime held each power, and the powers wac-a-mole tried for each wac-a-mole prime (sampled; cheap).
char	HISTOGRAM_FILE[260] = {0};
// BuildChains=1: build the sigma chains database in memory from the raw chains (the file "chains", a copy of
// data/chains) with the massage and massage1 steps, instead of reading chainsNNN.db.  BuildChains=2: also rebuild it
// before searching each 2^k, keeping only that power of two's chain, so a prime met in only one of the chains left
// (counting 2^k's) is a big prime that can never conflict rather than a medium prime
int	BUILD_CHAINS = 0;
// UnpackedStart=1: build each leaf in unpacked net powers (a signed lane per small prime, which cannot overflow): the search
// primes' chains, the leaf's first linear pass (in the leaf's random order), then correct any prime whose net would not fit
// its packed bit field (as a linear-pass step does, repeated up to 8 rounds), and only then copy into the packed fields.
// A leaf whose 2 or search prime would not fit, or that does not settle, is skipped.  The medium repair and wac-a-mole
// follow in the packed fields as before.  Without any correction this is exactly LinearPasses as before.
int	UNPACKED_START = 0;
int	NET_HISTOGRAM_EVERY = 64;	// HistogramFile: sample the net powers at wac-a-mole's start and every this many steps
static std::string raw_chains;			// The raw chains, read once
static thread_local bool medium_counts_valid = false;	// Cleared when medium_powers_above_one is reset or changed outside work_on_queue
static inline void invalidate_medium_counts () { medium_counts_valid = false; }
// ContinueAfterBalance=N: after wac-a-mole balances the middle primes without making an MPFN, kick k random wac-a-mole
// primes by one power and rebalance, up to N more times, within what is left of the leaf's SettleCount
int	CONTINUE_AFTER_BALANCE = 0;		// PruneStats=1: print nodes tested/kept per depth and the CPU split per 2^k
int	HEURISTICS_BEFORE_PREP = FALSE;
int	STRATEGY = 1;
int	SEMI_SETTLE_COUNT = 3;
int	SETTLE_COUNT = 300;
int	BIG_SETTLE_COUNT = 20;
int	CONFLICT_CHECK_COUNT = 30;
int	PERTURBATE = 0x3FFF;
// PerturbateLow=N (default 13, 0 = off): below effective 2^PerturbateLowLimit (default 180; the effective
// power of 2 is what is left to generate after 2's sigma chain) use Perturbate=N.  Frequent forced kicks free hard MPFNs
// at small 2^k (trapped near another balanced state) but slightly hurt the common ones at large 2^k (docs/PLAN.md).
// PerturbateAfter=S: no kicks during a wac-a-mole run's first S steps.
int	PERTURBATE_LOW = 13;
int	PERTURBATE_LOW_LIMIT = 180;
int	PERTURBATE_AFTER = 0;
int	UNIT_WINDOW = 256;			// UnitWindow=n: Threads lists at most n * Threads subtrees ahead of the output
int	PERTURBATE_GUARD = 1;			// PerturbateGuard: a kick that would overflow a net count: 0 = do it anyway, 1 = skip it, 2 = shrink it to fit
int	OVERFLOW_CHECK = 0;
// Diagnostics for compact layouts, printed at the end of -r with UnpackedStart or OverflowCheck: per small prime, how
// many leaves were skipped because its net did not fit its field at the leaf's start (DIAG_SKIP), how many wac-a-mole
// moves would overflow its field (DIAG_OVERFLOW, OverflowCheck=1), and the smallest and largest offending nets
enum { DIAG_SKIP, DIAG_OVERFLOW, DIAG_SEMI, DIAG_KINDS };
// Sigma chains a semi fix or a wac-a-mole move wanted but the database lacks (by small-prime ID and power), so they can be
// added to data/chains; printed at the end of a search or refind.
static std::atomic<long long> missing_chain[256][64];
static inline void note_missing_chain (int p, int power) { if (power < 64) missing_chain[p][power]++; }
struct diag_count { std::atomic<long long> n{0}; std::atomic<int> lo{1 << 30}, hi{-(1 << 30)}; };
static diag_count diag_counts[DIAG_KINDS][256];
static thread_local int overflow_prime;
static thread_local int overflow_value;
static void diag_note (int kind, int p, int v)
{
	diag_count &d = diag_counts[kind][p];
	d.n++;
	for (int lo = d.lo; v < lo && !d.lo.compare_exchange_weak (lo, v); ) ;
	for (int hi = d.hi; v > hi && !d.hi.compare_exchange_weak (hi, v); ) ;
}			// OverflowCheck=1: count wac-a-mole moves (not kicks) that overflow a packed net field (diagnostic, slower)
int	PERTURBATE_AMOUNT = 3;			// PerturbateAmount=a: a kick adds a powers (negative: a random 1..-a)
int	FIRST_BEST_TRIALS = 3;
int	SEARCH_LOOPS = 1;
int	MUST_FIX_SELF = 1;
// SelfFeed: how wac-a-mole picks p's new power when p's own sigma chains feed back into p (sigma(127^6) contains 127).
// p is balanced by exponent e when e - own(e) == G, where own(e) is the number of p's in sigma(p^e) and G = old + net - own(old)
// is the number of p's all the other chains generate.  The legacy move old + net is exact only when own(new) == own(old).
//   SelfFeed=0 (default): the legacy move, old power + net power.
//   SelfFeed=1: the smallest exponent that balances p (the legacy move corrected for own(old)).
//   SelfFeed=2: the first alternate exponent that balances p, if there is one (else as 1).
//   SelfFeed=3: the second alternate, if there is one (else as 2).
// Without an alternate, 127^6 is never chosen when 127^5 also balances, and MPFNs that need it are found only by chance.
// MoleWeight=m and SearchScale=s (percent): wac-a-mole's score is m * (wac-a-mole primes out of balance) +
// s/100 * (the search-prime penalty: SearchWeights / Weight2 / ScoreMultipliers).  Defaults: m = 2 at SearchDepth <= 7, else
// 1 (the original scoring), and s = 100.  m = 2 re-finds 8-17% more known MPFNs at 2^250..2^300 at depths 5-6, 1.5% more at
// depth 7, but 1.5% fewer at depth 8 (docs/PLAN.md).
int	MOLE_WEIGHT = 1;
int	SEARCH_SCALE = 100;
int	SELF_FEED = 0;
const int SELF_FEED_MAX_POWER = 64;
int16_t	self_feed_own[MAX_SMALL_PRIMES][SELF_FEED_MAX_POWER];	// Power of p in sigma(p^e)'s chain; -1 when there is no chain
bool	self_feeding_prime[MAX_SMALL_PRIMES];			// Some chain of p contains p
int8_t	self_feed_tab[MAX_SMALL_PRIMES][SELF_FEED_MAX_POWER];	// SelfFeed >= 1: exponent to use when the other chains generate G p's; -1 when none
int	SUBST_MIN = 6;
int	SUBST_MAX = 11;
int	PRINT3 = 1;
int	PRINT5 = 1;
int	PRINT7 = 1;
char	DISCOVERER[80] = {0};
int	LINEAR_PASSES = 2;
int	LINEAR_HYPERPOWER = 0;
unsigned int RANDOM_SEED = 0;
int	STATS = 10000;
int	HYPERPOWER = 0;
int	HYPERPOWER_INC = 4;
int	HYPERPOWER_VAL = 0;
int	HYPERPOWER_TRIGGER_VAL = 0;
int	HYPER_SCORING_THRESHOLD = 1;
int	MAX_WORSE_SCORE = 4;
int	ONLY_POW3 = 0;
float	HEURISTIC_WINDOW = 2.0f;	// Extra std deviations beyond sqrt(ZPRUNE_R2) when choosing which powers of the next search prime to try.
				// They are tried before their sigma chain is added, so the chain can move a power into or out of range.
int	BEST_FIRST = 0;			// Collect each 2^k's leaves, rank them, and run wac-a-mole on the most promising first
float	BEST_FIRST_FRACTION = 1.0f;	// ... running only this fraction of them (the best ranked)
char	LEAF_LOG[260] = {0};		// If set, write one CSV line per wac-a-mole run to this file
char	DATA_LOG[260] = {0};		// DataLog: balanced states (B lines) and sampled wac-a-mole trajectories (T, E lines)
int	DATA_TRAJ_SAMPLE = 64;		// DataTrajSample: log the trajectory of 1 leaf in this many
int	DATA_TRAJ_EVERY = 10;		// DataTrajEvery: one T line per this many steps
char	NEAR_MISS_LOG[260] = {0};	// If set, write the final state of wac-a-mole runs that came close to this file
int	NEAR_MISS_MAX = 6;		// ... those whose deficit (distance from an MPFN, see deficit ()) is at most this
int	SEARCH_WEIGHTS[MAX_SEARCH_DEPTH+1] = {0};	// SearchWeights: score weight of each search prime's imbalance
// The score of each search prime's net power (and of 2's), as a table indexed by net + SCORE_TABLE_HALF.  cost = w * off +
// ScoreQuad * off^2, where off is how far the net lies outside the prime's target: 0..Weight2Max for 2; with ScoreBand=1
// the powers an MPFN's multiplier can leave (3: 0..2, 5 to 17: 0..1), otherwise exactly 0.  The defaults give the
// original w * |net| (and Weight2's band for 2).
int	SCORE_BAND = 0;
int	SCORE_QUAD = 0;
// ScoreZ=c: add c * z^2 to each of 2's and the search primes' costs, where z = off / sigma and sigma is the rms change of
// the prime's net per accepted wac-a-mole move (BalanceStats; nearly the same from effective 2^215 to 2^350): a search
// prime far out of balance for its usual step costs much more than one a few steps out.  SearchSigma=s2,s3,s5,...
// (2 and the search primes by ID) overrides the built-in sigmas.
float	SCORE_Z = 0.0f;
float	SEARCH_SIGMA[16] = {0};		// 0: the built-in sigma for that prime
extern int small_prime_value[];
static float search_sigma (int p)
{
	if (SEARCH_SIGMA[p] > 0.0f) return (SEARCH_SIGMA[p]);
	static const struct { int q; float s; } t[] = {{2, 4.0f}, {3, 1.86f}, {5, 1.40f}, {7, 1.08f}, {11, 0.76f}, {13, 0.70f},
						       {17, 0.58f}, {19, 0.48f}, {23, 0.42f}};
	for (auto &e : t) if (e.q == small_prime_value[p]) return (e.s);
	return (0.45f);
}
static inline int z_cost (int p, int off)
{
	if (SCORE_Z == 0.0f || off == 0) return (0);
	float	z = off / search_sigma (p);
	return ((int) (SCORE_Z * z * z + 0.5f));
}
// Oscillate=n,m,a,b: wac-a-mole steps alternate n steps with the search-prime part of the score at a percent and m
// steps at b percent (instead of SearchScale): first steer the search primes toward balance, then balance the rest.
int	OSC_N = 0, OSC_M = 0, OSC_A = 100, OSC_B = 100;
static thread_local int cur_search_scale = -1;	// -1: SearchScale
#define SCORE_TABLE_HALF 256
int	SCORE_TABLE[MAX_SEARCH_DEPTH+1][2*SCORE_TABLE_HALF];
extern int WEIGHT2, WEIGHT2_MAX;
static int search_prime_cost (int p, int net)
{
	static const int band_hi[] = {0, 2, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0};	// IDs 1.. = 3, 5, 7, 11, 13, 17, 19, ...
	int	lo = 0, hi, w;
	if (p == 0) hi = WEIGHT2_MAX, w = WEIGHT2;
	else hi = SCORE_BAND ? band_hi[p] : 0, w = SEARCH_WEIGHTS[p];
	int	off = net < lo ? lo - net : net > hi ? net - hi : 0;
	return (w * off + (p ? SCORE_QUAD * off * off : 0) + z_cost (p, off));
}
static void build_score_table ()
{
	for (int p = 0; p <= MAX_SEARCH_DEPTH; p++)
		for (int i = 0; i < 2*SCORE_TABLE_HALF; i++) SCORE_TABLE[p][i] = search_prime_cost (p, i - SCORE_TABLE_HALF);
}
static inline int search_score (int p, int net)
{
	unsigned int i = (unsigned int) (net + SCORE_TABLE_HALF);
	return (i < 2*SCORE_TABLE_HALF ? SCORE_TABLE[p][i] : search_prime_cost (p, net));
}

// ScoreMultipliers=m1,m2,...: score 2 and the search primes against the exact net powers each multiplier leaves (10:
// 2^1 5^1, 9: 3^2, 8: 2^3, ...), taking the smallest total over the list.  The known MPFNs' multiplier is nearly fixed
// by 2^k (9 at 2^150-249, 10 from 2^250), so one or two multipliers cover a search.  Replaces ScoreBand.
#define MAX_SCORE_MULTIPLIERS 4
int	NUM_SCORE_MULTIPLIERS = 0;
int	SCORE_MULTIPLIERS[MAX_SCORE_MULTIPLIERS];
int	SCORE_MULTIPLIERS2[MAX_SCORE_MULTIPLIERS];	// "m|m2": the other multiplier of a combined target (0 = none)
int	SCORE_MTABLE[MAX_SCORE_MULTIPLIERS][MAX_SEARCH_DEPTH+1][2*SCORE_TABLE_HALF];
extern int small_prime_value[];
static int multiplier_target (int m, int p)	// The net power of prime ID p (0 = 2, 1 = 3, 2 = 5, ...) multiplier m leaves
{
	int	q = small_prime_value[p], e = 0;
	while (m % q == 0) m /= q, e++;
	return (e);
}
static int multiplier_cost (int mi, int p, int net)
{
	int	lo = multiplier_target (SCORE_MULTIPLIERS[mi], p), hi = lo;
	if (SCORE_MULTIPLIERS2[mi]) {
		int t2 = multiplier_target (SCORE_MULTIPLIERS2[mi], p);
		if (t2 < lo) lo = t2; else hi = t2;
	}
	int	off = net < lo ? lo - net : net > hi ? net - hi : 0;
	int	w = p ? SEARCH_WEIGHTS[p] : WEIGHT2;
	return (w * off + (p ? SCORE_QUAD * off * off : 0) + z_cost (p, off));
}
static void build_multiplier_tables ()
{
	for (int mi = 0; mi < NUM_SCORE_MULTIPLIERS; mi++)
		for (int p = 0; p <= MAX_SEARCH_DEPTH; p++)
			for (int i = 0; i < 2*SCORE_TABLE_HALF; i++) SCORE_MTABLE[mi][p][i] = multiplier_cost (mi, p, i - SCORE_TABLE_HALF);
}
// ScoreMultipliers=auto (the default): the multipliers of the known MPFNs by effective power of 2 (the power of 2 still to
// generate after 2's sigma chain), from tools/multiplier_map.py (window +-8): one multiplier where it has more than 75% of
// the known MPFNs nearby, else the top two combined ("m1|m2").  Few MPFNs are known above effective 2^333.
int	SCORE_AUTO = TRUE;
struct auto_multiplier_range { int lo, hi, m1, m2; };
static const auto_multiplier_range AUTO_MULTIPLIERS[] = {
	{0, 2, 3, 4},		// 1 known: k=4
	{3, 10, 4, 5},		// 29 known: k=3:14% k=4:72% k=5:14%
	{11, 13, 4, 6},		// 9 known: k=3:11% k=4:22% k=5:67%
	{14, 22, 5, 6},		// 69 known: k=4:17% k=5:32% k=6:49%
	{23, 26, 6, 0},		// 104 known: k=5:6% k=6:94%
	{27, 39, 6, 7},		// 199 known: k=5:12% k=6:36% k=7:53%
	{40, 51, 7, 0},		// 331 known: k=6:12% k=7:84% k=8:3%
	{52, 62, 7, 8},		// 194 known: k=7:46% k=8:53%
	{63, 104, 8, 0},	// 1004 known: k=7:4% k=8:94%
	{105, 115, 8, 9},	// 158 known: k=8:39% k=9:61%
	{116, 184, 9, 0},	// 2038 known: k=9:98%
	{185, 198, 9, 10},	// 89 known: k=9:43% k=10:57%
	{199, 333, 10, 0},	// 1652 known: k=10:99%
	{334, 1 << 30, 10, 11}};	// 3 known: k=10, k=11
static void build_multiplier_tables ();
// Point the scoring at the multipliers for this effective power of 2 (called when a search or refind starts a 2^k, before
// any worker thread runs)
static void select_auto_multipliers (int effective_pow2)
{
	static int cur_m1 = -1, cur_m2 = -1;
	if (!SCORE_AUTO) return;
	const auto_multiplier_range *r = AUTO_MULTIPLIERS;
	while (effective_pow2 > r->hi) r++;
	if (r->m1 == cur_m1 && r->m2 == cur_m2) return;
	cur_m1 = r->m1, cur_m2 = r->m2;
	NUM_SCORE_MULTIPLIERS = 1;
	SCORE_MULTIPLIERS[0] = r->m1;
	SCORE_MULTIPLIERS2[0] = r->m2;
	build_multiplier_tables ();
}

static inline int multiplier_score (int mi, int p, int net)
{
	unsigned int i = (unsigned int) (net + SCORE_TABLE_HALF);
	return (i < 2*SCORE_TABLE_HALF ? SCORE_MTABLE[mi][p][i] : multiplier_cost (mi, p, net));
}
int	CUSTOM_SEARCH_WEIGHTS = FALSE;	// ... if set; otherwise default_search_weights for the search depth
int	WEIGHT2 = 1;			// Weight2: score weight of the net power of 2 lying outside 0..WEIGHT2_MAX
int	WEIGHT2_MAX = 3;		// Weight2Max: the largest net power of 2 not penalized (the multiplier's power of 2)

// Built-in score weights of search primes 3,5,7,11,... by search depth.  The original code weighted only primes 7..19
// (never 3, 5 or 23); adding 2 for primes 3 and 5 and 8 for prime 23 raised refind recall at depths 6 and 8 and about
// doubled MPFNs per hour in a depth-5 search of 2^250..2^259.  See docs/PLAN.md.  The original schedule, by depth:
// 3: 0,0,6   4: 0,0,4,8   5: 0,0,4,8,8   6: 0,0,2,4,4,8   7 and 8: 0,0,2,4,4,8,8(,0).
static void default_search_weights (int depth, int *weights)
{
	static const int table[MAX_SEARCH_DEPTH+1][MAX_SEARCH_DEPTH] = {
		{0},
		{2},
		{2,2},
		{2,2,6},
		{2,2,4,8},
		{2,2,4,8,8},
		{2,2,2,4,4,8},
		{2,2,2,4,4,8,8},
		{2,2,2,4,4,8,8,8},
	};
	for (int p = 1; p <= MAX_SEARCH_DEPTH; p++) weights[p] = (p <= depth) ? table[depth][p-1] : 0;
}
int	COUNT_LEAVES = 0;		// Only count the search-tree leaves that survive pruning (to measure pruning)
int	THREADS = 1;			// Threads searching in parallel; 1 is the original sequential search
int	SPLIT_DEPTH = 5;		// With THREADS > 1, each node at this search depth is a separate unit of work

uint64_t SCORE_MASK;			// Mask used to remove search primes and hyperpower from score_it

int	SEARCHING = FALSE;


/* Handy macros */

#define bitset(a,i)	{ ((char *)a)[(i) >> 3] |= (1 << ((i) & 7)); }
#define bitclr(a,i)	{ ((char *)a)[(i) >> 3] &= ~(1 << ((i) & 7)); }
#define bittst(a,i)	(((char *)a)[(i) >> 3] & (1 << ((i) & 7)))
#define divide_rounding_up(a,b)		((a + (b) - 1) / (b))
#define divide_rounding_down(a,b)	((a) / (b))

// Constants used in heuristics that prune the search tree.  We average and stddev from a spreadsheet on data produced by chartMpfnDatabase.
// While the average number of primes generated while resolving a power-of-two was fairly constant, the standard deviation was much
// higher for smaller powers-of-two.  The accuracy of these numbers is not critical as we can change how aggressively we prune the search tree.

// Data is as follows: (standard deviations given for pow2 values 9.9, 16.4, 27.1, 49.8, 69.6, 88.9)
// Prime 3:  Formula is Power3 = .342 * Power2		(stdev	0.387, 0.281, 0.218, 0.160, 0.103, 0.092)
// Prime 5:  Formula is Power5 = .157 * Power2		(stdev	0.131, 0.103, 0.089, 0.076, 0.059, 0.051)
// Prime 7:  Formula is Power7 = .132 * Power2		(stdev	0.214, 0.164, 0.132, 0.098, 0.066, 0.056)
// Prime 11:  Formula is Power11 = .0643 * Power2	(stdev	0.092, 0.074, 0.059, 0.047, 0.039)
// Prime 13:  Formula is Power13 = .0658 * Power2	(stdev	0.101, 0.075, 0.061, 0.049, 0.035)
// Prime 17:  Formula is Power17 = .0301 * Power2	(stdev	0.061, 0.053, 0.044, 0.034, 0.024)
// Prime 19:  Formula is Power19 = .0351 * Power2	(stdev	0.071, 0.057, 0.048, 0.037, 0.031)
// Prime 23:  Formula is Power23 = .0327 * Power2	(stdev	0.121, 0.080, 0.058, 0.043)
// Prime 29:  Formula is Power29 = .0137 * Power2	(stdev	       0.014, 0.014, 0.014)
// Prime 31:  Formula is Power31 = .0358 * Power2	(stdev  0.113, 0.080, 0.059, 0.042)
// Prime 37:  Formula is Power37 = .0221 * Power2	(stdev	0.088, 0.063, 0.046, 0.033)
// Prime 41:  Formula is Power41 = .0111 * Power2	(stdev	0.040, 0.031, 0.024, 0.019)
// Prime 43:  Formula is Power43 = .0111 * Power2	(stdev	0.109, 0.076, 0.055, 0.039)

// Pruning measures each search prime's power as z = (power / pow2 - average) / stdev and sums z^2 (see test_heuristics)

#define MIN_STPOW2	5
#define MAX_STPOW2	125
float AVERAGES[13] = { 0.343f, 0.157f, 0.132f, 0.0643f, 0.0658f, 0.0301f, 0.0351f, 0.0327f, 0.0137f, 0.0358f, 0.0221f, 0.0111f, 0.0111f };
float STDEVS[MAX_STPOW2+1][13];

void stdev_interpolate (int p, float start, float startval, float end, float endval)
{
	int	i;
	for (i = (int) start; i <= (int) end && i <= MAX_STPOW2; i++) STDEVS[i][p-1] = startval + (endval - startval) * (i - start) / (end - start);
}

void init_stdevs ()	// Stdev data from charting 5280 MPFNs and spreadsheeting
{
	stdev_interpolate (1, MIN_STPOW2, 0.5f, 13.005f, 0.183101f);
	stdev_interpolate (1, 13.005f, 0.183101f, 23.5875f, 0.1357527f);
	stdev_interpolate (1, 23.5875f, 0.1357527f, 40.404444f, 0.1063915f);
	stdev_interpolate (1, 40.404444f, 0.1063915f, 61.903f, 0.09242435f);
	stdev_interpolate (1, 61.903f, 0.09242435f, 77.758f, 0.0753301f);
	stdev_interpolate (1, 77.758f, 0.0753301f, 95.774f, 0.0696908f);
	stdev_interpolate (1, 95.774f, 0.0696908f, 127.5412f, 0.05915014f);
	stdev_interpolate (1, 127.5412f, 0.05915014f, MAX_STPOW2, 0.059f);

	stdev_interpolate (2, MIN_STPOW2, 0.25f, 13.005f, 0.0904344f);
	stdev_interpolate (2, 13.005f, 0.0904344f, 23.5875f, 0.0594719f);
	stdev_interpolate (2, 23.5875f, 0.0594719f, 40.404444f, 0.0593167f);
	stdev_interpolate (2, 40.404444f, 0.0593167f, 61.903f, 0.0522425f);
	stdev_interpolate (2, 61.903f, 0.0522425f, 77.758f, 0.0502844f);
	stdev_interpolate (2, 77.758f, 0.0502844f, 95.774f, 0.0447059f);
	stdev_interpolate (2, 95.774f, 0.0447059f, 127.5412f, 0.0367141f);
	stdev_interpolate (2, 127.5412f, 0.0367141f, MAX_STPOW2, 0.036f);

	stdev_interpolate (3, MIN_STPOW2, 0.27f, 13.005f, 0.1034151f);
	stdev_interpolate (3, 13.005f, 0.1034151f, 23.5875f, 0.0849394f);
	stdev_interpolate (3, 23.5875f, 0.0849394f, 40.404444f, 0.0715803f);
	stdev_interpolate (3, 40.404444f, 0.0715803f, 61.903f, 0.0650088f);
	stdev_interpolate (3, 61.903f, 0.0650088f, 77.758f, 0.0545329f);
	stdev_interpolate (3, 77.758f, 0.0545329f, 95.774f, 0.0453659f);
	stdev_interpolate (3, 95.774f, 0.0453659f, 127.5412f, 0.0359331f);
	stdev_interpolate (3, 127.5412f, 0.0359331f, MAX_STPOW2, 0.035f);

	stdev_interpolate (4, MIN_STPOW2, 0.19f, 13.005f, 0.0686444f);
	stdev_interpolate (4, 13.005f, 0.0686444f, 23.5875f, 0.0460837f);
	stdev_interpolate (4, 23.5875f, 0.0460837f, 40.404444f, 0.0369655f);
	stdev_interpolate (4, 40.404444f, 0.0369655f, 61.903f, 0.0326979f);
	stdev_interpolate (4, 61.903f, 0.0326979f, 77.758f, 0.0308071f);
	stdev_interpolate (4, 77.758f, 0.0308071f, 95.774f, 0.0299924f);
	stdev_interpolate (4, 95.774f, 0.0299924f, 127.5412f, 0.0235946f);
	stdev_interpolate (4, 127.5412f, 0.0235946f, MAX_STPOW2, 0.023f);

	stdev_interpolate (5, MIN_STPOW2, 0.10f, 13.005f, 0.0373988f);
	stdev_interpolate (5, 13.005f, 0.0373988f, 23.5875f, 0.0365472f);
	stdev_interpolate (5, 23.5875f, 0.0365472f, 40.404444f, 0.0380941f);
	stdev_interpolate (5, 40.404444f, 0.0380941f, 61.903f, 0.0305586f);
	stdev_interpolate (5, 61.903f, 0.0305586f, 77.758f, 0.0309586f);
	stdev_interpolate (5, 77.758f, 0.0309586f, 95.774f, 0.0289095f);
	stdev_interpolate (5, 95.774f, 0.0289095f, 127.5412f, 0.2301245f);
	stdev_interpolate (5, 127.5412f, 0.2301245f, MAX_STPOW2, 0.023f);

	stdev_interpolate (6, MIN_STPOW2, 0.09f, 13.005f, 0.0324990f);
	stdev_interpolate (6, 13.005f, 0.0324990f, 23.5875f, 0.0286193f);
	stdev_interpolate (6, 23.5875f, 0.0286193f, 40.404444f, 0.0249481f);
	stdev_interpolate (6, 40.404444f, 0.0249481f, 61.903f, 0.0221169f);
	stdev_interpolate (6, 61.903f, 0.0221169f, 77.758f, 0.0188294f);
	stdev_interpolate (6, 77.758f, 0.0188294f, 95.774f, 0.0168439f);
	stdev_interpolate (6, 95.774f, 0.0168439f, 127.5412f, 0.0141075f);
	stdev_interpolate (6, 127.5412f, 0.0141075f, MAX_STPOW2, 0.014f);

	stdev_interpolate (7, MIN_STPOW2, 0.10f, 11.58f, 0.0844818f);
	stdev_interpolate (7, 11.58f, 0.0844818f, 21.47f, 0.0362830f);
	stdev_interpolate (7, 21.47f, 0.0362830f, 37.555f, 0.0333216f);
	stdev_interpolate (7, 37.555f, 0.0333216f, 57.247f, 0.0271179f);
	stdev_interpolate (7, 57.247f, 0.0271179f, 72.02f, 0.0244324f);
	stdev_interpolate (7, 72.02f, 0.0244324f, 89.558f, 0.0217431f);
	stdev_interpolate (7, 89.558f, 0.0217431f, 119.685f, 0.0171141f);
	stdev_interpolate (7, 119.685f, 0.0171141f, MAX_STPOW2, 0.017f);

	stdev_interpolate (8, MIN_STPOW2, 0.28f, 10.575f, 0.1262751f);
	stdev_interpolate (8, 10.575f, 0.1262751f, 20.335f, 0.0308289f);
	stdev_interpolate (8, 20.335f, 0.0308289f, 35.842f, 0.0207996f);
	stdev_interpolate (8, 35.842f, 0.0207996f, 54.612f, 0.0214019f);
	stdev_interpolate (8, 54.612f, 0.0214019f, 68.052f, 0.0207012f);
	stdev_interpolate (8, 68.052f, 0.0207012f, 84.478f, 0.0193963f);
	stdev_interpolate (8, 84.478f, 0.0193963f, 113.45f, 0.0166563f);
	stdev_interpolate (8, 113.45f, 0.0166563f, MAX_STPOW2, 0.016f);

	stdev_interpolate (9, MIN_STPOW2, 0.20f, 35.107f, 0.0142393f);
	stdev_interpolate (9, 35.107f, 0.0142393f, 53.029f, 0.0177628f);
	stdev_interpolate (9, 53.029f, 0.0177628f, 65.983f, 0.0172072f);
	stdev_interpolate (9, 65.983f, 0.0172072f, 81.856f, 0.0158768f);
	stdev_interpolate (9, 81.856f, 0.0158768f, 109.415f, 0.0136865f);
	stdev_interpolate (9, 109.415f, 0.0136865f, MAX_STPOW2, 0.013f);

	stdev_interpolate (10, MIN_STPOW2, 0.20f, 8.255f, 0.1362768f);
	stdev_interpolate (10, 8.255f, 0.1362768f, 17.263f, 0.0351250f);
	stdev_interpolate (10, 17.263f, 0.0351250f, 31.648f, 0.0243382f);
	stdev_interpolate (10, 31.648f, 0.0243382f, 48.918f, 0.0243110f);
	stdev_interpolate (10, 48.918f, 0.0243110f, 61.328f, 0.0235701f);
	stdev_interpolate (10, 61.328f, 0.0235701f, 76.296f, 0.0215680f);
	stdev_interpolate (10, 76.296f, 0.0215680f, 102.36f, 0.0179122f);
	stdev_interpolate (10, 102.36f, 0.0179122f, MAX_STPOW2, 0.017f);

	stdev_interpolate (11, MIN_STPOW2, 0.19f, 8.015f, 0.1133429f);
	stdev_interpolate (11, 8.015f, 0.1133429f, 16.918f, 0.0335915f);
	stdev_interpolate (11, 16.918f, 0.0335915f, 30.906f, 0.0314741f);
	stdev_interpolate (11, 30.906f, 0.0314741f, 47.505f, 0.0218937f);
	stdev_interpolate (11, 47.505f, 0.0218937f, 59.267f, 0.0193016f);
	stdev_interpolate (11, 59.267f, 0.0193016f, 73.486f, 0.0177746f);
	stdev_interpolate (11, 73.486f, 0.0177746f, 98.712f, 0.0134533f);
	stdev_interpolate (11, 98.712f, 0.0134533f, MAX_STPOW2, 0.013f);

	stdev_interpolate (12, MIN_STPOW2, 0.19f, 7.72f, 0.0310772f);
	stdev_interpolate (12, 7.72f, 0.0310772f, 16.193f, 0.0303618f);
	stdev_interpolate (12, 16.193f, 0.0303618f, 29.614f, 0.0180365f);
	stdev_interpolate (12, 29.614f, 0.0180365f, 45.036f, 0.0165499f);
	stdev_interpolate (12, 45.036f, 0.0165499f, 56.086f, 0.0153434f);
	stdev_interpolate (12, 56.086f, 0.0153434f, 70.046f, 0.0159659f);
	stdev_interpolate (12, 70.046f, 0.0159659f, 94.229f, 0.0128150f);
	stdev_interpolate (12, 94.229f, 0.0128150f, MAX_STPOW2, 0.012f);

	stdev_interpolate (13, MIN_STPOW2, 0.19f, 7.2f, 0.1436913f);
	stdev_interpolate (13, 7.2f, 0.1436913f, 14.54f, 0.0479904f);
	stdev_interpolate (13, 14.54f, 0.0479904f, 27.476f, 0.0314609f);
	stdev_interpolate (13, 27.476f, 0.0314609f, 42.855f, 0.0187523f);
	stdev_interpolate (13, 42.855f, 0.0187523f, 53.714f, 0.0150627f);
	stdev_interpolate (13, 53.714f, 0.0150627f, 67.754f, 0.0128005f);
	stdev_interpolate (13, 67.754f, 0.0128005f, 91.577f, 0.0120091f);
	stdev_interpolate (13, 91.577f, 0.0120091f, MAX_STPOW2, 0.012f);
}

// Fitted pruning statistics, loaded from the file named by HeuristicsFile (written by tools/heuristic_stats.py --fit).
// For each search depth and search prime, the mean and standard deviation of (power of the prime still to generate) /
// (power of 2 still to generate), at increasing values of the power of 2; looked up by linear interpolation.
#define MAX_FIT_KNOTS	64
int	FITTED_HEURISTICS = FALSE;
int	FIT_NUM_KNOTS = 0;
int	FIT_KNOTS[MAX_FIT_KNOTS];
float	FIT_MEAN[MAX_SEARCH_DEPTH+1][MAX_SEARCH_DEPTH+1][MAX_FIT_KNOTS];
float	FIT_SD[MAX_SEARCH_DEPTH+1][MAX_SEARCH_DEPTH+1][MAX_FIT_KNOTS];

// Average and standard deviation of the ratio for search prime p (an ID) at the given search depth and power of 2
// Chi-square distribution with k degrees of freedom: P(k/2, x/2) by its series, and its inverse by bisection
static double chi2_cdf (double x, int k)
{
	if (x <= 0.0) return (0.0);
	double	a = k / 2.0, x2 = x / 2.0, term = 1.0 / a, total = term;
	for (int n = 1; term > total * 1e-15; n++) { term *= x2 / (a + n); total += term; }
	return (total * exp (-x2 + a * log (x2) - lgamma (a)));
}
static double chi2_quantile (double q, int k)
{
	double	lo = 0.0, hi = 1000.0;
	for (int i = 0; i < 100; i++) { double mid = (lo + hi) / 2.0; if (chi2_cdf (mid, k) < q) lo = mid; else hi = mid; }
	return ((lo + hi) / 2.0);
}

void heuristic_stats (
	int	depth,
	int	p,
	int	pow2,
	float	*avg,
	float	*stdev)
{
	if (!FITTED_HEURISTICS) {
		int stpow2 = pow2 < MIN_STPOW2 ? MIN_STPOW2 : pow2 > MAX_STPOW2 ? MAX_STPOW2 : pow2; // Power-of-2 to lookup adjusted std deviations
		*avg = AVERAGES[p-1];
		*stdev = STDEVS[stpow2][p-1];
		return;
	}
	int	k;
	if (pow2 <= FIT_KNOTS[0]) k = 0;
	else if (pow2 >= FIT_KNOTS[FIT_NUM_KNOTS-1]) k = FIT_NUM_KNOTS-1;
	else {
		for (k = 1; pow2 > FIT_KNOTS[k]; k++);
		float f = (float) (pow2 - FIT_KNOTS[k-1]) / (float) (FIT_KNOTS[k] - FIT_KNOTS[k-1]);
		*avg = FIT_MEAN[depth][p][k-1] + f * (FIT_MEAN[depth][p][k] - FIT_MEAN[depth][p][k-1]);
		*stdev = FIT_SD[depth][p][k-1] + f * (FIT_SD[depth][p][k] - FIT_SD[depth][p][k-1]);
		return;
	}
	*avg = FIT_MEAN[depth][p][k];
	*stdev = FIT_SD[depth][p][k];
}

//
// typedefs
//

typedef uint16_t ID;

//
// globals
//

thread_local int quiet_sigma_chain_failure = 0;
thread_local std::ostream *thread_out = &std::cout;	// Output of the search running on this thread
#define MAX_KNOWN_MPFNS	20000
short	KNOWN_MPFNS[MAX_KNOWN_MPFNS][20];
int	NUM_KNOWN_MPFNS = 0;

//
// Macros
//

// set an LSB bit infor each byte=0x7F (code assumes byte never equals 0xFF)
#define isgeneralized0x7F(x,addin,mask)	_pext_u64 (((x) + addin) ^ (x), (mask))
#define is0x7F(x)			isgeneralized0x7F (x, 0x0101010101010101ULL, 0x8080808080808080ULL)

//81 80 7f 7e   +1
//82 81 80 7f   &~x
//02 01 80 01   &80
//00 00 80 00   ^80
//80 80 00 80

//as optimized by compiler  (can we use the 2 instruction version???)
//81 80 7f 7e   +1
//82 81 80 7f   x&(~plus1val)
//01 00 7f 00   80&(~prevresult)
//00 00 80 00

// a better is0x7F? yes
//81 80 7f 7e   +1
//82 81 80 7f   ^x
//03 01 FF 01   pext


//
// Procedure declarations
//

void readSigmaChainsDatabase (int power_of_two = 0);
void reloadDatabasesForPowerOfTwo (int power_of_two);
int readHeuristicsFile (const char *);
void readMpfnDatabase ();
void verifyMpfnDatabase ();
void refindMpfnDatabase ();
void chartMpfnDatabase ();
void readSubstitutionDatabase (bool quiet = false);
void searchForMpfn (int);
class search_state;
struct search_unit;
void parallelSearch (search_state &, int);
void bestFirstSearch (search_state &, int);
struct search_stats;
void printSearchSummary (const std::string &, const search_stats &, const search_stats &);
void sigma_chain_failure (int, int);
int isprime (int);
void add_to_list (short);

// eatwhite is not supported by linux g++, so emulate it

void eatwhite (std::istream &f)
{
	while (!f.eof () && isspace (f.peek ())) f.ignore ();
}

// A fast stand-in for the std::istream operations the database readers use.  MSVC's iostreams lock the stream on every
// call, so reading the 21 MB subst.db a character at a time was most of the start-up time.  text_reader reads a whole file
// (or parses a string), and follows istream's rules exactly: every operation fails once eof or fail is set, peek and get
// set eof at the end, get (buf) and getline set fail when they store nothing (getline also when the line does not fit),
// and >> skips white space and sets fail (and the value to 0) when there is no number.
class text_reader {
public:
	explicit text_reader (const char *s, size_t len) : pos (s), end (s + len) {}
	explicit text_reader (const char *s) : text_reader (s, strlen (s)) {}
	static bool read_file (const char *filename, std::string &contents) {
		FILE	*fd = fopen (filename, "rb");
		if (fd == NULL) return (false);
		char	buf[65536];
		size_t	n;
		contents.clear ();
		while ((n = fread (buf, 1, sizeof (buf), fd)) > 0) contents.append (buf, n);
		fclose (fd);
		return (true);
	}
	bool eof () { return (eofbit); }
	bool good () { return (!eofbit && !failbit); }
	int peek () {
		if (!good ()) { failbit = true; return (EOF); }
		if (pos == end) { eofbit = true; return (EOF); }
		return ((unsigned char) *pos);
	}
	int get () {
		if (!good ()) { failbit = true; return (EOF); }
		if (pos == end) { eofbit = failbit = true; return (EOF); }
		return ((unsigned char) *pos++);
	}
	void ignore () {
		if (!good ()) { failbit = true; return; }
		if (pos == end) eofbit = true; else pos++;
	}
	void get (char *buf, int n, char delim) {
		int	stored = 0;
		if (good ()) {
			while (stored < n - 1 && pos != end && *pos != delim) buf[stored++] = *pos++;
			if (stored < n - 1 && pos == end) eofbit = true;
		}
		if (stored == 0) failbit = true;
		buf[stored] = 0;
	}
	void getline (char *buf, int n, char delim = '\n') {
		int	stored = 0, extracted = 0;
		if (good ()) {
			for ( ; ; ) {
				if (pos == end) { eofbit = true; break; }
				if (*pos == delim) { pos++; extracted++; break; }
				if (stored == n - 1) { failbit = true; break; }
				buf[stored++] = *pos++; extracted++;
			}
		}
		if (extracted == 0) failbit = true;
		buf[stored] = 0;
	}
	text_reader &operator>> (int &value) { long v; if (read_long (v)) value = (v > INT_MAX || v < INT_MIN) ? (failbit = true, v > 0 ? INT_MAX : INT_MIN) : (int) v; return (*this); }
	text_reader &operator>> (int16_t &value) { long v; if (read_long (v)) value = (v > SHRT_MAX || v < SHRT_MIN) ? (failbit = true, v > 0 ? SHRT_MAX : SHRT_MIN) : (int16_t) v; return (*this); }
private:
	// Returns false when the value must be left alone (the stream was not good or ran out while skipping white space)
	bool read_long (long &v) {
		if (!good ()) { failbit = true; return (false); }
		while (pos != end && isspace ((unsigned char) *pos)) pos++;
		if (pos == end) { eofbit = failbit = true; return (false); }
		bool	neg = false;
		if (*pos == '+' || *pos == '-') neg = (*pos++ == '-');
		long long acc = 0;
		const char *digits = pos;
		while (pos != end && isdigit ((unsigned char) *pos)) { if (acc < 1000000000000LL) acc = acc * 10 + (*pos - '0'); pos++; }
		if (pos == end) eofbit = true;
		if (pos == digits) { failbit = true; v = 0; return (true); }
		acc = neg ? -acc : acc;
		v = (acc > LONG_MAX) ? LONG_MAX : (acc < LONG_MIN) ? LONG_MIN : (long) acc;
		if (acc > LONG_MAX || acc < LONG_MIN) failbit = true;
		return (true);
	}
	const char *pos, *end;
	bool	eofbit = false, failbit = false;
};

void eatwhite (text_reader &f)
{
	while (!f.eof () && isspace (f.peek ())) f.ignore ();
}

// A table to lookup the n-th set bit in a byte

unsigned char bitset_lookup[256][8];

void init_bitset_lookup ()
{
	int	byte, bitset, i, bit;
	for (byte = 0; byte <= 255; byte++) {
		i = byte; bit = 0;
		for (bitset = 0; bitset <= 7; bitset++) {
			while (i && (i & 1) == 0) i >>= 1, bit++;
			bitset_lookup[byte][bitset] = bit;
			i >>= 1; bit++;
		}
	}
}

// Random number generation

// The MSVC C runtime's rand() algorithm, so results are identical on every platform and match
// output from older builds.  Returns 0..32767.
static uint32_t rng_state = 1;
void rng_seed (uint32_t seed) { rng_state = seed; }
int rng_next () { rng_state = rng_state * 214013u + 2531011u; return (int) ((rng_state >> 16) & 0x7FFF); }

unsigned char randoms[2048+MAX_SMALL_PRIMES];
uint8_t randoms255[2048+MAX_SMALL_PRIMES];

// A position in the precomputed random tables above (which are shared and read-only once built)
struct random_stream {
	unsigned int randoms_index = 0;		// Next entry of randoms (linear pass order)
	unsigned int randoms255_index = 0;	// Next entry of randoms255
	uint8_t next255 () { uint8_t r = randoms255[randoms255_index++]; randoms255_index &= 2047; return r; }
};

// Statistics accumulated across searches and printed every STATS calls of finish_search
#define BAL_BINS 13	// BalanceStats deficit histogram: 0..11 and 12+

struct search_stats {
	int	winners = 0;			// MPFNs found (directly or by substitution)
	long long false_winners = 0;		// Balanced-looking states rejected by the exact check (a packed field overflowed)
	int	subst_winners = 0;		// MPFNs found by substitution
	int	losers = 0;			// finish_search calls that could not balance the small and medium powers
	int	total_good = 0;			// finish_search calls that balanced (reset by the hyperpower loop)
	long long runs = 0;			// finish_search calls that ran wac-a-mole (never reset)
	long long balanced = 0;			// ... that balanced the small and medium primes (never reset)
	int	woq_calls = 0;			// Counted work_on_queue calls since the last stats line
	int	woq_did_work = 0;		// ... of which resolved at least one medium-prime conflict
	int	statscount = 0;			// finish_search calls since the last stats line
	int	good = 0;			// ... that balanced
	int	loop_free = 0;			// ... that balanced and were not in a medium-prime loop
	double	pow2 = 0.0;			// ... sum of the starting net power of 2
	int	badin = 0;			// ... that started in a medium-prime loop
	int	delooped = 0;			// ... of those, that balanced
	long long tested[MAX_SEARCH_DEPTH+1] = {0};	// Nodes the pruning test examined at each depth (never reset)
	long long kept[MAX_SEARCH_DEPTH+1] = {0};	// ... and kept
	unsigned long long traverse_ticks = 0;		// TSC ticks in traverse (walking and pruning the tree; never reset)
	unsigned long long leaf_ticks = 0;		// ... in finish_search (wac-a-mole and the rest of each leaf)
	unsigned long long woq_ticks = 0;		// ... in work_on_queue (part of leaf_ticks; PruneStats=1 only)
	unsigned long long semi_ticks = 0;		// ... in work_on_semis (part of leaf_ticks; PruneStats=1 only)
	long long pack_leaves = 0;		// UnpackedStart: leaves packed (never reset)
	long long pack_corrected = 0;		// ... that needed a correction to fit the packed fields
	long long pack_corrections = 0;		// ... corrections made
	long long pack_skipped = 0;		// ... leaves skipped (a search prime did not fit, a chain was missing, or no settling)
	long long kicks = 0;			// Kicks wanted (a kick's turn came; never reset)
	long long kicks_guarded = 0;		// ... skipped or shrunk because some net field would overflow
	long long self_feed_changes = 0;	// SelfFeed >= 1: moves whose exponent differs from the legacy old + net
	long long nets_at_limit = 0;		// Semi fixes and wac-a-mole moves that read a net at its field's limit (checked exactly)
	long long nets_wrapped = 0;		// ... whose exact net did not fit the field (used instead of the wrapped one)
	long long nets_wrap_missed = 0;		// Fixes and moves wanting a missing chain whose exact net differed (a wrap that skipped the limit)
	long long kicks_done = 0;		// ... made
	long long moves_checked = 0;		// OverflowCheck=1: wac-a-mole moves checked
	long long moves_overflowed = 0;		// ... that overflowed a packed net field
	long long rebalanced = 0;		// ContinueAfterBalance: new balanced states found after the first (never reset)
	long long rebalance_repeats = 0;	// ... balanced states already seen at this leaf
	long long rebalance_winners = 0;	// ... MPFNs found from them
	long long balance_deficit[BAL_BINS] = {0};	// BalanceStats: balanced runs by deficit (sum of 2's and the search primes' negative nets) 0..11,12+
	long long balance_deficit_sum = 0;	// ... the sum of those deficits
	long long balance_neg[MAX_SEARCH_DEPTH+1] = {0};	// ... the part of it from each of 2 and the search primes
	long long min_need[6] = {0};		// BalanceStats: runs by the fewest wac-a-mole primes out of balance they reached 0..4, 5+
	long long moves = 0;			// BalanceStats: accepted wac-a-mole moves
	long long move_abs[MAX_SEARCH_DEPTH+1] = {0};	// ... the sum of |change| of the net of 2 and each search prime
	long long move_sq[MAX_SEARCH_DEPTH+1] = {0};	// ... and of change^2
};

// State that outlives a single search_state: refind and the search loop create a search_state per known MPFN or power
// of two, but the random stream and statistics continue across them.  Searches running in parallel each need their own.
struct search_context {
	random_stream rs;
	search_stats stats;
	int	start_pow3 = 0;			// Power of 3 to resume an interrupted search at (used once, then cleared)
	char	refind_mpfn[8192] = {0};	// The known MPFN being refound (refind mode)
	int	refind_multiplier = 0;		// Its multiplier, or 0 when not refinding
	unsigned char refind_target[MAX_SMALL_PRIMES] = {0};	// Its powers of the small primes (by ID)
	bool	refind_trace = false;		// RefindTrace=1: report how close wac-a-mole came to the target
	std::ostream *out = &std::cout;		// Where this search's output goes
	std::ostream *leaf_log = NULL;		// Where LeafLog lines go (NULL = not logging)
	std::ostream *near_miss = NULL;		// Where NearMissLog lines go (NULL = not logging)
	std::ostream *data_log = NULL;		// Where DataLog lines go (NULL = not logging)
	bool	print_stats = true;		// Print a stats line every STATS calls of finish_search
};

search_context main_context;

// A leaf of the search tree saved for best-first search: its search powers and how promising it looks (lower is better)
struct ranked_leaf {
	int	powers[MAX_SEARCH_DEPTH+1];
	float	rank;
};
void init_randoms () {
	unsigned char semismall[MAX_SMALL_PRIMES];
	int	i, j, k;
	rng_seed (RANDOM_SEED ? RANDOM_SEED : (unsigned int) time (NULL));
	j = 0;
	// Generate list of primes that will be used in a linear pass
	for (i = SEARCH_DEPTH + 1; i < NUM_SMALL_PRIMES; i++)
		semismall[j++] = (unsigned char) i;
	i = 0;
	// Generate randoms for linear passes
	while (i < 2048) {
		k = NUM_LINEAR_SMALL_PRIMES;
		while (k) {
			j = rng_next () % k;
			randoms[i] = (unsigned char) semismall[j];
			semismall[j] = semismall[k-1];
			semismall[k-1] = randoms[i];
			k--; i++;
		}
	}
	// Gerate randoms for wac-a-mole small primes
	for (i = 0; i < sizeof (randoms255); i++) {
		randoms255[i] = (uint8_t) rng_next ();
	}
}

// Bitfield insert

uint64_t bfi64 (
	uint64_t bitfield,
	int	offset,
	int	len,
	uint64_t value)
{
	uint64_t mask = (1ULL << (offset + len)) - (1ULL << offset);
	return ((bitfield & ~mask) | ((value << offset) & mask));
}

// Bitfield extract

#define bfe64(bitfield,offset,len)	_bextr_u64 (bitfield, offset, len)

//
// Classes
//

class sigma_chain;


// This structure keeps information on allowable substitutions once finish_search has found a possible winner.

#define SPTR			struct subst *
struct subst_part {
	ID	prime;
	unsigned char powers[2];
};
struct subst {
	SPTR	next;
	unsigned char num_powers;
	char	differences[MAX_SEARCH_DEPTH+1];
	struct subst_part x[1];
};

SPTR subst_hash[SUBST_HASH_SIZE] = {0};
inline int SHASH (int p2, int p3, int p5, int p7, int p11, int p13)
{ return ((p2 * 43669 + p3 * 130119 + p5 * 189767 + p7 * 17929 + p11 * 207079 + p13 * 239179) & (SUBST_HASH_SIZE-1)); }


// The packed layout of the small primes.  PEXT lets the fields be packed densely: each small prime has a bit field of
// its own width in one of the 64-bit words.  The layout is a table of words, each listing its fields from bit 0 up as
// prime:bits.  IDs follow that order (word 0 first): ID 0 must be 2, IDs 1..SEARCH_DEPTH are the search primes.  The
// first words are "wac" words (the search and wac-a-mole primes, at most 64 IDs); the rest are "semi" words, one semi
// block each.  Layout=<file> in mpfn.ini reads the table from a file (one word per line: "wac" or "semi", then the
// fields; # starts a comment); mpfn -L prints the layout in use.  The default is the original 168-prime layout below.

// The original layout: word, bit offset and bit length of each small prime, in ID order (see default_small_prime_order)
static const unsigned char default_bitfields[3*168] = {
	0,0,12,	0,12,12, 0,24,8, 0,32,8, 0,40,8, 0,48,8, 0,56,8,					// Primes 2,3,5, 7,11,13,17
	1,0,7, 1,7,7, 1,14,6, 1,20,6, 1,26,6, 1,32,7, 1,39,7, 1,46,6, 1,52,6, 1,58,6,			//19,23,37,41,43, 29,31,47,53,59
	2,0,6, 2,6,6, 2,12,5, 2,17,5, 2,22,5, 2,27,5, 2,32,6, 2,38,6, 2,44,5, 2,49,5, 2,54,5, 2,59,5,	//61,67,79,83,89,97, 71,73,101,103,107,109
	3,0,5, 3,5,5, 3,10,5, 3,15,5, 3,20,4, 3,24,4, 3,28,4, 3,32,5, 3,37,5, 3,42,5, 3,47,5, 3,52,4, 3,56,4, 3,60,4, //113,...
	4,0,5, 4,5,5, 4,10,5, 4,15,5, 4,20,4, 4,24,4, 4,28,4, 4,32,5, 4,37,5, 4,42,5, 4,47,5, 4,52,4, 4,56,4, 4,60,4, //173,...
	5,0,5, 5,5,5, 5,10,5, 5,15,5, 5,20,4, 5,24,4, 5,28,4, 5,32,4, 5,36,4, 5,40,4, 5,44,4, 5,48,4, 5,52,4, 5,56,4, 5,60,4, //281,...
	6,0,4, 6,4,4, 6,8,4, 6,12,4, 6,16,4, 6,20,4, 6,24,4, 6,28,4, 6,32,4, 6,36,4, 6,40,4, 6,44,4, 6,48,4, 6,52,4, 6,56,4, 6,60,4,
	7,0,4, 7,4,4, 7,8,4, 7,12,4, 7,16,4, 7,20,4, 7,24,4, 7,28,4, 7,32,4, 7,36,4, 7,40,4, 7,44,4, 7,48,4, 7,52,4, 7,56,4, 7,60,4,
	8,0,4, 8,4,4, 8,8,4, 8,12,4, 8,16,4, 8,20,4, 8,24,4, 8,28,4, 8,32,4, 8,36,4, 8,40,4, 8,44,4, 8,48,4, 8,52,4, 8,56,4, 8,60,4,
	9,0,4, 9,4,4, 9,8,4, 9,12,4, 9,16,4, 9,20,4, 9,24,4, 9,28,4, 9,32,4, 9,36,4, 9,40,4, 9,44,4, 9,48,4, 9,52,4, 9,56,4, 9,60,4,
	10,0,4, 10,4,4, 10,8,4, 10,12,4, 10,16,4, 10,20,4, 10,24,4, 10,28,4, 10,32,4, 10,36,4, 10,40,4, 10,44,4, 10,48,4, 10,52,4, 10,56,4, 10,60,4,
	11,0,4, 11,4,4, 11,8,4, 11,12,4, 11,16,4, 11,20,4, 11,24,4, 11,28,4, 11,32,4, 11,36,4, 11,40,4, 11,44,4, 11,48,4, 11,52,4, 11,56,4, 11,60,4 };
// The original ID order of the small primes
static void default_small_prime_order (std::vector<int> &order)
{
	auto add = [&] (int lo, int hi) { for (int p = lo; p <= hi; p += 2) if (isprime (p)) order.push_back (p); };
	order.push_back (2);
	add (3, 23); add (37, 43); add (29, 31); add (47, 67); add (79, 97); add (71, 73); add (101, 137); add (163, 167);
	order.push_back (179);
	add (139, 157); add (191, 193);
	for (int p : {199, 173, 181, 197, 211}) order.push_back (p);
	add (229, 239); add (223, 227);
	for (int p : {263, 277}) order.push_back (p);
	add (241, 257);
	for (int p : {281, 307, 337, 379}) order.push_back (p);
	add (269, 271); add (283, 293); add (311, 331); add (347, 373); add (383, 787); add (809, 853);
	for (int p : {859, 877, 881, 911, 919, 937, 941, 953, 991, 1093, 1129, 1171, 1201, 1279, 1723, 1801, 1861, 1873, 3121,
		      3541, 3833, 5419}) order.push_back (p);
}

struct layout_word { bool wac; std::vector<std::pair<int, int>> fields; };	// fields: (prime, bits) from bit 0 up
static std::vector<layout_word> LAYOUT;
static char LAYOUT_FILE[260] = {0};		// Layout=<file>, or empty for the default layout
static char SUBST_FILE[260] = "subst.db";	// SubstFile=<file>: the substitution database (subst19.db: 19 as 6th search prime)

// bitfields unpacked for small_prime_powers::get: the word, shift, mask and excess-notation zero of each small prime
struct small_prime_field { uint8_t word, shift, bits; int16_t zero; uint32_t mask; };
small_prime_field small_prime_fields[MAX_SMALL_PRIMES];
int	small_prime_value[MAX_SMALL_PRIMES];		// The prime of each small-prime ID
uint64_t zerovals[NUM_SMALL_PRIME_WORDS];		// Each word with every field at zero (excess notation)
uint64_t field_bits[NUM_SMALL_PRIME_WORDS];		// The bits of each word that belong to a field (all of them in the original layout)
unsigned char inverse_bitfield_map[NUM_SMALL_PRIME_WORDS][64];	// The ID owning each bit
// score_it: in each wac word, the low bit and the top bit of every scored field (ID >= 4), and where the word's scored
// fields go in the needs-work mask (bit i of the mask is ID i + 4)
uint64_t score_addin[NUM_SMALL_PRIME_WORDS], score_msb[NUM_SMALL_PRIME_WORDS];
int	score_shift[NUM_SMALL_PRIME_WORDS];
// isMPFN: the fields of IDs 0..6 (2 and the first six search primes, as the original code), which may be left positive (the
// multiplier); every other field must be zero.  Not "primes up to 17": with 19 searched, 17 is a wac-a-mole prime and must balance.
uint64_t positive_fields[NUM_SMALL_PRIME_WORDS];
std::vector<ID>	positive_ids;
int	LAYOUT_WORDS = 0;			// Words the layout uses (the rest of the NUM_SMALL_PRIME_WORDS stay zero)
bool	LANES64 = false;			// Some field crosses bit 32: add and subtract in 64-bit lanes (else 32-bit lanes)

// Read a layout file into LAYOUT.  Returns an error message, or "" when it is good.
static std::string read_layout_file (const char *filename)
{
	std::ifstream f (filename);
	if (!f) return (std::string ("cannot open ") + filename);
	LAYOUT.clear ();
	std::string line;
	int	lineno = 0;
	while (std::getline (f, line)) {
		lineno++;
		size_t hash = line.find ('#');
		if (hash != std::string::npos) line.resize (hash);
		std::istringstream ls (line);
		std::string kind, field;
		if (!(ls >> kind)) continue;
		if (kind != "wac" && kind != "semi") return ("line " + std::to_string (lineno) + ": expected wac or semi");
		layout_word w;
		w.wac = kind == "wac";
		while (ls >> field) {
			int	p, b;
			char	extra;
			if (sscanf (field.c_str (), "%d:%d%c", &p, &b, &extra) != 2) return ("line " + std::to_string (lineno) + ": bad field " + field);
			w.fields.push_back ({p, b});
		}
		LAYOUT.push_back (w);
	}
	return ("");
}

// Set up the small primes' IDs and bit fields from the layout (Layout=<file>, else the original layout).  Exits on a bad
// layout.  Must run before the prime database is used.
static void init_layout ()
{
	std::string err;
	if (LAYOUT_FILE[0]) err = read_layout_file (LAYOUT_FILE);
	else {
		std::vector<int> order;
		default_small_prime_order (order);
		LAYOUT.clear ();
		for (int id = 0; id < 168; id++) {
			int word = default_bitfields[3*id];
			if ((int) LAYOUT.size () <= word) LAYOUT.push_back ({word < 4, {}});
			LAYOUT[word].fields.push_back ({order[id], default_bitfields[3*id+2]});
		}
	}
	std::vector<int> seen;
	int	id = 0;
	bool	in_wac = true;
	NUM_WAC_A_MOLE_WORDS = 0;
	LANES64 = false;
	if (err.empty () && LAYOUT.size () > NUM_SMALL_PRIME_WORDS)
		err = std::to_string (LAYOUT.size ()) + " words, but this build has " + std::to_string (NUM_SMALL_PRIME_WORDS) + " (cmake -DMPFN_WORDS=n)";
	memset (inverse_bitfield_map, 0, sizeof (inverse_bitfield_map));
	// Unused bits at the top of a word would catch the carry when the word's top field overflows, and the semi code would
	// then see an unbalanced field that belongs to no prime.  Give them to the word's last field (up to 16 bits), which
	// keeps the arithmetic exact; field_bits masks out any that are left.
	for (layout_word &lw : LAYOUT) {
		int bits = 0;
		for (const auto &pb : lw.fields) bits += pb.second;
		if (!lw.fields.empty () && bits < 64) { int nb = lw.fields.back ().second + 64 - bits; lw.fields.back ().second = nb < 16 ? nb : 16; }
	}
	memset (field_bits, 0, sizeof (field_bits));
	for (int w = 0; err.empty () && w < (int) LAYOUT.size (); w++) {
		const layout_word &lw = LAYOUT[w];
		if (lw.wac && !in_wac) { err = "a wac word follows a semi word"; break; }
		if (!lw.wac) in_wac = false;
		else NUM_WAC_A_MOLE_WORDS++;
		int	shift = 0;
		zerovals[w] = 0;
		for (const auto &pb : lw.fields) {
			int p = pb.first, b = pb.second;
			if (p < 2 || !isprime (p)) { err = std::to_string (p) + " is not a prime"; break; }
			if (std::find (seen.begin (), seen.end (), p) != seen.end ()) { err = std::to_string (p) + " is listed twice"; break; }
			if (b < 2 || b > 16) { err = "prime " + std::to_string (p) + " has a " + std::to_string (b) + "-bit field (2..16 allowed)"; break; }
			if (shift + b > 64) { err = "word " + std::to_string (w) + " has more than 64 bits"; break; }
			if (id >= MAX_SMALL_PRIMES) { err = "more than " + std::to_string (MAX_SMALL_PRIMES) + " small primes"; break; }
			seen.push_back (p);
			small_prime_value[id] = p;
			small_prime_field &f = small_prime_fields[id];
			f.word = (uint8_t) w; f.shift = (uint8_t) shift; f.bits = (uint8_t) b;
			f.mask = (1u << b) - 1;
			f.zero = (int16_t) ((1 << (b - 1)) - 1);
			zerovals[w] |= (uint64_t) f.zero << shift;
			field_bits[w] |= (b == 64 ? ~0ULL : ((1ULL << b) - 1)) << shift;
			for (int j = shift; j < shift + b; j++) inverse_bitfield_map[w][j] = (unsigned char) id;
			if (shift < 32 && shift + b > 32) LANES64 = true;
			shift += b;
			id++;
		}
		if (lw.wac) WAC_A_MOLE_LIMIT = id;
	}
	for (int w = (int) LAYOUT.size (); w < NUM_SMALL_PRIME_WORDS; w++) zerovals[w] = 0;
	LAYOUT_WORDS = (int) LAYOUT.size ();
	NUM_SMALL_PRIMES = id;
	if (err.empty () && (NUM_SMALL_PRIMES < 1 || small_prime_value[0] != 2)) err = "the first field must be 2's";
	if (err.empty () && NUM_WAC_A_MOLE_WORDS == 0) err = "no wac words";
	if (err.empty () && WAC_A_MOLE_LIMIT > 64) err = std::to_string (WAC_A_MOLE_LIMIT) + " primes in the wac words (at most 64)";
	if (err.empty () && WAC_A_MOLE_LIMIT <= MAX_SEARCH_DEPTH) err = "the wac words must hold 2, the search primes and some wac-a-mole primes";
	if (!err.empty ()) {
		std::cout << "Bad small-prime layout" << (LAYOUT_FILE[0] ? std::string (" in ") + LAYOUT_FILE : std::string ()) << ": " << err << '\n';
		exit (1);
	}
	// Building the chain database (BuildChains) for a layout's own small primes
	if (LAYOUT_FILE[0]) chainbuild::set_small_primes (std::vector<int> (small_prime_value, small_prime_value + NUM_SMALL_PRIMES));
	// score_it's masks, and isMPFN's
	int	scored = 0;
	positive_ids.clear ();
	for (int w = 0; w < NUM_SMALL_PRIME_WORDS; w++) score_addin[w] = score_msb[w] = positive_fields[w] = 0, score_shift[w] = 0;
	for (int w = 0; w < NUM_WAC_A_MOLE_WORDS; w++) {
		score_shift[w] = scored;
		for (ID p = 4; p < WAC_A_MOLE_LIMIT; p++) {
			const small_prime_field &f = small_prime_fields[p];
			if (f.word != w) continue;
			score_addin[w] |= 1ULL << f.shift;
			score_msb[w] |= 1ULL << (f.shift + f.bits - 1);
			scored++;
		}
	}
	for (ID p = 0; p < NUM_SMALL_PRIMES; p++) {
		if (p > 6) break;
		const small_prime_field &f = small_prime_fields[p];
		positive_fields[f.word] |= (uint64_t) f.mask << f.shift;
		positive_ids.push_back (p);
	}
}

// mpfn -L: print the layout in use, in the Layout file format
static void print_layout (std::ostream &os)
{
	os << "# " << NUM_SMALL_PRIMES << " small primes in " << LAYOUT_WORDS << " words; IDs below " << WAC_A_MOLE_LIMIT
	   << " are in the wac words" << (LANES64 ? "; 64-bit lanes" : "") << '\n';
	for (const layout_word &w : LAYOUT) {
		int bits = 0;
		for (const auto &pb : w.fields) bits += pb.second;
		os << (w.wac ? "wac " : "semi");
		for (const auto &pb : w.fields) os << ' ' << pb.first << ':' << pb.second;
		os << "\t# " << bits << " bits, " << w.fields.size () << " primes\n";
	}
}

// This class keeps track of the powers of small primes.  This needs to be very efficiently implemented.
// Each power is stored in a special "excess" notation.  The value zero is 0x7F, allowing any power greater than zero to be detected with a simple bit test.


class small_prime_powers {
public:
	// Constructor
	small_prime_powers () { }	// wouldn't this be safer: { a.Power2 = POWER2_ZERO; a.Power3 = POWER3_ZERO; memset (a.Powers, 0x7F, sizeof(a.Powers)); }

	// operator new (for memory alignment)

	// Set the power of one of the small primes
	//void set2 (int16_t pow) { a.Power2 = pow; }
	//void set3 (int16_t pow) { a.Power3 = pow; }
	//void setN (ID prime, int16_t pow) { a.Powers[prime-2] = (char) pow; }
	//void set (ID prime, int16_t pow) { if (prime == 0) set2 (pow); else if (prime == 1) set3 (pow); else setN (prime, pow); }
	// Get the power of one of the larger small primes
	int get (ID p) { const small_prime_field &f = small_prime_fields[p]; return ((int) ((c.Power64[f.word] >> f.shift) & f.mask) - f.zero); }
	int get (int blk, ID p) { const small_prime_field &f = small_prime_fields[p]; return ((int) ((c.Power64[blk] >> f.shift) & f.mask) - f.zero); }  // Caller knows the word number
	int get2 () { return (get (0)); }
	int get3 () { return (get (1)); }
	int getPower (ID p) { return (get (p)); }
	int zeroval (ID p) { return (small_prime_fields[p].zero); }

	// This is for constructing sigma chains.  Zero the small prime powers, set initial power for the sigma chain.
	void setInitial (ID prime, int16_t pow);
	// Increment a small power during the formation of a sigma chain
	void add (ID prime, int16_t pow);
	// Copy a small prime powers array
	void copy (small_prime_powers *small) { memcpy (c.Power64, small->c.Power64, sizeof (c.Power64)); }

	// Specialty routine used in charting
	void adjustPower (ID p, int adj) { if (p == 0) a.Power2 -= adj; else if (p == 1) a.Power3 -= adj; else a.Powers[p-2] -= adj; }

	// Print the small prime powers
	friend std::ostream& operator<< (std::ostream &os, small_prime_powers &small);

	// Add a small prime powers array to this one
	void add (small_prime_powers *small) { add (this, small); }
	// AVX2, 4 words at a time, then 2 when the word count is not a multiple of 4.  32-bit lanes, as the original SSE
	// code (a borrow or carry never crosses a 32-bit boundary), unless a field of the layout crosses bit 32 (LANES64).
	// The sigma chains are built to match (adjust).
	static_assert (NUM_SMALL_PRIME_WORDS % 2 == 0, "add/sub assume a whole number of 128-bit vectors");
	void add (small_prime_powers *s1, small_prime_powers *s2) {
		int i = 0;
		if (LANES64) {
			for ( ; i + 4 <= NUM_SMALL_PRIME_WORDS; i += 4)
				_mm256_storeu_si256 ((__m256i *) &c.Power64[i], _mm256_add_epi64 (_mm256_loadu_si256 ((__m256i *) &s1->c.Power64[i]), _mm256_loadu_si256 ((__m256i *) &s2->c.Power64[i])));
			if (i < NUM_SMALL_PRIME_WORDS)
				_mm_storeu_si128 ((__m128i *) &c.Power64[i], _mm_add_epi64 (_mm_loadu_si128 ((__m128i *) &s1->c.Power64[i]), _mm_loadu_si128 ((__m128i *) &s2->c.Power64[i])));
		} else {
			for ( ; i + 4 <= NUM_SMALL_PRIME_WORDS; i += 4)
				_mm256_storeu_si256 ((__m256i *) &c.Power64[i], _mm256_add_epi32 (_mm256_loadu_si256 ((__m256i *) &s1->c.Power64[i]), _mm256_loadu_si256 ((__m256i *) &s2->c.Power64[i])));
			if (i < NUM_SMALL_PRIME_WORDS)
				_mm_storeu_si128 ((__m128i *) &c.Power64[i], _mm_add_epi32 (_mm_loadu_si128 ((__m128i *) &s1->c.Power64[i]), _mm_loadu_si128 ((__m128i *) &s2->c.Power64[i])));
		}
	}

	// Subtract a small prime powers array from this one
	void sub (small_prime_powers *small) { sub (this, small); }
	void sub (small_prime_powers *s1, small_prime_powers *s2) {
		int i = 0;
		if (LANES64) {
			for ( ; i + 4 <= NUM_SMALL_PRIME_WORDS; i += 4)
				_mm256_storeu_si256 ((__m256i *) &c.Power64[i], _mm256_sub_epi64 (_mm256_loadu_si256 ((__m256i *) &s1->c.Power64[i]), _mm256_loadu_si256 ((__m256i *) &s2->c.Power64[i])));
			if (i < NUM_SMALL_PRIME_WORDS)
				_mm_storeu_si128 ((__m128i *) &c.Power64[i], _mm_sub_epi64 (_mm_loadu_si128 ((__m128i *) &s1->c.Power64[i]), _mm_loadu_si128 ((__m128i *) &s2->c.Power64[i])));
		} else {
			for ( ; i + 4 <= NUM_SMALL_PRIME_WORDS; i += 4)
				_mm256_storeu_si256 ((__m256i *) &c.Power64[i], _mm256_sub_epi32 (_mm256_loadu_si256 ((__m256i *) &s1->c.Power64[i]), _mm256_loadu_si256 ((__m256i *) &s2->c.Power64[i])));
			if (i < NUM_SMALL_PRIME_WORDS)
				_mm_storeu_si128 ((__m128i *) &c.Power64[i], _mm_sub_epi32 (_mm_loadu_si128 ((__m128i *) &s1->c.Power64[i]), _mm_loadu_si128 ((__m128i *) &s2->c.Power64[i])));
		}
	}

	// Returns true if every small prime power is zero, except IDs 0..6, which may be positive (the multiplier)
	int isMPFN () {
		for (int w = 0; w < NUM_SMALL_PRIME_WORDS; w++)
			if ((c.Power64[w] ^ zerovals[w]) & ~positive_fields[w]) return (FALSE);
		for (ID p : positive_ids) if (get (p) < 0) return (FALSE);
		return (TRUE);
	}

	// Return the index of the multiplier
	int multiplier ();

	// Routines to help working on semi-small primes
	int first_semi_block_needing_work () { return (next_semi_block_needing_work (NUM_SMALL_PRIME_WORDS)); }
	// The highest semi-small block below blk that is not finished, or 0.  Branchless: the blocks finish in no predictable order.
	int next_semi_block_needing_work (int blk) {
		uint32_t unfinished = 0;
		for (int w = NUM_WAC_A_MOLE_WORDS; w < NUM_SMALL_PRIME_WORDS; w++) unfinished |= (uint32_t) (((c.Power64[w] ^ zerovals[w]) & field_bits[w]) != 0) << w;
		unfinished &= (1u << blk) - 1;
		unsigned long r;
		return (_BitScanReverse (&r, unfinished) ? (int) r : 0);
	}
	int is_semi_block_finished (int blk) { return (((c.Power64[blk] ^ zerovals[blk]) & field_bits[blk]) == 0); }
	int random_semi_in_block_needing_work (int blk, random_stream &rs)
	{
		int	r;
		unsigned long i;
		// Get a random shift count
		r = (int) rs.next255 () & 63;
		// Apply random shift, find first set bit
		_BitScanForward64 (&i, _rotr64 ((c.Power64[blk] ^ zerovals[blk]) & field_bits[blk], r));
		i = (i + r) & 63;
		// Convert set bit into prime index
		return (inverse_bitfield_map[blk][i]);
	}

	void statsdump2 (std::ofstream &of, ID limit) {
		ID	p;
		for (p = 0; p <= limit; p++) {
			if (p == 0) of << get2();
			else if (p == 1) of << ',' << get3();
			else of << ',' << get(p);
		}
		of << '\n';
	}

private:
	void adjust (ID prime, int16_t pow);
public:
	// The array of powers of the small primes
	union {
		struct {
			uint16_t Power2;
			uint16_t Power3;
			uint8_t Powers[MAX_SMALL_PRIMES-2];
		} a;
		struct {
			uint64_t Power64[NUM_SMALL_PRIME_WORDS];
		} c;
		struct {
			__m128i Power128[NUM_SMALL_PRIME_WORDS/2];
		} d;
	};

};


// Unpacked net powers (UnpackedStart): one signed lane per small prime, 16 bits for IDs 0..15 (2 and the search primes,
// whose nets run to several hundred during construction) and 8 bits for the rest.  Saturating arithmetic: a value that
// runs away pins at its lane's limit, which no packed field can hold, so packing corrects or skips it.
#define WIDE16	16
#define WIDE8	(((MAX_SMALL_PRIMES - WIDE16) + 31) & ~31)
struct wide_powers {
	int16_t	w16[WIDE16];
	int8_t	w8[WIDE8];
	void clear () { memset (this, 0, sizeof (*this)); }
	int get (ID p) const { return (p < WIDE16 ? w16[p] : w8[p - WIDE16]); }
	// Add to one prime's lane (building sigma chains); returns false if the value does not fit the lane
	bool add_one (ID p, int d) {
		int v = get (p) + d;
		if (p < WIDE16) { if (v < -32768 || v > 32767) return (false); w16[p] = (int16_t) v; }
		else { if (v < -128 || v > 127) return (false); w8[p - WIDE16] = (int8_t) v; }
		return (true);
	}
	void add (const wide_powers *a, const wide_powers *b) {
		_mm256_storeu_si256 ((__m256i *) w16, _mm256_adds_epi16 (_mm256_loadu_si256 ((const __m256i *) a->w16), _mm256_loadu_si256 ((const __m256i *) b->w16)));
		for (int i = 0; i < WIDE8; i += 32)
			_mm256_storeu_si256 ((__m256i *) (w8 + i), _mm256_adds_epi8 (_mm256_loadu_si256 ((const __m256i *) (a->w8 + i)), _mm256_loadu_si256 ((const __m256i *) (b->w8 + i))));
	}
	void add (const wide_powers *b) { add (this, b); }
	void sub (const wide_powers *b) {
		_mm256_storeu_si256 ((__m256i *) w16, _mm256_subs_epi16 (_mm256_loadu_si256 ((const __m256i *) w16), _mm256_loadu_si256 ((const __m256i *) b->w16)));
		for (int i = 0; i < WIDE8; i += 32)
			_mm256_storeu_si256 ((__m256i *) (w8 + i), _mm256_subs_epi8 (_mm256_loadu_si256 ((const __m256i *) (w8 + i)), _mm256_loadu_si256 ((const __m256i *) (b->w8 + i))));
	}
};
static_assert (WIDE16 > MAX_SEARCH_DEPTH, "2 and the search primes need 16-bit lanes");

// Does net value v fit small prime p's packed bit field?  (b bits hold -(2^(b-1)-1) .. 2^(b-1))
static inline bool fits_packed (ID p, int v) { const small_prime_field &f = small_prime_fields[p]; return (v >= -f.zero && v <= (int) f.mask - f.zero); }
static inline bool at_field_limit (ID p, int v) { const small_prime_field &f = small_prime_fields[p]; return (v == -f.zero || v == (int) f.mask - f.zero); }

// Pack unpacked net powers (every value fits its field) into the excess-notation bit fields
static void pack_net_powers (const wide_powers &w, small_prime_powers &out)
{
	for (int i = 0; i < NUM_SMALL_PRIME_WORDS; i++) out.c.Power64[i] = zerovals[i];
	for (ID p = 0; p < NUM_SMALL_PRIMES; p++) {
		const small_prime_field &f = small_prime_fields[p];
		uint64_t field = (uint64_t) ((w.get (p) + f.zero) & f.mask);
		out.c.Power64[f.word] = (out.c.Power64[f.word] & ~((uint64_t) f.mask << f.shift)) | (field << f.shift);
	}
}

// This class is used in "scoring" our current search state and selecting a random small prime power to work on next

class score_and_select {
public:
	// Constructor
	score_and_select () { }

	// Score current search state 
	void score_it (small_prime_powers *s) {
		uint64_t  tmp;

		// Bit i of tmp: ID i + 4 is in balance (see init_layout)
		tmp = 0;
		for (int w = 0; w < NUM_WAC_A_MOLE_WORDS; w++)
			tmp += isgeneralized0x7F (s->c.Power64[w], score_addin[w], score_msb[w]) << score_shift[w];
		// Convert from is0x7F to isnot0x7F
		tmp = ~tmp;


		// Mask out the search primes and the hyperpower
		tmp &= SCORE_MASK;

		// Save the mask for routine that returns a random prime needing work
		needs_work_mask = tmp;

		// Count bits in mask.  Use POPCNT  (not avail on all processors)
		num_needing_work = (int) _mm_popcnt_u64 (tmp);

		// Set the score
		score = num_needing_work * MOLE_WEIGHT;
		int	search_part = 0;

		// Adjust the score for search powers that are out of whack for generating an MPFN.
		// Reward search primes close to balance (weights from SearchWeights or default_search_weights)
		// and the power of 2 (Weight2): table lookups, see search_prime_cost
		if (NUM_SCORE_MULTIPLIERS) {
			int	nets[MAX_SEARCH_DEPTH+1], best = 1 << 30;
			for (int p = 0; p <= SEARCH_DEPTH; p++) nets[p] = s->get (p);
			for (int mi = 0; mi < NUM_SCORE_MULTIPLIERS; mi++) {
				int	t = 0;
				for (int p = 0; p <= SEARCH_DEPTH; p++) t += multiplier_score (mi, p, nets[p]);
				if (t < best) best = t;
			}
			search_part = best;
		} else {
			for (int p = 1; p <= SEARCH_DEPTH; p++) search_part += search_score (p, s->get (p));
			if (WEIGHT2) search_part += search_score (0, s->get2 ());
		}
		int	sscale = cur_search_scale >= 0 ? cur_search_scale : SEARCH_SCALE;
		score += sscale == 100 ? search_part : search_part * sscale / 100;

		// If we've jacked up the power of one exponent (HYPERPOWER), then give
		// extra weight to how far out of balance this exponent is.  But once we
		// get close (HYPER_SCORING_THRESHOLD) do not give it extra weight.  This
		// helps us get it close to in balance without being so strict that we
		// never try other middle power combinations that can generate the HYPERPOWER.

		if (HYPERPOWER) {
			int	hyper_remaining;
			hyper_remaining = abs (s->get (HYPERPOWER));
			if (hyper_remaining > HYPER_SCORING_THRESHOLD)
				score += hyper_remaining << 6;
			else
				score += (hyper_remaining != 0);
		}
	}

	// Adjust for primes needing work using a bit array of locked small primes 
	void mask_out_locked_primes (unsigned char *locked_list) {
		uint64_t locked = * (uint64_t *) locked_list;

		// Small primes are packed into variable-width bitfields; PEXT extracts them
		// Clear locked primes from the needs work mask
		needs_work_mask &= ~(locked >> 4);

		// SSE version
		// Count bits in mask.  Use POPCNT  (not avail on all processors)
		num_needing_work = (int) _mm_popcnt_u64 (needs_work_mask);
	}

	// Return the score
	int get_score () { return score; }

	// Return number of wac-a-mole primes not in balance (needing work)
	int get_num_needing_work () { return num_needing_work; }

	// The mask of wac-a-mole primes needing work (bit i: ID i + 4; get_next_work_needed clears the bits it returns)
	uint64_t get_needs_work_mask () { return needs_work_mask; }

	// Return the next random wac-a-mole prime to work on
	int get_next_work_needed (random_stream &rs) {
		unsigned int r;      // Random number from 0 to num_needing_work-1

		// pick a random prime
		r = ((int) rs.next255 () * num_needing_work) >> 8;

		// The position of the set bit of rank r (0-based): PDEP deposits bit r of the source into the r-th set bit of the mask
		unsigned int s = (unsigned int) _tzcnt_u64 (_pdep_u64 (1ULL << r, needs_work_mask));

		// Clear the bit from the mask so that this prime isn't selected in succeeding calls
		needs_work_mask = needs_work_mask & ~(1ULL << s);
		num_needing_work--;

		// Convert s to small-prime-index
		return (s + 4);

		// SSE version
	}

// Data members

private:
	int	score;
	int	num_needing_work;			// Num wac-a-mole primes needing work
	uint64_t needs_work_mask;
};


// This is the info maintained on every prime number.
struct prime_database_entry {
	// An array of sigma chains for the prime.  This lets us find a sigma chain very quickly.
	sigma_chain **Array;
	// Lookup hash chain.
	ID	next;
	// The number of sigma chains this prime has.
	short	num_sigma_chains;
	// An array of sigma chains that generate this prime.  This is used
	// by the old "hyperpower" feature.
	//sigma_chain **GenArray;
	// The number of generating sigma chains.
	//short	num_gen_chains;
	// String representation of the prime
	char	prime[4];
};

// Each prime's array of sigma chains (indexed by power), a copy of prime_database_entry::Array kept in a flat table so
// that finding a sigma chain takes two dependent loads instead of four.
sigma_chain **sigma_chain_rows[MAX_PRIME_DATABASE_SIZE];

// This database assigns each prime number a numeric ID for more
// efficient manipulation (the ID can be used as an array index).
class prime_database {
public:
	// Constructor
	prime_database ();
	// Lookup a prime in the database
	// Return the prime's ID or zero if not found
	ID lookup (char *prime);
	ID lookup (int prime);
	// If not already in the database, add the prime to the database.
	// Return the prime's ID.
	ID forced_add (char *prime);
	ID forced_add (int prime);
	ID add (char *prime);
	ID add (int prime);
	// Return the prime number (as an integer) associated with this ID.
	int get_prime_value (ID p) { return (atoi (Array[p]->prime)); }
	// Return the prime number (as a string) associated with this ID.
	char *get_prime_string (ID p) { return (Array[p]->prime); }
	// Set the count of sigma chains
	void set_sigma_chain_count (ID p, int16_t pow) { if (pow > Array[p]->num_sigma_chains) Array[p]->num_sigma_chains = pow; }
	// Get the count of sigma chains
	short get_sigma_chain_count (ID p) { return (Array[p]->num_sigma_chains); }
	// Add a sigma chain to the array
	void set_sigma_chain (ID p, int16_t pow, sigma_chain *sc);
	// get a sigma chain from the array
	sigma_chain *get_sigma_chain (int p, int pow) { return (sigma_chain_rows[p][pow]); }
	sigma_chain *carefully_get_sigma_chain (int p, int pow)
		{ if (Array[p]->Array == NULL) return (NULL);
		  if ((int16_t) pow > Array[p]->num_sigma_chains) return (NULL);
		  return (Array[p]->Array[pow]); }
	ID get_hash_value (int p) { return (((p - 1) >> 1) & 8191); }
	ID get_hash_value (char *p)
		{ int len = (int) strlen (p);
		  if (len > 5) p = p + len - 5;
		  return (get_hash_value (atoi (p))); }
	// Return the number of IDs in the database
	ID get_num_ids () { return (NextID - 1); }
	// Forget every sigma chain and every prime but the small ones (whose IDs stay the same)
	void reset_to_small_primes ();
	// Add the layout's small primes, in ID order (once, before any other prime)
	void add_small_primes () { for (ID id = 0; id < NUM_SMALL_PRIMES; id++) forced_add (small_prime_value[id]); }
	// Add a sigma chain to list of sigma chains that generate a prime
	//void add_gen_sc (ID p, sigma_chain *sc);
	// Get number of generating sigma chains
	//int num_gen_chains (ID p)
	//	{ return (Array[p]->num_gen_chains); }
	// Get one of the generating sigma chains
	//sigma_chain *get_gen_chain (ID p, int i)
	//	{ return (Array[p]->GenArray[i]); }

private:
	// Array of pointers to data kept on each prime number
	struct prime_database_entry **Array;
	// Number of pointers the array can hold
	int	ArraySize;
	// Map used to quickly convert small primes to their IDs
	ID	*Map;
	// Next available ID
	ID	NextID;
} prime_database;


// This is the info maintained on every big prime number.
struct big_prime_database_entry {
	// Lookup hash chain.
	ID	next;
	// String representation of the prime
	char	prime[4];
};

// This database assigns each prime number a numeric ID for more
// efficient manipulation (the ID can be used as an array index).
class big_prime_database {
public:
	// Constructor
	big_prime_database ();
	// If not already in the database, add the prime to the database.
	// Return the prime's ID.
	ID add (char *prime);
	// If the prime is in the database return TRUE
	int is_in_database (char *prime);
	// Forget every prime
	void reset ();
	// Return the prime number (as a string) associated with this ID.
	char *get_prime_string (ID p) { return (Array[p]->prime); }
	ID get_hash_value (int p) { return (((p - 1) >> 1) & 8191); }
	ID get_hash_value (char *p)
		{ int len = (int) strlen (p);
		  if (len > 5) p = p + len - 5;
		  return (get_hash_value (atoi (p))); }
private:
	// Array of pointers to data kept on each prime number
	struct big_prime_database_entry **Array;
	// Number of pointers the array can hold
	int	ArraySize;
	// Map used to quickly convert small primes to their IDs
	ID	*Map;
	// Next available ID
	ID	NextID;
} big_prime_database;


// This class keeps track of one sigma chain.
class sigma_chain {
public:
	// Constructor
	sigma_chain (ID prime, int16_t pow);
	// operator new (for memory alignment)
	// Add a small prime to the sigma chain
	void add_small (ID prime, int16_t pow);
	// Add a medium-sized prime to the sigma chain
	void add_medium (ID prime);
	// Add a large-sized prime to the sigma chain
	void add_large (ID prime);
	// Done adding primes to the sigma chain.
	void list_complete ();
	// Return the prime number of this sigma chain
	ID get_prime () { return (Prime); }
	// Return the power of this sigma chain
	int16_t get_power () { return (Power); }
	// Return the list of small prime powers
	small_prime_powers *get_small_powers () { return (&Small); }
	// ... unpacked (UnpackedStart)
	wide_powers *get_wide () { return (&Wide); }
	// Return the list of medium-sized prime powers
	ID *get_medium_list () { return (MediumPrimeList); }
	// Return the list of large-sized prime powers
	ID *get_large_list () { return (LargePrimeList); }
	// Return the number of medium-sized prime powers
	int get_num_medium () { return (NumMedium); }
	// During sigma_chain init for medium primes, subtract one sigma chain from another
	void sub_sc (sigma_chain *subsc) { get_small_powers()->sub (subsc->get_small_powers()); Wide.sub (subsc->get_wide ()); }
	// Multiplier for computing mpfn_index

private:
	// Small prime numbers produced by this sigma chain
	small_prime_powers Small;
	// ... unpacked
	wide_powers Wide;
	// Number of medium sized primes in the list
	int	NumMedium;
	// List of medium-sized primes produced by this sigma chain
	ID	*MediumPrimeList;
	// List of large-sized primes produced by this sigma chain
	ID	*LargePrimeList;
	// Prime number's ID
	ID	Prime;
	// Prime number's exponent
	int16_t	Power;
};

// This database keeps track of all the sigma chains, allowing fast lookup of a specific sigma chain given a prime and a power.
class sigma_chain_database {
public:
	// Constructor
	sigma_chain_database ();
	// Add a sigma chain to the database.
	void add (sigma_chain *sc);
	// Finished adding sigma chains.  Construct a map for doing quick lookups of the sigma chains.
	void adding_complete ();
	// Delete every sigma chain
	void reset ();
	// Find a sigma chain
	sigma_chain *get_sigma_chain (int p, int pow) { return (prime_database.get_sigma_chain (p, pow)); }
	sigma_chain *semi_carefully_get_sigma_chain (int p, int pow)
		{ sigma_chain *result;
		  result = prime_database.get_sigma_chain (p, pow);
		  if (result == NULL) sigma_chain_failure (p, pow);
		  return (result);
		}
	sigma_chain *carefully_get_sigma_chain (int p, int pow)
		{ sigma_chain *result;
		  result = prime_database.carefully_get_sigma_chain (p, pow);
		  if (result == NULL) sigma_chain_failure (p, pow);
		  return (result);
		}
private:
	// Array of pointers to sigma_chain objects
	sigma_chain **Array;
	// Number of pointers the array can hold
	int	ArraySize;
	// Next available ID
	int	NextID;
} sigma_chain_database;

// For faster access, this array contains the NumMedium values for
// all sigma chains with an exponent of one.

unsigned char num_mediums[MAX_PRIME_DATABASE_SIZE] = {0};


// This class maintains the search state when looking for MPFNs.
class search_state {
public:
	// Constructor
	search_state (search_context *context = &main_context) : ctx (context) {}
	// Destructor
	~search_state () {}

	// See if mpfn is already known
	int isNewMPFN ();

	// Print out a newly found MPFN!
	bool winner ();
	bool nets_are_exact_mpfn ();

	// Finish off a search.  See if it results in a mpfn
	void finish_search ();
	// Strategy 1: plain wac-a-mole.  2: first-better-of scoring.  3: plain with "locked-in" small primes that would undo
	// the current medium prime sigma chains.  4: first-better-of with locking.
	int wac_a_mole (bool first_better, bool locked, int settle);
	uint64_t data_leaf = 0;				// DataLog: this leaf's id (hash of its search powers)
	bool	data_traj = false;			// ... whether its trajectory is logged
	int	data_step_base = 0;			// ... steps used before the current wac_a_mole call
	void data_nets (std::ostream &os);
	int	wam_count = 0;				// wac_a_mole's steps left when it returned
	int	wam_min_need = 0;			// BalanceStats: the fewest wac-a-mole primes out of balance after an accepted move
	void note_move (small_prime_powers &nw) {	// BalanceStats: how an accepted move changed the nets of 2 and the search primes
		search_stats &st = ctx->stats;
		st.moves++;
		for (ID q = 0; q <= SEARCH_DEPTH; q++) {
			int d = q ? nw.get (q) - net_powers[SEARCH_DEPTH].get (q) : nw.get2 () - net_powers[SEARCH_DEPTH].get2 ();
			st.move_abs[q] += d < 0 ? -d : d, st.move_sq[q] += d * d;
		}
	}
	int	effective_pow2 = 0;			// Powers of 2 left to generate after 2's sigma chain (set by add2)
	int	trace_min = 1 << 30, trace_min_step = 0;	// RefindTrace: closest distance to the target's small powers, and when
	int	trace_distance ();
	bool	kick_balanced_state (int k);
	uint64_t balanced_state_hash ();
	void fix_locked_primes (unsigned char *locked_list);
	int self_feed_power (ID p, int old_power, int new_power);
	// A kick raises p by a instead of by its net count; it returns the size of the kick, 0 for none.  The new power needs
	// a chain.  The next kick often picks the same prime (0->3->6->9), and 163..199 hold their net count in only 4 bits
	// (-7..8), so -9 wrapped to +7 and sent p to powers 15-19.  Swapping p's chain also changes the other primes' nets,
	// which wrapped the same way (79..199 below effective 2^213, where kicks are frequent).  PerturbateGuard 1 (default)
	// skips a kick that would push any net out of its bit field, 2 instead shrinks it to the largest that fits, 0 does
	// neither (the old behavior).
	int kick_size (ID p, int old_power, int a, const small_prime_powers &net)
		{ ctx->stats.kicks++;
		  sigma_chain *old_sc = old_power ? sigma_chain_database.get_sigma_chain (p, old_power) : NULL;
		  for ( ; a > 0; a--) {
			sigma_chain *new_sc = prime_database.carefully_get_sigma_chain (p, old_power + a);
			if (new_sc == NULL) return (0);
			if (!PERTURBATE_GUARD || chain_swap_fits (net, old_sc, new_sc)) { ctx->stats.kicks_done++; return (a); }
			if (PERTURBATE_GUARD == 1) { ctx->stats.kicks_guarded++; return (0); }
			if (a == 1) ctx->stats.kicks_guarded++;
		  }
		  return (0); }
	// Do the nets fit their packed fields after replacing chain old_sc (or none) by new_sc (or none)?  A chain's packed
	// fields hold raw deltas (not excess notation), so read its exact values from its wide copy.
	// Only the primes whose chain values differ are looked at (an AVX2 compare finds them).
	static bool chain_swap_fits (const small_prime_powers &net, sigma_chain *old_sc, sigma_chain *new_sc)
		{ static const wide_powers zero_wide = {};
		  small_prime_powers &n = const_cast<small_prime_powers &> (net);
		  const wide_powers *o = old_sc ? old_sc->get_wide () : &zero_wide, *w = new_sc ? new_sc->get_wide () : &zero_wide;
		  auto check = [&] (ID q) { int v = n.get (q) + w->get (q) - o->get (q);
					    if (fits_packed (q, v)) return (true);
					    overflow_prime = q, overflow_value = v; return (false); };
		  uint32_t m = ~(uint32_t) _mm256_movemask_epi8 (_mm256_cmpeq_epi16 (_mm256_loadu_si256 ((const __m256i *) o->w16),
										   _mm256_loadu_si256 ((const __m256i *) w->w16)));
		  for (m &= 0x55555555; m; m &= m - 1) if (!check ((ID) (_tzcnt_u32 (m) / 2))) return (false);
		  for (int i = 0; i < WIDE8; i += 32) {
			m = ~(uint32_t) _mm256_movemask_epi8 (_mm256_cmpeq_epi8 (_mm256_loadu_si256 ((const __m256i *) (o->w8 + i)),
										 _mm256_loadu_si256 ((const __m256i *) (w->w8 + i))));
			for ( ; m; m &= m - 1) {
				int q = WIDE16 + i + (int) _tzcnt_u32 (m);
				if (q < NUM_SMALL_PRIMES && !check ((ID) q)) return (false);
			}
		  }
		  return (true); }
	void check_move (ID p, int old_power, int new_power, const small_prime_powers &net)
		{ ctx->stats.moves_checked++;
		  sigma_chain *o = old_power ? sigma_chain_database.get_sigma_chain (p, old_power) : NULL;
		  sigma_chain *n = new_power ? prime_database.carefully_get_sigma_chain (p, new_power) : NULL;
		  if (new_power && n == NULL) return;	// No chain: the move is skipped, nothing changes
		  if (!chain_swap_fits (net, o, n)) ctx->stats.moves_overflowed++, diag_note (DIAG_OVERFLOW, overflow_prime, overflow_value); }
	int kick_amount () { return (PERTURBATE_AMOUNT > 0 ? PERTURBATE_AMOUNT : 1 + (int) ctx->rs.next255 () % -PERTURBATE_AMOUNT); }

	int work_on_semis (unsigned char *trial_small_powers, small_prime_powers *trial_net_powers, unsigned char *locked_list = NULL); // Work on the semi-small primes
	// Wrapped nets.  The packed words add exactly as integers, so a field that overflows (a semi over-held by 4 in a 3-bit
	// field reads +4) only decodes wrong, and only until it is back in range.  The first wrap reads as the field's limit,
	// so a fix or move that reads a limit takes the exact net, summed from the wide chains in use.  Without this the fix
	// went the wrong way (+4 instead of -4, leaving -8, which reads 0) and ratcheted semis to powers like 521^20.
	ID	trial_moved = (ID) -1;		// During a trial's work_on_semis: the wac-a-mole prime the trial moved ...
	int	trial_moved_power = 0;		// ... and its trial power
	int exact_net (ID q, const unsigned char *semi_powers);
	int checked_net (ID q, int v, const unsigned char *semi_powers)
		{ if (!at_field_limit (q, v)) return (v);
		  ctx->stats.nets_at_limit++;
		  int x = exact_net (q, semi_powers);
		  if (x != v) ctx->stats.nets_wrapped++;
		  return (x); }
	sigma_chain *hyperhelper (ID i);
	int find_hyperpower ();

	// Try to apply substitutions
	void find_subst (int p2, int p3, int p5, int p7, int p11, int p13);

	// Apply a substitution
	void apply_subst (struct subst *sub, int direction, int print);

	// Add a small sigma chain to the current totals
	void add2 (sigma_chain *sc);
	bool add_next_search_power (sigma_chain *sc);

	// Special add routines used when verifying
	void addv (sigma_chain *sc) {
		ID	p = sc->get_prime ();
		int	power = sc->get_power ();
		quiet_sigma_chain_failure = 1;
		invalidate_medium_counts ();
		if (p == 0) {
			memset (search_powers, 0, sizeof (search_powers));
			memset (small_powers, 0, sizeof (small_powers));
			medium_powers_above_one.clear ();
			net_powers[SEARCH_DEPTH] = *sc->get_small_powers ();
			search_powers[0] = power;
		} else if (p < NUM_SMALL_PRIMES || power != 1) {
			net_powers[SEARCH_DEPTH].add (sc->get_small_powers ());
			if (p <= SEARCH_DEPTH) search_powers[p] = power;
			else if (p < NUM_SMALL_PRIMES) small_powers[p] = power;
			else medium_powers_above_one[p] = power;
		}
	}

	// Set some initial state prior to doing a finish_search
	void prep_for_search () {
		wide_live = UNPACKED_START != 0;
		memset (small_powers, 0, sizeof (small_powers));	// Clear the small powers
		medium_powers_above_one.clear();			// Clear the medium powers
		invalidate_medium_counts ();
		hist_checks = 0;
		work_on_queue ();					// Do the initial medium power conflict check (prior to testing heuristics)
	}

	// Work on resolving the medium powers.  Returns success if all conflicts resolved.
	void work_on_queue (bool count_in_stats = FALSE, unsigned char *contributing_small_primes = NULL);
	void work_on_queue_full (unsigned char *contributing_small_primes, bool count_in_stats);
	void work_on_queue_tracked (unsigned char *contributing_small_primes, bool count_in_stats);
	void medium_sync (const unsigned char *powers);
	void conflict_stats_step (int step);
	int medium_conflicts (const unsigned char *powers);
	int is_conflicted () { return (conflicted); }

	// Print the search state
	friend std::ostream& operator<< (std::ostream &os, search_state &ss);

	// Fill a map with all the small and medium prime powers used in creating this search result
	void make_powers_map (std::map<ID,int> &Powers);

	// Traverse the search tree positioning us on the next item to either prune or work on
	// Returns true for success, false for end of search tree.  A subtree can be traversed: the search powers at
	// depths <= floor are never changed, and nodes at leaf_depth are returned (only leaf_depth == SEARCH_DEPTH
	// prepares the node for finish_search).
	bool traverse (int floor = 0, int leaf_depth = SEARCH_DEPTH);
	bool traverse_untimed (int floor, int leaf_depth);
	void finish_search_untimed ();
	void print_progress ();

	// Search the subtree below this node with a fresh context, saving the results in unit (see parallelSearch)
	void run_subtree (search_unit *unit, int two_power);

	// Best-first search (see bestFirstSearch)
	float leaf_rank ();
	void collect_leaves (int floor, std::vector<ranked_leaf> &leaves);
	void rebuild_leaf (const ranked_leaf &leaf);

	// LeafLog: features of the leaf before wac-a-mole, and the score at checkpoints during it
	void leaf_features (std::ostream &os);
	void note_progress (int step, score_and_select &score) {
		if (step == 100) progress[0] = score.get_score (), progress[1] = score.get_num_needing_work ();
		if (step == 300) progress[2] = score.get_score (), progress[3] = score.get_num_needing_work ();
		if (step == 1000) progress[4] = score.get_score (), progress[5] = score.get_num_needing_work ();
		if (score.get_score () < best_score) best_score = score.get_score ();
		last_step = step;
	}
	int	progress[6], best_score, last_step;

	// Diagnostics of one wac-a-mole run (LeafLog / NearMissLog): how often it returned to a state it had already been in,
	// and how much work_on_queue had to change medium-prime powers (collisions of medium primes)
	void note_state ();
	int	deficit ();
	void dump_state (std::ostream &os, int result, score_and_select &score, int semis_out);
	int	woq_changes = 0;			// Medium-prime power changes made by work_on_queue
	unsigned int hist_checks = 0;			// HistogramFile: periodic medium checks in this leaf
	int	max_above_one = 0;			// Most medium primes at a power above one at once
	int	revisits = 0, stays = 0, distinct = 0;	// Steps that returned to an earlier state, stayed put, were new
	uint64_t last_state_hash = 0;

	// Test the heuristics.  TRUE means we should test this candidate.
	bool test_heuristics (bool prepped_for_search = FALSE);
	int min_heuristic_power ();
	int max_heuristic_power ();
	void output_prune_reason ();

	// Did we find an MPFN?
	int isMPFN () { return (net_powers[SEARCH_DEPTH].isMPFN ()); }
	// Return the index of the multiplier
	int multiplier () { return (net_powers[SEARCH_DEPTH].multiplier ()); }

	// Internal routines for stats gathering
	void adjustPower (ID p, int adj) { net_powers[search_depth].adjustPower (p, adj); }
	void statsdump2 (std::ofstream &of, ID limit) { net_powers[search_depth].statsdump2 (of, limit); }

	// Debug routine
	void validate ();

	// Output stats on min/max net_powers.  Sample output during a search depth 7 test of 2^513
	// Set0: 23:0+19,29:0+17,31:0+21,37:0+16,41:0+12,43:0+19,47:0+14,53:0+12,59:0+9,61:0+11,67:0+11,71:0+12,73:0+10,79:0+10,83:0+8,89:0+7,97:0+9,101:0+7,103:0+8,107:0+8,109:0+10,113:0+6,127:0+8,131:0+7,137:0+6,139:0+8,149:0+5,151:0+8,157:0+8,163:0+4,167:0+6,173:0+5,179:0+4,181:0+10,191:0+5,193:0+6,197:0+4,199:0+6,211:0+8,223:0+9,227:0+7,229:0+6,233:0+3,239:0+5,241:0+5,251:0+4,257:0+4,263:0+5,269:0+4,271:0+6,277:0+4,281:0+5,283:0+3,293:0+4,307:0+5,311:0+3,313:0+5,317:0+4,331:0+5,337:0+5,347:0+5,349:0+6,353:0+3,359:0+4,367:0+4,373:0+4,379:0+5,383:0+3,389:0+1,397:0+4,401:0+3,409:0+5,419:0+5,421:0+3,431:0+5,433:0+4,439:0+4,443:0+4,449:0+4,457:0+2,461:0+3,463:0+3,467:0+3,479:0+1,487:0+3,491:0+3,499:0+4,503:0+2,509:0+3,521:0+4,523:0+4,541:0+2,547:0+6,557:0+1,563:0+4,569:0+3,571:0+2,577:0+3,587:0+4,593:0+2,599:0+3
	// Set1: 23:-10+16,29:-7+14,31:-10+18,37:-9+14,41:-6+11,43:-7+13,47:-5+9,53:-7+9,59:-3+5,61:-7+8,67:-9+11,71:-7+7,73:-4+8,79:-7+8,83:-6+6,89:-2+3,97:-7+9,101:-4+6,103:-4+7,107:-4+4,109:-4+8,113:-2+6,127:-5+6,131:-5+6,137:-2+4,139:-4+6,149:-2+4,151:-4+7,157:-5+5,163:-2+3,167:-2+4,173:-2+3,179:-1+1,181:-5+6,191:-2+3,193:-3+3,197:-2+3,199:-3+4,211:-5+5,223:-5+5,227:-3+4,229:-4+3,233:-2+3,239:-2+3,241:-2+3,251:-3+4,257:-2+3,263:-2+3,269:-2+3,271:-3+4,277:-2+2,281:-3+4,283:-2+3,293:-2+2,307:-3+4,311:-2+2,313:-2+3,317:-3+4,331:-3+4,337:-2+4,347:-1+1,349:-3+3,353:-1+2,359:-1+1,367:-3+4,373:-2+2,379:-3+3,383:-1+2,389:-1+1,397:-2+3,401:-1+2,409:-2+2,419:-1+1,421:-2+2,431:-3+3,433:-3+3,439:-1+1,443:-1+2,449:-2+2,457:-1+1,461:-1+1,463:-1+1,467:-1+2,479:0+0,487:-2+2,491:-2+3,499:-3+4,503:-1+2,509:-1+2,521:-3+4,523:-3+3,541:0+1,547:-3+4,557:-1+1,563:-1+1,569:0+0,571:-2+3,577:-2+2,587:-1+2,593:-1+2,599:-2+2
	// Set2: 23:-19+17,29:-16+16,31:-20+20,37:-14+14,41:-12+11,43:-19+15,47:-11+10,53:-11+10,59:-7+6,61:-12+11,67:-18+15,71:-14+12,73:-11+10,79:-12+9,83:-8+7,89:-6+4,97:-12+10,101:-9+8,103:-10+8,107:-9+7,109:-10+10,113:-7+6,127:-9+7,131:-7+7,137:-7+6,139:-8+6,149:-6+4,151:-9+7,157:-8+7,163:-4+4,167:-4+4,173:-6+5,179:-2+2,181:-6+7,191:-4+3,193:-4+5,197:-5+4,199:-4+5,211:-6+7,223:-8+7,227:-5+5,229:-4+4,233:-4+3,239:-3+4,241:-3+3,251:-3+5,257:-4+4,263:-6+5,269:-4+3,271:-3+4,277:-5+4,281:-4+5,283:-5+5,293:-3+3,307:-6+5,311:-2+2,313:-3+4,317:-4+4,331:-4+4,337:-7+5,347:-2+2,349:-3+4,353:-4+4,359:-3+2,367:-5+4,373:-3+3,379:-5+5,383:-3+2,389:-1+2,397:-4+4,401:-2+2,409:-3+2,419:-2+2,421:-2+3,431:-4+3,433:-4+4,439:-3+3,443:-3+3,449:-3+3,457:-2+2,461:-3+2,463:-1+1,467:-2+2,479:-1+1,487:-2+3,491:-2+3,499:-4+4,503:-4+2,509:-2+2,521:-4+4,523:-3+3,541:-1+1,547:-5+4,557:-2+2,563:-3+3,569:-1+1,571:-2+3,577:-4+4,587:-2+2,593:-2+2,599:-2+2
	// And a shorter sample run from a depth 8 test of 2^644
	// Set0: 29:0+19,31:0+31,37:0+16,41:0+15,43:-1+19,47:0+14,53:0+15,59:0+11,61:0+14,67:0+18,71:0+10,73:0+11,79:0+14,83:-1+8,89:0+8,97:0+10,101:0+7,103:0+9,107:0+9,109:0+9,113:0+8,127:-1+9,131:0+7,137:0+8,139:0+7,149:0+6,151:0+10,157:0+8,163:0+6,167:0+5,173:0+5,179:0+3,181:-1+11,191:0+6,193:0+6,197:0+4,199:0+5,211:0+9,223:0+9,227:0+7,229:0+6,233:0+4,239:0+4,241:0+4,251:0+5,257:0+3,263:0+4,269:0+3,271:0+8,277:0+5,281:0+6,283:0+3,293:0+4,307:0+7,311:0+3,313:0+5,317:0+5,331:0+6,337:0+5,347:0+3,349:0+4,353:0+3,359:0+4,367:0+5,373:0+4,379:0+7,383:0+3,389:0+2,397:0+4,401:0+3,409:-1+4,419:0+5,421:0+5,431:0+7,433:0+5,439:0+4,443:0+3,449:0+4,457:0+3,461:0+4,463:0+2,467:0+4,479:0+1,487:0+4,491:0+4,499:0+4,503:0+2,509:0+3,521:0+4,523:0+7,541:0+2,547:0+7,557:0+2,563:0+3,569:0+3,571:0+5,577:0+3,587:0+4,593:0+3,599:0+4
	// Set1: 29:-9+17,31:-11+22,37:-8+16,41:-6+12,43:-8+15,47:-8+9,53:-6+12,59:-3+6,61:-6+11,67:-13+11,71:-6+9,73:-7+9,79:-7+9,83:-5+6,89:-3+5,97:-10+9,101:-6+7,103:-6+8,107:-5+6,109:-7+10,113:-4+4,127:-4+7,131:-5+6,137:-3+6,139:-4+7,149:-3+4,151:-4+7,157:-5+7,163:-3+3,167:-3+4,173:-3+4,179:-1+2,181:-6+8,191:-3+3,193:-3+3,197:-3+3,199:-4+5,211:-5+6,223:-4+5,227:-3+4,229:-4+4,233:-2+3,239:-2+3,241:-3+3,251:-4+4,257:-2+3,263:-3+3,269:-3+5,271:-4+4,277:-2+2,281:-5+5,283:-3+3,293:-3+3,307:-3+4,311:-2+2,313:-3+4,317:-5+6,331:-3+4,337:-3+4,347:-1+2,349:-3+4,353:-1+1,359:-1+2,367:-4+5,373:-2+3,379:-4+4,383:-1+1,389:-1+1,397:-3+3,401:-2+2,409:-3+3,419:-1+2,421:-3+3,431:-3+4,433:-3+4,439:-2+2,443:-1+2,449:-2+3,457:-1+2,461:-1+2,463:-1+2,467:-2+3,479:0+0,487:-2+2,491:-3+3,499:-4+5,503:-2+3,509:-1+1,521:-3+4,523:-3+3,541:-1+1,547:-3+4,557:-2+2,563:-1+1,569:-1+1,571:-2+3,577:-2+3,587:-1+1,593:-2+3,599:-2+2
	// Set2: 29:-18+18,31:-24+23,37:-16+15,41:-14+15,43:-17+16,47:-14+11,53:-13+12,59:-9+9,61:-13+13,67:-17+16,71:-12+11,73:-12+10,79:-11+10,83:-11+8,89:-7+6,97:-14+12,101:-10+9,103:-9+9,107:-8+8,109:-13+12,113:-6+6,127:-11+9,131:-9+7,137:-9+8,139:-8+8,149:-7+6,151:-9+9,157:-8+7,163:-4+5,167:-4+4,173:-7+6,179:-3+3,181:-7+8,191:-4+4,193:-4+4,197:-6+5,199:-4+6,211:-6+6,223:-7+7,227:-6+6,229:-5+5,233:-3+4,239:-5+4,241:-3+4,251:-5+5,257:-4+3,263:-6+5,269:-4+3,271:-4+4,277:-6+6,281:-5+6,283:-3+4,293:-5+4,307:-5+6,311:-3+3,313:-4+5,317:-5+5,331:-5+5,337:-7+5,347:-2+2,349:-3+4,353:-4+4,359:-3+3,367:-5+4,373:-3+3,379:-6+6,383:-3+2,389:-1+2,397:-4+4,401:-3+3,409:-3+3,419:-2+4,421:-3+3,431:-4+4,433:-4+5,439:-4+4,443:-3+3,449:-4+4,457:-2+2,461:-3+3,463:-2+2,467:-3+3,479:-1+1,487:-3+3,491:-3+3,499:-4+5,503:-4+3,509:-2+2,521:-3+5,523:-3+3,541:-1+1,547:-5+4,557:-3+2,563:-3+2,569:-2+2,571:-2+3,577:-4+4,587:-2+2,593:-3+3,599:-2+2
#ifdef NET_POWER_STATS
	struct {
		int	min;
		int	max;
	} net_stats[3][MAX_SMALL_PRIMES];
	void net_stats_init () { memset (net_stats, 0, sizeof (net_stats)); }
	void net_stat (int i, ID p, int more_power) {
		if (more_power < net_stats[i][p].min) net_stats[i][p].min = more_power;
		if (more_power > net_stats[i][p].max) net_stats[i][p].max = more_power;
	}
	void net_stats_dump () {
		int i;
		ID p;
		if (++net_stats[0][0].min % 10000 != 0) return;
		for (i = 0; i < 3; i++) {
			for (p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++) {
				if (p == SEARCH_DEPTH+1) *ctx->out << "Set" << i << ": "; else *ctx->out << ',';
				*ctx->out << prime_database.get_prime_string (p) << ':' << net_stats[i][p].min << '+' << net_stats[i][p].max;
			}
			*ctx->out << '\n' << std::flush;
		}
	}
#else
	void net_stats_init () {}
	void net_stat (int i, ID p, int more_power) {}
	void net_stats_dump () {}
#endif

// Keep track of medium-sized prime powers that have been or need to be changed.  Note "loops" can occur
// during the changing process, and we sometimes leave the powers in an unresolved state, hoping that a later
// sigma chain will resolve the loop.

private:
	// The powers of the primes whose sigma chains have been added to the current result.
	int	search_powers[MAX_SEARCH_DEPTH+1];		// Smallest powers
	unsigned char small_powers[MAX_SMALL_PRIMES];	// Powers for wac-a-mole and semi-small primes
	std::map<ID,char> medium_powers_above_one;	// We assume medium powers are zero or one.  These are the exceptions.

	// The powers produced by the added sigma chains.  We track the difference between the power of added sigma chains and
	// the powers produced by those sigma chains.  Snapshots of the "net" sigma chains are kept as we descend the search_depth primes.
	small_prime_powers net_powers[MAX_SEARCH_DEPTH+1];	// The net powers, one for each level of the search tree
	wide_powers wide_net[MAX_SEARCH_DEPTH+1];		// ... unpacked (kept for UnpackedStart)
	bool	wide_live = false;				// UnpackedStart: wide_net[SEARCH_DEPTH] is the leaf's state (not yet packed)
	// The net power of p at depth d, from the unpacked powers with UnpackedStart (exact) or else the packed ones
	int net_get (int d, ID p) { return (UNPACKED_START ? wide_net[d].get (p) : net_powers[d].get (p)); }
	bool unpacked_start ();
	//std::map<ID,char> saved_medium_powers_above_one;	// Copy of the medium powers greater than one
	int	search_depth;				// How far down the search depth tree we've descended
public:
	search_context *ctx;				// Random stream and statistics shared with other searches
private:
	int	conflicted;				// TRUE if last work_on_queue failed due to a loop
};


//
// Global variables
//

static ID *ListBuffer = NULL;
static int ListBufferSize = 0;
static ID *BigListBuffer = NULL;
static int BigListBufferSize = 0;
static std::vector<void *> list_blocks;		// Every block allocated for the lists, freed by free_list_buffers
static void free_list_buffers () {
	for (void *b : list_blocks) free (b);
	list_blocks.clear ();
	ListBuffer = BigListBuffer = NULL;
	ListBufferSize = BigListBufferSize = 0;
}

//
// Utility Routines
//

// The last sigma chain failure reported on this thread (repeats are not reported)
static thread_local int last_p = 0;
static thread_local int last_pow = 0;

// Forget which failure was last reported, so a unit of parallel work prints the same whichever thread runs it
void reset_sigma_chain_failure_reports () { last_p = 0; last_pow = 0; }

// Finding a sigma chain failed
void sigma_chain_failure (
	int	p,
	int	pow)
{
	if (quiet_sigma_chain_failure) return;
	if (p == last_p && pow <= last_pow) return;
	last_p = p;
	last_pow = pow;
	*thread_out << "Sigma chain not found: " << prime_database.get_prime_string (p) << '^' << pow << '\n' << std::flush;
}

// Is a number prime
int isprime (int p) {
	int	f;

	for (f = 2; f * f <= p; f++, f |= 1) if (p % f == 0) return (0);
	return (1);
}

void add_to_list (short x)
{
	if (ListBufferSize == 0) {
		std::cout << "List Buffer overflow.\n" << std::flush;
		exit (1);
	}
	*ListBuffer++ = x;
	ListBufferSize--;
}

void add_to_big_list (short x)
{
	if (BigListBufferSize == 0) {
		std::cout << "Big List Buffer overflow.\n" << std::flush;
		exit (1);
	}
	*BigListBuffer++ = x;
	BigListBufferSize--;
}

std::ostream& operator<< (std::ostream &os, small_prime_powers &small)
{
	int first = 1;
	if (small.a.Power2) {
		first = 0;
		os << '2';
		if (small.a.Power2 > 1) os << '^' << (short) small.a.Power2;
	}
	if (small.a.Power3) {
		if (first) first = 0; else os << '.';
		os << '3';
		if (small.a.Power3 > 1) os << '^' << (short) small.a.Power3;
	}
	for (ID i = 2; i < NUM_SMALL_PRIMES; i++) {
		if (small.a.Powers[i-2] == 0) continue;
		if (first) first = 0; else os << '.';
		os << prime_database.get_prime_string (i);
		if (small.a.Powers[i-2] > 1) os << '^' << (short) (char) small.a.Powers[i-2];
	}
	return os;
}

// Return negative if arg1 < arg2, zero if arg1 = arg2, positive if arg1 > arg2
int __cdecl number_compare( const char *arg1, const char *arg2 )
{
	int	len1, len2;
	len1 = (int) strlen (arg1);
	len2 = (int) strlen (arg2);
	if (len1 != len2) return (len1 - len2);
	return (strcmp (arg1, arg2));
}

// Return true if lhs less than rhs
struct primeDBclasscomp {
	bool operator() (const ID &lhs, const ID &rhs) const {
		return (number_compare (prime_database.get_prime_string (lhs), prime_database.get_prime_string (rhs)) < 0);
	}
};

struct prime_power {
	char	*prime;
	int	power;
};

int __cdecl prime_power_compare( const void *arg1, const void *arg2 )
{
	struct prime_power *s1, *s2;
	s1 = (struct prime_power *) arg1;
	s2 = (struct prime_power *) arg2;
	return (number_compare (s1->prime, s2->prime));
}

std::ostream& operator<< (std::ostream &os, search_state &ss)
{
	std::map<ID,int> Powers;
	std::map<ID,int>::iterator it;
	struct prime_power sortarray[2000];
	ID	i = 0;
	int	n, j;

	ss.make_powers_map (Powers);
	n = 0;
	for (it = Powers.begin(); it != Powers.end(); it++) {
		if (it->second == 0) continue;
		sortarray[n].prime = prime_database.get_prime_string (it->first);
		sortarray[n++].power = it->second;
		// pow is negative or has no sigma chain when printing an unbalanced (non-winner) state
		ID i = it->first;
		int pow = it->second;
		if (pow >= 2) {
			sigma_chain *sc;
			ID	*p;
			sc = prime_database.carefully_get_sigma_chain (i, pow);
			if (sc != NULL) for (p = sc->get_large_list (); *p; p++) {
				sortarray[n].prime = big_prime_database.get_prime_string (*p);
				sortarray[n++].power = 1;
			}
		}
	}

//GW: we could use a map with a compare function (like we did in NON-WINNER) instead

	// sort the primes
	qsort (sortarray, n, sizeof (struct prime_power), prime_power_compare);

	// Output sorted primes
	os << "2^" << sortarray[0].power;
	for (j = 1; j < n; j++) {
		os << '.' << sortarray[j].prime;
		if (sortarray[j].power > 1) os << '^' << sortarray[j].power;
	}

	return os;
}


//
// Class routines
//


// Increment a small power during the formation of a sigma chain.  Necessary so that adding negative values doesn't cause
// carries during 32/64-bit math: with 32-bit lanes (add and sub) a borrow must not leave the field's 32-bit half.
void small_prime_powers::adjust (
	ID	prime,
	int16_t	pow)
{
	const small_prime_field &f = small_prime_fields[prime];
	int64_t power64 = pow;
	power64 <<= f.shift;
	if (LANES64 || f.shift >= 32)
		c.Power64[f.word] += power64;
	else {
		c.Power64[f.word] =
			(c.Power64[f.word] & 0xFFFFFFFF00000000ULL) +
			((c.Power64[f.word] + power64) & 0xFFFFFFFFULL);
	}
}

// Increment a small power during the formation of a sigma chain
void small_prime_powers::add (
	ID	prime,
	int16_t pow)
{
	adjust (prime, pow);
}

// This is for constructing sigma chains.  Zero the small prime powers, set initial power for the sigma chain.
void small_prime_powers::setInitial (
	ID	prime,
	int16_t pow)
{
	// Zero all the small prime powers
	memset (this, 0, sizeof (small_prime_powers));
	// Sigma chains for a power of to are stored in a "biased" format
	if (prime == 0) {
		for (ID i = 0; i < NUM_SMALL_PRIMES; i++) {
			const small_prime_field &f = small_prime_fields[i];
			c.Power64[f.word] |= bfi64 (c.Power64[f.word], f.shift, f.bits, zeroval (i));
		}
	}
	// For sigma chains of small primes, initialize the power to a negative number.  That is, adding this sigma chain means that
	// other sigma chains will need to generate prime^pow.
	if (prime < NUM_SMALL_PRIMES) adjust (prime, -pow);
}


// Constructor
prime_database::prime_database ()
{
	int	p;
	Array = (struct prime_database_entry **) malloc (MAX_PRIME_DATABASE_SIZE * sizeof (struct prime_database_entry *));
	ArraySize = MAX_PRIME_DATABASE_SIZE;
	NextID = 0;
	Map = (ID *) malloc (8192 * sizeof (ID));
	memset (Map, 0xFF, 8192 * sizeof (ID));
	// The small primes are added by add_small_primes once the layout is known
}

ID prime_database::lookup (
	char	*prime)
{
	for (ID i = Map[get_hash_value (prime)]; i != 0xFFFF; i = Array[i]->next) {
		if (strcmp (prime, Array[i]->prime) == 0) return (i);
	}
	return (0);
}

ID prime_database::lookup (
	int	prime)
{
	char	buf[20];
	sprintf (buf, "%d", prime);
	return (lookup (buf));
}

// If not already in the database, add the prime to the database.
// Return the prime's ID.
ID prime_database::add (
	int	prime)
{
	char	buf[15];
	// Primes up to 16384 have distinct hash values, but a longer prime hashes by its last 5 digits and can share a
	// bucket (398581 and 277): only take the bucket's first ID when it is this prime
	if (prime <= 16384) {
		ID i = Map [get_hash_value (prime)];
		if (i != 0xFFFF && atoi (Array[i]->prime) == prime) return (i);
	}
	sprintf (buf, "%d", prime);
	return (add (buf));
}
ID prime_database::add (
	char	*prime)
{
	for (ID i = Map[get_hash_value (prime)]; i != 0xFFFF; i = Array[i]->next) {
		if (strcmp (prime, Array[i]->prime) == 0) return (i);
	}
	return (forced_add (prime));
}
ID prime_database::forced_add (
	int	prime)
{
	char	buf[15];
	sprintf (buf, "%d", prime);
	return (forced_add (buf));
}
ID prime_database::forced_add (
	char	*prime)
{
	ID	*p;
	if (NextID == ArraySize) {
		std::cout << "Prime database overflow.\n" << std::flush;
		exit (1);
	}
	Array[NextID] = (struct prime_database_entry *) malloc (sizeof (struct prime_database_entry) - 4 + strlen (prime) + 1);
	Array[NextID]->num_sigma_chains = 0;
	Array[NextID]->Array = NULL;
	//Array[NextID]->num_gen_chains = 0;
	//Array[NextID]->GenArray = NULL;
	strcpy (Array[NextID]->prime, prime);

	for (p = &Map[get_hash_value (prime)]; *p != 0xFFFF; p = &Array[*p]->next);
	*p = NextID;
	Array[NextID]->next = 0xFFFF;

	return (NextID++);
}

// Add a sigma chain to the array
void prime_database::set_sigma_chain (
	ID	id,
	int16_t	pow,
	sigma_chain *sc)
{
	if (Array[id]->Array == NULL) {
		int	elements, size;
		elements = Array[id]->num_sigma_chains+1;
		// Pad some arrays so that we can use get_sigma_chain
		// instead of carefully_get_sigma_chain in some places.
		if (id > SEARCH_DEPTH && id < NUM_SMALL_PRIMES) elements += 16;
		size = elements * sizeof (sigma_chain *);
		Array[id]->Array = (sigma_chain **) malloc (size);
		memset (Array[id]->Array, 0, size);
		Array[id]->Array[0] = new sigma_chain (id, 0);
		Array[id]->Array[0]->list_complete ();
		sigma_chain_rows[id] = Array[id]->Array;
	}
	Array[id]->Array[pow] = sc;
}

// Constructor
big_prime_database::big_prime_database ()
{
	Array = (struct big_prime_database_entry **) malloc (BIG_PRIME_DATABASE_SIZE * sizeof (struct big_prime_database_entry *));
	ArraySize = BIG_PRIME_DATABASE_SIZE;
	NextID = 1;
	Map = (ID *) malloc (8192 * sizeof (ID));
	memset (Map, 0xFF, 8192 * sizeof (ID));
}

// If not already in the database, add the prime to the database.
// Return the prime's ID.
ID big_prime_database::add (
	char	*prime)
{
	ID	i, *p;
	for (i = Map[get_hash_value (prime)]; i != 0xFFFF; i = Array[i]->next) {
		if (strcmp (prime, Array[i]->prime) == 0) return (i);
	}
	if (NextID == ArraySize) {
		std::cout << "Big prime database overflow.\n" << std::flush;
		exit (1);
	}
	Array[NextID] = (struct big_prime_database_entry *)
		malloc (sizeof (struct big_prime_database_entry) - 4 + strlen (prime) + 1);
	strcpy (Array[NextID]->prime, prime);

	for (p = &Map[get_hash_value (prime)]; *p != 0xFFFF; p = &Array[*p]->next);
	*p = NextID;
	Array[NextID]->next = 0xFFFF;

	return (NextID++);
}


// If in the database, return TRUE
int big_prime_database::is_in_database (
	char	*prime)
{
	for (ID i = Map[get_hash_value (prime)]; i != 0xFFFF; i = Array[i]->next) {
		if (strcmp (prime, Array[i]->prime) == 0) return (1);
	}
	return (0);
}


sigma_chain::sigma_chain (
	ID	prime,
	int16_t power)
{
	Prime = prime;
	Power = power;
	Small.setInitial (prime, power);
	Wide.clear ();
	if (prime < NUM_SMALL_PRIMES) Wide.add_one (prime, -power);
	prime_database.set_sigma_chain_count (prime, power);
	if (ListBufferSize < 100) {
		ListBuffer = (ID *) malloc (LIST_SIZE * sizeof (ID));
		ListBufferSize = LIST_SIZE;
		list_blocks.push_back (ListBuffer);
	}
	if (BigListBufferSize < 100) {
		BigListBuffer = (ID *) malloc (BIG_LIST_SIZE * sizeof (ID));
		BigListBufferSize = BIG_LIST_SIZE;
		list_blocks.push_back (BigListBuffer);
	}
	NumMedium = 0;
	MediumPrimeList = ListBuffer;
	LargePrimeList = NULL;
}
void sigma_chain::add_small (
	ID	prime,
	int16_t pow)
{
	Small.add (prime, pow);
	if (!Wide.add_one (prime, pow)) {
		std::cout << "Sigma chain of " << prime_database.get_prime_string (Prime) << '^' << Power << " has " << prime_database.get_prime_string (prime)
			  << '^' << pow << ", too many for its unpacked lane\n" << std::flush;
		exit (1);
	}
}
void sigma_chain::add_medium (
	ID	prime)
{
	add_to_list (prime);
	NumMedium++;
}
void sigma_chain::add_large (
	ID	prime)
{
	if (LargePrimeList == NULL) {
		add_to_list (0);
		LargePrimeList = BigListBuffer;
	}
	add_to_big_list (prime);
}
void sigma_chain::list_complete ()
{
	add_large (0);
}



// Constructor
sigma_chain_database::sigma_chain_database ()
{
	Array = (sigma_chain **) malloc (SIGMA_CHAIN_DATABASE_SIZE * sizeof (sigma_chain *));
	ArraySize = SIGMA_CHAIN_DATABASE_SIZE;
	NextID = 0;
}

// Add the sigma_chain to the database.
void sigma_chain_database::add (
	sigma_chain *sc)
{
	if (NextID == ArraySize) {
		std::cout << "Sigma chain database overflow.\n" << std::flush;
		exit (1);
	}
	Array[NextID++] = sc;
}

// Finished adding sigma chains.  Construct a map for doing quick lookups of the sigma chains.
void sigma_chain_database::adding_complete ()
{
	for (int i = 0; i < NextID; i++) {
		prime_database.set_sigma_chain (Array[i]->get_prime (), Array[i]->get_power (), Array[i]);
	}
}

// Delete every sigma chain (call prime_database.reset_to_small_primes afterwards)
void sigma_chain_database::reset ()
{
	for (int i = 0; i < NextID; i++) delete Array[i];
	NextID = 0;
}

// Forget every sigma chain and every prime but the small ones.  The small primes keep their IDs: they were added first,
// in ID order, so relinking them in ID order rebuilds the same hash chains.
void prime_database::reset_to_small_primes ()
{
	for (ID id = 0; id < NextID; id++) {
		if (Array[id]->Array != NULL) {
			// The power-0 chain is set_sigma_chain's own, except for primes 3..(small) whose power-0 chains are in the
			// sigma chain database (readSigmaChainsDatabase adds them), deleted with it
			if (id == 0 || id >= NUM_SMALL_PRIMES) delete Array[id]->Array[0];
			free (Array[id]->Array);
		}
		sigma_chain_rows[id] = NULL;
		if (id >= NUM_SMALL_PRIMES) free (Array[id]);
		else Array[id]->Array = NULL, Array[id]->num_sigma_chains = 0;
	}
	NextID = NUM_SMALL_PRIMES;
	memset (Map, 0xFF, 8192 * sizeof (ID));
	for (ID id = 0; id < NUM_SMALL_PRIMES; id++) {
		ID	*p;
		for (p = &Map[get_hash_value (Array[id]->prime)]; *p != 0xFFFF; p = &Array[*p]->next);
		*p = id;
		Array[id]->next = 0xFFFF;
	}
}

// Forget every big prime
void big_prime_database::reset ()
{
	for (ID id = 1; id < NextID; id++) free (Array[id]);
	NextID = 1;
	memset (Map, 0xFF, 8192 * sizeof (ID));
}


// Build a map of all the primes and powers (not including big primes)
void search_state::make_powers_map(std::map<ID,int> &Powers)
{
	ID	p, *m;
	sigma_chain *sc;
	std::map<ID,char>::iterator it2;

	for (p = 0; p <= SEARCH_DEPTH; p++) {
		if (search_powers[p] == 0) continue;
		Powers[p] = search_powers[p];
		sc = sigma_chain_database.get_sigma_chain (p, search_powers[p]);
		for (m = sc->get_medium_list (); *m; m++) Powers[*m]++;
	}
	for (p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++) {
		if (small_powers[p] == 0) continue;
		Powers[p] = small_powers[p];
		sc = sigma_chain_database.get_sigma_chain (p, small_powers[p]);
		for (m = sc->get_medium_list (); *m; m++) Powers[*m]++;
	}
	for (it2 = medium_powers_above_one.begin(); it2 != medium_powers_above_one.end(); it2++) {
		sc = sigma_chain_database.get_sigma_chain (it2->first, it2->second);
		for (m = sc->get_medium_list (); *m; m++) Powers[*m]++;
		sc = sigma_chain_database.get_sigma_chain (it2->first, 1);
		for (m = sc->get_medium_list (); *m; m++) {
			if (Powers[*m] == it2->second) Powers.erase (*m);
			else Powers[*m] -= it2->second;
		}
	}
}





// Medium prime powers for work_on_queue, indexed by prime ID.  This replaces a std::map<ID,int> that was rebuilt on every
// call.  A bitset records which IDs have been touched (the map's keys); keys are never removed during a call.
struct medium_power_counts {
	int	count[MAX_PRIME_DATABASE_SIZE];
	uint64_t touched[(MAX_PRIME_DATABASE_SIZE+63)/64];

	int &operator[] (ID id) { touched[id >> 6] |= 1ULL << (id & 63); return count[id]; }
	bool has (ID id) { return (touched[id >> 6] >> (id & 63)) & 1; }

	// Return the largest touched ID below limit, or -1.  limit = MAX_PRIME_DATABASE_SIZE means no limit.
	int below (int limit) {
		if (limit <= 0) return (-1);
		int	i = limit - 1, w = i >> 6;
		uint64_t bits = touched[w] & (~0ULL >> (63 - (i & 63)));
		for ( ; ; ) {
			if (bits) { unsigned long r; _BitScanReverse64 (&r, bits); return ((w << 6) + (int) r); }
			if (--w < 0) return (-1);
			bits = touched[w];
		}
	}

	// Zero the touched entries, ready for the next call
	void clear () {
		for (int w = 0; w < (MAX_PRIME_DATABASE_SIZE+63)/64; w++) {
			while (touched[w]) {
				unsigned long r;
				_BitScanForward64 (&r, touched[w]);
				count[(w << 6) + r] = 0;
				touched[w] &= touched[w] - 1;
			}
		}
	}
};
static thread_local medium_power_counts medium_power_scratch;

// MediumCounts=1: work_on_queue's medium-prime counts kept between calls.  The counts are a sum over the sigma chains in use
// (search primes, small primes with a nonzero power, and medium_powers_above_one), so a call only has to apply the chains
// whose power changed since the last call, found by comparing the powers with the shadow copies the counts were built
// from.  above[] mirrors medium_powers_above_one (0 = power 0 or 1).  A medium is out of balance when its count n and power
// a disagree (n <= 1 needs a = 0, n >= 2 needs a = n); dirty holds exactly the mediums out of balance, so the repair loop
// visits only those, in the same decreasing-ID order as the full rebuild (which skips the balanced ones).  num_over counts
// the mediums with n >= 2.  The counts are rebuilt from scratch when medium_powers_above_one is reset or changed outside
// work_on_queue (invalidate_medium_counts).
struct medium_tracker {
	int16_t	count[MAX_PRIME_DATABASE_SIZE];		// The counts
	uint64_t dirty[(MAX_PRIME_DATABASE_SIZE+63)/64];
	unsigned char above[MAX_PRIME_DATABASE_SIZE];	// Power of each medium in medium_powers_above_one, else 0
	int	num_over;				// Mediums with a count of 2 or more
	int	num_dirty;				// Mediums out of balance (the dirty bits set)
	unsigned char shadow_small[MAX_SMALL_PRIMES];	// small_powers the counts reflect
	int	shadow_search[MAX_SEARCH_DEPTH+1];	// search_powers the counts reflect
	const void *owner;				// The search_state the counts belong to (valid while medium_counts_valid)

	// Set or clear m's dirty bit from its count and power
	void refresh (ID m) {
		int	n = count[m], a = above[m];
		uint64_t bit = 1ULL << (m & 63), old = dirty[m >> 6];
		dirty[m >> 6] = (n <= 1 ? a != 0 : a != n) ? old | bit : old & ~bit;
		num_dirty += (int) ((dirty[m >> 6] & bit) != 0) - (int) ((old & bit) != 0);
	}
	void add (ID m, int d) {
		int	n = count[m];
		num_over += (n + d > 1) - (n > 1);
		count[m] = (int16_t) (n + d);
		refresh (m);
	}
	void set_above (ID m, int a) { above[m] = (unsigned char) a; refresh (m); }
	// The largest dirty ID below limit, or -1
	int dirty_below (int limit) {
		if (limit <= 0) return (-1);
		int	i = limit - 1, w = i >> 6;
		uint64_t bits = dirty[w] & (~0ULL >> (63 - (i & 63)));
		for ( ; ; ) {
			if (bits) { unsigned long r; _BitScanReverse64 (&r, bits); return ((w << 6) + (int) r); }
			if (--w < 0) return (-1);
			bits = dirty[w];
		}
	}
};
static thread_local medium_tracker medium_track;

// HistogramFile: per-thread counts, added to the totals when a thread finishes a unit of work; written after each 2^k
#define HIST_POWERS 64
struct histogram_data {
	long long samples;				// Medium checks sampled (one in four, counted per leaf so threads do not matter)
	long long gen1[MAX_PRIME_DATABASE_SIZE];	// ... in which the medium prime was generated at least once
	long long gen2[MAX_PRIME_DATABASE_SIZE];	// ... at least twice
	long long held[MAX_SMALL_PRIMES][HIST_POWERS];	// ... in which the small prime had this power (the last bin: or more)
	long long tried[MAX_SMALL_PRIMES][HIST_POWERS];	// Powers wac-a-mole tried for a wac-a-mole prime (every try)
	long long net_samples[2];			// Net-power samples: at wac-a-mole's start, and every NetHistogramEvery steps
	long long nets[2][MAX_SMALL_PRIMES][128];	// ... how often each prime's net was v (bin v + 64, clamped); unused for 2 and 3
	long long wide_nets[2][2][4096];		// ... for 2 and 3, whose 12-bit fields hold much larger nets (bin v + 2048, clamped)
	void add (const histogram_data &o) {
		samples += o.samples;
		for (int k = 0; k < 2; k++) {
			net_samples[k] += o.net_samples[k];
			for (int i = 0; i < NUM_SMALL_PRIMES; i++) for (int j = 0; j < 128; j++) nets[k][i][j] += o.nets[k][i][j];
			for (int i = 0; i < 2; i++) for (int j = 0; j < 4096; j++) wide_nets[k][i][j] += o.wide_nets[k][i][j];
		}
		for (int i = 0; i < MAX_PRIME_DATABASE_SIZE; i++) gen1[i] += o.gen1[i], gen2[i] += o.gen2[i];
		for (int i = 0; i < NUM_SMALL_PRIMES; i++)
			for (int j = 0; j < HIST_POWERS; j++) held[i][j] += o.held[i][j], tried[i][j] += o.tried[i][j];
	}
};
static thread_local std::unique_ptr<histogram_data> hist_local;
static histogram_data *hist_total = NULL;
static std::mutex hist_lock;
static inline histogram_data &hist_mine () {
	if (!hist_local) hist_local.reset (new histogram_data ());
	return (*hist_local);
}
// Add this thread's counts to the totals and clear them
static void hist_commit () {
	if (!HISTOGRAM_FILE[0] || !hist_local) return;
	std::lock_guard<std::mutex> g (hist_lock);
	if (hist_total == NULL) hist_total = new histogram_data ();
	hist_total->add (*hist_local);
	memset (hist_local.get (), 0, sizeof (histogram_data));
}
// Sample every small prime's net power (kind 0: wac-a-mole's start, 1: during wac-a-mole)
static void hist_nets (int kind, small_prime_powers &net) {
	histogram_data &h = hist_mine ();
	h.net_samples[kind]++;
	for (ID p = 0; p < 2; p++) {
		int v = net.get (p) + 2048;
		h.wide_nets[kind][p][v < 0 ? 0 : v > 4095 ? 4095 : v]++;
	}
	for (ID p = 2; p < NUM_SMALL_PRIMES; p++) {
		int v = net.get (p) + 64;
		h.nets[kind][p][v < 0 ? 0 : v > 127 ? 127 : v]++;
	}
}
static inline void hist_tried (ID p, int power) {
	if (HISTOGRAM_FILE[0]) hist_mine ().tried[p][power < HIST_POWERS ? power : HIST_POWERS-1]++;
}
// Append the totals for 2^k to the file and clear them
static void hist_write (int two_power, int effective_power) {
	if (!HISTOGRAM_FILE[0]) return;
	hist_commit ();
	if (hist_total == NULL) return;
	histogram_data &h = *hist_total;
	FILE *f = fopen (HISTOGRAM_FILE, "a");
	if (f == NULL) { std::cout << "Cannot open " << HISTOGRAM_FILE << '\n'; return; }
	fprintf (f, "2^%d effective %d samples %lld net samples %lld %lld\n", two_power, effective_power, h.samples, h.net_samples[0], h.net_samples[1]);
	for (int i = 0; i < MAX_PRIME_DATABASE_SIZE; i++)
		if (h.gen1[i]) fprintf (f, "M %s %lld %lld\n", prime_database.get_prime_string ((ID) i), h.gen1[i], h.gen2[i]);
	for (int i = 0; i < NUM_SMALL_PRIMES; i++) {
		for (int kind = 0; kind < 2; kind++) {
			long long *row = kind ? h.tried[i] : h.held[i];
			int	last = -1;
			for (int j = 0; j < HIST_POWERS; j++) if (row[j]) last = j;
			if (last < 0) continue;
			fprintf (f, "%c %s", kind ? 'T' : 'H', prime_database.get_prime_string ((ID) i));
			for (int j = 0; j <= last; j++) fprintf (f, " %lld", row[j]);
			fprintf (f, "\n");
		}
	}
	// Net powers: "NS p v c c ..." (at wac-a-mole's start) and "NW p v c c ..." (during it): counts of nets v, v+1, ...
	for (int kind = 0; kind < 2; kind++) {
		for (int i = 0; i < NUM_SMALL_PRIMES; i++) {
			const long long *row = i < 2 ? h.wide_nets[kind][i] : h.nets[kind][i];
			int	bins = i < 2 ? 4096 : 128, lo = -1, hi = -1;
			for (int j = 0; j < bins; j++) if (row[j]) { if (lo < 0) lo = j; hi = j; }
			if (lo < 0) continue;
			fprintf (f, "%s %s %d", kind ? "NW" : "NS", prime_database.get_prime_string ((ID) i), lo - bins / 2);
			for (int j = lo; j <= hi; j++) fprintf (f, " %lld", row[j]);
			fprintf (f, "\n");
		}
	}
	fclose (f);
	memset (hist_total, 0, sizeof (histogram_data));
}

// ConflictStats=1 (one thread): what happens to the medium conflicts wac-a-mole creates
struct conflict_statistics {
	long long steps = 0;			// wac-a-mole steps
	long long born = 0;			// Mediums that went out of balance (seen at the start of a step)
	long long born_after_check = 0;		// ... right after a periodic medium check (its work_on_semis or an unfinished repair)
	long long whacked = 0;			// ... back in balance through whacking, before any repair
	long long repaired = 0;			// ... repaired by work_on_queue
	long long missing = 0;			// ... whose repair needed a sigma chain that is missing
	long long open_at_end = 0;		// ... still out of balance when the leaf's wac-a-mole run ended
	long long whacked_age[6] = {0}, repaired_age[6] = {0};	// Steps until then: 1, 2-5, 6-10, 11-20, 21-50, 51+
	long long trial_steps = 0;		// first-better-of steps that ran at least one trial
	long long trials = 0, trials_clean = 0;	// Trials, and those creating no new out-of-balance medium
	long long steps_any_clean = 0;		// Steps where at least one trial tried was clean
	long long accepted = 0, accepted_clean = 0;	// Steps that took a trial, and those whose trial was clean
	long long accepted_conflict_clean_tried = 0;	// Took a conflicting trial although a clean one was tried (and lost on score)
	long long new_conflicts = 0;		// Out-of-balance mediums the accepted trials created
	long long runs = 0, runs_balanced = 0;	// wac-a-mole runs, and those that balanced the middle primes
	long long runs_failed_open = 0;		// Failed runs that ended with a medium out of balance or a failed repair
	long long by_medium[MAX_PRIME_DATABASE_SIZE] = {0};	// Conflicts born per medium
	long long samples = 0;			// Steps sampled for occupancy (one in 16)
	long long gen1[MAX_PRIME_DATABASE_SIZE] = {0};	// ... in which the medium was generated at least once
	long long gen2[MAX_PRIME_DATABASE_SIZE] = {0};	// ... at least twice
};
static conflict_statistics cstats;
static std::vector<ID> cstats_pending;		// Mediums out of balance being followed
static int cstats_born_step[MAX_PRIME_DATABASE_SIZE];
static bool cstats_after_check = false;
static int cstats_step = 0;			// The current wac-a-mole step (1, 2, ...), for the ages

static int cstats_bucket (int age) { return age <= 1 ? 0 : age <= 5 ? 1 : age <= 10 ? 2 : age <= 20 ? 3 : age <= 50 ? 4 : 5; }

static void print_conflict_stats (std::ostream &out)
{
	conflict_statistics &c = cstats;
	auto pct = [] (long long a, long long b) { std::ostringstream o; o << std::fixed << std::setprecision (1) << (b ? 100.0 * a / b : 0.0) << '%'; return o.str (); };
	out << "Conflicts: " << c.born << " born in " << c.steps << " steps (" << pct (c.born_after_check, c.born) << " right after a check); whacked away "
	    << c.whacked << " (" << pct (c.whacked, c.born) << "), repaired " << c.repaired << " (" << pct (c.repaired, c.born) << ", "
	    << c.missing << " missing chain), open at leaf end " << c.open_at_end << '\n';
	out << "  age when whacked away / repaired (1, 2-5, 6-10, 11-20, 21-50, 51+ steps):";
	for (int i = 0; i < 6; i++) out << ' ' << c.whacked_age[i];
	out << " /";
	for (int i = 0; i < 6; i++) out << ' ' << c.repaired_age[i];
	out << '\n';
	out << "  trials: " << c.trials << " in " << c.trial_steps << " steps, " << pct (c.trials_clean, c.trials) << " create no conflict; a clean trial among those tried in "
	    << pct (c.steps_any_clean, c.trial_steps) << " of steps; accepted " << c.accepted << ", clean " << pct (c.accepted_clean, c.accepted)
	    << ", conflicting although a clean one was tried " << c.accepted_conflict_clean_tried << ", conflicts created " << c.new_conflicts << '\n';
	out << "  runs: " << c.runs << ", balanced " << c.runs_balanced << ", failed with a conflict open " << c.runs_failed_open
	    << " of " << c.runs - c.runs_balanced << " failed\n";
	std::vector<std::pair<long long, int>> top;
	for (int i = 0; i < MAX_PRIME_DATABASE_SIZE; i++) if (c.by_medium[i]) top.push_back ({c.by_medium[i], i});
	std::sort (top.rbegin (), top.rend ());
	out << "  most conflicted:";
	for (size_t i = 0; i < top.size () && (i < 12 || CONFLICT_STATS >= 2); i++)		// ConflictStats=2: all, with counts
		if (CONFLICT_STATS >= 2) out << ' ' << prime_database.get_prime_string ((ID) top[i].second) << ':' << top[i].first;
		else out << ' ' << prime_database.get_prime_string ((ID) top[i].second) << '(' << pct (top[i].first, c.born) << ')';
	out << '\n';
	// Occupancy: share of sampled steps each medium was generated at least once, and twice or more
	std::vector<std::pair<long long, int>> occ;
	for (int i = 0; i < MAX_PRIME_DATABASE_SIZE; i++) if (c.gen1[i]) occ.push_back ({c.gen1[i], i});
	std::sort (occ.rbegin (), occ.rend ());
	out << "  generated (% of steps, x1+ / x2+), " << occ.size () << " mediums:";
	for (size_t i = 0; i < occ.size () && i < 60; i++)
		out << ' ' << prime_database.get_prime_string ((ID) occ[i].second) << ':' << pct (occ[i].first, c.samples) << '/' << pct (c.gen2[occ[i].second], c.samples);
	out << '\n' << std::flush;
}

// The medium-prime list of each sigma chain of a small prime that is not searched, or NULL when the list is empty, in one
// compact table indexed by small_medium_base[p] + power.  work_on_queue walks the lists of every small prime on each call;
// most are empty, and finding that out through the sigma chain objects costs scattered cache misses.
static ID **small_medium_lists;
static int small_medium_base[MAX_SMALL_PRIMES];
static ID *small_medium_pool = NULL;
static void build_small_medium_table ()
{
	int	p, pow, len, total = 0;
	free (small_medium_lists);
	free (small_medium_pool);
	for (p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++) {
		small_medium_base[p] = total;
		total += prime_database.get_sigma_chain_count (p) + 1 + 16;	// The row's length (set_sigma_chain pads it by 16)
	}
	small_medium_lists = (ID **) calloc (total, sizeof (ID *));
	// Copy the lists into one block, in order, so the ones in use sit close together in the cache
	size_t	pool_size = 0;
	for (p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++) {
		if (sigma_chain_rows[p] == NULL) continue;
		len = prime_database.get_sigma_chain_count (p) + 1 + 16;
		for (pow = 0; pow < len; pow++) {
			sigma_chain *sc = sigma_chain_rows[p][pow];
			if (sc == NULL || !*sc->get_medium_list ()) continue;
			ID *m = sc->get_medium_list ();
			while (*m) m++;
			pool_size += m - sc->get_medium_list () + 1;
		}
	}
	ID *pool = small_medium_pool = (ID *) malloc ((pool_size + 1) * sizeof (ID));
	for (p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++) {
		if (sigma_chain_rows[p] == NULL) continue;
		len = prime_database.get_sigma_chain_count (p) + 1 + 16;
		for (pow = 0; pow < len; pow++) {
			sigma_chain *sc = sigma_chain_rows[p][pow];
			if (sc == NULL || !*sc->get_medium_list ()) continue;
			small_medium_lists[small_medium_base[p] + pow] = pool;
			for (ID *m = sc->get_medium_list (); *m; m++) *pool++ = *m;
			*pool++ = 0;
		}
	}
}
static inline ID *small_medium_list (ID p, int pow) { return (small_medium_lists[small_medium_base[p] + pow]); }

// Bit i of mask[i/64] is set when powers[i] is not zero (i < NUM_SMALL_PRIMES).  powers must have MAX_SMALL_PRIMES bytes.
#define NONZERO_WORDS	((MAX_SMALL_PRIMES + 63) / 64)
static inline void nonzero_powers_mask (const unsigned char *powers, uint64_t mask[NONZERO_WORDS])
{
	for (int w = 0; w < NONZERO_WORDS; w++) mask[w] = 0;
	for (int k = 0; 32 * k < NUM_SMALL_PRIMES; k++)
		mask[k / 2] |= (uint64_t) (uint32_t) ~_mm256_movemask_epi8 (_mm256_cmpeq_epi8 (_mm256_loadu_si256 ((const __m256i *) (powers + 32*k)), _mm256_setzero_si256 ())) << (32 * (k & 1));
	if (NUM_SMALL_PRIMES % 64) mask[NUM_SMALL_PRIMES / 64] &= (1ULL << (NUM_SMALL_PRIMES % 64)) - 1;
}

// Work on the resolving any conflicts in the medium powers.  Ideally all medium powers are zero or one, but sometimes a conflict occurs
// and we must resort to higher powers.  It is important that NUM_SMALL_PRIMES is large enough so that conflicts are not too common.
void search_state::work_on_queue (
	bool	count_in_stats,				// True if this call should be included in the stats
	unsigned char *contributing_small_primes)	// Optional returned bit array of small primes that resulted in medium_powers_above_one
{
	unsigned long long start = PRUNE_STATS ? __rdtsc () : 0;
	if (count_in_stats) ctx->stats.woq_calls++;
	if (MEDIUM_COUNTS) work_on_queue_tracked (contributing_small_primes, count_in_stats);
	else work_on_queue_full (contributing_small_primes, count_in_stats);
	if (PRUNE_STATS) ctx->stats.woq_ticks += __rdtsc () - start;
}

// work_on_queue rebuilding the medium counts from scratch on every call (MediumCounts=0)
void search_state::work_on_queue_full (
	unsigned char *contributing_small_primes,
	bool	count_in_stats)
{
	ID	p, *m, failed_chain;
	sigma_chain *sc;
	medium_power_counts &medium_powers = medium_power_scratch;
	std::map<ID,char>::iterator it2;
	int	i, done, base, pid;


// Add up all the medium powers in the added sigma chains

	for (p = 0; p <= SEARCH_DEPTH; p++) {
		if (search_powers[p] == 0) continue;
		sc = sigma_chain_database.get_sigma_chain (p, search_powers[p]);
		for (m = sc->get_medium_list (); *m; m++) medium_powers[*m]++;
	}
	// The small primes whose sigma chain has medium primes, in increasing order (kept for contributing_small_primes)
	ID	with_mediums[MAX_SMALL_PRIMES];
	int	num_with_mediums = 0;
	{
		uint64_t nonzero[NONZERO_WORDS];
		nonzero_powers_mask (small_powers, nonzero);
		nonzero[0] &= ~0ULL << (SEARCH_DEPTH+1);
		for (int w = 0; w < NONZERO_WORDS; w++) {
			for (uint64_t bits = nonzero[w]; bits; bits &= bits - 1) {
				p = (ID) (w * 64 + _tzcnt_u64 (bits));
				if ((m = small_medium_list (p, small_powers[p])) == NULL) continue;
				with_mediums[num_with_mediums++] = p;
				for ( ; *m; m++) medium_powers[*m]++;
			}
		}
	}
	for (it2 = medium_powers_above_one.begin(); it2 != medium_powers_above_one.end(); it2++) {
		sc = sigma_chain_database.get_sigma_chain (it2->first, it2->second);
		for (m = sc->get_medium_list (); *m; m++) medium_powers[*m]++;
		sc = sigma_chain_database.get_sigma_chain (it2->first, 1);
		for (m = sc->get_medium_list (); *m; m++) medium_powers[*m] -= it2->second;
		// Make sure this medium is in the medium_powers map so that the loop below will check that this medium is in a balanced state
		if (!medium_powers.has (it2->first)) medium_powers[it2->first] = 0;
	}

// Correct medium powers as necessary

	failed_chain = 0;
	for (i = 0; i < BIG_SETTLE_COUNT; i++) {
		done = TRUE;		// Assume we will not find any conflicts
		// Visit the medium primes in decreasing ID order the way the original std::map reverse iterator did: base is the
		// key after the current one, so a key inserted between the current and the previous key is visited next.
		for (base = MAX_PRIME_DATABASE_SIZE; (pid = medium_powers.below (base)) >= 0; base = medium_powers.below (base)) {
			int	old_power, new_power;

			// Bypass prime where we could not get a sigma chain in hopes the medium power eventually changes
			p = (ID) pid;
			if (p == failed_chain) continue;

			// Check if we need to undo a previously added high-power sigma chain
			new_power = medium_powers.count[p];
			if (new_power <= 1) {
				std::map<ID,char>::iterator it2;
				if ((it2 = medium_powers_above_one.find (p)) == medium_powers_above_one.end()) continue;
				old_power = it2->second;
				if (old_power == new_power) continue;
			}

			// Check if we need to add a new high-power sigma chain
			else {
				old_power = medium_powers_above_one[p];
				if (old_power == new_power) continue;
			}

			// We'll need to rescan the medium powers from scratch since we're about to add and subtract medium powers
			done = FALSE;
			woq_changes++;
			if (count_in_stats) { ctx->stats.woq_did_work++; count_in_stats = 0; }
//std::cout << prime_database.get_prime_string (p) << " from " << old_power << " to " << new_power << '\n';

			// Subtract the old high-power sigma chain
			if (old_power > 1) {
				sc = sigma_chain_database.get_sigma_chain (p, old_power);
				net_powers[SEARCH_DEPTH].sub (sc->get_small_powers ());
				if (wide_live) wide_net[SEARCH_DEPTH].sub (sc->get_wide ());
				for (m = sc->get_medium_list (); *m; m++) {
					medium_powers[*m]--;
					if (*m == failed_chain) failed_chain = 0;
				}
				sc = sigma_chain_database.get_sigma_chain (p, 1);
				for (m = sc->get_medium_list (); *m; m++) {
					medium_powers[*m] += old_power;
					if (*m == failed_chain) failed_chain = 0;
				}
				medium_powers_above_one.erase (p);
			}

			// Add the new high-power sigma chain
			if (new_power > 1) {
				sc = sigma_chain_database.carefully_get_sigma_chain (p, new_power);
				if (sc == NULL) {
					failed_chain = p;
					medium_powers_above_one.erase (p);
				} else {
					net_powers[SEARCH_DEPTH].add (sc->get_small_powers ());
					if (wide_live) wide_net[SEARCH_DEPTH].add (sc->get_wide ());
					for (m = sc->get_medium_list (); *m; m++) {
						medium_powers[*m]++;
						if (*m == failed_chain) failed_chain = 0;
					}
					sc = sigma_chain_database.get_sigma_chain (p, 1);
					for (m = sc->get_medium_list (); *m; m++) {
						medium_powers[*m] -= new_power;
						if (*m == failed_chain) failed_chain = 0;
					}
					medium_powers_above_one[p] = new_power;
				}
			}
//			break;
		}
		if (done) break;
	}

// Generate the returned bit array of all the small primes that contributed to the medium_powers_above_one

	if (contributing_small_primes != NULL) {
		memset (contributing_small_primes, 0, divide_rounding_up (NUM_SMALL_PRIMES, 8));
		for (p = 0; p <= SEARCH_DEPTH; p++) {
			if (search_powers[p] == 0) continue;
			sc = sigma_chain_database.get_sigma_chain (p, search_powers[p]);
			for (m = sc->get_medium_list (); *m; m++) if (medium_powers[*m] > 1) { bitset (contributing_small_primes, p); break; }
		}
		// (count, not operator[]: every one of these medium primes was counted above, so it is already touched)
		for (i = 0; i < num_with_mediums; i++) {
			p = with_mediums[i];
			for (m = small_medium_list (p, small_powers[p]); *m; m++) if (medium_powers.count[*m] > 1) { bitset (contributing_small_primes, p); break; }
		}
	}

// Return success if there were no failed chains and we finished before the settle_count expired

	conflicted = failed_chain || !done;
	medium_powers.clear ();
}

// Bring the medium counts up to date for the small prime powers in powers (small_powers, or a trial of them): rebuild them,
// or apply the sigma chains whose power changed since the counts were last brought up to date
void search_state::medium_sync (
	const unsigned char *powers)
{
	medium_tracker &T = medium_track;
	ID	p, *m;
	sigma_chain *sc;

	if (!medium_counts_valid || T.owner != this) {
		memset (T.count, 0, sizeof (T.count));
		memset (T.dirty, 0, sizeof (T.dirty));
		memset (T.above, 0, sizeof (T.above));
		T.num_over = 0;
		T.num_dirty = 0;
		for (std::map<ID,char>::iterator it2 = medium_powers_above_one.begin(); it2 != medium_powers_above_one.end(); it2++)
			T.set_above (it2->first, it2->second);
		for (p = 0; p <= SEARCH_DEPTH; p++) {
			T.shadow_search[p] = search_powers[p];
			if (search_powers[p] == 0) continue;
			sc = sigma_chain_database.get_sigma_chain (p, search_powers[p]);
			for (m = sc->get_medium_list (); *m; m++) T.add (*m, 1);
		}
		for (p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++) {
			T.shadow_small[p] = powers[p];
			if (powers[p] == 0 || (m = small_medium_list (p, powers[p])) == NULL) continue;
			for ( ; *m; m++) T.add (*m, 1);
		}
		for (std::map<ID,char>::iterator it2 = medium_powers_above_one.begin(); it2 != medium_powers_above_one.end(); it2++) {
			sc = sigma_chain_database.get_sigma_chain (it2->first, it2->second);
			for (m = sc->get_medium_list (); *m; m++) T.add (*m, 1);
			sc = sigma_chain_database.get_sigma_chain (it2->first, 1);
			for (m = sc->get_medium_list (); *m; m++) T.add (*m, -it2->second);
		}
		T.owner = this;
		medium_counts_valid = true;
	} else {
		for (p = 0; p <= SEARCH_DEPTH; p++) {
			if (search_powers[p] == T.shadow_search[p]) continue;
			if (T.shadow_search[p]) {
				sc = sigma_chain_database.get_sigma_chain (p, T.shadow_search[p]);
				for (m = sc->get_medium_list (); *m; m++) T.add (*m, -1);
			}
			if (search_powers[p]) {
				sc = sigma_chain_database.get_sigma_chain (p, search_powers[p]);
				for (m = sc->get_medium_list (); *m; m++) T.add (*m, 1);
			}
			T.shadow_search[p] = search_powers[p];
		}
		// Find the small primes whose power changed, 32 at a time
		for (int k = 0; k < NUM_SMALL_PRIMES; k += 32) {
			uint32_t changed;
			if (k + 32 <= NUM_SMALL_PRIMES)
				changed = ~(uint32_t) _mm256_movemask_epi8 (_mm256_cmpeq_epi8 (_mm256_loadu_si256 ((const __m256i *) (powers + k)),
										 _mm256_loadu_si256 ((const __m256i *) (T.shadow_small + k))));
			else {
				changed = 0;
				for (int j = k; j < NUM_SMALL_PRIMES; j++) changed |= (uint32_t) (powers[j] != T.shadow_small[j]) << (j - k);
			}
			if (k == 0) changed &= ~0U << (SEARCH_DEPTH+1);
			for ( ; changed; changed &= changed - 1) {
				p = (ID) (k + _tzcnt_u32 (changed));
				if (T.shadow_small[p] && (m = small_medium_list (p, T.shadow_small[p])) != NULL)
					for ( ; *m; m++) T.add (*m, -1);
				if (powers[p] && (m = small_medium_list (p, powers[p])) != NULL)
					for ( ; *m; m++) T.add (*m, 1);
				T.shadow_small[p] = powers[p];
			}
		}
	}
}

// The number of medium primes out of balance with the small prime powers in powers (ConflictWeight)
int search_state::medium_conflicts (
	const unsigned char *powers)
{
	medium_sync (powers);
	return (medium_track.num_dirty);
}

// ConflictStats: at the start of a wac-a-mole step, note the mediums that went out of balance and those back in balance
void search_state::conflict_stats_step (
	int	step)
{
	medium_tracker &T = medium_track;
	medium_sync (small_powers);
	cstats.steps++;
	// Pending mediums back in balance without a repair were whacked away
	for (size_t i = 0; i < cstats_pending.size (); ) {
		ID	m = cstats_pending[i];
		if ((T.dirty[m >> 6] >> (m & 63)) & 1) { i++; continue; }
		cstats.whacked++;
		cstats.whacked_age[cstats_bucket (step - cstats_born_step[m])]++;
		cstats_born_step[m] = 0;
		cstats_pending[i] = cstats_pending.back (); cstats_pending.pop_back ();
	}
	// New ones
	for (int w = 0; w < (MAX_PRIME_DATABASE_SIZE+63)/64; w++) {
		for (uint64_t bits = T.dirty[w]; bits; bits &= bits - 1) {
			ID	m = (ID) (w * 64 + _tzcnt_u64 (bits));
			if (cstats_born_step[m]) continue;
			cstats_born_step[m] = step;
			cstats_pending.push_back (m);
			cstats.born++;
			cstats.born_after_check += cstats_after_check;
			cstats.by_medium[m]++;
		}
	}
	cstats_after_check = false;
	if ((step & 15) == 0) {
		cstats.samples++;
		for (int i = NUM_SMALL_PRIMES; i < MAX_PRIME_DATABASE_SIZE; i++) {
			int	n = T.count[i];
			cstats.gen1[i] += n >= 1;
			cstats.gen2[i] += n >= 2;
		}
	}
}

// work_on_queue with the medium counts kept between calls (MediumCounts=1).  Makes the same changes as work_on_queue.
void search_state::work_on_queue_tracked (
	unsigned char *contributing_small_primes,
	bool	count_in_stats)
{
	medium_tracker &T = medium_track;
	ID	p, *m, failed_chain;
	sigma_chain *sc;
	int	i, done, pid;

	medium_sync (small_powers);
	cstats_after_check = true;
	if (HISTOGRAM_FILE[0] && count_in_stats && (++hist_checks & 3) == 0) {
		histogram_data &h = hist_mine ();
		h.samples++;
		// The mediums generated at least once, 16 counts at a time
		int	i = NUM_SMALL_PRIMES & ~15;
		for ( ; i + 16 <= MAX_PRIME_DATABASE_SIZE; i += 16) {
			uint32_t mask = (uint32_t) _mm256_movemask_epi8 (_mm256_cmpgt_epi16 (_mm256_loadu_si256 ((const __m256i *) (T.count + i)), _mm256_setzero_si256 ()));
			for ( ; mask; mask &= mask - 1) {
				int	j = i + (int) (_tzcnt_u32 (mask) >> 1);
				mask &= mask - 1;		// (two mask bits per 16-bit count)
				if (j < NUM_SMALL_PRIMES) continue;
				h.gen1[j]++;
				h.gen2[j] += T.count[j] > 1;
			}
		}
		for ( ; i < MAX_PRIME_DATABASE_SIZE; i++)
			if (T.count[i] > 0 && i >= NUM_SMALL_PRIMES) { h.gen1[i]++; h.gen2[i] += T.count[i] > 1; }
		for (i = SEARCH_DEPTH+1; i < NUM_SMALL_PRIMES; i++) h.held[i][small_powers[i] < HIST_POWERS ? small_powers[i] : HIST_POWERS-1]++;
	}

	if (MEDIUM_COUNTS_CHECK) {	// Compare with a full rebuild
		medium_power_counts &fresh = medium_power_scratch;
		for (p = 0; p <= SEARCH_DEPTH; p++) {
			if (search_powers[p] == 0) continue;
			sc = sigma_chain_database.get_sigma_chain (p, search_powers[p]);
			for (m = sc->get_medium_list (); *m; m++) fresh[*m]++;
		}
		for (p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++) {
			if (small_powers[p] == 0 || (m = small_medium_list (p, small_powers[p])) == NULL) continue;
			for ( ; *m; m++) fresh[*m]++;
		}
		for (std::map<ID,char>::iterator it2 = medium_powers_above_one.begin(); it2 != medium_powers_above_one.end(); it2++) {
			sc = sigma_chain_database.get_sigma_chain (it2->first, it2->second);
			for (m = sc->get_medium_list (); *m; m++) fresh[*m]++;
			sc = sigma_chain_database.get_sigma_chain (it2->first, 1);
			for (m = sc->get_medium_list (); *m; m++) fresh[*m] -= it2->second;
		}
		for (i = 0; i < MAX_PRIME_DATABASE_SIZE; i++) {
			if (fresh.count[i] != T.count[i]) {
				std::cout << "MediumCountsCheck: count of " << prime_database.get_prime_string ((ID) i) << " is " << T.count[i]
					  << ", a full rebuild gives " << fresh.count[i] << '\n' << std::flush;
				exit (1);
			}
		}
		// above[] must mirror medium_powers_above_one, dirty must be the mediums out of balance, num_over the counts >= 2
		int	over = 0;
		for (i = 0; i < MAX_PRIME_DATABASE_SIZE; i++) {
			std::map<ID,char>::iterator it2 = medium_powers_above_one.find ((ID) i);
			int	power = it2 == medium_powers_above_one.end() ? 0 : it2->second;
			int	n = T.count[i];
			bool	out = n <= 1 ? (power != 0) : (power != n);
			over += n > 1;
			if (power != T.above[i] || out != (((T.dirty[i >> 6] >> (i & 63)) & 1) != 0)) {
				std::cout << "MediumCountsCheck: " << prime_database.get_prime_string ((ID) i) << " has power " << power << " (tracked "
					  << (int) T.above[i] << "), count " << n << ", dirty " << ((T.dirty[i >> 6] >> (i & 63)) & 1) << '\n' << std::flush;
				exit (1);
			}
		}
		int	ndirty = 0;
		for (i = 0; i < (MAX_PRIME_DATABASE_SIZE+63)/64; i++) ndirty += (int) __popcnt64 (T.dirty[i]);
		if (ndirty != T.num_dirty) { std::cout << "MediumCountsCheck: " << ndirty << " dirty, tracked " << T.num_dirty << '\n' << std::flush; exit (1); }
		if (over != T.num_over) { std::cout << "MediumCountsCheck: " << over << " counts over 1, tracked " << T.num_over << '\n' << std::flush; exit (1); }
		fresh.clear ();
	}

// Correct medium powers as necessary.  The same steps as work_on_queue, visiting only the mediums out of balance.

	failed_chain = 0;
	for (i = 0; i < BIG_SETTLE_COUNT; i++) {
		done = TRUE;		// Assume we will not find any conflicts
		for (int base = MAX_PRIME_DATABASE_SIZE; (pid = T.dirty_below (base)) >= 0; base = pid) {
			int	old_power, new_power;

			// Bypass prime where we could not get a sigma chain in hopes the medium power eventually changes
			p = (ID) pid;
			if (p == failed_chain) continue;

			// p is out of balance: undo its high-power sigma chain (count 0 or 1), or change it to the count
			new_power = T.count[p];
			old_power = T.above[p];
			if (CONFLICT_STATS && cstats_born_step[p]) {
				cstats.repaired++;
				cstats.repaired_age[cstats_bucket (cstats_step - cstats_born_step[p])]++;
				if (new_power > 1 && prime_database.carefully_get_sigma_chain (p, new_power) == NULL) cstats.missing++;
				cstats_born_step[p] = 0;
				for (size_t j = 0; j < cstats_pending.size (); j++)
					if (cstats_pending[j] == p) { cstats_pending[j] = cstats_pending.back (); cstats_pending.pop_back (); break; }
			}

			// We'll need to rescan since we're about to add and subtract medium powers
			done = FALSE;
			woq_changes++;
			if (count_in_stats) { ctx->stats.woq_did_work++; count_in_stats = 0; }

			// Subtract the old high-power sigma chain
			if (old_power > 1) {
				sc = sigma_chain_database.get_sigma_chain (p, old_power);
				net_powers[SEARCH_DEPTH].sub (sc->get_small_powers ());
				if (wide_live) wide_net[SEARCH_DEPTH].sub (sc->get_wide ());
				for (m = sc->get_medium_list (); *m; m++) {
					T.add (*m, -1);
					if (*m == failed_chain) failed_chain = 0;
				}
				sc = sigma_chain_database.get_sigma_chain (p, 1);
				for (m = sc->get_medium_list (); *m; m++) {
					T.add (*m, old_power);
					if (*m == failed_chain) failed_chain = 0;
				}
				medium_powers_above_one.erase (p);
				T.set_above (p, 0);
			}

			// Add the new high-power sigma chain
			if (new_power > 1) {
				sc = sigma_chain_database.carefully_get_sigma_chain (p, new_power);
				if (sc == NULL) {
					failed_chain = p;
					medium_powers_above_one.erase (p);
					T.set_above (p, 0);
				} else {
					net_powers[SEARCH_DEPTH].add (sc->get_small_powers ());
					if (wide_live) wide_net[SEARCH_DEPTH].add (sc->get_wide ());
					for (m = sc->get_medium_list (); *m; m++) {
						T.add (*m, 1);
						if (*m == failed_chain) failed_chain = 0;
					}
					sc = sigma_chain_database.get_sigma_chain (p, 1);
					for (m = sc->get_medium_list (); *m; m++) {
						T.add (*m, -new_power);
						if (*m == failed_chain) failed_chain = 0;
					}
					medium_powers_above_one[p] = new_power;
					T.set_above (p, new_power);
				}
			}
		}
		if (done) break;
	}

// Generate the returned bit array of all the small primes that contributed to the medium_powers_above_one

	if (contributing_small_primes != NULL) memset (contributing_small_primes, 0, divide_rounding_up (NUM_SMALL_PRIMES, 8));
	if (contributing_small_primes != NULL && T.num_over) {		// (with no medium generated twice, none contributed)
		for (p = 0; p <= SEARCH_DEPTH; p++) {
			if (search_powers[p] == 0) continue;
			sc = sigma_chain_database.get_sigma_chain (p, search_powers[p]);
			for (m = sc->get_medium_list (); *m; m++) if (T.count[*m] > 1) { bitset (contributing_small_primes, p); break; }
		}
		uint64_t nonzero[NONZERO_WORDS];
		nonzero_powers_mask (small_powers, nonzero);
		nonzero[0] &= ~0ULL << (SEARCH_DEPTH+1);
		for (int w = 0; w < NONZERO_WORDS; w++) {
			for (uint64_t bits = nonzero[w]; bits; bits &= bits - 1) {
				p = (ID) (w * 64 + _tzcnt_u64 (bits));
				if ((m = small_medium_list (p, small_powers[p])) == NULL) continue;
				for ( ; *m; m++) if (T.count[*m] > 1) { bitset (contributing_small_primes, p); break; }
			}
		}
	}

	conflicted = failed_chain || !done;
}

int search_state::isNewMPFN ()
{
	int	i, j;

	for (i = 0; i < NUM_KNOWN_MPFNS; i++) {
		for (j = 0; ; j++) {
			if (j == 20) return (FALSE);
			if (j <= SEARCH_DEPTH && search_powers[j] != KNOWN_MPFNS[i][j]) break;
			if (j > SEARCH_DEPTH && small_powers[j] != KNOWN_MPFNS[i][j]) break;
		}
	}
	return (TRUE);
}

// The exact net power of small prime q: its power in all the chains in use (the wide copies cannot overflow).  semi_powers
// holds the semi-small powers (small_powers, or a trial's copy, whose moved wac-a-mole prime is trial_moved).
int search_state::exact_net (ID q, const unsigned char *semi_powers)
{
	int v = sigma_chain_database.get_sigma_chain (0, search_powers[0])->get_wide ()->get (q);
	for (ID r = 1; r <= SEARCH_DEPTH; r++)
		if (search_powers[r]) v += sigma_chain_database.get_sigma_chain (r, search_powers[r])->get_wide ()->get (q);
	for (ID r = SEARCH_DEPTH + 1; r < NUM_SMALL_PRIMES; r++) {
		int e = r >= WAC_A_MOLE_LIMIT ? semi_powers[r] : semi_powers != small_powers && r == trial_moved ? trial_moved_power : small_powers[r];
		if (e) v += sigma_chain_database.get_sigma_chain (r, e)->get_wide ()->get (q);
	}
	for (auto it = medium_powers_above_one.begin (); it != medium_powers_above_one.end (); it++)
		v += sigma_chain_database.get_sigma_chain (it->first, it->second)->get_wide ()->get (q);
	return (v);
}

// Are the small-prime nets really those of an MPFN?  isMPFN reads the packed fields, and a field that silently overflowed
// (a compact layout's narrow semis) can make an unbalanced state look balanced.  Add up the exact (unpacked) chains of
// every power in use and check them: everything zero except IDs 0..6, which may be positive.
bool search_state::nets_are_exact_mpfn ()
{
	wide_powers w;
	w.clear ();
	sigma_chain *sc = sigma_chain_database.get_sigma_chain (0, search_powers[0]);
	w.add (sc->get_wide ());
	for (ID p = 1; p <= SEARCH_DEPTH; p++)
		if (search_powers[p]) w.add (sigma_chain_database.get_sigma_chain (p, search_powers[p])->get_wide ());
	for (ID p = SEARCH_DEPTH + 1; p < NUM_SMALL_PRIMES; p++)
		if (small_powers[p]) w.add (sigma_chain_database.get_sigma_chain (p, small_powers[p])->get_wide ());
	for (auto it = medium_powers_above_one.begin (); it != medium_powers_above_one.end (); it++)
		w.add (sigma_chain_database.get_sigma_chain (it->first, it->second)->get_wide ());
	for (ID p = 0; p < NUM_SMALL_PRIMES; p++) {
		int v = w.get (p);
		if (p <= 6 ? v < 0 : v != 0) return (false);
	}
	return (true);
}

// Print out a newly found MPFN (after checking it exactly).  Returns false, and prints nothing, for a false one.
bool search_state::winner ()
{
	if (!nets_are_exact_mpfn ()) {
		ctx->stats.false_winners++;
		return (false);
	}
	*ctx->out << "\n\n";
	if (SEARCHING && isNewMPFN ()) *ctx->out << "Possible new ";   // (only when searching: -v and -r list known MPFNs; an empty mpfn.srt makes every find possibly new)
	*ctx->out << "MPFN:\n";
	*ctx->out << net_powers[SEARCH_DEPTH].multiplier();
	if (SEARCHING) {
		struct tm loc;
		time_t long_time;
		char	buf[20];
		time (&long_time);
#ifdef _WIN32
		localtime_s (&loc, &long_time);
#else
		localtime_r (&long_time, &loc);
#endif
		sprintf (buf, "|%d-%02d-%02d|", loc.tm_year+1900, loc.tm_mon+1, loc.tm_mday);
		*ctx->out << buf << DISCOVERER;
		if (strcmp (DISCOVERER, "Woltman") != 0) *ctx->out << "&Woltman";
	}
	*ctx->out << '|' << *this << "\n\n" << std::flush;
	ctx->stats.winners++;
	return (true);
}

int small_prime_powers::multiplier ()
{
	int	mul = 1;
	if (get2() == 1) mul *= 2;
	if (get2() == 2) mul *= 4;
	if (get2() == 3) mul *= 8;
	if (get3() == 1) mul *= 3;
	if (get3() == 2) mul *= 9;
	if (get(2) == 1) mul *= 5;
	if (get(3) == 1) mul *= 7;
	if (get(4) == 1) mul *= 11;
	if (get(5) == 1) mul *= 13;
	return (mul);
}


// Apply a substitution
void search_state::apply_subst (
	struct subst *sub,
	int	direction,
	int	print)
{
	invalidate_medium_counts ();		// medium_powers_above_one may change below
	for (int j = 0; (unsigned char) j < sub->num_powers; j++) {
		int i = sub->x[j].prime;

		if (print)
			*ctx->out << "Replacing " << prime_database.get_prime_string (i) << '^' << (int) sub->x[j].powers[direction]
				  << " with " << prime_database.get_prime_string (i) << '^' << (int) sub->x[j].powers[!direction] << '\n';

		if (i < NUM_SMALL_PRIMES) {
			if (small_powers[i]) {
				sigma_chain *sc = sigma_chain_database.get_sigma_chain (i, small_powers[i]);
				net_powers[SEARCH_DEPTH].sub (sc->get_small_powers ());
				small_powers[i] = 0;
			}
			if (sub->x[j].powers[!direction]) {
				sigma_chain *sc = sigma_chain_database.get_sigma_chain (i, sub->x[j].powers[!direction]);
				net_powers[SEARCH_DEPTH].add (sc->get_small_powers ());
				small_powers[i] = (char) sc->get_power ();
			}
		}

		if (i >= NUM_SMALL_PRIMES) {
			if (sub->x[j].powers[direction] > 1) {
				sigma_chain *sc = sigma_chain_database.get_sigma_chain (i, medium_powers_above_one[i]);
				net_powers[SEARCH_DEPTH].sub (sc->get_small_powers ());
				medium_powers_above_one.erase(i);
			}
			if (sub->x[j].powers[!direction] > 1) {
				sigma_chain *sc = sigma_chain_database.get_sigma_chain (i, sub->x[j].powers[!direction]);
				net_powers[SEARCH_DEPTH].add (sc->get_small_powers ());
				medium_powers_above_one[i] = (char) sc->get_power ();
			}
		}
	}
}

void inline search_state::find_subst (
	int p2,
	int p3,
	int p5,
	int p7,
	int p11,
	int p13)
{
	struct subst *sub;
	int	j, direction;

	for (direction = 0; direction < 2; direction++, p2 = -p2, p3 = -p3, p5 = -p5, p7 = -p7, p11 = -p11, p13 = -p13) {
	    for (sub = subst_hash[SHASH (p2, p3, p5, p7, p11, p13)]; sub; sub = sub->next) {

		// Validate the SEARCH_DEPTH powers
		if ((char) p2 != sub->differences[0] ||
		    (char) p3 != sub->differences[1] ||
		    (char) p5 != sub->differences[2] ||
		    (SEARCH_DEPTH > 2 && (char) p7 != sub->differences[3]) ||
		    (SEARCH_DEPTH > 3 && (char) p11 != sub->differences[4]) ||
		    (SEARCH_DEPTH > 4 && (char) p13 != sub->differences[5]))
			continue;

		if (direction == 0) {
			if ((SEARCH_DEPTH > 5 && (char) net_powers[SEARCH_DEPTH].get(6) != -sub->differences[6]) ||
			    (SEARCH_DEPTH > 6 && (char) net_powers[SEARCH_DEPTH].get(7) != -sub->differences[7]) ||
			    (SEARCH_DEPTH > 7 && (char) net_powers[SEARCH_DEPTH].get(8) != -sub->differences[8]) ||
			    (SEARCH_DEPTH > 8 && (char) net_powers[SEARCH_DEPTH].get(9) != -sub->differences[9]) ||
			    (SEARCH_DEPTH > 9 && (char) net_powers[SEARCH_DEPTH].get(10) != -sub->differences[10]) ||
			    (SEARCH_DEPTH > 10 && (char) net_powers[SEARCH_DEPTH].get(11) != -sub->differences[11]) ||
			    (SEARCH_DEPTH > 11 && (char) net_powers[SEARCH_DEPTH].get(12) != -sub->differences[12]) ||
			    (SEARCH_DEPTH > 12 && (char) net_powers[SEARCH_DEPTH].get(13) != -sub->differences[13]))
				continue;
  		} else {
			if ((SEARCH_DEPTH > 5 && (char) net_powers[SEARCH_DEPTH].get(6) != sub->differences[6]) ||
			    (SEARCH_DEPTH > 6 && (char) net_powers[SEARCH_DEPTH].get(7) != sub->differences[7]) ||
			    (SEARCH_DEPTH > 7 && (char) net_powers[SEARCH_DEPTH].get(8) != sub->differences[8]) ||
			    (SEARCH_DEPTH > 8 && (char) net_powers[SEARCH_DEPTH].get(9) != sub->differences[9]) ||
			    (SEARCH_DEPTH > 9 && (char) net_powers[SEARCH_DEPTH].get(10) != sub->differences[10]) ||
			    (SEARCH_DEPTH > 10 && (char) net_powers[SEARCH_DEPTH].get(11) != sub->differences[11]) ||
			    (SEARCH_DEPTH > 11 && (char) net_powers[SEARCH_DEPTH].get(12) != sub->differences[12]) ||
			    (SEARCH_DEPTH > 12 && (char) net_powers[SEARCH_DEPTH].get(13) != sub->differences[13]))
				continue;
		}

		// Also validate the medium powers
		std::map<ID,int> Powers;
		make_powers_map (Powers);
		for (j = 0; ; j++) {
			if ((unsigned char) j == sub->num_powers) {
				*ctx->out << "Pre-substitution\n" << *this << '\n';
				apply_subst (sub, direction, 1);
				if (net_powers[SEARCH_DEPTH].isMPFN () && winner ())
					ctx->stats.subst_winners++;
				apply_subst (sub, !direction, 0);
				break;
			}
			int p = sub->x[j].prime;
			if (p < NUM_SMALL_PRIMES && small_powers[p] != sub->x[j].powers[direction]) break;
			if (p >= NUM_SMALL_PRIMES && Powers[p] != sub->x[j].powers[direction]) break;
		}
	    }
	}
}


// Work on the semi-small primes
int search_state::work_on_semis (
	unsigned char *trial_small_powers,
	small_prime_powers *trial_net_powers,
	unsigned char *locked_list)
{
	int	i, blk, j, changed = 0;
	unsigned long long start = PRUNE_STATS ? __rdtsc () : 0;

// Loop from bigger to smaller semi-small primes fixing sigma chains if out-of-balance
// To prevent infinite loops, work on semi-small primes a limited number of times

	for (i = 0; i < SEMI_SETTLE_COUNT; i++) {
	    changed = 0;
	    blk = trial_net_powers->first_semi_block_needing_work();
	    if (blk == 0) break;
	    for ( ; blk; blk = trial_net_powers->next_semi_block_needing_work (blk)) {
		for (j = 0; j < NUM_SEMIS_PER_BLOCK; j++) {
			ID	p;    
			int	old_power, new_power;
			sigma_chain *sc;

			p = trial_net_powers->random_semi_in_block_needing_work (blk, ctx->rs);
			if (locked_list != NULL && bittst (locked_list, p)) {
				j += 4;	// Hack! Find a better solution! don't dwell too long on a blk containing out-of-whack locked semi
				continue;
			}
			old_power = trial_small_powers[p];
			new_power = old_power + checked_net (p, trial_net_powers->get (blk, p), trial_small_powers);
			net_stat (2, p, trial_net_powers->get (blk, p));
			// (A fix whose new chain is missing keeps the old power, below: nothing to check)
			if (OVERFLOW_CHECK && (new_power <= 0 || prime_database.carefully_get_sigma_chain (p, new_power) != NULL) &&
			    !chain_swap_fits (*trial_net_powers, old_power ? sigma_chain_database.get_sigma_chain (p, old_power) : NULL,
					      new_power > 0 ? prime_database.carefully_get_sigma_chain (p, new_power) : NULL))
				diag_note (DIAG_SEMI, overflow_prime, overflow_value);
			if (old_power) {
				sc = sigma_chain_database.get_sigma_chain (p, old_power);
				trial_net_powers->sub (sc->get_small_powers ());
			}
			if (new_power > 0) {
				// Quiet: a missing chain keeps the old power
				sc = prime_database.carefully_get_sigma_chain (p, new_power);
				if (sc == NULL) {
					// A wrap can in theory skip the field's limit (a net changed by 2 or more in one step), so check
					// the exact net before reporting the chain as wanted.  A wrapped request takes the exact power
					// when that chain exists.
					int x = old_power + exact_net (p, trial_small_powers);
					if (x == new_power) note_missing_chain (p, new_power);
					else ctx->stats.nets_wrap_missed++;
					new_power = x > 0 && x != new_power && prime_database.carefully_get_sigma_chain (p, x) != NULL ? x : old_power;
					sc = sigma_chain_database.get_sigma_chain (p, new_power);
				}
				trial_net_powers->add (sc->get_small_powers ());
			} else
				new_power = 0;

			trial_small_powers[p] = (unsigned char) new_power;
			changed++;

			if (trial_net_powers->is_semi_block_finished (blk)) break;
		}
	    }
	}
	if (PRUNE_STATS) ctx->stats.semi_ticks += __rdtsc () - start;
	return (changed);
}

// We are close to a small primes solution.  Do a full search in hopes of finding a solution.  Return TRUE is a solution is found.

// Raise the hyperpower small prime to the proper exponent.
int search_state::find_hyperpower ()
{
	sigma_chain *sc;
	int	power;

	if (HYPERPOWER_TRIGGER_VAL && net_powers[SEARCH_DEPTH].get(HYPERPOWER) < HYPERPOWER_TRIGGER_VAL) return (FALSE);
	power = HYPERPOWER_VAL ? HYPERPOWER_VAL : net_powers[SEARCH_DEPTH].get(HYPERPOWER) + HYPERPOWER_INC;
	sc = sigma_chain_database.semi_carefully_get_sigma_chain (HYPERPOWER, power);
	net_powers[SEARCH_DEPTH].add (sc->get_small_powers ());
	small_powers[HYPERPOWER] = (unsigned char) power;
	return (TRUE);
}


// Add the first sigma chain (the power-of-two chain) to the search state
void search_state::add2 (sigma_chain *sc)
{
	memset (search_powers, 0, sizeof (search_powers));
	memset (small_powers, 0, sizeof (small_powers));
	medium_powers_above_one.clear ();
	invalidate_medium_counts ();
	net_powers[0] = *sc->get_small_powers ();
	wide_net[0] = *sc->get_wide ();
	search_powers[0] = sc->get_power ();
	search_depth = 0;
	effective_pow2 = -sc->get_wide ()->get (0);	// Exact: a compact layout's packed field for 2 may not hold it
	select_auto_multipliers (effective_pow2);
}

// Add next search power sigma chain to the search state.  Used in refinding and charting -- not for a normal search
// As a consequence, we fill out the full net_powers array just in case we are not called for one or more of the search_powers.
bool search_state::add_next_search_power (sigma_chain *sc)
{
	ID	p = sc->get_prime ();
	net_powers[p].add (&net_powers[search_depth], sc->get_small_powers ());
	wide_net[p].add (&wide_net[search_depth], sc->get_wide ());
	search_powers[p] = sc->get_power ();
	search_depth = p;
	if (!test_heuristics ()) return (FALSE);
	for (p = p + 1; p <= SEARCH_DEPTH; p++) net_powers[p] = net_powers[p-1], wide_net[p] = wide_net[p-1];
	return (TRUE);
}

// Test the heuristics.  TRUE means we should test this candidate.

bool search_state::test_heuristics (
	bool	prepped_for_search)
{
	int	pow2;
	ID	p;

// In the last search depth level we offer an option to test the heuristics either before or after prepping for search (does a semi-expensive work_on_queue)

	if (search_depth == SEARCH_DEPTH) {
		if (HEURISTICS_BEFORE_PREP && prepped_for_search) return (TRUE);
		if (!HEURISTICS_BEFORE_PREP && !prepped_for_search) return (TRUE);
	}

// Keep the node when the sum of z^2 over the search primes so far is within the chi-square cutoff for this depth

	pow2 = -net_get (search_depth, 0);			// Number of 2's we need to generate
	ctx->stats.tested[search_depth]++;

	float	sum = 0.0f;
	if (pow2 <= 0) return (FALSE);
	for (p = 1; p <= search_depth; p++) {
		float	avg, stdev, z;
		heuristic_stats (search_depth, p, pow2, &avg, &stdev);
		z = ((float) -net_get (search_depth, p) / (float) pow2 - avg) / stdev;
		sum += z * z;
		if (sum > ZPRUNE_R2[search_depth]) return (FALSE);
	}
	if (search_depth == SEARCH_DEPTH && sum <= ZPRUNE_LEAF_MIN_R2) return (FALSE);
	ctx->stats.kept[search_depth]++;
	return (TRUE);
}

// Return reasonable guess as to smallest power that might pass heuristics check
int search_state::min_heuristic_power ()
{
	int	pow2, min_power;
	ID	p;
	float	avg, stdev, stdev_lo;

	pow2 = -net_get (search_depth-1, 0);			// Number of 2's we need to generate

	p = search_depth;
	heuristic_stats (search_depth, p, pow2, &avg, &stdev);
	stdev_lo = (sqrtf (ZPRUNE_R2[search_depth]) + HEURISTIC_WINDOW) * stdev;	// (Largest |z| the cutoff allows + window margin) * std deviation
	// Mininum power is fewest number of p's we expect to generate plus the number of p's we already have
	min_power = (int) ((float) pow2 * (avg - stdev_lo)) + net_get (search_depth-1, p);
	if (min_power < 0) min_power = 0;

	return (min_power);
}

// Return reasonable guess as to largest power that might pass heuristics check
int search_state::max_heuristic_power () {
	int	pow2, max_power;
	ID	p;
	float	avg, stdev, stdev_hi;

	pow2 = -net_get (search_depth-1, 0);			// Number of 2's we need to generate

	p = search_depth;
	heuristic_stats (search_depth, p, pow2, &avg, &stdev);
	stdev_hi = (sqrtf (ZPRUNE_R2[search_depth]) + HEURISTIC_WINDOW) * stdev;	// (Largest |z| the cutoff allows + window margin) * std deviation
	// Maxinum power is maximum number of p's we expect to generate minus the number of p's we already have
	max_power = (int) ((float) pow2 * (avg + stdev_hi)) - net_get (search_depth-1, p);
	return (max_power);
}

// The heuristics suggest pruning.  Output the reason why.  In a refind, helps user tune pruning parameters

void search_state::output_prune_reason ()
{
	int	pow2;
	ID	p;

	pow2 = -net_get (search_depth, 0);			// Number of 2's we need to generate
	if (pow2 <= 0) {
		*ctx->out << "Power2 to generate is " << pow2 << '\n';
		return;
	}

	float	sum = 0.0f;
	for (p = 1; p <= search_depth; p++) {
		float	power, avg, stdev, z;

		power = (float) -net_get (search_depth, p);	// Number of p's we need to generate
		heuristic_stats (search_depth, p, pow2, &avg, &stdev);
		z = (power / (float) pow2 - avg) / stdev;
		sum += z * z;
		*ctx->out << "Prime " << prime_database.get_prime_string(p) << ": power to generate is " << (int) power
			  << ", expected " << (float) pow2 * avg << ", z = " << z << '\n';
	}
	*ctx->out << "Power2 is " << pow2 << ", sum of z^2 is " << sum << ", cutoff at depth " << search_depth << " is " << ZPRUNE_R2[search_depth];
	if (search_depth == SEARCH_DEPTH && ZPRUNE_LEAF_MIN > 0.0f) *ctx->out << " (leaves need more than " << ZPRUNE_LEAF_MIN_R2 << ")";
	*ctx->out << '\n';
}

// Validate net_powers (for debugging)
void search_state::validate ()
{
	std::map<ID,char>::iterator it2;
	small_prime_powers compare;
	ID	p;

	for (p = 0; p <= SEARCH_DEPTH; p++) {
		if (search_powers[p] == 0) continue;
		sigma_chain *sc = sigma_chain_database.get_sigma_chain (p, search_powers[p]);
		if (p == 0) compare = *sc->get_small_powers ();
		else compare.add (sc->get_small_powers ());
	}
	for (p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++) {
		if (small_powers[p] == 0) continue;
		sigma_chain *sc = sigma_chain_database.get_sigma_chain (p, small_powers[p]);
		compare.add (sc->get_small_powers ());
	}
	for (it2 = medium_powers_above_one.begin(); it2 != medium_powers_above_one.end(); it2++) {
		sigma_chain *sc = sigma_chain_database.get_sigma_chain (it2->first, it2->second);
		compare.add (sc->get_small_powers ());
	}
	for (p = 0; p < NUM_SMALL_PRIMES; p++)
		assert (compare.get(p) == net_powers[SEARCH_DEPTH].get(p));
}

// LeafLog columns.  Features are taken after the linear passes, just before wac-a-mole.
// Remember the current wac-a-mole state (the powers of the small primes and the medium primes above one) and count
// whether it is new, the same as the last step, or a return to an earlier state of this run.
static thread_local std::unordered_set<uint64_t> seen_states;
void search_state::note_state ()
{
	uint64_t h = 1469598103934665603ULL;
	for (ID p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++) h = (h ^ small_powers[p]) * 1099511628211ULL;
	for (auto &kv : medium_powers_above_one) {
		h = (h ^ kv.first) * 1099511628211ULL;
		h = (h ^ (unsigned char) kv.second) * 1099511628211ULL;
	}
	if (last_state_hash == 0) seen_states.clear ();
	if (h == last_state_hash) stays++;
	else if (!seen_states.insert (h).second) revisits++;
	else distinct++;
	last_state_hash = h;
	if ((int) medium_powers_above_one.size () > max_above_one) max_above_one = (int) medium_powers_above_one.size ();
}

// How far the small-prime powers are from an MPFN: the net powers of 2..17 may be positive (the multiplier) but not
// negative; every other small prime must balance exactly.  0 = an MPFN, if the medium primes are consistent.
int search_state::deficit ()
{
	int	d = 0;
	for (ID p = 0; p < NUM_SMALL_PRIMES; p++) {
		int v = net_powers[SEARCH_DEPTH].get (p);
		d += (p <= 6) ? (v < 0 ? -v : 0) : abs (v);
	}
	return (d);
}

// NearMissLog: one line per near miss with everything needed to rebuild the state from the sigma chains.
//	2^k;result;score;need;semis_out;conflicted;deficit;S 3^e ...;W p^e ...;M p^e ...;N p:net ...
void search_state::dump_state (std::ostream &os, int result, score_and_select &score, int semis_out)
{
	ID	p;
	os << search_powers[0] << ';' << result << ';' << score.get_score () << ';' << score.get_num_needing_work () << ';'
	   << semis_out << ';' << (conflicted ? 1 : 0) << ';' << deficit () << ";S";
	for (p = 1; p <= SEARCH_DEPTH; p++) os << ' ' << prime_database.get_prime_string (p) << '^' << search_powers[p];
	os << ";W";
	for (p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++)
		if (small_powers[p]) os << ' ' << prime_database.get_prime_string (p) << '^' << (int) small_powers[p];
	os << ";M";
	for (auto &kv : medium_powers_above_one) os << ' ' << prime_database.get_prime_string (kv.first) << '^' << (int) kv.second;
	os << ";N";
	for (p = 0; p < NUM_SMALL_PRIMES; p++) {
		int v = net_powers[SEARCH_DEPTH].get (p);
		if (v) os << ' ' << prime_database.get_prime_string (p) << ':' << v;
	}
	os << '\n';
}

std::string leaf_log_header ()
{
	std::string h = "two_power";
	for (ID p = 1; p <= SEARCH_DEPTH; p++) h += ",e" + std::string (prime_database.get_prime_string (p));
	h += ",pow2_left";
	for (ID p = 1; p <= SEARCH_DEPTH; p++) h += ",net" + std::string (prime_database.get_prime_string (p));
	h += ",score0,need0,wac_abs,semis_out,semis_abs,conflicted,medium_above_one";
	h += ",score100,need100,score300,need300,score1000,need1000,best_score,steps,balanced,mpfns";
	h += ",end_score,end_need,end_semis_out,end_conflicted,deficit,revisits,stays,distinct,woq_changes,max_above_one,end_above_one\n";
	return (h);
}

void search_state::leaf_features (
	std::ostream &os)
{
	small_prime_powers *net = &net_powers[SEARCH_DEPTH];
	score_and_select s0;
	int	wac_abs = 0, semis_out = 0, semis_abs = 0;
	ID	p;

	s0.score_it (net);
	for (p = SEARCH_DEPTH+1; p < WAC_A_MOLE_LIMIT; p++) wac_abs += abs (net->get (p));
	for (p = WAC_A_MOLE_LIMIT; p < NUM_SMALL_PRIMES; p++) {
		int v = net->get (p);
		if (v) semis_out++, semis_abs += abs (v);
	}
	os << search_powers[0];
	for (p = 1; p <= SEARCH_DEPTH; p++) os << ',' << search_powers[p];
	os << ',' << -net->get2 ();
	for (p = 1; p <= SEARCH_DEPTH; p++) os << ',' << net->getPower (p);
	os << ',' << s0.get_score () << ',' << s0.get_num_needing_work () << ',' << wac_abs << ',' << semis_out << ',' << semis_abs
	   << ',' << (conflicted ? 1 : 0) << ',' << medium_powers_above_one.size ();
}

// Output search progress for the current node as the search moves down past it
void search_state::print_progress ()
{
	int	power = search_powers[search_depth];
	if (search_depth == 1 && PRINT3) *ctx->out << "3^" << power << '\n' << std::flush;
	if (search_depth == 2 && PRINT5) *ctx->out << "  5^" << power << '\n' << std::flush;
	if (search_depth == 3 && PRINT7) *ctx->out << "    7^" << power << '\n' << std::flush;
}

// Traverse the search tree positioning us on the next item to either prune or work on
bool search_state::traverse (
	int	floor,
	int	leaf_depth)
{
	unsigned long long start = __rdtsc ();
	bool	result = traverse_untimed (floor, leaf_depth);
	ctx->stats.traverse_ticks += __rdtsc () - start;
	return (result);
}
bool search_state::traverse_untimed (
	int	floor,
	int	leaf_depth)
{
	sigma_chain *sc;
	int	move_down;

	// On first call search_depth will be floor, move down the tree
	move_down = (search_depth < leaf_depth);

	// Loop until we reach a bottom level node for the caller to examine
	for ( ; ; ) {
		int	power;

		// Move down the tree
		if (move_down) {
			search_depth++;
			if (search_depth == 1) net_stats_init ();
			if (search_depth == 1 && ONLY_POW3) power = ONLY_POW3;
			else if (search_depth == 1 && ctx->start_pow3) power = ctx->start_pow3, ctx->start_pow3 = 0;
			else power = min_heuristic_power ();
		}

		// Move across the tree
		else {
			for ( ; ; ) {
				power = search_powers[search_depth] + 1;
				// If the power is within range, use it
				if (power <= max_heuristic_power () && power <= prime_database.get_sigma_chain_count (search_depth)) break;
				// Move up the tree (then across the tree)
				search_depth--;
				if (search_depth == floor) return (FALSE);
			}
		}

		// Add the sigma chain
		sc = sigma_chain_database.get_sigma_chain (search_depth, power);
		net_powers[search_depth].add (&net_powers[search_depth-1], sc->get_small_powers ());
		wide_net[search_depth].add (&wide_net[search_depth-1], sc->get_wide ());
		search_powers[search_depth] = power;

		// Check for an early prune
		if (!test_heuristics (FALSE)) { move_down = FALSE; continue; }
		// At the last search level, prepare for a search which fixes medium power conflicts before testing heuristics
		if (search_depth == SEARCH_DEPTH && !COUNT_LEAVES) prep_for_search ();
		// Check for an early prune
		if (!test_heuristics (TRUE)) { move_down = FALSE; continue; }

		// We're done once we've found a bottom level node
		if (search_depth == SEARCH_DEPTH) {
			if (conflicted && !SEARCH_LOOPS) { move_down = FALSE; continue; }
			net_stats_dump ();
			break;
		}
		if (search_depth == leaf_depth) break;

		// Output search progress
		print_progress ();

		// Use this sigma chain, move down the tree
		move_down = TRUE;
	}

	// Return success
	return (TRUE);
}

// UnpackedStart: finish building the leaf in the unpacked net powers and pack it.  The first linear pass is the same as the
// packed one (same random order, same random stream use); then each small prime whose net would not fit its packed field
// gets its power changed by its net, as a linear-pass step does, until everything fits (at most 8 rounds).  Returns
// false to skip the leaf: 2 or a search prime does not fit, a needed sigma chain is missing, or it does not settle.
bool search_state::unpacked_start ()
{
	wide_powers &w = wide_net[SEARCH_DEPTH];
	search_stats &st = ctx->stats;
	sigma_chain *sc;
	int	i, round, corrections = 0;

	st.pack_leaves++;
	if (LINEAR_PASSES > 0) {
		if (ctx->rs.randoms_index >= 2048) ctx->rs.randoms_index = 0;
		for (i = 0; i < NUM_LINEAR_SMALL_PRIMES; i++) {
			int	power, more_power;
			unsigned char p;
			p = randoms[ctx->rs.randoms_index++];
			if (p == HYPERPOWER) continue;
			more_power = w.get (p);
			net_stat (0, p, more_power);
			power = small_powers[p];
			// LinearHyperpower: overpower by that much when the chain exists (the row may be NULL or short when
			// BuildChains trims the database); otherwise make the normal change
			if (LINEAR_HYPERPOWER && power + more_power + LINEAR_HYPERPOWER > 0 &&
			    prime_database.carefully_get_sigma_chain (p, power + more_power + LINEAR_HYPERPOWER) != NULL)
				more_power += LINEAR_HYPERPOWER;
			if (more_power == 0) continue;
			if (power) w.sub (sigma_chain_database.get_sigma_chain (p, power)->get_wide ());
			power += more_power;
			if (power <= 0) power = 0;
			else {
				// Bounds-checked: wide nets (LinearHyperpower especially) can go past the row's 16-chain padding
				sc = sigma_chain_database.carefully_get_sigma_chain (p, power);
				if (sc == NULL) { wide_live = false; st.pack_skipped++; return (false); }
				w.add (sc->get_wide ());
			}
			small_powers[p] = (unsigned char) power;
		}
	}

	// Correct the primes whose nets would not fit their packed fields
	for (round = 0; ; round++) {
		int	fixed = 0;
		for (ID p = 0; p < NUM_SMALL_PRIMES; p++) {
			int	net = w.get (p), power;
			if (fits_packed (p, net)) continue;
			if (p <= SEARCH_DEPTH || round == 8) {
				wide_live = false; st.pack_skipped++; diag_note (DIAG_SKIP, p, net);
				if (ctx->refind_multiplier) *ctx->out << "    Leaf skipped: " << prime_database.get_prime_string (p) << " net " << net << " does not fit\n";
				return (false);
			}
			power = small_powers[p];
			if (power) w.sub (sigma_chain_database.get_sigma_chain (p, power)->get_wide ());
			power += net;
			if (power <= 0) power = 0;
			else {
				sc = prime_database.carefully_get_sigma_chain (p, power);
				if (sc == NULL) { wide_live = false; st.pack_skipped++; return (false); }
				w.add (sc->get_wide ());
			}
			small_powers[p] = (unsigned char) power;
			fixed++;
		}
		if (fixed == 0) break;
		corrections += fixed;
	}
	if (corrections) st.pack_corrected++, st.pack_corrections += corrections;

	// Pack, then the first pass's medium repair and semis, as the packed linear pass does
	pack_net_powers (w, net_powers[SEARCH_DEPTH]);
	wide_live = false;
	if (LINEAR_PASSES > 0) {
		work_on_queue ();
		work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
	}
	return (true);
}

// Finish off an MPFN search.
void search_state::finish_search ()
{
	unsigned long long start = __rdtsc ();
	finish_search_untimed ();
	ctx->stats.leaf_ticks += __rdtsc () - start;
}
void search_state::finish_search_untimed ()
{
	int	startpow2;
	search_stats &st = ctx->stats;
	int	old_winners_value = st.winners;
	int	ran_wac_a_mole = FALSE;
	std::ostringstream leaf_line;		// LeafLog features (declared before any goto exit)
	int	loopy;
	int	i, pass, semis_changed, result;
	sigma_chain *sc;

	// Gather stats on resolving conflicts and average power-of-2
	loopy = conflicted; if (loopy) st.badin++;
	// The exact net: with UnpackedStart the packed copy is not used until unpacked_start's first linear pass, and before
	// that pass 2 can need more than its field holds (9 bits: -255..256 at effective 340+), so the packed copy wraps
	startpow2 = UNPACKED_START ? wide_net[SEARCH_DEPTH].get (0) : net_powers[SEARCH_DEPTH].get2();

	// LeafSample: only 1 leaf in n, by a hash of the search powers
	if (LEAF_SAMPLE > 1) {
		uint64_t h = 1469598103934665603ULL;
		for (ID q = 0; q <= SEARCH_DEPTH; q++) h = (h ^ (uint64_t) search_powers[q]) * 1099511628211ULL;
		if ((h >> 16) % LEAF_SAMPLE) { wide_live = false; return; }
	}

	// Clear small powers from last finish_search attempt

// If requested, find a large prime that we will increase the power of.
// This is done in the hopes of finding a MPFN that will not be found using traditional algorithms.

	if (HYPERPOWER) {
		if (! find_hyperpower ()) return;
	}

// UnpackedStart: the first linear pass, corrections and packing (and that pass's medium repair and semis)

	if (UNPACKED_START && !unpacked_start ()) goto exit;

// Do some configurable number of linear "passes" where each small prime is adjusted once

	for (pass = UNPACKED_START && LINEAR_PASSES > 0 ? 1 : 0; pass < LINEAR_PASSES; pass++) {
		if (ctx->rs.randoms_index >= 2048) ctx->rs.randoms_index = 0;
		for (i = 0; i < NUM_LINEAR_SMALL_PRIMES; i++) {
			int	power, more_power;
			unsigned char p;
			p = randoms[ctx->rs.randoms_index++];
			if (p == HYPERPOWER) continue;
			more_power = net_powers[SEARCH_DEPTH].get(p);
			net_stat (pass > 0, p, more_power);
			power = small_powers[p];
			if (pass == 0 && LINEAR_HYPERPOWER && power + more_power + LINEAR_HYPERPOWER > 0 &&
			    prime_database.carefully_get_sigma_chain (p, power + more_power + LINEAR_HYPERPOWER) != NULL)
				more_power += LINEAR_HYPERPOWER;
			if (more_power == 0) continue;
//*ctx->out << prime_database.get_prime_string (p) << " from " << power << " to " << power+more_power << '\n';
			if (power) {
				sc = sigma_chain_database.get_sigma_chain (p, power);
				net_powers[SEARCH_DEPTH].sub (sc->get_small_powers ());
			}
			power += more_power;
			if (power <= 0) power = 0;
			else {
				sc = sigma_chain_database.semi_carefully_get_sigma_chain (p, power);
				if (sc == NULL) goto exit;
				net_powers[SEARCH_DEPTH].add (sc->get_small_powers ());
			}
			small_powers[p] = (unsigned char) power;
		}
		work_on_queue ();
		semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
	}

// Prune if the MPFN index is not close to an integer (tried this when looking for an MPFN-11)

	st.pow2 += startpow2;
	st.runs++;

// Call routine that will implement one of our search strategies

	if (ctx->leaf_log) {
		leaf_features (leaf_line);
		for (i = 0; i < 6; i++) progress[i] = -1;
		best_score = 1 << 30;
		last_step = 0;
	}
	woq_changes = 0, max_above_one = 0, revisits = 0, stays = 0, distinct = 0, last_state_hash = 0;
	{
	int	budget = SETTLE_COUNT, continues = 0, repeats = 0;
	std::vector<uint64_t> seen;
	if (ctx->data_log) {
		data_leaf = 1469598103934665603ULL;
		for (ID q = 0; q <= SEARCH_DEPTH; q++) data_leaf = (data_leaf ^ (uint64_t) search_powers[q]) * 1099511628211ULL;
		data_leaf >>= 16;
		data_traj = DATA_TRAJ_SAMPLE > 0 && data_leaf % DATA_TRAJ_SAMPLE == 0;
	}
	for ( ; ; ) {
	data_step_base = SETTLE_COUNT - budget;
	wam_min_need = 1 << 30;
	result = wac_a_mole (STRATEGY == 2 || STRATEGY == 4, STRATEGY >= 3, budget);
	cur_search_scale = -1;
	budget = wam_count;
	if (BALANCE_STATS && continues == 0) {
		int	m = result ? 0 : wam_min_need;
		st.min_need[m < 5 ? m : 5]++;
		if (result) {
			int	d = 0;
			for (ID q = 0; q <= SEARCH_DEPTH; q++) { int v = q ? net_powers[SEARCH_DEPTH].get (q) : net_powers[SEARCH_DEPTH].get2 (); if (v < 0) d -= v, st.balance_neg[q] -= v; }
			st.balance_deficit[d < BAL_BINS-1 ? d : BAL_BINS-1]++;
			st.balance_deficit_sum += d;
		}
	}
	if (CONFLICT_STATS) {
		cstats.runs++;
		if (result) cstats.runs_balanced++;
		else if (!cstats_pending.empty () || conflicted) cstats.runs_failed_open++;
		cstats.open_at_end += cstats_pending.size ();
		for (ID m : cstats_pending) cstats_born_step[m] = 0;
		cstats_pending.clear ();
	}
	if (data_traj) *ctx->data_log << "E," << search_powers[0] << ',' << data_leaf << ',' << (result ? 1 : 0) << ','
				       << SETTLE_COUNT - budget << ',' << continues << '\n';
	ran_wac_a_mole = TRUE;

// Increment loser count in we did not find a set of powers that balanced

	if (!result) {
		if (continues == 0) st.losers++;
		goto exit;
	}

// Maintain statistics

	if (HYPERPOWER && net_powers[SEARCH_DEPTH].get(HYPERPOWER)) goto exit;
//cout << "w ";
	if (continues == 0) {
		st.good++;
		st.total_good++;
		st.balanced++;
		st.loop_free++;
		if (loopy) st.delooped++;
	} else {
		uint64_t h = balanced_state_hash ();
		if (std::find (seen.begin (), seen.end (), h) != seen.end ()) st.rebalance_repeats++, repeats++;
		else st.rebalanced++;
	}
	if (CONTINUE_AFTER_BALANCE) seen.push_back (balanced_state_hash ());
	if (ctx->data_log) {
		*ctx->data_log << "B," << search_powers[0] << ',' << data_leaf << ',' << continues << ',' << SETTLE_COUNT - budget;
		data_nets (*ctx->data_log);
		*ctx->data_log << ',' << (net_powers[SEARCH_DEPTH].isMPFN () ? 1 : 0) << '\n';
	}

// See if the powers above result in a mpfn

	if (net_powers[SEARCH_DEPTH].isMPFN ()) {
		//validate();
		if (winner () && continues) st.rebalance_winners++;
	}

// Gather stats on how many substitutions work here


// See if there is a substitution available that will make an MPFN

	if (SUBST_MIN <= SUBST_MAX) {
		int	p2, p3, p5, p7, p11, p13;

		p2 = net_powers[SEARCH_DEPTH].get2();
		p3 = net_powers[SEARCH_DEPTH].get3();
		p5 = net_powers[SEARCH_DEPTH].get(2);
		p7 = net_powers[SEARCH_DEPTH].get(3);
		p11 = net_powers[SEARCH_DEPTH].get(4);
		p13 = net_powers[SEARCH_DEPTH].get(5);
		switch (SUBST_MIN) {
		case 4:
			find_subst (-p2+2, -p3, -p5, -p7, -p11, -p13);
			if (SUBST_MAX == 4) break;
		case 5:
			find_subst (-p2, -p3, -p5+1, -p7, -p11, -p13);
			if (SUBST_MAX == 5) break;
		case 6:
			find_subst (-p2+1, -p3+1, -p5, -p7, -p11, -p13);
			if (SUBST_MAX == 6) break;
		case 7:
			find_subst (-p2, -p3, -p5, -p7+1, -p11, -p13);
			if (SUBST_MAX == 7) break;
		case 8:
			find_subst (-p2+3, -p3, -p5, -p7, -p11, -p13);
			if (SUBST_MAX == 8) break;
		case 9:
			find_subst (-p2, -p3+2, -p5, -p7, -p11, -p13);
			if (SUBST_MAX == 9) break;
		case 10:
			find_subst (-p2+1, -p3, -p5+1, -p7, -p11, -p13);
			if (SUBST_MAX == 10) break;
		case 11:
			find_subst (-p2, -p3, -p5, -p7, -p11+1, -p13);
			if (SUBST_MAX == 11) break;
		case 12:
			find_subst (-p2+2, -p3+1, -p5, -p7, -p11, -p13);
			if (SUBST_MAX == 12) break;
		case 13:
			find_subst (-p2, -p3, -p5, -p7, -p11, -p13+1);
			break;
		}
	}

// ContinueAfterBalance: leave this balanced state and look for another with the steps that are left

	if (st.winners != old_winners_value || continues >= CONTINUE_AFTER_BALANCE || budget <= 0) break;
	continues++;
	if (!kick_balanced_state (1 + repeats)) break;
	}
	}

	if (ctx->refind_multiplier && old_winners_value == st.winners) {
		*ctx->out << "\n\nNON-WINNER:\n" << *this << '\n' << std::flush;

		// Parse the MPFN we were trying to find
		std::map<ID,short,primeDBclasscomp> mpfn_powers;
		text_reader s2 (ctx->refind_mpfn);
		for ( ; ; ) {
			char	buf[1000];
			char	*bufp;
			ID	i;
			int	power;
			eatwhite (s2);
			bufp = buf;
			while (isdigit (s2.peek ())) *bufp++ = s2.get ();
			*bufp = 0;
			if (buf[0] == 0) break;
			power = 1;
			if (s2.peek () == '.') {
				s2.ignore ();
				s2 >> power;
			}
			i = prime_database.lookup (buf);
			if (i <= SEARCH_DEPTH) continue;
			mpfn_powers[i] = power;
		}

		// Add entries for powers that are only in the non-winner result
		std::map<ID,int> Powers;
		std::map<ID,int>::iterator it2;
		make_powers_map (Powers);
		for (it2 = Powers.begin(); it2 != Powers.end(); it2++)
			if (it2->first > SEARCH_DEPTH && mpfn_powers.find(it2->first) == mpfn_powers.end() && it2->second) mpfn_powers[it2->first] = 0;

		// Only keep the different powers
		std::map<ID,short>::iterator it;
		for (it = mpfn_powers.begin(); it != mpfn_powers.end(); ) {
			if (Powers[it->first] == it->second) mpfn_powers.erase(it++);
			else it++;
		}

		// Output the different powers
		int	line1_less_than_line2 = 2;
		std::strstream line1;
		std::strstream line2;
		for (it = mpfn_powers.begin(); it != mpfn_powers.end(); it++) {
			if (line1_less_than_line2 == 2) {
				line1_less_than_line2 = (mpfn_powers[it->first] < Powers[it->first]);
			} else {
				line1 << ' ';
				line2 << ' ';
			}
			line1 << prime_database.get_prime_string (it->first) << '.' << mpfn_powers[it->first];
			line2 << prime_database.get_prime_string (it->first) << '.' << (int) Powers[it->first];
		}

		// Creating the differences (mpfn minus non-winner)
		ID	i, max_id;
		int	power, diffs[MAX_SEARCH_DEPTH+1];
		std::strstream line3;
		int	multiplier = (line1_less_than_line2 ? 1 : -1);
		power = net_powers[SEARCH_DEPTH].get2();
		if (ctx->refind_multiplier % 2 == 0) power--; if (ctx->refind_multiplier % 4 == 0) power--;  if (ctx->refind_multiplier % 8 == 0) power--;
		diffs[0] = (multiplier * power);
		power = net_powers[SEARCH_DEPTH].get3(); if (ctx->refind_multiplier % 3 == 0) power--; if (ctx->refind_multiplier % 9 == 0) power--;
		diffs[1] = (multiplier * power);
		for (i = 2; i <= SEARCH_DEPTH; i++) {
			power = net_powers[SEARCH_DEPTH].get(i);
			if (i == 2 && ctx->refind_multiplier % 5 == 0) power--;
			if (i == 3 && ctx->refind_multiplier % 7 == 0) power--;
			if (i == 4 && ctx->refind_multiplier % 11 == 0) power--;
			if (i == 5 && ctx->refind_multiplier % 13 == 0) power--;
			diffs[i] = (multiplier * power);
		}
		line3 << diffs[0];
		for (max_id = SEARCH_DEPTH; max_id >= 1 && diffs[max_id] == 0; max_id--);
		for (i = 1; i <= max_id; i++) line3 << ',' << diffs[i];

		// Output the new subst
		char buf[5000];
		if (line1_less_than_line2) line1.getline (buf, sizeof (buf)); else line2.getline (buf, sizeof (buf)); *ctx->out << "Subst: " << buf << '\n';
		if (line1_less_than_line2) line2.getline (buf, sizeof (buf)); else line1.getline (buf, sizeof (buf)); *ctx->out << "equal: " << buf << '\n';
		line3.getline (buf, sizeof (buf)); *ctx->out << "diff: " << buf << '\n';
	}
exit:
	if (ran_wac_a_mole && ctx->refind_trace) {
		score_and_select end;
		end.score_it (&net_powers[SEARCH_DEPTH]);
		*ctx->out << "TRACE: found=" << (st.winners != old_winners_value) << " balanced=" << (result ? 1 : 0)
			  << " min=" << trace_min << " at=" << trace_min_step << " end=" << trace_distance ()
			  << " needwork=" << end.get_num_needing_work () << " conflicted=" << (conflicted ? 1 : 0) << " diff:";
		for (ID p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++)
			if (small_powers[p] != ctx->refind_target[p])
				*ctx->out << ' ' << prime_database.get_prime_string (p) << '.' << (int) small_powers[p] << '/' << (int) ctx->refind_target[p]
					  << (net_powers[SEARCH_DEPTH].get (p) ? "*" : "");
		*ctx->out << '\n';
	}
	if (ran_wac_a_mole && (ctx->leaf_log || ctx->near_miss)) {
		score_and_select end;
		int	semis_out = 0, def = deficit ();
		end.score_it (&net_powers[SEARCH_DEPTH]);
		for (ID p = WAC_A_MOLE_LIMIT; p < NUM_SMALL_PRIMES; p++) if (net_powers[SEARCH_DEPTH].get (p)) semis_out++;
		if (ctx->leaf_log) {
			*ctx->leaf_log << leaf_line.str ();
			for (i = 0; i < 6; i++) *ctx->leaf_log << ',' << progress[i];
			*ctx->leaf_log << ',' << best_score << ',' << last_step << ',' << (result ? 1 : 0) << ',' << st.winners - old_winners_value;
			*ctx->leaf_log << ',' << end.get_score () << ',' << end.get_num_needing_work () << ',' << semis_out << ','
				       << (conflicted ? 1 : 0) << ',' << def << ',' << revisits << ',' << stays << ',' << distinct << ','
				       << woq_changes << ',' << max_above_one << ',' << medium_powers_above_one.size () << '\n';
		}
		if (ctx->near_miss && st.winners == old_winners_value && def <= NEAR_MISS_MAX)
			dump_state (*ctx->near_miss, result, end, semis_out);
	}

// Print out the stats

	if (++st.statscount == STATS && STATS != 0 && ctx->print_stats) {
		*ctx->out << "Good: " << st.loop_free << " / " << st.good;
		if (SEARCH_LOOPS && st.badin > 0) *ctx->out << ", delooped: " << st.delooped << " / " << st.badin;
		*ctx->out << ", big conflicts: " << st.woq_did_work << " / " << st.woq_calls;
		*ctx->out << ", avgpow2 = " << ((unsigned long) (-st.pow2 / STATS * 100.0)) / 100.0 << '\n' << std::flush;
		if (CONFLICT_STATS) print_conflict_stats (*ctx->out);
		st.statscount = 0;
		st.good = 0;
		st.loop_free = 0;
		st.pow2 = 0.0;
		st.delooped = 0;
		st.badin = 0;
		st.woq_calls = 0;
		st.woq_did_work = 0;
	 }
}



// Wac-a-mole: repeatedly pick a wac-a-mole prime whose power is out of balance and replace its sigma chain with
// one that fixes it.  Returns TRUE if all the small and medium prime powers balance.
//
// first_better: score each candidate fix and take the first of FIRST_BEST_TRIALS that improves the score (Strategy 2 and 4).
//	Otherwise the fix is applied directly (Strategy 1 and 3).
// locked: the small primes whose sigma chains produced the current medium-prime conflicts are "locked" and are not
//	picked; they are fixed in a batch at each conflict check (Strategy 3 and 4).
// DataLog: the net powers of 2 and the search primes, and the number of medium primes above power one
void search_state::data_nets (std::ostream &os)
{
	os << ',' << net_powers[SEARCH_DEPTH].get2 ();
	for (ID p = 1; p <= SEARCH_DEPTH; p++) os << ',' << net_powers[SEARCH_DEPTH].get (p);
	os << ',' << medium_powers_above_one.size ();
}

// A hash of the small and medium powers, to recognize a balanced state already visited
uint64_t search_state::balanced_state_hash ()
{
	uint64_t h = 1469598103934665603ULL;
	for (int i = 0; i < NUM_SMALL_PRIMES; i++) h = (h ^ small_powers[i]) * 1099511628211ULL;
	for (auto &e : medium_powers_above_one) h = ((h ^ e.first) * 1099511628211ULL ^ (unsigned char) e.second) * 1099511628211ULL;
	return (h);
}

// Leave a balanced state: raise or lower the power of k random wac-a-mole primes by one.  Returns false if no prime
// could be changed (a sigma chain is missing).
bool search_state::kick_balanced_state (
	int	k)
{
	bool	changed = false;
	for (int n = 0; n < k; n++) {
		ID	p = (ID) (SEARCH_DEPTH + 1 + ((int) ctx->rs.next255 () * (WAC_A_MOLE_LIMIT - SEARCH_DEPTH - 1) >> 8));
		if (p == HYPERPOWER) continue;
		int	old_power = small_powers[p];
		int	new_power = (old_power == 0 || (ctx->rs.next255 () & 1)) ? old_power + 1 : old_power - 1;
		sigma_chain *sc = new_power ? sigma_chain_database.carefully_get_sigma_chain (p, new_power) : NULL;
		if (new_power && sc == NULL) continue;
		if (old_power) net_powers[SEARCH_DEPTH].sub (sigma_chain_database.get_sigma_chain (p, old_power)->get_small_powers ());
		if (new_power) net_powers[SEARCH_DEPTH].add (sc->get_small_powers ());
		small_powers[p] = (unsigned char) new_power;
		changed = true;
	}
	return (changed);
}

int search_state::wac_a_mole (
	bool	first_better,
	bool	locked,
	int	settle)				// Steps allowed (SettleCount, or what a continuing leaf has left)
{
	int	&count = wam_count, perturbate_count, conflict_count;
	sigma_chain *sc;
	score_and_select score1, score2;
	int	semis_changed = 0, adjusted_score1, adjusted_score2, pass;
	unsigned char trial_small_powers[MAX_SMALL_PRIMES];	// Trial powers for semi-small primes
	unsigned char locked_list[divide_rounding_up(MAX_SMALL_PRIMES,8)] = {0};	// Read before first work_on_queue sets it
	unsigned char *semis_locked_list = locked ? locked_list : NULL;
	small_prime_powers trial_net_powers;			// Net powers during a trial

// Score the current state

	score1.score_it (&net_powers[SEARCH_DEPTH]);

// Do a number of passes, picking a random exponent to correct

	int	perturbate = (PERTURBATE_LOW && effective_pow2 < PERTURBATE_LOW_LIMIT) ? PERTURBATE_LOW : PERTURBATE;
	perturbate_count = perturbate + PERTURBATE_AFTER;
	conflict_count = locked ? 1 : CONFLICT_CHECK_COUNT;
	for (count = settle; ; count--) {
		if (ctx->leaf_log) note_progress (settle - count, score1), note_state ();
		if (ctx->refind_trace) {
			int	d = trace_distance ();
			if (d < trace_min) trace_min = d, trace_min_step = data_step_base + settle - count;
		}
		if (data_traj && (settle - count) % DATA_TRAJ_EVERY == 0) {
			int	semis_out = 0;
			for (ID q = WAC_A_MOLE_LIMIT; q < NUM_SMALL_PRIMES; q++) if (net_powers[SEARCH_DEPTH].get (q)) semis_out++;
			*ctx->data_log << "T," << search_powers[0] << ',' << data_leaf << ',' << data_step_base + settle - count << ','
				       << score1.get_num_needing_work () << ',' << score1.get_score ();
			data_nets (*ctx->data_log);
			*ctx->data_log << ',' << semis_out << '\n';
		}

// RepairNow=1: repair medium conflicts as soon as the last step created one, not at the next periodic check

		if (OSC_N) {		// Oscillate: this step's phase
			int	step = data_step_base + settle - count;
			int	sc = step % (OSC_N + OSC_M) < OSC_N ? OSC_A : OSC_B;
			if (sc != cur_search_scale) { cur_search_scale = sc; score1.score_it (&net_powers[SEARCH_DEPTH]); }
		}
		if (CONFLICT_STATS) conflict_stats_step (cstats_step = settle - count + 1);
		if (HISTOGRAM_FILE[0]) {
			int	step = data_step_base + settle - count;
			if (step == 0) hist_nets (0, net_powers[SEARCH_DEPTH]);
			else if (step % NET_HISTOGRAM_EVERY == 0) hist_nets (1, net_powers[SEARCH_DEPTH]);
		}

		if (REPAIR_NOW && medium_conflicts (small_powers)) {
			work_on_queue ();
			semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH], semis_locked_list);
			score1.score_it (&net_powers[SEARCH_DEPTH]);
		}

// Every so often check for conflicts in the medium powers.  With locking this creates a new set of locked-in small primes,
// and prior to doing this we have an opportunity to work on small primes that have been locked for a while.

		if (--conflict_count == 0) {
			if (locked) {
				fix_locked_primes (locked_list);
				semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
				work_on_queue (1, locked_list);
				semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH], locked_list);
			} else {
				work_on_queue (1);
				semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
			}
			score1.score_it (&net_powers[SEARCH_DEPTH]);
			conflict_count = CONFLICT_CHECK_COUNT;
		}

// See if we have a solution to the small prime powers.  We have to check for medium prime conflicts and re-score to verify a solution

		if (score1.get_num_needing_work () == 0) {
			unsigned char semis_before[MAX_SMALL_PRIMES];
			work_on_queue ();
			memcpy (semis_before, small_powers+WAC_A_MOLE_LIMIT, NUM_SEMI_SMALL_PRIMES);
			semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
//gw----technically if there are semis needing work, we could try working on the semis several times
			score1.score_it (&net_powers[SEARCH_DEPTH]);
			if (score1.get_num_needing_work () == 0) {
				if (conflicted || net_powers[SEARCH_DEPTH].first_semi_block_needing_work () != 0) return (FALSE);
				// The semi-small primes work_on_semis changed have new sigma chains, which can change how often a
				// medium prime is generated (e.g. 181^3 generates 8191, 181^1 does not).  Check the medium primes
				// again before calling this balanced; if that changes anything, keep working.  (Compare the powers:
				// work_on_semis's return value only counts the changes of its last pass, often 0.)
				bool semis_moved = memcmp (semis_before, small_powers+WAC_A_MOLE_LIMIT, NUM_SEMI_SMALL_PRIMES) != 0;
				if (semis_moved) {
					work_on_queue ();
					score1.score_it (&net_powers[SEARCH_DEPTH]);
				}
				if (!semis_moved || (!conflicted && score1.get_num_needing_work () == 0 &&
						     net_powers[SEARCH_DEPTH].first_semi_block_needing_work () == 0))
					return (TRUE);
			}
			if (locked) conflict_count = 1;
		}

// Is it time to give up on finding a solution?

		if (count == 0) return (FALSE);

// Fix one prime in place, without scoring

		if (!first_better) {
			ID	p;
			int	old_power, more_power, new_power;
			bool	perturbed = false;

			if (locked) {
				score1.mask_out_locked_primes (locked_list);
				if (score1.get_num_needing_work () == 0) {
					conflict_count = 1;
					continue;
				}
			}
			p = score1.get_next_work_needed (ctx->rs);
			old_power = small_powers[p];
			more_power = checked_net (p, net_powers[SEARCH_DEPTH].get (p), small_powers);
			net_stat (2, p, more_power);

			// Introduce a random perturbation.  This might knock us out of a loop and perhaps set us on course to find a real solution.
			if (--perturbate_count == 0) {
				int a = kick_amount ();
				a = kick_size (p, old_power, a, net_powers[SEARCH_DEPTH]);
				if (a) { more_power = a; perturbed = true; }
				perturbate_count = perturbate;
			}

			// A negative new power indicates the middle primes are out of balance.  For example, if work_on_queue added 331^2 sigma chain
			// then it also subtracted two 331^1 sigma chains.  If we later lose one of the 331s then we're one 331^1 sigma chain in arrears.
			new_power = old_power + more_power;
			if (new_power < 0) {
//GW - is reducing conflict count this much a good idea?
				conflict_count = 1;
				continue;
			}
			if (!perturbed && new_power > 0) {
				new_power = self_feed_power (p, old_power, new_power);
				if (new_power < 0) { conflict_count = 1; continue; }
			}
			hist_tried (p, new_power);

			// A move past the chain database (usually after a kick raised p) is skipped rather than ending the run
			sigma_chain *new_sc = new_power ? prime_database.carefully_get_sigma_chain (p, new_power) : NULL;
			if (new_power && new_sc == NULL) {
				// Report only chains really wanted: an unkicked move's net is checked exactly (a wrap can in theory skip
				// the field's limit).  Kicks past the database are reported as before.
				if (!perturbed && exact_net (p, small_powers) != more_power) ctx->stats.nets_wrap_missed++;
				else note_missing_chain (p, new_power);
				continue;
			}
			if (OVERFLOW_CHECK && !perturbed) check_move (p, old_power, new_power, net_powers[SEARCH_DEPTH]);
			if (old_power) {
				sc = sigma_chain_database.get_sigma_chain (p, old_power);
				net_powers[SEARCH_DEPTH].sub (sc->get_small_powers ());
				if (wide_live) wide_net[SEARCH_DEPTH].sub (sc->get_wide ());
			}
			if (new_power) net_powers[SEARCH_DEPTH].add (new_sc->get_small_powers ());
			semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH], semis_locked_list);
			score1.score_it (&net_powers[SEARCH_DEPTH]);
			small_powers[p] = (unsigned char) new_power;
			continue;
		}

// Here we implement the first better of FIRST_BEST_TRIALS.

		adjusted_score1 = score1.get_score () + semis_changed;
		if (CONFLICT_WEIGHT) adjusted_score1 += CONFLICT_WEIGHT * medium_conflicts (small_powers);
		uint64_t cs_base_dirty[(MAX_PRIME_DATABASE_SIZE+63)/64];
		int	cs_trials = 0, cs_any_clean = 0;
		if (CONFLICT_STATS) { medium_sync (small_powers); memcpy (cs_base_dirty, medium_track.dirty, sizeof (cs_base_dirty)); }
		uint64_t base_need = score1.get_needs_work_mask ();	// BrokenWeight: the primes out of balance before the trials
		// BestOf: the best trial so far
		bool	best_valid = false, applied = false;
		int	best_adj = 0, best_tries = 0, best_semis_changed = 0, best_new_power = 0;
		ID	best_p = 0;
		unsigned char best_semis[MAX_SMALL_PRIMES];
		small_prime_powers best_net;
		score_and_select best_score;
		for (pass = 0; ; pass++) {
			ID	p;
			int	old_power, more_power, new_power, use_it;

// Find a power that needs work

			if (locked) {
				score1.mask_out_locked_primes (locked_list);
				if (score1.get_num_needing_work () == 0) {
					conflict_count = 1;
					break;
				}
			}
			p = score1.get_next_work_needed (ctx->rs);
			old_power = small_powers[p];
			more_power = checked_net (p, net_powers[SEARCH_DEPTH].get (p), small_powers);
			net_stat (2, p, more_power);

// Introduce a random perturbation.  This might knock us out of a loop and perhaps set us on course to find a real solution.

			bool	perturbed = false;
			if (--perturbate_count == 0) {
				int a = kick_amount ();
				a = kick_size (p, old_power, a, net_powers[SEARCH_DEPTH]);
				if (a) { more_power = a; perturbed = true; }
				perturbate_count = perturbate;
			}

// A negative new power indicates the middle primes are out of balance (see above).

			new_power = old_power + more_power;
			if (new_power < 0) {
//GW - is reducing conflict count this much a good idea?
				conflict_count = 1;
				if (score1.get_num_needing_work () == 0) break;
				else continue;
			}
			if (!perturbed && new_power > 0) {
				new_power = self_feed_power (p, old_power, new_power);
				if (new_power < 0) {
					conflict_count = 1;
					if (score1.get_num_needing_work () == 0) break;
					else continue;
				}
			}
			hist_tried (p, new_power);

// Create a trial small_powers and net_powers for us to evaluate

			memcpy (trial_small_powers+WAC_A_MOLE_LIMIT, small_powers+WAC_A_MOLE_LIMIT, NUM_SEMI_SMALL_PRIMES*sizeof (unsigned char));
			small_prime_powers *src_net_powers = &net_powers[SEARCH_DEPTH];
			if (old_power) {
				sc = sigma_chain_database.get_sigma_chain (p, old_power);
				trial_net_powers.sub (src_net_powers, sc->get_small_powers ());
				src_net_powers = &trial_net_powers;
			}
			if (new_power) {
				sc = prime_database.carefully_get_sigma_chain (p, new_power);
				// A move past the chain database (usually after a kick raised p) is skipped rather than ending the run
				if (sc == NULL) {
					if (score1.get_num_needing_work () == 0) break;
					else continue;
				}
				trial_net_powers.add (src_net_powers, sc->get_small_powers ());
			}
			if (OVERFLOW_CHECK && !perturbed) check_move (p, old_power, new_power, net_powers[SEARCH_DEPTH]);

			// Score the changed power.  Negatively adjust the score if the next fix would undo the power change we just made.
			trial_moved = p, trial_moved_power = new_power;
			semis_changed = work_on_semis (trial_small_powers, &trial_net_powers, semis_locked_list);
			trial_moved = (ID) -1;
			score2.score_it (&trial_net_powers);
			adjusted_score2 = score2.get_score () + semis_changed;
			if (BROKEN_WEIGHT) adjusted_score2 += BROKEN_WEIGHT * (int) _mm_popcnt_u64 (score2.get_needs_work_mask () & ~base_need);
			int	cs_new = 0;
			if (CONFLICT_WEIGHT || CONFLICT_STATS) {	// The trial's powers: p changed, and the semis work_on_semis changed
				unsigned char trial_powers[MAX_SMALL_PRIMES];
				memcpy (trial_powers, small_powers, WAC_A_MOLE_LIMIT);
				memcpy (trial_powers+WAC_A_MOLE_LIMIT, trial_small_powers+WAC_A_MOLE_LIMIT, NUM_SEMI_SMALL_PRIMES);
				trial_powers[p] = (unsigned char) new_power;
				int	conflicts = medium_conflicts (trial_powers);
				if (CONFLICT_WEIGHT) adjusted_score2 += CONFLICT_WEIGHT * conflicts;
				if (CONFLICT_STATS) {
					for (int w = 0; w < (MAX_PRIME_DATABASE_SIZE+63)/64; w++)
						cs_new += (int) __popcnt64 (medium_track.dirty[w] & ~cs_base_dirty[w]);
					cstats.trials++;
					cstats.trials_clean += cs_new == 0;
					if (cs_trials++ == 0) cstats.trial_steps++;
				}
			}
			if (MUST_FIX_SELF) {
				if (trial_net_powers.get (p) != 0) adjusted_score2 += 177;
			} else {
				if (trial_net_powers.get (p) == -more_power) adjusted_score2 += 177;
			}

			use_it = FALSE;
			// Force using a perturbation
			if (perturbate_count == 0) {
				use_it = TRUE;
				perturbate_count = perturbate;
			}
			// BestOf: keep the best of BEST_OF trials; take it once BEST_OF are scored (or no other primes are left), unless it is
			// horribly worse, then keep scoring single trials until the best so far is acceptable
			else if (BEST_OF) {
				if (!best_valid || adjusted_score2 < best_adj) {
					best_valid = true, best_adj = adjusted_score2, best_p = p, best_new_power = new_power;
					best_semis_changed = semis_changed;
					memcpy (best_semis+WAC_A_MOLE_LIMIT, trial_small_powers+WAC_A_MOLE_LIMIT, NUM_SEMI_SMALL_PRIMES*sizeof (unsigned char));
					best_net = trial_net_powers;
					best_score = score2;
				}
				if (++best_tries < BEST_OF && score1.get_num_needing_work () != 0) continue;
				if (best_adj - adjusted_score1 > MAX_WORSE_SCORE && score1.get_num_needing_work () != 0) continue;
				break;		// Applied below
			}
			// If there are no other primes to try -- use this change
			else if (score1.get_num_needing_work () == 0)
				use_it = TRUE;
			// Use this change if it is better than the original
			else if (pass < FIRST_BEST_TRIALS) {
				if (adjusted_score2 < adjusted_score1) use_it = TRUE;
			}
			// Use this change on the last pass unless it is horribly worse
			else {
				if (adjusted_score2 - adjusted_score1 <= MAX_WORSE_SCORE) use_it = TRUE;
			}
			if (CONFLICT_STATS) {
				if (use_it) {
					cstats.accepted++;
					cstats.accepted_clean += cs_new == 0;
					cstats.new_conflicts += cs_new;
					if (cs_new && cs_any_clean) cstats.accepted_conflict_clean_tried++;
				}
				if (cs_new == 0 && !cs_any_clean) { cs_any_clean = 1; cstats.steps_any_clean++; }
			}
			if (use_it) {
//GW - we should do another trial power going in the opposite direction (to save memcpys)
				memcpy (small_powers+WAC_A_MOLE_LIMIT, trial_small_powers+WAC_A_MOLE_LIMIT, NUM_SEMI_SMALL_PRIMES*sizeof (unsigned char));
				if (BALANCE_STATS) note_move (trial_net_powers);
				net_powers[SEARCH_DEPTH] = trial_net_powers;
				score1 = score2;
				small_powers[p] = (unsigned char) new_power;
				applied = true;
				break;
			}
		}
		if (BEST_OF && best_valid && !applied) {
			memcpy (small_powers+WAC_A_MOLE_LIMIT, best_semis+WAC_A_MOLE_LIMIT, NUM_SEMI_SMALL_PRIMES*sizeof (unsigned char));
			if (BALANCE_STATS) note_move (best_net);
			net_powers[SEARCH_DEPTH] = best_net;
			score1 = best_score;
			small_powers[best_p] = (unsigned char) best_new_power;
			semis_changed = best_semis_changed;
			applied = true;
		}
		if (applied && score1.get_num_needing_work () < wam_min_need) wam_min_need = score1.get_num_needing_work ();
	}
}

// SelfFeed >= 1: new_power = old + net balances p only if own(new) == own(old).  The other chains generate
// G = new_power - own(old_power) p's; self_feed_tab holds the exponent to use for G.  Returns -1 when G < 0 (no exponent can
// balance p), else the exponent (the legacy new_power when the table has none, or when it would not move p).
int search_state::self_feed_power (
	ID	p,
	int	old_power,
	int	new_power)
{
	if (!SELF_FEED || !self_feeding_prime[p] || old_power >= SELF_FEED_MAX_POWER) return (new_power);
	int	G = new_power - self_feed_own[p][old_power];
	if (G < 0) return (-1);
	if (G >= SELF_FEED_MAX_POWER) return (new_power);
	int	e = self_feed_tab[p][G];
	if (e < 0 || e == old_power) return (new_power);
	if (e != new_power) ctx->stats.self_feed_changes++;
	return (e);
}

// RefindTrace: how far the small primes' powers are from the MPFN being refound (sum of |difference|)
int search_state::trace_distance ()
{
	int	d = 0;
	for (ID p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++) d += abs ((int) small_powers[p] - (int) ctx->refind_target[p]);
	return (d);
}

// With locking, fix every locked wac-a-mole prime that is out of balance.
void search_state::fix_locked_primes (
	unsigned char *locked_list)
{
	ID	p;
	int	more_power, old_power, new_power;
	sigma_chain *sc;

	for (p = SEARCH_DEPTH+1; p < WAC_A_MOLE_LIMIT; p++) {
		if (p == HYPERPOWER) continue;
		if (!bittst (locked_list, p)) continue;
		more_power = net_powers[SEARCH_DEPTH].get(p);
		if (more_power == 0) continue;
		net_stat (2, p, more_power);
		old_power = small_powers[p];
		if (old_power) {
			sc = sigma_chain_database.get_sigma_chain (p, old_power);
			net_powers[SEARCH_DEPTH].sub (sc->get_small_powers ());
		}
		new_power = old_power + more_power;
		if (new_power > 0) new_power = self_feed_power (p, old_power, new_power);	// -1: no exponent balances p
		if (new_power <= 0)
			new_power = 0;
		else {
			sc = prime_database.carefully_get_sigma_chain (p, new_power);
			if (sc == NULL) new_power = 0;
			else net_powers[SEARCH_DEPTH].add (sc->get_small_powers ());
		}
		small_powers[p] = (unsigned char) new_power;
	}
}


//
// Main entry point.  This starts the whole process
//

// The skip and overflow diagnostics (end of -r, and of a search with OverflowCheck=1)
static void print_diagnostics (search_stats &st)
{
	bool any_missing = false;
	for (int p = 0; p < NUM_SMALL_PRIMES; p++)
		for (int e = 0; e < 64; e++) {
			long long n = missing_chain[p][e];
			if (!n) continue;
			if (!any_missing) std::cout << "Sigma chains wanted but missing (prime^power:times):";
			any_missing = true;
			std::cout << ' ' << prime_database.get_prime_string ((ID) p) << '^' << e << ':' << n;
		}
	if (any_missing) std::cout << '\n';
	if (OVERFLOW_CHECK) std::cout << "Overflowing moves: " << st.moves_overflowed << " of " << st.moves_checked << '\n';
	for (int kind = 0; kind < DIAG_KINDS; kind++) {
		bool any = false;
		for (int p = 0; p < NUM_SMALL_PRIMES; p++) {
			diag_count &d = diag_counts[kind][p];
			if (!d.n) continue;
			if (!any) std::cout << (kind == DIAG_SKIP ? "Leaves skipped, by prime (net range):" : kind == DIAG_OVERFLOW ? "Overflowing moves, by prime (net range):"
						: "Overflowing semi fixes, by prime (net range):");
			any = true;
			std::cout << ' ' << prime_database.get_prime_string ((ID) p) << ':' << d.n << " (" << d.lo << ".." << d.hi << ')';
		}
		if (any) std::cout << '\n';
	}
}

#ifdef _WIN32
// A crash prints the faulting thread's stack (function, file and line when mpfn.pdb is next to mpfn.exe) before exiting
#include <dbghelp.h>
#pragma comment (lib, "dbghelp.lib")
static LONG WINAPI crash_handler (EXCEPTION_POINTERS *ep)
{
	static std::atomic<int> once{0};
	if (once++) return (EXCEPTION_EXECUTE_HANDLER);
	HANDLE proc = GetCurrentProcess ();
	SymSetOptions (SYMOPT_LOAD_LINES | SYMOPT_UNDNAME);
	SymInitialize (proc, NULL, TRUE);
	fprintf (stderr, "\nCrash: exception 0x%08lx at %p\n", ep->ExceptionRecord->ExceptionCode, ep->ExceptionRecord->ExceptionAddress);
	CONTEXT ctx = *ep->ContextRecord;
	STACKFRAME64 sf = {};
	sf.AddrPC.Offset = ctx.Rip; sf.AddrPC.Mode = AddrModeFlat;
	sf.AddrFrame.Offset = ctx.Rbp; sf.AddrFrame.Mode = AddrModeFlat;
	sf.AddrStack.Offset = ctx.Rsp; sf.AddrStack.Mode = AddrModeFlat;
	for (int i = 0; i < 32 && StackWalk64 (IMAGE_FILE_MACHINE_AMD64, proc, GetCurrentThread (), &sf, &ctx, NULL,
						 SymFunctionTableAccess64, SymGetModuleBase64, NULL); i++) {
		char buf[sizeof (SYMBOL_INFO) + 256];
		SYMBOL_INFO *sym = (SYMBOL_INFO *) buf;
		sym->SizeOfStruct = sizeof (SYMBOL_INFO); sym->MaxNameLen = 255;
		DWORD64 disp = 0; DWORD ldisp = 0; IMAGEHLP_LINE64 line = {}; line.SizeOfStruct = sizeof (line);
		const char *name = SymFromAddr (proc, sf.AddrPC.Offset, &disp, sym) ? sym->Name : "?";
		if (SymGetLineFromAddr64 (proc, sf.AddrPC.Offset, &ldisp, &line)) fprintf (stderr, "  %s  %s:%lu\n", name, line.FileName, line.LineNumber);
		else fprintf (stderr, "  %s  +0x%llx\n", name, (unsigned long long) disp);
	}
	fflush (stderr);
	return (EXCEPTION_EXECUTE_HANDLER);
}
#endif

int __cdecl main (int argc, char *argv[])
{
#ifdef _WIN32
	SetUnhandledExceptionFilter (crash_handler);
#endif
	int	verifying, refinding, charting, effective, effective_table, print_layout_only, write_chains = 0, misses;
	int	i, pow2, pow2end, argnum;

// Process the command line

	verifying = refinding = charting = effective = effective_table = print_layout_only = 0;
	pow2 = 507;
	pow2end = 999;
	argnum = 1;
	if (argc > 1 && argv[1][0] == '-') {
		if (argv[1][1] == 'v') verifying = 1;
		if (argv[1][1] == 'r') refinding = 1;
		if (argv[1][1] == 'c') charting = 1;
		if (argv[1][1] == 'e') effective = 1;
		if (argv[1][1] == 't') effective_table = 1;
		if (argv[1][1] == 'L') print_layout_only = 1;
		if (argv[1][1] == 'C') write_chains = 1;
		argnum++;
	}
	if (argc > argnum) pow2 = atoi (argv[argnum++]);
	if (argc > argnum) pow2end = atoi (argv[argnum++]);
	if (argc > argnum) main_context.start_pow3 = atoi (argv[argnum++]);	// a crude way to continue an interrupted search
	if (pow2 > pow2end) pow2end = pow2;

// Get the options

	SEARCH_DEPTH = IniGetInt (INI_FILE, "SearchDepth", SEARCH_DEPTH);
	if (SEARCH_DEPTH < 1 || SEARCH_DEPTH > MAX_SEARCH_DEPTH) {
		std::cout << "SearchDepth must be between 1 and " << MAX_SEARCH_DEPTH << "\n";
		return (1);
	}

// The small-prime layout decides the small primes' IDs, so it comes before anything uses the prime database

	IniGetString (INI_FILE, "Layout", LAYOUT_FILE, sizeof (LAYOUT_FILE), "");
	IniGetString (INI_FILE, "SubstFile", SUBST_FILE, sizeof (SUBST_FILE), "subst.db");
	init_layout ();
	prime_database.add_small_primes ();
	if (SEARCH_DEPTH + 1 >= WAC_A_MOLE_LIMIT) {
		std::cout << "SearchDepth " << SEARCH_DEPTH << " leaves no wac-a-mole primes in the layout\n";
		return (1);
	}
	if (print_layout_only) {		// -L: print the small-prime layout
		print_layout (std::cout);
		return (0);
	}
	if (write_chains) {			// -C file: write the chain database built for the layout (from "chains") to file
		if (argc <= 2 || !text_reader::read_file ("chains", raw_chains)) { std::cout << "usage: mpfn -C file (reads chains)\n"; return (1); }
		raw_chains.erase (std::remove (raw_chains.begin (), raw_chains.end (), '\r'), raw_chains.end ());
		std::ofstream out (argv[2], std::ios::binary);
		out << chainbuild::build_database (raw_chains, 0);
		return (out ? 0 : 1);
	}
	STRATEGY = IniGetInt (INI_FILE, "Strategy", 1);
	if (STRATEGY < 1 || STRATEGY > 4) {
		std::cout << "Strategy must be between 1 and 4\n";
		return (1);
	}
	HEURISTICS_BEFORE_PREP = IniGetInt (INI_FILE, "EarlyHeuristics", 1);
	{	// The per-prime box pruning (DefaultPrune, PruneN, PruneNLo, PruneNHi) is gone; say so rather than silently ignore it
		char	value[20];
		bool	old = false;
		const char *suffix[3] = {"", "Lo", "Hi"};
		for (int j = 0; j < 3 && !old; j++) {
			char	str[24];
			sprintf (str, "DefaultPrune%s", suffix[j]);
			IniGetString (INI_FILE, str, value, sizeof (value), NULL);
			if (value[0]) old = true;
			for (i = 1; i <= MAX_SEARCH_DEPTH + 1 && !old; i++) {
				sprintf (str, "Prune%d%s", i, suffix[j]);
				IniGetString (INI_FILE, str, value, sizeof (value), NULL);
				if (value[0]) old = true;
			}
		}
		if (old) std::cout << "Note: DefaultPrune and PruneN are no longer used; pruning is set by ZPrune1..ZPrune" << SEARCH_DEPTH << " (default 99.9)\n";
	}
	for (i = 1; i <= SEARCH_DEPTH; i++) {
		char	str[20], value[20];
		sprintf (str, "ZPrune%d", i);
		IniGetString (INI_FILE, str, value, sizeof (value), NULL);
		ZPRUNE_COVERAGE[i] = value[0] ? (float) atof (value) : 99.9f;	// Levels left out keep 99.9% (|z| <= 3.29 at depth 1)
	}
	for (i = 1; i <= SEARCH_DEPTH; i++) {
		if (ZPRUNE_COVERAGE[i] <= 0.0f || ZPRUNE_COVERAGE[i] >= 100.0f) { std::cout << "ZPrune values must be between 0 and 100\n"; return (1); }
		ZPRUNE_R2[i] = (float) chi2_quantile (ZPRUNE_COVERAGE[i] / 100.0, i);
	}
	{	char	value[20];
		IniGetString (INI_FILE, "ZPruneLeafMin", value, sizeof (value), NULL);
		if (value[0]) {
			ZPRUNE_LEAF_MIN = (float) atof (value);
			if (ZPRUNE_LEAF_MIN <= 0.0f || ZPRUNE_LEAF_MIN >= ZPRUNE_COVERAGE[SEARCH_DEPTH]) {
				std::cout << "ZPruneLeafMin must be between 0 and ZPrune" << SEARCH_DEPTH << "\n";
				return (1);
			}
			ZPRUNE_LEAF_MIN_R2 = (float) chi2_quantile (ZPRUNE_LEAF_MIN / 100.0, SEARCH_DEPTH);
		}
	}
	PRUNE_STATS = IniGetInt (INI_FILE, "PruneStats", 0);
	MEDIUM_COUNTS = IniGetInt (INI_FILE, "MediumCounts", 1);
	MEDIUM_COUNTS_CHECK = IniGetInt (INI_FILE, "MediumCountsCheck", 0);
	CONFLICT_WEIGHT = IniGetInt (INI_FILE, "ConflictWeight", 0);
	BEST_OF = IniGetInt (INI_FILE, "BestOf", 0);
	BROKEN_WEIGHT = IniGetInt (INI_FILE, "BrokenWeight", 0);
	LEAF_SAMPLE = IniGetInt (INI_FILE, "LeafSample", 0);
	BALANCE_STATS = IniGetInt (INI_FILE, "BalanceStats", 0);
	REPAIR_NOW = IniGetInt (INI_FILE, "RepairNow", 0);
	CONFLICT_STATS = IniGetInt (INI_FILE, "ConflictStats", 0);
	IniGetString (INI_FILE, "HistogramFile", HISTOGRAM_FILE, sizeof (HISTOGRAM_FILE), "");
	BUILD_CHAINS = IniGetInt (INI_FILE, "BuildChains", 0);
	UNPACKED_START = (verifying || charting) ? 0 : IniGetInt (INI_FILE, "UnpackedStart", 0);
	if (LAYOUT_FILE[0] && !UNPACKED_START && !verifying && !charting && !effective_table) {
		// A compact layout's fields for 2 and the search primes are sized for wac-a-mole, not for the search tree
		std::cout << "Layout= needs UnpackedStart=1\n";
		return (1);
	}
	NET_HISTOGRAM_EVERY = IniGetInt (INI_FILE, "NetHistogramEvery", 64);
	if (NET_HISTOGRAM_EVERY < 1) NET_HISTOGRAM_EVERY = 1;
	if (HISTOGRAM_FILE[0] && !MEDIUM_COUNTS) { std::cout << "HistogramFile needs MediumCounts=1\n"; return (1); }
	if (CONFLICT_WEIGHT || REPAIR_NOW || CONFLICT_STATS) MEDIUM_COUNTS = 1;
	CONTINUE_AFTER_BALANCE = IniGetInt (INI_FILE, "ContinueAfterBalance", 0);
	SEMI_SETTLE_COUNT = IniGetInt (INI_FILE, "SemiSettleCount", SEMI_SETTLE_COUNT);
	SETTLE_COUNT = IniGetInt (INI_FILE, "SettleCount", SETTLE_COUNT);
	BIG_SETTLE_COUNT = IniGetInt (INI_FILE, "BigSettleCount", BIG_SETTLE_COUNT);
	CONFLICT_CHECK_COUNT = IniGetInt (INI_FILE, "ConflictCheckCount", CONFLICT_CHECK_COUNT);
	PERTURBATE = IniGetInt (INI_FILE, "Perturbate", PERTURBATE);
	PERTURBATE_LOW = IniGetInt (INI_FILE, "PerturbateLow", 13);
	PERTURBATE_LOW_LIMIT = IniGetInt (INI_FILE, "PerturbateLowLimit", 180);
	PERTURBATE_AFTER = IniGetInt (INI_FILE, "PerturbateAfter", 0);
	UNIT_WINDOW = IniGetInt (INI_FILE, "UnitWindow", 256);
	if (UNIT_WINDOW < 1) UNIT_WINDOW = 1;
	PERTURBATE_AMOUNT = IniGetInt (INI_FILE, "PerturbateAmount", 3);
	PERTURBATE_GUARD = IniGetInt (INI_FILE, "PerturbateGuard", 1);
	OVERFLOW_CHECK = IniGetInt (INI_FILE, "OverflowCheck", 0);
	FIRST_BEST_TRIALS = IniGetInt (INI_FILE, "FirstBestTrials", 3);
	MAX_WORSE_SCORE = IniGetInt (INI_FILE, "MaxWorseScore", 10);
	MUST_FIX_SELF = IniGetInt (INI_FILE, "MustFixSelf", 0);
	SELF_FEED = IniGetInt (INI_FILE, "SelfFeed", 0);
	MOLE_WEIGHT = IniGetInt (INI_FILE, "MoleWeight", SEARCH_DEPTH <= 7 ? 2 : 1);
	SEARCH_SCALE = IniGetInt (INI_FILE, "SearchScale", 100);
	main_context.refind_trace = IniGetInt (INI_FILE, "RefindTrace", 0) != 0;
	SEARCH_LOOPS = IniGetInt (INI_FILE, "SearchLoops", 1);
	LINEAR_PASSES = IniGetInt (INI_FILE, "LinearPasses", 2);
	LINEAR_HYPERPOWER = IniGetInt (INI_FILE, "LinearHyperpower", 0);
	if (!refinding) ONLY_POW3 = IniGetInt (INI_FILE, "OnlyPow3", 0);
	HYPERPOWER = IniGetInt (INI_FILE, "Hyperpower", 0);
	HYPERPOWER_INC = IniGetInt (INI_FILE, "HyperpowerIncrement", 3);
	HYPERPOWER_VAL = IniGetInt (INI_FILE, "HyperpowerValue", 0);
	HYPERPOWER_TRIGGER_VAL = IniGetInt (INI_FILE, "HyperpowerTrigger", 0);
	RANDOM_SEED = IniGetInt (INI_FILE, "RandomSeed", 0);
	STATS = IniGetInt (INI_FILE, "Stats", 10000);
	{ char buf3[20]; IniGetString (INI_FILE, "HeuristicWindow", buf3, sizeof (buf3), "2.0"); HEURISTIC_WINDOW = (float) atof (buf3); }
	{	// SearchWeights=w3,w5,w7,... : one weight per search prime, replacing the built-in schedule
		char	weights[200];
		IniGetString (INI_FILE, "SearchWeights", weights, sizeof (weights), "");
		if (weights[0]) {
			char	*q = weights;
			CUSTOM_SEARCH_WEIGHTS = TRUE;
			for (int p = 1; p <= MAX_SEARCH_DEPTH && *q; p++) {
				SEARCH_WEIGHTS[p] = atoi (q);
				while (*q && *q != ',') q++;
				if (*q == ',') q++;
			}
		} else
			default_search_weights (SEARCH_DEPTH, SEARCH_WEIGHTS);
	}
	COUNT_LEAVES = IniGetInt (INI_FILE, "CountLeaves", 0);
	IniGetString (INI_FILE, "LeafLog", LEAF_LOG, sizeof (LEAF_LOG), "");
	IniGetString (INI_FILE, "NearMissLog", NEAR_MISS_LOG, sizeof (NEAR_MISS_LOG), "");
	IniGetString (INI_FILE, "DataLog", DATA_LOG, sizeof (DATA_LOG), "");
	DATA_TRAJ_SAMPLE = IniGetInt (INI_FILE, "DataTrajSample", DATA_TRAJ_SAMPLE);
	DATA_TRAJ_EVERY = IniGetInt (INI_FILE, "DataTrajEvery", DATA_TRAJ_EVERY);
	NEAR_MISS_MAX = IniGetInt (INI_FILE, "NearMissMax", NEAR_MISS_MAX);
	WEIGHT2 = IniGetInt (INI_FILE, "Weight2", WEIGHT2);
	WEIGHT2_MAX = IniGetInt (INI_FILE, "Weight2Max", WEIGHT2_MAX);
	SCORE_BAND = IniGetInt (INI_FILE, "ScoreBand", 0);
	SCORE_QUAD = IniGetInt (INI_FILE, "ScoreQuad", 0);
	{	char	buf[200];
		IniGetString (INI_FILE, "ScoreZ", buf, sizeof (buf), "0");
		SCORE_Z = (float) atof (buf);
		IniGetString (INI_FILE, "SearchSigma", buf, sizeof (buf), "");
		int p = 0;
		for (char *q = buf; *q && p <= MAX_SEARCH_DEPTH; p++) {
			SEARCH_SIGMA[p] = (float) atof (q);
			while (*q && *q != ',') q++;
			if (*q == ',') q++;
		}
		IniGetString (INI_FILE, "Oscillate", buf, sizeof (buf), "");
		if (buf[0]) sscanf (buf, "%d,%d,%d,%d", &OSC_N, &OSC_M, &OSC_A, &OSC_B);
	}
	build_score_table ();
	{	char	mults[100];
		IniGetString (INI_FILE, "ScoreMultipliers", mults, sizeof (mults), "auto");
		SCORE_AUTO = (strcmp (mults, "auto") == 0);	// "0" or "none" restores the original scoring
		if (SCORE_AUTO) mults[0] = 0;
		for (char *q = mults; *q && NUM_SCORE_MULTIPLIERS < MAX_SCORE_MULTIPLIERS; ) {
			int m = atoi (q), m2 = 0;
			while (*q && *q != ',' && *q != '|') q++;
			if (*q == '|') m2 = atoi (++q);		// "9|10": one target, either multiplier's power for each prime
			if (m >= 2) SCORE_MULTIPLIERS2[NUM_SCORE_MULTIPLIERS] = m2, SCORE_MULTIPLIERS[NUM_SCORE_MULTIPLIERS++] = m;
			while (*q && *q != ',') q++;
			if (*q == ',') q++;
		}
		build_multiplier_tables ();
	}
	BEST_FIRST = IniGetInt (INI_FILE, "BestFirst", 0);
	{ char buf4[20]; IniGetString (INI_FILE, "BestFirstFraction", buf4, sizeof (buf4), "1.0"); BEST_FIRST_FRACTION = (float) atof (buf4); }
	THREADS = IniGetInt (INI_FILE, "Threads", 1);
	if (CONFLICT_STATS && THREADS != 1) { std::cout << "ConflictStats needs Threads=1\n"; return (1); }
	if (THREADS < 1) THREADS = 1;
	SPLIT_DEPTH = IniGetInt (INI_FILE, "SplitDepth", SPLIT_DEPTH);
	if (SPLIT_DEPTH > SEARCH_DEPTH - 1) SPLIT_DEPTH = SEARCH_DEPTH - 1;
	if (SPLIT_DEPTH < 1) THREADS = 1;		// Nothing to split
	if (refinding) {
		SUBST_MIN = 4;
		SUBST_MAX = 13;
	} else {
		SUBST_MIN = IniGetInt (INI_FILE, "MinSubst", SUBST_MIN);
		SUBST_MAX = IniGetInt (INI_FILE, "MaxSubst", SUBST_MAX);
	}
	PRINT3 = IniGetInt (INI_FILE, "Print3", !refinding);
	PRINT5 = IniGetInt (INI_FILE, "Print5", 0);
	PRINT7 = IniGetInt (INI_FILE, "Print7", 0);
	IniGetString (INI_FILE, "LastName", DISCOVERER, 80, "Unknown");

// Init random number generator

	init_randoms ();

// Init other globals

	init_bitset_lookup ();
	init_stdevs ();

// Read the sigma chains database.

	std::cout << "Processing the sigma chains database.\n" << std::flush;
	readSigmaChainsDatabase ();
	build_small_medium_table ();

// Read fitted pruning statistics if requested

	{
		char	heuristics_file[260];
		IniGetString (INI_FILE, "HeuristicsFile", heuristics_file, sizeof (heuristics_file), "");
		if (heuristics_file[0]) {
			if (!readHeuristicsFile (heuristics_file)) return (1);
			std::cout << "Pruning statistics from " << heuristics_file << ".\n";
		}
	}

// Read the substitution database.

	if (!verifying && !charting && SUBST_MIN <= SUBST_MAX) readSubstitutionDatabase ();

// Read the MPFN database.

	if (!verifying && !charting) readMpfnDatabase ();

// Output the searching criteria

	if (!verifying && !charting) {
		std::cout << (HEURISTICS_BEFORE_PREP ? "An early " : "A late ");
		for (i = 0; i < SEARCH_DEPTH; i++) {
			if (i) std::cout << '/';
			std::cout << ZPRUNE_COVERAGE[i+1] << "%";
		}
		std::cout << " sum-of-z^2 (cutoffs";
		for (i = 1; i <= SEARCH_DEPTH; i++) std::cout << ' ' << std::setprecision (3) << ZPRUNE_R2[i];
		if (ZPRUNE_LEAF_MIN > 0.0f)
			std::cout << "; leaves only above " << ZPRUNE_LEAF_MIN << "%, " << ZPRUNE_LEAF_MIN_R2;
		std::cout << std::setprecision (6) << ")";
		if (STRATEGY == 1)
			std::cout << " wac-a-mole";
		else if (STRATEGY == 2)
			std::cout << " first-better-of-" << FIRST_BEST_TRIALS;
		else if (STRATEGY == 3)
			std::cout << " locked medium wac-a-mole";
		else if (STRATEGY == 4)
			std::cout << " locked medium first-better-of-" << FIRST_BEST_TRIALS;
		std::cout << " search (" << SEARCH_DEPTH << " primes).\n";
		std::cout << "Settle count is " << BIG_SETTLE_COUNT << " / " << SEMI_SETTLE_COUNT << " / " << SETTLE_COUNT;
		if (PERTURBATE < SETTLE_COUNT) std::cout << ", perturbations every " << PERTURBATE;
		std::cout << ".\n";
		std::cout << "Conflict check count is " << CONFLICT_CHECK_COUNT << "\n";
		std::cout << "Num small primes is " << NUM_SMALL_PRIMES << ".\n";
		std::cout << "Num wac-a-mole primes is " << WAC_A_MOLE_LIMIT << ".\n";
		if (THREADS > 1) std::cout << "Using " << THREADS << " threads, splitting the search tree at depth " << SPLIT_DEPTH << ".\n";
		if (BEST_FIRST) std::cout << "Best-first: running the best " << 100.0 * BEST_FIRST_FRACTION << "% of each power of 2's leaves.\n";
		if (HYPERPOWER) {
			std::cout << "Hyperpower is " << HYPERPOWER << '^';
			if (HYPERPOWER_VAL) std::cout << HYPERPOWER_VAL;
			else std::cout << '+' << HYPERPOWER_INC;
			std::cout << ".\n";
			HYPERPOWER = prime_database.lookup (HYPERPOWER);
		}
	}

// Pre-compute mask used in score_it with popcnt

	SCORE_MASK = WAC_A_MOLE_LIMIT - 4 >= 64 ? ~0ULL : (1ULL << (WAC_A_MOLE_LIMIT - 4)) - 1;	// IDs 4 .. WAC_A_MOLE_LIMIT-1
	for (i = 4; i < SEARCH_DEPTH+1; i++) SCORE_MASK ^= 1ULL << (i-4);	// Mask out remaining search_depth primes
	if (HYPERPOWER) SCORE_MASK ^= 1ULL << (HYPERPOWER-4);

// Do the operation requested in the command line.

// Logs (searches and refinds)

	std::ofstream leaf_log_file;
	if (LEAF_LOG[0]) {
		leaf_log_file.open (LEAF_LOG);
		if (!leaf_log_file) { std::cout << "Cannot open LeafLog file " << LEAF_LOG << '\n'; return (1); }
		leaf_log_file << leaf_log_header ();
		main_context.leaf_log = &leaf_log_file;
	}
	std::ofstream near_miss_file;
	if (NEAR_MISS_LOG[0]) {
		near_miss_file.open (NEAR_MISS_LOG);
		if (!near_miss_file) { std::cout << "Cannot open NearMissLog file " << NEAR_MISS_LOG << '\n'; return (1); }
		main_context.near_miss = &near_miss_file;
	}
	std::ofstream data_log_file;
	if (DATA_LOG[0]) {
		data_log_file.open (DATA_LOG);
		if (!data_log_file) { std::cout << "Cannot open DataLog file " << DATA_LOG << '\n'; return (1); }
		data_log_file << "# B,two_power,leaf,continue,steps_used,net2,net(search primes...),medium_above_one,mpfn\n"
				 "# T,two_power,leaf,step,moles_out,score,net2,net(search primes...),medium_above_one,semis_out\n"
				 "# E,two_power,leaf,balanced,steps_used,continues\n";
		main_context.data_log = &data_log_file;
	}

	if (effective_table) {		// -t: each 2^k's effective power (what is left to generate after 2's sigma chain)
		for (int k = 1; k <= prime_database.get_sigma_chain_count (0); k++) {
			sigma_chain *sc = prime_database.carefully_get_sigma_chain (0, k);
			if (sc) std::cout << "Effective 2^" << k << ' ' << - sc->get_wide ()->get (0) << '\n';
		}
	} else if (verifying) {
		std::cout << "Verifying the mpfn database.\n" << std::flush;
		verifyMpfnDatabase ();
	} else if (refinding) {
		std::cout << "Refinding the mpfn database.\n" << std::flush;
		refindMpfnDatabase ();
	} else if (charting) {
		std::cout << "Charting the mpfn database.\n" << std::flush;
		chartMpfnDatabase ();
	} else {
		int	orig_hyperpower = HYPERPOWER;
		SEARCHING = TRUE;
		if (effective)
			std::cout << "Searching for MPFNs from effective 2^" << pow2 << " to 2^" << pow2end << ".\n" << std::flush;
		else
			std::cout << "Searching for MPFNs from 2^" << pow2 << " to 2^" << pow2end << ".\n" << std::flush;
		// The effective power of each 2^k (0 = no chain), from the full database before BuildChains=2 replaces it
		std::vector<int> effective_powers;
		for (int k = 0; k <= prime_database.get_sigma_chain_count (0); k++) {
			sigma_chain *sc = k ? prime_database.carefully_get_sigma_chain (0, k) : NULL;
			effective_powers.push_back (sc ? - sc->get_wide ()->get (0) : 0);
		}
		for (i = pow2, misses = 0; ; i++) {
			if (effective) {
				int	effpow;
				// Skip a power of 2 with no chain (2^486 is the first); stop only after a long run of them (past the database's end)
				effpow = i < (int) effective_powers.size () ? effective_powers[i] : 0;
				if (effpow == 0) { if (++misses >= 100) break; continue; }
				misses = 0;
				if (effpow < pow2 || effpow > pow2end) continue;
			} else {
				if (i > pow2end) break;
			}
			if (BUILD_CHAINS == 2) reloadDatabasesForPowerOfTwo (i);
			std::cout << "Searching for MPFNs of 2^" << i << '\n';

// Do the simple case where we are not iterating through many hyperpower values

			if (orig_hyperpower != 1) {
				search_stats before = main_context.stats;
				searchForMpfn (i);
				printSearchSummary ("2^" + std::to_string (i), before, main_context.stats);
				if (HISTOGRAM_FILE[0]) hist_write (i, i < (int) effective_powers.size () ? effective_powers[i] : 0);
				continue;
			}

// Iterate through hyperpower values for primes 29 and above.  Move to next prime when two consecutive hyperpower increments yield no solutions.

			for (HYPERPOWER = 9; HYPERPOWER < NUM_SMALL_PRIMES; HYPERPOWER++) {
				int	consecutive_no_good;
				consecutive_no_good = 0;
				for (HYPERPOWER_INC = 2; consecutive_no_good < 2; HYPERPOWER_INC++) {
					std::cout << "Hyperpower is " << prime_database.get_prime_string(HYPERPOWER) << "^+" << HYPERPOWER_INC << '\n';
					main_context.stats.total_good = 0;
					searchForMpfn (i);
					if (main_context.stats.total_good == 0) consecutive_no_good++;
					else consecutive_no_good = 0;
				}
			}
		}
		printSearchSummary ("Search", search_stats (), main_context.stats);
		print_diagnostics (main_context.stats);
	}
	return (0);
}

// Print how many wac-a-mole runs between two snapshots of the statistics balanced the small and medium primes
void printSearchSummary (
	const std::string &what,
	const search_stats &before,
	const search_stats &after)
{
	long long runs = after.runs - before.runs;
	long long balanced = after.balanced - before.balanced;
	std::cout << what << " summary: " << runs << " wac-a-mole runs, " << balanced << " balanced the middle primes";
	if (runs) {		// Format separately so std::cout keeps its default precision
		std::ostringstream pct;
		pct << std::fixed << std::setprecision (2) << 100.0 * balanced / runs;
		std::cout << " (" << pct.str () << "%)";
	}
	std::cout << ", " << after.winners - before.winners << " MPFNs (" << after.subst_winners - before.subst_winners
		  << " by substitution)";
	if (after.false_winners != before.false_winners)
		std::cout << "; " << after.false_winners - before.false_winners << " false MPFNs rejected (overflowed fields)";
	std::cout << ".\n" << std::flush;
	if (BALANCE_STATS) {
		long long nb = 0;
		for (int d = 0; d < BAL_BINS; d++) nb += after.balance_deficit[d] - before.balance_deficit[d];
		std::cout << what << " balance: deficits of the balanced runs 0.." << BAL_BINS-2 << "/" << BAL_BINS-1 << "+";
		for (int d = 0; d < BAL_BINS; d++) std::cout << (d ? "/" : " ") << after.balance_deficit[d] - before.balance_deficit[d];
		std::ostringstream mean;
		mean << std::fixed << std::setprecision (2) << (nb ? (double) (after.balance_deficit_sum - before.balance_deficit_sum) / nb : 0.0);
		std::cout << " (mean " << mean.str () << ", by prime";
		for (ID q = 0; q <= SEARCH_DEPTH; q++) {
			std::ostringstream m;
			m << std::fixed << std::setprecision (2) << (nb ? (double) (after.balance_neg[q] - before.balance_neg[q]) / nb : 0.0);
			std::cout << ' ' << prime_database.get_prime_string (q) << ':' << m.str ();
		}
		std::cout << "); runs by fewest primes out of balance 0/1/2/3/4/5+";
		for (int d = 0; d < 6; d++) std::cout << (d ? "/" : " ") << after.min_need[d] - before.min_need[d];
		long long nm = after.moves - before.moves;
		std::cout << "; per move (mean |change|, rms) of";
		for (ID q = 0; q <= SEARCH_DEPTH; q++) {
			std::ostringstream m;
			m << std::fixed << std::setprecision (3) << (nm ? (double) (after.move_abs[q] - before.move_abs[q]) / nm : 0.0) << ','
			  << (nm ? sqrt ((double) (after.move_sq[q] - before.move_sq[q]) / nm) : 0.0);
			std::cout << ' ' << prime_database.get_prime_string (q) << ':' << m.str ();
		}
		std::cout << " (" << nm << " moves)\n" << std::flush;
	}
	if (CONTINUE_AFTER_BALANCE)
		std::cout << what << " continuing: " << after.rebalanced - before.rebalanced << " more balanced states ("
			  << after.rebalance_repeats - before.rebalance_repeats << " repeats), "
			  << after.rebalance_winners - before.rebalance_winners << " MPFNs from them\n" << std::flush;
	if (PRUNE_STATS) {
		std::cout << what << " pruning: kept/tested by depth";
		for (int d = 1; d <= SEARCH_DEPTH; d++) std::cout << ' ' << after.kept[d] - before.kept[d] << '/' << after.tested[d] - before.tested[d];
		unsigned long long t = after.traverse_ticks - before.traverse_ticks, l = after.leaf_ticks - before.leaf_ticks;
		std::ostringstream pct;
		pct << std::fixed << std::setprecision (1) << (t + l ? 100.0 * t / (t + l) : 0.0);
		unsigned long long w = after.woq_ticks - before.woq_ticks;
		std::ostringstream wpct;
		wpct << std::fixed << std::setprecision (1) << (l ? 100.0 * w / l : 0.0);
		unsigned long long sm = after.semi_ticks - before.semi_ticks;
		std::ostringstream spct;
		spct << std::fixed << std::setprecision (1) << (l ? 100.0 * sm / l : 0.0);
		std::cout << "; tree walk " << pct.str () << "% of CPU (" << t / 1000000 << "M ticks), leaves " << l / 1000000 << "M ticks"
			  << " (medium-prime checks " << wpct.str () << "%, semi fixes " << spct.str () << "%)";
		if (UNPACKED_START)
			std::cout << "; packed " << after.pack_leaves - before.pack_leaves << " leaves, " << after.pack_corrected - before.pack_corrected
				  << " corrected (" << after.pack_corrections - before.pack_corrections << " corrections), "
				  << after.pack_skipped - before.pack_skipped << " skipped";
		if (after.kicks != before.kicks)
			std::cout << "; kicks " << after.kicks_done - before.kicks_done << " of " << after.kicks - before.kicks
				  << " (" << after.kicks_guarded - before.kicks_guarded << " guarded)";
		if (OVERFLOW_CHECK)
			std::cout << "; overflowing moves " << after.moves_overflowed - before.moves_overflowed << " of " << after.moves_checked - before.moves_checked;
		if (SELF_FEED) std::cout << "; self-feed moves changed " << after.self_feed_changes - before.self_feed_changes;
		if (after.nets_at_limit != before.nets_at_limit)
			std::cout << "; nets at a field limit " << after.nets_at_limit - before.nets_at_limit << " ("
				  << after.nets_wrapped - before.nets_wrapped << " wrapped)";
		if (after.nets_wrap_missed != before.nets_wrap_missed)
			std::cout << "; wraps found by a missing chain " << after.nets_wrap_missed - before.nets_wrap_missed;
		std::cout << '\n' << std::flush;
	}
}

// readHeuristicsFile
//
// Read fitted pruning statistics (see heuristic_stats).  Lines are "depth prime pow2 mean sd"; every (depth, prime) must
// list the same pow2 values.  Returns FALSE on error.

int readHeuristicsFile (
	const char *filename)
{
	std::ifstream f (filename);
	char	line[256];
	int	rows[MAX_SEARCH_DEPTH+1][MAX_SEARCH_DEPTH+1] = {{0}};

	if (!f) { std::cout << "Cannot open heuristics file " << filename << '\n'; return (FALSE); }
	while (f.getline (line, sizeof (line))) {
		int	depth, prime, pow2;
		float	mean, sd;
		if (line[0] == '#' || line[0] == 0) continue;
		if (sscanf (line, "%d %d %d %f %f", &depth, &prime, &pow2, &mean, &sd) != 5) {
			std::cout << "Bad line in " << filename << ": " << line << '\n';
			return (FALSE);
		}
		ID p = prime_database.lookup (prime);
		if (depth < 1 || depth > MAX_SEARCH_DEPTH || p < 1 || p > depth) continue;
		int k = rows[depth][p]++;
		if (k >= MAX_FIT_KNOTS) { std::cout << "Too many rows for depth " << depth << " prime " << prime << '\n'; return (FALSE); }
		if (depth == 1) FIT_KNOTS[k] = pow2, FIT_NUM_KNOTS = k + 1;
		else if (k >= FIT_NUM_KNOTS || FIT_KNOTS[k] != pow2) {
			std::cout << "Depth " << depth << " prime " << prime << " does not use the same pow2 values as depth 1\n";
			return (FALSE);
		}
		FIT_MEAN[depth][p][k] = mean;
		FIT_SD[depth][p][k] = sd;
	}
	for (int depth = 1; depth <= SEARCH_DEPTH; depth++)
		for (ID p = 1; p <= depth; p++)
			if (rows[depth][p] != FIT_NUM_KNOTS) {
				std::cout << "Heuristics file has no complete table for depth " << depth << " prime "
					  << prime_database.get_prime_string (p) << '\n';
				return (FALSE);
			}
	FITTED_HEURISTICS = TRUE;
	return (TRUE);
}

// BuildChains=2: rebuild the sigma chains database keeping only 2^power_of_two's chain, and everything made from it
void reloadDatabasesForPowerOfTwo (
	int	power_of_two)
{
	for (int i = 0; i < SUBST_HASH_SIZE; i++) {
		while (subst_hash[i] != NULL) {
			SPTR next = subst_hash[i]->next;
			free (subst_hash[i]);
			subst_hash[i] = next;
		}
	}
	sigma_chain_database.reset ();
	prime_database.reset_to_small_primes ();
	big_prime_database.reset ();
	free_list_buffers ();
	memset (num_mediums, 0, sizeof (num_mediums));
	invalidate_medium_counts ();
	readSigmaChainsDatabase (power_of_two);
	build_small_medium_table ();
	if (SUBST_MIN <= SUBST_MAX) readSubstitutionDatabase (true);
}

// readSigmaChainsDatabase
//
// Read the text database that contains the list of sigma chains.
// A sample entry from the database looks like this:
//	Sigma(2,22) = 2^5.3^3.11.19.47
//	Big factors: 151.197.178481

void readSigmaChainsDatabase (
	int	power_of_two)			// BuildChains: keep only this power of two's chain (0 = all)
{
	ID	id;
	std::string contents;
	if (BUILD_CHAINS) {
		if (raw_chains.empty ()) {
			if (!text_reader::read_file ("chains", raw_chains)) { std::cout << "\nCannot open chains\n"; exit (1); }
			raw_chains.erase (std::remove (raw_chains.begin (), raw_chains.end (), '\r'), raw_chains.end ());
		}
		contents = chainbuild::build_database (raw_chains, power_of_two);
	} else if (LAYOUT_FILE[0]) {
		std::cout << "\nLayout= needs BuildChains=1 or 2 (the chain database is built for the layout's small primes)\n"; exit (1);
	} else if (!text_reader::read_file ("chains168.db", contents)) {
		std::cout << "\nCannot open chains168.db\n"; exit (1);
	}
	text_reader f (contents.data (), contents.size ());

// Construct a new sigma chain object

	for (id = 1; id < NUM_SMALL_PRIMES; id++) {
		sigma_chain *sc = new sigma_chain (id, 0);
		sigma_chain_database.add (sc);
		sc->list_complete ();
 	}

// Loop until entire database is processed

	for ( ; ; ) {
		char	line[2048];
		char	sc_prime[80];
		int16_t sc_power;
		ID	sc_prime_id;

// Process a line - it should be a sigma line.  For example:
//	Sigma(2,22): 2^5.3^3.11.19.47

		f.get (line, sizeof (line), '(');
		if (f.eof ()) break;
		f.ignore ();
		f.get (sc_prime, sizeof (sc_prime), ',');
		f.ignore ();
		f >> sc_power;

// Construct a new sigma chain object

		sc_prime_id = prime_database.add (sc_prime);
		sigma_chain *sc = new sigma_chain (sc_prime_id, sc_power);
		sigma_chain_database.add (sc);

// Process the small factors (the rest of the Sigma line).
//	Sig(2,22): 2^5.3^3.11.19.47

		f.get (line, sizeof (line), ':');
		f.ignore ();
		eatwhite (f);
		for ( ; ; ) {
			int	prime;
			int16_t power;
			f >> prime;
			if (f.peek () == '^') {
				f.ignore ();
				f >> power;
			} else
				power = 1;
			sc->add_small (prime_database.add (prime), power);
			if (f.peek () != '.') break;
			f.ignore ();
		}
		f.getline (line, sizeof (line));

// Process an optional medium-sized factors line.  For example:
//	Med: 151.197.178481

		if (f.peek () == 'M') {
			f.get (line, sizeof (line), ':');
			f.ignore ();
			eatwhite (f);
			for ( ; ; ) {
				char *linep;

				linep = line;
				while (isdigit (f.peek ())) *linep++ = f.get ();
				*linep = 0;
				sc->add_medium (prime_database.add (line));
				if (f.peek () != '.') break;
				f.ignore ();
			}
			f.getline (line, sizeof (line));
		}
		if (sc_power == 1)
			num_mediums[sc_prime_id] = sc->get_num_medium ();

// Process an optional big-sized factors line.  For example:
//	Big: 151197178481

		if (f.peek () == 'B') {
			f.get (line, sizeof (line), ':');
			f.ignore ();
			eatwhite (f);
			for ( ; ; ) {
				char *linep;

				linep = line;
				while (isdigit (f.peek ())) *linep++ = f.get ();
				*linep = 0;
				sc->add_large (big_prime_database.add (line));
				if (f.peek () != '.') break;
				f.ignore ();
			}
			f.getline (line, sizeof (line));
		}

// Done with this sigma chain

		sc->list_complete ();
	}
	sigma_chain_database.adding_complete ();

// SelfFeed: how many p's each small prime's chains feed back into p
	for (id = 1; id < NUM_SMALL_PRIMES; id++) {
		self_feeding_prime[id] = false;
		self_feed_own[id][0] = 0;
		// A chain starts its own prime's field at -e (setInitial) and get() includes the field's zero point, so the chain's
		// own-prime count is get() + e - zero.  Take the zero point from sigma(p^1), which never feeds p.
		sigma_chain *sc1 = prime_database.carefully_get_sigma_chain (id, 1);
		int zero = sc1 ? sc1->get_small_powers ()->get (id) + 1 : 0;
		for (int e = 1; e < SELF_FEED_MAX_POWER; e++) {
			sigma_chain *sc = prime_database.carefully_get_sigma_chain (id, e);
			self_feed_own[id][e] = (sc && sc1) ? (int16_t) (sc->get_small_powers ()->get (id) + e - zero) : -1;
			if (self_feed_own[id][e] > 0) self_feeding_prime[id] = true;
		}

// SelfFeed >= 1: for each G, the exponents e (smallest first) with e - own(e) == G; mode 1 takes the first, mode 2 the
// first alternate, mode 3 the second alternate (each falling back to the previous mode when there is none).
		for (int G = 0; G < SELF_FEED_MAX_POWER; G++) {
			int	list[SELF_FEED_MAX_POWER], n = 0;
			for (int e = 0; e < SELF_FEED_MAX_POWER; e++)
				if (self_feed_own[id][e] >= 0 && e - self_feed_own[id][e] == G) list[n++] = e;
			int	pick = SELF_FEED >= 3 ? 2 : SELF_FEED == 2 ? 1 : 0;
			if (pick >= n) pick = n - 1;
			self_feed_tab[id][G] = (int8_t) (n ? list[pick] : -1);
		}
	}

// For all medium primes we actually keep track of the differences in sigma chains.
// That is, sigma(501,3) contains the sigma chain for 501^3 minus three times sigma chain for 501^1
// Construct the differences now.

	for (id = NUM_SMALL_PRIMES; id < prime_database.get_num_ids (); id++) {
		sigma_chain *sc1;
		int16_t i, power;
		sc1 = prime_database.carefully_get_sigma_chain (id, 1);
		if (sc1 == NULL) continue;
		for (power = 2; power <= prime_database.get_sigma_chain_count (id); power++) {
			sigma_chain *sc = prime_database.get_sigma_chain (id, power);
			for (i = 1; i <= power; i++) sc->sub_sc (sc1);
		}
	}
}

// readSubstitutionDatabase
//
// Read the text database that contains the list of
// valid substitutions.
// A sample entry from the database looks like this:
//	Subst: 43.1 79.1 631.0
//	equal: 43.2 79.2 631.1
//	diff: -3,2,-1,2,-1

void readSubstitutionDatabase (
	bool	quiet)			// Do not print the count (a BuildChains=2 reload)
{
	int	num_substs = 0;
	std::string contents;
	if (!text_reader::read_file (SUBST_FILE, contents)) { std::cout << "\nCannot open " << SUBST_FILE << "\n"; exit (1); }
	text_reader f (contents.data (), contents.size ());
	ID	primes[200];
	int16_t pow1[200];
	int16_t pow2[200];
	int16_t diffs[20];
	int	i, j, k;

// Loop until entire database is processed

	if (!quiet) std::cout << "Processing the substitution database" << std::flush;
	for ( ; ; ) {
		char	line[2048];
		char	prime[80];
		int	power;

// Process a subst line

		f.get (line, sizeof (line), ' ');
		if (f.eof ()) break;
		for (i = 0; ; ) {
			eatwhite (f);
			if (!isdigit (f.peek ())) break;
			f.get (prime, sizeof (prime), '.');
			f.ignore ();
			f >> power;
			if (!big_prime_database.is_in_database (prime)) {
				primes[i] = prime_database.add (prime);
				pow1[i++] = power;
			}
		}

// Process the equal line

		f.get (line, sizeof (line), ' ');
		if (f.eof ()) break;
		for (i = 0; ; ) {
			eatwhite (f);
			if (!isdigit (f.peek ())) break;
			f.get (prime, sizeof (prime), '.');
			f.ignore ();
			f >> power;
			if (!big_prime_database.is_in_database (prime))
				pow2[i++] = power;
		}

// Now process the diff line, we can't use the substitution if the differences list is longer than the search depth.

		f.get (line, sizeof (line), ' ');
		eatwhite (f);
		for (j = 0; ; ) {
			char *p = prime;
			while (f.peek () == '-' || isdigit (f.peek ())) *p++ = f.get ();
			*p = 0;
			diffs[j++] = atoi (prime);
			if (f.peek () != ',') break;
			f.ignore ();
		}

// Layout=: the diff line lists the changes in 2, 3, 5, 7, 11, 13, 17, 19, 23, ... by position, which are IDs 0, 1, 2, ...
// only in the original layout.  Map each to its prime's ID.  A substitution is usable when every prime it changes is a
// search prime (nonzero diffs) and none of the primes it swaps is one.

		if (LAYOUT_FILE[0]) {
			static const int diff_primes[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43};
			int16_t	mapped[MAX_SEARCH_DEPTH+1] = {0};
			bool	usable = j <= (int) (sizeof (diff_primes) / sizeof (int));
			for (int pos = 0; usable && pos < j; pos++) {
				if (diffs[pos] == 0) continue;
				ID id = prime_database.lookup (diff_primes[pos]);
				if ((id == 0 && pos != 0) || id > SEARCH_DEPTH) usable = false;
				else mapped[id] = diffs[pos];
			}
			for (int q = 0; usable && q < i; q++) if (primes[q] <= SEARCH_DEPTH) usable = false;
			if (!usable) continue;
			for (j = 0; j <= SEARCH_DEPTH; j++) diffs[j] = mapped[j];
			k = 0;
			goto construct;
		}

// We cannot use substitutions that change the wac-a-mole primes

		if (j > SEARCH_DEPTH+1) continue;

// Validate the diffs line


// Pad the differences vector to SEARCH_DEPTH

		// We can't simply pad the difference vector, instead we must subtract out some sigma chains 
		// Fortunately, the subst database has differences for searh_depth up to 8
		if (primes[0] <= SEARCH_DEPTH) continue;
		for (k = 0; j <= SEARCH_DEPTH; j++) {
			if (j == primes[k]) {
				diffs[j] = pow1[k] - pow2[k];	// this does not work
				k++;
			} else
				diffs[j] = 0;
		}

// Construct a substitution object

construct:
		struct subst *sub;
		sub = (struct subst *) malloc (sizeof (struct subst) + (i-1) * sizeof (struct subst_part));
		sub->num_powers = (unsigned char) (i-k);
		for (i = 0; i <= SEARCH_DEPTH; i++)
			sub->differences[i] = (char) diffs[i];
		for (i = 0; i < sub->num_powers; i++) {
			sub->x[i].prime = primes[i+k];
			sub->x[i].powers[0] = (unsigned char) pow1[i+k];
			sub->x[i].powers[1] = (unsigned char) pow2[i+k];
		}
		i = SHASH (diffs[0], diffs[1], diffs[2], diffs[3], diffs[4], diffs[5]);
		sub->next = subst_hash[i];
		subst_hash[i] = sub;
		num_substs++;

	}
	if (!quiet) std::cout << ", " << num_substs << " substitutions.\n";
}

// readMpfnDatabase
// This code reads mpfn.srt so that we can see if found MPFNs are new.

void readMpfnDatabase ()
{
	std::string contents;
	text_reader::read_file ("mpfn.srt", contents);		// (a missing file reads as empty, as the ifstream did)
	text_reader f (contents.data (), contents.size ());
	std::cout << "Processing the MPFN database" << std::flush;
	memset (KNOWN_MPFNS, 0, sizeof (KNOWN_MPFNS));

// Loop until entire database is processed

	for ( ; ; ) {
		char	line[8192];
		int16_t power;

// Process a line - it should look like this:
//	2.36 3.11 5.2 7.8 13.2 17 19.2 31.2 37.2 61 67 73 83 127

		eatwhite (f);
		if (f.eof ()) break;
		f.getline (line, sizeof (line), '\n');
		if (line[0] == 0) break;
		if (NUM_KNOWN_MPFNS == MAX_KNOWN_MPFNS) { std::cout << "\nmpfn.srt has more than " << MAX_KNOWN_MPFNS << " MPFNs (MAX_KNOWN_MPFNS)\n"; exit (1); }
		text_reader s2 (line);
		for ( ; ; ) {
			char	buf[80];
			char	*bufp;
			ID	p;

			eatwhite (s2);
			bufp = buf;
			// (A big prime can be longer than buf: keep only what fits, it is not a small prime either way)
			while (isdigit (s2.peek ())) { char c = (char) s2.get (); if (bufp < buf + sizeof (buf) - 1) *bufp++ = c; }
			*bufp = 0;

			if (buf[0] == 0) break;

			if (s2.peek () == '.') {
				s2.ignore ();
				s2 >> power;
			} else
				power = 1;

			if (LAYOUT_FILE[0]) {		// IDs need not grow with the primes: look at every small prime
				p = prime_database.lookup (buf);
				if (p == 0 && strcmp (buf, "2") != 0) continue;
				if (p < 20) KNOWN_MPFNS[NUM_KNOWN_MPFNS][p] = power;
				continue;
			}
			p = prime_database.add (buf);
			if (p >= 40) break; // Allows for some reordering of small primes
			if (p >= 20) continue;
			KNOWN_MPFNS[NUM_KNOWN_MPFNS][p] = power;
		}
		NUM_KNOWN_MPFNS++;
	}
	std::cout << ", " << NUM_KNOWN_MPFNS << " known MPFNs.\n";
}


// verifyLine
// Verify one line from the MPFN database

void verifyLine (
	search_state &ss,
	char	*line)
{

// Process a line - it should look like this:
//	2.36 3.11 5.2 7.8 13.2 17 19.2 31.2 37.2 61 67 73 83 127

	text_reader s2 (line);
	for ( ; ; ) {
		char	buf[1000], *bufp;
		ID	p;
		int16_t power;
		sigma_chain *sc;

		eatwhite (s2);
		bufp = buf;
		while (isdigit (s2.peek ())) *bufp++ = s2.get ();
		*bufp = 0;

		if (buf[0] == 0) break;

		if (s2.peek () == '.') {
			s2.ignore ();
			s2 >> power;
		} else
			power = 1;

		p = prime_database.lookup (buf);
		if (p == 0 && strcmp (buf, "2") != 0) continue;
		quiet_sigma_chain_failure = (power == 1);
		sc = sigma_chain_database.carefully_get_sigma_chain (p, power);
		if (sc != NULL) ss.addv (sc);
	}
}

// verifyMpfnDatabase
//
// This code is used to verify each of the known MPFNs
// Read the text database that contains the list of known
// multi-perfect numbers.
// A sample entry from the database looks like this:
//	2.36 3.11 5.2 7.8 13.2 17 19.2 31.2 37.2 61 67 73 83 127
//	223 331 1063 7019 112303 898423 616318177

void verifyMpfnDatabase ()
{
	int	count[14] = {0};
	int	total;

	std::string contents;
	if (!text_reader::read_file ("mpfn.srt", contents)) { std::cout << "Cannot open mpfn.srt\n"; exit (1); }
	text_reader f (contents.data (), contents.size ());

// Loop until entire database is processed

	for ( ; ; ) {
		search_state ss;
		char	line[8192];

// Process optional marker symbol (let's us place a breakpoint)

		if (f.peek () == '*')
			f.ignore ();

// Get the rest of the line

		f.getline (line, sizeof (line), '\n');
		if (f.eof ()) break;

// Process a line - it should look like this:
//	2.36 3.11 5.2 7.8 13.2 17 19.2 31.2 37.2 61 67 73 83 127

		verifyLine (ss, line);

// Print out the result

		if (ss.isMPFN ()) {
			ss.winner ();
			count[ss.multiplier ()]++;
		} else {
			std::cout << "FAIL FAIL FAIL: " << line;
			count[0]++;
		}
	}

	std::cout << "Totals:\n";
	total = 0;
	for (int i = 3; i < 14; i++) {
		if (count[i] == 0) continue;
		std::cout << "\tMPFN-" << i << ": " << count[i] << '\n';
		total += count[i];
	}
	if (count[0]) std::cout << "FAIL: " << count[0] << '\n';
	std::cout << "Grand Total: " << total << '\n';
}

// refindMpfnDatabase
//
// This code is used to try to find the known MPFNs again.
// This will give us a good idea of how good the present
// MPFN finding algorithm is.
//
// Read the text database that contains the list of known
// multi-perfect numbers.
// A sample entry from the database looks like this:
//	2.36 3.11 5.2 7.8 13.2 17 19.2 31.2 37.2 61 67 73 83 127
//	223 331 1063 7019 112303 898423 616318177

void refindMpfnDatabase ()
{
	int	count = 0, pruned = 0, looped = 0;
	std::string contents;
	if (!text_reader::read_file ("mpfn.srt", contents)) { std::cout << "Cannot open mpfn.srt\n"; exit (1); }
	text_reader f (contents.data (), contents.size ());

// Loop until entire database is processed

	for ( ; ; ) {
		search_state ss;
		sigma_chain *sc;
		char	buf[1000];
		int16_t power;

// Process optional marker symbol (let's us place a breakpoint)

		if (f.peek () == '*')
			f.ignore ();

// Get the line

		f.getline (main_context.refind_mpfn, sizeof (main_context.refind_mpfn), '\n');
		if (f.eof ()) break;
		std::cout << "-------------------\n";

// Verify the MPFN

		{
			search_state ss;
			verifyLine (ss, main_context.refind_mpfn);
			if (!ss.isMPFN ()) {
				std::cout << "BAD!!: " << main_context.refind_mpfn << '\n';
				continue;
			}
			main_context.refind_multiplier = ss.multiplier ();
			memset (main_context.refind_target, 0, sizeof (main_context.refind_target));
			if (main_context.refind_trace) {	// The whole line (the search below stops reading at the first non-search prime)
				text_reader t (main_context.refind_mpfn);
				for ( ; ; ) {
					char	pbuf[1000], *bp = pbuf;
					int	pw = 1;
					eatwhite (t);
					while (isdigit (t.peek ())) *bp++ = t.get ();
					*bp = 0;
					if (pbuf[0] == 0) break;
					if (t.peek () == '.') { t.ignore (); t >> pw; }
					ID	q = prime_database.lookup (pbuf);
					if (q > 0 && q < NUM_SMALL_PRIMES) main_context.refind_target[q] = (unsigned char) pw;
				}
			}
		}
		count++;

// Print out the line

		memcpy (buf, main_context.refind_mpfn, 166); buf[166] = 0;
		std::cout << buf << '\n';

// Process the power of two

		text_reader s2 (main_context.refind_mpfn);
		eatwhite (s2);
		s2.ignore ();
		if (s2.peek () == '.') {
			s2.ignore ();
			s2 >> power;
		} else
			power = 1;
		sc = sigma_chain_database.carefully_get_sigma_chain (0, power);
		ss.add2 (sc);

// Process a line - it should look like this:
//	2.36 3.11 5.2 7.8 13.2 17 19.2 31.2 37.2 61 67 73 83 127

		int	refind_search_powers[MAX_SEARCH_DEPTH+1] = {0};	// Layout=: the search primes' powers, by ID
		for ( ; ; ) {
			char	*bufp;
			ID	p;

			eatwhite (s2);
			bufp = buf;
			while (isdigit (s2.peek ())) { char c = (char) s2.get (); if (bufp < buf + sizeof (buf) - 1) *bufp++ = c; }
			*bufp = 0;

			if (buf[0]) {
				if (s2.peek () == '.') {
					s2.ignore ();
					s2 >> power;
				} else
					power = 1;

				if (LAYOUT_FILE[0]) {		// Search primes need not come in prime order: collect them, add them in ID order below
					p = prime_database.lookup (buf);
					if (p >= 1 && p <= SEARCH_DEPTH) refind_search_powers[p] = power;
					continue;
				}
				p = prime_database.add (buf);
				if (p <= SEARCH_DEPTH) {
					sc = sigma_chain_database.carefully_get_sigma_chain (p, power);
					if (! (ss.add_next_search_power (sc))) goto pruned;
					continue;
				}
			}
			if (LAYOUT_FILE[0]) {
				for (p = 1; p <= SEARCH_DEPTH; p++) {
					if (refind_search_powers[p] == 0) continue;
					sc = sigma_chain_database.carefully_get_sigma_chain (p, refind_search_powers[p]);
					if (! (ss.add_next_search_power (sc))) goto pruned;
				}
				p = SEARCH_DEPTH + 1;
			}

// Finish the search process by seeing if this results in a mpfn

			if (!ss.test_heuristics (FALSE)) goto pruned;
			ss.prep_for_search ();
			if (ss.is_conflicted ()) {
				std::cout << "    FAIL: Looped.\n";
				looped++;
			}
			if (!ss.test_heuristics (TRUE)) goto pruned;
			ss.finish_search ();
			break;

// The search has been pruned

pruned:			std::cout << "    FAIL: Pruned at prime: " << prime_database.get_prime_string(p) << '\n';
			ss.output_prune_reason ();
			pruned++;
			break;
		}
	}

	search_stats &st = main_context.stats;
	std::cout << "Found: " << st.winners << ", Not Found: " << count-st.winners << '\n';
	std::cout << "Pruned: " << pruned << ", looped: " << looped << ", search failed: " << count-st.winners-pruned-looped << '\n';
	std::cout << "Substitutions: " << st.subst_winners << ", Losers: " << st.losers << '\n';
	if (UNPACKED_START)
		std::cout << "Packed " << st.pack_leaves << " leaves, " << st.pack_corrected << " corrected (" << st.pack_corrections
			  << " corrections), " << st.pack_skipped << " skipped\n";
	print_diagnostics (st);
}


// chartMpfnDatabase
//
// This code is used to produce data for a spreadsheet to analyze.  The data is power of two vs. the power of some prime.
//
// Read the text database that contains the list of known multi-perfect numbers.
// A sample entry from the database looks like this:
//	2.36 3.11 5.2 7.8 13.2 17 19.2 31.2 37.2 61 67 73 83 127 223 331 1063 7019 112303 898423 616318177
//
// WARNING:  SEARCH_DEPTH must be set to 13

void chartMpfnDatabase ()
{
	if (SEARCH_DEPTH < 13) std::cout << "Set SEARCH_DEPTH to 13\n";

	for (int x = 1; x <= 13; x++) {
		std::cout << "Working on: " << x << '\n' << std::flush;

	std::ifstream f ("mpfn.srt");
	if (!f) { std::cout << "Cannot open mpfn.srt\n"; exit (1); }

// Open output file

	char buf[20];
	sprintf (buf, "yyy%d", x);
	std::ofstream of (buf);

// Loop until entire database is processed

	for ( ; ; ) {
		char	line[20000];
		short	mpfn_index[7];

// Process optional marker symbol (let's us place a breakpoint)

		if (f.peek () == '*')
			f.ignore ();

// Get the rest of the line

		f.getline (line, sizeof (line), '\n');
		if (f.eof ()) break;

// Compute the index of this MPFN

		{
		search_state ss;
		verifyLine (ss, line);
		mpfn_index[0] = 0;
		if (ss.multiplier () % 2 == 0) mpfn_index[0]++;
		if (ss.multiplier () % 4 == 0) mpfn_index[0]++;
		if (ss.multiplier () % 8 == 0) mpfn_index[0]++;
		mpfn_index[1] = 0;
		if (ss.multiplier () % 3 == 0) mpfn_index[1]++;
		if (ss.multiplier () % 9 == 0) mpfn_index[1]++;
		mpfn_index[2] = (ss.multiplier () % 5 == 0) ? 1 : 0;
		mpfn_index[3] = (ss.multiplier () % 7 == 0) ? 1 : 0;
		mpfn_index[4] = (ss.multiplier () % 11 == 0) ? 1 : 0;
		mpfn_index[5] = (ss.multiplier () % 13 == 0) ? 1 : 0;
		}

// Process a line - it should look like this:
//	2.36 3.11 5.2 7.8 13.2 17 19.2 31.2 37.2 61 67 73 83 127

		{
		search_state ss;
		ID	i;
		int16_t power;
		std::istrstream s2 (line);

		for ( ; ; ) {
			char	buf[1000];
			char	*bufp;
			ID	p;

			eatwhite (s2);
			bufp = buf;
			while (isdigit (s2.peek ())) *bufp++ = s2.get ();
			*bufp = 0;

			if (s2.eof ()) break;

			if (s2.peek () == '.') {
				s2.ignore ();
				s2 >> power;
			} else
				power = 1;

			p = prime_database.add (buf);
			if (p > x) break;
			sigma_chain *sc;
			sc = sigma_chain_database.carefully_get_sigma_chain (p, power);
			if (p == 0) ss.add2 (sc);
			else ss.add_next_search_power (sc);
		}
		ss.work_on_queue ();
		for (i = 0; i < 6; i++) ss.adjustPower (i, mpfn_index[i]);
		ss.statsdump2 (of, 13);
		}
	}
	}
}

// searchForMpfn
//
// Starting with a given power of two, search for multi-perfect numbers.

void searchForMpfn (int two_power)
{
	search_state ss;
	sigma_chain *sc;

	// Mersenne primes -- no MPFN possible
	if (two_power == 1 || two_power == 2 || two_power == 4 || two_power == 6 || two_power == 12 || two_power == 16 || two_power == 18 ||
	    two_power == 30 || two_power == 60 || two_power == 88 || two_power == 106 || two_power == 126 || two_power == 520 || two_power == 606)
		return;

// Use the starting power of two.

	sc = sigma_chain_database.carefully_get_sigma_chain (0, two_power);
	if (sc == NULL) return;
	ss.add2 (sc);

// Finish the search process by seeing if this results in a mpfn

	if (COUNT_LEAVES) {
		long long leaves = 0;
		while (ss.traverse ()) leaves++;
		std::cout << "Leaves of 2^" << two_power << ": " << leaves << '\n' << std::flush;
		return;
	}
	if (BEST_FIRST) {
		bestFirstSearch (ss, two_power);
		return;
	}
	if (THREADS > 1) {
		parallelSearch (ss, two_power);
		return;
	}
	while (ss.traverse ()) {
		ss.finish_search ();
	}
}

// One subtree of the search, run on a worker thread.  The results are a function of the subtree alone, so the
// output does not depend on the number of threads or on which thread runs it.
struct search_unit {
	search_state state;		// Positioned at the subtree root, at depth SPLIT_DEPTH
	std::string preamble;		// Output the main search produced on its way to this subtree
	std::string output;		// Output of searching the subtree
	std::string leaf_log;		// Its LeafLog lines
	std::string near_miss;		// Its NearMissLog lines
	std::string data_log;		// Its DataLog lines
	search_stats stats;		// Statistics of searching the subtree
	bool	done = false;
	search_unit (const search_state &s) : state (s) {}
};

// Mix the subtree's position into a 64-bit hash (splitmix64)
static uint64_t mix64 (uint64_t x)
{
	x += 0x9E3779B97F4A7C15ULL;
	x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
	x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
	return (x ^ (x >> 31));
}

// Start a random stream at a position chosen by a place in the search tree: 2^k and the search powers down to depth
void seed_stream (
	random_stream &rs,
	int	two_power,
	const int *powers,
	int	depth)
{
	uint64_t h = mix64 (RANDOM_SEED ^ ((uint64_t) two_power << 32));
	for (int i = 1; i <= depth; i++) h = mix64 (h ^ (uint64_t) powers[i]);
	rs.randoms_index = (unsigned int) (h & 2047);
	rs.randoms255_index = (unsigned int) ((h >> 16) & 2047);
}

// Add one unit's statistics to the search totals, printing the usual stats line every STATS calls of finish_search
void commit_stats (
	search_stats &st,
	const search_stats &u,
	std::ostream &out)
{
	st.winners += u.winners;
	st.subst_winners += u.subst_winners;
	st.false_winners += u.false_winners;
	st.losers += u.losers;
	st.total_good += u.total_good;
	st.runs += u.runs;
	st.balanced += u.balanced;
	st.statscount += u.statscount;
	st.good += u.good;
	st.loop_free += u.loop_free;
	st.pow2 += u.pow2;
	st.badin += u.badin;
	st.delooped += u.delooped;
	st.woq_calls += u.woq_calls;
	st.woq_did_work += u.woq_did_work;
	for (int d = 0; d <= MAX_SEARCH_DEPTH; d++) st.tested[d] += u.tested[d], st.kept[d] += u.kept[d];
	st.traverse_ticks += u.traverse_ticks;
	st.leaf_ticks += u.leaf_ticks;
	st.woq_ticks += u.woq_ticks;
	st.semi_ticks += u.semi_ticks;
	st.pack_leaves += u.pack_leaves;
	st.pack_corrected += u.pack_corrected;
	st.pack_corrections += u.pack_corrections;
	st.pack_skipped += u.pack_skipped;
	st.kicks += u.kicks;
	st.kicks_guarded += u.kicks_guarded;
	st.self_feed_changes += u.self_feed_changes;
	st.nets_at_limit += u.nets_at_limit;
	st.nets_wrapped += u.nets_wrapped;
	st.nets_wrap_missed += u.nets_wrap_missed;
	st.kicks_done += u.kicks_done;
	st.moves_checked += u.moves_checked;
	st.moves_overflowed += u.moves_overflowed;
	st.rebalanced += u.rebalanced;
	st.rebalance_repeats += u.rebalance_repeats;
	st.rebalance_winners += u.rebalance_winners;
	for (int d = 0; d < BAL_BINS; d++) st.balance_deficit[d] += u.balance_deficit[d];
	st.balance_deficit_sum += u.balance_deficit_sum;
	for (int d = 0; d <= MAX_SEARCH_DEPTH; d++) st.balance_neg[d] += u.balance_neg[d];
	for (int d = 0; d < 6; d++) st.min_need[d] += u.min_need[d];
	st.moves += u.moves;
	for (int d = 0; d <= MAX_SEARCH_DEPTH; d++) st.move_abs[d] += u.move_abs[d], st.move_sq[d] += u.move_sq[d];
	if (STATS != 0 && st.statscount >= STATS) {
		out << "Good: " << st.loop_free << " / " << st.good;
		if (SEARCH_LOOPS && st.badin > 0) out << ", delooped: " << st.delooped << " / " << st.badin;
		out << ", big conflicts: " << st.woq_did_work << " / " << st.woq_calls;
		out << ", avgpow2 = " << ((unsigned long) (-st.pow2 / st.statscount * 100.0)) / 100.0 << '\n' << std::flush;
		if (CONFLICT_STATS) print_conflict_stats (out);
		st.statscount = st.good = st.loop_free = st.badin = st.delooped = st.woq_calls = st.woq_did_work = 0;
		st.pow2 = 0.0;
	}
}

void search_state::run_subtree (
	search_unit *unit,
	int	two_power)
{
	search_context context;
	std::ostringstream out;

	// Start this subtree's random stream at a position chosen by where the subtree is in the search tree
	seed_stream (context.rs, two_power, search_powers, search_depth);
	std::ostringstream leaf_log, near_miss, data_log;
	context.out = &out;
	if (main_context.leaf_log) context.leaf_log = &leaf_log;
	if (main_context.near_miss) context.near_miss = &near_miss;
	if (main_context.data_log) context.data_log = &data_log;
	context.print_stats = FALSE;
	ctx = &context;
	thread_out = &out;
	reset_sigma_chain_failure_reports ();

	int floor = search_depth;
	print_progress ();
	while (traverse (floor, SEARCH_DEPTH)) finish_search ();

	unit->output = out.str ();
	unit->leaf_log = leaf_log.str ();
	unit->near_miss = near_miss.str ();
	unit->data_log = data_log.str ();
	unit->stats = context.stats;
	hist_commit ();
	thread_out = &std::cout;
	ctx = NULL;
}

// Search the tree below ss (positioned at a power of two) using THREADS worker threads.  The main thread lists the
// subtrees at depth SPLIT_DEPTH, the workers search them, and the main thread prints each subtree's output in tree
// order as soon as it and all earlier subtrees are done.  Subtrees are listed lazily, at most UnitWindow (default 256) *
// THREADS ahead of the oldest one not yet printed: each holds a copy of the search state, and listing all of a 2^k's
// subtrees first took 15-18 GB at depth 7 with ZPrune.  Each subtree's random stream depends only on its place in the
// tree, so the output is the same.
void parallelSearch (
	search_state &ss,
	int	two_power)
{
	std::deque<std::unique_ptr<search_unit>> units;	// Listed and not yet printed; units[0] is subtree number printed
	size_t	printed = 0, created = 0, next = 0;		// Subtrees printed, listed, and handed to a worker
	bool	listed_all = false;
	std::ostringstream enum_out;
	std::ostream *saved_out = ss.ctx->out;
	const size_t window = (size_t) UNIT_WINDOW * (size_t) THREADS;
	std::mutex lock;
	std::condition_variable work_ready, finished;

	// Start the workers
	std::vector<std::thread> workers;
	for (int t = 0; t < THREADS; t++) {
		workers.emplace_back ([&] {
			for ( ; ; ) {
				search_unit *u;
				{
					std::unique_lock<std::mutex> guard (lock);
					work_ready.wait (guard, [&] { return next < created || listed_all; });
					if (next >= created) break;
					u = units[next++ - printed].get ();
				}
				u->state.run_subtree (u, two_power);
				std::lock_guard<std::mutex> guard (lock);
				u->done = true;
				finished.notify_all ();
			}
		});
	}

	// List subtrees (collecting the progress lines printed on the way to each one) while the window has room, and print
	// results in order, combining the statistics into the usual stats line every STATS calls of finish_search
	search_stats &st = main_context.stats;
	for ( ; ; ) {
		while (!listed_all && created - printed < window) {
			ss.ctx->out = &enum_out;
			bool more = ss.traverse (0, SPLIT_DEPTH);
			ss.ctx->out = saved_out;
			std::unique_ptr<search_unit> u;
			if (more) {
				u.reset (new search_unit (ss));
				u->preamble = enum_out.str ();
				enum_out.str ("");
			}
			std::lock_guard<std::mutex> guard (lock);
			if (more) units.push_back (std::move (u)), created++;
			else listed_all = true;
			work_ready.notify_all ();
		}
		if (printed == created) break;		// Only once everything is listed (the window is never empty otherwise)
		search_unit *u;
		{
			std::unique_lock<std::mutex> guard (lock);
			finished.wait (guard, [&] { return units.front ()->done; });
			u = units.front ().get ();
		}
		*saved_out << u->preamble << u->output << std::flush;
		if (main_context.leaf_log) *main_context.leaf_log << u->leaf_log;
		if (main_context.near_miss) *main_context.near_miss << u->near_miss;
		if (main_context.data_log) *main_context.data_log << u->data_log;
		commit_stats (st, u->stats, *saved_out);
		std::lock_guard<std::mutex> guard (lock);
		units.pop_front ();
		printed++;
	}
	*saved_out << enum_out.str () << std::flush;
	for (auto &w : workers) w.join ();
}

// How promising a leaf looks before wac-a-mole (lower is better): the sum over the search primes of z^2, where z is how
// many standard deviations the power still to generate is from what the pruning statistics expect (the same quantity
// PruneN bounds one prime at a time).  On a logged depth-6 search of 2^160..2^169 the best 42% of leaves by this rank
// held 79% of the MPFN leaves, against 65% for the same number of leaves chosen by a narrower PruneN (docs/PLAN.md).
// Ranking by closeness to balance instead was no better than chance at finding MPFNs, although it found more
// balanced states.
float search_state::leaf_rank ()
{
	int	pow2 = -net_get (SEARCH_DEPTH, 0);
	float	sum = 0.0f;
	ID	p;

	if (pow2 <= 0) return (1.0e30f);
	for (p = 1; p <= SEARCH_DEPTH; p++) {
		float	avg, stdev, z;
		heuristic_stats (SEARCH_DEPTH, p, pow2, &avg, &stdev);
		z = ((float) -net_get (SEARCH_DEPTH, p) / (float) pow2 - avg) / stdev;
		sum += z * z;
	}
	return (sum);
}

// Save every leaf below this node (search powers at depths <= floor stay fixed) with its rank
void search_state::collect_leaves (
	int	floor,
	std::vector<ranked_leaf> &leaves)
{
	while (traverse (floor, SEARCH_DEPTH)) {
		ranked_leaf leaf;
		memcpy (leaf.powers, search_powers, sizeof (leaf.powers));
		leaf.rank = leaf_rank ();
		leaves.push_back (leaf);
	}
}

// Recreate the state traverse leaves at a saved leaf: the search primes' sigma chains, then prep_for_search
void search_state::rebuild_leaf (
	const ranked_leaf &leaf)
{
	add2 (sigma_chain_database.get_sigma_chain (0, leaf.powers[0]));
	for (int d = 1; d <= SEARCH_DEPTH; d++) {
		sigma_chain *sc = sigma_chain_database.get_sigma_chain (d, leaf.powers[d]);
		net_powers[d].add (&net_powers[d-1], sc->get_small_powers ());
		wide_net[d].add (&wide_net[d-1], sc->get_wide ());
		search_powers[d] = leaf.powers[d];
	}
	search_depth = SEARCH_DEPTH;
	prep_for_search ();
}

// Best-first search of the tree below ss (positioned at a power of two).  Collect all the leaves (in parallel below
// SPLIT_DEPTH when there are threads), rank them, and run wac-a-mole on the best BEST_FIRST_FRACTION of them in rank
// order, BEST_FIRST_CHUNK leaves at a time per thread.  Each leaf's random stream is seeded from the leaf itself, and
// output is printed in rank order, so the results do not depend on the number of threads.
#define BEST_FIRST_CHUNK	64
void bestFirstSearch (
	search_state &ss,
	int	two_power)
{
	std::vector<ranked_leaf> leaves;
	std::ostringstream discard;
	std::ostream *saved_out = ss.ctx->out;
	int	threads = THREADS > 1 ? THREADS : 1;

	// Collect the leaves.  Progress lines are dropped: they mean nothing once the leaves are reordered.
	ss.ctx->out = &discard;
	if (THREADS > 1 && SPLIT_DEPTH >= 1) {
		std::vector<search_state> roots;
		while (ss.traverse (0, SPLIT_DEPTH)) roots.push_back (ss);
		std::vector<std::vector<ranked_leaf>> parts (roots.size ());
		std::atomic<size_t> next (0);
		std::vector<std::thread> workers;
		for (int t = 0; t < threads; t++) {
			workers.emplace_back ([&] {
				search_context context;
				std::ostringstream out;
				context.out = &out;
				thread_out = &out;
				for (size_t i; (i = next++) < roots.size (); ) {
					roots[i].ctx = &context;
					roots[i].collect_leaves (SPLIT_DEPTH, parts[i]);
					out.str ("");
				}
				thread_out = &std::cout;
			});
		}
		for (auto &w : workers) w.join ();
		for (auto &part : parts) leaves.insert (leaves.end (), part.begin (), part.end ());
	} else
		ss.collect_leaves (0, leaves);
	ss.ctx->out = saved_out;

	// Most promising first; equal ranks keep tree order
	std::stable_sort (leaves.begin (), leaves.end (), [] (const ranked_leaf &a, const ranked_leaf &b) { return a.rank < b.rank; });
	size_t run = (size_t) ceil (BEST_FIRST_FRACTION * (double) leaves.size ());
	if (run > leaves.size ()) run = leaves.size ();
	*saved_out << "Best-first: " << leaves.size () << " leaves, running the best " << run << ".\n" << std::flush;

	// Run them, a chunk of leaves per task, and print each chunk's results in rank order
	struct chunk_result {
		std::string output, leaf_log, near_miss, data_log;
		search_stats stats;
		bool	done = false;
	};
	size_t nchunks = (run + BEST_FIRST_CHUNK - 1) / BEST_FIRST_CHUNK;
	std::vector<chunk_result> results (nchunks);
	std::mutex lock;
	std::condition_variable finished;
	std::atomic<size_t> next (0);
	std::vector<std::thread> workers;
	for (int t = 0; t < threads; t++) {
		workers.emplace_back ([&] {
			for (size_t c; (c = next++) < nchunks; ) {
				search_context context;
				std::ostringstream out, leaf_log, near_miss, data_log;
				context.out = &out;
				if (main_context.leaf_log) context.leaf_log = &leaf_log;
				if (main_context.near_miss) context.near_miss = &near_miss;
				if (main_context.data_log) context.data_log = &data_log;
				context.print_stats = FALSE;
				thread_out = &out;
				reset_sigma_chain_failure_reports ();
				for (size_t i = c * BEST_FIRST_CHUNK; i < run && i < (c + 1) * BEST_FIRST_CHUNK; i++) {
					search_state leaf_state (&context);
					seed_stream (context.rs, two_power, leaves[i].powers, SEARCH_DEPTH);
					leaf_state.rebuild_leaf (leaves[i]);
					leaf_state.finish_search ();
				}
				thread_out = &std::cout;
				std::lock_guard<std::mutex> guard (lock);
				results[c].output = out.str ();
				results[c].leaf_log = leaf_log.str ();
				results[c].near_miss = near_miss.str ();
				results[c].data_log = data_log.str ();
				results[c].stats = context.stats;
				results[c].done = true;
				finished.notify_all ();
			}
		});
	}
	for (size_t c = 0; c < nchunks; c++) {
		{
			std::unique_lock<std::mutex> guard (lock);
			finished.wait (guard, [&] { return results[c].done; });
		}
		*saved_out << results[c].output << std::flush;
		if (main_context.leaf_log) *main_context.leaf_log << results[c].leaf_log;
		if (main_context.near_miss) *main_context.near_miss << results[c].near_miss;
		if (main_context.data_log) *main_context.data_log << results[c].data_log;
		commit_stats (main_context.stats, results[c].stats, *saved_out);
		results[c].output.clear ();
		results[c].leaf_log.clear ();
		results[c].near_miss.clear ();
		results[c].data_log.clear ();
	}
	for (auto &w : workers) w.join ();
}
