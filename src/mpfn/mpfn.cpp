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
#include "emmintrin.h"
#include "xmmintrin.h"
#include "smmintrin.h"
#include "immintrin.h"
#if defined (__linux__) || defined (__APPLE__)
#include <x86intrin.h>
#define _rotr64(a,b)		__rorq(a,b)
#define _BitScanForward64(a,b)	*(a) = __bsfq(b)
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

//#define TIMERS

#ifdef TIMERS
#include "timers.c"
#else
#define start_timer(x)
#define end_timer(x)
#define print_timer(x)
#endif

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

// Treat small prime in multiples of 64 or 128 bit chunks
//#define USE_POWER64
#define USE_POWER128
//#define USE_POWER256
// For USE_POWER256, supported NUM_SMALL_PRIMES and not COMPRESSED_SMALL_PRIMES values are 30,62 (we can easily support more increments of 32)
// For USE_POWER128, supported NUM_SMALL_PRIMES and not COMPRESSED_SMALL_PRIMES values are 30,46,62,78 (but we can easily support more multiples of 16)
// For USE_POWER64, supported NUM_SMALL_PRIMES and not COMPRESSED_SMALL_PRIMES values are 30,38,62,78 (but we can easily support more multiples of 8)
#define SEARCH_DEPTH			8
//#define COMPRESSED_SMALL_PRIMES				// Set if small primes are compressed to less than 8 bits
#define VERY_COMPRESSED_SMALL_PRIMES			// Set if small primes are aggressively compressed based on NET_POWER_STATS
#define NUM_SMALL_PRIMES		168
#define WAC_A_MOLE_LIMIT		43		// Valid values for not COMPRESSED_SMALL_PRIMES are 30,38,...,62.  Cannot exceed NUM_SMALL_PRIMES
#define NUM_WAC_A_MOLE_PRIMES		(WAC_A_MOLE_LIMIT-SEARCH_DEPTH-1)
#define NUM_SEMI_SMALL_PRIMES		(NUM_SMALL_PRIMES-WAC_A_MOLE_LIMIT)
#define NUM_LINEAR_SMALL_PRIMES		(NUM_SMALL_PRIMES-SEARCH_DEPTH-1)

#if defined(VERY_COMPRESSED_SMALL_PRIMES)
// Formula works for: 1st word (7 total), 2nd word (17 total), 3rd word (29 total), etc.
#define NUM_SMALL_PRIME_WORDS		((NUM_SMALL_PRIMES+24)/16)
#define NUM_WAC_A_MOLE_WORDS		((WAC_A_MOLE_LIMIT+24)/16)
#define NUM_SEMIS_PER_BLOCK		16
#elif defined(COMPRESSED_SMALL_PRIMES)
// Formula works for: 1st word (7 total), 2nd word (16 total), 3rd word (26 total), etc.
#define NUM_SMALL_PRIME_WORDS		((NUM_SMALL_PRIMES+11)/12)
#define NUM_WAC_A_MOLE_WORDS		((WAC_A_MOLE_LIMIT+11)/12)
#define NUM_SEMIS_PER_BLOCK		12
#else
#define NUM_SMALL_PRIME_WORDS		((NUM_SMALL_PRIMES+2)/8)
#define NUM_WAC_A_MOLE_WORDS		((WAC_A_MOLE_LIMIT+2)/8)
#define NUM_SEMIS_PER_BLOCK		8
#endif

#define STRICT_SCORING
//#define TRY_LARGER_POWER_FIRST  -- this is broken
//#define SSE_SCORING
#define PEXT						// Define if PEXT instruction supported
#define POPCNT						// Define if POPCNT instruction supported.  Added in Nehalem (Core i7).
#define MAX_PRIME_DATABASE_SIZE		5000
#define PRIME_DATABASE_SIZE		prime_database.get_num_ids()
#define BIG_PRIME_DATABASE_SIZE		30000
#define SIGMA_CHAIN_DATABASE_SIZE	15000
#define LIST_SIZE			120000
#define BIG_LIST_SIZE			10000
#define SUBST_HASH_SIZE			32768
//#define NET_POWER_STATS					// Output stats on min/max net powers

//#define FLTCHK
//#define COUNT_SUBST	- may be broken
//#define DEPTH_TESTING

float	HSEARCH_LO[SEARCH_DEPTH];
float	HSEARCH_HI[SEARCH_DEPTH];
int	HEURISTICS_BEFORE_PREP = FALSE;
int	STRATEGY = 1;
int	SEMI_SETTLE_COUNT = 3;
int	SETTLE_COUNT = 300;
int	BIG_SETTLE_COUNT = 20;
int	CONFLICT_CHECK_COUNT = 30;
int	PERTURBATE = 0x3FFF;
int	FIRST_BEST_TRIALS = 3;
int	SEARCH_LOOPS = 1;
int	MUST_FIX_SELF = 1;
int	SUBST_MIN = 6;
int	SUBST_MAX = 11;
int	PRINT3 = 1;
int	PRINT5 = 1;
int	PRINT7 = 1;
char	DISCOVERER[80] = {0};
int	LINEAR_PASSES = 2;
int	LINEAR_HYPERPOWER = 0;
int	FULL_SEARCH_SCORE = 0;
int	FULL_SEARCH_DEPTH = 0;
unsigned int RANDOM_SEED = 0;
int	STATS = 10000;
int	HYPERPOWER = 0;
int	HYPERPOWER_INC = 4;
int	HYPERPOWER_VAL = 0;
int	HYPERPOWER_TRIGGER_VAL = 0;
int	HYPER_SCORING_THRESHOLD = 1;
int	MAX_WORSE_SCORE = 4;
int	ONLY_POW3 = 0;
int	START_POW3 = 0;

uint64_t SCORE_MASK;			// Mask used to remove search primes and hyperpower from score_it
__m128i	M128_ZERO_POWERS;

int	SEARCHING = FALSE;
int	TOTAL_GOOD = 0;
int	WOQ_CALLS = 0;
int	WOQ_DID_WORK = 0;

char	refind_mpfn[8192];		// The MPFN we are trying to refind
int	refind_multiplier;

#ifdef DEPTH_TESTING
int	good10 = 0, depth10 = 0;
int	good9 = 0, depth9 = 0;
int	good8 = 0, depth8 = 0;
int	good7 = 0, depth7 = 0;
int	good6 = 0, depth6 = 0;
#define inc_depth(x)	x = x + 1
#else
#define inc_depth(x)
#endif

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

// Our pruning algorithm is to search powers = pow2 * (average +/- prune_multiplier * stdev)
// where the prune_multiplier generally decreases as the search gets deeper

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

//
// typedefs
//

typedef uint16_t ID;

//
// globals
//

int	quiet_sigma_chain_failure = 0;
short	KNOWN_MPFNS[8000][20];
int	NUM_KNOWN_MPFNS = 0;

//
// Macros
//

#if defined(VERY_COMPRESSED_SMALL_PRIMES) || defined(COMPRESSED_SMALL_PRIMES)
// set an LSB bit infor each byte=0x7F (code assumes byte never equals 0xFF)
#define isgeneralized0x7F(x,addin,mask)	_pext_u64 (((x) + addin) ^ (x), (mask))
#define is0x7F(x)			isgeneralized0x7F (x, 0x0101010101010101ULL, 0x8080808080808080ULL)
#else
// set top bit in byte if byte=0x7F (code assumes byte never equals 0xFF)
#define is0x7F(x)	(((x) + 0x0101010101010101ULL) & (~(x) & 0x8080808080808080ULL))
// set top bit in byte if byte!=0x7F (code assumes byte never equals 0xFF)
#define isnot0x7F(x)	(is0x7F(x) ^ 0x8080808080808080ULL)
#endif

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

void readSigmaChainsDatabase ();
void readMpfnDatabase ();
void verifyMpfnDatabase ();
void refindMpfnDatabase ();
void chartMpfnDatabase ();
void readSubstitutionDatabase ();
void searchForMpfn (int);
void sigma_chain_failure (int, int);
int isprime (int);
void add_to_list (short);

// eatwhite is not supported by linux g++, so emulate it

void eatwhite (std::istream &f)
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

unsigned char randoms[2048+NUM_SMALL_PRIMES];
unsigned int randoms_index = 0;
uint8_t randoms255[2048+NUM_SMALL_PRIMES];
unsigned int randoms255_index = 0;
void init_randoms () {
	unsigned char semismall[NUM_LINEAR_SMALL_PRIMES];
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

#ifdef PEXT
#define bfe64(bitfield,offset,len)	_bextr_u64 (bitfield, offset, len)
#else
#define bfe64(bitfield,offset,len)	(((bitfield) >> (offset)) & ((1ULL << (len)) - 1ULL))
#endif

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
#ifdef COUNT_SUBST
	SPTR	count_next;
#endif
	unsigned char num_powers;
	char	differences[SEARCH_DEPTH+1];
	struct subst_part x[1];
};

SPTR subst_hash[SUBST_HASH_SIZE] = {0};
inline int SHASH (int p2, int p3, int p5, int p7, int p11, int p13)
{ return ((p2 * 43669 + p3 * 130119 + p5 * 189767 + p7 * 17929 + p11 * 207079 + p13 * 239179) & (SUBST_HASH_SIZE-1)); }

#ifdef COUNT_SUBST
SPTR count_hash[32768] = {0};
inline int CHASH (int p, int pow) { return ((p << 8) + pow); }
#endif

// Using PEXT instruction allows us to pack small_prime_powers very densely.
// This array tells us which 64-bit word, bit offset and bit length each small prime occupies.

const unsigned char bitfields[3*NUM_SMALL_PRIMES] = {
#if defined(VERY_COMPRESSED_SMALL_PRIMES)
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
#elif defined(COMPRESSED_SMALL_PRIMES)
	0,0,12,	0,12,12, 0,24,8,			0,32,8, 0,40,8, 0,48,8, 0,56,8,			// Primes 2,3,5, 7,11,13,17
	1,4,7, 1,11,7, 1,18,7, 1,25,7,			1,32,7, 1,39,7, 1,46,6, 1,52,6, 1,58,6,		// 19,23,29,31, 37,41,43,47,53
	2,2,6, 2,8,6, 2,14,6, 2,20,6, 2,26,6,		2,34,6, 2,40,6, 2,46,6, 2,52,6, 2,58,6,
	3,2,6, 3,8,6, 3,14,6, 3,20,6, 3,26,6,		3,34,5, 3,39,5, 3,44,5, 3,49,5, 3,54,5, 3,59,5,
	4,2,5, 4,7,5, 4,12,5, 4,17,5, 4,22,5, 4,27,5,	4,34,5, 4,39,5, 4,44,5, 4,49,5, 4,54,5, 4,59,5,
	5,2,5, 5,7,5, 5,12,5, 5,17,5, 5,22,5, 5,27,5,	5,34,5, 5,39,5, 5,44,5, 5,49,5, 5,54,5, 5,59,5,
	6,2,5, 6,7,5, 6,12,5, 6,17,5, 6,22,5, 6,27,5,	6,34,5, 6,39,5, 6,44,5, 6,49,5, 6,54,5, 6,59,5,
	7,2,5, 7,7,5, 7,12,5, 7,17,5, 7,22,5, 7,27,5,	7,34,5, 7,39,5, 7,44,5, 7,49,5, 7,54,5, 7,59,5,
	8,2,5, 8,7,5, 8,12,5, 8,17,5, 8,22,5, 8,27,5,	8,34,5, 8,39,5, 8,44,5, 8,49,5, 8,54,5, 8,59,5,
	9,2,5, 9,7,5, 9,12,5, 9,17,5, 9,22,5, 9,27,5,	9,34,5, 9,39,5, 9,44,5, 9,49,5, 9,54,5, 9,59,5 };
#else
	0,0,16,	0,16,16,		0,32,8, 0,40,8,	0,48,8,	0,56,8,		// Primes 2,3, 5,7,11,13
	1,0,8, 1,8,8, 1,16,8, 1,24,8,	1,32,8, 1,40,8, 1,48,8, 1,56,8,
	2,0,8, 2,8,8, 2,16,8, 2,24,8,	2,32,8, 2,40,8, 2,48,8, 2,56,8,
	3,0,8, 3,8,8, 3,16,8, 3,24,8,	3,32,8, 3,40,8, 3,48,8, 3,56,8,
	4,0,8, 4,8,8, 4,16,8, 4,24,8,	4,32,8, 4,40,8, 4,48,8, 4,56,8,
	5,0,8, 5,8,8, 5,16,8, 5,24,8,	5,32,8, 5,40,8, 5,48,8, 5,56,8,
	6,0,8, 6,8,8, 6,16,8, 6,24,8,	6,32,8, 6,40,8, 6,48,8, 6,56,8,
	7,0,8, 7,8,8, 7,16,8, 7,24,8,	7,32,8, 7,40,8, 7,48,8, 7,56,8,
	8,0,8, 8,8,8, 8,16,8, 8,24,8,	8,32,8, 8,40,8, 8,48,8, 8,56,8,
	9,0,8, 9,8,8, 9,16,8, 9,24,8,	9,32,8, 9,40,8, 9,48,8, 9,56,8 };
#endif
const uint64_t zerovals[12] = {
#if defined(VERY_COMPRESSED_SMALL_PRIMES)
	0x7F7F7F7F7F7FF7FFULL, 0x7DF7DFBF7DF7DFBFULL, 0x7BDEF7DF7BDEF7DFULL, 0x7777BDEF7777BDEFULL,
	0x7777BDEF7777BDEFULL, 0x777777777777BDEFULL, 0x7777777777777777ULL, 0x7777777777777777ULL,
	0x7777777777777777ULL, 0x7777777777777777ULL, 0x7777777777777777ULL, 0x7777777777777777ULL };
#elif defined(COMPRESSED_SMALL_PRIMES)
	0x7F7F7F7F7F7FF7FFULL, 0x7DF7DFBF7EFDFBF0ULL, 0x7DF7DF7C7DF7DF7CULL, 0x7BDEF7BC7DF7DF7CULL,
	0x7BDEF7BC7BDEF7BCULL, 0x7BDEF7BC7BDEF7BCULL, 0x7BDEF7BC7BDEF7BCULL, 0x7BDEF7BC7BDEF7BCULL,
	0x7BDEF7BC7BDEF7BCULL, 0x7BDEF7BC7BDEF7BCULL, 0x7BDEF7BC7BDEF7BCULL, 0x7BDEF7BC7BDEF7BCULL };
#else
	0x7F7F7F7F7FFF7FFFULL, 0x7F7F7F7F7F7F7F7FULL, 0x7F7F7F7F7F7F7F7FULL, 0x7F7F7F7F7F7F7F7FULL,
	0x7F7F7F7F7F7F7F7FULL, 0x7F7F7F7F7F7F7F7FULL, 0x7F7F7F7F7F7F7F7FULL, 0x7F7F7F7F7F7F7F7FULL,
	0x7F7F7F7F7F7F7F7FULL, 0x7F7F7F7F7F7F7F7FULL, 0x7F7F7F7F7F7F7F7FULL, 0x7F7F7F7F7F7F7F7FULL };
#endif
unsigned char inverse_bitfield_map[12][64];

void init_inverse_bitfield_map ()
{
	ID	i;
	for (i = 0; i < NUM_SMALL_PRIMES; i++) {
		int	word, offset, length, j;
		word = bitfields[3*i];
		offset = bitfields[3*i+1];
		length = bitfields[3*i+2];
		for (j = offset; j < offset + length; j++) inverse_bitfield_map[word][j] = (char) i;
	}
}

// This class keeps track of the powers of small primes.  This needs to be very efficiently implemented.
// Each power is stored in a special "excess" notation.  The value zero is 0x7F, allowing any power greater than zero to be detected with a simple bit test.

#if !defined(VERY_COMPRESSED_SMALL_PRIMES) && !defined(COMPRESSED_SMALL_PRIMES)
#define POWER2_ZERO	0x7FFF
#define POWER3_ZERO	0x7FFF
#endif

class small_prime_powers {
public:
	// Constructor
	small_prime_powers () { }	// wouldn't this be safer: { a.Power2 = POWER2_ZERO; a.Power3 = POWER3_ZERO; memset (a.Powers, 0x7F, sizeof(a.Powers)); }

	// operator new (for memory alignment)
#ifdef USE_POWER256
	void * operator new (size_t size) { return aligned_alloc (32, size); }
#endif

	// Set the power of one of the small primes
	//void set2 (int16_t pow) { a.Power2 = pow; }
	//void set3 (int16_t pow) { a.Power3 = pow; }
	//void setN (ID prime, int16_t pow) { a.Powers[prime-2] = (char) pow; }
	//void set (ID prime, int16_t pow) { if (prime == 0) set2 (pow); else if (prime == 1) set3 (pow); else setN (prime, pow); }
	// Get the power of one of the larger small primes
#if defined(VERY_COMPRESSED_SMALL_PRIMES) || defined(COMPRESSED_SMALL_PRIMES)
	int get (ID p) { return ((int) bfe64 (c.Power64[bitfields[p*3]], bitfields[p*3+1], bitfields[p*3+2]) - zeroval (p)); }
	int get (int blk, ID p) { return ((int) bfe64 (c.Power64[blk], bitfields[p*3+1], bitfields[p*3+2]) - zeroval (p)); }  // Caller knows the word number
	int get2 () { return (get (0)); }
	int get3 () { return (get (1)); }
	int getPower (ID p) { return (get (p)); }
#else
	int get (ID p) { return ((int) a.Powers[p-2] - 0x7F); }
	int get2 () { return ((int) a.Power2 - POWER2_ZERO); }
	int get3 () { return ((int) a.Power3 - POWER3_ZERO); }
	int getPower (ID p) { return (p == 0 ? get2 () : p == 1 ? get3 () : get (p)); }
#endif
	int zeroval (ID p) { return ((1 << (bitfields[p*3+2] - 1)) - 1); }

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
	void add (small_prime_powers *s1, small_prime_powers *s2) {
#ifdef USE_POWER64
		c.Power64[0] = s1->c.Power64[0] + s2->c.Power64[0];
		c.Power64[1] = s1->c.Power64[1] + s2->c.Power64[1];
		c.Power64[2] = s1->c.Power64[2] + s2->c.Power64[2];
		c.Power64[3] = s1->c.Power64[3] + s2->c.Power64[3];
#if NUM_SMALL_PRIME_WORDS >= 5
		c.Power64[4] = s1->c.Power64[4] + s2->c.Power64[4];
#endif
#if NUM_SMALL_PRIME_WORDS >= 6
		c.Power64[5] = s1->c.Power64[5] + s2->c.Power64[5];
#endif
#if NUM_SMALL_PRIME_WORDS >= 7
		c.Power64[6] = s1->c.Power64[6] + s2->c.Power64[6];
#endif
#if NUM_SMALL_PRIME_WORDS >= 8
		c.Power64[7] = s1->c.Power64[7] + s2->c.Power64[7];
#endif
#if NUM_SMALL_PRIME_WORDS >= 9
		c.Power64[8] = s1->c.Power64[8] + s2->c.Power64[8];
#endif
#if NUM_SMALL_PRIME_WORDS >= 10
		c.Power64[9] = s1->c.Power64[9] + s2->c.Power64[9];
#endif
#if NUM_SMALL_PRIME_WORDS >= 11
		c.Power64[10] = s1->c.Power64[10] + s2->c.Power64[10];
#endif
#if NUM_SMALL_PRIME_WORDS >= 12
		c.Power64[11] = s1->c.Power64[11] + s2->c.Power64[11];
#endif
#endif
#ifdef USE_POWER128
		d.Power128[0] = _mm_add_epi32 (s1->d.Power128[0], s2->d.Power128[0]);
		d.Power128[1] = _mm_add_epi32 (s1->d.Power128[1], s2->d.Power128[1]);
#if NUM_SMALL_PRIME_WORDS >= 5
		d.Power128[2] = _mm_add_epi32 (s1->d.Power128[2], s2->d.Power128[2]);
#endif
#if NUM_SMALL_PRIME_WORDS >= 7
		d.Power128[3] = _mm_add_epi32 (s1->d.Power128[3], s2->d.Power128[3]);
#endif
#if NUM_SMALL_PRIME_WORDS >= 9
		d.Power128[4] = _mm_add_epi32 (s1->d.Power128[4], s2->d.Power128[4]);
#endif
#if NUM_SMALL_PRIME_WORDS >= 11
		d.Power128[5] = _mm_add_epi32 (s1->d.Power128[5], s2->d.Power128[5]);
#endif
#endif
#ifdef USE_POWER256
		e.Power256[0] = _mm256_add_epi32 (s1->e.Power256[0], s2->e.Power256[0]);
#if NUM_SMALL_PRIME_WORDS >= 5
		e.Power256[1] = _mm256_add_epi32 (s1->e.Power256[1], s2->e.Power256[1]);
#endif
#if NUM_SMALL_PRIME_WORDS >= 9
		e.Power256[2] = _mm256_add_epi32 (s1->e.Power256[2], s2->e.Power256[2]);
#endif
#endif
	}

	// Subtract a small prime powers array from this one
	void sub (small_prime_powers *small) { sub (this, small); }
	void sub (small_prime_powers *s1, small_prime_powers *s2) {
#ifdef USE_POWER64
		c.Power64[0] = s1->c.Power64[0] - s2->c.Power64[0];
		c.Power64[1] = s1->c.Power64[1] - s2->c.Power64[1];
		c.Power64[2] = s1->c.Power64[2] - s2->c.Power64[2];
		c.Power64[3] = s1->c.Power64[3] - s2->c.Power64[3];
#if NUM_SMALL_PRIME_WORDS >= 5
		c.Power64[4] = s1->c.Power64[4] - s2->c.Power64[4];
#endif
#if NUM_SMALL_PRIME_WORDS >= 6
		c.Power64[5] = s1->c.Power64[5] - s2->c.Power64[5];
#endif
#if NUM_SMALL_PRIME_WORDS >= 7
		c.Power64[6] = s1->c.Power64[6] - s2->c.Power64[6];
#endif
#if NUM_SMALL_PRIME_WORDS >= 8
		c.Power64[7] = s1->c.Power64[7] - s2->c.Power64[7];
#endif
#if NUM_SMALL_PRIME_WORDS >= 9
		c.Power64[8] = s1->c.Power64[8] - s2->c.Power64[8];
#endif
#if NUM_SMALL_PRIME_WORDS >= 10
		c.Power64[9] = s1->c.Power64[9] - s2->c.Power64[9];
#endif
#if NUM_SMALL_PRIME_WORDS >= 11
		c.Power64[10] = s1->c.Power64[10] - s2->c.Power64[10];
#endif
#if NUM_SMALL_PRIME_WORDS >= 12
		c.Power64[11] = s1->c.Power64[11] - s2->c.Power64[11];
#endif
#endif
#ifdef USE_POWER128
		d.Power128[0] = _mm_sub_epi32 (s1->d.Power128[0], s2->d.Power128[0]);
		d.Power128[1] = _mm_sub_epi32 (s1->d.Power128[1], s2->d.Power128[1]);
#if NUM_SMALL_PRIME_WORDS >= 5
		d.Power128[2] = _mm_sub_epi32 (s1->d.Power128[2], s2->d.Power128[2]);
#endif
#if NUM_SMALL_PRIME_WORDS >= 7
		d.Power128[3] = _mm_sub_epi32 (s1->d.Power128[3], s2->d.Power128[3]);
#endif
#if NUM_SMALL_PRIME_WORDS >= 9
		d.Power128[4] = _mm_sub_epi32 (s1->d.Power128[4], s2->d.Power128[4]);
#endif
#if NUM_SMALL_PRIME_WORDS >= 11
		d.Power128[5] = _mm_sub_epi32 (s1->d.Power128[5], s2->d.Power128[5]);
#endif
#endif
#ifdef USE_POWER256
		e.Power256[0] = _mm256_sub_epi32 (s1->e.Power256[0], s2->e.Power256[0]);
#if NUM_SMALL_PRIME_WORDS >= 5
		e.Power256[1] = _mm256_sub_epi32 (s1->e.Power256[1], s2->e.Power256[1]);
#endif
#if NUM_SMALL_PRIME_WORDS >= 9
		e.Power256[2] = _mm256_sub_epi32 (s1->e.Power256[2], s2->e.Power256[2]);
#endif
#endif
	}

	// Returns true if none of the powers are negative
	int isMPFN ()
#if defined(VERY_COMPRESSED_SMALL_PRIMES) || defined(COMPRESSED_SMALL_PRIMES)
		{ return (c.Power64[1] == zerovals[1] && c.Power64[2] == zerovals[2] && c.Power64[3] == zerovals[3] &&
#if NUM_SMALL_PRIME_WORDS >= 5
			  c.Power64[4] == zerovals[4] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 6
			  c.Power64[5] == zerovals[5] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 7
			  c.Power64[6] == zerovals[6] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 8
			  c.Power64[7] == zerovals[7] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 9
			  c.Power64[8] == zerovals[8] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 10
			  c.Power64[9] == zerovals[9] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 11
			  c.Power64[10] == zerovals[10] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 12
			  c.Power64[11] == zerovals[11] &&
#endif
			  get2() >= 0 && get3() >= 0 && get(2) >= 0 && get(3) >= 0 && get(4) >= 0 && get(5) >= 0 && get(6) >= 0); }
#else
		{ return (c.Power64[1] == zerovals[1] && c.Power64[2] == zerovals[2] && c.Power64[3] == zerovals[3] &&
#if NUM_SMALL_PRIME_WORDS >= 5
			  c.Power64[4] == zerovals[4] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 6
			  c.Power64[5] == zerovals[5] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 7
			  c.Power64[6] == zerovals[6] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 8
			  c.Power64[7] == zerovals[7] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 9
			  c.Power64[8] == zerovals[8] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 10
			  c.Power64[9] == zerovals[9] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 11
			  c.Power64[10] == zerovals[10] &&
#endif
#if NUM_SMALL_PRIME_WORDS >= 12
			  c.Power64[11] == zerovals[11] &&
#endif
			  get2() >= 0 && get3() >= 0 && get(2) >= 0 && get(3) >= 0 && get(4) >= 0 && get(5) >= 0); }
#endif

	// Return the index of the multiplier
	int multiplier ();

	// Routines to help working on semi-small primes
#if defined(VERY_COMPRESSED_SMALL_PRIMES) || defined(COMPRESSED_SMALL_PRIMES)
	int first_semi_block_needing_work () { return (next_semi_block_needing_work (NUM_SMALL_PRIME_WORDS)); }
	int next_semi_block_needing_work (int blk) { while (--blk >= NUM_WAC_A_MOLE_WORDS) if (!is_semi_block_finished (blk)) return (blk); return (0); }
	int is_semi_block_finished (int blk) { return (c.Power64[blk] == zerovals[blk]); }
	int random_semi_in_block_needing_work (int blk)
	{
		int	r;
		unsigned long i;
		// Get a random shift count
		r = (int) randoms255[randoms255_index++] & 63;
		randoms255_index &= 2047;
		// Apply random shift, find first set bit
		_BitScanForward64 (&i, _rotr64 (c.Power64[blk] ^ zerovals[blk], r));
		i = (i + r) & 63;
		// Convert set bit into prime index
		return (inverse_bitfield_map[blk][i]);
	}
#else
	int first_semi_block_needing_work () { return (next_semi_block_needing_work (NUM_SMALL_PRIME_WORDS); }
	int next_semi_block_needing_work (int blk) { while (--blk >= NUM_WAC_A_MOLE_WORDS) if (c.Power64[blk] != 0x7F7F7F7F7F7F7F7FULL) return (blk); return (0); }
	int is_semi_block_finished (int blk) { return (c.Power64[blk] == 0x7F7F7F7F7F7F7F7FULL); }
	int random_semi_in_block_needing_work (int blk)
	{
		int	r;
		unsigned long i;
		// Get a random shift count
		r = (int) randoms255[randoms255_index++] & 63;
		randoms255_index &= 2047;
		// Apply random shift, find first set bit
		_BitScanForward64 (&i, _rotr64 (c.Power64[blk] ^ 0x7F7F7F7F7F7F7F7FULL, r));
		i = (i + r) & 63;
		// Convert set bit into prime index
		return (blk * 8 - 2 + (i / 8));
	}
#endif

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
			uint8_t Powers[NUM_SMALL_PRIMES-2];
		} a;
		struct {
			uint32_t Power32[NUM_SMALL_PRIME_WORDS*2];
		} b;
		struct {
			uint64_t Power64[NUM_SMALL_PRIME_WORDS];
		} c;
		struct {
			__m128i Power128[NUM_SMALL_PRIME_WORDS/2];
		} d;
		struct {
			__m256i Power256[NUM_SMALL_PRIME_WORDS/4];
		} e;
	};

	// Keep track of how close we are to an integer MPFN index.  This was not found to be very useful.
#ifdef FLTCHK
	void setMPFNindex (sigma_chain *sc) { mpfn_index = sc->get_mpfn_index (); }
	void addtoMPFNindex (sigma_chain *sc) { addtoMPFNindex (this, sc); }
	void addtoMPFNindex (small_prime_powers *src, sigma_chain *sc) { mpfn_index = src->mpfn_index * sc->get_mpfn_index (); }
	void subfromMPFNindex (sigma_chain *sc) { mpfn_index *= sc->get_mpfn_index_inv (); }
	double	mpfn_index;
#else
	void setMPFNindex (sigma_chain *sc) { }
	void addtoMPFNindex (sigma_chain *sc) { }
	void addtoMPFNindex (small_prime_powers *src, sigma_chain *sc) { }
	void subfromMPFNindex (sigma_chain *sc) { }
#endif
};


// This class is used in "scoring" our current search state and selecting a random small prime power to work on next

class score_and_select {
public:
	// Constructor
	score_and_select () { }

	// Score current search state 
	void score_it (small_prime_powers *s) {
		uint64_t  tmp;

#if defined(VERY_COMPRESSED_SMALL_PRIMES)		// Compressed small prime using PEXT instruction (which lets us support other than 8-bit values!)
#if SEARCH_DEPTH <= 5
		tmp = isgeneralized0x7F (s->c.Power64[0], 0x0101010000000000ULL, 0x8080800000000000ULL);
#else
		tmp = 0;
#endif
		tmp += isgeneralized0x7F (s->c.Power64[1], 0x0410408104104081ULL, 0x8208204082082040ULL) << 3;
#if NUM_WAC_A_MOLE_WORDS >= 3
		tmp += isgeneralized0x7F (s->c.Power64[2], 0x0842104108421041ULL, 0x8421082084210820ULL) << 13;
#endif
#if NUM_WAC_A_MOLE_WORDS >= 4
		tmp += isgeneralized0x7F (s->c.Power64[3], 0x1110842111108421ULL, 0x8888421088884210ULL) << 25;
#endif
#if NUM_WAC_A_MOLE_WORDS >= 5
		tmp += isgeneralized0x7F (s->c.Power64[4], 0x1110842111108421ULL, 0x8888421088884210ULL) << 39;
#endif
		// Convert from is0x7F to isnot0x7F
		tmp = ~tmp;

#elif defined(COMPRESSED_SMALL_PRIMES)		// Compressed small prime using PEXT instruction (which lets us support other than 8-bit values!)
#if SEARCH_DEPTH <= 5
		tmp = isgeneralized0x7F (s->c.Power64[0], 0x0101010000000000ULL, 0x8080800000000000ULL);
#else
		tmp = 0;
#endif
		tmp += isgeneralized0x7F (s->c.Power64[1], 0x0410408102040810ULL, 0x8208204081020400ULL) << 3;
#if NUM_WAC_A_MOLE_WORDS >= 3
		tmp += isgeneralized0x7F (s->c.Power64[2], 0x0410410404104104ULL, 0x8208208082082080ULL) << 12;
#endif
#if NUM_WAC_A_MOLE_WORDS >= 4
		tmp += isgeneralized0x7F (s->c.Power64[3], 0x0842108404104104ULL, 0x8421084082082080ULL) << 22;
#endif
#if NUM_WAC_A_MOLE_WORDS >= 5
		tmp += isgeneralized0x7F (s->c.Power64[4], 0x0842108408421084ULL, 0x8421084084210840ULL) << 33;
#endif
#if NUM_WAC_A_MOLE_WORDS >= 6
		tmp += isgeneralized0x7F (s->c.Power64[5], 0x0842108408421084ULL, 0x8421084084210840ULL) << 45;
#endif
		// Convert from is0x7F to isnot0x7F
		tmp = ~tmp;

#else
#ifdef SSE_SCORING		// SSE version
		__m128i	sse_tmp;
		// Use PCMPEQB to see which powers are not zero
		sse_tmp = _mm_cmpeq_epi8 (s->d.Power128[0], M128_ZERO_POWERS);
		// Use PMOVMSKB to convert the 16 comparisons into one integer
		tmp = _mm_movemask_epi8 (sse_tmp);
		// Repeat for for remaining wac-a-mole primes
		sse_tmp = _mm_cmpeq_epi8 (s->d.Power128[1], M128_ZERO_POWERS);
		tmp += (uint64_t) _mm_movemask_epi8 (sse_tmp) << 16;
#if NUM_WAC_A_MOLE_WORDS >= 5
		sse_tmp = _mm_cmpeq_epi8 (s->d.Power128[2], M128_ZERO_POWERS);
		tmp += (uint64_t) _mm_movemask_epi8 (sse_tmp) << 32;
#endif
#if NUM_WAC_A_MOLE_WORDS >= 7
		sse_tmp = _mm_cmpeq_epi8 (s->d.Power128[3], M128_ZERO_POWERS);
		tmp += (uint64_t) _mm_movemask_epi8 (sse_tmp) << 48;
#endif
		tmp = ~tmp;

#else				// POPCNT version

		// Find which wac-a-mole small primes need work (power != 0x7F)
		tmp = 0;
#if SEARCH_DEPTH <= 4
		tmp += isnot0x7F (s->c.Power64[0]) >> 7;
#endif
		tmp += isnot0x7F (s->c.Power64[1]) >> 6;
		tmp += isnot0x7F (s->c.Power64[2]) >> 5;
		tmp += isnot0x7F (s->c.Power64[3]) >> 4;
#if NUM_WAC_A_MOLE_WORDS >= 5
		tmp += isnot0x7F (s->c.Power64[4]) >> 3;
#endif
#if NUM_WAC_A_MOLE_WORDS >= 6
		tmp += isnot0x7F (s->c.Power64[5]) >> 2;
#endif
#if NUM_WAC_A_MOLE_WORDS >= 7
		tmp += isnot0x7F (s->c.Power64[6]) >> 1;
#endif
#if NUM_WAC_A_MOLE_WORDS >= 8
		tmp += isnot0x7F (s->c.Power64[7]);
#endif

//if (tmp & 0x0004000000000000ULL) tmp &= ~0x0000020000000200ULL;		// if 73, clear 37,19
//if (tmp & 0x0000020000000000ULL) tmp &= ~0x0000000000000200ULL;		// if 37, clear 19
//if (tmp & 0x0000000002000000ULL) tmp &= ~0x0000000200000000ULL;		// if 61, clear 31
#endif
#endif

		// Mask out the search primes and the hyperpower
		tmp &= SCORE_MASK;

		// Save the mask for routine that returns a random prime needing work
		needs_work_mask = tmp;

		// Count bits in mask.  Use POPCNT  (not avail on all processors)
		num_needing_work = (int) _mm_popcnt_u64 (tmp);

		// Set the score
		score = num_needing_work;

		// Adjust the score for search powers that are out of whack for generating an MPFN.
#ifdef STRICT_SCORING
#if SEARCH_DEPTH == 3
		score += abs(s->get(3)) * 6;				// Reward prime 7 close to zero
#elif SEARCH_DEPTH == 4
		score += abs(s->get(3)) * 4 + abs(s->get(4)) * 8;	// Reward prime 7,11 close to zero
#elif SEARCH_DEPTH == 5
		score += abs(s->get(3)) * 4 + (abs(s->get(4)) + abs(s->get(5))) * 8;		// Reward primes 7,11,13 close to zero
#elif SEARCH_DEPTH == 6
		score += abs(s->get(3)) * 2 + (abs(s->get(4)) + abs(s->get(5))) * 4 + abs(s->get(6)) * 8; // Reward primes 7,11,13,17 close to zero
#elif SEARCH_DEPTH >= 7
		score += abs(s->get(3)) * 2 + (abs(s->get(4)) + abs(s->get(5))) * 4 + (abs(s->get(6)) + abs(s->get(7))) * 8; // Reward primes 7,11,13,17,19 close to zero
#elif SEARCH_DEPTH >= 8
		score += abs(s->get(3)) * 2 + (abs(s->get(4)) + abs(s->get(5))) * 4 + (abs(s->get(6)) + abs(s->get(7)) + abs(s->get(8))) * 8; // Reward primes 7,11,13,17,19,23 close to zero
#endif
#endif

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

		// COMPRESSED_SMALL_PRIMES using PEXT instruction (which lets us support other than 8-bit values!)
#if defined(VERY_COMPRESSED_SMALL_PRIMES) || defined(COMPRESSED_SMALL_PRIMES)
		// Clear locked primes from the needs work mask
		needs_work_mask &= ~(locked >> 4);

		// SSE version
#elif defined(SSE_SCORING)
		// Clear locked primes from the needs work mask
		needs_work_mask &= ~(locked << 2);

#else				// POPCNT version
		// Clear locked primes from the needs work mask
		Locked primes not supported due to convoluted needs work mask
		// Convert s to small-prime-index
		//return (((s & 7) << 3) + (s >> 3) - 2);
#endif
		// Count bits in mask.  Use POPCNT  (not avail on all processors)
		num_needing_work = (int) _mm_popcnt_u64 (needs_work_mask);
	}

	// Return the score
	int get_score () { return score; }

	// Return number of wac-a-mole primes not in balance (needing work)
	int get_num_needing_work () { return num_needing_work; }

	// Return the next random wac-a-mole prime to work on
	int get_next_work_needed () {
		unsigned int r;      // Random number from 0 to num_needing_work-1

		// pick a random prime
		r = ((int) randoms255[randoms255_index++] * num_needing_work) >> 8;
		randoms255_index &= 2047;

		// COMPRESSED_SMALL_PRIMES using PEXT instruction (which lets us support other than 8-bit values!)
#if defined(VERY_COMPRESSED_SMALL_PRIMES) || defined(COMPRESSED_SMALL_PRIMES)
		// Adapted from code by Juha Järvi found on Stanford's bit hacks web page
		// Input r: bit's desired rank [0-63].
		unsigned int s;      // Output: Resulting position of bit with rank r [1-64]
		unsigned int c;      // Intermediate temporaries for bit count.
		int	pick;

#if NUM_WAC_A_MOLE_WORDS >= 4
		c = (int) _mm_popcnt_u64 (needs_work_mask & 0xFFFFFFFF);
		// s = 0; if (r >= c) {s += 32; r -= c; }
		pick = (r >= c); s = pick << 5; r -= pick * c;
#else
		s = 0;
#endif
		c = (int) _mm_popcnt_u64 ((needs_work_mask >> s) & 0xFFFF);
		// if (r >= c) {s += 16; r -= c; }
		pick = (r >= c); s += pick << 4; r -= pick * c;

		c = (int) _mm_popcnt_u64 ((needs_work_mask >> s) & 0xFF);
		// if (r >= c) {s += 8; r -= c; }
		pick = (r >= c); s += pick << 3; r -= pick * c;

		// Use lookup table to find r-th set bit in byte
		s += bitset_lookup[(needs_work_mask >> s) & 0xFF][r];

		// Clear the bit from the mask so that this prime isn't selected in succeeding calls
		needs_work_mask = needs_work_mask & ~(1ULL << s);
		num_needing_work--;

		// Convert s to small-prime-index
		return (s + 4);

		// SSE version
#elif defined(SSE_SCORING)
		// Adapted from code by Juha Järvi found on Stanford's bit hacks web page
		// Input r: bit's desired rank [0-63].
		unsigned int s;      // Output: Resulting position of bit with rank r [1-64]
		unsigned int c;      // Intermediate temporaries for bit count.
		int	pick;

#if WAC_A_MOLE_LIMIT >= 38
		c = _mm_popcnt_u64 (needs_work_mask & 0xFFFFFFFF);
		// s = 0; if (r >= c) {s += 32; r -= c; }
		pick = (r >= c); s = pick << 5; r -= pick * c;
#else
		s = 0;
#endif
		c = _mm_popcnt_u64 ((needs_work_mask >> s) & 0xFFFF);
		// if (r >= c) {s += 16; r -= c; }
		pick = (r >= c); s += pick << 4; r -= pick * c;

		c = _mm_popcnt_u64 ((needs_work_mask >> s) & 0xFF);
		// if (r >= c) {s += 8; r -= c; }
		pick = (r >= c); s += pick << 3; r -= pick * c;

		// Use lookup table to find r-th set bit in byte
		s += bitset_lookup[(needs_work_mask >> s) & 0xFF][r];

		// Clear the bit from the mask so that this prime isn't selected in succeeding calls
		needs_work_mask = needs_work_mask & ~(1ULL << s);
		num_needing_work--;

		// Convert s to small-prime-index
		return (s - 2);

#else				// POPCNT version
		// Adapted from code by Juha Järvi found on Stanford's bit hacks web page
		// Input r: bit's desired rank [0-63].
		unsigned int s;      // Output: Resulting position of bit with rank r [1-64]
		unsigned int c;      // Intermediate temporaries for bit count.
		int	pick;

		c = _mm_popcnt_u64 (needs_work_mask & 0xFFFFFFFF);
		// s = 0; if (r >= c) {s += 32; r -= c; }
		pick = (r >= c); s = pick << 5; r -= pick * c;

		c = _mm_popcnt_u64 ((needs_work_mask >> s) & 0xFFFF);
		// if (r >= c) {s += 16; r -= c; }
		pick = (r >= c); s += pick << 4; r -= pick * c;

		c = _mm_popcnt_u64 ((needs_work_mask >> s) & 0xFF);
		// if (r >= c) {s += 8; r -= c; }
		pick = (r >= c); s += pick << 3; r -= pick * c;

		// Use lookup table to find r-th set bit in byte
		s += bitset_lookup[(needs_work_mask >> s) & 0xFF][r];

		// Clear the bit from the mask so that this prime isn't selected in succeeding calls
		needs_work_mask = needs_work_mask & ~(1ULL << s);
		num_needing_work--;

		// Convert s to small-prime-index
		return (((s & 7) << 3) + (s >> 3) - 2);
#endif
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
	sigma_chain *get_sigma_chain (int p, int pow) { return (Array[p]->Array[pow]); }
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
#ifdef USE_POWER256
	void * operator new (size_t size) { return aligned_alloc (32, size); }
#endif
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
	// Return the list of medium-sized prime powers
	ID *get_medium_list () { return (MediumPrimeList); }
	// Return the list of large-sized prime powers
	ID *get_large_list () { return (LargePrimeList); }
	// Return the number of medium-sized prime powers
	int get_num_medium () { return (NumMedium); }
	// During sigma_chain init for medium primes, subtract one sigma chain from another
	void sub_sc (sigma_chain *subsc) { get_small_powers()->sub (subsc->get_small_powers()); }
	// Multiplier for computing mpfn_index
#ifdef FLTCHK
	double	get_index_mult () { return index_mult; }
	double	get_index_mult_inv () { return index_mult_inv; }
	double	index_mult;
	double	index_mult_inv;
#endif

private:
	// Small prime numbers produced by this sigma chain
	small_prime_powers Small;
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
	search_state () {}
	// Destructor
	~search_state () {}

	// See if mpfn is already known
	int isNewMPFN ();

	// Print out a newly found MPFN!
	void winner ();

	// Finish off a search.  See if it results in a mpfn
	void finish_search ();
	int strategy_1 ();		// Score-less wac-a-mole search
	int strategy_2 ();		// Use scoring to select first wac-a-mole that improves score
	int strategy_3 ();		// "Lock-in" small prime sigma chains that would undo current medium prime sigma chains
	int strategy_4 ();		// "Lock-in" small prime sigma chains and scoring

//	int full_search (score_and_select *score, int depth);
#if NUM_SEMI_SMALL_PRIMES > 0
	int work_on_semis (unsigned char *trial_small_powers, small_prime_powers *trial_net_powers, unsigned char *locked_list = NULL); // Work on the semi-small primes
#endif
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
		memset (small_powers, 0, sizeof (small_powers));	// Clear the small powers
		medium_powers_above_one.clear();			// Clear the medium powers
		work_on_queue ();					// Do the initial medium power conflict check (prior to testing heuristics)
	}

	// Work on resolving the medium powers.  Returns success if all conflicts resolved.
	void work_on_queue (bool count_in_stats = FALSE, unsigned char *contributing_small_primes = NULL);
	int is_conflicted () { return (conflicted); }

	// Print the search state
	friend std::ostream& operator<< (std::ostream &os, search_state &ss);

	// Fill a map with all the small and medium prime powers used in creating this search result
	void make_powers_map (std::map<ID,int> &Powers);
//void make_powers_map2 (std::map<ID,int> &Powers);

	// Traverse the search tree positioning us on the next item to either prune or work on
	// Returns true for success, false for end of search tree
	bool traverse ();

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
	} net_stats[3][NUM_SMALL_PRIMES];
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
				if (p == SEARCH_DEPTH+1) std::cout << "Set" << i << ": "; else std::cout << ',';
				std::cout << prime_database.get_prime_string (p) << ':' << net_stats[i][p].min << '+' << net_stats[i][p].max;
			}
			std::cout << '\n' << std::flush;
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
	int	search_powers[SEARCH_DEPTH+1];		// Smallest powers
	unsigned char small_powers[NUM_SMALL_PRIMES];	// Powers for wac-a-mole and semi-small primes
	std::map<ID,char> medium_powers_above_one;	// We assume medium powers are zero or one.  These are the exceptions.

	// The powers produced by the added sigma chains.  We track the difference between the power of added sigma chains and
	// the powers produced by those sigma chains.  Snapshots of the "net" sigma chains are kept as we descend the search_depth primes.
	small_prime_powers net_powers[SEARCH_DEPTH+1];	// The net powers, one for each level of the search tree
	//std::map<ID,char> saved_medium_powers_above_one;	// Copy of the medium powers greater than one
	int	search_depth;				// How far down the search depth tree we've descended
	int	conflicted;				// TRUE if last work_on_queue failed due to a loop
};


//
// Global variables
//

static ID *ListBuffer = NULL;
static int ListBufferSize = 0;
static ID *BigListBuffer = NULL;
static int BigListBufferSize = 0;
static int Winners = 0;
static int SubstWinners = 0;
static int Losers = 0;

//
// Utility Routines
//

// Finding a sigma chain failed
void sigma_chain_failure (
	int	p,
	int	pow)
{
static int last_p = 0;
static int last_pow = 0;
	if (quiet_sigma_chain_failure) return;
	if (p == last_p && pow <= last_pow) return;
	last_p = p;
	last_pow = pow;
	std::cout << "Sigma chain not found: " << prime_database.get_prime_string (p) << '^' << pow << '\n' << std::flush;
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

// Debug code that computes the current MPFN index.  It should be less than 12.
void foof (small_prime_powers *s) {
int j; double q = 1.0;
for (j = 0; j < NUM_SMALL_PRIMES; j++){
	int mp;
	mp = (j == 0) ? s->get2() : (j == 1) ? s->get3() : s->get (j);
if (mp > 0) while (mp) q *= (float) prime_database.get_prime_value (j), mp--;
if (mp < 0) while (mp) q /= (float) prime_database.get_prime_value (j), mp++;
}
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


// Increment a small power during the formation of a sigma chain.  Necessary so that adding negative values doesn't cause carries during 32/64-bit math.
void small_prime_powers::adjust (
	ID	prime,
	int16_t	pow)
{
	int64_t power64 = pow;
	power64 <<= bitfields[prime*3+1];
#ifdef USE_POWER64			// Adding 64-bit quantities
	c.Power64[bitfields[prime*3]] += power64;
#else					// Adding 32-bit quantities (no carry allowed into upper word)
	if (bitfields[prime*3+1] >= 32)
		c.Power64[bitfields[prime*3]] += power64;
	else {
		c.Power64[bitfields[prime*3]] =
			(c.Power64[bitfields[prime*3]] & 0xFFFFFFFF00000000ULL) +
			((c.Power64[bitfields[prime*3]] + power64) & 0xFFFFFFFFULL);
#endif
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
		for (ID i = 0; i < NUM_SMALL_PRIMES; i++)
			c.Power64[bitfields[i*3]] |= bfi64 (c.Power64[bitfields[i*3]], bitfields[i*3+1], bitfields[i*3+2], zeroval (i));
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
	forced_add (2);
	// Very compressed small primes are not stored in the small prime powers array in linear order (but IDs need to be linear)
#ifdef VERY_COMPRESSED_SMALL_PRIMES
	if (SEARCH_DEPTH > 8) { std::cout << "VERY_COMPRESSED_SMALL_PRIMES incompatible with SEARCH_DEPTH > 8 due to reordered primes\n"; exit (1); }
	for (p = 3; p <= 23; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 37; p <= 43; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 29; p <= 31; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 47; p <= 67; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 79; p <= 97; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 71; p <= 73; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 101; p <= 137; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 163; p <= 167; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	forced_add (179);
	for (p = 139; p <= 157; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 191; p <= 193; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	forced_add (199); forced_add (173); forced_add (181); forced_add (197); forced_add (211);
	for (p = 229; p <= 239; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 223; p <= 227; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	forced_add (263); forced_add (277);
	for (p = 241; p <= 257; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	forced_add (281); forced_add (307); forced_add (337); forced_add (379);
	for (p = 269; p <= 271; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 283; p <= 293; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 311; p <= 331; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 347; p <= 373; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 383; p <= 787; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	for (p = 809; p <= 853; p += 2) { if (! isprime (p)) continue; forced_add (p); }
	forced_add (859); forced_add (877); forced_add (881); forced_add (911); forced_add (919); forced_add (937);
	forced_add (941); forced_add (953); forced_add (991); forced_add (1093); forced_add (1129); forced_add (1171);
	forced_add (1201); forced_add (1279); forced_add (1723); forced_add (1801); forced_add (1861);
	forced_add (1873); forced_add (3121); forced_add (3541); forced_add (3833); forced_add (5419);
#else
	for (p = 3; p < 1000; p += 2) { if (! isprime (p)) continue; forced_add (p); }
#endif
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
	if (prime <= 16384) return (Map [get_hash_value (prime)]);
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
	prime_database.set_sigma_chain_count (prime, power);
	if (ListBufferSize < 100) {
		ListBuffer = (ID *) malloc (LIST_SIZE * sizeof (ID));
		ListBufferSize = LIST_SIZE;
	}
	if (BigListBufferSize < 100) {
		BigListBuffer = (ID *) malloc (BIG_LIST_SIZE * sizeof (ID));
		BigListBufferSize = BIG_LIST_SIZE;
	}
	NumMedium = 0;
	MediumPrimeList = ListBuffer;
	LargePrimeList = NULL;
#ifdef FLTCHK
	double p;
	p = atof (prime_database.get_prime_string (prime));
	index_mult = (pow (p, power+1) - 1.0) / (p - 1.0);
	index_mult /= pow (p, power);
	index_mult_inv = 1.0 / index_mult;
#endif
}
void sigma_chain::add_small (
	ID	prime,
	int16_t pow)
{
	Small.add (prime, pow);
}
void sigma_chain::add_medium (
	ID	prime)
{
	add_to_list (prime);
	NumMedium++;
#ifdef FLTCHK
	if (prime) {
		double p;
		p = atof (prime_database.get_prime_string (prime));
		index_mult *= (p + 1.0) / p;
		index_mult_inv = 1.0 / index_mult;
	}
#endif
}
void sigma_chain::add_large (
	ID	prime)
{
	if (LargePrimeList == NULL) {
		add_to_list (0);
		LargePrimeList = BigListBuffer;
	}
	add_to_big_list (prime);
#ifdef FLTCHK
	if (prime) {
		double p;
		p = atof (big_prime_database.get_prime_string (prime));
		index_mult *= (p + 1.0) / p;
		index_mult_inv = 1.0 / index_mult;
	}
#endif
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


#ifdef debugg
// Build a map of all the primes and powers (not including big primes)
void search_state::make_powers_map2(std::map<ID,int> &Powers)
{
	ID	p, *m;
	sigma_chain *sc;
	std::map<ID,char>::iterator it2;

	for (p = 0; p <= SEARCH_DEPTH; p++) {
		if (search_powers[p] == 0) continue;
		Powers[p] = search_powers[p];
		sc = sigma_chain_database.get_sigma_chain (p, search_powers[p]);
std::cout << "Added " << prime_database.get_prime_string (p) << " ^ " << search_powers[p] << " med: ";
for (m = sc->get_medium_list (); *m; m++) std::cout << prime_database.get_prime_string (*m) << ",";
std::cout << '\n';
		for (m = sc->get_medium_list (); *m; m++) Powers[*m]++;
	}
	for (p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++) {
		if (small_powers[p] == 0) continue;
		Powers[p] = small_powers[p];
		sc = sigma_chain_database.get_sigma_chain (p, small_powers[p]);
std::cout << "Added " << prime_database.get_prime_string (p) << " ^ " << small_powers[p] << " med: ";
for (m = sc->get_medium_list (); *m; m++) std::cout << prime_database.get_prime_string (*m) << ",";
std::cout << '\n';
		for (m = sc->get_medium_list (); *m; m++) Powers[*m]++;
	}
	for (it2 = medium_powers_above_one.begin(); it2 != medium_powers_above_one.end(); it2++) {
		sc = sigma_chain_database.get_sigma_chain (it2->first, it2->second);
std::cout << "Added medium " << prime_database.get_prime_string (it2->first) << " ^ " << (int) it2->second << " med: ";
for (m = sc->get_medium_list (); *m; m++) std::cout << prime_database.get_prime_string (*m) << ",";
std::cout << '\n';
		for (m = sc->get_medium_list (); *m; m++) Powers[*m]++;
		sc = sigma_chain_database.get_sigma_chain (it2->first, 1);
std::cout << "Subtracting " << (int) it2->second << " of med: ";
for (m = sc->get_medium_list (); *m; m++) std::cout << prime_database.get_prime_string (*m) << ",";
std::cout << '\n';
		for (m = sc->get_medium_list (); *m; m++) {
			if (Powers[*m] == it2->second) Powers.erase (*m);
			else Powers[*m] -= it2->second;
		}
	}
}
#endif



// Work on the resolving any conflicts in the medium powers.  Ideally all medium powers are zero or one, but sometimes a conflict occurs
// and we must resort to higher powers.  It is important that NUM_SMALL_PRIMES is large enough so that conflicts are not too common.
void search_state::work_on_queue (
	bool	count_in_stats,				// True if this call should be included in the stats
	unsigned char *contributing_small_primes)	// Optional returned bit array of small primes that resulted in medium_powers_above_one
{
	ID	p, *m, failed_chain;
	sigma_chain *sc;
	std::map<ID,int> medium_powers;
	std::map<ID,int>::reverse_iterator it;
	std::map<ID,char>::iterator it2;
	int	i, done;

	if (count_in_stats) WOQ_CALLS++;

// Add up all the medium powers in the added sigma chains

start_timer (4);
	for (p = 0; p <= SEARCH_DEPTH; p++) {
		if (search_powers[p] == 0) continue;
		sc = sigma_chain_database.get_sigma_chain (p, search_powers[p]);
		for (m = sc->get_medium_list (); *m; m++) medium_powers[*m]++;
	}
	for (p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++) {
		if (small_powers[p] == 0) continue;
		sc = sigma_chain_database.get_sigma_chain (p, small_powers[p]);
		for (m = sc->get_medium_list (); *m; m++) medium_powers[*m]++;
	}
	for (it2 = medium_powers_above_one.begin(); it2 != medium_powers_above_one.end(); it2++) {
		sc = sigma_chain_database.get_sigma_chain (it2->first, it2->second);
		for (m = sc->get_medium_list (); *m; m++) medium_powers[*m]++;
		sc = sigma_chain_database.get_sigma_chain (it2->first, 1);
		for (m = sc->get_medium_list (); *m; m++) medium_powers[*m] -= it2->second;
		// Make sure this medium is in the medium_powers map so that the loop below will check that this medium is in a balanced state
		if (medium_powers.find (it2->first) == medium_powers.end()) medium_powers[it2->first] = 0;
	}

// Correct medium powers as necessary

	failed_chain = 0;
	for (i = 0; i < BIG_SETTLE_COUNT; i++) {
		done = TRUE;		// Assume we will not find any conflicts
		for (it = medium_powers.rbegin(); it != medium_powers.rend(); it++) {
			int	old_power, new_power;

			// Bypass prime where we could not get a sigma chain in hopes the medium power eventually changes
			p = it->first;
			if (p == failed_chain) continue;

			// Check if we need to undo a previously added high-power sigma chain
			new_power = it->second;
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
			if (count_in_stats) { WOQ_DID_WORK++; count_in_stats = 0; }
//std::cout << prime_database.get_prime_string (p) << " from " << old_power << " to " << new_power << '\n';

			// Subtract the old high-power sigma chain
			if (old_power > 1) {
				sc = sigma_chain_database.get_sigma_chain (p, old_power);
				net_powers[SEARCH_DEPTH].sub (sc->get_small_powers ());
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
	end_timer (4);

// Generate the returned bit array of all the small primes that contributed to the medium_powers_above_one

	if (contributing_small_primes != NULL) {
		memset (contributing_small_primes, 0, divide_rounding_up (NUM_SMALL_PRIMES, 8));
		for (p = 0; p <= SEARCH_DEPTH; p++) {
			if (search_powers[p] == 0) continue;
			sc = sigma_chain_database.get_sigma_chain (p, search_powers[p]);
			for (m = sc->get_medium_list (); *m; m++) if (medium_powers[*m] > 1) { bitset (contributing_small_primes, p); break; }
		}
		for (p = SEARCH_DEPTH+1; p < NUM_SMALL_PRIMES; p++) {
			if (small_powers[p] == 0) continue;
			sc = sigma_chain_database.get_sigma_chain (p, small_powers[p]);
			for (m = sc->get_medium_list (); *m; m++) if (medium_powers[*m] > 1) { bitset (contributing_small_primes, p); break; }
		}
	}

// Return success if there were no failed chains and we finished before the settle_count expired

	conflicted = failed_chain || !done;
//	if (conflicted) std::cout << "Looped!\n";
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

void search_state::winner ()
{
	std::cout << "\n\n";
	if (NUM_KNOWN_MPFNS && isNewMPFN ()) std::cout << "Possible new ";
	std::cout << "MPFN:\n";
	std::cout << net_powers[SEARCH_DEPTH].multiplier();
	if (SEARCHING) {
		struct tm *loc;
		time_t long_time;
		char	buf[20];
		time (&long_time);
		loc = localtime (&long_time);
		sprintf (buf, "|%d-%02d-%02d|", loc->tm_year+1900, loc->tm_mon+1, loc->tm_mday);
		std::cout << buf << DISCOVERER;
		if (strcmp (DISCOVERER, "Woltman") != 0) std::cout << "&Woltman";
	}
	std::cout << '|' << *this << "\n\n" << std::flush;
	Winners++;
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
	for (int j = 0; (unsigned char) j < sub->num_powers; j++) {
		int i = sub->x[j].prime;

		if (print)
			std::cout << "Replacing " << prime_database.get_prime_string (i) << '^' << (int) sub->x[j].powers[direction]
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
				std::cout << "Pre-substitution\n" << *this << '\n';
				apply_subst (sub, direction, 1);
				if (net_powers[SEARCH_DEPTH].isMPFN ()) {
					winner ();
					SubstWinners++;
				}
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
#if NUM_SEMI_SMALL_PRIMES > 0
int search_state::work_on_semis (
	unsigned char *trial_small_powers,
	small_prime_powers *trial_net_powers,
	unsigned char *locked_list)
{
	int	i, blk, j, changed;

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

			p = trial_net_powers->random_semi_in_block_needing_work (blk);
			if (locked_list != NULL && bittst (locked_list, p)) {
				j += 4;	// Hack! Find a better solution! don't dwell too long on a blk containing out-of-whack locked semi
				continue;
			}
			old_power = trial_small_powers[p];
			new_power = old_power + trial_net_powers->get (blk, p);
			net_stat (2, p, trial_net_powers->get (blk, p));
			if (old_power) {
				sc = sigma_chain_database.get_sigma_chain (p, old_power);
				trial_net_powers->sub (sc->get_small_powers ());
			}
			if (new_power > 0) {
				sc = sigma_chain_database.semi_carefully_get_sigma_chain (p, new_power);
				if (sc == NULL) {
					new_power = old_power;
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
	return (changed);
}
#endif

// We are close to a small primes solution.  Do a full search in hopes of finding a solution.  Return TRUE is a solution is found.
#if 0
int search_state::full_search (
	score_and_select *score,
	int	depth)
{
	int	i, adjusted_score2;

// To avoid loops, we only search so deep

	if (depth > FULL_SEARCH_DEPTH) return (FALSE);
	depth++;

// Loop through all the powers in the work_needed array

	while (score->get_num_needing_work ()) {
		int	power, old_power, more_power;
		sigma_chain *sc;
		score_and_select score2;

// Create a small_prime_powers array for easy rollback and adjust the power

		i = score->get_next_work_needed ();

		more_power = s->get (i);

		snapshot (&sp, FALSE);
		sp.copy (s);

		old_power = Powers[i];
		if (old_power) {
			sc = sigma_chain_database.get_sigma_chain (i, old_power);
			SUB_FAST (&sp, sc->get_small_powers ());
		}
		power = old_power + more_power;
		if (power < 0) power = 0;
		else {
			sc = sigma_chain_database.semi_carefully_get_sigma_chain (i, power);
			if (sc == NULL) goto exit;
			ADD_FAST (&sp, sc->get_small_powers ());
		}
		if (! is_conflict_free ()) work_on_queue ();

// Score the new result

		work_on_semis (&trial_net_powers);
		score2.score_it (&net_powers[SEARCH_DEPTH]);
		adjusted_score2 = score2.get_score ();
		if (sp.get(i) == -more_power) adjusted_score2 += 7;

// If a solution is found, return!  If score is low enough recurse in hopes of finding a solution.

		if (adjusted_score2 <= FULL_SEARCH_SCORE) {
			Powers[i] = (int8_t) power;
			if (score2.get_num_needing_work () == 0 || full_search (&sp, &score2, depth)) {
				no_unwind (s, &sp);
				return (TRUE);
			}
			Powers[i] = (int8_t) old_power;
		}

// Rollback this power and try the next one.

exit:		unwind (&sp, FALSE);
	}

// No solution found

	return (FALSE);
}
#endif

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
	net_powers[0] = *sc->get_small_powers ();
	//net_powers[0]->setMPFNindex (sc);
	search_powers[0] = sc->get_power ();
	search_depth = 0;
}

// Add next search power sigma chain to the search state.  Used in refinding and charting -- not for a normal search
// As a consequence, we fill out the full net_powers array just in case we are not called for one or more of the search_powers.
bool search_state::add_next_search_power (sigma_chain *sc)
{
	ID	p = sc->get_prime ();
	net_powers[p].add (&net_powers[search_depth], sc->get_small_powers ());
	net_powers[p].addtoMPFNindex (&net_powers[search_depth], sc);
	search_powers[p] = sc->get_power ();
	search_depth = p;
	if (!test_heuristics ()) return (FALSE);
	for (p = p + 1; p <= SEARCH_DEPTH; p++) net_powers[p] = net_powers[p-1];
	return (TRUE);
}

// Test the heuristics.  TRUE means we should test this candidate.

bool search_state::test_heuristics (
	bool	prepped_for_search)
{
	int	pow2, stpow2;
	ID	p;

// In the last search depth level we offer an option to test the heuristics either before or after prepping for search (does a semi-expensive work_on_queue)

	if (search_depth == SEARCH_DEPTH) {
		if (HEURISTICS_BEFORE_PREP && prepped_for_search) return (TRUE);
		if (!HEURISTICS_BEFORE_PREP && !prepped_for_search) return (TRUE);
	}

// We accept for testing powers between pow2 * (average +/- prune_multiplier * stdev)
// The prune multiplier usually decreases as we get closer to the desired search depth.

	pow2 = -net_powers[search_depth].get2();			// Number of 2's we need to generate
	stpow2 = pow2 < MIN_STPOW2 ? MIN_STPOW2 : pow2 > MAX_STPOW2 ? MAX_STPOW2 : pow2; // Power-of-2 to lookup adjusted std deviations

	for (p = 1; p <= search_depth; p++) {
		float	power, avg, stdev_lo, stdev_hi;

		power = (float) -net_powers[search_depth].getPower(p);	// Number of p's we need to generate
		avg = AVERAGES[p-1];
		stdev_lo = HSEARCH_LO[search_depth-1] * STDEVS[stpow2][p-1];	// Prune_multiplier_low * std deviation
		stdev_hi = HSEARCH_HI[search_depth-1] * STDEVS[stpow2][p-1];	// Prune_multiplier_hi * std deviation
		if (power < (float) pow2 * (avg - stdev_lo) || power > (float) pow2 * (avg + stdev_hi)) return (FALSE);
	}
	return (TRUE);
}

// Return reasonable guess as to smallest power that might pass heuristics check
int search_state::min_heuristic_power ()
{
	int	pow2, stpow2, min_power;
	ID	p;
	float	avg, stdev_lo;

	pow2 = -net_powers[search_depth-1].get2();			// Number of 2's we need to generate
	stpow2 = pow2 < MIN_STPOW2 ? MIN_STPOW2 : pow2 > MAX_STPOW2 ? MAX_STPOW2 : pow2; // Power-of-2 to lookup adjusted std deviations

	p = search_depth;
	avg = AVERAGES[p-1];
	stdev_lo = (HSEARCH_LO[search_depth-1] + 2.0f) * STDEVS[stpow2][p-1];	// (Prune_multiplier_low + 2) * std deviation
	// Mininum power is fewest number of p's we expect to generate plus the number of p's we already have
	min_power = (int) ((float) pow2 * (avg - stdev_lo)) + net_powers[search_depth-1].getPower(p);
	if (min_power < 0) min_power = 0;

	return (min_power);
}

// Return reasonable guess as to largest power that might pass heuristics check
int search_state::max_heuristic_power () {
	int	pow2, stpow2, max_power;
	ID	p;
	float	avg, stdev_hi;

	pow2 = -net_powers[search_depth-1].get2();			// Number of 2's we need to generate
	stpow2 = pow2 < MIN_STPOW2 ? MIN_STPOW2 : pow2 > MAX_STPOW2 ? MAX_STPOW2 : pow2; // Power-of-2 to lookup adjusted std deviations

	p = search_depth;
	avg = AVERAGES[p-1];
	stdev_hi = (HSEARCH_HI[search_depth-1] + 2.0f) * STDEVS[stpow2][p-1];	// (Prune_multiplier_hi + 2) * std deviation
	// Maxinum power is maximum number of p's we expect to generate minus the number of p's we already have
	max_power = (int) ((float) pow2 * (avg + stdev_hi)) - net_powers[search_depth-1].getPower(p);
	return (max_power);
}

// The heuristics suggest pruning.  Output the reason why.  In a refind, helps user tune pruning parameters

void search_state::output_prune_reason ()
{
	int	pow2, stpow2;
	ID	p;

// We accept for testing powers between pow2 * (average +/- prune_multiplier * stdev)
// The prune multiplier usually decreases as we get closer to the desired search depth.

	pow2 = -net_powers[search_depth].get2();			// Number of 2's we need to generate
	stpow2 = pow2 < MIN_STPOW2 ? MIN_STPOW2 : pow2 > MAX_STPOW2 ? MAX_STPOW2 : pow2; // Power-of-2 to lookup adjusted std deviations

	for (p = 1; p <= search_depth; p++) {
		float	power, avg, stdev_lo, stdev_hi;

		power = (float) -net_powers[search_depth].getPower(p);	// Number of p's we need to generate
		avg = AVERAGES[p-1];
		stdev_lo = HSEARCH_LO[search_depth-1] * STDEVS[stpow2][p-1];	// Prune_multiplier_low * std deviation
		stdev_hi = HSEARCH_HI[search_depth-1] * STDEVS[stpow2][p-1];	// Prune_multiplier_hi * std deviation
		if (power < (float) pow2 * (avg - stdev_lo) || power > (float) pow2 * (avg + stdev_hi)) {
			std::cout << "Pruned prime " << prime_database.get_prime_string(p) << ".  Power2 is " << pow2 << ", power to generate is " << (int) power
				  << ".  Valid range is " << (float) pow2 * (avg - stdev_lo) << " to " << (float) pow2 * (avg + stdev_hi) << '\n';
			std::cout << "Average is " << avg << ", stdev is " << STDEVS[stpow2][p-1] << ", stdevs from average is " << (power / (float) pow2 - avg) / STDEVS[stpow2][p-1] << '\n';
		}
	}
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

// Traverse the search tree positioning us on the next item to either prune or work on
bool search_state::traverse ()
{
	sigma_chain *sc;
	int	move_down;

	// On first call search_depth will be zero, move down the tree
	move_down = (search_depth < SEARCH_DEPTH);

	// Loop until we reach a bottom level node for the caller to examine
	for ( ; ; ) {
		int	power;

		// Move down the tree
		if (move_down) {
			search_depth++;
			if (search_depth == 1) net_stats_init ();
			if (search_depth == 1 && ONLY_POW3) power = ONLY_POW3;
			else if (search_depth == 1 && START_POW3) power = START_POW3, START_POW3 = 0;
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
				if (search_depth == 0) return (FALSE);
			}
		}

		// Add the sigma chain
		sc = sigma_chain_database.get_sigma_chain (search_depth, power);
		net_powers[search_depth].add (&net_powers[search_depth-1], sc->get_small_powers ());
		net_powers[search_depth].addtoMPFNindex (&net_powers[search_depth-1], sc);
		search_powers[search_depth] = power;

		// Check for an early prune
		if (!test_heuristics (FALSE)) { move_down = FALSE; continue; }
		// At the last search level, prepare for a search which fixes medium power conflicts before testing heuristics
		if (search_depth == SEARCH_DEPTH) prep_for_search ();
		// Check for an early prune
		if (!test_heuristics (TRUE)) { move_down = FALSE; continue; }

		// We're done once we've found a bottom level node
		if (search_depth == SEARCH_DEPTH) {
			if (conflicted && !SEARCH_LOOPS) { move_down = FALSE; continue; }
			net_stats_dump ();
			break;
		}

		// Output search progress
		if (search_depth == 1 && PRINT3) std::cout << "3^" << power << '\n' << std::flush;
		if (search_depth == 2 && PRINT5) std::cout << "  5^" << power << '\n' << std::flush;
		if (search_depth == 3 && PRINT7) std::cout << "    7^" << power << '\n' << std::flush;

		// Use this sigma chain, move down the tree
		move_down = TRUE;
	}

	// Return success
	return (TRUE);
}

// Finish off an MPFN search.
void search_state::finish_search ()
{
static	int	statscount = 0;
static	int	good = 0;
static	int	loop_free = 0;
static	double	pow2 = 0.0;
	int	startpow2;
static	int	badin = 0;
static	int	delooped = 0;
	int	old_winners_value = Winners;
	int	loopy;
	int	i, pass, semis_changed, result;
	sigma_chain *sc;

	// Gather stats on resolving conflicts and average power-of-2
	loopy = conflicted; if (loopy) badin++;
	startpow2 = net_powers[SEARCH_DEPTH].get2();

	// Clear small powers from last finish_search attempt
start_timer(0);

// If requested, find a large prime that we will increase the power of.
// This is done in the hopes of finding a MPFN that will not be found using traditional algorithms.

	if (HYPERPOWER) {
		if (! find_hyperpower ()) return;
	}

// Do some configurable number of linear "passes" where each small prime is adjusted once

start_timer(1);
	for (pass = 0; pass < LINEAR_PASSES; pass++) {
		if (randoms_index >= 2048) randoms_index = 0;
		for (i = 0; i < NUM_LINEAR_SMALL_PRIMES; i++) {
			int	power, more_power;
			unsigned char p;
			p = randoms[randoms_index++];
			if (p == HYPERPOWER) continue;
			more_power = net_powers[SEARCH_DEPTH].get(p);
			net_stat (pass > 0, p, more_power);
			if (pass == 0) more_power += LINEAR_HYPERPOWER;
			if (more_power == 0) continue;
			power = small_powers[p];
//std::cout << prime_database.get_prime_string (p) << " from " << power << " to " << power+more_power << '\n';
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
#if NUM_SEMI_SMALL_PRIMES > 0
		semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
#endif
	}
end_timer(1);

// Prune if the MPFN index is not close to an integer (tried this when looking for an MPFN-11)

#ifdef FLTCHK
	if (mpfn_index < 10.7 || (mpfn_index > 11.1 && mpfn_index < 11.7) || mpfn_index > 12.1) return;
//	std::cout << "Index after 1 pass: " << mpfn_index << '\n';
#endif
	pow2 += startpow2;

// Call routine that will implement one of our search strategies

	if (STRATEGY == 1) result = strategy_1 ();
	else if (STRATEGY == 2) result = strategy_2 ();
	else if (STRATEGY == 3) result = strategy_3 ();
	else if (STRATEGY == 4) result = strategy_4 ();

// Increment loser count in we did not find a set of powers that balanced

	if (!result) {
		Losers++;
		goto exit;
	}

// Maintain statistics

	if (HYPERPOWER && net_powers[SEARCH_DEPTH].get(HYPERPOWER)) goto exit;
//cout << "w ";
	good++;
	TOTAL_GOOD++;

#ifdef DEPTH_TESTING
	if (net_powers[SEARCH_DEPTH].get(11) == 0) {good10++;
	if (net_powers[SEARCH_DEPTH].get(10) == 0) {good9++;
	if (net_powers[SEARCH_DEPTH].get(9) == 0) {good8++;
	if (net_powers[SEARCH_DEPTH].get(8) == 0) {good7++;
	if (net_powers[SEARCH_DEPTH].get(7) == 0) good6++;}}}}
#endif

	loop_free++;
	if (loopy) delooped++;

// See if the powers above result in a mpfn

start_timer(9);
	if (net_powers[SEARCH_DEPTH].isMPFN ()) {
		//validate();
		winner ();
	}
end_timer(9);

// Gather stats on how many substitutions work here

#ifdef COUNT_SUBST
static	int	subcnt = 0;
	for (i = 9; i < NUM_SMALL_PRIMES; i++) {
		struct subst *sub;
		int	j, direction;

		for (direction = 0; direction < 2; direction++) {
		    for (sub = count_hash[CHASH (i, Powers[i])]; sub; sub = sub->count_next[bit]) {
			for (j = 0; ; j++) {
				if ((unsigned char) j == sub->num_powers) { subcnt++; break; }
				ID p = sub->x[j].prime;
				if (Powers[p] != sub->x[j].powers[direction]) break;
			}
		    }
		}
	}
#endif

// See if there is a substitution available that will make an MPFN

start_timer(9);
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
end_timer(9);

	if (refind_multiplier && old_winners_value == Winners) {
		std::cout << "\n\nNON-WINNER:\n" << *this << '\n' << std::flush;

		// Parse the MPFN we were trying to find
		std::map<ID,short,primeDBclasscomp> mpfn_powers;
		std::istrstream s2 (refind_mpfn);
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
		int	power, diffs[SEARCH_DEPTH+1];
		std::strstream line3;
		int	multiplier = (line1_less_than_line2 ? 1 : -1);
		power = net_powers[SEARCH_DEPTH].get2();
		if (refind_multiplier % 2 == 0) power--; if (refind_multiplier % 4 == 0) power--;  if (refind_multiplier % 8 == 0) power--;
		diffs[0] = (multiplier * power);
		power = net_powers[SEARCH_DEPTH].get3(); if (refind_multiplier % 3 == 0) power--; if (refind_multiplier % 9 == 0) power--;
		diffs[1] = (multiplier * power);
		for (i = 2; i <= SEARCH_DEPTH; i++) {
			power = net_powers[SEARCH_DEPTH].get(i);
			if (i == 2 && refind_multiplier % 5 == 0) power--;
			if (i == 3 && refind_multiplier % 7 == 0) power--;
			if (i == 4 && refind_multiplier % 11 == 0) power--;
			if (i == 5 && refind_multiplier % 13 == 0) power--;
			diffs[i] = (multiplier * power);
		}
		line3 << diffs[0];
		for (max_id = SEARCH_DEPTH; max_id >= 1 && diffs[max_id] == 0; max_id--);
		for (i = 1; i <= max_id; i++) line3 << ',' << diffs[i];

		// Output the new subst
		char buf[5000];
		if (line1_less_than_line2) line1.getline (buf, sizeof (buf)); else line2.getline (buf, sizeof (buf)); std::cout << "Subst: " << buf << '\n';
		if (line1_less_than_line2) line2.getline (buf, sizeof (buf)); else line1.getline (buf, sizeof (buf)); std::cout << "equal: " << buf << '\n';
		line3.getline (buf, sizeof (buf)); std::cout << "diff: " << buf << '\n';
	}
exit:
end_timer(0);

// Print out the stats

	if (++statscount == STATS && STATS != 0) {
		std::cout << "Good: " << loop_free << " / " << good;
#ifdef COUNT_SUBST
		cout << " + " << subcnt;
		subcnt = 0;
#endif
		if (SEARCH_LOOPS && badin > 0) std::cout << ", delooped: " << delooped << " / " << badin;
		std::cout << ", big conflicts: " << WOQ_DID_WORK << " / " << WOQ_CALLS;
		std::cout << ", avgpow2 = " << ((unsigned long) (-pow2 / STATS * 100.0)) / 100.0 << '\n' << std::flush;
#ifdef DEPTH_TESTING
		cout << "Good10: " << good10 << " / " << depth10 << '\n' << flush; good10 = 0; depth10 = 0;
		cout << "Good9: " << good9 << " / " << depth9 << '\n' << flush; good9 = 0; depth9 = 0;
		cout << "Good8: " << good8 << " / " << depth8 << '\n' << flush; good8 = 0; depth8 = 0;
		cout << "Good7: " << good7 << " / " << depth7 << '\n' << flush; good7 = 0; depth7 = 0;
		cout << "Good6: " << good6 << " / " << depth6 << '\n' << flush; good6 = 0; depth6 = 0;
#endif
		statscount = 0;
		good = 0;
		loop_free = 0;
		pow2 = 0.0;
		delooped = 0;
		badin = 0;
		WOQ_CALLS = 0;
		WOQ_DID_WORK = 0;
#ifdef TIMERS
		end_timer (6);
		printf ("Total time: "); print_timer (6);
		printf ("Finish search: "); print_timer (0);
		printf ("Linear search: "); print_timer (1);
		printf ("Scoring: "); print_timer (3);
		printf ("Get next: "); print_timer (12);
		printf ("Replacing old with new power: "); print_timer (2);
		printf ("add/subfast (part of replacing): "); print_timer (15);
		printf ("Work on queue (part of replacing): "); print_timer (4);
		printf ("Nop: "); print_timer (5);
		printf ("Full search: "); print_timer (7);
		printf ("Copy: "); print_timer (8);
		printf ("ismpfn/Subst: "); print_timer (9);
		start_timer (6);
#endif
	 }
}



// First strategy is wac-a-mole.  Pick a random small prime and fix it.
int search_state::strategy_1 ()
{
	ID	p;
	int	count, perturbate_count, conflict_count, more_power, old_power, new_power;
	sigma_chain *sc;
	score_and_select score1;
	int	semis_changed;

// Score the current state

start_timer(3);
	score1.score_it (&net_powers[SEARCH_DEPTH]);
end_timer(3);

// Do a number of passes, picking a random exponent to correct

	perturbate_count = PERTURBATE;
	conflict_count = CONFLICT_CHECK_COUNT;
	for (count = SETTLE_COUNT; ; count--) {

// Every so often check for conflicts in the medium powers

		if (--conflict_count == 0) {
			work_on_queue (1);
#if NUM_SEMI_SMALL_PRIMES > 0
			semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
#endif
			score1.score_it (&net_powers[SEARCH_DEPTH]);
			conflict_count = CONFLICT_CHECK_COUNT;
		}

// See if we have a solution to the small prime powers.  We have to check for medium prime conflicts and re-score to verify a solution

		if (score1.get_num_needing_work () == 0) {
			work_on_queue ();
#if NUM_SEMI_SMALL_PRIMES > 0
			semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
#endif
//gw----technically if there are semis needing work, we could try working on the semis several times
			score1.score_it (&net_powers[SEARCH_DEPTH]);
			if (score1.get_num_needing_work () == 0) {
				if (conflicted || net_powers[SEARCH_DEPTH].first_semi_block_needing_work () != 0) return (FALSE);
				if (!conflicted) return (TRUE);
			}
		}

// Is it time to give up on finding a solution?

		if (count == 0) return (FALSE);

// Here we implement a full search when the score is low.  The theory is if we are close to a solution, lets examine more combinations.

start_timer(7);
//		if (score1.get_score () <= FULL_SEARCH_SCORE) {
//			if (full_search (s, &score1, 1)) goto win;
//		}
end_timer(7);

// Find a power that needs work

start_timer(12);
		p = score1.get_next_work_needed ();
		old_power = small_powers[p];
		more_power = net_powers[SEARCH_DEPTH].get (p);
		net_stat (2, p, more_power);
end_timer(12);
//assert (more_power != 0);

// Introduce a random perturbation.  This might knock us out of a loop and perhaps set us on course to find a real solution.

		if (--perturbate_count == 0) {
			more_power = 3;
			perturbate_count = PERTURBATE;
		}

// A negative new power indicates the middle primes are out of balance.  For example, if work_on_queue added 331^2 sigma chain
// then it also subtracted two 331^1 sigma chains.  If we later lose one of the 331s then we're one 331^1 sigma chain in arrears.

		new_power = old_power + more_power;
		if (new_power < 0) {
//GW - is reducing conflict count this much a good idea?
			conflict_count = 1;
			continue;
		}

// Create a trial small_powers and net_powers for us to evaluate

start_timer(2);
		if (old_power) {
			sc = sigma_chain_database.get_sigma_chain (p, old_power);
start_timer(15);
			net_powers[SEARCH_DEPTH].sub (sc->get_small_powers ());
end_timer(15);
		}
//std::cout << prime_database.get_prime_string (i) << " from " << power << " to " << power+more_power << '\n';
//if (i == 11 && new_power == 8) new_power+=2;
//if (i == 18 && new_power == 5) new_power++;
//else if (i == 18 && new_power == 6) new_power++;
//else if (i == 18 && new_power == 7) new_power++;

		if (new_power) {

			// Try power+1 first.  If it helps HYPERPOWER or generates itself (to justify using power+1) then
			// prefer use of power+1.  Since we've never done this before, we hope it will find some new MPFNs.
// we might need to beef this up.  For example, 37^8 gens zero 37s and 37^10 gens two 37s.  We could pre-build tables such
// that if one needed 37^8, you'd look it up and find both the 37^8 and 37^10 sigma chain for use.
#ifdef TRY_LARGER_POWER_FIRST
			sc = sigma_chain_database.semi_carefully_get_sigma_chain (p, new_power+1);
			if (sc != NULL) {
				BUG -- goto use_it does not set score2
				if (HYPERPOWER && sc->get_small_powers()->get(HYPERPOWER) != 0) goto use_it;
				if (sc->get_small_powers()->getUnbiased(i) != -(new_power+1)) goto use_it;
			}
#endif
			sc = sigma_chain_database.semi_carefully_get_sigma_chain (p, new_power);
			if (sc == NULL) return (FALSE);
start_timer(15);
			net_powers[SEARCH_DEPTH].add (sc->get_small_powers ());
end_timer(15);
		}
end_timer(2);

start_timer(3);
		// Score the changed power.  Negatively adjust the score if the next fix would undo the power change we just made.
#if NUM_SEMI_SMALL_PRIMES > 0
		semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
#endif
		score1.score_it (&net_powers[SEARCH_DEPTH]);
end_timer(3);

//std::cout << "Using " << prime_database.get_prime_string (i) << " ^ " << new_power << '\n';
		small_powers[p] = (unsigned char) new_power;
	}
}





// Second strategy is first-better-of.  Use a scoring function to find a wac-a-mole prime that if fixed improves our score.
int search_state::strategy_2 ()
{
	int	count, perturbate_count, conflict_count;
	sigma_chain *sc;
	score_and_select score1, score2;
	int	semis_changed = 0, adjusted_score1, adjusted_score2, pass;
#if NUM_SEMI_SMALL_PRIMES > 0
	unsigned char trial_small_powers[NUM_SMALL_PRIMES];	// Trial powers for semi-small primes
#endif
	small_prime_powers trial_net_powers;			// Net powers during a trial

// Score the current state

start_timer(3);
	score1.score_it (&net_powers[SEARCH_DEPTH]);
end_timer(3);

// Do a number of passes, picking a random exponent to correct

	perturbate_count = PERTURBATE;
	conflict_count = CONFLICT_CHECK_COUNT;
	for (count = SETTLE_COUNT; ; count--) {

// Every so often check for conflicts in the medium powers

		if (--conflict_count == 0) {
			work_on_queue (1);
#if NUM_SEMI_SMALL_PRIMES > 0
			semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
#endif
			score1.score_it (&net_powers[SEARCH_DEPTH]);
			conflict_count = CONFLICT_CHECK_COUNT;
		}

// See if we have a solution to the small prime powers.  We have to check for medium prime conflicts and re-score to verify a solution

		if (score1.get_num_needing_work () == 0) {
			work_on_queue ();
#if NUM_SEMI_SMALL_PRIMES > 0
			semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
#endif
//gw----technically if there are semis needing work, we could try working on the semis several times
			score1.score_it (&net_powers[SEARCH_DEPTH]);
			if (score1.get_num_needing_work () == 0) {
				if (conflicted || net_powers[SEARCH_DEPTH].first_semi_block_needing_work () != 0) return (FALSE);
				if (!conflicted) return (TRUE);
			}
		}

// Is it time to give up on finding a solution?

		if (count == 0) return (FALSE);

// Here we implement a full search when the score is low.  The theory is if we are close to a solution, lets examine more combinations.

//start_timer(7);
//		if (score1.get_score () <= FULL_SEARCH_SCORE) {
//			if (full_search (s, &score1, 1)) goto win;
//		}
//end_timer(7);

// Here we implement the first better of FIRST_BEST_TRIALS.

		adjusted_score1 = score1.get_score () + semis_changed;
		for (pass = 0; ; pass++) {
			ID	p;
			int	old_power, more_power, new_power, use_it;

// Find a power that needs work

start_timer(12);
			p = score1.get_next_work_needed ();
			old_power = small_powers[p];
			more_power = net_powers[SEARCH_DEPTH].get (p);
			net_stat (2, p, more_power);
end_timer(12);
//assert (more_power != 0);

// Introduce a random perturbation.  This might knock us out of a loop and perhaps set us on course to find a real solution.

			if (--perturbate_count == 0) {
				more_power = 3;
				perturbate_count = PERTURBATE;
			}

// A negative new power indicates the middle primes are out of balance.  For example, if work_on_queue added 331^2 sigma chain
// then it also subtracted two 331^1 sigma chains.  If we later lose one of the 331s then we're one 331^1 sigma chain in arrears.

			new_power = old_power + more_power;
			if (new_power < 0) {
//GW - is reducing conflict count this much a good idea?
				conflict_count = 1;
				if (score1.get_num_needing_work () == 0) break;
				else continue;
			}

// Create a trial small_powers and net_powers for us to evaluate

start_timer(2);
start_timer(8);
#if NUM_SEMI_SMALL_PRIMES > 0
			memcpy (trial_small_powers+WAC_A_MOLE_LIMIT, small_powers+WAC_A_MOLE_LIMIT, NUM_SEMI_SMALL_PRIMES*sizeof (unsigned char));
#endif
end_timer(8);
			small_prime_powers *src_net_powers = &net_powers[SEARCH_DEPTH];
			if (old_power) {
				sc = sigma_chain_database.get_sigma_chain (p, old_power);
start_timer(15);
				trial_net_powers.sub (src_net_powers, sc->get_small_powers ());
				src_net_powers = &trial_net_powers;
end_timer(15);
			}
//std::cout << prime_database.get_prime_string (i) << " from " << power << " to " << power+more_power << '\n';
//if (i == 11 && new_power == 8) new_power+=2;
//if (i == 18 && new_power == 5) new_power++;
//else if (i == 18 && new_power == 6) new_power++;
//else if (i == 18 && new_power == 7) new_power++;

			if (new_power) {

			// Try power+1 first.  If it helps HYPERPOWER or generates itself (to justify using power+1) then
			// prefer use of power+1.  Since we've never done this before, we hope it will find some new MPFNs.
// we might need to beef this up.  For example, 37^8 gens zero 37s and 37^10 gens two 37s.  We could pre-build tables such
// that if one needed 37^8, you'd look it up and find both the 37^8 and 37^10 sigma chain for use.
#ifdef TRY_LARGER_POWER_FIRST
				sc = sigma_chain_database.semi_carefully_get_sigma_chain (p, new_power+1);
				if (sc != NULL) {
					BUG -- goto use_it does not set score2
					if (HYPERPOWER && sc->get_small_powers()->get(HYPERPOWER) != 0) goto use_it;
					if (sc->get_small_powers()->getUnbiased(i) != -(new_power+1)) goto use_it;
				}
#endif
				sc = sigma_chain_database.semi_carefully_get_sigma_chain (p, new_power);
				if (sc == NULL) return (FALSE);
start_timer(15);
				trial_net_powers.add (src_net_powers, sc->get_small_powers ());
end_timer(15);
			}
end_timer(2);

start_timer(3);
			// Score the changed power.  Negatively adjust the score if the next fix would undo the power change we just made.
#if NUM_SEMI_SMALL_PRIMES > 0
			semis_changed = work_on_semis (trial_small_powers, &trial_net_powers);
#endif
			score2.score_it (&trial_net_powers);
			adjusted_score2 = score2.get_score () + semis_changed;
			if (MUST_FIX_SELF) {
				if (trial_net_powers.get (p) != 0) adjusted_score2 += 177;
			} else {
				if (trial_net_powers.get (p) == -more_power) adjusted_score2 += 177;
			}
end_timer(3);

			use_it = FALSE;
			// Force using a perturbation
			if (perturbate_count == 0) {
				use_it = TRUE;
				perturbate_count = PERTURBATE;
			}
			// If there are no other primes to try -- use this change
			else if (score1.get_num_needing_work () == 0)
				use_it = TRUE;
			// If we're doing a full search, use this change
//			else if (score1.get_score () <= FULL_SEARCH_SCORE) {
//				if (adjusted_score2 > FULL_SEARCH_SCORE) use_it = TRUE;
//			}
			// Use this change if it is better than the original
			else if (pass < FIRST_BEST_TRIALS) {
				if (adjusted_score2 < adjusted_score1) use_it = TRUE;
			}
			// Use this change on the last pass unless it is horribly worse
			else {
				if (adjusted_score2 - adjusted_score1 <= MAX_WORSE_SCORE) use_it = TRUE;
			}
			if (use_it) {
//GW - we should do another trial power going in the opposite direction (to save memcpys)
start_timer(8);
#if NUM_SEMI_SMALL_PRIMES > 0
				memcpy (small_powers+WAC_A_MOLE_LIMIT, trial_small_powers+WAC_A_MOLE_LIMIT, NUM_SEMI_SMALL_PRIMES*sizeof (unsigned char));
#endif
				net_powers[SEARCH_DEPTH] = trial_net_powers;
				score1 = score2;
end_timer(8);
end_timer(10);
//std::cout << "Using " << prime_database.get_prime_string (i) << " ^ " << new_power << '\n';
				small_powers[p] = (unsigned char) new_power;
				break;
			}
		}
	}
}




// Third strategy is wac-a-mole where the small primes that generate the current medium prime sigma chains cannot be changed.
int search_state::strategy_3 ()
{
	ID	p;
	int	count, perturbate_count, conflict_count, more_power, old_power, new_power;
	sigma_chain *sc;
	unsigned char locked_list[divide_rounding_up(NUM_SMALL_PRIMES,8)] = {0};	// Read before first work_on_queue sets it
	score_and_select score1;
	int	semis_changed;

// Score the current state

start_timer(3);
	score1.score_it (&net_powers[SEARCH_DEPTH]);
end_timer(3);

// Do a number of passes, picking a random exponent to correct

	perturbate_count = PERTURBATE;
	conflict_count = 1;
	for (count = SETTLE_COUNT; ; count--) {

// Every so often check for conflicts in the medium powers.  This may create a new set of locked-in small primes.
// Prior to doing this we have an opportunity to work on small primes that have been locked for a while.

		if (--conflict_count == 0) {
			// Work on semi-small primes that were locked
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
				if (new_power <= 0)
					new_power = 0;
				else {
					sc = sigma_chain_database.semi_carefully_get_sigma_chain (p, new_power);
					if (sc == NULL) new_power = 0;
					else net_powers[SEARCH_DEPTH].add (sc->get_small_powers ());
				}
				small_powers[p] = (unsigned char) new_power;
			}
#if NUM_SEMI_SMALL_PRIMES > 0
			// Work on semi-small primes that were locked
			semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
#endif
			// Work on the medium prime conflicts generating a new locked list
			work_on_queue (1, locked_list);
#if NUM_SEMI_SMALL_PRIMES > 0
			// Work on semi-small primes except those that are locked
			semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH], locked_list);
#endif
			score1.score_it (&net_powers[SEARCH_DEPTH]);
			conflict_count = CONFLICT_CHECK_COUNT;
		}

// See if we have a solution to the small prime powers.  We have to check for medium prime conflicts and re-score to verify a solution

		if (score1.get_num_needing_work () == 0) {
			work_on_queue ();
#if NUM_SEMI_SMALL_PRIMES > 0
			semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
#endif
//gw----technically if there are semis needing work, we could try working on the semis several times
			score1.score_it (&net_powers[SEARCH_DEPTH]);
			if (score1.get_num_needing_work () == 0) {
				if (conflicted || net_powers[SEARCH_DEPTH].first_semi_block_needing_work () != 0) return (FALSE);
				if (!conflicted) return (TRUE);
			}
			conflict_count = 1;
		}

// Is it time to give up on finding a solution?

		if (count == 0) return (FALSE);

// Here we implement a full search when the score is low.  The theory is if we are close to a solution, lets examine more combinations.

start_timer(7);
//		if (score1.get_score () <= FULL_SEARCH_SCORE) {
//			if (full_search (s, &score1, 1)) goto win;
//		}
end_timer(7);

// Find a power that needs work

start_timer(12);
		score1.mask_out_locked_primes (locked_list);
		if (score1.get_num_needing_work () == 0) {
			conflict_count = 1;
			continue;
		}
		p = score1.get_next_work_needed ();
		old_power = small_powers[p];
		more_power = net_powers[SEARCH_DEPTH].get (p);
		net_stat (2, p, more_power);
end_timer(12);
//assert (more_power != 0);

// Introduce a random perturbation.  This might knock us out of a loop and perhaps set us on course to find a real solution.

		if (--perturbate_count == 0) {
			more_power = 3;
			perturbate_count = PERTURBATE;
		}

// A negative new power indicates the middle primes are out of balance.  For example, if work_on_queue added 331^2 sigma chain
// then it also subtracted two 331^1 sigma chains.  If we later lose one of the 331s then we're one 331^1 sigma chain in arrears.

		new_power = old_power + more_power;
		if (new_power < 0) {
//GW - is reducing conflict count this much a good idea?
			conflict_count = 1;
			continue;
		}

// Create a trial small_powers and net_powers for us to evaluate

start_timer(2);
		if (old_power) {
			sc = sigma_chain_database.get_sigma_chain (p, old_power);
start_timer(15);
			net_powers[SEARCH_DEPTH].sub (sc->get_small_powers ());
end_timer(15);
		}
//std::cout << prime_database.get_prime_string (i) << " from " << power << " to " << power+more_power << '\n';
//if (i == 11 && new_power == 8) new_power+=2;
//if (i == 18 && new_power == 5) new_power++;
//else if (i == 18 && new_power == 6) new_power++;
//else if (i == 18 && new_power == 7) new_power++;

		if (new_power) {

			// Try power+1 first.  If it helps HYPERPOWER or generates itself (to justify using power+1) then
			// prefer use of power+1.  Since we've never done this before, we hope it will find some new MPFNs.
// we might need to beef this up.  For example, 37^8 gens zero 37s and 37^10 gens two 37s.  We could pre-build tables such
// that if one needed 37^8, you'd look it up and find both the 37^8 and 37^10 sigma chain for use.
#ifdef TRY_LARGER_POWER_FIRST
			sc = sigma_chain_database.semi_carefully_get_sigma_chain (p, new_power+1);
			if (sc != NULL) {
				BUG -- goto use_it does not set score2
				if (HYPERPOWER && sc->get_small_powers()->get(HYPERPOWER) != 0) goto use_it;
				if (sc->get_small_powers()->getUnbiased(i) != -(new_power+1)) goto use_it;
			}
#endif
			sc = sigma_chain_database.semi_carefully_get_sigma_chain (p, new_power);
			if (sc == NULL) return (FALSE);
start_timer(15);
			net_powers[SEARCH_DEPTH].add (sc->get_small_powers ());
end_timer(15);
		}
end_timer(2);

start_timer(3);
		// Score the changed power.  Negatively adjust the score if the next fix would undo the power change we just made.
#if NUM_SEMI_SMALL_PRIMES > 0
		semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH], locked_list);
#endif
		score1.score_it (&net_powers[SEARCH_DEPTH]);
end_timer(3);

//std::cout << "Using " << prime_database.get_prime_string (i) << " ^ " << new_power << '\n';
		small_powers[p] = (unsigned char) new_power;
	}
}






// Fourth strategy is first-better-of plus locked primes.  Use a scoring function to find a wac-a-mole prime that if fixed improves our score.
int search_state::strategy_4 ()
{
	int	count, perturbate_count, conflict_count;
	sigma_chain *sc;
	score_and_select score1, score2;
	int	semis_changed, adjusted_score1, adjusted_score2, pass;
#if NUM_SEMI_SMALL_PRIMES > 0
	unsigned char trial_small_powers[NUM_SMALL_PRIMES];	// Trial powers for semi-small primes
#endif
	unsigned char locked_list[divide_rounding_up(NUM_SMALL_PRIMES,8)] = {0};	// Read before first work_on_queue sets it
	small_prime_powers trial_net_powers;			// Net powers during a trial

// Score the current state

start_timer(3);
	score1.score_it (&net_powers[SEARCH_DEPTH]);
end_timer(3);

// Do a number of passes, picking a random exponent to correct

	perturbate_count = PERTURBATE;
	conflict_count = 1;
	for (count = SETTLE_COUNT; ; count--) {

// Every so often check for conflicts in the medium powers.  This may create a new set of locked-in small primes.
// Prior to doing this we have an opportunity to work on small primes that have been locked for a while.

		if (--conflict_count == 0) {
			ID	p;
			int	more_power, old_power, new_power;
			// Work on semi-small primes that were locked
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
				if (new_power <= 0)
					new_power = 0;
				else {
					sc = sigma_chain_database.semi_carefully_get_sigma_chain (p, new_power);
					if (sc == NULL) new_power = 0;
					else net_powers[SEARCH_DEPTH].add (sc->get_small_powers ());
				}
				small_powers[p] = (unsigned char) new_power;
			}
#if NUM_SEMI_SMALL_PRIMES > 0
			// Work on semi-small primes that were locked
			semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
#endif
			// Work on the medium prime conflicts generating a new locked list
			work_on_queue (1, locked_list);
#if NUM_SEMI_SMALL_PRIMES > 0
			// Work on semi-small primes except those that are locked
			semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH], locked_list);
#endif
			score1.score_it (&net_powers[SEARCH_DEPTH]);
			conflict_count = CONFLICT_CHECK_COUNT;
		}

// See if we have a solution to the small prime powers.  We have to check for medium prime conflicts and re-score to verify a solution

		if (score1.get_num_needing_work () == 0) {
			work_on_queue ();
#if NUM_SEMI_SMALL_PRIMES > 0
			semis_changed = work_on_semis (small_powers, &net_powers[SEARCH_DEPTH]);
#endif
//gw----technically if there are semis needing work, we could try working on the semis several times
			score1.score_it (&net_powers[SEARCH_DEPTH]);
			if (score1.get_num_needing_work () == 0) {
				if (conflicted || net_powers[SEARCH_DEPTH].first_semi_block_needing_work () != 0) return (FALSE);
				if (!conflicted) return (TRUE);
			}
			conflict_count = 1;
		}

// Is it time to give up on finding a solution?

		if (count == 0) return (FALSE);

// Here we implement a full search when the score is low.  The theory is if we are close to a solution, lets examine more combinations.

//start_timer(7);
//		if (score1.get_score () <= FULL_SEARCH_SCORE) {
//			if (full_search (s, &score1, 1)) goto win;
//		}
//end_timer(7);

// Here we implement the first better of FIRST_BEST_TRIALS.

		adjusted_score1 = score1.get_score () + semis_changed;
		for (pass = 0; ; pass++) {
			ID	p;
			int	old_power, more_power, new_power, use_it;

// Find a power that needs work

start_timer(12);
			score1.mask_out_locked_primes (locked_list);
			if (score1.get_num_needing_work () == 0) {
				conflict_count = 1;
				break;
			}
			p = score1.get_next_work_needed ();
			old_power = small_powers[p];
			more_power = net_powers[SEARCH_DEPTH].get (p);
			net_stat (2, p, more_power);
end_timer(12);
//assert (more_power != 0);

// Introduce a random perturbation.  This might knock us out of a loop and perhaps set us on course to find a real solution.

			if (--perturbate_count == 0) {
				more_power = 3;
				perturbate_count = PERTURBATE;
			}

// A negative new power indicates the middle primes are out of balance.  For example, if work_on_queue added 331^2 sigma chain
// then it also subtracted two 331^1 sigma chains.  If we later lose one of the 331s then we're one 331^1 sigma chain in arrears.

			new_power = old_power + more_power;
			if (new_power < 0) {
//GW - is reducing conflict count this much a good idea?
				conflict_count = 1;
				if (score1.get_num_needing_work () == 0) break;
				else continue;
			}

// Create a trial small_powers and net_powers for us to evaluate

start_timer(2);
start_timer(8);
#if NUM_SEMI_SMALL_PRIMES > 0
			memcpy (trial_small_powers+WAC_A_MOLE_LIMIT, small_powers+WAC_A_MOLE_LIMIT, NUM_SEMI_SMALL_PRIMES*sizeof (unsigned char));
#endif
end_timer(8);
			small_prime_powers *src_net_powers = &net_powers[SEARCH_DEPTH];
			if (old_power) {
				sc = sigma_chain_database.get_sigma_chain (p, old_power);
start_timer(15);
				trial_net_powers.sub (src_net_powers, sc->get_small_powers ());
				src_net_powers = &trial_net_powers;
end_timer(15);
			}
//std::cout << prime_database.get_prime_string (i) << " from " << power << " to " << power+more_power << '\n';
//if (i == 11 && new_power == 8) new_power+=2;
//if (i == 18 && new_power == 5) new_power++;
//else if (i == 18 && new_power == 6) new_power++;
//else if (i == 18 && new_power == 7) new_power++;

			if (new_power) {

			// Try power+1 first.  If it helps HYPERPOWER or generates itself (to justify using power+1) then
			// prefer use of power+1.  Since we've never done this before, we hope it will find some new MPFNs.
// we might need to beef this up.  For example, 37^8 gens zero 37s and 37^10 gens two 37s.  We could pre-build tables such
// that if one needed 37^8, you'd look it up and find both the 37^8 and 37^10 sigma chain for use.
#ifdef TRY_LARGER_POWER_FIRST
				sc = sigma_chain_database.semi_carefully_get_sigma_chain (p, new_power+1);
				if (sc != NULL) {
					BUG -- goto use_it does not set score2
					if (HYPERPOWER && sc->get_small_powers()->get(HYPERPOWER) != 0) goto use_it;
					if (sc->get_small_powers()->getUnbiased(i) != -(new_power+1)) goto use_it;
				}
#endif
				sc = sigma_chain_database.semi_carefully_get_sigma_chain (p, new_power);
				if (sc == NULL) return (FALSE);
start_timer(15);
				trial_net_powers.add (src_net_powers, sc->get_small_powers ());
end_timer(15);
			}
end_timer(2);

start_timer(3);
			// Score the changed power.  Negatively adjust the score if the next fix would undo the power change we just made.
#if NUM_SEMI_SMALL_PRIMES > 0
			semis_changed = work_on_semis (trial_small_powers, &trial_net_powers, locked_list);
#endif
			score2.score_it (&trial_net_powers);
			adjusted_score2 = score2.get_score () + semis_changed;
			if (MUST_FIX_SELF) {
				if (trial_net_powers.get (p) != 0) adjusted_score2 += 177;
			} else {
				if (trial_net_powers.get (p) == -more_power) adjusted_score2 += 177;
			}
end_timer(3);

			use_it = FALSE;
			// Force using a perturbation
			if (perturbate_count == 0) {
				use_it = TRUE;
				perturbate_count = PERTURBATE;
			}
			// If there are no other primes to try -- use this change
			else if (score1.get_num_needing_work () == 0)
				use_it = TRUE;
			// If we're doing a full search, use this change
//			else if (score1.get_score () <= FULL_SEARCH_SCORE) {
//				if (adjusted_score2 > FULL_SEARCH_SCORE) use_it = TRUE;
//			}
			// Use this change if it is better than the original
			else if (pass < FIRST_BEST_TRIALS) {
				if (adjusted_score2 < adjusted_score1) use_it = TRUE;
			}
			// Use this change on the last pass unless it is horribly worse
			else {
				if (adjusted_score2 - adjusted_score1 <= MAX_WORSE_SCORE) use_it = TRUE;
			}
			if (use_it) {
//GW - we should do another trial power going in the opposite direction (to save memcpys)
start_timer(8);
#if NUM_SEMI_SMALL_PRIMES > 0
				memcpy (small_powers+WAC_A_MOLE_LIMIT, trial_small_powers+WAC_A_MOLE_LIMIT, NUM_SEMI_SMALL_PRIMES*sizeof (unsigned char));
#endif
				net_powers[SEARCH_DEPTH] = trial_net_powers;
				score1 = score2;
end_timer(8);
end_timer(10);
//std::cout << "Using " << prime_database.get_prime_string (i) << " ^ " << new_power << '\n';
				small_powers[p] = (unsigned char) new_power;
				break;
			}
		}
	}
}






//
// Main entry point.  This starts the whole process
//

int __cdecl main (int argc, char *argv[])
{
	int	verifying, refinding, charting, effective;
	int	i, pow2, pow2end, argnum;
	char	buf[20], buf2[20];

// Process the command line

	verifying = refinding = charting = effective = 0;
	pow2 = 507;
	pow2end = 999;
	argnum = 1;
	if (argc > 1 && argv[1][0] == '-') {
		if (argv[1][1] == 'v') verifying = 1;
		if (argv[1][1] == 'r') refinding = 1;
		if (argv[1][1] == 'c') charting = 1;
		if (argv[1][1] == 'e') effective = 1;
		argnum++;
	}
	if (argc > argnum) pow2 = atoi (argv[argnum++]);
	if (argc > argnum) pow2end = atoi (argv[argnum++]);
	if (argc > argnum) START_POW3 = atoi (argv[argnum++]);	// a crude way to continue an interrupted search
	if (pow2 > pow2end) pow2end = pow2;

// Set the priority

#ifndef TIMERS
#ifndef __linux__
//	SetPriorityClass (GetCurrentProcess (), IDLE_PRIORITY_CLASS);
#endif
#endif

// Get the options

	STRATEGY = IniGetInt (INI_FILE, "Strategy", 1);
	HEURISTICS_BEFORE_PREP = IniGetInt (INI_FILE, "EarlyHeuristics", 1);
	IniGetString (INI_FILE, "DefaultPrune", buf, sizeof (buf), "2.0");
	IniGetString (INI_FILE, "DefaultPruneHi", buf2, sizeof (buf2), buf);
	{	char default_prune[20];		// The default must not be the output buffer (overlapping strcpy)
		strcpy (default_prune, buf);
		IniGetString (INI_FILE, "DefaultPruneLo", buf, sizeof (buf), default_prune); }
	for (i = 0; i < SEARCH_DEPTH; i++) {
		char	str[20], override[20];
		HSEARCH_LO[i] = (float) atof (buf);
		HSEARCH_HI[i] = (float) atof (buf2);
		if (i != SEARCH_DEPTH-1) {
			sprintf (str, "Prune%d", i+1);
			IniGetString (INI_FILE, str, override, sizeof (override), NULL);
			if (override[0]) HSEARCH_LO[i] = HSEARCH_HI[i] = (float) atof (override);
			sprintf (str, "Prune%dLo", i+1);
			IniGetString (INI_FILE, str, override, sizeof (override), NULL);
			if (override[0]) HSEARCH_LO[i] = (float) atof (override);
			sprintf (str, "Prune%dHi", i+1);
			IniGetString (INI_FILE, str, override, sizeof (override), NULL);
			if (override[0]) HSEARCH_HI[i] = (float) atof (override);
		}
	}
	SEMI_SETTLE_COUNT = IniGetInt (INI_FILE, "SemiSettleCount", SEMI_SETTLE_COUNT);
	SETTLE_COUNT = IniGetInt (INI_FILE, "SettleCount", SETTLE_COUNT);
	BIG_SETTLE_COUNT = IniGetInt (INI_FILE, "BigSettleCount", BIG_SETTLE_COUNT);
	CONFLICT_CHECK_COUNT = IniGetInt (INI_FILE, "ConflictCheckCount", CONFLICT_CHECK_COUNT);
	PERTURBATE = IniGetInt (INI_FILE, "Perturbate", PERTURBATE);
	FIRST_BEST_TRIALS = IniGetInt (INI_FILE, "FirstBestTrials", 3);
	MAX_WORSE_SCORE = IniGetInt (INI_FILE, "MaxWorseScore", 10);
	MUST_FIX_SELF = IniGetInt (INI_FILE, "MustFixSelf", 0);
	SEARCH_LOOPS = IniGetInt (INI_FILE, "SearchLoops", 1);
	LINEAR_PASSES = IniGetInt (INI_FILE, "LinearPasses", 2);
	LINEAR_HYPERPOWER = IniGetInt (INI_FILE, "LinearHyperpower", 0);
	if (!refinding) ONLY_POW3 = IniGetInt (INI_FILE, "OnlyPow3", 0);
	HYPERPOWER = IniGetInt (INI_FILE, "Hyperpower", 0);
	HYPERPOWER_INC = IniGetInt (INI_FILE, "HyperpowerIncrement", 3);
	HYPERPOWER_VAL = IniGetInt (INI_FILE, "HyperpowerValue", 0);
	HYPERPOWER_TRIGGER_VAL = IniGetInt (INI_FILE, "HyperpowerTrigger", 0);
	FULL_SEARCH_SCORE = IniGetInt (INI_FILE, "FullSearchScore", 0);
	FULL_SEARCH_DEPTH = IniGetInt (INI_FILE, "FullSearchDepth", 0);
	RANDOM_SEED = IniGetInt (INI_FILE, "RandomSeed", 0);
	STATS = IniGetInt (INI_FILE, "Stats", 10000);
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

	memset (&M128_ZERO_POWERS, 0x7F, 16);
	init_bitset_lookup ();
	init_inverse_bitfield_map ();
	init_stdevs ();

// Read the sigma chains database.

	std::cout << "Processing the sigma chains database.\n" << std::flush;
	readSigmaChainsDatabase ();

// Read the substitution database.

	if (!verifying && !charting && SUBST_MIN <= SUBST_MAX) readSubstitutionDatabase ();

// Read the MPFN database.

	if (!verifying && !charting) readMpfnDatabase ();

// Output the searching criteria

	if (!verifying && !charting) {
		std::cout << (HEURISTICS_BEFORE_PREP ? "An early " : "A late ");
		for (i = 0; i < SEARCH_DEPTH; i++) {
			if (i) std::cout << '/';
			if (HSEARCH_LO[i] == HSEARCH_HI[i])
				std::cout << 100*HSEARCH_LO[i];
			else
				std::cout << 100*HSEARCH_LO[i] << '-' << 100*HSEARCH_HI[i];
		}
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
		if (HYPERPOWER) {
			std::cout << "Hyperpower is " << HYPERPOWER << '^';
			if (HYPERPOWER_VAL) std::cout << HYPERPOWER_VAL;
			else std::cout << '+' << HYPERPOWER_INC;
			std::cout << ".\n";
			HYPERPOWER = prime_database.lookup (HYPERPOWER);
		}
	}

// Pre-compute mask used in score_it with popcnt

#if defined(VERY_COMPRESSED_SMALL_PRIMES)	// VERY_COMPRESSED_SMALL_PRIMES using PEXT instruction
	if (NUM_WAC_A_MOLE_WORDS == 2) SCORE_MASK = 0x0000000000001FFFULL;	// up to 13 primes
	if (NUM_WAC_A_MOLE_WORDS == 3) SCORE_MASK = 0x0000000001FFFFFFULL;	// 25
	if (NUM_WAC_A_MOLE_WORDS == 4) SCORE_MASK = 0x0000007FFFFFFFFFULL;	// 39
	if (NUM_WAC_A_MOLE_WORDS == 5) SCORE_MASK = 0x001FFFFFFFFFFFFFULL;	// 53
	for (i = 4; i < SEARCH_DEPTH+1; i++) SCORE_MASK ^= 1ULL << (i-4);	// Mask out remaining search_depth primes
	if (HYPERPOWER) SCORE_MASK ^= 1ULL << (HYPERPOWER-4);
#elif defined(COMPRESSED_SMALL_PRIMES)	// COMPRESSED_SMALL_PRIMES using PEXT instruction
	if (NUM_WAC_A_MOLE_WORDS == 2) SCORE_MASK = 0x0000000000000FFFULL;	// up to 12 primes
	if (NUM_WAC_A_MOLE_WORDS == 3) SCORE_MASK = 0x00000000003FFFFFULL;	// 22
	if (NUM_WAC_A_MOLE_WORDS == 4) SCORE_MASK = 0x00000001FFFFFFFFULL;	// 33
	if (NUM_WAC_A_MOLE_WORDS == 5) SCORE_MASK = 0x00001FFFFFFFFFFFULL;	// 45
	if (NUM_WAC_A_MOLE_WORDS == 6) SCORE_MASK = 0x01FFFFFFFFFFFFFFULL;	// 57
	for (i = 4; i < SEARCH_DEPTH+1; i++) SCORE_MASK ^= 1ULL << (i-4);	// Mask out remaining search_depth primes
	if (HYPERPOWER) SCORE_MASK ^= 1ULL << (HYPERPOWER-4);
#elif defined(SSE_SCORING)	// SSE version
	if (NUM_WAC_A_MOLE_WORDS == 4) SCORE_MASK = 0x00000000FFFFFFC0ULL;	// Mask high primes and 2, 3, 5, 7
	if (NUM_WAC_A_MOLE_WORDS == 5) SCORE_MASK = 0x000000FFFFFFFFC0ULL;
	if (NUM_WAC_A_MOLE_WORDS == 6) SCORE_MASK = 0x0000FFFFFFFFFFC0ULL;
	if (NUM_WAC_A_MOLE_WORDS == 7) SCORE_MASK = 0x00FFFFFFFFFFFFC0ULL;
	for (i = 4; i < SEARCH_DEPTH+1; i++) SCORE_MASK ^= 1ULL << (i+2); 	// Mask out remaining search_depth primes
	if (HYPERPOWER) SCORE_MASK ^= 1ULL << (HYPERPOWER+2);
#else				// POPCNT version
	SCORE_MASK = ~0x01010101ULL;						// Mask out primes 2 and 3
	for (i = 2; i < SEARCH_DEPTH+1; i++) SCORE_MASK ^= 1ULL << ((((i+2)&7)<<3) + ((i+2)>>3)); // Mask out remaining search_depth primes
	if (HYPERPOWER) SCORE_MASK ^= 1ULL << ((((HYPERPOWER+2)&7)<<3) + ((HYPERPOWER+2)>>3));
#endif

// Do the operation requested in the command line.

	if (verifying) {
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
		for (i = pow2; ; i++) {
			if (effective) {
				sigma_chain *sc;
				int	effpow;
				sc = sigma_chain_database.carefully_get_sigma_chain (0, i);
				if (sc == NULL) break;
				effpow = - sc->get_small_powers()->get2();
				if (effpow < pow2 || effpow > pow2end) continue;
			} else {
				if (i > pow2end) break;
			}
			std::cout << "Searching for MPFNs of 2^" << i << '\n';

// Do the simple case where we are not iterating through many hyperpower values

			if (orig_hyperpower != 1) {
				searchForMpfn (i);
				continue;
			}

// Iterate through hyperpower values for primes 29 and above.  Move to next prime when two consecutive hyperpower increments yield no solutions.

			for (HYPERPOWER = 9; HYPERPOWER < NUM_SMALL_PRIMES; HYPERPOWER++) {
				int	consecutive_no_good;
				consecutive_no_good = 0;
				for (HYPERPOWER_INC = 2; consecutive_no_good < 2; HYPERPOWER_INC++) {
					std::cout << "Hyperpower is " << prime_database.get_prime_string(HYPERPOWER) << "^+" << HYPERPOWER_INC << '\n';
					TOTAL_GOOD = 0;
					searchForMpfn (i);
					if (TOTAL_GOOD == 0) consecutive_no_good++;
					else consecutive_no_good = 0;
				}
			}
		}
	}
	return (0);
}

// readSigmaChainsDatabase
//
// Read the text database that contains the list of sigma chains.
// A sample entry from the database looks like this:
//	Sigma(2,22) = 2^5.3^3.11.19.47
//	Big factors: 151.197.178481

void readSigmaChainsDatabase ()
{
	ID	id;
	std::ifstream f ("chains" STRINGIFY(NUM_SMALL_PRIMES) ".db");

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

void readSubstitutionDatabase ()
{
	int	num_substs = 0;
	std::ifstream f ("subst.db");
	ID	primes[200];
	int16_t pow1[200];
	int16_t pow2[200];
	int16_t diffs[20];
	int	i, j, k;

// Loop until entire database is processed

	std::cout << "Processing the substitution database" << std::flush;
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

// We cannot use substitutions that change the wac-a-mole primes

		if (j > SEARCH_DEPTH+1) continue;

// Validate the diffs line

#ifdef VALIDATE_SUBSTITUTIONS
{
	small_prime_powers sp;
	sigma_chain *sc;
	int k;
	sp.setInitial (0, 0); // Create a small_prime_powers initialized to biased zeroes
	for (k = 0; k < i; k++) {
		if (prime_database.get_sigma_chain_count (primes[k]) == 0) continue;
		if (pow1[k]) {
			sc = sigma_chain_database.get_sigma_chain (primes[k], pow1[k]);
			if (primes[k] < NUM_SMALL_PRIMES || pow1[k] > 1) sp.add (sc->get_small_powers ());
//			if (primes[k] >= NUM_SMALL_PRIMES && pow1[k] > 1 && pow2[k] == 1) sp.add (sc1->get_small_powers ());
		}
		if (pow2[k]) {
			sc = sigma_chain_database.get_sigma_chain (primes[k], pow2[k]);
			if (primes[k] < NUM_SMALL_PRIMES || pow2[k] > 1) sp.sub (sc->get_small_powers ());
//			if (primes[k] >= NUM_SMALL_PRIMES && pow2[k] > 1 && pow1[k] == 1) sp.sub (sc1->get_small_powers ());
		}
	}
	for (k = 0; k < j; k++) {
		int d = (k == 0 ? sp.get2() : k == 1 ? sp.get3() : sp.get(k));
		if (diffs[k] != -d) {
			diffs[k] = -d;
		}
	}
}
#endif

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

#ifdef COUNT_SUBST
		i = CHASH (primes[0], pow1[0]);
		sub->count_next = count_hash[i];
		count_hash = sub;
//		i = CHASH (primes[0], pow2[0]);
//		sub->count_next[1] = count_hash[i];
//		count_hash[i] = MAKE_SPTR (sub, 1);
#endif
	}
	std::cout << ", " << num_substs << " substitutions.\n";
}

// readMpfnDatabase
// This code reads mpfn.srt so that we can see if found MPFNs are new.

void readMpfnDatabase ()
{
	std::ifstream f ("mpfn.srt");
	std::cout << "Processing the MPFN database" << std::flush;
	memset (KNOWN_MPFNS, 0, 8000 * 20 * sizeof (short));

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
		std::istrstream s2 (line);
		for ( ; ; ) {
			char	buf[80];
			char	*bufp;
			ID	p;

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

	std::istrstream s2 (line);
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

	std::ifstream f ("mpfn.srt");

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
	std::ifstream f ("mpfn.srt");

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

		f.getline (refind_mpfn, sizeof (refind_mpfn), '\n');
		if (f.eof ()) break;
		std::cout << "-------------------\n";

// Verify the MPFN

		{
			search_state ss;
			verifyLine (ss, refind_mpfn);
			if (!ss.isMPFN ()) {
				std::cout << "BAD!!: " << refind_mpfn << '\n';
				continue;
			}
			refind_multiplier = ss.multiplier ();
		}
		count++;

// Print out the line

		memcpy (buf, refind_mpfn, 166); buf[166] = 0;
		std::cout << buf << '\n';

// Process the power of two

		std::istrstream s2 (refind_mpfn);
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

		for ( ; ; ) {
			char	*bufp;
			ID	p;

			eatwhite (s2);
			bufp = buf;
			while (isdigit (s2.peek ())) *bufp++ = s2.get ();
			*bufp = 0;

			if (buf[0]) {
				if (s2.peek () == '.') {
					s2.ignore ();
					s2 >> power;
				} else
					power = 1;

				p = prime_database.add (buf);
				if (p <= SEARCH_DEPTH) {
					sc = sigma_chain_database.carefully_get_sigma_chain (p, power);
					if (! (ss.add_next_search_power (sc))) goto pruned;
					continue;
				}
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

	std::cout << "Found: " << Winners << ", Not Found: " << count-Winners << '\n';
	std::cout << "Pruned: " << pruned << ", looped: " << looped << ", search failed: " << count-Winners-pruned-looped << '\n';
	std::cout << "Substitutions: " << SubstWinners << ", Losers: " << Losers << '\n';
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

	start_timer (6);
	sc = sigma_chain_database.carefully_get_sigma_chain (0, two_power);
	if (sc == NULL) return;
	ss.add2 (sc);

// Finish the search process by seeing if this results in a mpfn

	while (ss.traverse ()) {
		ss.finish_search ();
	}
}
