// CHAINBUILD.CPP - Build the sigma chains database from the raw sigma chains (the massage and massage1 steps).
// Author: George Woltman
// Address: woltman@alum.mit.edu
// Copyright 1997-2026 George Woltman.  MIT License, see LICENSE.
//
// Thanks to Ron Sorli for much of the Sigma Chains Database
//

#include "chainbuild.h"

#include "ctype.h"
#include <sstream>
#include "memory.h"
#include "stdio.h"
#include "stdlib.h"
#include "string.h"
#include <stdint.h>
#include <algorithm>
#include <vector>

namespace chainbuild {

//************************************************************
// massage: factor each sigma chain a little bit further
//************************************************************

#define LIMIT_10_TO_20		70
#define LIMIT_20_TO_40		50
#define LIMIT_40_TO_70		31
#define LIMIT_70_PLUS		25
//#define SMALL_PRIME_LIMIT	120			// NUM_SMALL_PRIMES = 30
//#define SMALL_PRIME_LIMIT	200			// NUM_SMALL_PRIMES = 46
//#define SMALL_PRIME_LIMIT	300			// NUM_SMALL_PRIMES = 62
//#define SMALL_PRIME_LIMIT	400			// NUM_SMALL_PRIMES = 78
//#define SMALL_PRIME_LIMIT	600			// NUM_SMALL_PRIMES = 109
#define SMALL_PRIME_LIMIT	795			// NUM_SMALL_PRIMES = 168 plus additionals
static const int ADDITIONAL_SMALL_PRIMES[] = {
	809,811,821,823,827,829,839,853,859,877,881,911,919,937,941,953,991,1093,1129,1171,1201,1279,1723,1801,1861,1873,3121,3541,3833,5419};

// set_small_primes: the small primes of a layout other than the original one (empty: the original set above)
static std::vector<int> layout_small_primes;
void set_small_primes (const std::vector<int> &primes) { layout_small_primes = primes; std::sort (layout_small_primes.begin (), layout_small_primes.end ()); }
static bool inLayout (int p) { return (std::binary_search (layout_small_primes.begin (), layout_small_primes.end (), p)); }

static int isSmallPrime (int p) {
	if (!layout_small_primes.empty ()) return (inLayout (p));
	if (p < SMALL_PRIME_LIMIT) return (1);
	for (size_t i = 0; i < sizeof(ADDITIONAL_SMALL_PRIMES)/sizeof(int); i++)
		if (p == ADDITIONAL_SMALL_PRIMES[i]) return (1);
	return (0);
}

static char	output_line[16384];
static struct line_info {
	char	*source;
	char	*line;
} lines[200];
static int	line_count = 0;

static char * makecopy (const char *p)
{
	char	*q;
	q = (char *) malloc (strlen (p) + 1);
	strcpy (q, p);
	return (q);
}

static void remember_line (const char *source, const char *line)
{
	lines[line_count].source = source != NULL ? makecopy (source) : NULL;
	lines[line_count++].line = makecopy (line);
}

static char * find_line (const char *p)
{
	if (p == NULL) return (lines[0].line);
	for (int i = 1; i < line_count; i++) {
		if (strcmp (p, lines[i].source) == 0) {
			lines[i].source[0] = 0;
			return (lines[i].line);
		}
	}
	return (NULL);
}

static void free_lines ()
{
	for (int i = 0; i < line_count; i++) {
		free (lines[i].source);
		free (lines[i].line);
	}
	line_count = 0;
}

static unsigned long factors[50];
static short powers[50];
static int count;

static void addfactor (unsigned long p, short pow)
{
	int	i;
	for (i = 0; i < count; i++) {
		if (factors[i] == p) {
			powers[i] += pow;
			return;
		}
	}
	factors[count] = p;
	powers[count++] = pow;
}

static void removefactor (unsigned long p)
{
	int	i;
	for (i = 0; i < count; i++) {
		if (factors[i] == p) {
			count--;
			factors[i] = factors[count];
			powers[i] = powers[count];
			return;
		}
	}
}

static void getsmallestfactor (unsigned long *res, short *pow)
{
	int	j;
	*res = 0;
	for (j = 0; j < count; j++) {
		if (*res == 0 || factors[j] < *res) {
			*res = factors[j];
			*pow = powers[j];
		}
	}
}

static void printfactors (std::ostream &out)
{
	int	first;
	short	power;

	first = 1;
	for ( ; ; ) {
		unsigned long p;
		getsmallestfactor (&p, &power);
		if (p == 0) break;
		if (first) first = 0;
		else out << '.';
		out << p;
		if (power > 1) out << '^' << power;
		removefactor (p);
	}
	out << '\n';

	if (output_line[0])
		out << "Med: " << output_line << '\n';
}

static int64_t ato64 (const char *p) {
	if (strlen (p) > 9) {
		int len;
		const char *q;
		char buf[20];

		len = (int) strlen (p);
		if (len > 18) {
			std::cout << "Num too big: " << p << '\n';
			exit (1);
		}
		q = p + len - 9; strcpy (buf, p); buf[len - 9] = 0;
		return ((int64_t) atoi (buf) * 1000000000 +
			(int64_t) atoi (q));
	}
	return ((int64_t) atoi (p));
}

static char *print64 (int64_t p) {
static	char buf[25];
	if (p > 1000000000) {
		int64_t temp1, temp2;
		temp1 = p / 1000000000;
		temp2 = p - temp1 * 1000000000;
		sprintf (buf, "%lu%09lu",
			 (unsigned long) temp1,
			 (unsigned long) temp2);
	} else
		sprintf (buf, "%lu", (unsigned long) p);
	return (buf);
}

static void process_line (char *source)
{
	char *line;
	char buf[2048];

	line = find_line (source);

	if (source != NULL) {
		if (output_line[0]) strcat (output_line, ".");
		strcat (output_line, source);
	}

// If line is NULL there is no "for" line.  We'll have to factor
// the value ourselves.

	if (line == NULL) {
		int64_t phi;
		unsigned long f;

		phi = ato64 (source) + 1;
		buf[0] = 0;
		for (f = 2; (int64_t) f * f <= phi; f++, f |= 1) {
			while (phi % f == 0) {
				phi /= f;
				if (buf[0]) strcat (buf, ".");
				sprintf (buf+strlen(buf), "%lu", f);
			}
		}
		if (phi > 1) {
			strcat (buf, ".");
			strcpy (buf+strlen(buf), print64 (phi));
		}
		line = buf;
	}

// Use the factorization from the "for" line.

	char	*primes[200];
	short	powers[200];
	int	pcount = 0;
	int	i;

	for ( ; ; ) {
		char	*p;
		primes[pcount++] = line;
		p = strchr (line, '.');
		if (p == NULL) break;
		*p = 0;
		line = p+1;
	}

	for (i = 0; i < pcount; i++) {
		char	*p;
		p = strchr (primes[i], '^');
		if (p == NULL) powers[i] = 1;
		else {
			*p = 0;
			powers[i] = atoi (p+1);
		}
	}

// While there are factors remaining process them (biggest first).

	while (pcount) {
		int	biggest = 0;
		for (i = 1; i < pcount; i++) {
			size_t len1 = strlen (primes [biggest]);
			size_t len2 = strlen (primes [i]);
			if (len2 > len1 ||
			    (len2 == len1 &&
			     strcmp (primes[i], primes[biggest]) > 0))
				biggest = i;
		}

		if (strlen (primes[biggest]) < 10 && isSmallPrime (atoi (primes[biggest]))) {
			addfactor (atoi (primes[biggest]), powers[biggest]);
		}
		else {
			for (i = 0; i < powers[biggest]; i++) {
				process_line (primes[biggest]);
			}
		}
		pcount--;
		primes[biggest] = primes[pcount];
		powers[biggest] = powers[pcount];
	}
}

void massage (std::istream &f, std::ostream &out, int power_of_two)
{

// Read the text database that contains the list of sigma chains.
// A sample entry from the database looks like this:
//	sigma(2,48) = 127.4432676798593
//		for 4432676798593 ===> 2.11.201485309027
//		for 201485309027 ===> 2^2.3.7589.2212471
//		for 2212471 ===> 2^3.347.797
//	leaving 2^6.3.11.127.347.797.7589

// Loop until entire database is processed

	for ( ; ; ) {
		char	line[8192];
		char	sc_prime[80];
		short	sc_power;
		int	prime;

// Process a line - it should be a sigma line.  For example:
//	sigma(2,48) = 127.4432676798593

		f.get (line, sizeof (line), '(');
		f.ignore ();
		f.get (sc_prime, sizeof (sc_prime), ',');
		if (f.eof ()) break;
		f.ignore ();
		f >> sc_power;
		f.ignore ();
		while (isspace (f.peek ())) f.ignore ();
		f.ignore ();
		while (isspace (f.peek ())) f.ignore ();
		f.getline (line, sizeof (line));
		remember_line (NULL, line);

// Process any number of optional intermediate lines.  For example:
//		for 4432676798593 ===> 2.11.201485309027
//		for 201485309027 ===> 2^2.3.7589.2212471
//		for 2212471 ===> 2^3.347.797

		while (isspace (f.peek ())) {
			char	token[50];
			char	bignumber[2048];
			f >> token;
			f >> bignumber;
			while (f.peek () != '>') f.ignore ();
			f.ignore ();
			while (isspace (f.peek ())) f.ignore ();
			f.getline (line, sizeof (line));
			remember_line (bignumber, line);
		}

// Process the leaving.  For example:
//	leaving 2^6.3.11.127.347.797.7589

		f.getline (line, sizeof (line));

// Process lines

		count = 0;
		output_line[0] = 0;

		if (strlen (sc_prime) > 2 ||
		    ((prime = atoi (sc_prime)) == 2 &&
			    (power_of_two == 0 || power_of_two == sc_power)) ||
		    (prime > 2 && prime < 10) ||
		    (prime > 10 && prime < 20 && sc_power <= LIMIT_10_TO_20) ||
		    (prime > 20 && prime < 40 && sc_power <= LIMIT_20_TO_40) ||
		    (prime > 40 && prime < 70 && sc_power <= LIMIT_40_TO_70) ||
		    (prime > 70 && prime < 99 && sc_power <= LIMIT_70_PLUS)) {
			process_line (NULL);
			out << "Sig(" << sc_prime << ',' << sc_power << "): ";
			printfactors (out);
		}

		free_lines ();
		if (f.eof ()) break;
	}
}

//************************************************************
// massage1: separate the medium primes (met in two or more chains) from the big ones
//************************************************************

struct prime_info {
	struct prime_info *next;
	struct prime_info *sigma_p[10];
	short	sigma_power[10];
	short	is_medium;
	short	visiting;	// is_medium is walking through this prime (sigma chains can form a cycle)
	char	prime[4];
};

#define HSIZE 11213
#define HFUNC(p)	(atoi(p) % HSIZE)
static struct prime_info *phash[HSIZE] = {0};

static const int ADDITIONAL_SMALL_PRIMES1[] = {1093,1129,1171,1201,1279,1723,1801,1861,1873,3121,3541,3833,5419};
static int isSmallPrime1 (int p) {
	if (!layout_small_primes.empty ()) return (p >= 1000 && inLayout (p));
	for (size_t i = 0; i < sizeof(ADDITIONAL_SMALL_PRIMES1)/sizeof(int); i++)
		if (p == ADDITIONAL_SMALL_PRIMES1[i]) return (1);
	return (0);
}

static int is_medium (struct prime_info *ptr)
{
	int	i, j;
	if (ptr->is_medium) return (1);
	// The chains of p^a and q^b can each contain the other prime, which would recurse forever.
	if (ptr->visiting) return (0);
	ptr->visiting = 1;
	// Number is a medium if it is on the sigma chain of two other medium numbers
	j = 0;
	for (i = 0; i < 10; i++) {
		if (ptr->sigma_p[i] == NULL) break;
		if (is_medium (ptr->sigma_p[i])) {
			if (j == 0) j = 1;
			else {
				ptr->is_medium = 1;
				ptr->visiting = 0;
				return (1);
			}
		}
	}
	ptr->visiting = 0;
	return (0);
}

static struct prime_info *lookup (const char *p) {
	int	h, i;
	char	buf[1024];
	struct prime_info *ptr;

	strcpy (buf, p); buf[9] = 0;

	h = HFUNC(buf);
	for (ptr = phash[h]; ptr != NULL; ptr = ptr->next)
		if (strcmp (ptr->prime, p) == 0) return (ptr);

	ptr = (struct prime_info *)
		malloc (sizeof (struct prime_info) - 4 + strlen (p) + 1);
	for (i = 0; i < 10; i++) {
		ptr->sigma_p[i] = NULL;
		ptr->sigma_power[i] = 0;
	}
	ptr->visiting = 0;
	ptr->is_medium = (strlen (p) <= 3) || isSmallPrime1 (atoi (p));
	strcpy (ptr->prime, p);
	ptr->next = phash[h];
	phash[h] = ptr;
	return (ptr);
}

static void free_phash ()
{
	for (int h = 0; h < HSIZE; h++) {
		while (phash[h] != NULL) {
			struct prime_info *next = phash[h]->next;
			free (phash[h]);
			phash[h] = next;
		}
	}
}

static void process_bignum (const char *p, short power, const char *big)
{
	struct prime_info *p_p, *p_big;
	int	i;

	p_big = lookup (big);
	if (is_medium (p_big)) return;

	p_p = lookup (p);
	for (i = 0; ; i++) {
		if (i == 10) {
			p_big->is_medium = 1;
			break;
		}
		if (p_big->sigma_p[i] == NULL) {
			p_big->sigma_p[i] = p_p;
			p_big->sigma_power[i] = power;
			break;
		}
		if (p_big->sigma_p[i] == p_p) {
			if (p_big->sigma_power[i] == power)
				p_big->is_medium = 1;
			else
				p_big->sigma_power[i] = power;
			break;
		}
	}
}

static void pass1 (std::istream &f)
{

// Read the text database that contains the list of sigma chains.
// A sample entry from the database looks like this:
//	Sig(2,48): 2^10.3^4.5.7.11^2.19.23.29.127
//	Med: 4432676798593.201485309027.2212471.797.347.7589

	for ( ; ; ) {
		char	line[8192];
		char	sc_prime[80];
		short	sc_power;

// Process a line - it should be a sigma line.  For example:
//	Sig(2,48): 2^10.3^4.5.7.11^2.19.23.29.127

		f.get (line, sizeof (line), '(');
		f.ignore ();
		f.get (sc_prime, sizeof (sc_prime), ',');
		if (f.eof ()) break;
		f.ignore ();
		f >> sc_power;
		f.getline (line, sizeof (line));

// Process optional intermediate line.  For example:
//	Med: 4432676798593.201485309027.2212471.797.347.7589

		if (f.peek () == 'M') {
			char	token[50];
			char	bignumber[2048];

			f >> token;
			f.ignore ();
			while (isspace (f.peek ())) f.ignore ();

			for ( ; ; ) {
				char	*p;

				p = bignumber;
				while (isdigit (f.peek ())) *p++ = (char) f.get ();
				*p = 0;

				process_bignum (sc_prime, sc_power, bignumber);

				if (f.peek () != '.') break;
				f.ignore ();
			}
			f.ignore ();
		}
	}
}

static void pass2 (std::istream &f, std::ostream &out)
{
	for ( ; ; ) {
		char	line[8192];
		char	sc_prime[80];
		struct prime_info *ptr;
		int	sc_medium;

// Process a line - it should be a sigma line.  For example:
//	Sig(2,48): 2^10.3^4.5.7.11^2.19.23.29.127

		f.get (line, sizeof (line), '(');
		f.ignore ();
		f.get (sc_prime, sizeof (sc_prime), ',');
		if (f.eof ()) break;
		f.getline (line, sizeof (line));
		ptr = lookup (sc_prime);
		sc_medium = is_medium (ptr);
		if (sc_medium) out << "Sig(" << sc_prime << line << '\n';

// Process optional intermediate line.  For example:
//	Med: 4432676798593.201485309027.2212471.797.347.7589

		if (f.peek () == 'M') {
			char	mline[8192], bline[8192];
			char	token[50];
			char	bignumber[2048];

			mline[0] = 0;
			bline[0] = 0;

			f >> token;
			f.ignore ();
			while (isspace (f.peek ())) f.ignore ();

			for ( ; ; ) {
				char	*p;

				p = bignumber;
				while (isdigit (f.peek ())) *p++ = (char) f.get ();
				*p = 0;

				ptr = lookup (bignumber);
				p = is_medium (ptr) ? mline : bline;
				if (p[0]) strcat (p, ".");
				strcat (p, bignumber);

				if (f.peek () != '.') break;
				f.ignore ();
			}
			f.ignore ();
			if (sc_medium) {
				if (mline[0]) out << "Med: " << mline << '\n';
				if (bline[0]) out << "Big: " << bline << '\n';
			}
		}
	}
}

void massage1 (const std::string &massaged, std::ostream &out)
{
	std::istringstream in1 (massaged), in2 (massaged);
	pass1 (in1);
	pass2 (in2, out);
	free_phash ();
}

std::string build_database (const std::string &raw, int power_of_two)
{
	std::istringstream in (raw);
	std::ostringstream massaged, db;
	massage (in, massaged, power_of_two);
	massage1 (massaged.str (), db);
	return (db.str ());
}

}
