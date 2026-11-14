// MASSAGE.CPP - Reduce the sigma chains database even further.
// Author: George Woltman
// Address: woltman@alum.mit.edu
// Copyright 1997-2026 George Woltman.  MIT License, see LICENSE.
//
// Thanks to Ron Sorli for much of the Sigma Chains Database
//


//
// Standard include files
//

#include "ctype.h"
#include <fstream>
#include <iostream>
#include "memory.h"
#include "stdio.h"
#include "stdlib.h"
#include "string.h"

//
// #defines
//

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
int ADDITIONAL_SMALL_PRIMES[] = {
	809,811,821,823,827,829,839,853,859,877,881,911,919,937,941,953,991,1093,1129,1171,1201,1279,1723,1801,1861,1873,3121,3541,3833,5419};

int isSmallPrime (int p) {
	int	i;
	if (p < SMALL_PRIME_LIMIT) return (1);
	for (i = 0; i < sizeof(ADDITIONAL_SMALL_PRIMES)/sizeof(int); i++)
		if (p == ADDITIONAL_SMALL_PRIMES[i]) return (1);
	return (0);
}

//************************************************************
// Step 1.  Factor each sigma chain a little bit further.
//************************************************************

char	output_line[16384];
struct line_info {
	char	*source;
	char	*line;
} lines[200];
int	line_count = 0;

char * makecopy (char *p)
{
	char	*q;
	q = (char *) malloc (strlen (p) + 1);
	strcpy (q, p);
	return (q);
}

void remember_line (char *source, char *line)
{
	if (source != NULL) source = makecopy (source);
	line = makecopy (line);
	lines[line_count].source = source;
	lines[line_count++].line = line;
}

char * find_line (char *p)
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

void free_lines ()
{
	for (int i = 0; i < line_count; i++) {
		free (lines[i].source);
		free (lines[i].line);
	}
	line_count = 0;
}


unsigned long factors[50];
short powers[50];
int count;

void factor (unsigned long, short);
void addfactor (unsigned long, short);
void removefactor (unsigned long);

void addfactor (unsigned long p, short pow)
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

void removefactor (unsigned long p)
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

void getsmallestfactor (unsigned long *res, short *pow)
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

void printfactors ()
{
	int	first;
	short	power;

	first = 1;
	for ( ; ; ) {
		unsigned long p;
		getsmallestfactor (&p, &power);
		if (p == 0) break;
		if (first) first = 0;
		else std::cout << '.';
		std::cout << p;
		if (power > 1) std::cout << '^' << power;
		removefactor (p);
	}
	std::cout << '\n';

	if (output_line[0])
		std::cout << "Med: " << output_line << '\n';
}

int64_t ato64 (char *p) {
	if (strlen (p) > 9) {
		int len;
		char *q;
		char buf[20];

		len = strlen (p);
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


char *print64 (int64_t p) {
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


void process_line (char *source)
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
			int len1 = strlen (primes [biggest]);
			int len2 = strlen (primes [i]);
			if (len2 > len1 ||
			    (len2 == len1 &&
			     strcmp (primes[i], primes[biggest]) > 0))
				biggest = i;
		}

		if (strlen (primes[biggest]) < 5 && isSmallPrime (atoi (primes[biggest]))) {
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

//
// Main entry point.  This starts the whole process
//

int main (int argc, char *argv[])
{
	int	power_of_two;

// See if we are to build a database for just one power of two.

	power_of_two = 0;
	if (argc > 1) power_of_two = atoi (argv[1]);

// Read the sigma chains database.

// Read the text database that contains the list of sigma chains.
// A sample entry from the database looks like this:
//	sigma(2,48) = 127.4432676798593
//		for 4432676798593 ===> 2.11.201485309027
//		for 201485309027 ===> 2^2.3.7589.2212471
//		for 2212471 ===> 2^3.347.797
//	leaving 2^6.3.11.127.347.797.7589

	std::ifstream f ("chains");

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
			std::cout << "Sig(" << sc_prime << ',' << sc_power << "): ";
			printfactors ();
		}

		free_lines ();
		if (f.eof ()) break;
	}
	return (0);
}
