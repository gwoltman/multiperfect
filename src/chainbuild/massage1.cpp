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


struct prime_info {
	struct prime_info *next;
	struct prime_info *sigma_p[10];
	short	sigma_power[10];
	short	is_medium;
	char	prime[4];
};

#define HSIZE 11213
#define HFUNC(p)	(atoi(p) % HSIZE)
struct prime_info *phash[HSIZE] = {0};


int ADDITIONAL_SMALL_PRIMES[] = {1093,1129,1171,1201,1279,1723,1801,1861,1873,3121,3541,3833,5419};
int isSmallPrime (int p) {
	int	i;
	for (i = 0; i < sizeof(ADDITIONAL_SMALL_PRIMES)/sizeof(int); i++)
		if (p == ADDITIONAL_SMALL_PRIMES[i]) return (1);
	return (0);
}

int is_medium (struct prime_info *ptr)
{
	int	i, j;
	if (ptr->is_medium) return (1);
	// Number is a medium if it is on the sigma chain of two other medium numbers
	j = 0;
	for (i = 0; i < 10; i++) {
		if (ptr->sigma_p[i] == NULL) break;
		if (is_medium (ptr->sigma_p[i])) {
			if (j == 0) j = 1;
			else {
				ptr->is_medium = 1;
				return (1);
			}
		}
	}
	return (0);
}

struct prime_info *lookup (char *p) {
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
	ptr->is_medium = (strlen (p) <= 3) || isSmallPrime (atoi (p));
	strcpy (ptr->prime, p);
	ptr->next = phash[h];
	phash[h] = ptr;
	return (ptr);
}
	
void process_bignum (char *p, short power, char *big)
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
		
//
// Main entry point.  This starts the whole process
//

void pass1 ()
{

// Read the sigma chains database.

// Read the text database that contains the list of sigma chains.
// A sample entry from the database looks like this:
//	Sig(2,48): 2^10.3^4.5.7.11^2.19.23.29.127
//	Med: 4432676798593.201485309027.2212471.797.347.7589

	std::ifstream f ("chains.tmp");

// Loop until entire database is processed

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
				while (isdigit (f.peek ())) *p++ = f.get ();
				*p = 0;

				process_bignum (sc_prime, sc_power, bignumber);

				if (f.peek () != '.') break;
				f.ignore ();
			}
			f.ignore ();
		}
	}
}

void pass2 ()
{

// Read the sigma chains database.

// Read the text database that contains the list of sigma chains.
// A sample entry from the database looks like this:
//	Sig(2,48): 2^10.3^4.5.7.11^2.19.23.29.127
//	Med: 4432676798593.201485309027.2212471.797.347.7589

	std::ifstream f ("chains.tmp");

// Loop until entire database is processed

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
		if (sc_medium) std::cout << "Sig(" << sc_prime << line << '\n';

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
				while (isdigit (f.peek ())) *p++ = f.get ();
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
				if (mline[0]) std::cout << "Med: " << mline << '\n';
				if (bline[0]) std::cout << "Big: " << bline << '\n';
			}
		}
	}
}


int main (int argc, char *argv[])
{
	pass1 ();
	pass2 ();
	return (0);
}
