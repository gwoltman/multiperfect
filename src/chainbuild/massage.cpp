// MASSAGE.CPP - Reduce the sigma chains database even further.
// Author: George Woltman
// Address: woltman@alum.mit.edu
// Copyright 1997-2026 George Woltman.  MIT License, see LICENSE.
//
// Thanks to Ron Sorli for much of the Sigma Chains Database
//
// Reads the raw chains from the file "chains" and writes the reduced chains to stdout (chains.tmp for massage1).
// The work is done by chainbuild::massage (chainbuild.cpp), which mpfn also uses.

#include "chainbuild.h"

#include <fstream>
#include "stdlib.h"

int main (int argc, char *argv[])
{
	int	power_of_two;

// See if we are to build a database for just one power of two.

	power_of_two = 0;
	if (argc > 1) power_of_two = atoi (argv[1]);

	std::ifstream f ("chains");
	chainbuild::massage (f, std::cout, power_of_two);
	return (0);
}
