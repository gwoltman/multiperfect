// MASSAGE1.CPP - Separate the medium primes of the reduced sigma chains from the big ones.
// Author: George Woltman
// Address: woltman@alum.mit.edu
// Copyright 1997-2026 George Woltman.  MIT License, see LICENSE.
//
// Thanks to Ron Sorli for much of the Sigma Chains Database
//
// Reads massage's output from the file "chains.tmp" and writes the sigma chains database to stdout.
// The work is done by chainbuild::massage1 (chainbuild.cpp), which mpfn also uses.

#include "chainbuild.h"

#include <fstream>
#include <sstream>

int main (int argc, char *argv[])
{
	std::ifstream f ("chains.tmp");
	std::ostringstream contents;
	contents << f.rdbuf ();
	chainbuild::massage1 (contents.str (), std::cout);
	return (0);
}
