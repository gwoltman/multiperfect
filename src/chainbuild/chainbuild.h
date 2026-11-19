// CHAINBUILD.H - Build the sigma chains database (chainsNNN.db) from the raw sigma chains (data/chains).
// Copyright 1997-2026 George Woltman.  MIT License, see LICENSE.
//
// massage reduces each raw chain to its small primes plus a list of the other primes met (Sig and Med lines);
// massage1 then splits those into medium primes (met in two or more chains, so they can conflict) and big primes
// (Big lines).  The functions are not thread safe; call them from one thread at a time.

#ifndef CHAINBUILD_H
#define CHAINBUILD_H

#include <iostream>
#include <string>

namespace chainbuild {

// massage: read raw chains from in and write the reduced chains to out.  power_of_two = 0 keeps every
// sigma(2,k) chain; otherwise only sigma(2,power_of_two).
void massage (std::istream &in, std::ostream &out, int power_of_two = 0);

// massage1: from massage's output (read twice, so it is passed as a string), write the chains database to out
void massage1 (const std::string &massaged, std::ostream &out);

// Both steps: raw chains text in, chains database text out
std::string build_database (const std::string &raw, int power_of_two = 0);

}

#endif
