// SPDX-License-Identifier: MIT
//
// Random numbers for the start vectors of the IETL solvers and for disorder.
// Shared by all IETL tutorials.
#ifndef ALPS_TUTORIALS_IETL_RANDOM_HPP
#define ALPS_TUTORIALS_IETL_RANDOM_HPP

#include <random>

// Numbers in [0,1). IETL passes the generator by value and copies it to create
// the same start vector again: a copy of a std::mt19937 continues with the same
// numbers. Dividing by 2^32 gives the same numbers on every platform, which
// std::uniform_real_distribution does not promise.
class Random {
public:
    explicit Random(unsigned seed = 1) : engine(seed) {}
    double operator()() { return engine() / 4294967296.; }
private:
    std::mt19937 engine;
};

#endif
