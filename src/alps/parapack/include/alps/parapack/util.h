/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 1997-2008 by Synge Todo <wistaria@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#ifndef PARAPACK_UTIL_H
#define PARAPACK_UTIL_H

#include <alps/config.h>
#include <cstdint>
#include <string>

namespace alps {

ALPS_DECL int hash(int n, int s = 826);

// Worker seed of MPI rank `rank` in a run started as `program --mpi < parm`.
// Rank 0 keeps `seed`; rank k > 0 takes the first value of
// std::seed_seq{seed, k}. The ranks of one run get distinct seeds, and rank
// k > 0 no longer repeats rank 0 of a nearby seed, as seed ^ (k << 11) did.
ALPS_DECL std::uint32_t rank_seed(std::uint32_t seed, int rank);

ALPS_DECL std::string id2string(int id, std::string const& pad = "_");

ALPS_DECL double parse_percentage(std::string const& str);

} // end namespace alps

#endif // PARAPACK_UTIL_H
