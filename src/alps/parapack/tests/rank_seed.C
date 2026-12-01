/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#include <alps/parapack/util.h>
#include <gtest/gtest.h>
#include <cstdint>

// Rank 0 keeps SEED, so serial and single-rank runs are unchanged.
TEST(RankSeed, RankZeroKeepsSeed) {
  for (std::uint32_t seed : {0u, 1u, 2048u, 4294967295u})
    EXPECT_EQ(alps::rank_seed(seed, 0), seed);
}

// Rank k of SEED used to be seeded with SEED ^ (k << 11), so rank 1 of SEED=0
// repeated rank 0 of SEED=2048. Rank k > 0 is now the first value of
// std::seed_seq{SEED, k}; the pinned values catch a change of that scheme.
TEST(RankSeed, RanksAreSeededFromASeedSequence) {
  EXPECT_NE(alps::rank_seed(0, 1), 2048u);
  EXPECT_EQ(alps::rank_seed(0, 1), 3228562384u);
  EXPECT_EQ(alps::rank_seed(42, 1), 1005836838u);
  EXPECT_EQ(alps::rank_seed(42, 2), 3116367807u);
}
