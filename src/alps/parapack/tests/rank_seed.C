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
#include <random>
#include <set>

// Rank 0 keeps SEED, so serial and single-rank runs are unchanged.
TEST(RankSeed, RankZeroKeepsSeed) {
  for (std::uint32_t seed : {0u, 1u, 2048u, 4294967295u})
    EXPECT_EQ(alps::rank_seed(seed, 0), seed);
}

// Rank k > 0 is the first value of std::seed_seq{SEED, k}. The values of
// std::seed_seq are not fixed by the standard, so compare with it directly.
TEST(RankSeed, RanksAreSeededFromASeedSequence) {
  for (std::uint32_t seed : {0u, 42u, 4294967295u}) {
    for (int rank : {1, 2, 1000}) {
      std::seed_seq seq{seed, static_cast<std::uint32_t>(rank)};
      std::uint32_t expected;
      seq.generate(&expected, &expected + 1);
      EXPECT_EQ(alps::rank_seed(seed, rank), expected);
    }
  }
}

// Rank k of SEED used to be seeded with SEED ^ (k << 11), so rank 1 of SEED=0
// repeated rank 0 of SEED=2048.
TEST(RankSeed, RanksDoNotRepeatNearbySeeds) {
  for (std::uint32_t seed : {0u, 42u})
    for (int rank = 1; rank < 64; ++rank)
      EXPECT_NE(alps::rank_seed(seed, rank),
                seed ^ (static_cast<std::uint32_t>(rank) << 11));
}

// The ranks of one run get distinct seeds.
TEST(RankSeed, RanksOfARunAreDistinct) {
  for (std::uint32_t seed : {0u, 42u}) {
    std::set<std::uint32_t> seeds;
    for (int rank = 0; rank < 1024; ++rank)
      seeds.insert(alps::rank_seed(seed, rank));
    EXPECT_EQ(seeds.size(), 1024u);
  }
}
