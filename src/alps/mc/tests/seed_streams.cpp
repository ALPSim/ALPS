// Copyright (C) 2026 ALPS collaboration. SPDX-License-Identifier: MIT
//
// The random streams of the MPI ranks of one job do not repeat those of a job
// with a neighbouring SEED. Rank k used SEED + k, so rank 1 of SEED=42 drew
// the numbers of rank 0 of SEED=43, and averaging such jobs under-reported
// the error. Rank 0 keeps SEED itself; rank k > 0 seeds from
// std::seed_seq{lo(SEED), hi(SEED), lo(k), hi(k)}.

#include <alps/mc/mcbase.hpp>

#include <boost/random/mersenne_twister.hpp>
#include <gtest/gtest.h>

#include <cstdint>
#include <set>
#include <vector>

namespace {
class draws : public alps::mcbase {
public:
    draws(parameters_type const& params, std::size_t rank) : alps::mcbase(params, rank) {}
    void update() {}
    void measure() {}
    double fraction_completed() const { return 1.; }
    std::vector<std::uint32_t> take(int n) {
        std::vector<std::uint32_t> x(n);
        for (std::uint32_t& v : x) v = random.engine()();
        return x;
    }
};

draws::parameters_type parameters(long seed) {
    draws::parameters_type params;
    draws::define_parameters(params);
    params["SEED"] = seed;
    return params;
}

std::vector<std::uint32_t> stream(long seed, std::size_t rank, int n = 100) {
    return draws(parameters(seed), rank).take(n);
}
}

TEST(mc, RankZeroIsTheMersenneTwisterWithSeed) {
    boost::mt19937 engine(42);
    for (std::uint32_t x : stream(42, 0)) EXPECT_EQ(x, engine());
}

TEST(mc, RankStreamsAreFixed) {
    // std::seed_seq and the engine's seeding from it are specified by the
    // standard, so these values do not depend on the compiler or library.
    std::vector<std::uint32_t> const expected = {842089754u, 291491771u, 1133436381u};
    EXPECT_EQ(stream(42, 1, 3), expected);
}

TEST(mc, RankStreamsDoNotRepeatANeighbouringSeed) {
    EXPECT_NE(stream(42, 1), stream(43, 0));
    EXPECT_NE(stream(42, 2), stream(43, 1));

    // 10,000 ranks each of three neighbouring seeds are all different.
    std::set<std::vector<std::uint32_t>> seen;
    for (long seed = 42; seed <= 44; ++seed) {
        draws::parameters_type const params = parameters(seed);
        for (std::size_t rank = 0; rank < 10000; ++rank)
            seen.insert(draws(params, rank).take(2));
    }
    EXPECT_EQ(seen.size(), 30000u);
}

TEST(mc, RankStreamsUseAllBitsOfSeed) {
    // seeds that differ only above bit 31, such as time-based ones
    if (sizeof(long) < 8) GTEST_SKIP() << "SEED is a 32-bit long";
    long const low = 42;
    long const high = low + (1L << 32);
    EXPECT_NE(stream(low, 1), stream(high, 1));
}
