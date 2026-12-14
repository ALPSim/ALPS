/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 2013 by Andreas Hehn <hehn@phys.ethz.ch>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#include <alps/utility/bitops.hpp>
#include <cstdint>

#include <gtest/gtest.h>

TEST(BitOperations, CountsHighBitsInBothWidths) {
    const std::uint32_t ui = std::uint32_t(5) << (sizeof(std::uint32_t)*8-4);
    const std::uint64_t uli = std::uint64_t(5) << (sizeof(std::uint64_t)*8-4);
    EXPECT_EQ(alps::popcnt(ui), 2);
    EXPECT_EQ(alps::popcnt(uli), 2);
}
