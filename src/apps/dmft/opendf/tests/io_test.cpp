/*****************************************************************************
 *
 * ALPS DMFT Project: OpenDF
 *
 * Copyright (C) 2026 by the ALPS collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

#include "test_utils.hpp"

#include <opendf/atomic_limit.hpp>
#include <opendf/io.hpp>

#include <gtest/gtest.h>

#include <cstdio>

using namespace opendf;

TEST(io, input_round_trip)
{
    const std::string file = opendf_test::temp_file("opendf_io_test.h5");
    std::remove(file.c_str());
    df_input in = atomic_limit_input(4.0, 2.0, 6, 2);
    in.density_vertex[0](1, 2) += 0.5; // not symmetric in (nu1, nu2): a transposed read is caught below
    {
        alps::hdf5::archive ar(file, "w");
        io::write_input(ar, "atomic", in);
    }
    const df_input out = io::read_input(file, "atomic");
    EXPECT_TRUE(out.fgrid == in.fgrid);
    EXPECT_TRUE(out.bgrid == in.bgrid);
    EXPECT_NEAR(out.fgrid.beta, 2.0, 1e-12);
    EXPECT_LT((out.gw - in.gw).abs().maxCoeff(), 1e-14);
    EXPECT_LT((out.delta - in.delta).abs().maxCoeff(), 1e-14);
    for (int ib = 0; ib < in.bgrid.size; ++ib) {
        EXPECT_LT((out.density_vertex[ib] - in.density_vertex[ib]).norm(), 1e-12);
        EXPECT_LT((out.magnetic_vertex[ib] - in.magnetic_vertex[ib]).norm(), 1e-12);
    }
    EXPECT_THROW(io::read_input(file, "dmft"), std::runtime_error);
    std::remove(file.c_str());
}

// Only paramagnetic input is supported: a spin-dependent Green's function is refused.
TEST(io, spin_polarized_input_is_refused)
{
    const std::string file = opendf_test::temp_file("opendf_io_test_spin.h5");
    std::remove(file.c_str());
    const df_input in = atomic_limit_input(4.0, 2.0, 6, 1);
    {
        alps::hdf5::archive ar(file, "w");
        io::write_input(ar, "atomic", in);
        gw_type delta1 = in.delta;
        delta1[3] *= 1.01;
        io::write(ar, "/atomic/delta1", in.fgrid, delta1);
    }
    EXPECT_THROW(io::read_input(file, "atomic"), std::runtime_error);
    std::remove(file.c_str());
}

TEST(io, gk_round_trip)
{
    const std::string file = opendf_test::temp_file("opendf_io_test_gk.h5");
    std::remove(file.c_str());
    ladder_df df(atomic_limit_input(4.0, 2.0, 6, 1), lattice::from_name("triangular", 1.0, 0.5), 4);
    {
        alps::hdf5::archive ar(file, "w");
        io::write(ar, "/df/gd", df.fgrid(), df.mesh(), df.gd0());
    }
    alps::hdf5::archive ar(file, "r");
    const gk_type g = io::read_gk(ar, "/df/gd", df.fgrid(), df.mesh());
    EXPECT_LT((g - df.gd0()).abs().maxCoeff(), 1e-14);
    EXPECT_THROW(io::read_gk(ar, "/df/gd", df.fgrid(), kmesh(2, 6)), std::runtime_error);
    std::remove(file.c_str());
}

TEST(matsubara_grid, from_values)
{
    const matsubara_grid f(true, 2.5, -3, 6);
    EXPECT_TRUE(matsubara_grid::from_values(f.values(), true) == f);
    EXPECT_NEAR(f.value(f.index(0)).imag(), pi / 2.5, 1e-14);
    const matsubara_grid b(false, 2.5, 0, 1);
    EXPECT_TRUE(matsubara_grid::from_values(b.values(), false, 2.5) == b);
    EXPECT_THROW(matsubara_grid::from_values(b.values(), false), std::invalid_argument); // beta unknown
    std::vector<std::complex<double>> gap = f.values();
    gap.erase(gap.begin() + 2);
    EXPECT_THROW(matsubara_grid::from_values(gap, true), std::invalid_argument);
    EXPECT_THROW(matsubara_grid::from_values(f.values(), false), std::invalid_argument); // fermionic values
    EXPECT_THROW(f.index(3), std::out_of_range);
}
