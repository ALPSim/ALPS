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

#include <gtest/gtest.h>

#include <cmath>

using namespace opendf;

// The atomic-limit input on the square lattice orders antiferromagnetically at low temperature:
// the leading eigenvalue of the magnetic channel at q = (pi, pi) passes 1.
// The run must say so, and must not return a number for the susceptibility there.
TEST(divergence, flagged_and_not_hidden)
{
    const lattice lat = lattice::from_name("square", 1.0);
    const int kpts = 8;
    kmesh mesh(2, kpts);
    const int pipi = mesh.flat({kpts / 2, kpts / 2});
    df_parameters p = opendf_test::quiet();
    p.df_sc_iter = 1;

    // high temperature: fine
    {
        ladder_df df(atomic_limit_input(16.0, 1.0, 16, 1), lat, kpts);
        df.run(p);
        EXPECT_TRUE(df.status().ladder_valid());
        EXPECT_LT(df.status().max_eigenvalue, 1.0);
        EXPECT_GT(df.status().max_eigenvalue, 0.0);
        const Eigen::ArrayXcd ev = df.leading_eigenvalues(channel::magnetic, 0);
        EXPECT_NEAR(ev[pipi].real(), df.status().max_eigenvalue, 1e-12); // the leading instability is (pi, pi)
        EXPECT_TRUE(df.susceptibility(channel::magnetic, 0).isFinite().all());
    }
    // low temperature: beyond the instability
    {
        // the bare ladder (no iteration)
        p.df_sc_iter = 0;
        ladder_df df(atomic_limit_input(16.0, 8.0, 16, 1), lat, kpts);
        df.run(p);
        EXPECT_FALSE(df.status().ladder_valid());
        EXPECT_GT(df.status().divergent_points, 0);
        EXPECT_GE(df.status().max_eigenvalue, 1.0);
        EXPECT_GE(df.leading_eigenvalues(channel::magnetic, 0)[pipi].real(), 1.0);
        const Eigen::ArrayXcd susc = df.susceptibility(channel::magnetic, 0);
        EXPECT_TRUE(std::isnan(susc[pipi].real()));
        // the charge channel is far from an instability
        EXPECT_TRUE(df.susceptibility(channel::density, 0).isFinite().all());

        // an iteration that passes through the divergent ladder is flagged as well
        p.df_sc_iter = 1;
        ladder_df df1(atomic_limit_input(16.0, 8.0, 16, 1), lat, kpts);
        df1.run(p);
        EXPECT_GT(df1.status().bs_unsummed, 0);
        EXPECT_FALSE(df1.status().ladder_valid());
    }
}

// A ladder cut off after a few terms (eval_bs_sc with small n_bs_iter) is not the ladder sum.
TEST(divergence, cut_off_series_is_flagged)
{
    df_parameters p = opendf_test::quiet();
    p.df_sc_iter = 1;
    p.eval_bs_sc = true;
    p.n_bs_iter = 2;
    ladder_df df(atomic_limit_input(16.0, 1.0, 16, 1), lattice::from_name("square", 1.0), 8);
    df.run(p);
    EXPECT_GT(df.status().bs_unsummed, 0);
    EXPECT_FALSE(df.status().ladder_valid());
    p.n_bs_iter = 1000;
    ladder_df df2(atomic_limit_input(16.0, 1.0, 16, 1), lattice::from_name("square", 1.0), 8);
    df2.run(p);
    EXPECT_EQ(df2.status().bs_unsummed, 0);
    EXPECT_TRUE(df2.status().ladder_valid());
}

// A run that stops at the iteration limit reports that it did not converge.
TEST(convergence, reported)
{
    const lattice lat = lattice::from_name("square", 1.0);
    df_parameters p = opendf_test::quiet();
    p.df_sc_iter = 1;
    ladder_df one(atomic_limit_input(4.0, 1.0, 12, 1), lat, 8);
    one.run(p);
    EXPECT_FALSE(one.status().converged);
    EXPECT_EQ(one.status().iterations, 1);
    EXPECT_GT(one.status().diff, p.df_sc_cutoff);

    p.df_sc_iter = 100;
    ladder_df many(atomic_limit_input(4.0, 1.0, 12, 1), lat, 8);
    many.run(p);
    EXPECT_TRUE(many.status().converged);
    EXPECT_LE(many.status().diff, p.df_sc_cutoff);
    EXPECT_LT(many.status().iterations, 100);
}

// The vertex must contain every bosonic frequency that is used.
TEST(input, missing_bosonic_frequency)
{
    df_input in = atomic_limit_input(4.0, 1.0, 8, 2);
    // drop m = -1: the grid is now m = 0, 1
    in.bgrid = matsubara_grid(false, in.bgrid.beta, 0, 2);
    in.density_vertex.erase(in.density_vertex.begin());
    in.magnetic_vertex.erase(in.magnetic_vertex.begin());
    ladder_df df(in, lattice::from_name("square", 1.0), 4);
    df_parameters p = opendf_test::quiet();
    p.nbosonic = 2;
    EXPECT_THROW(df.run(p), std::invalid_argument);
    p.nbosonic = 1;
    EXPECT_NO_THROW(df.run(p));
}

// Only one half of the frequencies: the sums over the grid would be wrong.
TEST(input, asymmetric_fermionic_grid)
{
    df_input in = opendf_test::empty_input(1.0, 4, 1);
    in.fgrid = matsubara_grid(true, 1.0, 0, 8);
    EXPECT_THROW(in.check(), std::invalid_argument);
}

// Delta = 0 and a k-point with e(k) = 0: the bare dual Green's function vanishes there
// (up to rounding). Nothing may become NaN because of it.
TEST(input, vanishing_bare_dual_green_function)
{
    df_input in = atomic_limit_input(2.0, 1.0, 8, 1);
    in.delta.setZero();
    ladder_df df(in, lattice::from_name("square", 1.0), 4); // (pi/2, pi/2) is on the mesh
    ASSERT_LT(std::abs(df.gd0()(df.mesh().flat({1, 1}), 0)), 1e-15);
    df_parameters p = opendf_test::quiet();
    const gw_type delta_update = df.run(p);
    EXPECT_TRUE(df.status().finite);
    EXPECT_TRUE(df.sigma_d().allFinite());
    EXPECT_TRUE(df.glat().allFinite());
    EXPECT_TRUE(df.sigma_lat(0.0).allFinite());
    EXPECT_TRUE(delta_update.allFinite());
}

TEST(status, not_valid_before_run)
{
    ladder_df df(atomic_limit_input(4.0, 1.0, 8, 1), lattice::from_name("square", 1.0), 4);
    EXPECT_FALSE(df.status().ladder_valid());
}
