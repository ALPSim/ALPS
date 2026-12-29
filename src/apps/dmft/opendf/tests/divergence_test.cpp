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

namespace {

// A vertex that does not depend on frequency: V chi has rank one, with the eigenvalue
// -+U sum_w chi(w). Not a DMFT solution, so that the bubble is not small.
df_input static_vertex(double U, int nf)
{
    df_input in = opendf_test::empty_input(2.0, nf, 1);
    for (int w = 0; w < in.fgrid.size; ++w) in.gw[w] = 1.0 / (in.fgrid.value(w) + 0.7);
    in.density_vertex[0].setConstant(-U);
    in.magnetic_vertex[0].setConstant(U);
    return in;
}

} // namespace

// Eigen's eigenvalue solver stalls on this rank-one matrix, which must not cost the solution.
// Reference: the ladder of a constant vertex in closed form.
TEST(divergence, static_vertex)
{
    const lattice lat = lattice::from_name("triangular", 1.0, 0.6);
    df_parameters p = opendf_test::quiet();
    p.df_sc_iter = 1;
    for (int nf : {8, 16, 32}) {
        const double U = 0.5;
        ladder_df df(static_vertex(U, nf), lat, 4);
        const Eigen::ArrayXcd chi = df.bubbles(df.gd0(), 0).rowwise().sum();
        const Eigen::ArrayXcd ev = df.leading_eigenvalues(channel::magnetic, 0);
        const Eigen::ArrayXcd expected = 0.5 * U * U * U * chi.square() * (3.0 / (1.0 - U * chi) - 1.0 / (1.0 + U * chi));
        ASSERT_GT(chi.abs().maxCoeff(), 1e-2);
        for (int q = 0; q < df.mesh().size(); ++q)
            EXPECT_NEAR(std::abs(ev[q] - std::max(U * chi[q].real(), 0.0)), 0.0, 1e-12) << "nf = " << nf;

        const gk_type g = df.gd0();
        df.run(p);
        EXPECT_TRUE(df.status().ladder_valid());
        EXPECT_EQ(df.status().unchecked_points, 0);
        // Sigma(k, w) = T/N sum_q V(q) G(k + q, w), V = U + U^2 chi + (3 V_m + V_d)/2 beyond second order
        const kmesh& mesh = df.mesh();
        gk_type sigma = gk_type::Zero(mesh.size(), g.cols());
        for (int k = 0; k < mesh.size(); ++k)
            for (int q = 0; q < mesh.size(); ++q) {
                std::vector<int> kq = mesh.indices(k);
                for (int d = 0; d < 2; ++d) kq[d] = (kq[d] + mesh.indices(q)[d]) % mesh.n;
                sigma.row(k) += (U + U * U * chi[q] + expected[q]) * g.row(mesh.flat(kq)) / (2.0 * mesh.size());
            }
        EXPECT_LT((df.sigma_d() - sigma).abs().maxCoeff(), 1e-10 * sigma.abs().maxCoeff());
    }
}

// The leading eigenvalue is a diagnostic. Without it (here: one iteration of its solver) the
// solution is unchanged and is neither called valid nor failed, but a divergence that shows
// in the determinant is still found.
TEST(divergence, unavailable_eigenvalue)
{
    const lattice lat = lattice::from_name("triangular", 1.0, 0.6);
    df_parameters p = opendf_test::quiet();
    p.df_sc_iter = 1;
    ladder_df checked(static_vertex(0.5, 16), lat, 4), unchecked(static_vertex(0.5, 16), lat, 4);
    checked.run(p);
    p.eigenvalue_max_iter = 1;
    unchecked.run(p);
    EXPECT_GT(unchecked.status().unchecked_points, 0);
    EXPECT_EQ(unchecked.status().divergent_points, 0);
    EXPECT_FALSE(unchecked.status().ladder_failed());
    EXPECT_FALSE(unchecked.status().ladder_valid());
    EXPECT_TRUE((checked.sigma_d() == unchecked.sigma_d()).all());
    EXPECT_TRUE((checked.susceptibility(channel::magnetic, 0) == unchecked.susceptibility(channel::magnetic, 0)).all());

    p.df_sc_iter = 0; // only the final check sees the divergence
    ladder_df divergent(static_vertex(50.0, 16), lat, 4);
    divergent.run(p);
    EXPECT_GT(divergent.status().divergent_points, 0);
    EXPECT_TRUE(divergent.status().ladder_failed());
    EXPECT_FALSE(divergent.susceptibility(channel::magnetic, 0).isFinite().all());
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
