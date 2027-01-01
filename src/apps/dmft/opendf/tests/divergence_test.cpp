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

#include <Eigen/LU>

#include <gtest/gtest.h>

#include <cmath>
#include <complex>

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
        EXPECT_EQ(df.status().max_eigenvalue,
                  std::max(df.leading_eigenvalues(channel::magnetic, 0).real().maxCoeff(),
                           df.leading_eigenvalues(channel::density, 0).real().maxCoeff()));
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

// Two eigenvalues above 1: det(1 - V chi) is positive, so only the eigenvalues show that the
// ladder diverges. If they cannot be computed (here: one iteration of the solver) the result must
// not look verified. The vertex couples frequencies of equal sign only; the two blocks give a
// complex conjugate pair of eigenvalues.
TEST(divergence, unchecked_is_not_valid)
{
    const lattice lat = lattice::from_name("triangular", 1.0, 0.6);
    const int nf = 8;
    df_input in = static_vertex(0.0, nf);
    const auto set_blocks = [&](double u) {
        for (int w1 = 0; w1 < 2 * nf; ++w1)
            for (int w2 = 0; w2 < 2 * nf; ++w2) in.magnetic_vertex[0](w1, w2) = (w1 < nf) == (w2 < nf) ? u : 0.0;
    };
    // The largest eigenvalue, u Re sum_{w > 0} chi(w), is set to 2 and, as a control, to 0.5.
    const ladder_df bare(in, lat, 4);
    const double sum = bare.bubbles(bare.gd0(), 0).rightCols(nf).rowwise().sum().real().maxCoeff();
    ASSERT_GT(sum, 0.0);
    df_parameters p = opendf_test::quiet();
    for (double largest : {2.0, 0.5}) {
        set_blocks(largest / sum);
        for (int solver_iterations : {0, 1}) {
            p.df_sc_iter = 0; // the ladder of the bare dual Green's function
            p.eigenvalue_max_iter = solver_iterations;
            ladder_df df(in, lat, 4);
            df.run(p);
            const Eigen::ArrayXcd susc = df.susceptibility(channel::magnetic, 0);
            const double eigenvalue = df.status().max_eigenvalue;
            if (solver_iterations == 0) {
                EXPECT_EQ(df.status().unchecked_points, 0);
                EXPECT_EQ(df.status().divergent_points > 0, largest > 1);
                EXPECT_EQ(df.status().ladder_valid(), largest < 1);
                EXPECT_NEAR(eigenvalue, largest, 1e-10);
                EXPECT_EQ(susc.isFinite().all(), largest < 1);
            } else {
                EXPECT_EQ(df.status().divergent_points, 0);
                EXPECT_GT(df.status().unchecked_points, 0);
                EXPECT_FALSE(df.status().ladder_valid());
                EXPECT_TRUE(std::isnan(eigenvalue));
                EXPECT_FALSE(susc.isFinite().all());
            }
            // the determinant sees nothing in any of these cases
            p.df_sc_iter = 1;
            ladder_df once(in, lat, 4);
            once.run(p);
            EXPECT_EQ(once.status().bs_unsummed, 0);
        }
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

// The bare ladder diverges, but there is a solution with a convergent one. A start from a smaller
// dual Green's function finds it from below the instability. The start from the bare one must lead
// to it as well, and not to the other solution, whose ladder diverges.
TEST(divergence, iterations_return_below_the_instability)
{
    const lattice lat = lattice::from_name("square", 1.0);
    const df_input in = atomic_limit_input(4.0, 1.7, 8, 1);
    df_parameters p = opendf_test::quiet();
    p.df_sc_mix = 0.2;
    p.df_sc_cutoff = 1e-10;

    ladder_df below(in, lat, 4);
    EXPECT_GE(below.check_ladder(0, 0).max_eigenvalue, 1.0);
    below.set_gd(0.5 * below.gd0());
    EXPECT_LT(below.check_ladder(0, 0).max_eigenvalue, 1.0);
    below.run(p);
    ASSERT_TRUE(below.status().converged);
    ASSERT_TRUE(below.status().ladder_valid());

    for (double mix : {0.2, 1.0}) {
        p.df_sc_mix = mix;
        ladder_df bare(in, lat, 4);
        bare.run(p);
        EXPECT_TRUE(bare.status().converged) << "mixing " << mix;
        EXPECT_TRUE(bare.status().ladder_valid()) << "mixing " << mix;
        const double change = (below.gd() - below.gd0()).abs().maxCoeff();
        EXPECT_LT((bare.gd() - below.gd()).abs().maxCoeff(), 1e-6 * change) << "mixing " << mix;
    }
}

// Iteration 9 does not use a cut-off series any more, but its G still contains a part of those before.
// Such an unfinished result is refused, also after a continued run, unless that converges.
TEST(divergence, unfinished_after_a_cut_off_series)
{
    const lattice lat = lattice::from_name("square", 1.0);
    const df_input in = atomic_limit_input(3.0, 2.0, 8, 2);
    df_parameters p = opendf_test::quiet();
    p.df_sc_mix = 0.05;
    p.df_sc_iter = 10;
    ladder_df df(in, lat, 4);
    df.run(p);
    ASSERT_FALSE(df.status().converged);
    EXPECT_EQ(df.status().divergent_points, 0);
    EXPECT_GT(df.status().bs_unsummed, 0);
    EXPECT_FALSE(df.status().ladder_valid());

    // From its G alone nothing is known of the cut-off series, and the next iterations use none.
    p.df_sc_iter = 1;
    ladder_df next(in, lat, 4);
    next.set_gd(df.gd());
    next.run(p);
    EXPECT_TRUE(next.status().ladder_valid());
    next.set_gd(df.gd(), df.status().bs_unsummed);
    next.run(p);
    EXPECT_FALSE(next.status().ladder_valid());
    p.df_sc_iter = 2000;
    next.run(p);
    EXPECT_TRUE(next.status().converged);
    EXPECT_TRUE(next.status().ladder_valid());
}

// Close to the instability the series converges slowly: a cut-off one would give wrong susceptibilities.
// Reference: b^T (1 - V chi)^-1 V b, see saved_results_test.cpp.
TEST(divergence, susceptibility_close_to_the_instability)
{
    const lattice lat = lattice::from_name("square", 1.0);
    const df_input in = atomic_limit_input(4.0, 1.46, 8, 1);
    const ladder_df df(in, lat, 4);
    const double largest = df.leading_eigenvalues(channel::magnetic, 0).real().maxCoeff();
    EXPECT_GT(largest, 0.95);
    ASSERT_LT(largest, 1.0);

    const kmesh& mesh = df.mesh();
    gk_type gdl = df.gd0();
    for (int k = 0; k < mesh.size(); ++k) {
        const double e = lat.dispersion({mesh.value(mesh.indices(k)[0]), mesh.value(mesh.indices(k)[1])});
        for (int w = 0; w < gdl.cols(); ++w) gdl(k, w) /= in.gw[w] * (e - in.delta[w]);
    }
    const gk_type chi = df.bubbles(df.gd0(), 0), b = df.bubbles(gdl, 0);
    const matrix_type& V = in.magnetic_vertex[0];
    const Eigen::ArrayXcd susc = df.susceptibility(channel::magnetic, 0);
    for (int q = 0; q < mesh.size(); ++q) {
        const Eigen::VectorXcd bq = b.row(q).transpose().matrix();
        const matrix_type kernel = matrix_type::Identity(V.rows(), V.cols()) - V * chi.row(q).matrix().asDiagonal();
        const std::complex<double> expected = 0.5 * (bq.transpose() * kernel.fullPivLu().solve(V * bq))(0, 0);
        EXPECT_LT(std::abs(susc[q] - expected), 1e-9 * std::abs(expected)) << "q = " << q;
    }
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

// With mixing 1 the iterations cycle around the solution. The automatic reduction of the mixing
// must find it, and it must be that of a small fixed mixing.
TEST(convergence, mixing_reduced_when_cycling)
{
    const lattice lat = lattice::from_name("square", 1.0);
    const df_input in = atomic_limit_input(4.0, 1.5, 8, 1);
    df_parameters p = opendf_test::quiet();
    p.df_sc_iter = 300;
    p.df_sc_cutoff = 1e-10;

    p.update_df_mixing = false;
    ladder_df cycling(in, lat, 4);
    cycling.run(p);
    EXPECT_FALSE(cycling.status().converged);

    p.df_sc_mix = 0.2;
    ladder_df small(in, lat, 4);
    small.run(p);
    ASSERT_TRUE(small.status().converged);
    EXPECT_TRUE(small.status().ladder_valid());

    p.df_sc_mix = 1.0;
    p.update_df_mixing = true;
    ladder_df automatic(in, lat, 4);
    automatic.run(p);
    EXPECT_TRUE(automatic.status().converged);
    EXPECT_TRUE(automatic.status().ladder_valid());
    EXPECT_LT(automatic.status().mixing, 1.0);
    const double change = (small.gd() - small.gd0()).abs().maxCoeff();
    EXPECT_LT((automatic.gd() - small.gd()).abs().maxCoeff(), 1e-6 * change);
}

// The same from a start below 1: with 0.5 this input cycles as well.
TEST(convergence, mixing_reduced_from_one_half)
{
    const lattice lat = lattice::from_name("square", 1.0);
    const df_input in = atomic_limit_input(1.5, 1.5, 8, 1);
    df_parameters p = opendf_test::quiet();
    p.df_sc_iter = 300;
    p.df_sc_cutoff = 1e-10;
    p.df_sc_mix = 0.5;
    ladder_df automatic(in, lat, 4);
    automatic.run(p);
    EXPECT_TRUE(automatic.status().converged);
    EXPECT_TRUE(automatic.status().ladder_valid());
    EXPECT_LT(automatic.status().mixing, 0.5);

    p.update_df_mixing = false;
    ladder_df cycling(in, lat, 4);
    cycling.run(p);
    EXPECT_FALSE(cycling.status().converged);

    p.df_sc_mix = 0.2;
    ladder_df small(in, lat, 4);
    small.run(p);
    ASSERT_TRUE(small.status().converged);
    const double change = (small.gd() - small.gd0()).abs().maxCoeff();
    EXPECT_LT((automatic.gd() - small.gd()).abs().maxCoeff(), 1e-6 * change);
}

// After a restart the residuals are first larger than the smallest of the abandoned iterations.
// That is not cycling: the mixing stays above its floor of 0.05, which needs 950 iterations.
TEST(convergence, mixing_not_reduced_further_than_needed)
{
    df_parameters p = opendf_test::quiet();
    p.df_sc_mix = 0.5;
    p.df_sc_iter = 700;
    p.df_sc_cutoff = 1e-8;
    ladder_df df(atomic_limit_input(2.0, 2.0, 8, 1), lattice::from_name("square", 1.0), 4);
    df.run(p);
    EXPECT_TRUE(df.status().converged);
    EXPECT_TRUE(df.status().ladder_valid());
    EXPECT_LT(df.status().mixing, 0.5);
    EXPECT_GT(df.status().mixing, 0.05);
}

// With this cutoff the iteration that converges is also the 13th without a clearly smaller
// residual. Restarting then would return the bare dual Green's function as the solution.
TEST(convergence, no_restart_after_convergence)
{
    df_parameters p = opendf_test::quiet();
    p.df_sc_cutoff = 0.0664881;
    ladder_df df(atomic_limit_input(2.5, 3.3, 8, 1), lattice::from_name("square", 1.0), 4);
    df.run(p);
    ASSERT_TRUE(df.status().converged);
    EXPECT_GT((df.gd() - df.gd0()).abs().maxCoeff(), p.df_sc_cutoff);
}

// Iteration 14 is the last one allowed, and also the 13th without a clearly smaller residual. Restarting
// then would return the bare dual Green's function.
TEST(convergence, no_restart_in_the_last_iteration)
{
    df_parameters p = opendf_test::quiet();
    p.df_sc_iter = 15;
    const df_input in = atomic_limit_input(6.0, 1.7, 8, 2);
    ladder_df df(in, lattice::from_name("square", 1.0), 4);
    df.run(p);
    ASSERT_FALSE(df.status().converged);
    EXPECT_GT((df.gd() - df.gd0()).abs().maxCoeff(), 1e-3 * df.gd0().abs().maxCoeff());
    // With one iteration more it does restart.
    p.df_sc_iter = 16;
    ladder_df more(in, lattice::from_name("square", 1.0), 4);
    more.run(p);
    EXPECT_LT(more.status().mixing, p.df_sc_mix);
}

// A mixing below the smallest automatic one, 0.05, must not be raised to it.
TEST(convergence, small_mixing_is_kept)
{
    df_parameters p = opendf_test::quiet();
    p.df_sc_mix = 0.02;
    p.df_sc_iter = 60; // the residual grows at first, which counts as cycling
    ladder_df df(atomic_limit_input(3.0, 3.0, 8, 1), lattice::from_name("square", 1.0), 4);
    df.run(p);
    EXPECT_EQ(df.status().mixing, 0.02);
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

    // The susceptibilities there are the limit of those for a small Delta. Without hopping, as from
    // opendf_atomic --t=0, and with e(k) = 0 in double precision, G_dual0 is exactly zero.
    df_input near = in;
    near.delta.setConstant(std::complex<double>(0, 1e-7));
    for (double hopping : {1.0, 0.0}) {
        ladder_df at(in, lattice::from_name("square", hopping), 4), close(near, lattice::from_name("square", hopping), 4);
        at.run(p);
        close.run(p);
        for (channel c : {channel::magnetic, channel::density}) {
            const Eigen::ArrayXcd susc = at.susceptibility(c, 0);
            ASSERT_TRUE(susc.isFinite().all());
            EXPECT_LT((susc - close.susceptibility(c, 0)).abs().maxCoeff(), 1e-5 * susc.abs().maxCoeff());
        }
    }
}

TEST(status, not_valid_before_run)
{
    ladder_df df(atomic_limit_input(4.0, 1.0, 8, 1), lattice::from_name("square", 1.0), 4);
    EXPECT_FALSE(df.status().ladder_valid());
}
