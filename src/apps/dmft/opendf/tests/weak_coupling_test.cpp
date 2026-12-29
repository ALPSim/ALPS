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

#include <gtest/gtest.h>

#include <cmath>
#include <vector>

using namespace opendf;

namespace {

// Static weak-coupling vertex: F_updn = -U, F_upup = 0, so density = -U and magnetic = +U.
df_input weak_coupling_input(double U, double beta, int nf, int nb)
{
    df_input in = opendf_test::empty_input(beta, nf, nb);
    for (int ib = 0; ib < in.bgrid.size; ++ib) {
        in.density_vertex[ib].setConstant(-U);
        in.magnetic_vertex[ib].setConstant(U);
    }
    // Some smooth g and Delta that are NOT a DMFT solution of the lattice, so that the
    // local part of the dual Green's function is finite and the first-order term matters.
    for (int w = 0; w < in.fgrid.size; ++w) {
        const std::complex<double> iw = in.fgrid.value(w);
        in.gw[w] = 1.0 / (iw + 0.3 - 0.8 / (iw - 0.2));
        in.delta[w] = 1.5 / (iw + 0.4);
    }
    return in;
}

int shifted(kmesh const& mesh, int k, int q)
{
    std::vector<int> ki = mesh.indices(k);
    const std::vector<int> qi = mesh.indices(q);
    for (int d = 0; d < mesh.dim; ++d) ki[d] = (ki[d] + qi[d]) % mesh.n;
    return mesh.flat(ki);
}

} // namespace

// One evaluation of the dual self-energy for the static vertex, order by order in U.
// With G the bare dual Green's function, sums restricted to the frequency grid, and
// |m| < nbosonic:
//
//   first order (Hartree-like):  Sigma1(w)    =  U T sum_m G_loc(w + m)
//   second order:                Sigma2(w, k) =  U^2 T/N sum_{m, q} chi0(q, m) G(w + m, k + q),
//                                chi0(q, m)   = -T/N sum_{w', k'} G(w', k') G(w' + m, k' + q)
//
// which is the perturbation theory of the Hubbard interaction (Sigma(tau) = -U^2 G(tau)^2 G(-tau)).
// Even and odd orders are separated with runs at +U and -U. The reference is computed by
// explicit sums, without Fourier transforms and without the ladder equation.
TEST(weak_coupling, first_and_second_order)
{
    const double U = 0.01, beta = 2.0;
    const int nf = 4, nb = 2, kpts = 4;
    const lattice lat = lattice::from_name("triangular", 1.0, 0.6);
    df_parameters p = opendf_test::quiet();
    p.nbosonic = nb;
    p.df_sc_iter = 1;

    ladder_df plus(weak_coupling_input(U, beta, nf, nb), lat, kpts);
    ladder_df minus(weak_coupling_input(-U, beta, nf, nb), lat, kpts);
    plus.run(p);
    minus.run(p);
    const gk_type odd = 0.5 * (plus.sigma_d() - minus.sigma_d());
    const gk_type even = 0.5 * (plus.sigma_d() + minus.sigma_d());

    const gk_type g = plus.gd0();
    const kmesh mesh = plus.mesh();
    const int nw = 2 * nf, nk = mesh.size();
    const double T = 1.0 / beta;
    ASSERT_GT(std::abs(g.col(nf).sum() / double(nk)), 1e-2); // the local part is not small

    gk_type sigma1 = gk_type::Zero(nk, nw), sigma2 = gk_type::Zero(nk, nw);
    for (int m = -nb + 1; m < nb; ++m) {
        Eigen::ArrayXcd chi0 = Eigen::ArrayXcd::Zero(nk);
        for (int q = 0; q < nk; ++q)
            for (int w1 = 0; w1 < nw; ++w1) {
                if (w1 + m < 0 || w1 + m >= nw) continue;
                for (int k1 = 0; k1 < nk; ++k1) chi0[q] += -T / nk * g(k1, w1) * g(shifted(mesh, k1, q), w1 + m);
            }
        for (int w = 0; w < nw; ++w) {
            if (w + m < 0 || w + m >= nw) continue;
            sigma1.col(w) += U * T * g.col(w + m).sum() / double(nk);
            for (int k = 0; k < nk; ++k)
                for (int q = 0; q < nk; ++q) sigma2(k, w) += U * U * T / nk * chi0[q] * g(shifted(mesh, k, q), w + m);
        }
    }
    // The neglected terms are two orders higher: relative size U^2 ~ 1e-4.
    EXPECT_GT(sigma1.abs().maxCoeff(), 1e-5);
    EXPECT_GT(sigma2.abs().maxCoeff(), 1e-8);
    EXPECT_LT((odd - sigma1).abs().maxCoeff(), 1e-3 * sigma1.abs().maxCoeff());
    EXPECT_LT((even - sigma2).abs().maxCoeff(), 1e-3 * sigma2.abs().maxCoeff());
}

// The physical self-energy to first order in U, away from half filling. The impurity is a level
// at -mu without bath, with the density n0 = f(-mu) per spin, so g = 1/(iw + mu - U n0). On the
// lattice the first order is the Hartree term with the lattice density n = 1/N sum_k f(e_k - mu):
// the dual fermions must turn U n0 into U n. The reference has no Matsubara sum and no dual
// quantities; the finite frequency box costs a relative 4e-4.
TEST(weak_coupling, hartree_term_of_the_lattice)
{
    const double U = 1e-3, beta = 2.0, mu = 0.7;
    const int nf = 8, nb = 2 * nf, kpts = 4; // nb: all pairs of fermionic frequencies
    const lattice lat = lattice::from_name("triangular", 1.0, 0.6);
    const auto fermi = [&](double e) { return 1.0 / (std::exp(beta * e) + 1.0); };
    df_parameters p = opendf_test::quiet();
    p.nbosonic = nb;
    p.df_sc_iter = 1;

    const double n0 = fermi(-mu);
    std::vector<gk_type> correction; // for +U and -U: the even orders cancel in the difference
    for (double u : {U, -U}) {
        df_input in = weak_coupling_input(u, beta, nf, nb);
        in.delta.setZero();
        for (int w = 0; w < in.fgrid.size; ++w) in.gw[w] = 1.0 / (in.fgrid.value(w) + mu - u * n0);
        ladder_df df(in, lat, kpts);
        df.run(p);
        gk_type sigma = df.sigma_lat(mu);
        for (int k = 0; k < sigma.rows(); ++k) sigma.row(k) -= df.sigma_dmft(mu).transpose();
        correction.push_back(sigma);
    }
    const kmesh mesh(2, kpts);
    double n = 0;
    for (int k = 0; k < mesh.size(); ++k)
        n += fermi(lat.dispersion({mesh.value(mesh.indices(k)[0]), mesh.value(mesh.indices(k)[1])}) - mu) / mesh.size();
    ASSERT_GT(std::abs(n - n0), 0.1);
    const Eigen::ArrayXcd slope = (correction[0] - correction[1]).col(nf) / (2 * U);
    for (int k = 0; k < mesh.size(); ++k) EXPECT_LT(std::abs(slope[k] / (n - n0) - 1.0), 1e-3);
}
