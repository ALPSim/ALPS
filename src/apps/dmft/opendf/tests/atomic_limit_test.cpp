/*****************************************************************************
 *
 * ALPS DMFT Project: OpenDF
 *
 * Copyright (C) 2015-2017 by Andrey E. Antipov
 * Copyright (C) 2026 by the ALPS collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

#include "test_utils.hpp"

#include <opendf/atomic_limit.hpp>

#include <gtest/gtest.h>

using namespace opendf;

// Continuity with the original OpenDF: one dual fermion iteration on the square lattice from
// the Hubbard atom at U = 16, beta = 1, with the reference numbers of the original test
// (2015; the susceptibilities include the lattice bubble) and its tolerances.
// These numbers are not exact results; the exact checks are in noninteracting_test.cpp and
// weak_coupling_test.cpp.
TEST(atomic_limit, original_reference_values)
{
    const double U = 16, beta = 1;
    const int wmax = 16, kpts = 16;
    df_input in = atomic_limit_input(U, beta, wmax, 2);
    // The original test used a simplified vertex: only W = 0, and
    //   magnetic = beta U^2/4 L(w1) L(w2) (2 + delta_{w1 w2}),  density = -3 beta U^2/4 L(w1)^2 delta_{w1 w2},
    // with L(w) = 1 - U^2 / (4 w^2).
    const double mult = beta * U * U / 4.;
    auto lambda = [U](std::complex<double> w) { return 1. - U * U / 4. / w / w; };
    for (int ib = 0; ib < in.bgrid.size; ++ib) {
        const bool w0 = in.bgrid.n(ib) == 0;
        for (int i = 0; i < in.fgrid.size; ++i)
            for (int j = 0; j < in.fgrid.size; ++j) {
                const std::complex<double> ll = mult * lambda(in.fgrid.value(i)) * lambda(in.fgrid.value(j));
                in.magnetic_vertex[ib](i, j) = w0 ? ll * (2. + double(i == j)) : 0.0;
                in.density_vertex[ib](i, j) = w0 ? ll * (-3.0) * double(i == j) : 0.0;
            }
    }

    ladder_df df(in, lattice::from_name("square", 1.0), kpts);
    df_parameters p = opendf_test::quiet();
    p.df_sc_iter = 1;
    p.nbosonic = 1;
    df.run(p);
    EXPECT_TRUE(df.status().ladder_valid());

    const gw_type gloc = df.glat_loc();
    const std::vector<double> reference = {-4.175286161764e-02, -6.151136778808e-02, -5.052277618879e-02,
                                           -4.015155827793e-02, -3.274400701650e-02, -2.746448171460e-02,
                                           -2.358018909282e-02, -2.062600757087e-02};
    const int w0 = in.fgrid.index(0);
    for (size_t i = 0; i < reference.size(); ++i) {
        EXPECT_NEAR(gloc[w0 + i].imag(), reference[i], 1e-4);
        EXPECT_NEAR(gloc[w0 + i].real(), 0.0, 1e-4);
    }

    const Eigen::ArrayXcd susc = df.susceptibility(channel::magnetic, 0, true);
    const kmesh mesh = df.mesh();
    const int h = kpts / 2;
    EXPECT_NEAR(susc[mesh.flat({h, h})].real(), 3.468082768315e-01, 1e-3);
    EXPECT_NEAR(susc[mesh.flat({0, h})].real(), 2.503368337900e-01, 1e-3);
    EXPECT_NEAR(susc[mesh.flat({0, 0})].real(), 1.977592985438e-01, 1e-3);
    EXPECT_LT(susc.imag().abs().maxCoeff(), 1e-4);
    // the staggered susceptibility is the largest
    EXPECT_GT(susc[mesh.flat({h, h})].real(), susc[mesh.flat({0, h})].real());
}

// Crossing symmetry and SU(2) relate the density vertex at W = 0 to the frequency-diagonal
// vertices at all W:  F_d(nu, nu'; 0) = -1/2 [F_d + 3 F_m](nu, nu; nu' - nu).
// The analytic vertex of the Hubbard atom fulfils it exactly.
TEST(atomic_limit, crossing_symmetry)
{
    const int nf = 4;
    for (double U : {2.0, 9.0}) {
        const df_input in = atomic_limit_input(U, 1.3, nf, 2 * nf);
        const matrix_type& d0 = in.density_vertex[in.bgrid.index(0)];
        double scale = 0, err = 0;
        for (int i = 0; i < 2 * nf; ++i)
            for (int j = 0; j < 2 * nf; ++j) {
                const int ib = in.bgrid.index(in.fgrid.n(j) - in.fgrid.n(i));
                const std::complex<double> crossed =
                    -0.5 * (in.density_vertex[ib](i, i) + 3.0 * in.magnetic_vertex[ib](i, i));
                err = std::max(err, std::abs(d0(i, j) - crossed));
                scale = std::max(scale, std::abs(d0(i, j)));
            }
        EXPECT_LT(err, 1e-12 * scale);
    }
}
