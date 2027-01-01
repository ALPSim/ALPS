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
