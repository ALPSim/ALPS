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

// The two-particle Green's function of the Hubbard atom by exact diagonalization, in the
// convention of the ctaux measurement, must give the analytic vertex of the atom.
#include <gtest/gtest.h>

#include <opendf/atomic_limit.hpp>
#include <opendf/ctaux_input.hpp>

#include "exact_two_particle.hpp" // of the ctaux tests

using namespace opendf;

TEST(ctaux_input, hubbard_atom)
{
    const double U = 3.0, beta = 1.7;
    const int nf = 4, nb = 2;

    // H = U (n_up - 1/2)(n_down - 1/2) on the four Fock states; mode 0 is up, mode 1 down.
    const std::vector<Eigen::MatrixXcd> c = exact_two_particle::annihilators(2);
    const Eigen::MatrixXcd one = Eigen::MatrixXcd::Identity(4, 4);
    const Eigen::MatrixXcd H = U * (c[0].adjoint() * c[0] - 0.5 * one) * (c[1].adjoint() * c[1] - 0.5 * one);
    const exact_two_particle::exact_system atom(H, {0, 1, 2, 3}, c, beta);

    ctaux_data d;
    d.beta = beta;
    d.nfermionic = nf;
    d.nbosonic = nb;
    d.g.resize(nf + nb);
    d.g0.resize(nf + nb);
    for (int n = 0; n < nf + nb; ++n) {
        d.g[n] = atom.G(0, n);
        d.g0[n] = 1.0 / std::complex<double>(0.0, pi * (2 * n + 1) / beta); // no bath
    }
    // G4 = (1/beta) X of <c_up(w) c^+_up(w+W) c_s(w'+W) c^+_s(w')>
    for (int spin = 1; spin >= 0; --spin) {
        std::vector<matrix_type>& g4 = spin == 1 ? d.g4_ud : d.g4_uu;
        for (int m = -nb; m <= nb; ++m) {
            std::vector<std::array<int, 4>> frequencies;
            for (int n1 = -nf; n1 < nf; ++n1)
                for (int n2 = -nf; n2 < nf; ++n2)
                    frequencies.push_back({2 * n1 + 1, -(2 * n1 + 1 + 2 * m), 2 * n2 + 1 + 2 * m, -(2 * n2 + 1)});
            const std::vector<std::complex<double>> X = atom.X({0, 0, spin, spin}, {false, true, false, true}, frequencies);
            matrix_type block(2 * nf, 2 * nf);
            for (int i = 0; i < 2 * nf; ++i)
                for (int j = 0; j < 2 * nf; ++j) block(i, j) = X[i * 2 * nf + j] / beta;
            g4.push_back(block);
        }
    }

    const df_input in = input_from_ctaux(d);
    const df_input exact = atomic_limit_input(U, beta, nf, nb + 1);
    ASSERT_EQ(in.bgrid.size, exact.bgrid.size);
    for (int i = 0; i < 2 * nf; ++i) {
        EXPECT_LT(std::abs(in.gw[i] - exact.gw[i]), 1e-12);
        EXPECT_LT(std::abs(in.delta[i]), 1e-12); // the atom has no bath
    }
    for (int im = 0; im < in.bgrid.size; ++im) {
        EXPECT_LT((in.density_vertex[im] - exact.density_vertex[im]).norm(), 1e-8 * exact.density_vertex[im].norm())
            << "W index " << im;
        EXPECT_LT((in.magnetic_vertex[im] - exact.magnetic_vertex[im]).norm(),
                  1e-8 * exact.magnetic_vertex[im].norm())
            << "W index " << im;
    }
}
