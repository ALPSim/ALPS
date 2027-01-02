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

#include <algorithm>
#include <cmath>

using namespace opendf;

// U = 0: the vertex vanishes. With the local non-interacting Green's function as "impurity"
// solution, the dual self-energy is zero and the lattice Green's function is 1/(iw + mu - e_k).
TEST(noninteracting, exact_lattice_green_function)
{
    const double beta = 3.0, mu = 0.4;
    const int nf = 6, kpts = 6;
    for (std::string name : {"cubic1d", "square", "cubic3d", "cubic4d", "triangular", "square_nnn"}) {
        const bool has_tp = name == "triangular" || name == "square_nnn";
        const lattice lat = lattice::from_name(name, 1.0, has_tp ? 0.3 : 0.0);
        kmesh mesh(lat.dim(), kpts);
        df_input in = opendf_test::empty_input(beta, nf, 2);
        std::vector<double> eps(mesh.size());
        for (int q = 0; q < mesh.size(); ++q) {
            std::vector<double> k;
            for (int i : mesh.indices(q)) k.push_back(mesh.value(i));
            eps[q] = lat.dispersion(k);
        }
        for (int w = 0; w < in.fgrid.size; ++w) {
            std::complex<double> g = 0;
            for (double e : eps) g += 1.0 / (in.fgrid.value(w) + mu - e);
            in.gw[w] = g / double(mesh.size());
            in.delta[w] = in.fgrid.value(w) + mu - 1.0 / in.gw[w];
        }

        ladder_df df(in, lat, kpts);
        EXPECT_LT(df.status().dmft_mismatch, 1e-13);
        df_parameters p = opendf_test::quiet();
        p.nbosonic = 2;
        const gw_type delta_update = df.run(p);

        EXPECT_TRUE(df.status().converged);
        EXPECT_TRUE(df.status().ladder_valid());
        EXPECT_EQ(df.status().max_eigenvalue, 0.0);
        EXPECT_LT(df.sigma_d().abs().maxCoeff(), 1e-10);
        for (int w = 0; w < in.fgrid.size; ++w) {
            for (int q = 0; q < mesh.size(); ++q)
                EXPECT_LT(std::abs(df.glat()(q, w) - 1.0 / (in.fgrid.value(w) + mu - eps[q])), 1e-12) << name;
            EXPECT_LT(std::abs(delta_update[w] - in.delta[w]), 1e-12);
            EXPECT_LT(std::abs(df.sigma_dmft(mu)[w]), 1e-12);
        }
        EXPECT_LT(df.sigma_lat(mu).abs().maxCoeff(), 1e-10);

        // The bubble over all frequencies: 1/N sum_k [f(e_k) - f(e_k+q)] / (iW + e_k+q - e_k).
        const auto fermi = [&](double e) { return 1 / (std::exp(beta * (e - mu)) + 1); };
        const std::vector<Eigen::ArrayXcd> bubble = df.full_lattice_bubble();
        ASSERT_EQ(bubble.size(), 2u);
        double deviation = 0;
        for (int m = 0; m < 2; ++m)
            for (int q = 0; q < mesh.size(); q += 1 + mesh.size() / 50) {
                const std::complex<double> W(0, 2 * m * pi / beta);
                std::complex<double> exact = 0;
                for (int k = 0; k < mesh.size(); ++k) {
                    std::vector<int> kq = mesh.indices(k);
                    for (int d = 0; d < mesh.dim; ++d) kq[d] = (kq[d] + mesh.indices(q)[d]) % mesh.n;
                    const double e1 = eps[k], e2 = eps[mesh.flat(kq)];
                    if (m == 0 && std::abs(e1 - e2) < 1e-9)
                        exact += beta * fermi(e1) * (1 - fermi(e1));
                    else
                        exact += (fermi(e1) - fermi(e2)) / (W + e2 - e1);
                }
                deviation = std::max(deviation, std::abs(bubble[m][q] - exact / double(mesh.size())));
            }
        EXPECT_LT(deviation, 1e-9) << name;
    }
}
