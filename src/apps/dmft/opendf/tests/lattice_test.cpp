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

#include <opendf/grids.hpp>
#include <opendf/lattice.hpp>

#include <gtest/gtest.h>

#include <cmath>

using namespace opendf;

namespace {
std::vector<lattice> all_lattices()
{
    return {lattice::from_name("cubic1d", 1.0),          lattice::from_name("cubic2d", 0.7),
            lattice::from_name("cubic3d", 1.0),          lattice::from_name("cubic4d", 1.3),
            lattice::from_name("triangular", 1.0, 0.5),  lattice::from_name("square_nnn", 1.0, -0.3)};
}

std::vector<double> point(kmesh const& mesh, int flat)
{
    std::vector<double> k;
    for (int i : mesh.indices(flat)) k.push_back(mesh.value(i));
    return k;
}
} // namespace

// The mesh average of e(k)^2 is exact for these dispersions.
TEST(lattice, dispersion_square_average)
{
    for (lattice const& lat : all_lattices()) {
        kmesh mesh(lat.dim(), 6);
        double sum = 0;
        for (int q = 0; q < mesh.size(); ++q) sum += std::pow(lat.dispersion(point(mesh, q)), 2);
        EXPECT_NEAR(sum / mesh.size(), lat.dispersion_square_average(), 1e-12);
    }
}

TEST(lattice, known_values)
{
    const std::vector<double> pipi{pi, pi}, zero{0, 0}, pi0{pi, 0};
    EXPECT_NEAR(lattice::from_name("square", 1.0).dispersion(pipi), 4.0, 1e-14);
    EXPECT_NEAR(lattice::from_name("square", 1.0).dispersion(zero), -4.0, 1e-14);
    EXPECT_NEAR(lattice::from_name("square_nnn", 1.0, 0.25).dispersion(pi0), 1.0, 1e-14);
    EXPECT_NEAR(lattice::from_name("triangular", 1.0, 1.0).dispersion(zero), -6.0, 1e-14);
    EXPECT_THROW(lattice::from_name("kagome", 1.0), std::invalid_argument);
}

// Every mesh point is in exactly one class, and a symmetry leaves e(k + q) summed with any
// symmetric weight unchanged: here checked through e(q) and through sum_k e(k) e(k + q).
TEST(lattice, symmetry_classes)
{
    for (int n : {5, 8}) {
        for (lattice const& lat : all_lattices()) {
            if (lat.dim() > 3) continue;
            kmesh mesh(lat.dim(), n);
            std::vector<int> seen(mesh.size(), 0);
            for (auto const& members : symmetry_classes(lat, mesh)) {
                auto correlation = [&](int q) {
                    const std::vector<int> qi = mesh.indices(q);
                    double c = 0;
                    for (int k = 0; k < mesh.size(); ++k) {
                        std::vector<int> kq = mesh.indices(k);
                        for (int d = 0; d < mesh.dim; ++d) kq[d] = (kq[d] + qi[d]) % n;
                        c += lat.dispersion(point(mesh, k)) * lat.dispersion(point(mesh, mesh.flat(kq)));
                    }
                    return c;
                };
                const double e0 = lat.dispersion(point(mesh, members.front()));
                const double c0 = correlation(members.front());
                for (int q : members) {
                    seen[q]++;
                    EXPECT_NEAR(lat.dispersion(point(mesh, q)), e0, 1e-12);
                    EXPECT_NEAR(correlation(q), c0, 1e-9);
                }
            }
            for (int s : seen) EXPECT_EQ(s, 1);
        }
    }
}

TEST(kmesh, indexing)
{
    kmesh mesh(3, 4);
    EXPECT_EQ(mesh.size(), 64);
    for (int q = 0; q < mesh.size(); ++q) EXPECT_EQ(mesh.flat(mesh.indices(q)), q);
    EXPECT_EQ(mesh.nearest(pi), 2);
    EXPECT_EQ(mesh.nearest(-pi / 2), 3);
    EXPECT_EQ(mesh.nearest(2 * pi), 0);
}
