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

// What opendf saves for an interacting input, against the definitions: explicit sums over k and
// frequencies, without Fourier transforms, symmetry classes or the program's ladder.
#include <gtest/gtest.h>

#include <Eigen/LU>

#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/vector.hpp>

#include <opendf/atomic_limit.hpp>
#include <opendf/io.hpp>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <sstream>
#include <string>
#include <vector>

#include "test_utils.hpp"

using namespace opendf;

namespace {

// The Hubbard atom with the hybridization function of a lattice, on a lattice without particle-hole
// symmetry. The dual self-energy is a third of g here, so that no correction is small.
const double U = 3.0, beta = 1.5, t = 0.6, tp = 0.35, mu = 0.4;
const int nf = 6, nb = 3, nw = 2 * nf, kpts = 5;

class saved_results : public ::testing::Test {
protected:
    saved_results() : in(atomic_limit_input(U, beta, nf, nb, 2, t)), mesh(2, kpts), nk(mesh.size())
    {
        const lattice lat = lattice::from_name("triangular", t, tp);
        for (int k = 0; k < nk; ++k)
            e.push_back(lat.dispersion({mesh.value(mesh.indices(k)[0]), mesh.value(mesh.indices(k)[1])}));
        const std::string input = opendf_test::temp_file("saved_input.h5");
        {
            alps::hdf5::archive ar(input, "w");
            io::write_input(ar, "atomic", in);
        }
        const std::string command = std::string(OPENDF_EXECUTABLE) +
                                    " --lattice=triangular --t=0.6 --tp=0.35 --mu=0.4 --kpts=5 --nbosonic=3"
                                    " --df_sc_cutoff=1e-12 --inp_section=atomic --input=" + input;
        output = opendf_test::temp_file("saved_output.h5");
        with_bubble = opendf_test::temp_file("saved_bubble.h5");
        EXPECT_EQ(std::system((command + " --fluct_diag=1 --output=" + output + " > /dev/null 2>&1").c_str()), 0);
        EXPECT_EQ(std::system((command + " --add_lattice_bubble=1 --output=" + with_bubble + " > /dev/null 2>&1").c_str()), 0);
    }

    gk_type read_gk(std::string const& name) const
    {
        alps::hdf5::archive ar(output, "r");
        return io::read_gk(ar, "/df/" + name, in.fgrid, mesh);
    }

    std::vector<std::complex<double>> read(std::string const& file, std::string const& name) const
    {
        alps::hdf5::archive ar(file, "r");
        const std::string path = "/df/" + name + "/data";
        const std::vector<std::size_t> shape = ar.extent(path);
        std::size_t size = 1;
        for (std::size_t n : shape) size *= n;
        std::vector<std::complex<double>> v(size / 2);
        ar.read(path, reinterpret_cast<double*>(v.data()), shape);
        return v;
    }

    int plus(int k, int q) const
    {
        std::vector<int> i = mesh.indices(k);
        for (int d = 0; d < 2; ++d) i[d] = (i[d] + mesh.indices(q)[d]) % mesh.n;
        return mesh.flat(i);
    }

    /// -T/N sum_k G(k, w) G(k + q, w + m)
    std::complex<double> bubble(gk_type const& g, int q, int w, int m) const
    {
        std::complex<double> sum = 0;
        if (w + m >= 0 && w + m < nw)
            for (int k = 0; k < nk; ++k) sum -= g(k, w) * g(plus(k, q), w + m);
        return sum / (beta * nk);
    }

    const df_input in;
    const kmesh mesh;
    const int nk;
    std::vector<double> e;
    std::string output, with_bubble;
};

} // namespace

// Spin: 1/2 of the magnetic channel, charge: that of the density channel. The vertex part is b^T F b with
// F = (1 - V chi)^-1 V, chi the bubble of two dual lines, and b that of a dual line and a dual line times
// G_dmft / G_dual0 = 1 / (g (e - Delta)). The bubble of the lattice Green's function is added to it.
TEST_F(saved_results, susceptibilities)
{
    const gk_type gd = read_gk("gd"), glat = read_gk("glat");
    gk_type gdl(nk, nw);
    for (int k = 0; k < nk; ++k)
        for (int w = 0; w < nw; ++w) gdl(k, w) = gd(k, w) / (in.gw[w] * (e[k] - in.delta[w]));

    // The lattice Green's function at all frequencies. Beyond the grid it is that of DMFT, here with the exact
    // g and Delta = 4 t^2 g of the atom; the program extrapolates them.
    const int far = 400;
    gk_type g_all(nk, 2 * far), g_free(nk, 2 * far); // n = -far ... far - 1
    for (int i = 0; i < 2 * far; ++i) {
        const int n = i - far;
        const std::complex<double> iw(0, (2 * n + 1) * pi / beta), g = 1.0 / (iw - U * U / 4 / iw);
        for (int k = 0; k < nk; ++k) {
            g_all(k, i) = in.fgrid.contains(n) ? glat(k, in.fgrid.index(n)) : 1.0 / (1.0 / g + 4 * t * t * g - e[k]);
            g_free(k, i) = 1.0 / (iw - e[k]);
        }
    }
    const auto fermi = [](double x) { return 1 / (std::exp(beta * x) + 1); };

    double largest[2] = {0, 0}, vertex_error = 0, grid_error = 0, full_error = 0;
    for (int m = -nb + 1; m < nb; ++m) {
        const std::string name = "_W" + std::to_string(in.bgrid.value(in.bgrid.index(m)).imag()) + "_k";
        for (int c = 0; c < 2; ++c) {
            const std::string susc = c == 0 ? "spin_susc" : "charge_susc";
            const matrix_type& V = (c == 0 ? in.magnetic_vertex : in.density_vertex)[in.bgrid.index(m)];
            const double norm = c == 0 ? 0.5 : 1.0;
            const auto saved = read(output, susc + name), saved_full = read(output, susc + "_full" + name),
                       saved_grid = read(with_bubble, susc + name);
            for (int q = 0; q < nk; ++q) {
                Eigen::VectorXcd chi(nw), b(nw);
                std::complex<double> grid = 0;
                for (int w = 0; w < nw; ++w) {
                    chi[w] = bubble(gd, q, w, m);
                    b[w] = bubble(gdl, q, w, m);
                    grid += bubble(glat, q, w, m);
                }
                const matrix_type kernel = matrix_type::Identity(nw, nw) - V * chi.asDiagonal();
                const Eigen::VectorXcd Fb = kernel.fullPivLu().solve(V * b);
                const std::complex<double> vertex = norm * (b.transpose() * Fb)(0, 0);
                // The sum for free electrons is known; the difference to it converges quickly.
                std::complex<double> full = 0;
                const std::complex<double> W(0, 2 * m * pi / beta);
                for (int k = 0; k < nk; ++k) {
                    const int kq = plus(k, q);
                    full += m == 0 && std::abs(e[k] - e[kq]) < 1e-9 ? beta * fermi(e[k]) * (1 - fermi(e[k]))
                                                                    : (fermi(e[k]) - fermi(e[kq])) / (W + e[kq] - e[k]);
                    for (int i = std::max(0, -m); i < 2 * far - std::max(0, m); ++i)
                        full -= (g_all(k, i) * g_all(kq, i + m) - g_free(k, i) * g_free(kq, i + m)) / beta;
                }
                full /= nk;
                largest[m == 0 ? 0 : 1] = std::max(largest[m == 0 ? 0 : 1], std::abs(vertex));
                vertex_error = std::max(vertex_error, std::abs(saved[q] - vertex));
                grid_error = std::max(grid_error, std::abs(saved_grid[q] - vertex - norm * grid));
                full_error = std::max(full_error, std::abs(saved_full[q] - vertex - norm * full));
            }
        }
    }
    EXPECT_GT(largest[0], 1e-2); // not small, at W = 0 and elsewhere
    EXPECT_GT(largest[1], 1e-3);
    EXPECT_LT(vertex_error, 1e-9);
    EXPECT_LT(grid_error, 1e-9);
    EXPECT_LT(full_error, 1e-6);
}

// The self-energy that is saved is that of the Green's function that is saved, G = 1 / (iw + mu - e - Sigma),
// and the hybridization function for the next DMFT step and the diagnostics follow from their definitions.
TEST_F(saved_results, self_energy)
{
    const gk_type gd = read_gk("gd"), glat = read_gk("glat"), sigma = read_gk("sigma_lat");
    const auto delta = read(output, "delta_update");
    double identity = 0, delta_error = 0, change = 0, correction = 0;
    gk_type dmft(nk, nw);
    for (int w = 0; w < nw; ++w) {
        const std::complex<double> iw = in.fgrid.value(w);
        std::complex<double> gd_loc = 0, g_loc = 0;
        for (int k = 0; k < nk; ++k) {
            identity = std::max(identity, std::abs(glat(k, w) * (iw + mu - e[k] - sigma(k, w)) - 1.0));
            dmft(k, w) = iw + mu - in.delta[w] - 1.0 / in.gw[w];
            correction = std::max(correction, std::abs(sigma(k, w) - dmft(k, w)));
            gd_loc += gd(k, w);
            g_loc += glat(k, w);
        }
        // Delta + G_dual,loc / (g G_loc)
        const std::complex<double> step = gd_loc / (in.gw[w] * g_loc);
        change = std::max(change, std::abs(step));
        delta_error = std::max(delta_error, std::abs(delta[w] - in.delta[w] - step));
    }
    EXPECT_GT(correction, 0.1);
    EXPECT_GT(change, 1e-3);
    EXPECT_LT(identity, 1e-11);
    EXPECT_LT(delta_error, 1e-12);

    // The contributions of all (W, q) to Sigma at a point k add up to Sigma - Sigma_dmft there.
    int points = 0;
    alps::hdf5::archive ar(output, "r");
    for (int k = 0; k < nk; ++k) {
        std::ostringstream name;
        name << "fluct_diag/sigma_lat_" << mesh.value(mesh.indices(k)[0]) << "_" << mesh.value(mesh.indices(k)[1]);
        if (!ar.is_group("/df/" + name.str())) continue;
        ++points;
        const auto parts = read(output, name.str()); // (W, w, q)
        ASSERT_EQ(parts.size(), std::size_t(in.bgrid.size * nw * nk));
        for (int w = 0; w < nw; ++w) {
            std::complex<double> sum = 0;
            for (int ib = 0; ib < in.bgrid.size; ++ib)
                for (int q = 0; q < nk; ++q) sum += parts[(ib * nw + w) * nk + q];
            EXPECT_LT(std::abs(sum - (sigma(k, w) - dmft(k, w))), 1e-9);
        }
    }
    EXPECT_EQ(points, 2);
}
