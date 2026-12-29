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

// Reading the results of dca and ctaux. The data are the exact Green's functions of the Hubbard
// atom from exact diagonalization, in the convention of the ctaux measurement.
#include <gtest/gtest.h>

#include <alps/gf/gf.hpp>
#include <alps/gf/tail.hpp>
#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/vector.hpp>

#include <opendf/atomic_limit.hpp>
#include <opendf/ctaux_input.hpp>

#include "exact_two_particle.hpp" // of the ctaux tests
#include "test_utils.hpp"

#include <cstdint>
#include <cstdlib>
#include <functional>
#include <limits>
#include <stdexcept>

using namespace opendf;

namespace {

const double U = 3.0, beta = 1.7;
const int nf = 4, nb = 2;

ctaux_data hubbard_atom()
{
    // H = U (n_up - 1/2)(n_down - 1/2) on the four Fock states; mode 0 is up, mode 1 down.
    const std::vector<Eigen::MatrixXcd> c = exact_two_particle::annihilators(2);
    const Eigen::MatrixXcd one = Eigen::MatrixXcd::Identity(4, 4);
    const Eigen::MatrixXcd H = U * (c[0].adjoint() * c[0] - 0.5 * one) * (c[1].adjoint() * c[1] - 0.5 * one);
    const exact_two_particle::exact_system atom(H, {0, 1, 2, 3}, c, beta);

    ctaux_data d;
    d.beta = beta;
    d.nfermionic = nf;
    d.nbosonic = nb;
    d.u = U;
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
    return d;
}

} // namespace

// The exact two-particle Green's function must give the analytic vertex.
TEST(ctaux_input, hubbard_atom)
{
    const df_input in = input_from_ctaux(hubbard_atom());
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

namespace {

/// The one-particle part of d as if it came from a run of its own.
ctaux_one_particle same_run(ctaux_data const& d)
{
    ctaux_one_particle r;
    r.beta = d.beta;
    r.g = d.g;
    r.g0 = d.g0;
    r.sigma = 1.0 / r.g0 - 1.0 / r.g;
    r.g0_tail2 = d.g0_tail2;
    r.g0_tail3 = d.g0_tail3;
    r.u = d.u;
    return r;
}

bool same_impurity(df_input const& a, df_input const& b) { return (a.gw == b.gw).all() && (a.delta == b.delta).all(); }
bool same_vertex(df_input const& a, df_input const& b)
{
    return a.density_vertex == b.density_vertex && a.magnetic_vertex == b.magnetic_vertex;
}

} // namespace

// Which run supplies what, with exact comparisons: the vertex may only see the two-particle run,
// g and Delta only the one-particle run.
TEST(ctaux_input, staged_sources)
{
    const ctaux_data d = hubbard_atom();
    const ctaux_one_particle ref = same_run(d);
    const double tol = 1e-2;
    const df_input direct = input_from_ctaux(d), staged = input_from_ctaux(d, ref, tol);
    EXPECT_TRUE(same_impurity(staged, direct));
    EXPECT_TRUE(same_vertex(staged, direct));

    // another g, or another g0, in the one-particle run
    ctaux_one_particle other = ref;
    other.g *= 1.03;
    other.g0 *= 1.005;
    other.sigma = 1.0 / other.g0 - 1.0 / other.g;
    const df_input new_reference = input_from_ctaux(d, other, tol);
    EXPECT_TRUE(same_vertex(new_reference, direct));
    for (int n = 0; n < nf; ++n) {
        EXPECT_EQ(new_reference.gw[nf + n], other.g[n]);
        const std::complex<double> sigma =
            new_reference.fgrid.value(nf + n) - new_reference.delta[nf + n] - 1.0 / new_reference.gw[nf + n];
        EXPECT_LT(std::abs(sigma - other.sigma[n]), 1e-12);
    }

    // another g in the two-particle run: disconnected part and legs
    ctaux_data noisy = d;
    noisy.g *= 1.03;
    const df_input new_vertex = input_from_ctaux(noisy, ref, tol);
    EXPECT_TRUE(same_impurity(new_vertex, direct));
    EXPECT_TRUE(same_vertex(new_vertex, input_from_ctaux(noisy)));
    EXPECT_FALSE(same_vertex(new_vertex, direct));

    // the bath of the two-particle run is only compared
    ctaux_data bath = d;
    bath.g0 *= 1.005;
    const df_input new_bath = input_from_ctaux(bath, ref, tol);
    EXPECT_TRUE(same_impurity(new_bath, direct));
    EXPECT_TRUE(same_vertex(new_bath, direct));
}

TEST(ctaux_input, staged_incompatible_runs)
{
    const ctaux_data d = hubbard_atom();
    const std::vector<std::function<void(ctaux_one_particle&)>> changes = {
        [](ctaux_one_particle& r) { r.beta *= 1.01; },
        [](ctaux_one_particle& r) { r.u *= 1.1; },
        [](ctaux_one_particle& r) { r.g0_tail2 = -0.1, r.g0_tail3 = 0.01; }, // mu
        [](ctaux_one_particle& r) { r.g0_tail3 = 4.0; },                     // hopping
        [](ctaux_one_particle& r) { r.g0 *= 1.02, r.sigma = 1.0 / r.g0 - 1.0 / r.g; },
        [](ctaux_one_particle& r) { r.sigma *= 1.001; },                     // Dyson equation
        [](ctaux_one_particle& r) { r.g[0] = std::numeric_limits<double>::quiet_NaN(); },
        [](ctaux_one_particle& r) { r.g0.conservativeResize(nf); },
    };
    for (std::size_t i = 0; i < changes.size(); ++i) {
        ctaux_one_particle r = same_run(d);
        changes[i](r);
        EXPECT_THROW(input_from_ctaux(d, r, 1e-2), std::invalid_argument) << "change " << i;
    }
}

namespace {

/// The datasets of a sim.h5 that opendf reads.
void write_sim(std::string const& file, ctaux_data const& d)
{
    alps::hdf5::archive ar(file, "w");
    ar["/parameters/BETA"] << d.beta;
    ar["/parameters/U"] << d.u;
    ar["/parameters/ctaux.NOMEGA4"] << d.nfermionic;
    ar["/parameters/ctaux.NOMEGA4_BOSE"] << d.nbosonic;
    ar["/parameters/dca.SITES"] << 1;
    for (const char* flag : {"dca.AFM_SELFCONSISTENCY", "dca.CO_SELFCONSISTENCY", "sc.NAMBU"})
        ar[std::string("/parameters/") + flag] << false;
    const std::string results = "/simulation/results/";
    ar[results + "Sign/count"] << std::uint64_t(10);
    ar[results + "Sign/mean/value"] << 1.0;
    auto write = [&](std::string const& name, std::string const& tail, std::vector<std::complex<double>> const& x) {
        std::vector<double> re, im;
        for (auto const& v : x) re.push_back(v.real()), im.push_back(v.imag());
        ar[results + name + "re" + tail + "/mean/value"] << re;
        ar[results + name + "im" + tail + "/mean/value"] << im;
    };
    for (const char* spin : {"up", "down"})
        write(std::string("G_omega_") + spin + "_", "0", {d.g.data(), d.g.data() + d.g.size()});
    for (const char* s : {"ud", "uu"}) {
        std::vector<std::complex<double>> x;
        for (auto const& block : std::string(s) == "ud" ? d.g4_ud : d.g4_uu)
            for (int i = 0; i < block.rows(); ++i)
                for (int j = 0; j < block.cols(); ++j) x.push_back(block(i, j));
        write(std::string("G4_Q_K_Kprime_nu_omega_omegaprime_ph_") + s + "_", "_0_0_0_times_sign", x);
    }
}

/// A Greens_<iteration>.h5 as dca writes it.
void write_greens(std::string const& file, ctaux_one_particle const& r)
{
    namespace gf = alps::gf;
    alps::hdf5::archive ar(file, "w");
    auto write = [&](std::string const& name, gw_type const& f, int first_order, std::vector<double> const& tails) {
        gf::omega_k_sigma_gf_with_tail x(gf::omega_k_sigma_gf(gf::matsubara_positive_mesh(r.beta, f.size()),
                                                              gf::momentum_index_mesh(1, 2), gf::index_mesh(2)));
        for (int s = 0; s < 2; ++s)
            for (int n = 0; n < f.size(); ++n) x(gf::matsubara_index(n), gf::momentum_index(0), gf::index(s)) = f[n];
        for (std::size_t i = 0; i < tails.size(); ++i) {
            gf::k_sigma_gf c(x.mesh2(), x.mesh3());
            for (int s = 0; s < 2; ++s) c(gf::momentum_index(0), gf::index(s)) = tails[i];
            x.set_tail(first_order + int(i), c);
        }
        x.save(ar, name);
    };
    const double n = 0.3, u = r.u; // the density enters only through the tail of Sigma
    write("/G0_komega", r.g0, 1, {1.0, r.g0_tail2, r.g0_tail3});
    write("/G_komega", r.g, 1, {1.0, 0.0, 0.0});
    write("/Sigma_komega", r.sigma, 0, {u * (n - 0.5), u * u * n * (1 - n)});
}

int run_opendf(std::string const& options)
{
    const std::string command = std::string(OPENDF_EXECUTABLE) + " --lattice=square --t=0.1 --kpts=4 --input_format=ctaux ";
    return std::system((command + options + " > /dev/null 2>&1").c_str());
}

gw_type read_column(std::string const& file, std::string const& name)
{
    std::vector<std::complex<double>> v;
    alps::hdf5::archive ar(file, "r");
    ar[name + "/data"] >> v;
    return Eigen::Map<gw_type>(v.data(), v.size());
}

} // namespace

// From the files of separate runs through the program, at mu != 0: the DMFT self-energy it
// reports is Sigma of the file that supplies the one-particle functions.
TEST(ctaux_input, staged_files)
{
    using opendf_test::temp_file;
    const double mu = 0.2;
    ctaux_data d = hubbard_atom();
    d.g0 = 1.0 / (1.0 / d.g0 + mu);
    d.g0_tail2 = -mu;
    d.g0_tail3 = mu * mu;
    ctaux_one_particle own = same_run(d), other = own;
    other.g *= 1.03;
    other.g0 *= 1.005;
    other.sigma = 1.0 / other.g0 - 1.0 / other.g;

    const std::string sim = temp_file("sim.h5"), greens = temp_file("greens.h5"), one = temp_file("one.h5"),
                      out = temp_file("out.h5");
    write_sim(sim, d);
    write_greens(greens, own);
    write_greens(one, other);
    const std::string direct = "--input=" + sim + " --ctaux_greens=" + greens + " --output=" + out;

    ASSERT_EQ(run_opendf(direct), 0);
    EXPECT_LT((read_column(out, "/df/sigma_dmft").tail(nf) - own.sigma.head(nf)).abs().maxCoeff(), 1e-12);
    ASSERT_EQ(run_opendf(direct + " --ctaux_one_particle=" + one), 0);
    EXPECT_LT((read_column(out, "/df/sigma_dmft").tail(nf) - other.sigma.head(nf)).abs().maxCoeff(), 1e-12);
    {
        alps::hdf5::archive ar(out, "r");
        std::string impurity, vertex;
        ar["/df/input_sources/impurity_g"] >> impurity;
        ar["/df/input_sources/vertex"] >> vertex;
        EXPECT_EQ(impurity, one);
        EXPECT_EQ(vertex, sim);
    }
    // refused: baths further apart than asked for, another U, a file that is not from dca
    EXPECT_NE(run_opendf(direct + " --ctaux_bath_tolerance=1e-3 --ctaux_one_particle=" + one), 0);
    other.u = 2 * U;
    write_greens(greens + ".u", other);
    EXPECT_NE(run_opendf(direct + " --ctaux_one_particle=" + greens + ".u"), 0);
    EXPECT_NE(run_opendf(direct + " --ctaux_one_particle=" + sim), 0);
    for (std::string const& f : {sim, greens, greens + ".u", one, out}) std::filesystem::remove(f);
}
