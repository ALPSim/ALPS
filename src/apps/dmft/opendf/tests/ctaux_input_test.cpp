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
#include <alps/params.hpp>

#include <opendf/atomic_limit.hpp>
#include <opendf/ctaux_input.hpp>
#include <opendf/io.hpp>

#include "exact_two_particle.hpp" // of the ctaux tests
#include "test_utils.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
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

/// g0 at the frequencies of d for the hybridization function Delta = strength/(i w).
gw_type bath(ctaux_data const& d, double strength)
{
    gw_type g0(d.g0.size());
    for (int n = 0; n < g0.size(); ++n) {
        const std::complex<double> iw(0.0, pi * (2 * n + 1) / d.beta);
        g0[n] = 1.0 / (iw - d.g0_tail2 - strength / iw);
    }
    return g0;
}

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
    r.u2 = d.u * d.u;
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
    ctaux_data d = hubbard_atom();
    d.g0 = bath(d, 1.0);
    d.g0_tail3 = 1.0;
    const ctaux_one_particle ref = same_run(d);
    const double tol = 1e-2;
    const df_input direct = input_from_ctaux(d), staged = input_from_ctaux(d, ref, tol);
    EXPECT_TRUE(same_impurity(staged, direct));
    EXPECT_TRUE(same_vertex(staged, direct));

    // another g, or another g0, in the one-particle run
    ctaux_one_particle other = ref;
    other.g *= 1.03;
    other.g0 = bath(d, 1.005);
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
    ctaux_data shifted = d;
    shifted.g0 = bath(d, 1.005);
    const df_input new_bath = input_from_ctaux(shifted, ref, tol);
    EXPECT_TRUE(same_impurity(new_bath, direct));
    EXPECT_TRUE(same_vertex(new_bath, direct));
}

TEST(ctaux_input, staged_incompatible_runs)
{
    ctaux_data d = hubbard_atom();
    d.g0 = bath(d, 1.0);
    d.g0_tail3 = 1.0;
    const std::vector<std::function<void(ctaux_one_particle&)>> changes = {
        [](ctaux_one_particle& r) { r.beta *= 1.01; },
        [](ctaux_one_particle& r) { r.u2 *= 1.02; },
        [](ctaux_one_particle& r) { r.g0_tail2 = -0.1, r.g0_tail3 = 1.01; }, // mu
        [](ctaux_one_particle& r) { r.g0_tail3 = 4.0; },                     // hopping
        [&](ctaux_one_particle& r) { r.g0 = bath(d, 1.02), r.sigma = 1.0 / r.g0 - 1.0 / r.g; },
        [](ctaux_one_particle& r) { r.spin_symmetric = false; },
        [](ctaux_one_particle& r) { r.g0.conservativeResize(nf); },
    };
    for (std::size_t i = 0; i < changes.size(); ++i) {
        ctaux_one_particle r = same_run(d);
        changes[i](r);
        EXPECT_THROW(input_from_ctaux(d, r, 1e-2), std::invalid_argument) << "change " << i;
    }
}

// An insulator: Sigma is 200 times Delta. A bath that is wrong by half of Delta, or by a factor of 3,
// changes 1/g0 by at most 1 % of Sigma, but it is another bath. Sigma is the same and g follows
// from it, so that nothing else differs.
TEST(ctaux_input, staged_bath_of_an_insulator)
{
    const double strength = 0.01;
    ctaux_data d = hubbard_atom();
    const gw_type sigma = 1.0 / d.g0 - 1.0 / d.g;
    const auto set_bath = [&](auto& run, double s) {
        run.g0 = bath(d, s);
        run.g0_tail3 = strength;
        run.g = 1.0 / (1.0 / run.g0 - sigma);
    };
    set_bath(d, strength);
    for (double factor : {0.5, 1.5, 3.0}) {
        ctaux_one_particle wrong = same_run(d);
        set_bath(wrong, factor * strength);
        ASSERT_LT((1.0 / wrong.g0 - 1.0 / d.g0).abs().maxCoeff(), 1e-2 * sigma.abs().maxCoeff());
        EXPECT_NEAR(bath_difference(d, wrong), std::abs(factor - 1.0) / std::min(factor, 1.0), 1e-9);
        EXPECT_THROW(input_from_ctaux(d, wrong, 1e-2), std::invalid_argument) << factor;
    }
    ctaux_one_particle matching = same_run(d);
    matching.g *= 1.01; // the noise of another run
    matching.sigma = 1.0 / matching.g0 - 1.0 / matching.g;
    EXPECT_EQ(bath_difference(d, matching), 0.0);
    EXPECT_NO_THROW(input_from_ctaux(d, matching, 0.0));

    // no bath at all, or no interaction: equal baths are fine, any other is not
    const ctaux_data atom = hubbard_atom();
    EXPECT_NO_THROW(input_from_ctaux(atom, same_run(atom), 0.0));
    ctaux_one_particle other = same_run(atom);
    other.g0 = bath(atom, 1e-6);
    EXPECT_TRUE(std::isinf(bath_difference(atom, other)));
    ctaux_one_particle free = same_run(d);
    free.sigma.setZero();
    EXPECT_EQ(bath_difference(d, free), 0.0);
    free.g0 = bath(d, 1.001 * strength);
    EXPECT_TRUE(std::isinf(bath_difference(d, free)));
}

namespace {

/// The datasets of a sim.h5 that opendf reads. ctaux saves all means multiplied by the average sign.
void write_sim(std::string const& file, ctaux_data const& d, int seed = 1, std::uint64_t count = 10, double V = 0,
               double sign = 1)
{
    alps::hdf5::archive ar(file, "w");
    ar["/parameters/BETA"] << d.beta;
    ar["/parameters/U"] << d.u;
    ar["/parameters/V"] << V;
    ar["/parameters/MU"] << d.mu_parameter;
    ar["/parameters/t"] << d.t;
    ar["/parameters/tprime"] << d.tprime;
    ar["/parameters/SEED"] << seed;
    ar["/parameters/ctaux.NOMEGA4"] << d.nfermionic;
    ar["/parameters/ctaux.NOMEGA4_BOSE"] << d.nbosonic;
    ar["/parameters/dca.SITES"] << 1;
    for (const char* flag : {"dca.AFM_SELFCONSISTENCY", "dca.CO_SELFCONSISTENCY", "sc.NAMBU"})
        ar[std::string("/parameters/") + flag] << false;
    const std::string results = "/simulation/results/";
    ar[results + "Sign/count"] << count;
    ar[results + "Sign/mean/value"] << sign;
    auto write = [&](std::string const& name, std::string const& tail, std::vector<std::complex<double>> const& x) {
        std::vector<double> re, im;
        for (auto const& v : x) re.push_back(sign * v.real()), im.push_back(sign * v.imag());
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
    const double n = 0.3, u = std::sqrt(r.u2); // the density enters only through the tail of Sigma
    write("/G0_komega", r.g0, 1, {1.0, r.g0_tail2, r.g0_tail3});
    write("/G_komega", r.g, 1, {1.0, 0.0, 0.0});
    write("/Sigma_komega", r.sigma, 0, {u * (n - 0.5), u * u * n * (1 - n)});
}

int run_opendf(std::string const& options)
{
    const std::string command = std::string(OPENDF_EXECUTABLE) + " --lattice=square --kpts=4 --input_format=ctaux ";
    const std::string hopping = options.find("--t=") == std::string::npos ? " --t=0.1" : "";
    return std::system((command + options + hopping + " > /dev/null 2>&1").c_str());
}

gw_type read_column(std::string const& file, std::string const& name)
{
    std::vector<std::complex<double>> v;
    alps::hdf5::archive ar(file, "r");
    ar[name + "/data"] >> v;
    return Eigen::Map<gw_type>(v.data(), v.size());
}

} // namespace

namespace {

/// Data as from a run for the square lattice with t = 0.1, at the chemical potential mu.
ctaux_data lattice_run(double mu)
{
    ctaux_data d = hubbard_atom();
    d.t = 0.1;
    d.g0_tail2 = -mu;
    d.g0 = bath(d, 4 * d.t * d.t);
    d.g0_tail3 = mu * mu + 4 * d.t * d.t;
    return d;
}

/// Removes its files at the end.
struct temp_files {
    std::vector<std::string> names;
    std::string operator()(std::string const& name)
    {
        names.push_back(opendf_test::temp_file(name));
        return names.back();
    }
    ~temp_files()
    {
        for (auto const& f : names) std::filesystem::remove(f);
    }
};

/// The message of the exception that f throws.
std::string error_of(std::function<void()> const& f)
{
    try {
        f();
    } catch (std::exception const& e) {
        return e.what();
    }
    return "no error";
}

} // namespace

// Pairs of sim.h5 and Greens file that do not belong together, or runs that must not be averaged.
TEST(ctaux_input, files_of_different_runs)
{
    temp_files file;
    const std::string sim_a = file("sim_a.h5"), sim_b = file("sim_b.h5"), greens_a = file("greens_a.h5"),
                      greens_b = file("greens_b.h5"), sim_x = file("sim_x.h5"), greens_x = file("greens_x.h5");
    const ctaux_data a = lattice_run(0.2);
    ctaux_data b = a; // another seed
    b.g *= 1.0 + 1e-6;
    b.g4_ud[0] *= 1.01;
    b.g4_ud[0](0, 1) *= 1.1; // the order of the two frequencies, in which the exact G4 is symmetric
    write_sim(sim_a, a, 1, 10);
    write_greens(greens_a, same_run(a));
    write_sim(sim_b, b, 2, 30, 0, 0.6);
    write_greens(greens_b, same_run(b));

    const ctaux_data mean = io::read_ctaux({sim_a, sim_b}, {greens_a, greens_b});
    EXPECT_LT((mean.g - (0.25 * a.g + 0.75 * b.g)).abs().maxCoeff(), 1e-14);
    EXPECT_LT((io::read_ctaux({sim_b}, {greens_b}).g4_uu[0] - b.g4_uu[0]).norm(), 1e-12 * b.g4_uu[0].norm());
    EXPECT_LT((mean.g4_ud[0] - (0.25 * a.g4_ud[0] + 0.75 * b.g4_ud[0])).norm(), 1e-12 * a.g4_ud[0].norm());

    const auto read = [](std::vector<std::string> sims, std::vector<std::string> greens) {
        return error_of([=] { io::read_ctaux(sims, greens); });
    };
    const auto expect_error = [](std::string const& message, std::string const& part) {
        EXPECT_NE(message.find(part), std::string::npos) << message << "; expected: " << part;
    };
    expect_error(read({sim_a}, {greens_b}), "not from the same run"); // another seed or iteration
    expect_error(read({sim_a, sim_b}, {greens_b, greens_a}), "not from the same run");
    expect_error(read({sim_a, sim_b}, {greens_a}), "every sim.h5 needs");
    expect_error(read({sim_a, sim_a}, {greens_a, greens_a}), "not independent");
    write_sim(sim_x, a, 3); // a copy
    expect_error(read({sim_a, sim_x}, {greens_a, greens_a}), "not independent");
    write_sim(sim_x, b, 1); // the same seed
    expect_error(read({sim_a, sim_x}, {greens_a, greens_b}), "not independent");

    // the same G, but from a bath of its own, such as the non-interacting one
    ctaux_data other_bath = b;
    other_bath.g0 *= 1.0 + 1e-6;
    write_greens(greens_x, same_run(other_bath));
    expect_error(read({sim_a, sim_b}, {greens_a, greens_x}), "baths (G0)");
    // G0 replaced without the rest
    ctaux_one_particle replaced = same_run(a);
    replaced.g0 *= 1.0 + 1e-6;
    write_greens(greens_x, replaced);
    expect_error(read({sim_a}, {greens_x}), "Dyson");

    // metadata of the second run; its Greens file agrees with it
    const std::vector<std::pair<std::string, std::function<void(ctaux_data&)>>> changes = {
        {"BETA", [](ctaux_data& d) { d.beta *= 1.001; }}, {"U of", [](ctaux_data& d) { d.u *= 1.001; }},
        {"MU", [](ctaux_data& d) { d.mu_parameter = 0.5; }}, {"t of", [](ctaux_data& d) { d.t *= 2; }},
        {"tprime", [](ctaux_data& d) { d.tprime = 0.3; }}};
    for (auto const& change : changes) {
        ctaux_data x = b;
        change.second(x);
        write_sim(sim_x, x, 2);
        write_greens(greens_x, same_run(x));
        expect_error(read({sim_a, sim_x}, {greens_a, greens_x}), change.first);
    }
    // U of the sim.h5 against the tail of Sigma, for a single run
    ctaux_data relabelled = a;
    relabelled.u *= 0.99;
    write_sim(sim_x, relabelled);
    expect_error(read({sim_x}, {greens_a}), "U^2");
    write_sim(sim_x, a, 1, 10, 0.5);
    expect_error(read({sim_x}, {greens_a}), "V is not 0");
    write_sim(sim_x, a);
    alps::hdf5::archive(sim_x, "w").delete_group("/simulation/results/Sign");
    expect_error(read({sim_x}, {greens_a}), sim_x + ": no average Sign");
}

TEST(ctaux_input, lattice_of_the_run)
{
    ctaux_data d = lattice_run(0.2);
    EXPECT_NO_THROW(check_lattice(d, lattice::from_name("square", 0.1, 0.0)));
    EXPECT_THROW(check_lattice(d, lattice::from_name("square", 0.09, 0.0)), std::invalid_argument);
    EXPECT_THROW(check_lattice(d, lattice::from_name("cubic3d", 0.1, 0.0)), std::invalid_argument);
    EXPECT_THROW(check_lattice(d, lattice::from_name("triangular", 0.1, 0.1)), std::invalid_argument);
    d.tprime = -0.03;
    d.g0_tail3 += 4 * d.tprime * d.tprime;
    EXPECT_NO_THROW(check_lattice(d, lattice::from_name("square_nnn", 0.1, -0.03)));
    EXPECT_THROW(check_lattice(d, lattice::from_name("square_nnn", 0.1, 0.03)), std::invalid_argument);
    EXPECT_THROW(check_lattice(d, lattice::from_name("square", 0.1, 0.0)), std::invalid_argument);
}

// With only the sim.h5 given, opendf finds out that it is from ctaux, takes t and t' from the run, the
// Greens file of the last iteration from its directory and all bosonic frequencies of the vertex.
TEST(ctaux_input, defaults_from_the_run)
{
    ctaux_data d = lattice_run(0.2);
    d.tprime = -0.03;
    d.g0_tail3 += 4 * d.tprime * d.tprime;
    temp_files file;
    const std::filesystem::path dir = opendf_test::temp_file("ctaux_defaults");
    std::filesystem::create_directory(dir);
    const std::string sim = (dir / "sim.h5").string(), explicit_out = file("explicit.h5"), out = file("found.h5");
    write_sim(sim, d);
    write_greens((dir / "Greens_10.h5").string(), same_run(d));
    ctaux_one_particle earlier = same_run(d);
    earlier.g *= 1.01; // G of another iteration: opendf would refuse this file
    earlier.sigma = 1.0 / earlier.g0 - 1.0 / earlier.g;
    write_greens((dir / "Greens_9.h5").string(), earlier);

    const auto run = [](std::string const& options) {
        return std::system((std::string(OPENDF_EXECUTABLE) + " --kpts=4 " + options + " > /dev/null 2>&1").c_str());
    };
    ASSERT_EQ(run("--lattice=square_nnn --input_format=ctaux --t=0.1 --tp=-0.03 --input=" + sim + " --ctaux_greens=" +
                  (dir / "Greens_10.h5").string() + " --nbosonic=" + std::to_string(nb + 1) + " --output=" + explicit_out),
              0);
    ASSERT_EQ(run("--lattice=square_nnn --input=" + sim + " --output=" + out), 0);
    EXPECT_TRUE((read_column(out, "/df/sigma_local") == read_column(explicit_out, "/df/sigma_local")).all());
    EXPECT_NE(run("--lattice=square --input=" + sim + " --output=" + out), 0); // t' of the run is not 0

    // The parameters that this run saved, used again with other input: what opendf found by itself it
    // finds again, here another Greens file and t', or the opendf layout with a single bosonic frequency.
    const std::string saved = file("saved.h5"), atomic = file("atomic.h5");
    {
        alps::params found;
        alps::hdf5::archive(out, "r")["/df/parameters"] >> found;
        alps::hdf5::archive(saved, "w")["/parameters"] << found;
        alps::hdf5::archive ar(atomic, "w");
        io::write_input(ar, "atomic", atomic_limit_input(U, beta, nf, 1));
    }
    const std::filesystem::path other = opendf_test::temp_file("ctaux_other");
    std::filesystem::create_directory(other);
    ctaux_data d2 = lattice_run(0.2);
    d2.tprime = -0.02;
    d2.g0_tail3 += 4 * d2.tprime * d2.tprime;
    write_sim((other / "sim.h5").string(), d2);
    write_greens((other / "Greens_3.h5").string(), same_run(d2));
    EXPECT_EQ(run(saved + " --input=" + (other / "sim.h5").string() + " --output=" + out), 0);
    {
        alps::params p;
        alps::hdf5::archive(out, "r")["/df/parameters"] >> p;
        EXPECT_EQ(p["ctaux_greens"].as<std::string>(), (other / "Greens_3.h5").string());
        EXPECT_EQ(p["tp"].as<double>(), -0.02);
    }
    for (std::string format : {"", " --input_format=opendf"})
        EXPECT_EQ(run(saved + format + " --input=" + atomic + " --inp_section=atomic --output=" + out), 0);
    EXPECT_NE(run(saved + " --ctaux_greens=x.h5 --input=" + atomic + " --inp_section=atomic --output=" + out), 0);
    std::filesystem::remove_all(other);
    std::filesystem::remove_all(dir);
}

// From the files of separate runs through the program, at mu != 0: the DMFT self-energy it
// reports is Sigma of the file that supplies the one-particle functions.
TEST(ctaux_input, staged_files)
{
    const ctaux_data d = lattice_run(0.2);
    const ctaux_one_particle own = same_run(d);
    ctaux_one_particle other = own;
    other.g *= 1.03;
    other.g0 = bath(d, 1.005 * 4 * d.t * d.t);
    other.sigma = 1.0 / other.g0 - 1.0 / other.g;

    temp_files file;
    const std::string sim = file("sim.h5"), greens = file("greens.h5"), one = file("one.h5"), out = file("out.h5");
    write_sim(sim, d);
    write_greens(greens, own);
    write_greens(one, other);
    const std::string input = "--input=" + sim + " --output=" + out + " --ctaux_greens=", direct = input + greens;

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
    // refused: the one-particle file in place of the Greens file of the two-particle run, also for
    // both, another lattice, baths further apart than asked for, a file that is not from dca
    EXPECT_NE(run_opendf(input + one), 0);
    EXPECT_NE(run_opendf(input + one + " --ctaux_one_particle=" + one), 0);
    EXPECT_NE(run_opendf(direct + " --t=0.11"), 0);
    EXPECT_NE(run_opendf(direct + " --ctaux_bath_tolerance=1e-3 --ctaux_one_particle=" + one), 0);
    EXPECT_NE(run_opendf(direct + " --ctaux_one_particle=" + sim), 0);
    // mu is that of the run, and may be given if it agrees
    EXPECT_EQ(run_opendf(direct + " --mu=0.2"), 0);
    EXPECT_NE(run_opendf(direct + " --mu=0.3"), 0);
    // parameters that would have no effect
    EXPECT_NE(run_opendf(direct + " --inp_section=atomic"), 0);
    EXPECT_NE(run_opendf(direct + " --ctaux_bath_tolerance=0.1"), 0);
    // a list of files with a space after the comma
    const std::string sim_2 = file("sim_2.h5"), greens_2 = file("greens_2.h5");
    ctaux_data second = d;
    second.g *= 1.0 + 1e-6;
    write_sim(sim_2, second, 2);
    write_greens(greens_2, same_run(second));
    EXPECT_EQ(run_opendf("--output=" + out + " '--input=" + sim + ", " + sim_2 + "' '--ctaux_greens=" + greens + ", " + greens_2 + "'"), 0);
}
