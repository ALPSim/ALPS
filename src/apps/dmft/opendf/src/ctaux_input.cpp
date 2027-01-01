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

#include "opendf/ctaux_input.hpp"

#include "opendf/io.hpp"

#include <alps/gf/gf.hpp>
#include <alps/gf/tail.hpp>
#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/vector.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <regex>
#include <sstream>
#include <stdexcept>

namespace opendf {

namespace {

/// a function given at n >= 0, at any n: f(-n-1) = conj(f(n))
std::complex<double> at(gw_type const& f, int n) { return n >= 0 ? f[n] : std::conj(f[-n - 1]); }

} // namespace

df_input input_from_ctaux(ctaux_data const& d)
{
    const int nf = d.nfermionic, nb = d.nbosonic;
    if (!(d.beta > 0) || nf < 1 || nb < 0) throw std::invalid_argument("ctaux input: no frequencies or temperature");
    if (d.g.size() < nf + nb || d.g0.size() < nf)
        throw std::invalid_argument("ctaux input: the Green's function has fewer than NOMEGA4 + NOMEGA4_BOSE frequencies");
    if (int(d.g4_ud.size()) != 2 * nb + 1 || int(d.g4_uu.size()) != 2 * nb + 1)
        throw std::invalid_argument("ctaux input: G4 does not have 2 NOMEGA4_BOSE + 1 bosonic frequencies");

    df_input in;
    in.fgrid = matsubara_grid(true, d.beta, -nf, 2 * nf);
    in.bgrid = matsubara_grid(false, d.beta, -nb, 2 * nb + 1);
    in.gw.resize(2 * nf);
    in.delta.resize(2 * nf);
    for (int i = 0; i < 2 * nf; ++i) {
        const int n = i - nf;
        in.gw[i] = at(d.g, n);
        // 1/g0 = i w - m - delta, with -m the coefficient of 1/(i w)^2 of g0
        in.delta[i] = in.fgrid.value(i) - d.g0_tail2 - 1.0 / at(d.g0, n);
    }
    in.density_vertex.resize(2 * nb + 1);
    in.magnetic_vertex.resize(2 * nb + 1);
    for (int im = 0; im < 2 * nb + 1; ++im) {
        const int m = im - nb;
        if (d.g4_ud[im].rows() != 2 * nf || d.g4_ud[im].cols() != 2 * nf || d.g4_uu[im].rows() != 2 * nf ||
            d.g4_uu[im].cols() != 2 * nf)
            throw std::invalid_argument("ctaux input: G4 does not have 2 NOMEGA4 fermionic frequencies");
        matrix_type uu(2 * nf, 2 * nf), ud(2 * nf, 2 * nf);
        for (int i = 0; i < 2 * nf; ++i)
            for (int j = 0; j < 2 * nf; ++j) {
                const int n1 = i - nf, n2 = j - nf;
                const std::complex<double> g1 = at(d.g, n1), g2 = at(d.g, n1 + m), g3 = at(d.g, n2 + m),
                                           g4 = at(d.g, n2);
                const std::complex<double> direct = m == 0 ? d.beta * g1 * g4 : 0.0;
                const std::complex<double> exchange = n1 == n2 ? d.beta * g1 * g2 : 0.0;
                const std::complex<double> legs = g1 * g2 * g3 * g4;
                ud(i, j) = (d.g4_ud[im](i, j) - direct) / legs;
                uu(i, j) = (d.g4_uu[im](i, j) - direct + exchange) / legs;
            }
        in.density_vertex[im] = uu + ud;
        in.magnetic_vertex[im] = uu - ud;
    }
    in.check();
    return in;
}

namespace {

/// Throws unless |one - two| <= tolerance (also for NaN).
void require_equal(std::string const& what, double one, double two, double tolerance)
{
    if (std::abs(one - two) <= tolerance) return;
    std::ostringstream s;
    s.precision(10);
    s << "ctaux input: " << what << " differ: " << one << " and " << two;
    throw std::invalid_argument(s.str());
}

// The tails g0 = 1/(i w) - mu/(i w)^2 + (mu^2 + <e^2>)/(i w)^3 and Sigma = s0 + s1/(i w) are exact
// expressions in the parameters, not fits: they agree to rounding errors in files of runs of the
// same model, however short. The tolerances only have to be above those.
const double tail_tolerance = 1e-9;

double second_moment(double tail2, double tail3) { return tail3 - tail2 * tail2; }

} // namespace

void check_lattice(ctaux_data const& d, lattice const& lat)
{
    // dca has the nearest-neighbor hopping t and, in two dimensions, the t' of square_nnn. The
    // diagonal hopping of the triangular lattice does not exist there.
    const bool nnn = lat.type() == lattice::kind::square_nnn;
    const double tolerance = 1e-12 * (std::abs(d.t) + std::abs(d.tprime));
    require_equal("t of the ctaux run and of the requested lattice", d.t, lat.t(), tolerance);
    require_equal("tprime of the ctaux run and " + std::string(nnn ? "tp" : "the next-nearest-neighbor hopping")
                      + " of the requested lattice",
                  d.tprime, nnn ? lat.tp() : 0.0, tolerance);
    if (lat.type() == lattice::kind::triangular && lat.tp() != 0.0)
        throw std::invalid_argument("ctaux input: dca has no triangular lattice, so the runs cannot be for this one");
    const double e2 = lat.dispersion_square_average();
    require_equal("the second moment of the dispersion in the bath of the ctaux run (wrong dimension, or a bath that "
                  "is not from the lattice, such as dca.INITIAL_G0 = ISOLATED?) and that of the requested lattice",
                  second_moment(d.g0_tail2, d.g0_tail3), e2, tail_tolerance * (e2 + d.g0_tail2 * d.g0_tail2));
}

double bath_difference(ctaux_data const& d, ctaux_one_particle const& ref)
{
    const int n = d.nfermionic + d.nbosonic;
    if (d.g0.size() < n || ref.g0.size() < n || ref.g.size() < n || ref.sigma.size() < n)
        throw std::invalid_argument("ctaux input: the one-particle run or the bath of the two-particle run has fewer "
                                    "than NOMEGA4 + NOMEGA4_BOSE frequencies");
    const gw_type inverse = 1.0 / ref.g0.head(n), inverse_d = 1.0 / d.g0.head(n);
    const double difference = (inverse - inverse_d).abs().maxCoeff();
    // Runs from one bath file have the same g0, also if Sigma or Delta vanishes.
    if (difference <= 1e-12 * inverse_d.abs().maxCoeff()) return 0.0;
    const matsubara_grid w(true, d.beta, 0, n);
    double delta = 0, delta_d = 0; // max |Delta|, with 1/g0 = i w + mu - Delta
    for (int i = 0; i < n; ++i) {
        delta = std::max(delta, std::abs(w.value(i) - ref.g0_tail2 - inverse[i]));
        delta_d = std::max(delta_d, std::abs(w.value(i) - d.g0_tail2 - inverse_d[i]));
    }
    const double scale = std::min({ref.sigma.head(n).imag().abs().maxCoeff(), delta, delta_d});
    return scale > 0 ? difference / scale : std::numeric_limits<double>::infinity();
}

df_input input_from_ctaux(ctaux_data const& d, ctaux_one_particle const& ref, double bath_tolerance)
{
    df_input in = input_from_ctaux(d);
    if (!ref.spin_symmetric) throw std::invalid_argument("ctaux input: G of the one-particle run depends on the spin");

    const std::string runs = " of the one-particle and of the two-particle run";
    const double e2 = second_moment(d.g0_tail2, d.g0_tail3);
    const double scale = std::abs(e2) + d.g0_tail2 * d.g0_tail2;
    require_equal("beta" + runs, ref.beta, d.beta, 1e-12 * d.beta);
    require_equal("the chemical potentials (of G0)" + runs, -ref.g0_tail2, -d.g0_tail2, tail_tolerance * std::sqrt(scale));
    require_equal("the second moments of the dispersion" + runs, second_moment(ref.g0_tail2, ref.g0_tail3), e2,
                  tail_tolerance * scale);
    require_equal("U^2" + runs, ref.u2, d.u * d.u, tail_tolerance * (d.u * d.u + scale));

    const double difference = bath_difference(d, ref);
    if (!(difference <= bath_tolerance)) {
        std::ostringstream s;
        s << "ctaux input: 1/G0" << runs << " differ by up to " << difference
          << " times the smaller of max |Im Sigma| and max |Delta|; ctaux_bath_tolerance is " << bath_tolerance
          << ". Start the one-particle run from the bath file of the two-particle run, or converge the bath further";
        throw std::invalid_argument(s.str());
    }
    const int nf = d.nfermionic;
    for (int i = 0; i < 2 * nf; ++i) {
        in.gw[i] = at(ref.g, i - nf);
        in.delta[i] = in.fgrid.value(i) - ref.g0_tail2 - 1.0 / at(ref.g0, i - nf);
    }
    in.check();
    return in;
}

namespace io {

namespace {

const std::string results = "/simulation/results/";

std::vector<double> mean(alps::hdf5::archive& ar, std::string const& name)
{
    const std::string path = results + name + "/mean/value";
    if (!ar.is_data(path))
        throw std::runtime_error("no observable " + name + " in " + ar.get_filename() +
                                 ": was ctaux run with ctaux.FOURPOINT_MEAS_TYPE = MEAS_SPIN_CHANNEL_VERTEX?");
    std::vector<double> v;
    ar[path] >> v;
    return v;
}

typedef alps::gf::omega_k_sigma_gf_with_tail dca_gf;

/// A Green's function or self-energy that dca saved in the ALPS gf format, for one site and two
/// spins.
struct loaded_gf {
    dca_gf f;
    gw_type spin[2];
    bool symmetric; ///< the two spins are equal
    gw_type mean() const { return 0.5 * (spin[0] + spin[1]); }
};

loaded_gf load_dca_gf(alps::hdf5::archive& ar, std::string const& name)
{
    const std::string where = ar.get_filename() + ", " + name;
    if (!ar.is_group(name)) throw std::runtime_error(where + ": not found. Is this a Greens_<iteration>.h5 of dca?");
    loaded_gf x;
    x.f.load(ar, name);
    if (x.f.mesh2().extent() != 1 || x.f.mesh3().extent() != 2)
        throw std::runtime_error(where + ": not a single-site function with two spins");
    const int n = x.f.mesh1().extent();
    for (int s = 0; s < 2; ++s) {
        x.spin[s].resize(n);
        for (int i = 0; i < n; ++i)
            x.spin[s][i] = x.f(alps::gf::matsubara_index(i), alps::gf::momentum_index(0), alps::gf::index(s));
        if (!x.spin[s].isFinite().all()) throw std::runtime_error(where + ": contains NaN or infinite values");
    }
    x.symmetric = (x.spin[0] - x.spin[1]).abs().maxCoeff() <= 1e-8 * x.spin[0].abs().maxCoeff();
    return x;
}

double tail(dca_gf const& x, int order, int spin)
{
    if (order < x.min_tail_order() || order > x.max_tail_order())
        throw std::runtime_error("ctaux input: a function in the dca output has no high-frequency tail of order " +
                                 std::to_string(order));
    return x.tail(order)(alps::gf::momentum_index(0), alps::gf::index(spin));
}

double tail(dca_gf const& x, int order) { return 0.5 * (tail(x, order, 0) + tail(x, order, 1)); }

} // namespace

ctaux_one_particle read_ctaux_one_particle(std::string const& greens_file)
{
    alps::hdf5::archive ar = open_input(greens_file);
    const loaded_gf g0 = load_dca_gf(ar, "/G0_komega"), g = load_dca_gf(ar, "/G_komega"),
                    sigma = load_dca_gf(ar, "/Sigma_komega");
    if (!g0.symmetric) throw std::runtime_error(greens_file + ": the bath Green's function depends on the spin");
    ctaux_one_particle p;
    p.beta = g0.f.mesh1().beta();
    for (loaded_gf const* x : {&g, &sigma})
        if (x->spin[0].size() != g0.spin[0].size() || x->f.mesh1().beta() != p.beta)
            throw std::runtime_error(greens_file + ": G, G0 and Sigma have different frequencies");
    for (int s = 0; s < 2; ++s) {
        const gw_type inverse = 1.0 / g.spin[s];
        if (!((1.0 / g0.spin[s] - inverse - sigma.spin[s]).abs().maxCoeff() <= 1e-10 * inverse.abs().maxCoeff()))
            throw std::runtime_error(greens_file + ": G, G0 and Sigma do not satisfy the Dyson equation");
    }
    p.g = g.mean();
    p.g0 = g0.mean();
    p.sigma = sigma.mean();
    p.spin_symmetric = g.symmetric && sigma.symmetric;
    p.g0_tail2 = tail(g0.f, 2);
    p.g0_tail3 = tail(g0.f, 3);
    // Sigma_s = s0 + s1/(i w) with s0 = U (n - 1/2) and s1 = U^2 n (1 - n) for the density n of the
    // other spin, so U^2 = 4 (s1 + s0^2) at any filling.
    for (int s = 0; s < 2; ++s)
        p.u2 += 2.0 * (tail(sigma.f, 1, s) + tail(sigma.f, 0, s) * tail(sigma.f, 0, s));
    return p;
}

namespace {

/// One sim.h5: its parameters, and means divided by the sign.
struct ctaux_run {
    double beta = 0, u = 0, mu = 0, t = 0, tprime = 0;
    int nfermionic = 0, nbosonic = 0, seed = 0;
    double weight = 0; ///< number of measurements
    gw_type g;
    std::vector<double> ud_re, ud_im, uu_re, uu_im;
};

template <class T>
T parameter(alps::hdf5::archive& ar, std::string const& name)
{
    if (!ar.is_data("/parameters/" + name))
        throw std::runtime_error(ar.get_filename() + ": no parameter " + name + ". Is this a sim.h5 of ctaux?");
    T value;
    ar["/parameters/" + name] >> value;
    return value;
}

ctaux_run read_run(std::string const& file)
{
    alps::hdf5::archive ar = open_input(file);
    if (parameter<int>(ar, "dca.SITES") != 1 || parameter<bool>(ar, "dca.AFM_SELFCONSISTENCY") ||
        parameter<bool>(ar, "dca.CO_SELFCONSISTENCY") || parameter<bool>(ar, "sc.NAMBU"))
        throw std::runtime_error(file + ": the dual fermion input is a paramagnetic single-site calculation "
                                        "(dca.SITES = 1, no AFM, CO or NAMBU)");
    if (parameter<double>(ar, "V") != 0.0)
        throw std::runtime_error(file + ": V is not 0; opendf solves the Hubbard model with a local interaction");
    ctaux_run r;
    r.beta = parameter<double>(ar, "BETA");
    r.u = parameter<double>(ar, "U");
    r.mu = parameter<double>(ar, "MU");
    r.t = parameter<double>(ar, "t");
    r.tprime = parameter<double>(ar, "tprime");
    r.nfermionic = parameter<int>(ar, "ctaux.NOMEGA4");
    r.nbosonic = parameter<int>(ar, "ctaux.NOMEGA4_BOSE");
    r.seed = parameter<int>(ar, "SEED");

    std::uint64_t count = 0;
    double sign = 0;
    if (!ar.is_data(results + "Sign/count") || !ar.is_data(results + "Sign/mean/value"))
        throw std::runtime_error(file + ": no average Sign. Is the run complete?");
    ar[results + "Sign/count"] >> count;
    ar[results + "Sign/mean/value"] >> sign;
    if (count == 0 || !(sign > 0)) throw std::runtime_error(file + ": no measurements");
    r.weight = double(count);
    const auto get = [&](std::string const& name) {
        std::vector<double> v = mean(ar, name);
        for (double& x : v) x /= sign;
        return v;
    };
    const std::string g4 = "G4_Q_K_Kprime_nu_omega_omegaprime_ph_";
    r.ud_re = get(g4 + "ud_re_0_0_0_times_sign");
    r.ud_im = get(g4 + "ud_im_0_0_0_times_sign");
    r.uu_re = get(g4 + "uu_re_0_0_0_times_sign");
    r.uu_im = get(g4 + "uu_im_0_0_0_times_sign");
    const std::size_t size = std::size_t(2 * r.nbosonic + 1) * 2 * r.nfermionic * 2 * r.nfermionic;
    for (auto const* v : {&r.ud_re, &r.ud_im, &r.uu_re, &r.uu_im})
        if (v->size() != size)
            throw std::runtime_error(file + ": G4 does not have (2 NOMEGA4_BOSE + 1) (2 NOMEGA4)^2 values");
    for (const char* spin : {"up", "down"}) {
        const std::string name = std::string("G_omega_") + spin;
        const std::vector<double> re = get(name + "_re0"), im = get(name + "_im0");
        if (re.size() != im.size() || (r.g.size() > 0 && r.g.size() != Eigen::Index(re.size())))
            throw std::runtime_error(file + ": size of " + name);
        if (r.g.size() == 0) r.g = gw_type::Zero(re.size());
        for (std::size_t i = 0; i < re.size(); ++i) r.g[i] += 0.5 * std::complex<double>(re[i], im[i]);
    }
    return r;
}

/// Is this the Greens_<iteration>.h5 of the iteration that ran ctaux? dca saves the G that ctaux
/// measured, also when ctaux merged the results of several MPI ranks, so the two agree to rounding
/// errors. Those of other iterations or seeds differ by the statistical error, 1e-4 or more.
void check_companion(ctaux_run const& r, std::string const& sim_file, ctaux_one_particle const& p,
                     std::string const& greens_file)
{
    const std::string files = greens_file + " and " + sim_file;
    if (std::abs(p.beta - r.beta) > 1e-12 * r.beta) throw std::runtime_error(files + ": BETA differs");
    if (p.g.size() != r.g.size() || !((p.g - r.g).abs().maxCoeff() <= 1e-10 * r.g.abs().maxCoeff()))
        throw std::runtime_error(files + " are not from the same run and iteration: G differs. The Greens file must be "
                                         "that of the last iteration in the directory of the sim.h5");
    require_equal("U^2 in " + files, p.u2, r.u * r.u,
                  tail_tolerance * (r.u * r.u + std::abs(p.g0_tail3) + p.g0_tail2 * p.g0_tail2));
}

} // namespace

std::string last_greens_file(std::string const& sim_file)
{
    namespace fs = std::filesystem;
    const fs::path parent = fs::path(sim_file).parent_path();
    const std::regex pattern("Greens_([0-9]{1,9})\\.h5");
    int last = -1;
    for (auto const& entry : fs::directory_iterator(parent.empty() ? fs::path(".") : parent)) {
        const std::string name = entry.path().filename().string();
        std::smatch match;
        if (std::regex_match(name, match, pattern)) last = std::max(last, std::stoi(match[1]));
    }
    if (last < 0)
        throw std::runtime_error("No Greens_<iteration>.h5 of dca next to " + sim_file + ". Name it with ctaux_greens");
    return (parent / ("Greens_" + std::to_string(last) + ".h5")).string();
}

ctaux_data read_ctaux(std::vector<std::string> const& sim_files, std::vector<std::string> const& greens_files)
{
    if (sim_files.empty()) throw std::invalid_argument("ctaux input: no sim.h5 given");
    if (greens_files.size() != sim_files.size())
        throw std::invalid_argument("ctaux input: every sim.h5 needs the Greens_<iteration>.h5 of its own run, in the "
                                    "same order (" + std::to_string(sim_files.size()) + " sim.h5 and "
                                    + std::to_string(greens_files.size()) + " Greens files given)");
    std::vector<ctaux_run> runs;
    ctaux_one_particle first;
    double weight = 0;
    for (std::size_t f = 0; f < sim_files.size(); ++f) {
        runs.push_back(read_run(sim_files[f]));
        ctaux_run const &r = runs.back(), &r0 = runs.front();
        const ctaux_one_particle p = read_ctaux_one_particle(greens_files[f]);
        check_companion(r, sim_files[f], p, greens_files[f]);
        weight += r.weight;
        if (f == 0) {
            first = p;
            continue;
        }
        const std::string both = " of " + sim_files[0] + " and " + sim_files[f];
        require_equal("BETA" + both, r0.beta, r.beta, 0);
        require_equal("U" + both, r0.u, r.u, 0);
        require_equal("MU" + both, r0.mu, r.mu, 0);
        require_equal("t" + both, r0.t, r.t, 0);
        require_equal("tprime" + both, r0.tprime, r.tprime, 0);
        require_equal("ctaux.NOMEGA4" + both, r0.nfermionic, r.nfermionic, 0);
        require_equal("ctaux.NOMEGA4_BOSE" + both, r0.nbosonic, r.nbosonic, 0);
        if (r.g.size() != r0.g.size()) throw std::runtime_error("ctaux input: NMATSUBARA" + both + " differ");
        // The seeds must have been started from the same bath file, which dca passes on unchanged.
        if (!((p.g0 - first.g0).abs().maxCoeff() <= 1e-10 * first.g0.abs().maxCoeff()))
            throw std::runtime_error("ctaux input: the baths (G0)" + both + " differ; only runs from the same bath "
                                     "can be averaged");
        for (std::size_t e = 0; e < f; ++e)
            if (runs[e].seed == r.seed || (runs[e].g == r.g).all())
                throw std::runtime_error("ctaux input: " + sim_files[e] + " and " + sim_files[f]
                                         + " have the same SEED or the same results: they are not independent");
    }

    ctaux_data d;
    ctaux_run const& r0 = runs.front();
    d.beta = r0.beta;
    d.u = r0.u;
    d.t = r0.t;
    d.tprime = r0.tprime;
    d.mu_parameter = r0.mu;
    d.nfermionic = r0.nfermionic;
    d.nbosonic = r0.nbosonic;
    d.g0 = first.g0;
    d.g0_tail2 = first.g0_tail2;
    d.g0_tail3 = first.g0_tail3;
    const int nf = d.nfermionic, nb = d.nbosonic;
    d.g = gw_type::Zero(r0.g.size());
    d.g4_ud.assign(2 * nb + 1, matrix_type::Zero(2 * nf, 2 * nf));
    d.g4_uu = d.g4_ud;
    for (ctaux_run const& r : runs) {
        const double w = r.weight / weight;
        d.g += w * r.g;
        for (int im = 0; im < 2 * nb + 1; ++im)
            for (int i = 0; i < 2 * nf; ++i)
                for (int j = 0; j < 2 * nf; ++j) {
                    const std::size_t k = (std::size_t(im) * 2 * nf + i) * 2 * nf + j;
                    d.g4_ud[im](i, j) += w * std::complex<double>(r.ud_re[k], r.ud_im[k]);
                    d.g4_uu[im](i, j) += w * std::complex<double>(r.uu_re[k], r.uu_im[k]);
                }
    }
    return d;
}

} // namespace io
} // namespace opendf
