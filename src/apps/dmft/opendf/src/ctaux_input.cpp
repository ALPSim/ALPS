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

#include <alps/gf/gf.hpp>
#include <alps/gf/tail.hpp>
#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/vector.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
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

double bath_difference(ctaux_data const& d, ctaux_one_particle const& ref)
{
    const int n = d.nfermionic + d.nbosonic;
    if (d.g0.size() < n || ref.g0.size() < n || ref.g.size() < n || ref.sigma.size() < n)
        throw std::invalid_argument("ctaux input: the one-particle run or the bath of the two-particle run has fewer "
                                    "than NOMEGA4 + NOMEGA4_BOSE frequencies");
    return ((ref.g0.head(n) - d.g0.head(n)).abs() / d.g0.head(n).abs()).maxCoeff();
}

df_input input_from_ctaux(ctaux_data const& d, ctaux_one_particle const& ref, double bath_tolerance)
{
    df_input in = input_from_ctaux(d);

    auto require_equal = [](const char* what, double one, double two, double tolerance) {
        if (std::abs(one - two) <= tolerance) return; // false for NaN
        std::ostringstream s;
        s << "ctaux input: " << what << " of the one-particle run (" << one << ") and of the two-particle run (" << two
          << ") differ";
        throw std::invalid_argument(s.str());
    };
    // g0 = 1/(i w) - mu/(i w)^2 + (mu^2 + <e^2>)/(i w)^3
    const double e2 = ref.g0_tail3 - ref.g0_tail2 * ref.g0_tail2, e2_d = d.g0_tail3 - d.g0_tail2 * d.g0_tail2;
    const double energy = std::sqrt(std::abs(e2_d));
    require_equal("beta", ref.beta, d.beta, 1e-12 * d.beta);
    require_equal("the chemical potential", -ref.g0_tail2, -d.g0_tail2, 1e-6 * energy);
    require_equal("the second moment of the lattice dispersion", e2, e2_d, 1e-6 * std::abs(e2_d));
    // U comes from a tail with measured densities, to which it is not sensitive at this level.
    require_equal("|U|", ref.u, std::abs(d.u), 1e-2 * std::abs(d.u) + 1e-6 * energy);

    const double difference = bath_difference(d, ref);
    if (!(difference <= bath_tolerance)) {
        std::ostringstream s;
        s << "ctaux input: the baths of the one-particle and of the two-particle run differ by up to " << difference
          << " (relative; the tolerance is " << bath_tolerance
          << "). Was the two-particle run started from the converged bath of the one-particle run?";
        throw std::invalid_argument(s.str());
    }
    const int nf = d.nfermionic;
    const gw_type dyson = 1.0 / ref.g0.head(nf) - 1.0 / ref.g.head(nf);
    if (!((dyson - ref.sigma.head(nf)).abs().maxCoeff() <= 1e-8 * (1.0 / ref.g.head(nf)).abs().maxCoeff()))
        throw std::invalid_argument("ctaux input: G, G0 and Sigma of the one-particle run do not satisfy the Dyson "
                                    "equation Sigma = 1/G0 - 1/G");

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
/// equal spins; `f` is the spin average.
dca_gf load_dca_gf(alps::hdf5::archive& ar, std::string const& name, gw_type& f)
{
    const std::string where = ar.get_filename() + ", " + name;
    if (!ar.is_group(name)) throw std::runtime_error(where + ": not found. Is this a Greens_<iteration>.h5 of dca?");
    dca_gf x;
    x.load(ar, name);
    if (x.mesh2().extent() != 1 || x.mesh3().extent() != 2)
        throw std::runtime_error(where + ": not a single-site function with two spins");
    const int n = x.mesh1().extent();
    f.resize(n);
    const alps::gf::momentum_index k0(0);
    const alps::gf::index up(0), down(1);
    double asymmetry = 0, scale = 0;
    for (int i = 0; i < n; ++i) {
        const alps::gf::matsubara_index w(i);
        f[i] = 0.5 * (x(w, k0, up) + x(w, k0, down));
        asymmetry = std::max(asymmetry, std::abs(x(w, k0, up) - x(w, k0, down)));
        scale = std::max(scale, std::abs(f[i]));
    }
    if (!f.isFinite().all()) throw std::runtime_error(where + ": contains NaN or infinite values");
    if (asymmetry > 1e-8 * scale) throw std::runtime_error(where + ": depends on the spin");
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

ctaux_data read_ctaux(std::vector<std::string> const& sim_files, std::string const& greens_file)
{
    if (sim_files.empty()) throw std::invalid_argument("ctaux input: no sim.h5 given");
    ctaux_data d;

    std::vector<double> ud_re, ud_im, uu_re, uu_im, g_re, g_im;
    double weight = 0;
    for (std::size_t f = 0; f < sim_files.size(); ++f) {
        alps::hdf5::archive ar(sim_files[f], "r");
        double beta = 0, u = 0;
        int nf = 0, nb = 0, sites = 0;
        bool afm = false, co = false, nambu = false;
        ar["/parameters/BETA"] >> beta;
        ar["/parameters/U"] >> u;
        ar["/parameters/ctaux.NOMEGA4"] >> nf;
        ar["/parameters/ctaux.NOMEGA4_BOSE"] >> nb;
        ar["/parameters/dca.SITES"] >> sites;
        ar["/parameters/dca.AFM_SELFCONSISTENCY"] >> afm;
        ar["/parameters/dca.CO_SELFCONSISTENCY"] >> co;
        ar["/parameters/sc.NAMBU"] >> nambu;
        if (sites != 1 || afm || co || nambu)
            throw std::runtime_error(sim_files[f] + ": the dual fermion input is a paramagnetic single-site "
                                                    "calculation (dca.SITES = 1, no AFM, CO or NAMBU)");
        if (f == 0) {
            d.beta = beta;
            d.u = u;
            d.nfermionic = nf;
            d.nbosonic = nb;
        } else if (beta != d.beta || u != d.u || nf != d.nfermionic || nb != d.nbosonic) {
            throw std::runtime_error(sim_files[f] + ": BETA, U, ctaux.NOMEGA4 or ctaux.NOMEGA4_BOSE differ from " +
                                     sim_files[0]);
        }
        std::uint64_t count = 0;
        ar[results + "Sign/count"] >> count;
        double sign = 0;
        ar[results + "Sign/mean/value"] >> sign;
        if (count == 0 || !(sign > 0)) throw std::runtime_error(sim_files[f] + ": no measurements");
        const double w = double(count);
        weight += w;
        auto add = [&](std::vector<double>& sum, std::string const& name) {
            const std::vector<double> v = mean(ar, name);
            if (sum.empty()) sum.assign(v.size(), 0.0);
            if (sum.size() != v.size()) throw std::runtime_error(sim_files[f] + ": size of " + name);
            for (std::size_t i = 0; i < v.size(); ++i) sum[i] += w * v[i] / sign;
        };
        const std::string g4 = "G4_Q_K_Kprime_nu_omega_omegaprime_ph_";
        add(ud_re, g4 + "ud_re_0_0_0_times_sign");
        add(ud_im, g4 + "ud_im_0_0_0_times_sign");
        add(uu_re, g4 + "uu_re_0_0_0_times_sign");
        add(uu_im, g4 + "uu_im_0_0_0_times_sign");
        // The measured Green's function, which dca also saves for a single run. A single
        // site has no sign problem (sign = 1).
        for (const char* spin : {"up", "down"}) {
            add(g_re, std::string("G_omega_") + spin + "_re0");
            add(g_im, std::string("G_omega_") + spin + "_im0");
        }
    }
    const int nf = d.nfermionic, nb = d.nbosonic;
    if (ud_re.size() != std::size_t(2 * nb + 1) * 2 * nf * 2 * nf)
        throw std::runtime_error("ctaux input: G4 does not have (2 NOMEGA4_BOSE + 1) (2 NOMEGA4)^2 values");
    d.g4_ud.assign(2 * nb + 1, matrix_type(2 * nf, 2 * nf));
    d.g4_uu = d.g4_ud;
    for (int im = 0; im < 2 * nb + 1; ++im)
        for (int i = 0; i < 2 * nf; ++i)
            for (int j = 0; j < 2 * nf; ++j) {
                const std::size_t k = (std::size_t(im) * 2 * nf + i) * 2 * nf + j;
                d.g4_ud[im](i, j) = std::complex<double>(ud_re[k], ud_im[k]) / weight;
                d.g4_uu[im](i, j) = std::complex<double>(uu_re[k], uu_im[k]) / weight;
            }

    d.g.resize(g_re.size());
    for (std::size_t i = 0; i < g_re.size(); ++i) d.g[i] = std::complex<double>(g_re[i], g_im[i]) / (2.0 * weight);

    // The bath Green's function of this iteration, which dca saved in the ALPS gf format.
    alps::hdf5::archive ar(greens_file, "r");
    const dca_gf g0 = load_dca_gf(ar, "/G0_komega", d.g0);
    if (std::abs(g0.mesh1().beta() - d.beta) > 1e-12 * d.beta)
        throw std::runtime_error(greens_file + ": BETA differs from " + sim_files[0]);
    d.g0_tail2 = tail(g0, 2);
    d.g0_tail3 = tail(g0, 3);
    return d;
}

ctaux_one_particle read_ctaux_one_particle(std::string const& greens_file)
{
    alps::hdf5::archive ar(greens_file, "r");
    ctaux_one_particle p;
    const dca_gf g0 = load_dca_gf(ar, "/G0_komega", p.g0);
    load_dca_gf(ar, "/G_komega", p.g);
    const dca_gf sigma = load_dca_gf(ar, "/Sigma_komega", p.sigma);
    p.beta = g0.mesh1().beta();
    p.g0_tail2 = tail(g0, 2);
    p.g0_tail3 = tail(g0, 3);
    // Sigma_s = s0 + s1/(i w) with s0 = U (n - 1/2) and s1 = U^2 n (1 - n) for the density n of the
    // other spin, so U^2 = 4 (s1 + s0^2) at any filling.
    double u2 = 0;
    for (int s = 0; s < 2; ++s) u2 += 2.0 * (tail(sigma, 1, s) + tail(sigma, 0, s) * tail(sigma, 0, s));
    p.u = std::sqrt(std::max(u2, 0.0));
    return p;
}

} // namespace io
} // namespace opendf
