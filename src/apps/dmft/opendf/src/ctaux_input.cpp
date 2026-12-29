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

#include <cmath>
#include <cstdint>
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

} // namespace

ctaux_data read_ctaux(std::vector<std::string> const& sim_files, std::string const& greens_file)
{
    if (sim_files.empty()) throw std::invalid_argument("ctaux input: no sim.h5 given");
    ctaux_data d;

    std::vector<double> ud_re, ud_im, uu_re, uu_im, g_re, g_im;
    double weight = 0;
    for (std::size_t f = 0; f < sim_files.size(); ++f) {
        alps::hdf5::archive ar(sim_files[f], "r");
        double beta = 0;
        int nf = 0, nb = 0, sites = 0;
        bool afm = false, co = false, nambu = false;
        ar["/parameters/BETA"] >> beta;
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
            d.nfermionic = nf;
            d.nbosonic = nb;
        } else if (beta != d.beta || nf != d.nfermionic || nb != d.nbosonic) {
            throw std::runtime_error(sim_files[f] + ": BETA, ctaux.NOMEGA4 or ctaux.NOMEGA4_BOSE differ from " +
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
    alps::gf::omega_k_sigma_gf_with_tail g0;
    g0.load(ar, "/G0_komega");
    if (g0.mesh2().extent() != 1 || g0.mesh3().extent() != 2)
        throw std::runtime_error(greens_file + ": not a single-site Green's function with two spins");
    if (std::abs(g0.mesh1().beta() - d.beta) > 1e-12 * d.beta)
        throw std::runtime_error(greens_file + ": BETA differs from " + sim_files[0]);
    const int n = g0.mesh1().extent();
    d.g0.resize(n);
    const alps::gf::momentum_index k0(0);
    const alps::gf::index up(0), down(1);
    double asymmetry = 0, scale = 0;
    for (int i = 0; i < n; ++i) {
        const alps::gf::matsubara_index w(i);
        d.g0[i] = 0.5 * (g0(w, k0, up) + g0(w, k0, down));
        asymmetry = std::max(asymmetry, std::abs(g0(w, k0, up) - g0(w, k0, down)));
        scale = std::max(scale, std::abs(d.g0[i]));
    }
    if (asymmetry > 1e-8 * scale)
        throw std::runtime_error(greens_file + ": the bath Green's function depends on the spin");
    d.g0_tail2 = 0.5 * (g0.tail(2)(k0, up) + g0.tail(2)(k0, down));
    return d;
}

} // namespace io
} // namespace opendf
