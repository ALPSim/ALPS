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

// opendf: ladder dual fermion calculation for the Hubbard model.

#include <opendf/ctaux_input.hpp>
#include <opendf/io.hpp>
#include <opendf/ladder_df.hpp>
#include <opendf/parameters.hpp>

#include <alps/config.hpp>
#include <alps/cli.hpp>
#include <alps/utilities/citations.hpp>
#include <alps/hdf5/archive.hpp>
#include <alps/params.hpp>
#ifdef ALPS_HAVE_MPI
#include <alps/utilities/mpi.hpp>
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <sstream>

using namespace opendf;

namespace {

void print_section(std::string const& str)
{
    std::cout << std::string(str.size(), '=') << "\n" << str << "\n" << std::string(str.size(), '=') << std::endl;
}

std::string lattice_list()
{
    std::string s;
    for (auto const& n : lattice::names()) s += (s.empty() ? "" : ", ") + n;
    return s;
}

void define_parameters(alps::params& p)
{
    p.description("Ladder dual fermion approximation for the Hubbard model.");
    p.define<std::string>("lattice", "lattice: " + lattice_list())
        .define<double>("t", 1.0, "nearest-neighbor hopping; by default that of the run with ctaux input")
        .define<double>("tp", 0.0,
                        "next-nearest-neighbor hopping (square_nnn), or hopping along one diagonal (triangular; "
                        "tp = t gives the isotropic triangular lattice). Required for these two lattices, except "
                        "with ctaux input, where the default is that of the run; the others do not have it")
        .define<int>("kpts", 16, "number of k-points along each axis of the Brillouin zone")
        .define<double>("mu", 0.0, "chemical potential of the DMFT calculation; only shifts the self-energies that are saved. The opendf layout "
                        "does not contain it. With ctaux input it is that of the run")
        .define<std::string>("input", "output.h5",
                             "file with the impurity Green's function and vertex: the sim.h5 of ctaux, or several separated "
                             "by commas, or a file in the opendf layout")
        .define<std::string>("inp_section", "dmft", "opendf layout: group of the input file to read")
        .define<std::string>("input_format", "opendf",
                             "opendf: g, delta and the vertex F in the opendf layout; ctaux: the output of a "
                             "single-site dca iteration with ctaux and its two-particle measurement. A sim.h5 is "
                             "recognized if this is not given")
        .define<std::string>("ctaux_greens", "",
                             "ctaux input: the Greens_<iteration>.h5 that dca wrote in the iteration with "
                             "the two-particle measurement, one for each sim.h5 in `input`, in the same order. It "
                             "supplies the bath G0. By default the last one in the directory of each sim.h5")
        .define<std::string>("ctaux_one_particle", "",
                             "ctaux input, optional: the Greens_<iteration>.h5 of the converged "
                             "one-particle run, with better statistics than the run with the vertex (opendf cannot check "
                             "that). It then supplies G, G0, Sigma and mu of the impurity; the vertex, "
                             "with its disconnected part and legs, still comes from `input` alone, and ctaux_greens "
                             "only serves to check that the runs belong together")
        .define<double>("ctaux_bath_tolerance", 1e-2,
                        "with ctaux_one_particle: largest accepted difference of 1/G0 of the two runs, relative to the "
                        "smaller of max |Im Sigma| and max |Delta| on the frequencies of the vertex. It is 0 for runs "
                        "from the same bath file, which is the way out if a run is refused")
        .define<std::string>("output", "output.h5", "output file (may be the input file); the group /df is replaced")
        .define<bool>("resume", false, "start from the dual Green's function /df/gd of the output file")
        .define<double>("df_sc_mix", 0.5, "mixing between dual fermion iterations: the share of the new dual Green's "
                        "function in each iteration, above 0 and at most 1. See update_df_mixing")
        .define<double>("df_sc_cutoff", 1e-7, "convergence threshold for the dual Green's function")
        .define<int>("df_sc_iter", 1000, "maximum number of dual fermion iterations")
        .define<bool>("update_df_mixing", true, "reduce the mixing when the iterations cycle, and start them again; df_sc_mix "
                      "is then the mixing at the start")
        .define<int>("nbosonic", 0,
                     "number of non-negative bosonic frequencies that enter the self-energy, at most as many as the "
                     "vertex has; 1 keeps only W = 0. By default (shown as 0) all that the vertex has")
        .define<bool>("eval_bs_sc", false, "solve the Bethe-Salpeter equation by iteration instead of inversion")
        .define<int>("n_bs_iter", 100, "maximum number of Bethe-Salpeter iterations with eval_bs_sc. Without it, the dual fermion "
                     "iterations use the ladder series cut off after this number of steps where the determinant "
                     "shows that it diverges")
        .define<double>("bs_mix", 1.0, "mixing between Bethe-Salpeter iterations (used as n_bs_iter)")
        .define<bool>("allow_bs_divergence", false,
                      "save the results (flagged in /df/status) even if the ladder series diverges, was cut off at "
                      "n_bs_iter or could not be checked, or the result is not finite")
        .define<int>("eigenvalue_max_iter", 0,
                     "iteration limit, per eigenvalue, of the solver for the leading eigenvalues that show whether the "
                     "ladder converges (0: its default)")
        .define<std::string>("diff_file", "", "text file for the convergence history (none if empty)")
        .define<bool>("save_susc", true, "save susceptibilities")
        .define<bool>("add_lattice_bubble", false,
                      "add the lattice bubble, summed over the frequencies of the grid only, to spin_susc and "
                      "charge_susc. spin_susc_full and charge_susc_full always have it, over all frequencies")
        .define<bool>("fluct_diag", false, "perform fluctuation diagnostics");
}

std::string susc_name(matsubara_grid const& bgrid, int ib) { return "_W" + std::to_string(bgrid.value(ib).imag()); }

/// The k-points of the fluctuation diagnostics: (pi/2, ..., pi/2) and (pi, 0, ..., 0); on the
/// square lattices also the crossings of the non-interacting Fermi surface e(k) = mu with the
/// lines kx = pi and kx = ky.
std::vector<int> fluctuation_points(lattice const& lat, kmesh const& mesh, double mu)
{
    std::vector<std::vector<double>> pts;
    pts.push_back(std::vector<double>(mesh.dim, pi / 2));
    std::vector<double> p(mesh.dim, 0.0);
    p[0] = pi;
    pts.push_back(p);
    const bool square = mesh.dim == 2 && lat.type() != lattice::kind::triangular;
    if (square) {
        const double t = lat.t(), tp = lat.tp();
        const double c1 = (mu - 2 * t) / (4 * tp - 2 * t); // cos ky at kx = pi
        if (std::abs(c1) <= 1) pts.push_back({pi, std::acos(c1)});
        // kx = ky = k: 4 tp c^2 + 4 t c + mu = 0 for c = cos k
        double c2 = std::numeric_limits<double>::quiet_NaN();
        if (tp == 0)
            c2 = -mu / (4 * t);
        else if (t * t - tp * mu >= 0)
            c2 = (-t + std::sqrt(t * t - tp * mu)) / (2 * tp);
        if (std::abs(c2) <= 1) pts.push_back({std::acos(c2), std::acos(c2)});
    }
    std::vector<int> out;
    std::set<int> seen;
    for (auto const& k : pts) {
        std::vector<int> idx(mesh.dim);
        for (int d = 0; d < mesh.dim; ++d) idx[d] = mesh.nearest(k[d]);
        const int flat = mesh.flat(idx);
        if (seen.insert(flat).second) out.push_back(flat);
    }
    return out;
}

std::string point_name(kmesh const& mesh, int flat)
{
    std::ostringstream s;
    const std::vector<int> idx = mesh.indices(flat);
    for (int d = 0; d < mesh.dim; ++d) s << (d ? "_" : "") << mesh.value(idx[d]);
    return s.str();
}

std::vector<std::string> split(std::string const& list)
{
    std::vector<std::string> out;
    std::istringstream s(list);
    for (std::string item; std::getline(s, item, ',');) {
        const auto first = item.find_first_not_of(" \t"), last = item.find_last_not_of(" \t");
        if (first != std::string::npos) out.push_back(item.substr(first, last - first + 1));
    }
    return out;
}

/// The main results in a few lines. spin and charge: the static susceptibilities, empty if not saved.
void print_summary(ladder_df const& df, gk_type const& sigma_lat, Eigen::ArrayXcd const& spin,
                   Eigen::ArrayXcd const& charge, bool susc_valid, alps::params const& p)
{
    df_status const& st = df.status();
    kmesh const& mesh = df.mesh();
    const auto point = [&](int flat) {
        std::string s;
        for (int i : mesh.indices(flat)) s += (s.empty() ? "(" : ", ") + std::to_string(2.0 * i / mesh.n).substr(0, 5) + " pi";
        return s + ")";
    };
    std::cout << std::endl;
    print_section("summary");
    std::cout << "Dual fermion iterations: " << (st.converged ? "converged" : "NOT CONVERGED") << " after " << st.iterations
              << ", residual " << st.diff << "\nLadder: " << (st.ladder_valid() ? "converges" : "NOT VALID, see /df/status")
              << ", largest leading eigenvalue " << st.max_eigenvalue
              << "\nBosonic frequencies in the self-energy: " << st.nbosonic << " of the " << df.bgrid().n_max() + 1
              << " non-negative ones of the vertex\n";
    const int w0 = df.fgrid().index(0);
    const auto rounded = [](double x) { return std::abs(x) < 1e-12 ? 0.0 : x; };
    std::cout << "Self-energy at the lowest Matsubara frequency, mu = " << rounded(p["mu"]) << ":\n";
    std::vector<int> k(mesh.dim, mesh.nearest(pi / 2)), antinode(mesh.dim, 0);
    antinode[0] = mesh.nearest(pi);
    for (int flat : {mesh.flat(k), mesh.flat(antinode)})
        std::cout << "  k = " << point(flat) << ": Re " << rounded(sigma_lat(flat, w0).real()) << ", Im "
                  << rounded(sigma_lat(flat, w0).imag()) << "\n";
    if (spin.size() > 0 && susc_valid) {
        std::cout << "Largest static susceptibility, with the lattice bubble:\n";
        for (auto const& s : {std::make_pair("spin", &spin), std::make_pair("charge", &charge)}) {
            Eigen::Index q;
            const double largest = s.second->real().maxCoeff(&q);
            std::cout << "  " << s.first << "_susc_full " << largest << " at q = " << point(int(q)) << "\n";
        }
        std::cout << "  (the susceptibility of n_up - n_dn is 4 times that of spin)\n";
    }
    std::cout << "Saved in " << p["output"].as<std::string>() << ": /df/sigma_lat and /df/glat (frequency, k)"
              << (spin.size() > 0 ? ", /df/spin_susc_full_W..._k and /df/charge_susc_full_W..._k (q)" : "")
              << ", and what is valid in /df/status" << std::endl;
}

/// Which file supplied which part of the input, saved in /df/input_sources.
typedef std::map<std::string, std::string> input_sources;

/// Replaces /df by the parameters, the input files and the status of the run.
void write_status(alps::hdf5::archive& ar, ladder_df const& df, alps::params const& p, input_sources const& sources,
                  ladder_check const& susc)
{
    const std::string top = "/df";
    df_status const& st = df.status();
    if (ar.is_group(top)) ar.delete_group(top); // no leftovers of an earlier run
    ar[top + "/parameters"] << p;
    for (auto const& s : sources) ar[top + "/input_sources/" + s.first] << s.second;
    ar[top + "/status/iterations"] << st.iterations;
    ar[top + "/status/nbosonic"] << st.nbosonic;
    ar[top + "/status/converged"] << st.converged;
    ar[top + "/status/diff"] << st.diff;
    ar[top + "/status/mixing"] << st.mixing;
    ar[top + "/status/dmft_mismatch"] << st.dmft_mismatch;
    ar[top + "/status/bs_unsummed"] << st.bs_unsummed;
    ar[top + "/status/max_eigenvalue"] << st.max_eigenvalue;
    ar[top + "/status/divergent_points"] << st.divergent_points;
    ar[top + "/status/unchecked_points"] << st.unchecked_points;
    ar[top + "/status/finite"] << st.finite;
    ar[top + "/status/ladder_valid"] << st.ladder_valid();
    if (p["save_susc"].as<bool>()) {
        // The susceptibilities are for all bosonic frequencies of the vertex, not |m| < nbosonic.
        ar[top + "/status/susc_max_eigenvalue"] << susc.max_eigenvalue;
        ar[top + "/status/susc_divergent_points"] << susc.divergent_points;
        ar[top + "/status/susc_unchecked_points"] << susc.unchecked_points;
        ar[top + "/status/susc_valid"] << (st.ladder_valid() && susc.valid());
    }
}

/// susceptibilities: the vertex parts for spin and charge at each bosonic frequency, if they are to be saved.
void save(ladder_df const& df, gw_type const& delta_update, std::vector<Eigen::ArrayXcd> const& susceptibilities, alps::params const& p, input_sources const& sources,
          ladder_check const& susc)
{
    const std::string output_file = p["output"];
    const std::string top = "/df";
    const double mu = p["mu"];
    matsubara_grid const& fgrid = df.fgrid();
    matsubara_grid const& bgrid = df.bgrid();
    kmesh const& mesh = df.mesh();
    const int w0 = fgrid.index(std::min(std::max(0, fgrid.n_min), fgrid.n_max()));

    alps::hdf5::archive ar(output_file, "w");
    write_status(ar, df, p, sources, susc);

    io::write(ar, top + "/delta_update", fgrid, delta_update);

    // dual quantities
    io::write(ar, top + "/gd", fgrid, mesh, df.gd());
    io::write(ar, top + "/gd0", fgrid, mesh, df.gd0());
    io::write(ar, top + "/sigma_d", fgrid, mesh, df.sigma_d());

    const gk_type dual_bubbles0 = df.bubbles(df.gd0(), 0);
    const gk_type dual_bubbles = df.bubbles(df.gd(), 0);
    io::write(ar, top + "/dual_bubble0_W0", fgrid, mesh, dual_bubbles0);
    io::write(ar, top + "/dual_bubble_W0", fgrid, mesh, dual_bubbles);
    io::write(ar, top + "/dual_bubble0_W0_w0", mesh, dual_bubbles0.col(w0));
    io::write(ar, top + "/dual_bubble_W0_w0", mesh, dual_bubbles.col(w0));

    // lattice Green's function and self-energy
    io::write(ar, top + "/glat", fgrid, mesh, df.glat());
    io::write(ar, top + "/gloc", fgrid, df.glat_loc());
    const gk_type sigma_lat = df.sigma_lat(mu);
    io::write(ar, top + "/sigma_lat", fgrid, mesh, sigma_lat);
    gw_type sigma_local(fgrid.size);
    for (int w = 0; w < fgrid.size; ++w) sigma_local[w] = sigma_lat.col(w).sum() / double(mesh.size());
    io::write(ar, top + "/sigma_local", fgrid, sigma_local);
    io::write(ar, top + "/sigma_w0", mesh, sigma_lat.col(w0));
    io::write(ar, top + "/sigma_d_w0", mesh, df.sigma_d().col(w0));
    io::write(ar, top + "/sigma_dmft", fgrid, df.sigma_dmft(mu));

    // susceptibilities and leading eigenvalues of the ladder
    Eigen::ArrayXcd static_spin, static_charge;
    if (p["save_susc"].as<bool>()) {
        const bool add_bubble = p["add_lattice_bubble"];
        const std::vector<Eigen::ArrayXcd> full_bubble = df.full_lattice_bubble();
        mesh_fft fft(mesh.dim, mesh.n);
        for (int ib = 0; ib < bgrid.size; ++ib) {
            const int m = bgrid.n(ib);
            const std::string w = susc_name(bgrid, ib);
            Eigen::ArrayXcd spin = susceptibilities[2 * ib], charge = susceptibilities[2 * ib + 1];
            const Eigen::ArrayXcd spin_full = df.with_bubble(channel::magnetic, spin, full_bubble[std::abs(m)]);
            const Eigen::ArrayXcd charge_full = df.with_bubble(channel::density, charge, full_bubble[std::abs(m)]);
            io::write(ar, top + "/spin_susc_full" + w + "_k", mesh, spin_full);
            io::write(ar, top + "/charge_susc_full" + w + "_k", mesh, charge_full);
            if (m == 0) {
                static_spin = spin_full;
                static_charge = charge_full;
            }
            if (add_bubble) {
                const Eigen::ArrayXcd bubble = df.lattice_bubble(m);
                spin = df.with_bubble(channel::magnetic, spin, bubble);
                charge = df.with_bubble(channel::density, charge, bubble);
            }
            if (spin.abs().mean() < 1e-12) continue; // nothing at this frequency (false for NaN)
            io::write(ar, top + "/spin_susc" + w + "_k", mesh, spin);
            io::write(ar, top + "/charge_susc" + w + "_k", mesh, charge);
            io::write(ar, top + "/spin_susc" + w + "_r", mesh, fft.backward(spin), true);
            io::write(ar, top + "/charge_susc" + w + "_r", mesh, fft.backward(charge), true);
            io::write(ar, top + "/spin_eigenvalue" + w + "_k", mesh, df.leading_eigenvalues(channel::magnetic, m));
            io::write(ar, top + "/charge_eigenvalue" + w + "_k", mesh, df.leading_eigenvalues(channel::density, m));
        }
    }

    if (p["fluct_diag"].as<bool>()) {
        const std::vector<int> pts = fluctuation_points(df.lat(), mesh, mu);
        io::write(ar, top + "/fluct_diag/full_diag_dual_vertex", bgrid, fgrid, mesh, df.full_diag_vertex());
        const auto data = df.fluctuation_diagnostics(pts);
        for (size_t ik = 0; ik < pts.size(); ++ik) {
            const std::string postfix = point_name(mesh, pts[ik]);
            std::cout << "--> fluctuation diagnostics at k = " << postfix << std::endl;
            io::write(ar, top + "/fluct_diag/sigma_d_" + postfix, bgrid, fgrid, mesh, data.first[ik]);
            io::write(ar, top + "/fluct_diag/sigma_lat_" + postfix, bgrid, fgrid, mesh, data.second[ik]);
        }
    }
    print_summary(df, sigma_lat, static_spin, static_charge, susc.valid(), p);
}

/// Parameters that make no sense, before any work is done.
void check_values(alps::params const& p)
{
    for (auto const& at_least : std::map<std::string, int>{
             {"kpts", 1}, {"nbosonic", 1}, {"df_sc_iter", 0}, {"n_bs_iter", 1}, {"eigenvalue_max_iter", 0}})
        if (p[at_least.first].as<int>() < at_least.second && (at_least.first != "nbosonic" || p.supplied("nbosonic")))
            throw std::invalid_argument(at_least.first + " must be at least " + std::to_string(at_least.second));
    for (std::string name : {"t", "tp", "mu", "df_sc_mix", "df_sc_cutoff", "bs_mix", "ctaux_bath_tolerance"})
        if (!std::isfinite(p[name].as<double>())) throw std::invalid_argument(name + " must be a finite number");
    if (p["ctaux_bath_tolerance"].as<double>() < 0) throw std::invalid_argument("ctaux_bath_tolerance must not be negative");
    if (!(p["df_sc_mix"].as<double>() > 0 && p["df_sc_mix"].as<double>() <= 1))
        throw std::invalid_argument("df_sc_mix must be larger than 0 and at most 1");
    if (!(p["bs_mix"].as<double>() > 0)) throw std::invalid_argument("bs_mix must be positive");
}

/// Parameters that would have no effect with this input format.
void check_format(alps::params const& p, std::string const& format)
{
    if (format != "opendf" && format != "ctaux") throw std::invalid_argument("input_format is opendf or ctaux");
    alps::params defaults;
    define_parameters(defaults);
    const auto changed = [&](std::string const& name) {
        return name == "ctaux_bath_tolerance" ? p[name].as<double>() != defaults[name].as<double>()
                                              : p[name].as<std::string>() != defaults[name].as<std::string>();
    };
    if (format == "opendf") {
        for (std::string name : {"ctaux_greens", "ctaux_one_particle", "ctaux_bath_tolerance"})
            if (changed(name))
                throw std::invalid_argument(name + " needs input_format=ctaux, but the input is read in the opendf layout");
    } else {
        if (changed("inp_section"))
            throw std::invalid_argument("inp_section is for the opendf layout, but the input is from ctaux");
        if (changed("ctaux_bath_tolerance") && p["ctaux_one_particle"].as<std::string>().empty())
            throw std::invalid_argument("ctaux_bath_tolerance needs ctaux_one_particle");
    }
}

/// What the calculation needs, from the files and parameters.
struct job {
    alps::params p;
    df_input in;
    gk_type gd; ///< to start from, with resume; otherwise empty
    int gd_cut_off = 0; ///< the bs_unsummed of the run that it is from
    input_sources sources;
};

/// Runs f on the root process and returns what it returns, or 1 after an error, on all processes.
template <class F>
int on_root(process_group const& procs, F const& f)
{
    int code = 0;
    if (procs.root()) try {
            code = f();
        } catch (std::exception const& e) {
            std::cerr << "Error: " << e.what() << std::endl;
            code = 1;
        }
    procs.broadcast(code);
    return code;
}

/// Checks the parameters and reads the input.
void prepare(job& j, int processes)
{
    alps::params& p = j.p;
    const std::string input_name = p["input"];
    const std::string section = p["inp_section"];
    const std::string output_file = p["output"];
    check_values(p);
    lattice lat = lattice::from_name(p["lattice"].as<std::string>(), p["t"], p["tp"]);
    // What the program found for an earlier run may come back with saved parameters: find it again.
    if (!p.supplied("input_format")) p["input_format"] = std::string("opendf");
    if (!p.supplied("ctaux_greens")) p["ctaux_greens"] = std::string();
    if (!p.supplied("input_format") && !split(input_name).empty()) {
        alps::hdf5::archive ar = io::open_input(split(input_name)[0]);
        if (ar.is_group("/simulation/results") && !ar.is_group("/" + section)) p["input_format"] = std::string("ctaux");
    }
    // The default tp = 0 would silently turn these lattices into the square lattice.
    const bool no_tp = lat.type() != lattice::kind::hypercubic && lat.tp() == 0 && !p.supplied("tp");
    if (no_tp && !(lat.type() == lattice::kind::square_nnn && p["input_format"].as<std::string>() == "ctaux"))
        throw std::invalid_argument("lattice=" + p["lattice"].as<std::string>() + " needs the hopping tp, for example "
                                    "--tp=0.3. Without it, this is the square lattice: lattice=square");
    const std::string format = p["input_format"];
    const std::string one_particle = p["ctaux_one_particle"];
    check_format(p, format);
    check_writable(output_file);
    alps::print_citations(std::cout, "opendf");
    print_section("Ladder dual fermions on the " + p["lattice"].as<std::string>() + " lattice");

    df_input& in = j.in;
    input_sources& sources = j.sources;
    if (format == "opendf") {
        std::cout << "Reading data from " << input_name << " /" << section << std::endl;
        in = io::read_input(input_name, section);
        sources["impurity"] = sources["vertex"] = input_name;
    } else {
        if (p["ctaux_greens"].as<std::string>().empty()) {
            std::string files;
            for (std::string const& sim : split(input_name)) files += (files.empty() ? "" : ",") + io::last_greens_file(sim);
            p["ctaux_greens"] = files;
        }
        const std::string greens = p["ctaux_greens"];
        std::cout << "Reading the ctaux results from " << input_name << " and " << greens << std::endl;
        const ctaux_data data = io::read_ctaux(split(input_name), split(greens));
        if (!p.supplied("t")) p["t"] = data.t;
        if (lat.type() == lattice::kind::square_nnn && !p.supplied("tp")) p["tp"] = data.tprime;
        lat = lattice::from_name(p["lattice"].as<std::string>(), p["t"], p["tp"]);
        check_lattice(data, lat);
        double mu = -data.g0_tail2;
        if (std::abs(mu - data.mu_parameter) > 1e-9 * (1 + std::abs(mu)))
            std::cout << "The chemical potential is that of the bath, " << mu << ", not the parameter MU = "
                      << data.mu_parameter << " of the run, which ctaux does not use." << std::endl;
        sources["vertex"] = input_name;
        if (one_particle.empty()) {
            in = input_from_ctaux(data);
            sources["impurity_g"] = input_name;
            sources["impurity_g0_mu"] = greens;
        } else {
            const ctaux_one_particle reference = io::read_ctaux_one_particle(one_particle);
            in = input_from_ctaux(data, reference, p["ctaux_bath_tolerance"]);
            mu = -reference.g0_tail2;
            sources["impurity_g"] = sources["impurity_g0_mu"] = one_particle;
            std::cout << "G, G0, Sigma and mu of the impurity from " << one_particle << std::endl;
            const double difference = bath_difference(data, reference);
            if (difference == 0)
                std::cout << "Both runs used the same bath." << std::endl;
            else
                std::cout << "1/G0 differs from that of the two-particle run by up to " << difference
                          << " times the smaller of max |Im Sigma| and max |Delta|." << std::endl;
        }
        std::cout << "Vertex at " << 2 * data.nfermionic << " fermionic and " << 2 * data.nbosonic + 1
                  << " bosonic frequencies, beta = " << data.beta << std::endl;
        // dca's self-energy is 1/g0 - 1/g; with this mu the saved self-energies follow it.
        if (!p.supplied("mu"))
            p["mu"] = mu;
        else if (std::abs(p["mu"].as<double>() - mu) > 1e-9 * (1 + std::abs(mu))) {
            std::ostringstream s;
            s.precision(10);
            s << "mu = " << p["mu"].as<double>() << " is not the chemical potential of the ctaux run, " << mu
              << ". Leave it out: it is taken from the run";
            throw std::invalid_argument(s.str());
        }
    }
    p["beta"] = in.fgrid.beta;
    if (!p.supplied("nbosonic")) {
        // all m for which the vertex has both m and -m, see check_nbosonic
        p["nbosonic"] = std::max(1, std::min(-in.bgrid.n_min, in.bgrid.n_max()) + 1);
        std::cout << "nbosonic is not given: using " << p["nbosonic"].as<int>()
                  << ", the largest number that the vertex in the input allows" << std::endl;
    }
    print_section("parameters");
    for (auto const& parameter : p) print(std::cout << parameter.first << " = ", parameter.second, true) << "\n";
    std::cout << "temperature = " << 1.0 / in.fgrid.beta << "\n" << std::endl;
    if (processes > 1) std::cout << "Running on " << processes << " MPI processes" << std::endl;

    ladder_df::check_nbosonic(in.bgrid, p["nbosonic"]);

    if (p["resume"].as<bool>()) {
        if (!std::filesystem::exists(output_file))
            throw std::runtime_error("Cannot resume: no file " + output_file);
        alps::hdf5::archive ar(output_file, "r");
        if (!ar.is_group("/df/gd")) throw std::runtime_error("Cannot resume: no /df/gd in " + output_file);
        // The dual Green's function of another model is not a starting point one would choose
        // on purpose.
        if (ar.is_data("/df/parameters/lattice")) {
            std::string old_lattice;
            double old_t = 0, old_tp = 0;
            ar["/df/parameters/lattice"] >> old_lattice;
            ar["/df/parameters/t"] >> old_t;
            ar["/df/parameters/tp"] >> old_tp;
            if (old_lattice != p["lattice"].as<std::string>() || old_t != p["t"].as<double>() ||
                old_tp != p["tp"].as<double>())
                throw std::runtime_error("Cannot resume: /df of " + output_file + " was computed for lattice " +
                                         old_lattice + ", t = " + std::to_string(old_t) + ", tp = " +
                                         std::to_string(old_tp));
        }
        std::cout << "Resuming from /df/gd of " << output_file << std::endl;
        j.gd = io::read_gk(ar, "/df/gd", in.fgrid, kmesh(lat.dim(), p["kpts"]));
        if (ar.is_data("/df/status/bs_unsummed")) ar["/df/status/bs_unsummed"] >> j.gd_cut_off;
    }
}

/// Reports what is not converged or not valid. Returns the exit code 2, with only the status saved,
/// if the results are refused, otherwise 0.
int judge(ladder_df const& df, alps::params const& p, input_sources const& sources, ladder_check const& susc)
{
    df_status const& st = df.status();
    if (!st.converged)
        std::cerr << "Warning: the dual fermion iterations did NOT converge: after " << st.iterations
                  << " iteration(s) the residual of the dual Green's function is " << st.diff << " (df_sc_cutoff = "
                  << p["df_sc_cutoff"].as<double>() << "). See /df/status/converged." << std::endl;
    if (st.acausal_points > 0)
        std::cerr << "Warning: the lattice Green's function is not causal: Im G(k, iw) > 0 at " << st.acausal_points
                  << " of the (k, w > 0) points." << std::endl;
    if (!st.ladder_valid() || !susc.valid()) {
        if (!st.finite)
            std::cerr << "Error: the result contains NaN or infinite values." << std::endl;
        if (st.divergent_points > 0 || st.bs_unsummed > 0)
            std::cerr << "Error: the ladder series diverges or was not summed: " << st.divergent_points
                      << " (W, q, channel) point(s) have a leading eigenvalue >= 1 (largest: " << st.max_eigenvalue
                      << "), and at " << st.bs_unsummed
                      << " point(s) the series could not be summed"
                      << (st.converged ? ".\n" : " in iterations that the unfinished result still depends on.\n") <<
                         "This happens close to or beyond an instability of the DMFT solution, or with eval_bs_sc "
                         "and too few n_bs_iter."
                      << std::endl;
        if (st.unchecked_points > 0)
            std::cerr << "Error: at " << st.unchecked_points
                      << " (W, q, channel) point(s) the eigenvalue solver failed, so it is unknown whether the ladder "
                         "series converges there. A larger eigenvalue_max_iter may help."
                      << std::endl;
        if (!susc.finite)
            std::cerr << "Error: the susceptibilities contain NaN or infinite values although the ladder converges. Set "
                         "save_susc=0 to save the results without them." << std::endl;
        else if (st.ladder_valid())
            std::cerr << "Error: the self-energy is valid, but the susceptibilities, which are for all bosonic "
                         "frequencies of the vertex, are not: beyond nbosonic the ladder diverges at "
                      << susc.divergent_points << " (W, q, channel) point(s) and could not be checked at "
                      << susc.unchecked_points << ". Set save_susc=0 to save the results without them." << std::endl;
        else
            std::cerr << "The result was not verified to be a ladder dual fermion solution." << std::endl;
        if (!p["allow_bs_divergence"].as<bool>()) {
            // Leave no result behind, old or new: only the status.
            alps::hdf5::archive ar(p["output"].as<std::string>(), "w");
            write_status(ar, df, p, sources, susc);
            std::cerr << "No results were saved, only /df/status. Set allow_bs_divergence=1 to save the flagged "
                         "result anyway." << std::endl;
            return 2;
        }
        std::cerr << "allow_bs_divergence is set: saving. /df/status says what is not valid; the susceptibilities are NaN "
                     "where the ladder diverges or was not checked." << std::endl;
    }
    return 0;
}

/// Seconds since the last call.
double lap()
{
    static auto last = std::chrono::steady_clock::now();
    const auto now = std::chrono::steady_clock::now();
    const std::chrono::duration<double> out = now - last;
    last = now;
    return out.count();
}

/// The calculation, on all processes. Only the root process prints and writes.
int run(job& j, process_group const& procs, double reading)
{
    alps::params& p = j.p;
    procs.broadcast(p);
    j.in.broadcast(procs);
    procs.broadcast(j.gd);
    procs.broadcast(j.gd_cut_off);

    df_parameters dp;
    dp.df_sc_mix = p["df_sc_mix"];
    dp.df_sc_cutoff = p["df_sc_cutoff"];
    dp.df_sc_iter = p["df_sc_iter"];
    dp.update_df_mixing = p["update_df_mixing"];
    dp.nbosonic = p["nbosonic"];
    dp.eval_bs_sc = p["eval_bs_sc"];
    dp.n_bs_iter = p["n_bs_iter"];
    dp.bs_mix = p["bs_mix"];
    dp.eigenvalue_max_iter = p["eigenvalue_max_iter"];
    dp.diff_file = p["diff_file"].as<std::string>();

    ladder_df df(std::move(j.in), lattice::from_name(p["lattice"].as<std::string>(), p["t"], p["tp"]), p["kpts"], procs);
    if (j.gd.size() > 0) df.set_gd(std::move(j.gd), j.gd_cut_off);

    const double starting = lap();
    const gw_type delta_update = df.run(dp);
    const double iterating = lap();
    p["run_time"] = int(1000 * iterating);

    const bool save_susc = p["save_susc"];
    ladder_check susc;
    if (save_susc) susc = df.check_ladder(df.bgrid().n_min, df.bgrid().n_max());

    std::vector<ladder_point> points; // all bosonic frequencies, spin and charge
    std::vector<Eigen::ArrayXcd> susceptibilities;
    if (save_susc && ((df.status().ladder_valid() && susc.valid()) || p["allow_bs_divergence"].as<bool>())) {
        for (int m = df.bgrid().n_min; m <= df.bgrid().n_max(); ++m)
            for (channel c : {channel::magnetic, channel::density}) points.emplace_back(m, c);
        susceptibilities = df.vertex_susceptibilities(points);
        // They are NaN where the ladder diverges or was not checked, which susc counts. Nowhere else.
        for (std::size_t i = 0; i < points.size(); ++i) {
            const Eigen::ArrayXcd eigenvalues = df.leading_eigenvalues(points[i].second, points[i].first);
            for (Eigen::Index q = 0; q < eigenvalues.size(); ++q)
                if (eigenvalues[q].real() < 1 && !std::isfinite(std::abs(susceptibilities[i][q]))) susc.finite = false;
        }
    }
    if (const int code = on_root(procs, [&] { return judge(df, p, j.sources, susc); })) return code;
    if (p["fluct_diag"].as<bool>()) df.compute_full_diag_vertex(dp);
    const double checking = lap();
    return on_root(procs, [&] {
        save(df, delta_update, susceptibilities, p, j.sources, susc);
        std::cout << "Time in s: input " << reading + starting << ", dual fermion iterations and ladder check " << iterating
                  << ", susceptibilities " << checking << ", output " << lap() << std::endl;
        return 0;
    });
}

} // namespace

int main(int argc, char* argv[])
{
    // --help, --license, --citations and --bibtex need no parameters.
    try {
        if (alps::handle_cli_information(argc, argv, "opendf", [] {
                alps::params p;
                define_parameters(p);
                p.print_help(std::cout);
            }))
            return 0;
    } catch (std::exception const& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
#ifdef ALPS_HAVE_MPI
    alps::mpi::environment environment(argc, argv);
#endif
    const process_group procs = process_group::world();
    try {
        // A mistake in the input is found by the root process, and all stop with the same exit code.
        job j;
        bool help = false;
        lap();
        const int code = on_root(procs, [&] {
            alps::params known;
            define_parameters(known);
            check_arguments(argc, argv, known);
            j.p = alps::params(argc, argv);
            define_parameters(j.p);
            help = j.p.help_requested(std::cout);
            if (help) return 0;
            // prepare() adds beta, from the input, and run() run_time to the saved parameters.
            const bool unknown = has_unknown_parameters(j.p, known, {"beta", "run_time"}, std::cerr);
            if (unknown) std::cerr << "Error: opendf does not have these parameters. See opendf --help." << std::endl;
            const bool missing = j.p.has_missing(std::cerr);
            if (!j.p.exists("lattice"))
                std::cerr << "Error: give lattice, one of " << lattice_list() << ". See opendf --help." << std::endl;
            if (unknown || missing) return 1;
            prepare(j, procs.size());
            return 0;
        });
        int stop = code != 0 || help;
        procs.broadcast(stop);
        if (stop) return code;
        return run(j, procs, lap());
    } catch (std::exception const& e) {
        std::cerr << "Error";
        if (procs.size() > 1) std::cerr << " on rank " << procs.rank();
        std::cerr << ": " << e.what() << std::endl;
#ifdef ALPS_HAVE_MPI
        // The other processes may wait for this one.
        if (procs.size() > 1) alps::mpi::environment::abort(1);
#endif
        return 1;
    }
}
