// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/dmft.hpp>
#include <alps/input/ctint.hpp>
#include <alps/input/hirschfye.hpp>
#include <alps/input/hybridization.hpp>

#include "define_if_supplied.hpp"

#include <filesystem>
#include <ostream>
#include <stdexcept>

namespace alps { namespace input {

    namespace {

        std::string program_name(std::string const & solver) {
            return std::filesystem::path(solver).filename().string();
        }

        bool is_true(params const & p, std::string const & name) {
            return p.exists(name) && p[name].as<bool>();
        }

        std::string string_or_empty(params const & p, std::string const & name) {
            return p.exists(name) ? p[name].as<std::string>() : std::string();
        }

        std::optional<std::string> optional_string(params const & p, std::string const & name) {
            return p.exists(name) ? std::optional<std::string>(p[name].as<std::string>()) : std::nullopt;
        }

        std::optional<unsigned long> optional_count(params const & p, std::string const & name) {
            return p.exists(name) ? std::optional<unsigned long>(p[name].as<unsigned long>()) : std::nullopt;
        }

        // Defines the parameters of ct-hyb-segment, under its names and the
        // ones dmft translates, if they are supplied. The keys that
        // prepare_parms_for_cthyb_segment overwrites (Uprime, cthyb.J, MU_VECTOR,
        // MU_IN_HDF5, UMATRIX_IN_HDF5, cthyb.DELTA, cthyb.DELTA_IN_HDF5,
        // cthyb.DMFT_FRAMEWORK) are left out, so a value given for them is reported.
        void define_cthyb_segment_names(params & p) {
            std::string const description = "read by ct-hyb-segment";
            for (std::string const & option : cthyb_segment_options()) {
                define_if_supplied<std::string>(p, option, description);
                define_if_supplied<std::string>(p, "cthyb." + option, description);
            }
            for (char const * name : {
                    "SWEEPS", "THERMALIZATION", "cthyb.SWEEPS", "cthyb.THERMALIZATION",
                    "MAX_TIME", "VERBOSE", "SEED", "solver.OUTFILE_H5GF", "solver.INFILE_H5GF"})
                define_if_supplied<std::string>(p, name, description);
        }

    }

    std::vector<std::string> const & cthyb_segment_options() {
        static std::vector<std::string> const options = {
            "N_MEAS", "N_HISTOGRAM_ORDERS", "N_LEGENDRE",
            "N_W", "N_w2", "N_nn", "MEASURE_freq", "MEASURE_time", "MEASURE_legendre",
            "MEASURE_g2w", "MEASURE_h2w", "MEASURE_nn", "MEASURE_nnt", "MEASURE_nnw",
            "MEASURE_sector_statistics", "COMPUTE_VERTEX", "SPINFLIP", "GLOBALFLIP",
            "ACCURATE_COVARIANCE", "TEXT_OUTPUT", "RET_INT_K", "K_IN_HDF5", "BASEPATH"};
        return options;
    }

    void define_dmft_parameters(params & p) {
        // ATOMIC made the interaction-expansion solver (the built-in one, or the
        // interaction program as an external solver) sample the atomic limit and
        // ignore the bath in every iteration, while the loop built the self-energy
        // and the next bath from the bath G0 (#347). Other solvers ignored it. It
        // is no longer supported, in either loop or with any solver.
        if (p.supplied("ATOMIC"))
            throw std::invalid_argument("dmft no longer supports ATOMIC. With the interaction-expansion "
                                        "solver (SOLVER = \"Interaction Expansion\" or the interaction "
                                        "program) it made the solver ignore the bath in every iteration "
                                        "(#347); other solvers ignored it. Remove ATOMIC from the "
                                        "parameter file.");

        // self-consistency loop
        p.define<std::string>("SOLVER", "impurity solver: \"Hirsch-Fye\", \"Interaction Expansion\" or the path of an external solver");
        p.define<std::string>("BASENAME", "base name of the result files, set by the program");
        p.define<bool>("OMEGA_LOOP", false, "run the self-consistency loop on Matsubara frequencies instead of in imaginary time");
        p.define<double>("BETA", "inverse temperature");
        p.define<double>("MU", "chemical potential, measured from half filling");
        p.define<double>("H", 0., "magnetic field");
        define_if_supplied<std::string>(p, "CLUSTER_LOOP", "not supported by dmft");
        define_if_supplied<double>(p, "H_INIT", "magnetic field of the first iteration; H by default");
        p.define<int>("FLAVORS", 2, "number of flavors");
        p.define<int>("SITES", 1, "number of sites");
        p.define<int>("N", "number of imaginary-time slices");
        p.define<double>("CONVERGED", "largest change of the Green's function in the last iteration");
        p.define<int>("MAX_IT", 1000, "maximum number of iterations");
        p.define<double>("RELAX_RATE", 1., "weight of the new G0 in the next iteration");
        p.define<bool>("SYMMETRIZATION", "average the Green's functions of the two spins");
        p.define<bool>("ANTIFERROMAGNET", false, "allow Neel order");
        p.define<bool>("SEMICIRCLE_HILBERT", false, "use the Bethe-lattice condition instead of the Hilbert transform");
        // initial and final G0
        p.define<bool>("INSULATING", false, "start from the atomic limit");
        p.define<std::string>("G0TAU_INPUT", "", "file with the initial G0 in imaginary time");
        p.define<std::string>("G0OMEGA_INPUT", "", "file with the initial G0 on Matsubara frequencies");
        define_if_supplied<std::string>(p, "G0TAU_input", "file to which the initial G0 is written in imaginary time");
        define_if_supplied<std::string>(p, "G0OMEGA_input", "file to which the initial G0 is written on Matsubara frequencies");
        p.define<std::string>("G0TAU_output", "G0tau_output", "file to which the last G0 is written in imaginary time");
        p.define<std::string>("G0OMEGA_output", "G0omega_output", "file to which the last G0 is written on Matsubara frequencies");
        bool const omega_loop = is_true(p, "OMEGA_LOOP");
        if (omega_loop || p["G0TAU_INPUT"].as<std::string>().empty())
            p.define<int>("NMATSUBARA", "number of Matsubara frequencies");
        else
            define_if_supplied<int>(p, "NMATSUBARA", "number of Matsubara frequencies");
        // band structure
        define_if_supplied<std::string>(p, "DOSFILE", "file with the density of states");
        define_if_supplied<std::string>(p, "TWODBS", "integrate over the Brillouin zone of the hexagonal or (any other value) the square lattice");
        p.define<double>("tprime", 0., "next-nearest-neighbor hopping of the square lattice");
        p.define<int>("L", 128, "number of k-points in each direction");
        int const bands = (p.exists("FLAVORS") ? p["FLAVORS"].as<int>() : 0) / 2;
        bool all_bands_given = true;
        for (int b = 0; b < bands; ++b) {
            std::string const t_b = "t" + std::to_string(b);
            define_if_supplied<double>(p, t_b, "hopping of flavors 2b and 2b+1 for the semicircular density of states; t by default");
            all_bands_given = all_bands_given && p.supplied(t_b);
        }
        bool const semicircle = (omega_loop && is_true(p, "SEMICIRCLE_HILBERT"))
            || (!p.supplied("DOSFILE") && !p.supplied("TWODBS"));
        if (semicircle && !all_bands_given)
            p.define<double>("t", "nearest-neighbor hopping");
        else
            p.define<double>("t", 1., "nearest-neighbor hopping");
        define_impurity_parameters(p);
        // U_matrix and the Fourier transformers say when they need it
        define_if_supplied<double>(p, "U", "on-site interaction; needed unless the solver gets U_MATRIX or returns G on Matsubara frequencies");
        // external solver
        p.define<bool>("SC_WRITE_DELTA", false, "pass the hybridization function to the solver");
        define_if_supplied<std::string>(p, "TMPNAME", "base name of the solver's input and output files");
        for (char const * name : {"cthyb.RET_INT_K", "RET_INT_K"})
            define_if_supplied<std::string>(p, name, "file with the retarded interaction K(tau)");
        for (char const * name : {"cthyb.K_IN_HDF5", "K_IN_HDF5"})
            define_if_supplied<bool>(p, name, "read RET_INT_K from an HDF5 file");
        if (program_name(string_or_empty(p, "SOLVER")) == "ct-hyb-segment") {
            p.define<unsigned long>("N_MEAS", "number of updates between measurements");
            define_if_supplied<unsigned long>(p, "SWEEPS", "number of sweeps of N_MEAS updates; cthyb.SWEEPS counts updates");
            define_if_supplied<unsigned long>(p, "THERMALIZATION", "number of thermalization sweeps of N_MEAS updates; cthyb.THERMALIZATION counts updates");
        }
    }

    dmft_parameters read_dmft_parameters(params const & p) {
        dmft_parameters result;
        static_cast<impurity_parameters &>(result) = read_impurity_parameters(p);
        result.solver = p["SOLVER"].as<std::string>();
        result.solver_program = program_name(result.solver);
        result.basename = p["BASENAME"].as<std::string>();
        result.cluster_loop = p.exists("CLUSTER_LOOP");
        result.omega_loop = p["OMEGA_LOOP"].as<bool>();
        result.n_tau = p["N"].as<int>();
        result.n_matsubara = p.exists("NMATSUBARA") ? p["NMATSUBARA"].as<int>() : 0;
        result.converged = p["CONVERGED"].as<double>();
        result.max_it = p["MAX_IT"].as<int>();
        result.relax_rate = p["RELAX_RATE"].as<double>();
        result.symmetrization = p["SYMMETRIZATION"].as<bool>();
        result.antiferromagnet = p["ANTIFERROMAGNET"].as<bool>();
        if (p.exists("H_INIT"))
            result.h_init = p["H_INIT"].as<double>();
        result.semicircle_hilbert = p["SEMICIRCLE_HILBERT"].as<bool>();
        result.insulating = p["INSULATING"].as<bool>();
        result.g0_tau_input = p["G0TAU_INPUT"].as<std::string>();
        result.g0_omega_input = p["G0OMEGA_INPUT"].as<std::string>();
        result.initial_g0_tau_output = optional_string(p, "G0TAU_input");
        result.initial_g0_omega_output = optional_string(p, "G0OMEGA_input");
        result.g0_tau_output = p["G0TAU_output"].as<std::string>();
        result.g0_omega_output = p["G0OMEGA_output"].as<std::string>();
        result.dosfile = optional_string(p, "DOSFILE");
        result.twodbs = optional_string(p, "TWODBS");
        // not given: t0, t1, ... replace it for the semicircular DOS
        result.t = p.exists("t") ? p["t"].as<double>() : 1.;
        for (int b = 0; b < result.flavors / 2; ++b) {
            std::string const t_b = "t" + std::to_string(b);
            result.t_band.push_back(p.exists(t_b) ? p[t_b].as<double>() : result.t);
        }
        result.tprime = p["tprime"].as<double>();
        result.L = p["L"].as<int>();
        result.sc_write_delta = p["SC_WRITE_DELTA"].as<bool>();
        result.tmpname = optional_string(p, "TMPNAME");
        result.ret_int_k = optional_string(p, p.exists("cthyb.RET_INT_K") ? "cthyb.RET_INT_K" : "RET_INT_K");
        result.k_in_hdf5 = is_true(p, p.exists("cthyb.K_IN_HDF5") ? "cthyb.K_IN_HDF5" : "K_IN_HDF5");
        bool const segment = result.solver_program == "ct-hyb-segment";
        result.n_meas = segment ? p["N_MEAS"].as<unsigned long>() : 0;
        if (segment) {
            result.sweeps = optional_count(p, "SWEEPS");
            result.thermalization = optional_count(p, "THERMALIZATION");
        }
        return result;
    }

    bool dmft_has_unused_parameters(params const & p, dmft_parameters const & input, std::ostream & out) {
        // what dmft does not define is left to the solver
        params rest;
        for (auto const & supplied : p.supplied_text())
            if (!p.defined(supplied.first))
                rest.supply(supplied.first, supplied.second);
        if (input.solver == "Hirsch-Fye" || input.solver == "Interaction Expansion")
            return rest.has_unused(out); // p has the built-in solver's parameters
        if (input.solver_program == "hirschfye")
            define_hirschfye_parameters(rest);
        else {
            // alps::mcbase defines it for the other solvers
            define_if_supplied<std::string>(rest, "SEED", "seed of the random number generator");
        }
        if (input.solver_program == "hybridization")
            define_hybridization_parameters(rest);
        else if (input.solver_program == "interaction")
            define_ctint_parameters(rest);
        else if (input.solver_program == "ct-hyb-segment")
            define_cthyb_segment_names(rest);
        else if (input.solver_program != "hirschfye")
            return false;
        params unknown;
        for (auto const & supplied : rest.supplied_text())
            if (!rest.defined(supplied.first))
                unknown.supply(supplied.first, supplied.second);
        return unknown.has_unused(out);
    }

} }
