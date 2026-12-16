// Copyright (C) 2005-2026 by Emanuel Gull
// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/dca.hpp>

#include <stdexcept>

namespace alps { namespace input {

    namespace {

        // dca.PHASE never took effect (the dispersion was set up before the phases),
        // and dca.IMBALANCE was averaged away by sc.SPIN_SYMMETRIZATION. Both were
        // removed; refuse parameter files that still turn them on rather than run
        // something else than they ask for.
        void reject_removed_parameters(params const & p) {
            for (char const * name : {"dca.PHASE", "dca.IMBALANCE"}) {
                if (!p.supplied(name)) continue;
                params check(p);
                check.define<bool>(name, false, "removed");
                if (check[name].as<bool>())
                    throw std::invalid_argument(std::string(name) + " was removed from dca; remove it from the parameter file.");
            }
        }

    }

    void define_dca_cluster_parameters(params & p) {
        p.define<std::string>("dca.LATTICE", "name of the cluster");
        p.define<std::string>("dca.LATTICE_LIBRARY", "name of the xml cluster definition file");
        p.define<bool>("dca.AFM_SELFCONSISTENCY", false, "Use the AFM double unit cell framework");
        p.define<bool>("dca.CO_SELFCONSISTENCY", false, "Use the charge order double unit cell framework.");
        p.define<int>("dca.SITES",  "number of cluster sites");
        p.define<int>("dca.L", "linear discretization of cluster k-point integration (even, Simpson's rule)");
        p.define<bool>("sc.NAMBU", false, "set to true to simulate in nambu space.");
        p.define<double>("dca.ETA1_INIT", 0, "d-wave initial bias field eta1");
        p.define<double>("dca.ETA2_INIT", 0, "d-wave initial bias field eta2");
        p.define<double>("dca.ETA1", 0, "d-wave bias field eta1");
        p.define<double>("dca.ETA2", 0, "d-wave bias field eta2");
        p.define<double>("dca.H_INIT", 0, "initial staggered magnetic field. Will be turned off after 1st iteration");
        p.define<double>("dca.H", 0, "staggered magnetic field");
        p.define<double>("dca.MU_STAG_INIT", 0, "initial staggered chemical potential (for charge order). Will be turned off after 1st iteration");
        p.define<double>("dca.MU_STAG", 0, "staggered chemical potential (for charge order)");
        p.define<double>("U", "Interaction strength. This is used to attach the interacting tail");
        p.define<double>("V", 0, "nearest-neighbor Interaction strength. This is used to attach the interacting tail in the case of non-local interactions");
        p.define<std::string>("dca.G0_OMEGA_INPUT", "Location of the input G0 file");
        p.define<std::string>("dca.G0_OMEGA_OUTPUT", "Location of the output G0 file for continuing iterations");
        p.define<std::string>("dca.INITIAL_G0", "FREE", "choose ISOLATED or FREE for initial G0s");
    }

    void define_dca_selfconsistency_parameters(params & p) {
        p.define<int>("N", "Number of imaginary time discretization points");
        p.define<int>("NMATSUBARA", "Number of matsubara frequency discretization points");
        p.define<int>("FLAVORS", 2, "Number of spins or (diagonal) orbitals");
        p.define<double>("BETA", "Inverse temperature");
        p.define<double>("MU", "Chemical Potential");
        p.define<double>("t", "Nearest-neighbor hopping");
        p.define<double>("tprime", 0., "Next-nearest-neighbor hopping");

        p.define<double>("sc.SELFCONSISTENCY_CONVERGENCE", 1.e-10, "Difference in Green's function at which the iteration is converged");
        p.define<int>("sc.MAX_IT", 1000, "Maximum number of DCA iterations");
        p.define<bool>("sc.ADJUST_MU", false, "set to true to find target density, rather than run for fixed mu");
        p.define<double>("sc.TARGET_DENSITY", "desired target density, see also sc.ADJUST_MU");
        p.define<bool>("sc.SPIN_SYMMETRIZATION", true, "symmetrize 'up' and 'down' spins after each solver call.");
        p.define<bool>("sc.WRITE_ITERATIONS", true, "write the Green's functions and self-energies of each iteration to text files and Greens_<n>.h5");
    }

    void define_dca_solver_parameters(params & p) {
        p.define<std::string>("solver.SOLVER", "path to the solver executable");
        p.define<std::string>("solver.INFILE_H5GF", "alps_solver_in.h5gf","Filename for temporary file");
        p.define<std::string>("solver.OUTFILE_H5GF", "alps_solver_out.h5gf","Filename for temporary file");
    }

    void define_dca_parameters(params & p) {
        define_dca_selfconsistency_parameters(p);
        define_dca_solver_parameters(p);
        define_dca_cluster_parameters(p);
    }

    dca_cluster_parameters read_dca_cluster_parameters(params const & p) {
        reject_removed_parameters(p);
        dca_cluster_parameters result;
        result.lattice = p["dca.LATTICE"].as<std::string>();
        result.lattice_library = p["dca.LATTICE_LIBRARY"].as<std::string>();
        result.L = p["dca.L"];
        result.sites = p["dca.SITES"];
        result.afm_selfconsistency = p["dca.AFM_SELFCONSISTENCY"];
        result.co_selfconsistency = p["dca.CO_SELFCONSISTENCY"];
        result.nambu = p["sc.NAMBU"];
        result.mu = p["MU"];
        result.t = p["t"];
        result.tprime = p["tprime"];
        result.beta = p["BETA"];
        result.U = p["U"];
        result.V = p["V"];
        result.flavors = p["FLAVORS"];
        result.n_matsubara = p["NMATSUBARA"];
        result.g0_omega_input = p["dca.G0_OMEGA_INPUT"].as<std::string>();
        result.initial_g0 = p["dca.INITIAL_G0"].as<std::string>();
        bool const double_cell = result.afm_selfconsistency || result.co_selfconsistency;
        if (result.nambu || double_cell) {
            result.h_init = p["dca.H_INIT"];
            result.h = p["dca.H"];
        }
        if (result.nambu) {
            result.eta1_init = p["dca.ETA1_INIT"];
            result.eta2_init = p["dca.ETA2_INIT"];
            result.eta1 = p["dca.ETA1"];
            result.eta2 = p["dca.ETA2"];
        } else if (double_cell) {
            result.mu_stag_init = p["dca.MU_STAG_INIT"];
            result.mu_stag = p["dca.MU_STAG"];
        }
        return result;
    }

    dca_selfconsistency_parameters read_dca_selfconsistency_parameters(params const & p) {
        dca_selfconsistency_parameters result;
        result.n_tau = p["N"];
        result.spin_symmetrization = p["sc.SPIN_SYMMETRIZATION"];
        result.max_it = p["sc.MAX_IT"];
        result.adjust_mu = p["sc.ADJUST_MU"];
        if (result.adjust_mu) result.target_density = p["sc.TARGET_DENSITY"];
        result.convergence = p["sc.SELFCONSISTENCY_CONVERGENCE"];
        result.g0_omega_output = p["dca.G0_OMEGA_OUTPUT"].as<std::string>();
        result.write_iterations = p["sc.WRITE_ITERATIONS"];
        return result;
    }

    dca_solver_parameters read_dca_solver_parameters(params const & p) {
        dca_solver_parameters result;
        result.command = p["solver.SOLVER"].as<std::string>();
        result.infile = p["solver.INFILE_H5GF"].as<std::string>();
        result.outfile = p["solver.OUTFILE_H5GF"].as<std::string>();
        result.mu = p["MU"];
        return result;
    }

    dca_parameters read_dca_parameters(params const & p) {
        dca_parameters result;
        result.cluster = read_dca_cluster_parameters(p);
        result.solver = read_dca_solver_parameters(p);
        result.selfconsistency = read_dca_selfconsistency_parameters(p);
        return result;
    }

} }
