// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_DCA_HPP
#define ALPS_INPUT_DCA_HPP

#include <alps/params.hpp>
#include <alps/config.h>

#include <string>

namespace alps { namespace input {

    // The cluster, the lattice model on it and the starting G0. The impurity
    // solver ctaux and the sigma_interpolate tools read these keys too.
    struct dca_cluster_parameters {
        // cluster
        std::string lattice;               // dca.LATTICE: name of the cluster
        std::string lattice_library;       // dca.LATTICE_LIBRARY: file that defines it
        int sites;                         // dca.SITES
        int L;                             // dca.L: lattice momenta per cluster momentum and direction
        // framework: the normal state if none is set
        bool afm_selfconsistency = false;  // dca.AFM_SELFCONSISTENCY
        bool co_selfconsistency = false;   // dca.CO_SELFCONSISTENCY
        bool nambu = false;                // sc.NAMBU
        // model
        double beta;                       // BETA
        double mu;                         // MU: the starting value with sc.ADJUST_MU
        double t;                          // t
        double tprime = 0.;                // tprime
        double U;                          // U
        double V = 0.;                     // V
        int flavors = 2;                   // FLAVORS
        int n_matsubara;                   // NMATSUBARA
        // fields; those named init are for the starting G0 only. Each is read
        // only in the frameworks that have it and is 0 in the others: h in the
        // double cells and Nambu, mu_stag in the double cells, eta in Nambu.
        double h_init = 0.;                // dca.H_INIT
        double h = 0.;                     // dca.H
        double mu_stag_init = 0.;          // dca.MU_STAG_INIT
        double mu_stag = 0.;               // dca.MU_STAG
        double eta1_init = 0.;             // dca.ETA1_INIT
        double eta2_init = 0.;             // dca.ETA2_INIT
        double eta1 = 0.;                  // dca.ETA1
        double eta2 = 0.;                  // dca.ETA2
        // starting G0
        std::string g0_omega_input;        // dca.G0_OMEGA_INPUT
        std::string initial_g0 = "FREE";   // dca.INITIAL_G0: FREE or ISOLATED, if there is no input file
    };

    // The self-consistency loop.
    struct dca_selfconsistency_parameters {
        int n_tau;                         // N: imaginary-time points of G0(tau)
        int max_it = 1000;                 // sc.MAX_IT
        double convergence = 1.e-10;       // sc.SELFCONSISTENCY_CONVERGENCE
        bool adjust_mu = false;            // sc.ADJUST_MU
        double target_density = 0.;        // sc.TARGET_DENSITY; required with, and read only with sc.ADJUST_MU
        bool spin_symmetrization = true;   // sc.SPIN_SYMMETRIZATION
        bool write_iterations = true;      // sc.WRITE_ITERATIONS
        std::string g0_omega_output;       // dca.G0_OMEGA_OUTPUT
    };

    // The external impurity solver.
    struct dca_solver_parameters {
        std::string command;                          // solver.SOLVER
        std::string infile = "alps_solver_in.h5gf";   // solver.INFILE_H5GF
        std::string outfile = "alps_solver_out.h5gf"; // solver.OUTFILE_H5GF
        double mu;                                    // MU of the first iteration
    };

    struct dca_parameters {
        dca_cluster_parameters cluster;
        dca_selfconsistency_parameters selfconsistency;
        dca_solver_parameters solver;
    };

    // Define the parameters with their types and defaults. BETA, MU, t, tprime,
    // FLAVORS and NMATSUBARA, which the cluster needs too, are defined with the
    // self-consistency loop, or by the solver that uses the cluster.
    ALPS_DECL void define_dca_cluster_parameters(params & parameters);
    ALPS_DECL void define_dca_selfconsistency_parameters(params & parameters);
    ALPS_DECL void define_dca_solver_parameters(params & parameters);
    // All of the above: every parameter the dca program reads.
    ALPS_DECL void define_dca_parameters(params & parameters);

    // Read parameters that have been defined.
    // @throws std::invalid_argument if dca.PHASE or dca.IMBALANCE, which dca no longer has, is turned on
    ALPS_DECL dca_cluster_parameters read_dca_cluster_parameters(params const & parameters);
    ALPS_DECL dca_selfconsistency_parameters read_dca_selfconsistency_parameters(params const & parameters);
    ALPS_DECL dca_solver_parameters read_dca_solver_parameters(params const & parameters);
    ALPS_DECL dca_parameters read_dca_parameters(params const & parameters);

} }

#endif
