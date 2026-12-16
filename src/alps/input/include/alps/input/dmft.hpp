// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_DMFT_HPP
#define ALPS_INPUT_DMFT_HPP

#include <alps/input/impurity.hpp>
#include <alps/config.h>

#include <iosfwd>
#include <optional>
#include <string>
#include <vector>

namespace alps { namespace input {

    // Defines every parameter the dmft self-consistency program reads itself,
    // with its type and default. The impurity solver's own are defined by
    // define_hirschfye_parameters and define_dmft_ctint_parameters for the
    // built-in solvers; external solvers define and check theirs.
    // @throws std::invalid_argument for ATOMIC, which dmft no longer supports
    ALPS_DECL void define_dmft_parameters(params & parameters);

    // The values of the parameters define_dmft_parameters defined. MU of
    // impurity_parameters is required. The program changes h (H_INIT in the
    // first iteration), eps and epssq (from the band structure, where not
    // given) and sc_write_delta (set for the hybridization solvers).
    struct dmft_parameters : impurity_parameters {
        // self-consistency loop
        std::string solver;                      // SOLVER: "Hirsch-Fye", "Interaction Expansion" or an executable
        std::string solver_program;              // the file name of SOLVER, without its directory
        std::string basename;                    // BASENAME: set by dmft to the name of the input file
        bool cluster_loop;                       // CLUSTER_LOOP is given (not supported)
        bool omega_loop;                         // OMEGA_LOOP, default false: loop in imaginary time
        int n_tau;                               // N
        int n_matsubara;                         // NMATSUBARA; optional with G0TAU_INPUT in the imaginary-time loop, then 0
        double converged;                        // CONVERGED: largest change for convergence
        int max_it;                              // MAX_IT, default 1000
        double relax_rate;                       // RELAX_RATE, default 1
        bool symmetrization;                     // SYMMETRIZATION: average the spins
        bool antiferromagnet;                    // ANTIFERROMAGNET, default false
        std::optional<double> h_init;            // H_INIT: H in the first iteration
        bool semicircle_hilbert;                 // SEMICIRCLE_HILBERT, default false
        // initial and final G0; the empty string: not given
        bool insulating;                         // INSULATING, default false: start from the atomic limit
        std::string g0_tau_input;                // G0TAU_INPUT: read the initial G0
        std::string g0_omega_input;              // G0OMEGA_INPUT
        std::optional<std::string> initial_g0_tau_output;   // G0TAU_input: write the initial G0
        std::optional<std::string> initial_g0_omega_output; // G0OMEGA_input
        std::string g0_tau_output;               // G0TAU_output, default "G0tau_output": write the last G0
        std::string g0_omega_output;             // G0OMEGA_output, default "G0omega_output"
        // band structure: DOSFILE, else TWODBS, else the semicircular DOS
        std::optional<std::string> dosfile;      // DOSFILE: file with the density of states
        std::optional<std::string> twodbs;       // TWODBS: "hexagonal", or any other text for the square lattice
        double t;                                // t, default 1 (lattices; required for the semicircular DOS)
        std::vector<double> t_band;              // t<b>, else t: hopping of flavors 2b and 2b+1 (semicircular DOS)
        double tprime;                           // tprime, default 0
        int L;                                   // L, default 128: k-points per direction
        // external solver
        bool sc_write_delta;                     // SC_WRITE_DELTA, default false: pass the hybridization function
        std::optional<std::string> tmpname;      // TMPNAME: base name of the solver's input and output files
        std::optional<std::string> ret_int_k;    // cthyb.RET_INT_K, else RET_INT_K: file with the retarded interaction
        bool k_in_hdf5;                          // cthyb.K_IN_HDF5, else K_IN_HDF5, default false
        // ct-hyb-segment counts single updates, the other solvers N_MEAS
        unsigned long n_meas;                    // N_MEAS, required for ct-hyb-segment, else 0
        std::optional<unsigned long> sweeps;         // SWEEPS (ct-hyb-segment)
        std::optional<unsigned long> thermalization; // THERMALIZATION (ct-hyb-segment)
    };

    // Reads parameters on which define_dmft_parameters has been called.
    ALPS_DECL dmft_parameters read_dmft_parameters(params const & parameters);

    // The options of ct-hyb-segment that dmft accepts without their "cthyb."
    // prefix and passes on with it.
    ALPS_DECL std::vector<std::string> const & cthyb_segment_options();

    // Whether parameters are supplied that neither dmft nor the impurity
    // solver defines; prints them as alps::params::has_unused does. Solvers
    // are known by the name of their executable: hybridization, ct-hyb-segment,
    // interaction and hirschfye. For any other dmft cannot tell, and reports
    // nothing.
    ALPS_DECL bool dmft_has_unused_parameters(params const & parameters, dmft_parameters const & input,
                                              std::ostream & out);

} }

#endif
