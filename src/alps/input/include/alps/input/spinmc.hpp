// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_SPINMC_HPP
#define ALPS_INPUT_SPINMC_HPP

#include <alps/parameter.h>
#include <alps/config.h>

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

// The parameters spinmc and spinmc_evaluate read themselves. The lattice is
// read by the lattice library.
//
// In TOML input (alps/input/toml.hpp, solver = "spinmc") the parameters
// have these labels:
//
//   [lattice]       name = LATTICE, library = LATTICE_LIBRARY
//   [model]         name = MODEL, convention = CONVENTION
//   [monte_carlo]   temperature = T, beta, sweeps = SWEEPS,
//                   thermalization = THERMALIZATION, update = UPDATE,
//                   seed = SEED, base_seed = BASESEED,
//                   print_sweeps = PRINT_SWEEPS, error_variable =
//                   ERROR_VARIABLE, error_limit = ERROR_LIMIT
//
// The lattice's parameters (L, W, ...) go in [lattice.parameters], and q, h,
// g, the spins S and the couplings J and D in [model.parameters], under
// their own names.
//
// The field h and the matrices J and D stay text: one or more numbers or
// expressions separated by spaces, which the program evaluates with the full
// parameters for the number of spin components of the model.
namespace alps { namespace input {

    // What spinmc chooses the spin and matrix types by.
    struct spinmc_model_parameters {
        std::string model;                       // MODEL, required
        int q;                                   // q, required for MODEL "Potts" and read only there
        std::optional<std::string> field;        // h
        std::optional<std::string> coupling;     // J
        std::optional<std::string> anisotropy;   // D
        // the ones given of J, J', J0 to J3, D, D' and D0 to D3
        std::vector<std::string> matrices;
    };

    ALPS_DECL spinmc_model_parameters read_spinmc_model_parameters(Parameters const & parameters);

    // What a spinmc run reads besides the spins and couplings.
    struct spinmc_parameters {
        double beta;                             // beta, or 1/T; setting both is an error
        std::uint64_t sweeps;                    // SWEEPS, required
        std::optional<std::string> field;        // h; no field if unset
        std::uint64_t thermalization;            // THERMALIZATION, default SWEEPS/10
        bool quantum_convention;                 // CONVENTION is "quantum", default false
        double g;                                // g, default 1
        int print_sweeps;                        // PRINT_SWEEPS, default 0: do not print the spins
        std::string update;                      // UPDATE: "cluster" or "local"; empty (default) to let the program choose
        // The run also ends once the error of ERROR_VARIABLE is ERROR_LIMIT.
        // Set only if both keys are given.
        std::optional<std::string> error_variable; // ERROR_VARIABLE
        double error_limit;                      // ERROR_LIMIT
    };

    ALPS_DECL spinmc_parameters read_spinmc_parameters(Parameters const & parameters);

    // The spins on the sites of one type t.
    struct spinmc_site_parameters {
        double spin;                             // St, or S; default 1, or 1/2 with CONVENTION "quantum"
        // Dt, D' for t = 1, or D; none if unset. Setting both D' and D1 is an error.
        std::optional<std::string> anisotropy;
    };

    ALPS_DECL spinmc_site_parameters read_spinmc_site_parameters(Parameters const & parameters, int site_type);

    // The coupling on the bonds of one type t: Jt, J' for t = 1, or J
    // (default 1.0). Setting both J' and J1 is an error.
    ALPS_DECL std::string read_spinmc_coupling(Parameters const & parameters, int bond_type);

    // The inverse temperature spinmc_evaluate uses: beta, or 1/T.
    ALPS_DECL double read_spinmc_evaluate_beta(Parameters const & parameters);

} }

#endif
