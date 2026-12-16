// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_DMFT_CTINT_HPP
#define ALPS_INPUT_DMFT_CTINT_HPP

#include <alps/input/impurity.hpp>
#include <alps/parameter.h>
#include <alps/config.h>

#include <cstdint>
#include <optional>
#include <string>

namespace alps { namespace input {

    // Defines every parameter the interaction-expansion (CT-INT) solver built
    // into dmft (SOLVER = "Interaction Expansion") reads, with its type and
    // default. The interaction program has its own, in alps/input/ctint.hpp:
    // other names for the sizes, and a required MAX_TIME.
    ALPS_DECL void define_dmft_ctint_parameters(params & parameters);

    // The values of the parameters define_dmft_ctint_parameters defined. MU
    // and U of impurity_parameters are required.
    struct dmft_ctint_parameters : impurity_parameters {
        unsigned int max_order;                  // MAX_ORDER, default 2048
        unsigned int n_matsubara;                // NMATSUBARA
        unsigned int n_matsubara_measurements;   // NMATSUBARA_MEASUREMENTS, default NMATSUBARA
        unsigned int n_tau;                      // N
        unsigned int n_self;                     // NSELF, default 10 N
        std::uint64_t sweeps;                    // SWEEPS times SWEEP_MULTIPLICATOR (default 1)
        unsigned int thermalization;             // THERMALIZATION
        unsigned int nruns;                      // NRUNS, default 1
        int max_time;                            // MAX_TIME in seconds, default 86400
        double alpha;                            // ALPHA: shift of the auxiliary field
        unsigned int recalc_period;              // RECALC_PERIOD, default 5000
        unsigned int measurement_period;         // MEASUREMENT_PERIOD, default 200
        unsigned int convergence_check_period;   // CONVERGENCE_CHECK_PERIOD, default RECALC_PERIOD
        double almost_zero;                      // ALMOSTZERO, default 1e-16
        int seed;                                // SEED, default 0
        bool histogram_measurement;              // HISTOGRAM_MEASUREMENT, default false
        unsigned int tau_discretization_for_exp; // TAU_DISCRETIZATION_FOR_EXP; default 0: exp(i omega tau) on the fly
        bool compacted_measurements;             // GET_COMPACTED_MEASUREMENTS, default true
        std::optional<std::string> checkpoint;   // CHECKPOINT: write a checkpoint to CHECKPOINT.xml
    };

    // Reads parameters on which define_dmft_ctint_parameters has been called.
    ALPS_DECL dmft_ctint_parameters read_dmft_ctint_parameters(params const & parameters);

    // Defines and reads the parameters the scheduler gives its runs and tasks.
    // @throws std::invalid_argument if a required parameter is missing
    ALPS_DECL dmft_ctint_parameters read_dmft_ctint_parameters(Parameters const & parameters);

} }

#endif
