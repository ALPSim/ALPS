// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_WORM_HPP
#define ALPS_INPUT_WORM_HPP

#include <alps/parameter.h>
#include <alps/config.h>

#include <optional>
#include <string>

// The parameters worm and worm_evaluate read themselves; worm also reads
// alps/input/qmc.hpp.
namespace alps { namespace input {

    struct worm_parameters {
        // ADJUST, default mu: the model parameter that is adjusted to reach
        // NUMBER_OF_PARTICLES
        std::string adjust_parameter;
        int min_number;                          // MIN_NUMBER, default 0
        int max_number;                          // MAX_NUMBER, default MIN_NUMBER-1
        double eta;                              // eta in units of beta, default 1
        int thermalization;                      // THERMALIZATION in sweeps, required
        int skip;                                // SKIP: sweeps per measurement, default 1
        bool chain_kappa;                        // CHAIN_KAPPA, default false
        int worms_per_kink;                      // WORMS_PER_KINK, default 1
        bool nonlocal;                           // NONLOCAL, default true
        bool use_1D_stiffness;                   // USE_1D_STIFFNESS, default false
        // NUMBER_OF_PARTICLES: measure only at this particle number;
        // unset, the simulation is grand canonical
        std::optional<int> number_of_particles;
    };

    ALPS_DECL worm_parameters read_worm_parameters(Parameters const & parameters);

    // SWEEPS, required: the sweeps after thermalization. Read only once the
    // run is thermalized.
    ALPS_DECL double read_worm_sweeps(Parameters const & parameters);

    // CORRECTION, required: the step of the adjustment to NUMBER_OF_PARTICLES.
    // Read only when the adjustment runs.
    ALPS_DECL double read_worm_correction(Parameters const & parameters);

    struct worm_evaluate_parameters {
        double beta;                             // beta, or 1/T; required
        int L;                                   // L, the length in the 1D stiffness; required
        bool use_1D_stiffness;                   // USE_1D_STIFFNESS, default false
    };

    ALPS_DECL worm_evaluate_parameters read_worm_evaluate_parameters(Parameters const & parameters);

} }

#endif
