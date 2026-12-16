// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_DIRLOOP_SSE_HPP
#define ALPS_INPUT_DIRLOOP_SSE_HPP

#include <alps/parameter.h>
#include <alps/config.h>

#include <cstdint>
#include <string>

// The parameters dirloop_sse reads itself, besides alps/input/qmc.hpp.
namespace alps { namespace input {

    struct dirloop_sse_parameters {
        double epsilon;                          // EPSILON, default 0: chosen by the program
        unsigned int worms_per_sweep;            // NUMBER_OF_WORMS_PER_SWEEP, default 0: set during thermalization
        unsigned int initial_cutoff;             // INITIAL_CUTOFF of the operator string, default 10
        double worm_abort;                       // WORM_ABORT, default 0: never abandon a worm
        bool worm_weights;                       // not NO_WORMWEIGHT, default true
        std::string loop_type;                   // WHICH_LOOP_TYPE: minbounce (default), locopt or heatbath
        std::uint64_t sweeps;                    // SWEEPS, MCS or Steps, in that order; required
        std::uint64_t thermalization;            // THERMALIZATION or thermalization, default sweeps/10
        unsigned int skip;                       // SKIP: sweeps per measurement, default 1
    };

    ALPS_DECL dirloop_sse_parameters read_dirloop_sse_parameters(Parameters const & parameters);

} }

#endif
