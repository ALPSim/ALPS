// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/dirloop_sse.hpp>

namespace alps { namespace input {

    dirloop_sse_parameters read_dirloop_sse_parameters(Parameters const & p) {
        dirloop_sse_parameters result;
        result.epsilon = p.value_or_default("EPSILON", 0.0);
        result.worms_per_sweep = p.value_or_default("NUMBER_OF_WORMS_PER_SWEEP", 0);
        result.initial_cutoff = p.value_or_default("INITIAL_CUTOFF", 10);
        result.worm_abort = p.value_or_default("WORM_ABORT", 0.0);
        result.worm_weights = !p.value_or_default("NO_WORMWEIGHT", false);
        result.loop_type = static_cast<std::string>(p.value_or_default("WHICH_LOOP_TYPE", "minbounce"));
        if (p.defined("SWEEPS"))
            result.sweeps = static_cast<std::uint64_t>(p["SWEEPS"]);
        else if (p.defined("MCS"))
            result.sweeps = static_cast<std::uint64_t>(p["MCS"]);
        else
            result.sweeps = static_cast<std::uint64_t>(p["Steps"]);
        if (p.defined("THERMALIZATION"))
            result.thermalization = static_cast<std::uint64_t>(p["THERMALIZATION"]);
        else if (p.defined("thermalization"))
            result.thermalization = static_cast<std::uint64_t>(p["thermalization"]);
        else
            result.thermalization = result.sweeps / 10;
        result.skip = p.value_or_default("SKIP", 1);
        return result;
    }

} }
