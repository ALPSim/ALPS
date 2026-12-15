// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/worm.hpp>

#include <alps/expression.h>

#include <stdexcept>

namespace alps { namespace input {

    worm_parameters read_worm_parameters(Parameters const & p) {
        if (p.defined("MIN_NUMBER") || p.defined("MAX_NUMBER"))
            throw std::runtime_error(
                "MIN_NUMBER and MAX_NUMBER have no effect in the worm application: it does not "
                "restrict the particle number to a range. Remove them; to measure at one "
                "particle number, set RESTRICT_MEASUREMENTS[N] or NUMBER_OF_PARTICLES.");
        worm_parameters result;
        result.adjust_parameter = static_cast<std::string>(p.value_or_default("ADJUST", "mu"));
        result.eta = p.value_or_default("eta", 1.);
        result.thermalization = p.required_value("THERMALIZATION");
        result.skip = p.value_or_default("SKIP", 1);
        result.chain_kappa = p.value_or_default("CHAIN_KAPPA", false);
        result.worms_per_kink = p.value_or_default("WORMS_PER_KINK", 1);
        result.nonlocal = p.value_or_default("NONLOCAL", true);
        result.use_1D_stiffness = p.value_or_default("USE_1D_STIFFNESS", false);
        if (p.defined("NUMBER_OF_PARTICLES"))
            result.number_of_particles = static_cast<int>(p["NUMBER_OF_PARTICLES"]);
        return result;
    }

    double read_worm_sweeps(Parameters const & p) {
        return p.required_value("SWEEPS");
    }

    double read_worm_correction(Parameters const & p) {
        // a missing CORRECTION fails as a value that is not a number
        return p.value_or_default("CORRECTION", "");
    }

    worm_evaluate_parameters read_worm_evaluate_parameters(Parameters const & p) {
        worm_evaluate_parameters result;
        result.beta = p.defined("beta") ? evaluate<double>("beta", p) : 1. / evaluate<double>("T", p);
        result.L = static_cast<int>(evaluate<double>("L", p));
        result.use_1D_stiffness = p.value_or_default("USE_1D_STIFFNESS", false);
        return result;
    }

} }
