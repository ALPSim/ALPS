// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/qmc.hpp>

#include <alps/expression.h>

namespace alps { namespace input {

    namespace {

        double read_beta(Parameters const & p) {
            if (p.defined("Beta")) return evaluate<double>(p["Beta"], p);
            if (p.defined("beta")) return evaluate<double>(p["beta"], p);
            if (p.defined("BETA")) return evaluate<double>(p["BETA"], p);
            if (p.defined("T")) return 1. / evaluate<double>(p["T"], p);
            if (p.defined("TEMPERATURE")) return 1. / evaluate<double>(p["TEMPERATURE"], p);
            return 1. / evaluate<double>(p["temperature"], p);
        }

    }

    qmc_parameters read_qmc_parameters(Parameters const & p) {
        qmc_parameters result;
        result.beta = read_beta(p);
        result.measure_site_type_density = p.value_or_default("MEASURE[Site Type Density]", false);
        result.measure_correlations = p.value_or_default("MEASURE[Correlations]", false);
        result.measure_structure_factor = p.value_or_default("MEASURE[Structure Factor]", false);
        result.measure_green_function = p.value_or_default("MEASURE[Green Function]", false);
        result.measure_bond_type_stiffness = p.value_or_default("MEASURE[Bond Type Stiffness]", false);
        result.measure_CBS_order = p.value_or_default("MEASURE[CBS Order]", false);
        if (p.defined("INITIAL_SITE"))
            result.initial_site = static_cast<int>(p["INITIAL_SITE"]);
        if (p.defined("RESTRICT_MEASUREMENTS[N]"))
            result.restricted_particle_number = static_cast<int>(p["RESTRICT_MEASUREMENTS[N]"]);
        if (p.defined("RESTRICT_MEASUREMENTS[Sz]"))
            result.restricted_magnetization = static_cast<int>(p["RESTRICT_MEASUREMENTS[Sz]"]);
        return result;
    }

    qmc_density_parameters read_qmc_density_parameters(Parameters const & p) {
        qmc_density_parameters result;
        result.measure_local_compressibility = p.value_or_default("MEASURE[Local Compressibility]", false);
        result.measure_site_compressibility = p.value_or_default("MEASURE[Site Compressibility]", false);
        result.measure_local_density = p.value_or_default("MEASURE[Local Density]", false)
            || result.measure_local_compressibility || result.measure_site_compressibility;
        return result;
    }

    qmc_spin_parameters read_qmc_spin_parameters(Parameters const & p) {
        qmc_spin_parameters result;
        result.measure_local_magnetization = p.value_or_default("MEASURE[Local Magnetization]", false);
        return result;
    }

} }
