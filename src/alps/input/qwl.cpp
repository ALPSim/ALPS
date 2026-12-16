// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/qwl.hpp>

#include <cmath>
#include <cstdint>

namespace alps { namespace input {

    qwl_parameters read_qwl_parameters(Parameters const & p, unsigned int num_sites) {
        qwl_parameters result;
        result.number_of_steps = p.value_or_default("NUMBER_OF_WANG_LANDAU_STEPS", 16);
        result.expansion_order_minimum = p.value_or_default("EXPANSION_ORDER_MINIMUM", 0);
        result.expansion_order_maximum =
            p.value_or_default("EXPANSION_ORDER_MAXIMUM", p.value_or_default("CUTOFF", 500));
        result.cutoff = p.value_or_default("CUTOFF", result.expansion_order_maximum);
        // numbers, not booleans: "true" is refused
        result.measure_magnetic_properties =
            static_cast<std::uint32_t>(p.value_or_default("MEASURE_MAGNETIC_PROPERTIES", 1)) != 0;
        result.include_combinatorics_factors =
            static_cast<std::uint32_t>(p.value_or_default("INCLUDE_COMBINATORICS_FACTORS", 1)) != 0;
        result.use_zhou_bhatt_method =
            static_cast<std::uint32_t>(p.value_or_default("USE_ZHOU_BHATT_METHOD", 1)) != 0;
        if (result.use_zhou_bhatt_method) {
            result.block_sweeps = 0;
            result.initial_factor = p.value_or_default("INITIAL_MODIFICATION_FACTOR", std::exp(1.));
            result.flatness_threshold = p.value_or_default("FLATNESS_TRESHOLD", 1E10);
        } else {
            result.block_sweeps = p.value_or_default("BLOCK_SWEEPS", 10000);
            result.initial_factor = p.value_or_default("INITIAL_INCREASE_FACTOR",
                std::exp(result.cutoff * std::log(static_cast<double>(num_sites)) / result.block_sweeps));
            result.flatness_threshold = p.value_or_default("FLATNESS_TRESHOLD", 0.2);
        }
        return result;
    }

    std::optional<unsigned int> read_qwl_sweeps(Parameters const & p) {
        if (!p.defined("SWEEPS"))
            return std::nullopt;
        return static_cast<unsigned int>(p["SWEEPS"]);
    }

    int read_qwl_start_storing(Parameters const & p, unsigned int number_of_steps) {
        return p.value_or_default("START_STORING", number_of_steps);
    }

    qwl_temperature_parameters read_qwl_temperature_parameters(Parameters const & simulation,
                                                               Parameters const & command_line) {
        qwl_temperature_parameters result;
        result.t_min = command_line.value_or_default("T_MIN", simulation.value_or_default("T_MIN", 0.1));
        result.t_max = command_line.value_or_default("T_MAX", simulation.value_or_default("T_MAX", 10.));
        result.delta_t = command_line.value_or_default("DELTA_T", simulation.value_or_default("DELTA_T", 0.1));
        return result;
    }

    qwl_magnetic_parameters read_qwl_magnetic_parameters(Parameters const & p) {
        qwl_magnetic_parameters result;
        result.measured = p.value_or_default("MEASURE_MAGNETIC_PROPERTIES", 1);
        result.final_step = static_cast<std::string>(p.value_or_default("NUMBER_OF_WANG_LANDAU_STEPS", "16"));
        return result;
    }

} }
