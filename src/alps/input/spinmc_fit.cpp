// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/spinmc_fit.hpp>

#include <alps/expression.h>

#include <iostream>
#include <stdexcept>

namespace alps { namespace input {

    namespace {

        bool switched_on(Parameters const & p, std::string const & name) {
            return p.defined(name) && p[name] == "yes";
        }

        std::optional<std::string> optional_text(Parameters const & p, std::string const & name) {
            if (!p.defined(name))
                return std::nullopt;
            return static_cast<std::string>(p[name]);
        }

        std::optional<double> optional_number(Parameters const & p, std::string const & name) {
            if (!p.defined(name))
                return std::nullopt;
            return static_cast<double>(p[name]);
        }

        // The parts of a text separated by spaces.
        std::vector<std::string> split(std::string const & text) {
            std::vector<std::string> result;
            std::string::size_type pos = text.find_first_not_of(' ');
            while (pos != std::string::npos) {
                std::string::size_type const end = text.find(' ', pos);
                result.push_back(text.substr(pos, end == std::string::npos ? end : end - pos));
                pos = text.find_first_not_of(' ', end);
            }
            return result;
        }

        std::vector<spinmc_fit_variable> read_variables(Parameters const & p) {
            std::vector<spinmc_fit_variable> result;
            for (std::string const & name : split(p.value_or_default("VARIABLE_PARAMETERS", "")))
                result.push_back(spinmc_fit_variable{name, std::nullopt, std::nullopt});

            std::vector<std::string> const limits = split(p.value_or_default("LIMITS", ""));
            if (limits.size() % 3 != 0) {
                std::cerr << p["LIMITS"] << " is an invalid limit set.\n";
                throw std::runtime_error("Invalid parameter input");
            }
            for (std::size_t i = 0; i < limits.size(); i += 3) {
                std::size_t pos = 0;
                while (pos < result.size() && result[pos].name != limits[i]) ++pos;
                if (pos == result.size()) {
                    std::cerr << "variable parameter " << limits[i] << " not found.\n"
                              << "Ignoring limits " << evaluate<double>(limits[i + 1])
                              << " and " << evaluate<double>(limits[i + 2]) << "\n";
                    continue;
                }
                spinmc_fit_variable & variable = result[pos];
                if (limits[i + 1] != "-") variable.min = evaluate<double>(limits[i + 1], p);
                if (limits[i + 2] != "-") variable.max = evaluate<double>(limits[i + 2], p);
                if (variable.min && variable.max && *variable.min > *variable.max) {
                    std::cerr << "Invalid limit value for " << variable.name << "!\n"
                              << "minimum " << *variable.min
                              << " larger than maximum " << *variable.max << "\n";
                    throw std::runtime_error("Invalid limits");
                }
            }
            return result;
        }

    }

    spinmc_fit_scheduler_parameters read_spinmc_fit_scheduler_parameters(Parameters const & p) {
        spinmc_fit_scheduler_parameters result;
        result.fitter = static_cast<std::string>(p.value_or_default("FITTER", "EstGradient"));
        result.time_limit = optional_number(p, "TIME_LIMIT");
        result.make_results_plots = switched_on(p, "MAKE_RESULTS_PLOTS");
        result.show_results_plots = switched_on(p, "SHOW_RESULTS_PLOTS");
        result.make_residui_plots = switched_on(p, "MAKE_RESIDUI_PLOTS");
        result.make_percent_plots = switched_on(p, "MAKE_PERCENT_PLOTS");
        result.show_percent_plots = switched_on(p, "SHOW_PERCENT_PLOTS");
        result.make_plots = switched_on(p, "MAKE_PLOTS");
        result.show_plots = switched_on(p, "SHOW_PLOTS");
        result.delete_runfiles = switched_on(p, "DELETE_RUNFILES");
        result.delete_outfiles = switched_on(p, "DELETE_OUTFILES");
        result.delete_infiles = switched_on(p, "DELETE_INFILES");
        return result;
    }

    spinmc_fit_parameters read_spinmc_fit_parameters(Parameters const & p) {
        spinmc_fit_parameters result;
        result.time_limit = static_cast<long>(p.value_or_default("TIME_LIMIT", -1l));
        result.observable = optional_text(p, "FIT_OBSERVABLE");
        result.variables = read_variables(p);
        result.target_file = optional_text(p, "TARGET_FILE_NAME");
        result.parameter_file = optional_text(p, "PARAMETER_FILE");
        result.max_steps = static_cast<int>(p.value_or_default("MAX_STEPS", 50));
        result.max_avg_residuum = static_cast<double>(p.value_or_default("MAX_AVG_RESIDUUM", 0.0));
        return result;
    }

    spinmc_fit_basis_parameters read_spinmc_fit_basis_parameters(Parameters const & p, int num_variables) {
        spinmc_fit_basis_parameters result;
        result.enlarge_trigger_factor = static_cast<double>(p.value_or_default("ENLARGE_TRIGGER_FACTOR", 25.0));
        result.steps_between_increments = static_cast<int>(p.value_or_default("STEPS_BETWEEN_BASEINCR", 10));
        if (p.defined("INITIAL_BASIS_SIZE")) {
            int const size = static_cast<int>(p["INITIAL_BASIS_SIZE"]);
            result.average_initial_size = size;
            result.min_initial_size = size;
            result.max_initial_size = size;
        } else {
            int const average = static_cast<int>(p.value_or_default("AVG_INITIAL_BASE_SIZE", num_variables + 5));
            result.average_initial_size = average;
            result.min_initial_size = static_cast<int>(p.value_or_default("MIN_INITIAL_BASE_SIZE", average - 1));
            result.max_initial_size = static_cast<int>(p.value_or_default("MAX_INITIAL_BASE_SIZE", average + 1));
        }
        return result;
    }

    spinmc_gradient_fit_parameters read_spinmc_gradient_fit_parameters(Parameters const & p) {
        spinmc_gradient_fit_parameters result;
        result.check_error_level = !(p.defined("CHECK_ERROR_LEVEL") && p["CHECK_ERROR_LEVEL"] == "no");
        result.tolerated_error_factor =
            static_cast<double>(p.value_or_default("TOLERATED_ERROR_FACTOR", 0.3333333333333333));
        result.erroneous_accept_count = static_cast<int>(p.value_or_default("ERRONEOUS_ACCEPT_COUNT", 1));
        result.erroneous_accept_ratio = static_cast<double>(p.value_or_default("ERRONEOUS_ACCEPT_RATIO", 0.1));
        result.error_decrement =
            static_cast<double>(p.value_or_default("ERROR_DECREMENT", 0.25 * result.tolerated_error_factor));
        result.use_levenberg_marquart = switched_on(p, "USE_LEVENBERG_MARQUART");
        result.enforce_amelioration = switched_on(p, "ENFORCE_AMELIORATION");
        result.step_decrease_factor =
            static_cast<double>(p.value_or_default("STEP_DECREASE_FACTOR", 0.316227766)); // = 1/sqrt(10)
        result.decrease_step_limit = static_cast<unsigned int>(p.value_or_default("DECREASE_STEP_LIMIT", 4));
        result.fit_constant = optional_number(p, "FIT_CONSTANT");
        result.const_prefactor = optional_number(p, "CONST_PREFAC");
        result.pos_prefactor = optional_number(p, "POS_PREFAC");
        result.c_over_t = optional_number(p, "C_OVER_T");
        result.use_curie_term = switched_on(p, "USE_CW_LAW");
        result.curie_constant = 0.;
        result.curie_temperature = 0.;
        if (result.use_curie_term) {
            result.curie_constant = static_cast<double>(p["CURIE_CONST"]);
            result.curie_temperature = static_cast<double>(p["CURIE_TEMP"]);
        }
        result.variable_model_parameters = split(p.value_or_default("VAR_MODEL_PARAMS", ""));
        return result;
    }

    spinmc_fit_model_parameters read_spinmc_fit_model_parameters(Parameters const & p) {
        spinmc_fit_model_parameters result;
        result.constant = evaluate<double>(p.value_or_default("FIT_CONSTANT", 0.0));
        if (p.defined("CONST_PREFAC") || p.defined("POS_PREFAC")) {
            result.prefactor = evaluate<double>(p.value_or_default("POS_PREFAC", 0.0));
            result.prefactor *= result.prefactor;
            result.prefactor += evaluate<double>(p.value_or_default("CONST_PREFAC", 0.0));
        } else
            result.prefactor = 1.0;
        result.c_over_t = evaluate<double>(p.value_or_default("C_OVER_T", 0.0));
        result.curie_constant = evaluate<double>(p.value_or_default("CURIE_CONST", 0.0));
        result.curie_temperature = evaluate<double>(p.value_or_default("CURIE_TEMP", 0.0));
        return result;
    }

    double read_spinmc_fit_value(Parameters const & p, std::string const & name) {
        return static_cast<double>(p[name]);
    }

    std::optional<std::uint32_t> read_spinmc_fit_base_seed(Parameters const & p) {
        if (!p.defined("BASESEED"))
            return std::nullopt;
        return static_cast<std::uint32_t>(p["BASESEED"]);
    }

} }
