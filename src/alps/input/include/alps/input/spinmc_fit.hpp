// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_SPINMC_FIT_HPP
#define ALPS_INPUT_SPINMC_FIT_HPP

#include <alps/parameter.h>
#include <alps/config.h>

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

// The parameters of spinmc's fitting code: those of the fitting file, and
// those the fitters read back from the parameter sets they vary. Numbers are
// plain numbers, not expressions, unless a field says otherwise. A switch is
// on only for the exact text "yes".
namespace alps { namespace input {

    // What FittingScheduler reads from the fitting file.
    struct spinmc_fit_scheduler_parameters {
        std::string fitter;                      // FITTER: "EstGradient" (default) or "Dummy"
        std::optional<double> time_limit;        // TIME_LIMIT in seconds; unset for no limit
        bool make_results_plots;                 // MAKE_RESULTS_PLOTS, default "no"
        bool show_results_plots;                 // SHOW_RESULTS_PLOTS, default "no"
        bool make_residui_plots;                 // MAKE_RESIDUI_PLOTS, default "no"; also shows them
        bool make_percent_plots;                 // MAKE_PERCENT_PLOTS, default "no"
        bool show_percent_plots;                 // SHOW_PERCENT_PLOTS, default "no"
        bool make_plots;                         // MAKE_PLOTS, default "no": make all plots
        bool show_plots;                         // SHOW_PLOTS, default "no": show all plots
        bool delete_runfiles;                    // DELETE_RUNFILES, default "no"
        bool delete_outfiles;                    // DELETE_OUTFILES, default "no"
        bool delete_infiles;                     // DELETE_INFILES, default "no"
    };

    ALPS_DECL spinmc_fit_scheduler_parameters read_spinmc_fit_scheduler_parameters(Parameters const & parameters);

    // A simulation parameter the fit varies, and the range it must stay in.
    struct spinmc_fit_variable {
        std::string name;
        std::optional<double> min;
        std::optional<double> max;
    };

    // What every fitter reads from the fitting file.
    struct spinmc_fit_parameters {
        long time_limit;                         // TIME_LIMIT in seconds, default -1: no limit
        std::optional<std::string> observable;   // FIT_OBSERVABLE, required by the fitters
        // VARIABLE_PARAMETERS, names separated by spaces. Their ranges are in
        // LIMITS, a list of "name min max"; min and max are expressions of the
        // fitting file's parameters, or "-" for no limit.
        std::vector<spinmc_fit_variable> variables;
        std::optional<std::string> target_file;  // TARGET_FILE_NAME, required by the fitters: the measured data
        std::optional<std::string> parameter_file; // PARAMETER_FILE, required by the fitters: the initial simulation parameters
        int max_steps;                           // MAX_STEPS, default 50
        double max_avg_residuum;                 // MAX_AVG_RESIDUUM, default 0: the fit ends below it
    };

    ALPS_DECL spinmc_fit_parameters read_spinmc_fit_parameters(Parameters const & parameters);

    // How BaseIncrFitter chooses and enlarges the set of data points it fits.
    struct spinmc_fit_basis_parameters {
        double enlarge_trigger_factor;           // ENLARGE_TRIGGER_FACTOR, default 25
        int steps_between_increments;            // STEPS_BETWEEN_BASEINCR, default 10
        // INITIAL_BASIS_SIZE sets all three sizes and turns the other keys off.
        int average_initial_size;                // AVG_INITIAL_BASE_SIZE, default num_variables + 5
        int min_initial_size;                    // MIN_INITIAL_BASE_SIZE, default average - 1
        int max_initial_size;                    // MAX_INITIAL_BASE_SIZE, default average + 1
    };

    ALPS_DECL spinmc_fit_basis_parameters read_spinmc_fit_basis_parameters(Parameters const & parameters, int num_variables);

    // What EstGradFitter reads from the fitting file.
    struct spinmc_gradient_fit_parameters {
        bool check_error_level;                  // CHECK_ERROR_LEVEL, on unless "no"
        double tolerated_error_factor;           // TOLERATED_ERROR_FACTOR, default 1/3
        int erroneous_accept_count;              // ERRONEOUS_ACCEPT_COUNT, default 1
        double erroneous_accept_ratio;           // ERRONEOUS_ACCEPT_RATIO, default 0.1
        double error_decrement;                  // ERROR_DECREMENT, default TOLERATED_ERROR_FACTOR/4
        bool use_levenberg_marquart;             // USE_LEVENBERG_MARQUART, default "no"
        bool enforce_amelioration;               // ENFORCE_AMELIORATION, default "no"
        double step_decrease_factor;             // STEP_DECREASE_FACTOR, default 1/sqrt(10)
        unsigned int decrease_step_limit;        // DECREASE_STEP_LIMIT, default 4
        // Initial values of the fitting model, see spinmc_fit_model_parameters.
        // Unset, the ones of PARAMETER_FILE are used.
        std::optional<double> fit_constant;      // FIT_CONSTANT
        std::optional<double> const_prefactor;   // CONST_PREFAC
        std::optional<double> pos_prefactor;     // POS_PREFAC
        std::optional<double> c_over_t;          // C_OVER_T
        bool use_curie_term;                     // USE_CW_LAW, default "no"
        double curie_constant;                   // CURIE_CONST, required with and read only with USE_CW_LAW
        double curie_temperature;                // CURIE_TEMP, required with and read only with USE_CW_LAW
        // VAR_MODEL_PARAMS, default none: the keys of the fitting model to vary, separated by spaces
        std::vector<std::string> variable_model_parameters;
    };

    ALPS_DECL spinmc_gradient_fit_parameters read_spinmc_gradient_fit_parameters(Parameters const & parameters);

    // The fitting model of one simulation parameter set: the fitted quantity is
    //   constant + prefactor * observable + curie_constant^2 / (T - curie_temperature) + c_over_t / T.
    // The values are expressions that may not refer to other parameters.
    struct spinmc_fit_model_parameters {
        double constant;                         // FIT_CONSTANT, default 0
        double prefactor;                        // POS_PREFAC^2 + CONST_PREFAC, each 0 by default; 1 if neither is given
        double c_over_t;                         // C_OVER_T, default 0
        double curie_constant;                   // CURIE_CONST, default 0
        double curie_temperature;                // CURIE_TEMP, default 0
    };

    ALPS_DECL spinmc_fit_model_parameters read_spinmc_fit_model_parameters(Parameters const & parameters);

    // The current value of a number the fitters vary in a simulation parameter
    // set, or of its temperature.
    ALPS_DECL double read_spinmc_fit_value(Parameters const & parameters, std::string const & name);

    // BASESEED of a simulation parameter set: the seed the task seeds are
    // derived from; unset to take it from the clock.
    ALPS_DECL std::optional<std::uint32_t> read_spinmc_fit_base_seed(Parameters const & parameters);

} }

#endif
