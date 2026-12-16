// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_QWL_HPP
#define ALPS_INPUT_QWL_HPP

#include <alps/parameter.h>
#include <alps/config.h>

#include <optional>
#include <string>

// The parameters qwl and qwl_evaluate read themselves. The lattice and the
// model are read by the lattice and model libraries.
namespace alps { namespace input {

    // What a qwl run reads when it is created.
    struct qwl_parameters {
        unsigned int number_of_steps;            // NUMBER_OF_WANG_LANDAU_STEPS, default 16
        unsigned int expansion_order_minimum;    // EXPANSION_ORDER_MINIMUM, default 0
        unsigned int expansion_order_maximum;    // EXPANSION_ORDER_MAXIMUM, default CUTOFF, or 500 without it
        unsigned int cutoff;                     // CUTOFF, the operator string length; default expansion_order_maximum
        bool measure_magnetic_properties;        // MEASURE_MAGNETIC_PROPERTIES, 0 or 1 (default)
        bool include_combinatorics_factors;      // INCLUDE_COMBINATORICS_FACTORS, 0 or 1 (default)
        bool use_zhou_bhatt_method;              // USE_ZHOU_BHATT_METHOD, 0 or 1 (default)
        // BLOCK_SWEEPS, default 10000: sweeps between flatness checks. Read
        // only without the Zhou-Bhatt method; otherwise 0.
        unsigned int block_sweeps;
        // The factor f of the first step. With the Zhou-Bhatt method
        // INITIAL_MODIFICATION_FACTOR, default e; without it
        // INITIAL_INCREASE_FACTOR, default num_sites^(cutoff/block_sweeps).
        double initial_factor;
        // FLATNESS_TRESHOLD (sic), default 1e10 with the Zhou-Bhatt method
        // and 0.2 without it
        double flatness_threshold;
    };

    ALPS_DECL qwl_parameters read_qwl_parameters(Parameters const & parameters, unsigned int num_sites);

    // SWEEPS: the sweeps with the final weights. Unset, they go on in blocks
    // of the last step's length until the histogram is filled. The scheduler
    // can change SWEEPS when it restarts a run, so this is not part of
    // qwl_parameters.
    ALPS_DECL std::optional<unsigned int> read_qwl_sweeps(Parameters const & parameters);

    // START_STORING, default number_of_steps: the first Wang-Landau step whose
    // coefficients are stored. A restarted run uses the value in its checkpoint.
    ALPS_DECL int read_qwl_start_storing(Parameters const & parameters, unsigned int number_of_steps);

    // The temperatures qwl_evaluate computes. An option on the command line
    // takes precedence over the simulation's parameter.
    struct qwl_temperature_parameters {
        double t_min;                            // T_MIN, default 0.1
        double t_max;                            // T_MAX, default 10
        double delta_t;                          // DELTA_T, default 0.1
    };

    ALPS_DECL qwl_temperature_parameters read_qwl_temperature_parameters(Parameters const & simulation,
                                                                         Parameters const & command_line);

    // What qwl_evaluate reads about the magnetic properties, after it has
    // written the thermodynamic ones.
    struct qwl_magnetic_parameters {
        bool measured;                           // MEASURE_MAGNETIC_PROPERTIES, default true
        std::string final_step;                  // NUMBER_OF_WANG_LANDAU_STEPS, default 16
    };

    ALPS_DECL qwl_magnetic_parameters read_qwl_magnetic_parameters(Parameters const & simulation);

} }

#endif
