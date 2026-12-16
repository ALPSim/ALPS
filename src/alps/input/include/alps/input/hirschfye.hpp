// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_HIRSCHFYE_HPP
#define ALPS_INPUT_HIRSCHFYE_HPP

#include <alps/input/impurity.hpp>
#include <alps/parameter.h>
#include <alps/config.h>

#include <optional>
#include <string>

namespace alps { namespace input {

    // Defines every parameter the Hirsch-Fye impurity solver reads, built
    // into dmft or as the hirschfye program, with its type and default.
    ALPS_DECL void define_hirschfye_parameters(params & parameters);

    // The values of the parameters define_hirschfye_parameters defined. MU and
    // U of impurity_parameters are required.
    struct hirschfye_parameters : impurity_parameters {
        int thermalization;                      // THERMALIZATION: sweeps before measuring
        int sweeps;                              // SWEEPS: measured sweeps
        int n_tau;                               // N: time slices
        int n_matsubara;                         // NMATSUBARA
        int fourpoint_interval;                  // FOURPOINT_INTERVAL, default 1000
        bool measure_fourpoint;                  // MEASURE_FOURPOINT_FUNCTION, default false
        double tolerance;                        // TOLERANCE: allowed loss of precision
        int max_time;                            // MAX_TIME in seconds, default 86400
        std::string basename;                    // BASENAME: parameters are written to BASENAME.h5; default empty
        std::optional<std::string> checkpoint;   // CHECKPOINT: write a checkpoint to this file
        std::optional<std::string> outfile;      // OUTFILE: the hirschfye program's output file
    };

    // Reads parameters on which define_hirschfye_parameters has been called.
    ALPS_DECL hirschfye_parameters read_hirschfye_parameters(params const & parameters);

    // Defines and reads the parameters the scheduler gives its runs and tasks.
    // @throws std::invalid_argument if a required parameter is missing
    ALPS_DECL hirschfye_parameters read_hirschfye_parameters(Parameters const & parameters);

} }

#endif
