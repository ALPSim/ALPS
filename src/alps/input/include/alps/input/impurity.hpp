// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_IMPURITY_HPP
#define ALPS_INPUT_IMPURITY_HPP

#include <alps/params.hpp>
#include <alps/config.h>

#include <optional>
#include <string>
#include <vector>

namespace alps { namespace input {

    // The impurity problem that dmft, the Hirsch-Fye and the CT-INT solvers
    // share: what the Fourier transformers and the interaction matrix take.
    struct impurity_parameters {
        int flavors;                               // FLAVORS, default 2
        int sites;                                 // SITES, default 1
        double beta;                               // BETA
        std::optional<double> mu;                  // MU
        double h;                                  // H, default 0
        std::vector<std::optional<double>> eps;    // EPS_<f>: first moment of the DOS of flavor f
        std::vector<std::optional<double>> epssq;  // EPSSQ_<f>: its second moment
        std::optional<std::string> u_matrix;       // U_MATRIX: file with the interaction matrix
        std::optional<double> U;                   // U
        std::optional<double> J;                   // J
        std::optional<double> U_prime;             // U', default U-2J
    };

    // Defines MU, H, J, U', U_MATRIX, EPS_<f> and EPSSQ_<f> if they are
    // supplied. FLAVORS, SITES, BETA and U are defined by each program.
    ALPS_DECL void define_impurity_parameters(params & parameters);

    ALPS_DECL impurity_parameters read_impurity_parameters(params const & parameters);

    // Defines what the scheduler of the solvers built into dmft reads, except
    // SEED, which CT-INT also reads itself, as an int.
    ALPS_DECL void define_impurity_scheduler_parameters(params & parameters);

    // @throws std::invalid_argument "<program>: ..." if a required parameter
    // is missing or a value has the wrong type
    ALPS_DECL void require_parameters(params const & parameters, std::string const & program);

} }

#endif
