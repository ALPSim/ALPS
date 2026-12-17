// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_TOML_LABELS_HPP
#define ALPS_INPUT_TOML_LABELS_HPP

#include <string>
#include <utility>
#include <vector>

// The TOML labels of one program, kept next to the reader of its parameters.
namespace alps { namespace input { namespace detail {

    struct toml_table {
        std::string name;                                       // e.g. "monte_carlo"
        std::vector<std::pair<std::string, std::string>> labels; // label, parameter
        bool free_parameters;                                   // [name.parameters] is allowed
    };

    struct toml_program {
        std::string solver;
        std::vector<toml_table> tables;
    };

    toml_program const & spinmc_toml_labels();

} } }

#endif
