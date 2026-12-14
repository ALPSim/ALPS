// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/impurity.hpp>

#include "define_if_supplied.hpp"

#include <sstream>
#include <stdexcept>

namespace alps { namespace input {

    namespace {

        std::optional<double> optional_double(params const & p, std::string const & name) {
            return p.exists(name) ? std::optional<double>(p[name].as<double>()) : std::nullopt;
        }

    }

    void define_impurity_parameters(params & p) {
        define_if_supplied<double>(p, "MU", "chemical potential");
        define_if_supplied<double>(p, "H", "magnetic field");
        define_if_supplied<double>(p, "J", "Hund's coupling");
        define_if_supplied<double>(p, "U'", "interaction between different orbitals");
        define_if_supplied<std::string>(p, "U_MATRIX", "interaction matrix");
        std::vector<std::string> flavor_energies;
        for (auto const & supplied : p.supplied_text())
            if (supplied.first.compare(0, 4, "EPS_") == 0 || supplied.first.compare(0, 6, "EPSSQ_") == 0)
                flavor_energies.push_back(supplied.first);
        for (auto const & name : flavor_energies)
            p.define<double>(name, "EPS_f: energy of flavor f; EPSSQ_f: its second moment");
    }

    impurity_parameters read_impurity_parameters(params const & p) {
        impurity_parameters result;
        result.flavors = p.exists("FLAVORS") ? p["FLAVORS"].as<int>() : 2;
        result.sites = p.exists("SITES") ? p["SITES"].as<int>() : 1;
        result.beta = p["BETA"].as<double>();
        result.mu = optional_double(p, "MU");
        result.h = optional_double(p, "H").value_or(0.);
        for (int f = 0; f < result.flavors; ++f) {
            result.eps.push_back(optional_double(p, "EPS_" + std::to_string(f)));
            result.epssq.push_back(optional_double(p, "EPSSQ_" + std::to_string(f)));
        }
        if (p.exists("U_MATRIX"))
            result.u_matrix = p["U_MATRIX"].as<std::string>();
        result.U = optional_double(p, "U");
        result.J = optional_double(p, "J");
        result.U_prime = optional_double(p, "U'");
        return result;
    }

    void define_impurity_scheduler_parameters(params & p) {
        p.define<int>("SEED", 0, "seed of the random number generator");
        define_if_supplied<std::string>(p, "RNG", "random number generator");
        define_if_supplied<std::string>(p, "DISORDERSEED", "seed of the disorder");
        define_if_supplied<std::string>(p, "ERROR_VARIABLE", "observable whose error ends the run");
        define_if_supplied<std::string>(p, "ERROR_LIMIT", "error of ERROR_VARIABLE at which the run ends");
        define_if_supplied<std::string>(p, "SUMMARY_VARIABLE", "observable of the summary");
        define_if_supplied<std::string>(p, "WORK_FACTOR", "weight of the task");
    }

    void require_parameters(params const & p, std::string const & program) {
        std::ostringstream missing;
        if (p.has_missing(missing))
            throw std::invalid_argument(program + ": " + missing.str());
    }

} }
