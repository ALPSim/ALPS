// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/spinmc.hpp>
#include "toml_labels.hpp"

#include <alps/expression.h>

#include <stdexcept>

namespace alps { namespace input {

    namespace {

        std::optional<std::string> optional_text(Parameters const & p, std::string const & name) {
            if (!p.defined(name))
                return std::nullopt;
            return static_cast<std::string>(p[name]);
        }

        bool quantum_convention(Parameters const & p) {
            return p.defined("CONVENTION") && p["CONVENTION"] == "quantum";
        }

    }

    spinmc_model_parameters read_spinmc_model_parameters(Parameters const & p) {
        spinmc_model_parameters result;
        result.model = static_cast<std::string>(p["MODEL"]);
        result.q = (result.model == "Potts" ? static_cast<int>(p["q"]) : 0);
        result.field = optional_text(p, "h");
        result.coupling = optional_text(p, "J");
        result.anisotropy = optional_text(p, "D");
        for (char const * name : {"J", "J'", "J0", "J1", "J2", "J3", "D", "D'", "D0", "D1", "D2", "D3"})
            if (p.defined(name))
                result.matrices.push_back(static_cast<std::string>(p[name]));
        return result;
    }

    spinmc_parameters read_spinmc_parameters(Parameters const & p) {
        spinmc_parameters result;
        result.beta = (p.defined("beta") ? static_cast<double>(p["beta"])
                                         : 1. / static_cast<double>(p.required_value("T")));
        result.sweeps = static_cast<std::uint64_t>(p.required_value("SWEEPS"));
        result.field = optional_text(p, "h");
        result.thermalization =
            static_cast<std::uint64_t>(p.value_or_default("THERMALIZATION", result.sweeps / 10));
        result.quantum_convention = quantum_convention(p);
        result.g = (p.defined("g") ? evaluate<double>(p["g"], p) : 1.);
        result.print_sweeps = static_cast<int>(p.value_or_default("PRINT_SWEEPS", 0));
        if (p.defined("beta") && p.defined("T"))
            throw std::runtime_error("Set either T or beta, not both.");
        result.update = static_cast<std::string>(p.value_or_default("UPDATE", ""));
        result.error_limit = 0.;
        if (p.defined("ERROR_VARIABLE") && p.defined("ERROR_LIMIT")) {
            result.error_variable = static_cast<std::string>(p["ERROR_VARIABLE"]);
            result.error_limit = static_cast<double>(p["ERROR_LIMIT"]);
        }
        return result;
    }

    spinmc_site_parameters read_spinmc_site_parameters(Parameters const & p, int site_type) {
        spinmc_site_parameters result;
        std::string spin = "S" + std::to_string(site_type);
        if (!p.defined(spin))
            spin = "S";
        if (p.defined(spin))
            result.spin = evaluate<double>(p[spin], p);
        else
            result.spin = (quantum_convention(p) ? 0.5 : 1.);

        // D' sets the second site type, like J' the second bond type
        if (site_type == 1 && p.defined("D'") && p.defined("D1"))
            throw std::runtime_error("Set either D' or D1, not both.");
        std::string diag = "D" + std::to_string(site_type);
        if (!p.defined(diag) && site_type == 1 && p.defined("D'"))
            diag = "D'";
        if (!p.defined(diag))
            diag = "D";
        result.anisotropy = optional_text(p, diag);
        return result;
    }

    std::string read_spinmc_coupling(Parameters const & p, int bond_type) {
        // J' sets the second bond type, as in the model library's spin model
        if (bond_type == 1 && p.defined("J'") && p.defined("J1"))
            throw std::runtime_error("Set either J' or J1, not both.");
        std::string name = "J" + std::to_string(bond_type);
        if (!p.defined(name) && bond_type == 1 && p.defined("J'"))
            name = "J'";
        if (!p.defined(name))
            name = "J";
        return static_cast<std::string>(p.value_or_default(name, "1.0"));
    }

    double read_spinmc_evaluate_beta(Parameters const & p) {
        return p.defined("beta") ? evaluate<double>("beta", p) : 1. / evaluate<double>("T", p);
    }

    detail::toml_program const & detail::spinmc_toml_labels() {
        static toml_program const labels{"spinmc", {
            {"lattice", {{"name", "LATTICE"}, {"library", "LATTICE_LIBRARY"}}, true},
            {"model", {{"name", "MODEL"}, {"convention", "CONVENTION"}}, true},
            {"monte_carlo", {{"temperature", "T"},
                             {"beta", "beta"},
                             {"sweeps", "SWEEPS"},
                             {"thermalization", "THERMALIZATION"},
                             {"update", "UPDATE"},
                             {"seed", "SEED"},
                             {"base_seed", "BASESEED"},
                             {"print_sweeps", "PRINT_SWEEPS"},
                             {"error_variable", "ERROR_VARIABLE"},
                             {"error_limit", "ERROR_LIMIT"}}, false}}};
        return labels;
    }

} }
