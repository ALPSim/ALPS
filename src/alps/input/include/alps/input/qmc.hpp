// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_QMC_HPP
#define ALPS_INPUT_QMC_HPP

#include <alps/parameter.h>
#include <alps/config.h>

#include <optional>

// The parameters QMCRun reads, the base class of worm and dirloop_sse
// (src/apps/qmc/qmc.h). The lattice, the model and the custom measurements
// MEASURE_AVERAGE[...], MEASURE_LOCAL[...], MEASURE_CORRELATIONS[...] and
// MEASURE_STRUCTURE_FACTOR[...] are read by the libraries.
namespace alps { namespace input {

    struct qmc_parameters {
        // Beta, beta, BETA, 1/T, 1/TEMPERATURE or 1/temperature: the first
        // one given, in that order. Required.
        double beta;
        bool measure_site_type_density;          // MEASURE[Site Type Density], default false
        bool measure_correlations;               // MEASURE[Correlations], default false
        bool measure_structure_factor;           // MEASURE[Structure Factor], default false
        bool measure_green_function;             // MEASURE[Green Function], default false
        bool measure_bond_type_stiffness;        // MEASURE[Bond Type Stiffness], default false
        bool measure_CBS_order;                  // MEASURE[CBS Order], default false
        // INITIAL_SITE: the site correlations are measured from; unset to
        // average over all sites
        std::optional<int> initial_site;
        // RESTRICT_MEASUREMENTS[N] and RESTRICT_MEASUREMENTS[Sz]: measure
        // only at this particle number or magnetization
        std::optional<int> restricted_particle_number;
        std::optional<int> restricted_magnetization;
    };

    ALPS_DECL qmc_parameters read_qmc_parameters(Parameters const & parameters);

    // Read only for models with a diagonal density operator n.
    struct qmc_density_parameters {
        bool measure_local_compressibility;      // MEASURE[Local Compressibility], default false
        bool measure_site_compressibility;       // MEASURE[Site Compressibility], default false
        // MEASURE[Local Density], default false; on with either of the above
        bool measure_local_density;
    };

    ALPS_DECL qmc_density_parameters read_qmc_density_parameters(Parameters const & parameters);

    // Read only for models with a diagonal spin operator Sz.
    struct qmc_spin_parameters {
        bool measure_local_magnetization;        // MEASURE[Local Magnetization], default false
    };

    ALPS_DECL qmc_spin_parameters read_qmc_spin_parameters(Parameters const & parameters);

} }

#endif
