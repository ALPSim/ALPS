// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/dmft_ctint.hpp>

#include "define_if_supplied.hpp"

#include <alps/ngs/make_parameters_from_deprecated.hpp>

namespace alps { namespace input {

    void define_dmft_ctint_parameters(params & p) {
        p.define<long>("SWEEPS", "number of measurement steps");
        p.define<int>("THERMALIZATION", "number of thermalization steps");
        p.define<double>("BETA", "inverse temperature");
        p.define<double>("U", "on-site interaction");
        p.define<double>("MU", "chemical potential");
        p.define<double>("ALPHA", "shift of the auxiliary field");
        p.define<int>("N", "number of imaginary-time slices");
        p.define<int>("NMATSUBARA", "number of Matsubara frequencies");
        p.define<int>("FLAVORS", 2, "number of flavors");
        p.define<int>("SITES", 1, "number of sites");
        p.define<int>("MAX_ORDER", 2048, "maximum perturbation order");
        p.define<long>("SWEEP_MULTIPLICATOR", 1, "factor of SWEEPS");
        p.define<int>("NRUNS", 1, "number of runs that share the sweeps");
        p.define<int>("MAX_TIME", 86400, "time limit in seconds");
        p.define<int>("RECALC_PERIOD", 5000, "number of updates between recomputations of the inverse Green's function matrix");
        p.define<int>("MEASUREMENT_PERIOD", 200, "number of updates between measurements");
        p.define<double>("ALMOSTZERO", 1.e-16, "roundoff threshold");
        p.define<bool>("HISTOGRAM_MEASUREMENT", false, "measure the self-energy in imaginary time with histograms instead of on Matsubara frequencies");
        p.define<int>("TAU_DISCRETIZATION_FOR_EXP", 0, "number of imaginary-time points at which exp(i omega_n tau) is tabulated; 0 computes it on the fly");
        p.define<bool>("GET_COMPACTED_MEASUREMENTS", true, "evaluate compacted measurements");
        // sizes with derived defaults
        define_if_supplied<int>(p, "NMATSUBARA_MEASUREMENTS", "number of Matsubara frequencies measured; NMATSUBARA by default");
        define_if_supplied<int>(p, "NSELF", "number of imaginary-time points of the self-energy; 10*N by default");
        define_if_supplied<int>(p, "CONVERGENCE_CHECK_PERIOD", "number of updates between convergence checks; RECALC_PERIOD by default");
        define_if_supplied<std::string>(p, "CHECKPOINT", "a checkpoint is written to CHECKPOINT.xml");
        define_impurity_parameters(p);
        p.define<int>("SEED", 0, "seed of the random number generator");
        define_impurity_scheduler_parameters(p);
    }

    dmft_ctint_parameters read_dmft_ctint_parameters(params const & p) {
        dmft_ctint_parameters result;
        static_cast<impurity_parameters &>(result) = read_impurity_parameters(p);
        result.max_order = static_cast<int>(p["MAX_ORDER"]);
        result.n_matsubara = static_cast<int>(p["NMATSUBARA"]);
        result.n_matsubara_measurements = p.exists("NMATSUBARA_MEASUREMENTS")
            ? static_cast<int>(p["NMATSUBARA_MEASUREMENTS"]) : static_cast<int>(result.n_matsubara);
        result.n_tau = static_cast<int>(p["N"]);
        result.n_self = p.exists("NSELF") ? static_cast<int>(p["NSELF"]) : static_cast<int>(10 * result.n_tau);
        result.sweeps = static_cast<std::uint64_t>(p["SWEEPS"].as<long>())
            * static_cast<std::uint64_t>(p["SWEEP_MULTIPLICATOR"].as<long>());
        result.thermalization = static_cast<int>(p["THERMALIZATION"]);
        result.nruns = static_cast<int>(p["NRUNS"]);
        result.max_time = p["MAX_TIME"].as<int>();
        result.alpha = p["ALPHA"].as<double>();
        result.recalc_period = static_cast<int>(p["RECALC_PERIOD"]);
        result.measurement_period = static_cast<int>(p["MEASUREMENT_PERIOD"]);
        result.convergence_check_period = p.exists("CONVERGENCE_CHECK_PERIOD")
            ? static_cast<int>(p["CONVERGENCE_CHECK_PERIOD"]) : static_cast<int>(result.recalc_period);
        result.almost_zero = p["ALMOSTZERO"].as<double>();
        result.seed = p["SEED"].as<int>();
        result.histogram_measurement = p["HISTOGRAM_MEASUREMENT"].as<bool>();
        result.tau_discretization_for_exp = static_cast<int>(p["TAU_DISCRETIZATION_FOR_EXP"]);
        result.compacted_measurements = p["GET_COMPACTED_MEASUREMENTS"].as<bool>();
        if (p.exists("CHECKPOINT"))
            result.checkpoint = p["CHECKPOINT"].as<std::string>();
        return result;
    }

    dmft_ctint_parameters read_dmft_ctint_parameters(Parameters const & parms) {
        params p = make_parameters_from_deprecated(parms);
        define_dmft_ctint_parameters(p);
        require_parameters(p, "Interaction Expansion");
        return read_dmft_ctint_parameters(p);
    }

} }
