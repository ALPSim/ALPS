// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/hirschfye.hpp>

#include "define_if_supplied.hpp"

#include <alps/ngs/make_parameters_from_deprecated.hpp>

namespace alps { namespace input {

    void define_hirschfye_parameters(params & p) {
        p.define<int>("THERMALIZATION", "number of thermalization sweeps");
        p.define<int>("SWEEPS", "number of sweeps after thermalization");
        p.define<double>("BETA", "inverse temperature");
        p.define<double>("U", "on-site interaction");
        p.define<double>("MU", "chemical potential");
        p.define<int>("N", "number of imaginary-time slices");
        p.define<int>("NMATSUBARA", "number of Matsubara frequencies");
        p.define<double>("TOLERANCE", "tolerated loss of precision of the Green's function matrix");
        p.define<int>("FLAVORS", 2, "number of flavors");
        p.define<int>("SITES", 1, "number of sites");
        p.define<int>("FOURPOINT_INTERVAL", 1000, "number of sweeps between measurements of the four-point function");
        p.define<bool>("MEASURE_FOURPOINT_FUNCTION", false, "measure the four-point function");
        p.define<int>("MAX_TIME", 86400, "time limit in seconds");
        p.define<std::string>("BASENAME", "", "the parameters are written to BASENAME.h5");
        define_if_supplied<std::string>(p, "CHECKPOINT", "file to which a checkpoint is written");
        define_if_supplied<std::string>(p, "INFILE", "input file, set by the program");
        define_if_supplied<std::string>(p, "OUTFILE", "output file, set by the program");
        define_impurity_parameters(p);
        p.define<long>("SEED", 0, "seed of the random number generator");
        define_impurity_scheduler_parameters(p);
    }

    hirschfye_parameters read_hirschfye_parameters(params const & p) {
        hirschfye_parameters result;
        static_cast<impurity_parameters &>(result) = read_impurity_parameters(p);
        result.thermalization = p["THERMALIZATION"].as<int>();
        result.sweeps = p["SWEEPS"].as<int>();
        result.n_tau = p["N"].as<int>();
        result.n_matsubara = p["NMATSUBARA"].as<int>();
        result.fourpoint_interval = p["FOURPOINT_INTERVAL"].as<int>();
        result.measure_fourpoint = p["MEASURE_FOURPOINT_FUNCTION"].as<bool>();
        result.tolerance = p["TOLERANCE"].as<double>();
        result.max_time = p["MAX_TIME"].as<int>();
        result.basename = p["BASENAME"].as<std::string>();
        if (p.exists("CHECKPOINT"))
            result.checkpoint = p["CHECKPOINT"].as<std::string>();
        if (p.exists("OUTFILE"))
            result.outfile = p["OUTFILE"].as<std::string>();
        return result;
    }

    hirschfye_parameters read_hirschfye_parameters(Parameters const & parms) {
        params p = make_parameters_from_deprecated(parms);
        define_hirschfye_parameters(p);
        require_parameters(p, "Hirsch-Fye");
        return read_hirschfye_parameters(p);
    }

} }
