// Copyright (C) 2009-2026 by Emanuel Gull
// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/ctaux.hpp>

#include <limits>

namespace alps { namespace input {

    void define_ctaux_parameters(params & p) {
        // physics
        p.define<double>("BETA","inverse temperature");
        p.define<double>("t","hopping parameter");
        p.define<double>("tprime",0.,"next-nearest-neighbor hopping parameter");
        p.define<double>("MU","chemical potential");
        p.define<int>("FLAVORS",2,"number of spins");
        p.define<int>("N","number of imaginary time points");
        p.define<int>("NMATSUBARA","number of Matsubara frequencies");
        p.define<int>("MAX_TIME","maximum solver runtime");

        // read by alps::mcmpiadapter
        p.define<int>("Tmax", 60, "required by base class: max wait time between checking if finished");
        p.define<int>("Tmin", 10,"required by base class: min wait time between checking if finished");
        p.define<int>("SEED", 42, "Random number seed");

        // algorithm
        p.define<double>("ctaux.K",1,"decoupling constant");
        p.define<int>("ctaux.N_MEAS",50,"sweeps between measurements");
        p.define<int>("ctaux.RECOMPUTE_INTERVAL",5000,"Initial number of sweeps between recomputations of N from scratch; adapted to the roundoff between 10 and 5000");
        p.define<int>("ctaux.KMAX",64,"Size of precomputed matrix for fastupdate");
        p.define<int>("ctaux.NFLIP",5,"number of spin-flip submatrix steps per sweep");
        p.define<unsigned long>("ctaux.SWEEPS",std::numeric_limits<unsigned long>::max(), "number of Monte Carlo sweeps");
        p.define<int>("ctaux.THERMALIZATION","number of Monte Carlo thermalization steps");
        p.define<int>("ctaux.START_SLICES",0, "number of randomly distributed points to start from");
        p.define<std::string>("ctaux.FOURPOINT_MEAS_TYPE","NONE","two-particle measurement: NONE, or MEAS_SPIN_CHANNEL_VERTEX for G4 in the particle-hole and particle-particle channels");
        p.define<std::string>("ctaux.FOURPOINT_CHANNELS","BOTH","channels of the two-particle measurement: PH (particle-hole), PP (particle-particle) or BOTH");
        p.define<bool>("ctaux.FOURPOINT_BINNING",true,"binning analysis for the errors of G4; without it G4 is faster to measure, but its errors ignore the autocorrelation");
        p.define<int>("ctaux.NOMEGA4",0,"G4 at the fermionic frequencies -NOMEGA4, ..., NOMEGA4-1");
        p.define<int>("ctaux.NOMEGA4_BOSE",0,"G4 at the bosonic frequencies -NOMEGA4_BOSE, ..., NOMEGA4_BOSE");

        // the files exchanged with dca
        p.define<std::string>("solver.INFILE_H5GF", "H5GF Green's function input file containing G0(omega,k) at /G0 and G0(ij, tau) at /G0_tau_rs");
        p.define<std::string>("solver.OUTFILE_H5GF", "H5GF Green's function output file containing G(omega,k) at /G_omega and G(ij, tau) at /G_tau");

        define_dca_cluster_parameters(p);
    }

    ctaux_parameters read_ctaux_parameters(params const & p) {
        ctaux_parameters result;
        result.fourpoint_meas_type = p["ctaux.FOURPOINT_MEAS_TYPE"].as<std::string>();
        result.fourpoint_channels = p["ctaux.FOURPOINT_CHANNELS"].as<std::string>();
        result.fourpoint_binning = p["ctaux.FOURPOINT_BINNING"];
        result.cluster = read_dca_cluster_parameters(p);
        result.n_tau = p["N"];
        result.n_meas = p["ctaux.N_MEAS"];
        result.nflip = p["ctaux.NFLIP"];
        result.start_slices = p["ctaux.START_SLICES"];
        result.recompute_interval = p["ctaux.RECOMPUTE_INTERVAL"];
        result.K = p["ctaux.K"];
        result.kmax = p["ctaux.KMAX"];
        result.sweeps = p["ctaux.SWEEPS"];
        result.thermalization = p["ctaux.THERMALIZATION"];
        result.infile = p["solver.INFILE_H5GF"].as<std::string>();
        result.n_omega4 = p["ctaux.NOMEGA4"];
        result.n_omega4_bose = p["ctaux.NOMEGA4_BOSE"];
        result.max_time = p["MAX_TIME"];
        result.outfile = p["solver.OUTFILE_H5GF"].as<std::string>();
        return result;
    }

} }
