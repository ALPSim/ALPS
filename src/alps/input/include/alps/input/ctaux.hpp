// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_CTAUX_HPP
#define ALPS_INPUT_CTAUX_HPP

#include <alps/input/dca.hpp>
#include <alps/params.hpp>
#include <alps/config.h>

#include <string>

namespace alps { namespace input {

    // Defines every parameter the CT-AUX solver reads, with its type and
    // default, among them those of the dca cluster.
    ALPS_DECL void define_ctaux_parameters(params & parameters);

    // The values of the parameters define_ctaux_parameters defined. SEED, Tmin
    // and Tmax are read by alps::mcbase and alps::mcmpiadapter.
    struct ctaux_parameters {
        dca_cluster_parameters cluster;    // the cluster, BETA, MU, U, ... as dca reads them
        int n_tau;                         // N: imaginary-time points of G0
        long max_time;                     // MAX_TIME in seconds
        // algorithm
        double K;                          // ctaux.K (default 1)
        int n_meas;                        // ctaux.N_MEAS: sweeps between measurements (default 50)
        unsigned long recompute_interval;  // ctaux.RECOMPUTE_INTERVAL: initial value (default 5000)
        int kmax;                          // ctaux.KMAX: submatrix size (default 64)
        int nflip;                         // ctaux.NFLIP: spin-flip submatrix steps per sweep (default 5)
        unsigned long sweeps;              // ctaux.SWEEPS (default: the largest unsigned long)
        unsigned long thermalization;      // ctaux.THERMALIZATION
        int start_slices;                  // ctaux.START_SLICES (default 0)
        // two-particle measurement
        std::string fourpoint_meas_type;   // ctaux.FOURPOINT_MEAS_TYPE: NONE (default) or MEAS_SPIN_CHANNEL_VERTEX
        std::string fourpoint_channels;    // ctaux.FOURPOINT_CHANNELS: PH, PP or BOTH (default)
        bool fourpoint_binning;            // ctaux.FOURPOINT_BINNING: binning analysis for the errors of G4 (default true)
        int n_omega4;                      // ctaux.NOMEGA4 (default 0)
        int n_omega4_bose;                 // ctaux.NOMEGA4_BOSE (default 0)
        // the files exchanged with dca
        std::string infile;                // solver.INFILE_H5GF
        std::string outfile;               // solver.OUTFILE_H5GF
    };

    // Reads parameters on which define_ctaux_parameters has been called.
    // @throws alps::params_ns::exception::value_mismatch for a negative number of sweeps or recompute interval
    ALPS_DECL ctaux_parameters read_ctaux_parameters(params const & parameters);

} }

#endif
