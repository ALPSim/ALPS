// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_CT_HYB_SEGMENT_HPP
#define ALPS_INPUT_CT_HYB_SEGMENT_HPP

#include <alps/params.hpp>
#include <alps/config.h>

#include <cstddef>
#include <optional>
#include <string>

namespace alps { namespace input {

    // Defines every parameter the segment-picture CT-HYB solver
    // (ct-hyb-segment) accepts, with its type and default. SEED is defined by
    // alps::mcbase. cthyb.ACCURATE_COVARIANCE, cthyb.GLOBALFLIP,
    // cthyb.MEASURE_time, L, t and tprime are accepted but have no effect.
    ALPS_DECL void define_ct_hyb_segment_parameters(params & parameters);

    // The values of the parameters define_ct_hyb_segment_parameters defined.
    // An optional field is empty when its key is not given.
    struct ct_hyb_segment_parameters {
        // simulation
        unsigned long sweeps;                    // cthyb.SWEEPS after thermalization; one sweep is one update
        unsigned long thermalization;            // cthyb.THERMALIZATION sweeps
        std::size_t max_time;                    // MAX_TIME in seconds
        std::size_t n_meas;                      // cthyb.N_MEAS: updates between measurements
        std::size_t n_histogram_orders;          // cthyb.N_HISTOGRAM_ORDERS, default 200
        bool verbose;                            // VERBOSE, default false
        // updates
        bool spinflip;                           // cthyb.SPINFLIP, default false
        // measurements
        bool measure_freq;                       // cthyb.MEASURE_freq, default true
        bool measure_legendre;                   // cthyb.MEASURE_legendre, default false
        bool measure_nn;                         // cthyb.MEASURE_nn, default false
        bool measure_nnt;                        // cthyb.MEASURE_nnt, default false
        bool measure_nnw;                        // cthyb.MEASURE_nnw, default false
        bool measure_g2w;                        // cthyb.MEASURE_g2w, default false
        bool measure_h2w;                        // cthyb.MEASURE_h2w, default false
        bool measure_sector_statistics;          // cthyb.MEASURE_sector_statistics, default false
        bool compute_vertex;                     // cthyb.COMPUTE_VERTEX, default false
        std::size_t n_matsubara;                 // NMATSUBARA, default 40
        std::size_t n_legendre;                  // cthyb.N_LEGENDRE, default 0
        std::size_t n_nn;                        // cthyb.N_nn, default 0
        std::size_t n_W;                         // cthyb.N_W, default 0: bosonic frequencies
        int n_w2;                                // cthyb.N_w2, default 0: fermionic frequencies -N_w2 ... N_w2-1
        // input and output
        std::string basepath;                    // cthyb.BASEPATH, default empty
        bool text_output;                        // cthyb.TEXT_OUTPUT, default false
        std::optional<std::string> delta;        // cthyb.DELTA; empty: infile_h5gf instead
        bool delta_in_hdf5;                      // cthyb.DELTA_IN_HDF5, default false
        bool dmft_framework;                     // cthyb.DMFT_FRAMEWORK, default false
        std::optional<std::string> infile_h5gf;  // solver.INFILE_H5GF, used with dmft_framework
        std::optional<std::string> outfile_h5gf; // solver.OUTFILE_H5GF, used with dmft_framework
        std::optional<std::string> u_matrix;     // U_MATRIX; empty: U, Uprime and J instead
        bool umatrix_in_hdf5;                    // UMATRIX_IN_HDF5, default false
        std::optional<std::string> mu_vector;    // MU_VECTOR; empty: MU instead
        bool mu_in_hdf5;                         // MU_IN_HDF5, default false
        std::optional<std::string> ret_int_k;    // cthyb.RET_INT_K; empty: no retarded interaction
        bool k_in_hdf5;                          // cthyb.K_IN_HDF5, default false
        // physics
        double beta;                             // BETA
        std::size_t n_tau;                       // N: imaginary-time slices
        std::size_t n_orbitals;                  // FLAVORS
        std::optional<double> mu;                // MU, relative to half filling: the solver adds U/2
        std::optional<double> U;                 // U
        double U_prime;                          // Uprime, default 0; 0 when U_MATRIX is given
        double J;                                // cthyb.J, default 0; 0 when U_MATRIX is given
    };

    // Reads parameters on which define_ct_hyb_segment_parameters has been
    // called, and checks the ones that depend on each other.
    // @throws std::invalid_argument or std::runtime_error for parameters that
    //         do not fit together
    // @throws alps::params_ns::exception::uninitialized_value for a required
    //         parameter that is missing or malformed
    // @throws alps::params_ns::exception::value_mismatch for a negative count or size
    ALPS_DECL ct_hyb_segment_parameters read_ct_hyb_segment_parameters(params const & parameters);

} }

#endif
