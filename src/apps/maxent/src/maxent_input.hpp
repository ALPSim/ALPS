/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 1998-2026 ALPS Collaboration
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

// The parameters MaxEnt reads, in the pattern of <alps/input/*.hpp>. They are
// read here because those readers belong to ALPS::alps, and ALPS::maxent links
// without it.
#pragma once

#include <alps/params.hpp>

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace alps { namespace input {

// Defines every parameter MaxEnt reads, with its type and default, except the
// per-point keys X_i, SIGMA_i and TAU_i (i > 0).
void define_maxent_parameters(params& p);

// The values of the parameters define_maxent_parameters defined. A field that
// only some default models read is empty if its key is not given.
struct maxent_parameters {
  // general
  bool text_output;                  // TEXT_OUTPUT (false): also write results as text files
  bool verbose;                      // VERBOSE (false)
  bool self;                         // SELF (false): the input is a self energy
  bool backcontinue;                 // BACKCONTINUE (false): continue the spectra back to the imaginary axis
  bool generate_err;                 // GENERATE_ERR (false): bootstrap error bars
  std::uint_fast32_t seed;           // SEED (42) of the bootstrap
  int max_it;                        // MAX_IT (1000): iterations of the fit
  int max_time;                      // MAX_TIME (60) in seconds
  int n_alpha;                       // N_ALPHA (60), at least 2
  double alpha_min;                  // ALPHA_MIN (0.01)
  double alpha_max;                  // ALPHA_MAX (20)
  // input data
  double beta;                       // BETA, else 1/T
  int ndat;                          // NDAT: number of data points
  double norm;                       // NORM (1): norm of the data
  std::string data;                  // DATA (""): data file; empty: x and sigma_x instead
  bool data_in_hdf5;                 // DATA_IN_HDF5 (false): DATA is an HDF5 file
  std::string covariance_matrix;     // COVARIANCE_MATRIX (""): text file, or any name for /Covariance in an
                                     // HDF5 DATA file, where a given but empty value reads "HDF5"; empty: errors instead
  double cm_eigenvalue_cutoff;       // CM_EIGENVALUE_CUTOFF (1e-10) of the covariance matrix
  std::vector<double> x;             // X_0, X_1, ... up to NDAT or the first one missing; only without DATA
  std::vector<double> sigma_x;       // SIGMA_0, SIGMA_1, ... likewise; only without COVARIANCE_MATRIX
  std::vector<double> tau;           // TAU_i, else i*BETA/(NDAT-1); only for DATASPACE=time
  bool enforce_normalization;        // ENFORCE_NORMALIZATION (false): replace the last data point by the normalization
  double sigma_normalization;        // SIGMA_NORMALIZATION: its error; 0 without ENFORCE_NORMALIZATION
  // kernel
  std::string dataspace;             // DATASPACE (time): time, frequency or legendre
  std::string kernel;                // KERNEL (fermionic): fermionic, bosonic, anomalous, tzero or boris
  bool particle_hole_symmetry;       // PARTICLE_HOLE_SYMMETRY (false)
  // real-frequency grid
  double omega_max;                  // OMEGA_MAX (10)
  double omega_min;                  // OMEGA_MIN, else -OMEGA_MAX
  int nfreq;                         // NFREQ (1000)
  std::string frequency_grid;        // FREQUENCY_GRID (linear)
  double cut;                        // CUT (0.01) of the Lorentzian grids
  double spread;                     // SPREAD (4) of the quadratic grid
  double log_min;                    // LOG_MIN (1e-4) of the log grid
  // default model
  std::string default_model;         // DEFAULT_MODEL (flat): a model name, else the file with a tabulated model
  double norm1;                      // NORM1 (0.5)
  double shift;                      // SHIFT (0)
  double shift1;                     // SHIFT1 (0)
  std::optional<double> shift2;      // SHIFT2
  std::optional<double> sigma;       // SIGMA
  std::optional<double> sigma1;      // SIGMA1
  std::optional<double> sigma2;      // SIGMA2
  std::optional<double> gamma;       // GAMMA
  std::optional<double> gamma1;      // GAMMA1
  std::optional<double> gamma2;      // GAMMA2
  std::optional<double> lambda;      // LAMBDA
  std::optional<double> bose_norm;   // BOSE_NORM
};

// Reads parameters on which define_maxent_parameters has been called. Takes a
// copy, in which it defines the per-point keys.
maxent_parameters read_maxent_parameters(params p);

} }
