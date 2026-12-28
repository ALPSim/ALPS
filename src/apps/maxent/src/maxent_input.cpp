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

// Adapted from CQMP/Maxent src/maxent_simulation.cpp, src/maxent_params.cpp
// and src/maxent_kernel.cpp at e727650a1f0a427e95efebc409d907b4c84011ec.

#include "maxent_input.hpp"
#include "maxent_string.hpp"

#include <stdexcept>

namespace alps { namespace input {

namespace {
// Whether a parameter was given: supplied as text, or assigned a value.
bool given(const params& p, const std::string& name) {
  return p.supplied(name) || p.exists(name);
}
// Upstream defines these without a default, since only some inputs and
// default models read them. ALPS rejects missing parameters before a run, so
// they are defined only when given.
void define_optional(params& p, const std::string& name, const std::string& descr) {
  if (given(p, name)) p.define<double>(name, descr);
}
std::optional<double> read_optional(const params& p, const std::string& name) {
  if (!p.exists(name)) return std::nullopt;
  return p[name].as<double>();
}
// The values of prefix0, prefix1, ... up to count or the first one missing.
std::vector<double> read_points(const params& p, const std::string& prefix, int count) {
  std::vector<double> values;
  for (int i = 0; i < count && p.exists(prefix + std::to_string(i)); ++i)
    values.push_back(p[prefix + std::to_string(i)].as<double>());
  return values;
}
}

///define parameter defaults
void define_maxent_parameters(params &p){
  p.description("Maxent - a utility for " 
    "performing analytic continuation \n \t using the method of Maximum Entropy\n");
  //---------------------------------
  //    General
  //---------------------------------
  p.define<bool>("DATA_IN_HDF5",false,"true if data is in HDF5 format");
  // ALPS: text output and backcontinuation stay opt-in, as in its earlier solver.
  p.define<bool>("TEXT_OUTPUT",false,"true if results should be output to text files");
  p.define<bool>("VERBOSE",false,"true to print verbose output");
  p.define<bool>("SELF",false,"input is a self energy");
  p.define<int>("MAX_IT",1000,"Maximum Iterations for the fitting routine");
  p.define<int>("N_ALPHA",60,"Number of alpha samples");
  // ALPS: the alpha grid and its probability need at least two points.
  if (p.exists("N_ALPHA") && p["N_ALPHA"].as<int>() < 2)
    throw std::invalid_argument("N_ALPHA must be at least 2");
  p.define<double>("ALPHA_MIN",0.01,"Minimum alpha");
  p.define<double>("ALPHA_MAX",20,"Maximum alpha");
  p.define<double>("NORM",1.0,"NORM");
  p.define<bool>("BACKCONTINUE",false,"Output A(omega) back to imaginary axis");
  p.define<bool>("GENERATE_ERR",false,"Generate a bootstrap approximation for error bars");
  // ALPS: mcbase's SEED default of 42 instead of upstream's 0.
  p.define<unsigned int>("SEED",42,"Seed for reproducible bootstrap error bars");
  //*********************************
  // ALPS: T may be given instead of BETA.
  if (given(p, "T")) p.define<double>("T","temperature; BETA = 1/T unless BETA is given");
  if (given(p, "T") && !given(p, "BETA"))
    p.define<double>("BETA",1./p["T"].as<double>(),"beta, inverse temperature");
  else
    p.define<double>("BETA","beta, inverse temperature");
  p.define<int>("NDAT","# of input points");
  p.define<std::string>("DATA","","data file input");
  p.define<std::string>("COVARIANCE_MATRIX","","name of covariance matrix file");
  p.define<double>("CM_EIGENVALUE_CUTOFF",1e-10, "Cutoff for eigenvalues of the covariance matrix");
  p.define<std::string>("BASENAME","","Specified output name (generated if not given)");
  // ALPS: no MODEL_RUNS; the entry point runs one default model.
  define_optional(p, "X_0","G input for param file entry");
  define_optional(p, "SIGMA_0","G error input for param file entry");
  define_optional(p, "TAU_0","Used for input tau points");
  // ALPS: the run's time limit and its normalization constraint.
  p.define<int>("MAX_TIME",60,"time limit in seconds");
  p.define<bool>("ENFORCE_NORMALIZATION",false,"add the normalization as a data point with error SIGMA_NORMALIZATION");
  if (p["ENFORCE_NORMALIZATION"].as<bool>())
    p.define<double>("SIGMA_NORMALIZATION","error of the normalization data point");


  //---------------------------------
  //      Default Model
  //---------------------------------
  p.define<double>("OMEGA_MAX",10,"Maximum frequency for A(omega) grid");
  define_optional(p, "OMEGA_MIN","Minimum frequency, or =-OMEGA_MAX");
  p.define<std::string>("DEFAULT_MODEL","flat","Default model for entropy");
  p.define<double>("NORM1",0.5,"for Two Gaussians model");
  p.define<double>("SHIFT",0.0,"shift of a model");
  p.define<double>("SHIFT1",0.0,"for Two Gaussians model");
  define_optional(p, "SHIFT2","for Two Gaussians model");
  define_optional(p, "SIGMA1","for Two Gaussians model");
  define_optional(p, "SIGMA2","for Two Gaussians model");
  define_optional(p, "SIGMA","stddev - For Gaussian models");
  define_optional(p, "GAMMA","width of Lorentzian model"); 
  define_optional(p, "GAMMA1","for Two Lorentzian models");
  define_optional(p, "GAMMA2","for Two Lorentzian models");

  define_optional(p, "LAMBDA","for ___ExpDecay models");
  define_optional(p, "BOSE_NORM","General Double Gaussian Norm");
  
  //---------------------------------
  //    Grid
  //---------------------------------
  p.define<double>("CUT",0.01,"cut for lorentzian grids");
  p.define<double>("SPREAD",4,"spread for quadratic grid");
  p.define<double>("LOG_MIN",1.0e-4,"log_min for log grid");
  p.define<int>("NFREQ",1000,"Number of A(omega) frequencies");
  // ALPS: the default grid stays linear, as in its earlier solver.
  p.define<std::string>("FREQUENCY_GRID","linear","Type of frequency grid");

  //---------------------------------
  //    Kernel
  //---------------------------------
  p.define<std::string>("DATASPACE","time","Time or Frequency space");
  p.define<std::string>("KERNEL","fermionic","Type of kernel: Fermionic,Bosonic,TZero,Legendre"); 
  p.define<bool>("PARTICLE_HOLE_SYMMETRY",false,"Set =true if particle hole symmetric"); 

  // In ALPS HDF5 input, supplying this parameter selects /Covariance even
  // when its value is empty; an absent parameter selects /Error instead. Only
  // supplied text can tell the two apart once the default is in place, and
  // every call re-derives the marker, since define() re-reads that text.
  if (p["DATA_IN_HDF5"].as<bool>() && p.supplied("COVARIANCE_MATRIX")
      && p["COVARIANCE_MATRIX"].as<std::string>().empty())
    p["COVARIANCE_MATRIX"] = std::string("HDF5");
  // The upstream backcontinuation uses the error-scaled kernel. After a
  // covariance rotation its rows no longer label the original input grid.
  if (p["BACKCONTINUE"].as<bool>() && !p["COVARIANCE_MATRIX"].as<std::string>().empty())
    throw std::invalid_argument("BACKCONTINUE with COVARIANCE_MATRIX is not supported");
}

maxent_parameters read_maxent_parameters(params p) {
  maxent_parameters r;
  r.text_output = p["TEXT_OUTPUT"];
  r.verbose = p["VERBOSE"];
  r.self = p["SELF"];
  r.backcontinue = p["BACKCONTINUE"];
  r.generate_err = p["GENERATE_ERR"];
  r.seed = p["SEED"].as<std::uint_fast32_t>();
  r.max_it = p["MAX_IT"];
  r.max_time = p["MAX_TIME"];
  r.n_alpha = p["N_ALPHA"];
  r.alpha_min = p["ALPHA_MIN"];
  r.alpha_max = p["ALPHA_MAX"];
  r.beta = p["BETA"];
  r.ndat = p["NDAT"];
  r.norm = p["NORM"];
  r.data = p["DATA"].as<std::string>();
  r.data_in_hdf5 = p["DATA_IN_HDF5"];
  r.covariance_matrix = p["COVARIANCE_MATRIX"].as<std::string>();
  r.cm_eigenvalue_cutoff = p["CM_EIGENVALUE_CUTOFF"];
  r.enforce_normalization = p["ENFORCE_NORMALIZATION"];
  r.sigma_normalization = r.enforce_normalization ? p["SIGMA_NORMALIZATION"].as<double>() : 0.;
  r.dataspace = p["DATASPACE"].as<std::string>();
  r.kernel = p["KERNEL"].as<std::string>();
  r.particle_hole_symmetry = p["PARTICLE_HOLE_SYMMETRY"];
  r.omega_max = p["OMEGA_MAX"];
  r.omega_min = p.exists("OMEGA_MIN") ? p["OMEGA_MIN"].as<double>() : -r.omega_max; //we had a 0 here in the bosonic case. That's not a good idea if you're continuing symmetric functions like chi(omega)/omega. Change omega_min to zero manually if you need it.
  r.nfreq = p["NFREQ"];
  r.frequency_grid = p["FREQUENCY_GRID"].as<std::string>();
  r.cut = p["CUT"];
  r.spread = p["SPREAD"];
  r.log_min = p["LOG_MIN"];
  r.default_model = p["DEFAULT_MODEL"].as<std::string>();
  r.norm1 = p["NORM1"];
  r.shift = p["SHIFT"];
  r.shift1 = p["SHIFT1"];
  r.shift2 = read_optional(p, "SHIFT2");
  r.sigma = read_optional(p, "SIGMA");
  r.sigma1 = read_optional(p, "SIGMA1");
  r.sigma2 = read_optional(p, "SIGMA2");
  r.gamma = read_optional(p, "GAMMA");
  r.gamma1 = read_optional(p, "GAMMA1");
  r.gamma2 = read_optional(p, "GAMMA2");
  r.lambda = read_optional(p, "LAMBDA");
  r.bose_norm = read_optional(p, "BOSE_NORM");

  if (r.data.empty()) {
    //if using input file with X_i, need to define them first
    for (int i = 1; i < r.ndat; ++i) {
      //first check for explictly assigned
      std::string x_str = "X_"+std::to_string(i);
      if(!p.defined(x_str)){
        p.define<double>(x_str,"");
        p.define<double>("SIGMA_"+std::to_string(i),"");
      }
    }
    r.x = read_points(p, "X_", r.ndat);
    if (r.covariance_matrix.empty())
      r.sigma_x = read_points(p, "SIGMA_", r.ndat);
  }

  std::string dataspace_name = r.dataspace;
  to_lower(dataspace_name);
  if (dataspace_name == "time") {
    const double T = 1./r.beta;
    for (int i=0; i<r.ndat; ++i) {
      const std::string key = "TAU_" + std::to_string(i);
      // ALPS: TAU_i override a uniform grid, point by point, for every input.
      if (!p.defined(key) && p.supplied(key)) p.define<double>(key, "");
      r.tau.push_back(p.exists(key) ? p[key].as<double>() : i / ((r.ndat-1)*T));
    }
  }
  return r;
}

} }
