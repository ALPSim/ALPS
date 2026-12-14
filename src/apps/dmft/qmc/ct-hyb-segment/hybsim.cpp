/****************************************************************************
 *
 * ALPS DMFT Project
 *
 * Copyright (C) 2012 by Emanuel Gull <egull@umich.edu>,
 *                       Hartmut Hafermann <hafermann@cpht.polytechnique.fr>
 *
 *  based on an earlier version by Philipp Werner and Emanuel Gull
 *
 *
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
 *
 *****************************************************************************/
#ifndef HYB_SIM_MAIN
#define HYB_SIM_MAIN
#endif

#include <iomanip>
#include"hyb.hpp"

// Internal to ALPS::cthyb_segment: keeps its classes apart from ALPS::cthyb's.
namespace cthyb_segment {

hybridization::hybridization(const alps::params &parms, int crank_)
  : hybridization(parms, crank_, alps::input::read_ct_hyb_segment_parameters(parms))
{
}

hybridization::hybridization(const alps::params &parms, int crank_, const alps::input::ct_hyb_segment_parameters &input)
  : alps::mcbase(parms, crank_),
  crank(crank_),
  local_config(input),
  hyb_config(input)
{
  VERBOSE = input.verbose;
  show_info(input,crank);

  //initializing general simulation constants
    nacc.resize(6);
    nprop.resize(6);
    update_type.push_back("change zero state   ");
    update_type.push_back("insert segment      ");
    update_type.push_back("remove segment      ");
    update_type.push_back("insert anti-segment ");
    update_type.push_back("remove anti-segment ");
    update_type.push_back("swap segment        ");
    sweeps=0;                                  //Sweeps currently done
  thermalization_sweeps = input.thermalization;                                    //Sweeps to be done for thermalization
  total_sweeps = input.sweeps;                                                     //Sweeps to be done in total
  n_orbitals = input.n_orbitals;                                                   //number of orbitals
  sign = 1.;                                                                       //fermionic sign. plus or minus one.

  //initializing physics parameters
  beta = input.beta;                                                               //inverse temperature

  //initializing updates parameters
  N_meas = input.n_meas;                                                           //number of updates per measurement
  N_hist_orders = input.n_histogram_orders;                                        //number of orders that are measured for the order histogram

  //initializing measurement parameters
  spin_flip = input.spinflip;                                                      //whether to perform spin-flip updates
  MEASURE_nnt = input.measure_nnt;                                                 //measure density-density correlation function in imaginary time
  MEASURE_nnw = input.measure_nnw;                                                 //measure density-density correlation function in frequency
  MEASURE_nn = input.measure_nn;                                                   //measure density-density correlation function at equal times
  MEASURE_g2w = input.measure_g2w;                                                 //measure two-particle Green function
  MEASURE_h2w = input.measure_h2w;                                                 //measure higher-order two-particle correlator
  MEASURE_freq = input.measure_freq;                                               //measure in frequency space
  MEASURE_legendre = input.measure_legendre;                                       //measure in legendre polynomials
  MEASURE_sector_statistics = input.measure_sector_statistics;                     //measure sector statistics
  N_w = input.n_matsubara;                                                         //number of Matsubara frequencies for gw
  N_l = input.n_legendre;                                                          //number of Legendre polynomial coefficients
  N_t = input.n_tau;                                                               //number of tau slices for gt
  N_nn = input.n_nn;                                                               //number of tau-points on which density density correlator is measured
  N_w2 = 2 * input.n_w2;                                                           //number of fermionic Matsubara frequency points for two-particle measurements
  N_W = input.n_W;                                                                 //number of bosonic Matsubara frequency points for two-particle measurements
  N_w_aux = (N_w2+N_W>1 ? N_w2+N_W-1 : 0);                                         //number of Matsubara frequency points for the measurment of M(w1,w2)

  //create measurement objects
  create_measurements();

  if(crank==0){
    std::cout<<"Hybridization Expansion Simulation CT-HYB"<<std::endl;
    std::cout<<"Part of the ALPS DMFT Project"<<std::endl;
    std::cout<<"Usage requires citation of the ALPS CT-HYB paper and the ALPS paper"<<std::endl;
    std::cout<<"Refer to the documentation for more information."<<std::endl;
  }
  std::cout<<"process " << crank << " starting simulation"<<std::endl;
}

void hybridization::show_info(const alps::input::ct_hyb_segment_parameters &input, int crank){
  if(!input.verbose) return;

//provide info on what is measured and how long the simulation will run
if(!crank){
  std::cout << "measuring gt" << std::endl;
  if(input.measure_freq) std::cout << "measuring gw" << std::endl << "measuring fw" << std::endl;
  if(input.measure_legendre) std::cout << "measuring gl" << std::endl << "measuring fl" << std::endl;
  if(input.measure_g2w) std::cout << "measuring g2w" << std::endl;
  if(input.measure_h2w) std::cout << "measuring h2w" << std::endl;
  if(input.measure_nn) std::cout << "measuring nn" << std::endl;
  if(input.measure_nnt) std::cout << "measuring nnt" << std::endl;
  if(input.measure_nnw) std::cout << "measuring nnw" << std::endl;
  if(input.measure_sector_statistics) std::cout << "measuring sector statistics" << std::endl;
  if(input.compute_vertex) std::cout << "vertex will be computed" << std::endl;
  if(input.ret_int_k) std::cout << "using retarded interaction" << std::endl;
  if(input.u_matrix) std::cout << "reading U matrix from file " << named_value("U_MATRIX",*input.u_matrix) << std::endl;
  if(input.mu_vector) std::cout << "reading MU vector from file " << named_value("MU_VECTOR",*input.mu_vector) << std::endl;
  std::cout << "Simulation scheduled to run " << named_value("MAX_TIME",input.max_time) << " seconds" << std::endl << std::endl;
}
return;
}


std::ostream &operator<<(std::ostream &os, const hybridization &hyb){
  os<<cred<<"-----------------------------------------------------------------------------------"<<cblack<<std::endl;
  os<<hyb.local_config<<std::endl;
  os<<hyb.hyb_config<<std::endl;
  os<<cred<<"-----------------------------------------------------------------------------------"<<cblack<<std::endl;
  return os;
}
std::ostream &operator<<(std::ostream &os, const segment &s){
  os<<"( "<<s.t_start_<<" , "<<s.t_end_<<" ) ";
  return os;
}

void hybridization::define_parameters(parameters_type & parameters) {
    // If the parameters are restored, they exist
    if (parameters.is_restored()) {
        return;
    }
    // Adds the parameters of the base class
    alps::mcbase::define_parameters(parameters);
    // Adds the convenience parameters (for save/load)
    // alps::define_convenience_parameters(parameters);
    // Define ct-hyb related parameters
    alps::input::define_ct_hyb_segment_parameters(parameters);
}

}  // namespace cthyb_segment
