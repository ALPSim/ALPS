/*****************************************************************************
 *
 * ALPS DMFT Project
 *
 * Copyright (C) 2005 - 2009 by Emanuel Gull <gull@phys.columbia.edu>
 *                              Philipp Werner <werner@itp.phys.ethz.ch>,
 *                              Sebastian Fuchs <fuchs@theorie.physik.uni-goettingen.de>
 *                              Matthias Troyer <troyer@comp-phys.org>
 *
 *
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#include "interaction_expansion.hpp"
#include <complex>
#include <alps/alea/observables.hpp>
#include <alps/scheduler/montecarlo.h>
#include <alps/osiris/dump.h>
#include <alps/osiris/std/vector.h>







///this function is called at the start of the simulation for allocation of
///memory for the ALPS observables. It is also called at the start of every DMFT
///iteration.
void InteractionExpansionRun::initialize_observables(void) 
{
  if(measurements.has("Sign")){
    measurements = alps::alea::observable_set();
  }
  measurements<<alps::alea::observable("Sign");
  measurements<<alps::alea::observable("PertOrder");  
  if(measurement_method==selfenergy_measurement_itime_rs) {
    for(unsigned int flavor=0;flavor<n_flavors;++flavor){
      for(unsigned int i=0;i<n_site;++i){
        for(unsigned int j=0;j<n_site;++j){
          std::stringstream obs_name;
          obs_name<<"W_"<<flavor<<"_"<<i<<"_"<<j;
          measurements<<alps::alea::observable(obs_name.str().c_str()).signed_by("Sign");
        }
      }
    }
  }
  else {
    for(unsigned int flavor=0;flavor<n_flavors;++flavor){
      for (unsigned int k=0; k<n_site; k++) {                   
        std::stringstream obs_name_real, obs_name_imag;
        obs_name_real<<"Wk_real_"<<flavor<<"_"<<k << "_" << k;
        obs_name_imag<<"Wk_imag_"<<flavor<<"_"<<k << "_" << k;
        measurements<<alps::alea::observable(obs_name_real.str().c_str()).signed_by("Sign");
        measurements<<alps::alea::observable(obs_name_imag.str().c_str()).signed_by("Sign");
      }
    }
  }
  measurements << alps::alea::observable("densities").signed_by("Sign");
  for(unsigned int flavor=0;flavor<n_flavors;++flavor)
    measurements << alps::alea::observable("densities_"+std::to_string(flavor)).signed_by("Sign");
  measurements << alps::alea::observable("density_correlation").signed_by("Sign");
  measurements << alps::alea::observable("n_i n_j").signed_by("Sign");
  for(unsigned int flavor=0;flavor<n_flavors;++flavor){
    for(unsigned int i=0;i<n_site;++i){
      std::stringstream density_name, sz_name;
      density_name<<"density_"<<flavor<<"_"<<i;
      measurements<<alps::alea::observable(density_name.str().c_str()).signed_by("Sign");
    }
  }
  for(unsigned int i=0;i<n_site;++i){
    std::stringstream sz_name, sz2_name, sz0_szj_name;
    sz_name<<"Sz_"<<i;
    sz2_name<<"Sz2_"<<i;
    sz0_szj_name<<"Sz0_Sz"<<i;
    measurements<<alps::alea::observable(sz_name.str().c_str()).signed_by("Sign");
    measurements<<alps::alea::observable(sz2_name.str().c_str()).signed_by("Sign");
    measurements<<alps::alea::observable(sz0_szj_name.str().c_str()).signed_by("Sign");
  }
  //acceptance probabilities
  // fraction of the updates at order MAX_ORDER, unsigned like the acceptances
  measurements<<alps::alea::observable("MaxOrderReached");
  measurements<<alps::alea::observable("VertexInsertion");
  measurements<<alps::alea::observable("VertexRemoval");
  measurements.reset();
}




///this function is called whenever measurements should be performed. Depending
///on the value of  measurement_method it will choose one particular
///measurement function. 
void InteractionExpansionRun::measure_observables() 
{
  //measure the fermionic sign
  measurements["Sign"]<<sign;
  measurements["MaxOrderReached"]<<(steps_since_measurement ? double(steps_at_max_order)/steps_since_measurement : 0.);
  steps_at_max_order=0;
  steps_since_measurement=0;
  //measure the expansion order (perturbation order)
  std::valarray<double> pert_order(n_flavors);
  for(unsigned int i=0;i<n_flavors;++i) { 
      assert(M[i].matrix().rows() == M[i].matrix().cols());
    pert_order[i]=M[i].matrix().rows();
  }
  measurements["PertOrder"] << pert_order;

  //measure observables in frequency space
  if (measurement_method == selfenergy_measurement_matsubara){
    compute_W_matsubara();
  }
  //measure observables in imaginary time space
  else if (measurement_method == selfenergy_measurement_itime_rs){
    compute_W_itime();
  }
}


