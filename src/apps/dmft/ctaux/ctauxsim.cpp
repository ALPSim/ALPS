/*****************************************************************************
 *
 * ALPS DMFT Project
 *
 * Copyright (C) 2009-2026 by Emanuel Gull
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

/// @file ctauxsim.cpp
/// @brief parameters, construction and the Monte Carlo loop of the CT-AUX solver

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

#include "ctauxsim.h"
#include "ctauxnames.h"

namespace {
/// the two-particle channels the parameters ask for; none without the measurement
void fourpoint_channels(const alps::input::ctaux_parameters &p, bool &ph, bool &pp){
  const std::string &type=p.fourpoint_meas_type;
  if(type!="NONE" && type!="MEAS_SPIN_CHANNEL_VERTEX")
    throw std::invalid_argument("ctaux.FOURPOINT_MEAS_TYPE must be NONE or MEAS_SPIN_CHANNEL_VERTEX");
  const std::string &channels=p.fourpoint_channels;
  if(channels!="PH" && channels!="PP" && channels!="BOTH")
    throw std::invalid_argument("ctaux.FOURPOINT_CHANNELS must be PH, PP or BOTH");
  const bool measure=(type=="MEAS_SPIN_CHANNEL_VERTEX");
  ph=measure && channels!="PP";
  pp=measure && channels!="PH";
}
}

std::string CTAUX::citation_component(const alps::input::ctaux_parameters &p){
  bool ph, pp;
  fourpoint_channels(p, ph, pp);
  return ph ? (pp ? "ctaux_ph_pp" : "ctaux_ph") : (pp ? "ctaux_pp" : "ctaux");
}

namespace {
ClusterTransformer *init_CT(const alps::input::dca_cluster_parameters &p){
  if(p.afm_selfconsistency || p.co_selfconsistency)
    return new DoubleCellClusterTransformer(p);
  return new NormalStateClusterTransformer(p);
}
}

CTAUX::CTAUX(const alps::params &parms, int crank)
: CTAUX(parms, crank, alps::input::read_ctaux_parameters(parms)) {}

CTAUX::CTAUX(const alps::params &parms, int crank, const alps::input::ctaux_parameters &p)
: alps::mcbase(parms, crank),
beta(p.cluster.beta),
temperature(1./beta),
u(p.cluster.U),
n_sites(p.cluster.sites),
double_cell(p.cluster.afm_selfconsistency || p.cluster.co_selfconsistency),
n_tau(p.n_tau),
n_tau_plus_one(1+n_tau),
n_matsubara(p.cluster.n_matsubara),
N_meas(p.n_meas),
nflip(p.nflip),
start_slices(p.start_slices),
max_orders(3000),
recompute_interval(p.recompute_interval),
measure_time(crank==0),
K(p.K),
almost_zero(1.e-16),
CT(init_CT(p.cluster)),
green0(alps::gf::itime_r1_r2_sigma_gf(alps::gf::itime_mesh(beta, n_tau_plus_one), CT->real_space_mesh(), CT->real_space_mesh(), alps::gf::index_mesh(2))),
green0_matsubara_kspace(alps::gf::omega_k_sigma_gf(alps::gf::matsubara_positive_mesh(beta, n_matsubara), CT->momentum_mesh(), alps::gf::index_mesh(2))),
sign(1.),
phani_kmax(p.kmax),
phani_maxins(phani_kmax*0.5),
phani_curins(0),
G_up(phani_maxins+start_slices, phani_kmax),
G_dn(phani_maxins+start_slices, phani_kmax),
mpi_rank(crank),
sweeps(0),
total_sweeps(p.sweeps),
thermalization_sweeps(p.thermalization)
{
  // Out of these ranges gamma is NaN or no update is ever proposed, and the
  // simulation would silently return the U = 0 result; a recompute interval of
  // 0 divides by zero, and N_MEAS < 1 never completes a sweep.
  if(u<0) throw std::invalid_argument("U must be >= 0; CT-AUX with the decoupling used here needs a repulsive U");
  if(!(K>0)) throw std::invalid_argument("ctaux.K must be > 0");
  if(phani_kmax<2 || phani_kmax%2!=0) throw std::invalid_argument("ctaux.KMAX must be even and >= 2");
  if(p.recompute_interval<1) throw std::invalid_argument("ctaux.RECOMPUTE_INTERVAL must be >= 1");
  if(N_meas<1) throw std::invalid_argument("ctaux.N_MEAS must be >= 1");
  if(nflip<0) throw std::invalid_argument("ctaux.NFLIP must be >= 0");
  if(start_slices<0) throw std::invalid_argument("ctaux.START_SLICES must be >= 0");

  std::cout<<"initializing green0"<<std::endl;
  initialize_green0(p.infile);

  // cosh(gamma) = 1 + beta U n_sites/(2K)
  double coshgamma=1+u*beta*n_sites/(2.*K);
  gamma=acosh(coshgamma);
  exp_gamma=std::exp(gamma);
  exp_mgamma=std::exp(-gamma);
  inv_expgammam1=1./(std::exp(gamma)-1);
  inv_expmgammam1=1./(std::exp(-gamma)-1);
  if(mpi_rank==0)
    std::cout<<"gamma is: "<<gamma<<std::endl;

  // the initial configuration: start_slices random auxiliary spins
  spins.resize(start_slices);
  old_spins.resize(start_slices);
  times.resize(start_slices);
  sites.resize(start_slices);
  for (int i=0; i<start_slices; i++){
    spins[i] = random()<0.5?-1:1;
    times[i] = random()*beta;
    sites[i] = (int)(random()*n_sites);
    old_spins[i]=spins[i];
  }
  order=start_slices;
  Gamma_inv_up.resize(phani_kmax); Gamma_inv_dn.resize(phani_kmax); Gamma_inv_up.resize(0); Gamma_inv_dn.resize(0);
  s_up.resize(phani_kmax); s_dn.resize(phani_kmax); s_up.clear(); s_dn.clear();
  w_up.resize(phani_kmax); w_dn.resize(phani_kmax); w_up.clear(); w_dn.clear();
  dinv_up.resize(phani_kmax); dinv_dn.resize(phani_kmax); dinv_up.clear(); dinv_dn.clear();
  G_up.clear(); G_dn.clear();

  update_from_zero();
  order=N_up.size();

  fourpoint_channels(p, measure_ph, measure_pp);
  measure_fourpoint=measure_ph || measure_pp;
  n_omega4=p.n_omega4;
  n_omega4_bose=p.n_omega4_bose;
  w4_range=n_omega4+n_omega4_bose;
  if(measure_fourpoint){
    if(double_cell) throw std::invalid_argument("ctaux: the two-particle measurement is implemented for the normal state only");
    if(n_omega4<1 || n_omega4_bose<0) throw std::invalid_argument("ctaux: the two-particle measurement needs NOMEGA4 >= 1 and NOMEGA4_BOSE >= 0");
    if(w4_range>n_matsubara) throw std::invalid_argument("ctaux: the two-particle measurement needs NMATSUBARA >= NOMEGA4 + NOMEGA4_BOSE");
    const auto &k_points=green0_matsubara_kspace.mesh2().points();
    dimensionality=k_points.shape()[1];
    if(dimensionality>2) throw std::invalid_argument("ctaux: the two-particle measurement is implemented for one- and two-dimensional clusters");
    momenta.assign(n_sites, std::vector<double>(dimensionality));
    for(int k=0;k<n_sites;++k)
      for(int d=0;d<dimensionality;++d)
        momenta[k][d]=k_points(k,d);
    set_k_vectors_to_sample();
  }

  measurements<<obs_t("Sign");
  measurements<<vec_obs_t("density_up");
  measurements<<vec_obs_t("density_down");
  measurements<<vec_obs_t("density");
  measurements<<vec_obs_t("doubleoc");
  measurements<<vec_obs_t("Sz");
  measurements<<vec_obs_t("Sz_2");
  measurements<<obs_t("Sz_2_tot");
  measurements<<obs_t("Sz_tot");
  measurements<<vec_obs_t("ni_nj");
  measurements<<obs_t("order");
  measurements<<vec_obs_t("orders");
  if(!double_cell){
    for(int k=0;k<n_sites;++k)
      for(int spin=0;spin<2;++spin)
        for(const char *part : {"re", "im"})
          measurements<<vec_obs_t(ctaux_names::G_omega(spin, part, k));
  }else{
    for(int k=0;k<n_sites; k+=2)
      for(int spin=0;spin<2;++spin)
        for(const char *part : {"re", "im"})
          for(const char *block : ctaux_names::blocks)
            measurements<<vec_obs_t(ctaux_names::G_omega_block(spin, part, block, k));
  }
  if(measure_fourpoint) define_fourpoint_observables(p.fourpoint_binning);

  start_time=system_clock::now();
  end_time=start_time+ std::chrono::seconds(p.max_time);
  if(mpi_rank==0) std::cout<<"start time="<<print_hr_time(start_time)<<" estimated end time="<<print_hr_time(end_time)<<" required run time="<<p.max_time<<std::endl;
}

void CTAUX::update(){
  for(int z=0;z<N_meas;++z){
    if(measure_time) update_start=system_clock::now();
    // a submatrix step of phani_maxins insertion or removal attempts
    if(measure_time) green0_start=system_clock::now();
    compute_new_green0();
    if(measure_time) r_start=system_clock::now();
    compute_r_tilde();
    if(measure_time) sspin_start=system_clock::now();
    for (int i=0; i<phani_maxins; i++){
      update_single_spin();
    }
    // the O(k^2 N) step: N for the new configuration
    if(measure_time) recomp_start=system_clock::now();
    recompute_green_function();
    if(measure_time) recomp_end=system_clock::now();
    // nflip spin-flip submatrix steps
    for(int i=0;i<nflip;++i){
      flip_kmax_spins();
    }
    if(measure_time) update_end=system_clock::now();
    if(sweeps % recompute_interval==0){
      update_from_zero();
    }
    sweeps++;

    if(measure_time){
      update_duration+=update_end-update_start;
      green0_duration+=r_start-green0_start;
      r_duration+=sspin_start-r_start;
      spinupdate_duration+=recomp_start-sspin_start;
      recomp_duration+=recomp_end-recomp_start;
    }
  }
}

void CTAUX::measure(){
  if(!is_thermalized()) return;
  if(measure_time) meas_start=system_clock::now();
  green_function_frequency();
  if(measure_fourpoint) recompute_green_matsubara_kspace_4point();
  std::vector<double> orders(max_orders,0);
  if(spins.size()<(unsigned int)max_orders) orders[spins.size()]++;
  measurements["orders"]<<orders;
  measurements["order"]<<(double)(spins.size());

  // rank 0 prints the timings of the first 10 recompute intervals
  if(measure_time && (sweeps%recompute_interval==0)){
    if(mpi_rank==0 && sweeps>recompute_interval){
      std::cout<<"Rank 0 reporting timings in milliseconds:\n";
      std::cout<<"meas time: "<<(std::chrono::duration<double, std::milli>(system_clock::now()-meas_start)).count()<<std::endl;
      std::cout<<"update time: "<<update_duration.count()<<std::endl;
      std::cout<<"-> green0 time: "<<green0_duration.count()<<std::endl;
      std::cout<<"-> r time: "<<r_duration.count()<<std::endl;
      std::cout<<"-> spinupdate time: "<<spinupdate_duration.count()<<std::endl;
      std::cout<<"-> recomp time: "<<recomp_duration.count()<<std::endl;
    }
    update_duration=std::chrono::duration<double, std::milli>::zero();
    green0_duration=std::chrono::duration<double, std::milli>::zero();
    spinupdate_duration=std::chrono::duration<double, std::milli>::zero();
    r_duration=std::chrono::duration<double, std::milli>::zero();
    recomp_duration=std::chrono::duration<double, std::milli>::zero();
    if(sweeps==10*recompute_interval){
      if (mpi_rank==0) std::cout<<"stopping timing output."<<std::endl;
    }
    if(sweeps>10*recompute_interval){
      measure_time=false;
    }
  }
}

double CTAUX::fraction_completed() const {
  if(sweeps<thermalization_sweeps || total_sweeps==0) return 0.;
  return (double)(sweeps-thermalization_sweeps)/(double)total_sweeps;
}

bool CTAUX::time_is_up() const {
  return system_clock::now()>=end_time;
}
