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
/// @brief implementation of the ctaux solver

#include <cmath>
#include <limits>
#include <iomanip>
#include <ctime>
#include <chrono>
#include "cluster.h"
#include "ctauxsim.h"


void CTAUX::define_parameters(alps::params &p){
  //physics parameters
  p.define<double>("BETA","inverse temperature");
  //p.define<double>("U","interaction"); now neeeded in SC and defined there.
  p.define<double>("t","hopping parameter");
  p.define<double>("tprime",0.,"next-nearest-neighbor hopping parameter");
  p.define<double>("MU","chemical potential");
  p.define<int>("FLAVORS",2,"number of spins");
  p.define<int>("N","number of imaginary time points");
  p.define<int>("NMATSUBARA","number of Matsubara frequencies");
  p.define<int>("MAX_TIME","maximum solver runtime");
  
  //base class parameters
  p.define<int>("Tmax", 60, "required by base class: max wait time between checking if finished");
  p.define<int>("Tmin", 10,"required by base class: min wait time between checking if finished");
  p.define<int>("SEED", 42, "Random number seed");

  //basic algorithm parameters 
  p.define<double>("ctaux.K",1,"decoupling constant");
  p.define<int>("ctaux.N_MEAS",50,"measurement interval");
  p.define<int>("ctaux.RECOMPUTE_INTERVAL",5000,"Interval after which the entire matrix is recomputed to guard against roundoff errors");
  p.define<bool>("ctaux.SWAPALL",false,"Swap orbitals during recompute");
  p.define<int>("ctaux.KMAX",64,"Size of precomputed matrix for fastupdate");
  p.define<int>("ctaux.NFLIP",5,"number of spin flip updates per insertion update");
  p.define<unsigned long>("ctaux.SWEEPS",std::numeric_limits<unsigned long>::max(), "number of Monte Carlo sweeps");
  p.define<int>("ctaux.THERMALIZATION","number of Monte Carlo thermalization steps");
  p.define<int>("ctaux.START_SLICES",0, "number of randomly distributed points to start from");
  p.define<std::string>("ctaux.CHECKPOINT", "dump.h5","file name of dump file");
  
  //for four-point measurements 

  //for interaction with self-consistency
  p.define<std::string>("solver.INFILE_H5GF", "H5GF Green's function input file containing G0(omega,k) at /G0 and G0(ij, tau) at /G0_tau_rs");
  p.define<std::string>("solver.OUTFILE_H5GF", "H5GF Green's function output file containing G(omega,k) at /G_omega and G(ij, tau) at /G_tau");


  define_dca_parameters(p);
}

ClusterTransformer * init_CT(const alps::params &parms) {
  if(parms["dca.AFM_SELFCONSISTENCY"] || parms["dca.CO_SELFCONSISTENCY"]){
    return new DoubleCellClusterTransformer(parms);
  }else {
    return new NormalStateClusterTransformer(parms);
  }

}

CTAUX::CTAUX(const alps::params &parms, int crank)
: alps::mcbase(parms, crank),
beta(parms["BETA"]),
temperature(1./beta),
n_tau(parms["N"]),
n_tau_plus_one(1+n_tau),
n_matsubara(parms["NMATSUBARA"]),
n_tau_inv(1./n_tau),
almost_zero(1.e-16),
n_tau_plus_one_inv(1./n_tau_plus_one),
u(parms["U"]),
K(parms["ctaux.K"]),
n_sites(parms["dca.SITES"]),
N_meas(parms["ctaux.N_MEAS"]),
start_slices(parms["ctaux.START_SLICES"]),
max_orders(3000),
antiferromagnetic(parms["dca.AFM_SELFCONSISTENCY"].as<bool>() || parms["dca.CO_SELFCONSISTENCY"].as<bool>()),
CT(init_CT(parms)),
green0(alps::gf::itime_r1_r2_sigma_gf(alps::gf::itime_mesh(beta, n_tau_plus_one), CT->real_space_mesh(), CT->real_space_mesh(), alps::gf::index_mesh(2))),
green0_matsubara_realspace(alps::gf::omega_r1_r2_sigma_gf(alps::gf::matsubara_positive_mesh(beta, n_matsubara), CT->real_space_mesh(), CT->real_space_mesh(), alps::gf::index_mesh(2))),
green0_matsubara_kspace(alps::gf::omega_k_sigma_gf(alps::gf::matsubara_positive_mesh(beta, n_matsubara), CT->momentum_mesh(), alps::gf::index_mesh(2))),
recompute_interval(parms["ctaux.RECOMPUTE_INTERVAL"]),
sign(1.),
try_swap(parms["ctaux.SWAPALL"]),
n_omega_meas(n_matsubara),
phani_kmax(parms["ctaux.KMAX"]),
nflip(parms["ctaux.NFLIP"]),
phani_maxins(phani_kmax*0.5),
phani_curins(0),
G_up(phani_maxins+start_slices, phani_kmax),
G_dn(phani_maxins+start_slices, phani_kmax),
sweeps(0),
total_sweeps(parms["ctaux.SWEEPS"]),
thermalization_sweeps(parms["ctaux.THERMALIZATION"]),
measure_time(crank==0?true:false),
exp_miksite(n_sites*n_sites, 0.),
exp_iksite(n_sites*n_sites, 0.)
{
  mpi_rank=crank;
  //std::cout<<"this is node: "<<crank<<" starting with random number: "<<random()<<std::endl;
  if(mpi_rank==0){
    std::cout<<"ALPS CT-AUX cluster impurity solver with submatrix updates"<<std::endl;
  }
  
  //initialize green0
  dimensionality=CT->dimension();
  std::cout<<"initializing green0"<<std::endl;
  initialize_green0(parms);


  // initialize gamma
  double coshgamma=1+u*beta*n_sites/(2.*K);
  gamma=acosh(coshgamma);
  exp_gamma=std::exp(gamma);
  exp_mgamma=std::exp(-gamma);
  inv_expgammam1=1./(std::exp(gamma)-1);
  inv_expmgammam1=1./(std::exp(-gamma)-1);
  if(mpi_rank==0)
    std::cout<<"gamma is: "<<gamma<<std::endl;
  
  //our expansion order is initially zero. Our number of empty time slices is
  //stored in start_slices:
  
  spins.resize(start_slices);
  old_spins.resize(start_slices);
  times.resize(start_slices);
  sites.resize(start_slices);
  //std::cout<<"starting with slices: "<<std::endl;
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
  x_up.resize(phani_kmax); x_dn.resize(phani_kmax); x_up.clear(); x_dn.clear();
  y_up.resize(phani_kmax); y_dn.resize(phani_kmax); y_up.clear(); y_dn.clear();
  dinv_up.resize(phani_kmax); dinv_dn.resize(phani_kmax); dinv_up.clear(); dinv_dn.clear();
  G_up.clear(); G_dn.clear();
  
  if(n_omega_meas != n_matsubara) throw std::invalid_argument("please set N_OMEGA_MEAS=NMATSUBARA in your parameter file");
  
  
  // initialize Green's function matrices
  update_from_zero();
  order=N_up.size();
  // create measurement objects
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
  measurements<<obs_t("order_zero");
  measurements<<obs_t("order_one_up");
  measurements<<obs_t("order_one_down");
  measurements<<obs_t("order");
  measurements<<obs_t("SignPrecise");
  measurements<<obs_t("GFWeight");
  measurements<<obs_t("DensityWeight");
  measurements<<obs_t("AuxMagnetization");
  measurements<<obs_t("AuxMagnetizationSquared");
  measurements<<obs_t("UpdateRatio");
  measurements<<obs_t("MeasurementsRatio");
  measurements<<obs_t("RecomputeRatio");
  measurements<<obs_t("ALPSRatio");
  measurements<<vec_obs_t("orders");
  
  //timers
  measurements<<obs_t("time_green0");
  measurements<<obs_t("time_r_tilde");
  measurements<<obs_t("time_updates");
  measurements<<obs_t("time_recompute");
  measurements<<obs_t("time_measurement");
  measurements<<obs_t("time_compute_up");
  measurements<<obs_t("time_accept_up");
  if(n_omega_meas!=0){
    for(int k=0;k<n_sites;++k){
      std::stringstream G_up_re_name, G_up_im_name;
      std::stringstream G_down_re_name, G_down_im_name;
      G_up_re_name<<"G_omega_up_re"  <<k;
      G_up_im_name<<"G_omega_up_im"  <<k;
      G_down_re_name<<"G_omega_down_re"<<k;
      G_down_im_name<<"G_omega_down_im"<<k;
      measurements<<vec_obs_t(G_up_re_name.str().c_str());
      measurements<<vec_obs_t(G_up_im_name.str().c_str());
      measurements<<vec_obs_t(G_down_re_name.str().c_str());
      measurements<<vec_obs_t(G_down_im_name.str().c_str());
    }
    if(antiferromagnetic){
      // for(int k=0;k<n_sites;++k){ //check with Emanuel
      for(int k=0;k<n_sites; k+=2){
        for(int spin=0;spin<2;++spin){
          std::stringstream G_K_K_re_name, G_K_K_im_name;
          std::stringstream G_K_Q_re_name, G_K_Q_im_name;
          std::stringstream G_Q_K_re_name, G_Q_K_im_name;
          std::stringstream G_Q_Q_re_name, G_Q_Q_im_name;
          G_K_K_re_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_re_K_K"<<k;
          G_K_Q_re_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_re_K_Q"<<k;
          G_K_K_im_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_im_K_K"<<k;
          G_K_Q_im_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_im_K_Q"<<k;
          G_Q_K_re_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_re_Q_K"<<k;
          G_Q_Q_re_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_re_Q_Q"<<k;
          G_Q_K_im_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_im_Q_K"<<k;
          G_Q_Q_im_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_im_Q_Q"<<k;
          measurements<<vec_obs_t (G_K_K_re_name.str().c_str());
          measurements<<vec_obs_t (G_K_Q_re_name.str().c_str());
          measurements<<vec_obs_t (G_K_K_im_name.str().c_str());
          measurements<<vec_obs_t (G_K_Q_im_name.str().c_str());
          measurements<<vec_obs_t (G_Q_K_re_name.str().c_str());
          measurements<<vec_obs_t (G_Q_Q_re_name.str().c_str());
          measurements<<vec_obs_t (G_Q_K_im_name.str().c_str());
          measurements<<vec_obs_t (G_Q_Q_im_name.str().c_str());
        }
      }
    }
  }

  
  
  if(phani_kmax%2!=0) throw(std::invalid_argument("phani max size mod 2 has to be zero"));
  dumpname=parms["ctaux.CHECKPOINT"].as<std::string>();
  
#ifndef USE_MPI 
  std::cerr<<"starting simulations w/o MPI."<<std::endl;
  mpi_size=1;
#else
  MPI_Barrier(MPI_COMM_WORLD);
  MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);
  if(mpi_rank==0)
    std::cerr<<"starting simulations on all ranks of total: "<<mpi_size<<std::endl;
#endif
  start_time=system_clock::now();
  end_time=start_time+ std::chrono::seconds((long)parms["MAX_TIME"]);
  if(mpi_rank==0) std::cout<<"start time="<<print_hr_time(start_time)<<" estimated end time="<<print_hr_time(end_time)<<" required run time="<<parms["MAX_TIME"].as<long>()<<std::endl;
}


void CTAUX::update()
{
  for(int z=0;z<N_meas;++z){
    if(measure_time) update_start=system_clock::now();
    // do local update
    //compute new time slices and new green's function
    if(measure_time) green0_start=system_clock::now();
    compute_new_green0();
    if(measure_time) r_start=system_clock::now();
    compute_r_tilde();
    if(measure_time) sspin_start=system_clock::now();
    //compute a series of updates
    for (int i=0; i<phani_maxins; i++){
      //std::cout<<cgreen<<"updating..."<<cblack<<std::endl;
      update_single_spin();
    }
    //recompute N matrix and Green's function matrix
    if(measure_time) recomp_start=system_clock::now();
    recompute_green_function(); //the O(k^2N) - step
    if(measure_time) recomp_end=system_clock::now();
    for(int i=0;i<nflip;++i){
      //if(n_omega4 !=0) throw std::logic_error("need to redo flipping with incremental M!");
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
  std::vector<double> orders(max_orders,0);
  if(spins.size()<(unsigned int)max_orders) orders[spins.size()]++;
  measurements["orders"]<<orders;
  measurements["order"]<<(double)(spins.size());

  double nup=std::count(spins.begin(), spins.end(), 1);
  if(spins.size()>0){
    double aux_mag=(nup - (spins.size()-nup))/(double)spins.size();
    measurements["AuxMagnetization"]<<aux_mag;
    measurements["AuxMagnetizationSquared"]<<(aux_mag*aux_mag);
  }
  if(measure_time) meas_end=system_clock::now();
  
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
    }if(sweeps>10*recompute_interval){
      measure_time=false;
    }
  }
  
}
// Fraction of this rank's measurement sweeps (ctaux.SWEEPS, counted per rank) that are done.
double CTAUX::fraction_completed() const {
  if(sweeps<thermalization_sweeps || total_sweeps==0) return 0.;
  return (double)(sweeps-thermalization_sweeps)/(double)total_sweeps;
}
bool CTAUX::time_is_up() const {
  return system_clock::now()>=end_time;
}

