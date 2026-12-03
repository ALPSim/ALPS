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

#include <cmath>
#include <stdexcept>

#include "cluster.h"
#include "ctauxsim.h"

#include "alps/numeric/vector_functions.hpp"

inline void transpose_and_matrix_right_multiply(const blas::general_matrix<double>& M1, const blas::general_matrix<double>& M2, blas::general_matrix<double> &Mres, const double beta) {
  // M_res = beta*M_res  + M1^T * M2
  //call the BLAS routine for matrix matrix multiplication:
  //std::cerr<<"sizes are: "<<size1_<<" "<<Mres.size1()<<" "<<Mres.size2()<<std::endl;
  const int M1size1(M1.size1()), M1size2(M1.size2()), M2size2(M2.size2());
  if(Mres.size1()!=M1size2) throw std::runtime_error("matrix first dimensions do not match, bye bye.");
  if(Mres.size2()!=M2size2) throw std::runtime_error("matrix second dimensions do not match, bye bye.");
  if(M1size1!=M2.size1()) throw std::runtime_error("matrix inner dimensions do not match, bye bye.");
  const double one_double=1.;
  char notrans='N';
  char trans='T';
  blas::dgemm_(&notrans, &trans, &M2size2, &M1size2, &M1size1, &one_double, &(M2(0,0)), &M2size2, &(M1(0,0)),
      &M1size2, &beta, &(Mres(0,0)), &M2size2);
}

///take a Green's function in vector form G(\tau-\tau') and create a matrix
//G(\tau_i, \tau_j) out of it. Look up the location of the times in the times -
//vector.
void CTAUX::build_green0_matrix(const int spin, float_t_matrix & green_matrix) const{
  green_matrix.resize_nocopy(times.size());
  for (uint i=0; i<times.size(); i++) {
    for (uint j=0; j<times.size(); j++) {
      green_matrix(i,j) = green0_spline(times[i]-times[j], sites[i], sites[j], spin);
    }
  }
}
///take a Green's function in matrix form and transform it back into vector form.
void CTAUX::green_function_frequency_normal(){
  static std::vector<std::vector<std::complex<double> > > bgm_diff_w_k_up  (n_sites, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double> > > bgm_diff_w_k_down(n_sites, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double> > > bgm_diff_w_k_kpq_up  (n_sites, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double> > > bgm_diff_w_k_kpq_down(n_sites, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double> > > bgm_w_k_up  (n_sites, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double> > > bgm_w_k_kpq_up  (n_sites, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double> > > bgm_w_k_down(n_sites, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double> > > bgm_w_k_kpq_down(n_sites, std::vector<std::complex<double> >(n_omega_meas));

  recompute_green_matsubara_kspace(M_up,  bgm_diff_w_k_up, M_dn,  bgm_diff_w_k_down);
  for(alps::gf::momentum_index k(0);k<n_sites;++k){ //this needs to be here for proper error analysis
    for(alps::gf::matsubara_index i(0);i<n_omega_meas;++i){
      bgm_w_k_up  [k()][i()]=green0_matsubara_kspace(i,k,alps::gf::index(0))+bgm_diff_w_k_up  [k()][i()]*green0_matsubara_kspace(i,k,alps::gf::index(0))*green0_matsubara_kspace(i,k,alps::gf::index(0))/(-beta*n_sites);
      bgm_w_k_down[k()][i()]=green0_matsubara_kspace(i,k,alps::gf::index(1))+bgm_diff_w_k_down[k()][i()]*green0_matsubara_kspace(i,k,alps::gf::index(1))*green0_matsubara_kspace(i,k,alps::gf::index(1))/(-beta*n_sites);
    }
  }
  for (int k = 0; k < n_sites; ++k) {
    //measure the diagonal Green's functions
    std::stringstream G_up_re_name, G_up_im_name;
    std::stringstream G_down_re_name, G_down_im_name;
    G_up_re_name << "G_omega_up_re" << k;
    G_up_im_name << "G_omega_up_im" << k;
    G_down_re_name << "G_omega_down_re" << k;
    G_down_im_name << "G_omega_down_im" << k;
    static std::vector<double> G_omega_up_re(n_omega_meas);
    static std::vector<double> G_omega_up_im(n_omega_meas);
    static std::vector<double> G_omega_down_re(n_omega_meas);
    static std::vector<double> G_omega_down_im(n_omega_meas);
    for (int i = 0; i < n_omega_meas; ++i) {
      G_omega_up_re[i] = bgm_w_k_up[k][i].real() * sign;
      G_omega_up_im[i] = bgm_w_k_up[k][i].imag() * sign;
      G_omega_down_re[i] = bgm_w_k_down[k][i].real() * sign;
      G_omega_down_im[i] = bgm_w_k_down[k][i].imag() * sign;
    }
    measurements[G_up_re_name.str().c_str()] << (G_omega_up_re);
    measurements[G_up_im_name.str().c_str()] << (G_omega_up_im);
    measurements[G_down_re_name.str().c_str()] << (G_omega_down_re);
    measurements[G_down_im_name.str().c_str()] << (G_omega_down_im);
  }
}
void CTAUX::green_function_frequency_afm(){
  //compute Matsubara frequency Green's function in the double cell formalism
  static std::vector<std::vector<std::complex<double>>> bgm_diff_w_K_K_up(n_sites / 2, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double>>> bgm_diff_w_K_Q_up(n_sites / 2, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double>>> bgm_diff_w_Q_K_up(n_sites / 2, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double>>> bgm_diff_w_Q_Q_up(n_sites / 2, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double>>> bgm_diff_w_K_K_dn(n_sites / 2, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double>>> bgm_diff_w_K_Q_dn(n_sites / 2, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double>>> bgm_diff_w_Q_K_dn(n_sites / 2, std::vector<std::complex<double> >(n_omega_meas));
  static std::vector<std::vector<std::complex<double>>> bgm_diff_w_Q_Q_dn(n_sites / 2, std::vector<std::complex<double> >(n_omega_meas));
  compute_green_matsubara_kspace_afm(M_up, bgm_diff_w_K_K_up, bgm_diff_w_K_Q_up, bgm_diff_w_Q_K_up, bgm_diff_w_Q_Q_up, 0);
  compute_green_matsubara_kspace_afm(M_dn, bgm_diff_w_K_K_dn, bgm_diff_w_K_Q_dn, bgm_diff_w_Q_K_dn, bgm_diff_w_Q_Q_dn, 1);
  measure_green_matsubara_kspace_afm(bgm_diff_w_K_K_up, bgm_diff_w_K_Q_up, bgm_diff_w_Q_K_up, bgm_diff_w_Q_Q_up, 0);
  measure_green_matsubara_kspace_afm(bgm_diff_w_K_K_dn, bgm_diff_w_K_Q_dn, bgm_diff_w_Q_K_dn, bgm_diff_w_Q_Q_dn, 1);
}
void CTAUX::green_function_frequency(){

  using namespace alps::numeric;
  compute_M_matrices();

  /// INSTANTANEOUS-TIME MEASUREMENTS
  double tau=beta*random();
  static std::vector<double> density_up(n_sites,0.);
  static std::vector<double> density_down(n_sites,0.);
  static blas::general_matrix<double> Gt0_up(n_sites, n_sites);
  static blas::general_matrix<double> Gt0_dn(n_sites, n_sites);
  {
    // NOTE: more (random) tau-points have not proven to give significant advantage
    // Complexity: n_sites*n_order^2 + n_order*n_sites^2
    // To be calculated: instantaneous Green's function in realspace for both flavors up/dn for a single (randomly chosen) imaginary time tau
    // in particular:  Gt0_f(r1,r2) = G0_f(r1,r2,tau_=0^+) + sum_{i,j} G0_f(r1,r_i,tau_=tau-tau_i) * M_f(i,j) * G0_f(r_j,r2,tau_j-tau)
    // as we want to calculate Gt0_f for all pairs of (r1,r2), it is usefull to represent the above formula as matrices:
    //  Gt0_f   ... n_sites x n_sites
    //  M_f   ... n_order x n_order
    //  g0_tau_f  ... n_order x n_sites ... this we use for storage of both G0_f on the left of M_f (there we need it transposed) and right of G0_f
    //  M_g0_tau_f  ... n_order x n_sites
    static blas::general_matrix<double> M_g0_tau_up(spins.size(), n_sites);  M_g0_tau_up.resize(spins.size(), n_sites);
    static blas::general_matrix<double> M_g0_tau_dn(spins.size(), n_sites);  M_g0_tau_dn.resize(spins.size(), n_sites);
    static blas::general_matrix<double> g0_tau_up(spins.size(), n_sites);  g0_tau_up.resize(spins.size(), n_sites);
    static blas::general_matrix<double> g0_tau_dn(spins.size(), n_sites);  g0_tau_dn.resize(spins.size(), n_sites);
    for(std::size_t q=0;q<spins.size();++q)
      for(int s2=0;s2<n_sites;++s2) {
        g0_tau_up(q,s2) = green0_spline(times[q]-tau, sites[q], s2, 0);
        g0_tau_dn(q,s2) = green0_spline(times[q]-tau, sites[q], s2, 1);
      }
    if (spins.size()>0) {
      M_up.matrix_right_multiply(g0_tau_up, M_g0_tau_up);   // M_g0_tau_up = M_up * g0_tau_up
      M_dn.matrix_right_multiply(g0_tau_dn, M_g0_tau_dn);
    }
    for(std::size_t p=0;p<spins.size();++p)
      for(int s1=0;s1<n_sites;++s1) {
        g0_tau_up(p,s1) = green0_spline(tau-times[p], s1, sites[p], 0);
        g0_tau_dn(p,s1) = green0_spline(tau-times[p], s1, sites[p], 1);
      }
    for(alps::gf::real_space_index s1(0);s1<n_sites;++s1)
      for(alps::gf::real_space_index s2(0);s2<n_sites;++s2) {
        Gt0_up(s1(),s2()) = green0(alps::gf::itime_index(0),s1,s2,alps::gf::index(0));
        Gt0_dn(s1(),s2()) = green0(alps::gf::itime_index(0),s1,s2,alps::gf::index(1));
      }
    if (spins.size()>0) {
      transpose_and_matrix_right_multiply(g0_tau_up, M_g0_tau_up, Gt0_up, 1.);   // Gt0_up = Gt0_up  +  g0_tau_up^T * M_g0_tau_up
      transpose_and_matrix_right_multiply(g0_tau_dn, M_g0_tau_dn, Gt0_dn, 1.);
    }

    for(int i=0; i<n_sites; ++i){
      // NOTE: Gt0(i,j) = <c_i c_j^dag> > 0
      //   <c_j^dag c_i> = delta_ij - Gt0(i,j)
      density_up  [i] = 1.-Gt0_up(i,i);
      density_down[i] = 1.-Gt0_dn(i,i);
    }
  }

  //done with results - now feed it to ALPS
  static std::vector<double> doubleoc(n_sites);
  static std::vector<double> sz(n_sites);
  static std::vector<double> szsq(n_sites);
  double sztot=0;
  for(int i=0;i<n_sites; ++i){
    doubleoc[i]=density_up[i]*density_down[i];
    sz[i]=density_up[i]-density_down[i];
    sztot+=sz[i];
    szsq[i]=sz[i]*sz[i]+Gt0_up(i,i)*(1.0 - Gt0_up(i,i)) + Gt0_dn(i,i)*(1.0 - Gt0_dn(i,i));
  }

  static std::vector<double> ni_nj(4*n_sites*n_sites);

  for(int i=0;i<n_sites;++i){
    for(int j=0;j<n_sites;++j){
      ni_nj[i*4*n_sites+4*j  ] = (density_up[i])*(density_up[j]);
      ni_nj[i*4*n_sites+4*j+1] = (density_up[i])*(density_down[j]);
      ni_nj[i*4*n_sites+4*j+2] = (density_down[i])*(density_up[j]);
      ni_nj[i*4*n_sites+4*j+3] = (density_down[i])*(density_down[j]);

      if (i==j){
      ni_nj[i*4*n_sites+4*j+0]+= Gt0_up(i,j)*(1.0 - Gt0_up(i,j));
      ni_nj[i*4*n_sites+4*j+3]+= Gt0_dn(i,j)*(1.0- Gt0_dn(i,j));
      }

      if (i!=j) {
        ni_nj[i*4*n_sites+4*j  ] -= Gt0_up(i,j)*Gt0_up(j,i);
        ni_nj[i*4*n_sites+4*j+3] -= Gt0_dn(i,j)*Gt0_dn(j,i);
      }
    }
  }

  measurements["density_up"]  <<(density_up  *sign);
  measurements["density_down"]<<(density_down*sign);
  measurements["density"]<<((density_up+density_down)*sign);
  measurements["doubleoc"]<<(doubleoc*sign);
  measurements["Sz"]<<(sz*sign);
  measurements["Sz_2"]<<(szsq*sign);
  measurements["Sz_2_tot"]<<((sztot*sztot)*sign);
  measurements["Sz_tot"]<<((sztot)*sign);
  measurements["ni_nj"]<<((ni_nj*sign));

  measurements["Sign"]<<sign;
  for(int i=0;i<n_sites;++i) {
    if(std::isnan(density_up  [i]) || std::isinf(density_up  [i]) || std::isnan(density_down[i]) || std::isinf(density_down[i]) ){
      std::cerr<<"encountered inf or nan."<<std::endl;
      std::cerr<<"this is node: "<<mpi_rank<<std::endl;
      std::cerr<<"i is: "<<i<<" of : "<<n_sites<<std::endl;
      std::cerr<<"N matrix size is: "<<N_up.size()<<" "<<N_dn.size()<<std::endl;
      std::cerr<<"M matrix size 1 is: "<<M_up.size1()<<" "<<M_dn.size1()<<std::endl;
      std::cerr<<"M matrix size 2 is: "<<M_up.size2()<<" "<<M_dn.size2()<<std::endl;
      std::cerr<<"tau points are : "<<tau<<std::endl;
      std::cerr<<"N are: "<<N_up<<" "<<N_dn<<std::endl;
      std::cerr<<"M are: "<<M_up<<" "<<M_dn<<std::endl;
      throw std::runtime_error("in measuring density up or down: encountered inf or nan.");
    }
  }

  if (antiferromagnetic)
    green_function_frequency_afm();
  else
    green_function_frequency_normal();
}

void CTAUX::compute_M_matrices(){
  static blas::rsvector e_v_min_1_up(spins.size());   e_v_min_1_up.resize(spins.size());
  static blas::rsvector e_v_min_1_down(spins.size()); e_v_min_1_down.resize(spins.size());
  static double egm1=std::exp(gamma)-1;
  static double emgm1=std::exp(-gamma)-1;
  M_up.resize(N_up.size());
  M_dn.resize(N_dn.size());
  for(std::size_t i=0;i<spins.size();++i){
    e_v_min_1_up(i)=(spins[i]==-1?egm1:emgm1);//std::exp(gamma*spins[i])-1;
    e_v_min_1_down(i)=(spins[i]==-1?emgm1:egm1);//std::exp(-gamma*spins[i])-1;
  }
  M_up.clear(); M_dn.clear();
  int one_int=1;
  for(int i=0;i<N_up.size();++i){
    blas::daxpy_(&(N_up.size()),&(e_v_min_1_up(i)),&(N_up(i,0)),&one_int, &(M_up(i,0)),&one_int);
    blas::daxpy_(&(N_dn.size()),&(e_v_min_1_down(i)),&(N_dn(i,0)),&one_int, &(M_dn(i,0)),&one_int);
  }
}
