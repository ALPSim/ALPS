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

/// @file ctauxmeasurements.cpp
/// @brief the measurements: densities, double occupancy and spin correlations at
/// equal time, and G(K, iw_n)

#include <cmath>
#include <iostream>
#include <stdexcept>

#include "alps/numeric/vector_functions.hpp"
#include "ctauxsim.h"
#include "ctauxnames.h"

namespace {
/// Mres = beta*Mres + M1^T * M2
void transpose_and_matrix_right_multiply(const ctaux_blas::general_matrix<double>& M1, const ctaux_blas::general_matrix<double>& M2, ctaux_blas::general_matrix<double> &Mres, const double beta) {
  const int M1size1(M1.size1()), M1size2(M1.size2()), M2size2(M2.size2());
  if(Mres.size1()!=M1size2) throw std::runtime_error("matrix first dimensions do not match, bye bye.");
  if(Mres.size2()!=M2size2) throw std::runtime_error("matrix second dimensions do not match, bye bye.");
  if(M1size1!=M2.size1()) throw std::runtime_error("matrix inner dimensions do not match, bye bye.");
  const double one_double=1.;
  char notrans='N';
  char trans='T';
  ctaux_blas::dgemm_(&notrans, &trans, &M2size2, &M1size2, &M1size1, &one_double, &(M2(0,0)), &M2size2, &(M1(0,0)),
      &M1size2, &beta, &(Mres(0,0)), &M2size2);
}

typedef std::vector<std::vector<std::complex<double> > > k_omega_table;
}

void CTAUX::build_green0_matrix(const int spin, ctaux_blas::matrix & green_matrix) const{
  green_matrix.resize_nocopy(times.size());
  for (uint i=0; i<times.size(); i++) {
    for (uint j=0; j<times.size(); j++) {
      green_matrix(i,j) = green0_spline(times[i]-times[j], sites[i], sites[j], spin);
    }
  }
}

/// G(K, iw_n) = G0 - G0 [sum_pq M_pq e^{i w_n (tau_p - tau_q)} e^{i K (r_p - r_q)}] G0/(beta n_sites)
void CTAUX::green_function_frequency_normal(){
  k_omega_table bgm_diff_w_k_up  (n_sites, std::vector<std::complex<double> >(n_matsubara));
  k_omega_table bgm_diff_w_k_down(n_sites, std::vector<std::complex<double> >(n_matsubara));
  recompute_green_matsubara_kspace(M_up, bgm_diff_w_k_up, M_dn, bgm_diff_w_k_down);

  std::vector<double> G_omega_up_re(n_matsubara), G_omega_up_im(n_matsubara);
  std::vector<double> G_omega_down_re(n_matsubara), G_omega_down_im(n_matsubara);
  for(alps::gf::momentum_index k(0);k<n_sites;++k){
    for(alps::gf::matsubara_index i(0);i<n_matsubara;++i){
      const std::complex<double> G_up  =green0_matsubara_kspace(i,k,alps::gf::index(0))+bgm_diff_w_k_up  [k()][i()]*green0_matsubara_kspace(i,k,alps::gf::index(0))*green0_matsubara_kspace(i,k,alps::gf::index(0))/(-beta*n_sites);
      const std::complex<double> G_down=green0_matsubara_kspace(i,k,alps::gf::index(1))+bgm_diff_w_k_down[k()][i()]*green0_matsubara_kspace(i,k,alps::gf::index(1))*green0_matsubara_kspace(i,k,alps::gf::index(1))/(-beta*n_sites);
      G_omega_up_re[i()] = G_up.real() * sign;
      G_omega_up_im[i()] = G_up.imag() * sign;
      G_omega_down_re[i()] = G_down.real() * sign;
      G_omega_down_im[i()] = G_down.imag() * sign;
    }
    measurements[ctaux_names::G_omega(0, "re", k())] << G_omega_up_re;
    measurements[ctaux_names::G_omega(0, "im", k())] << G_omega_up_im;
    measurements[ctaux_names::G_omega(1, "re", k())] << G_omega_down_re;
    measurements[ctaux_names::G_omega(1, "im", k())] << G_omega_down_im;
  }
}

void CTAUX::green_function_frequency_afm(){
  for(int spin=0;spin<2;++spin){
    k_omega_table bgm_diff_w_K_K(n_sites / 2, std::vector<std::complex<double> >(n_matsubara));
    k_omega_table bgm_diff_w_K_Q(n_sites / 2, std::vector<std::complex<double> >(n_matsubara));
    k_omega_table bgm_diff_w_Q_K(n_sites / 2, std::vector<std::complex<double> >(n_matsubara));
    k_omega_table bgm_diff_w_Q_Q(n_sites / 2, std::vector<std::complex<double> >(n_matsubara));
    compute_green_matsubara_kspace_afm(spin==0?M_up:M_dn, bgm_diff_w_K_K, bgm_diff_w_K_Q, bgm_diff_w_Q_K, bgm_diff_w_Q_Q);
    measure_green_matsubara_kspace_afm(bgm_diff_w_K_K, bgm_diff_w_K_Q, bgm_diff_w_Q_K, bgm_diff_w_Q_Q, spin);
  }
}

void CTAUX::green_function_frequency(){
  using namespace alps::numeric;
  compute_M_matrices();

  // The equal-time Green's function Gt0(r1, r2) = <c_r1 c_r2^+> at a random time tau,
  // Gt0 = G0(r1, r2, 0^+) + sum_ij G0(r1, r_i, tau - tau_i) M_ij G0(r_j, r2, tau_j - tau),
  // computed as g0_tau^T (M g0_tau) with the n_order x n_sites matrices g0_tau.
  // Cost: n_sites n_order^2 + n_order n_sites^2. More random times have not proven useful.
  double tau=beta*random();
  std::vector<double> density_up(n_sites,0.);
  std::vector<double> density_down(n_sites,0.);
  ctaux_blas::general_matrix<double> Gt0_up(n_sites, n_sites);
  ctaux_blas::general_matrix<double> Gt0_dn(n_sites, n_sites);
  {
    ctaux_blas::general_matrix<double> M_g0_tau_up(spins.size(), n_sites);
    ctaux_blas::general_matrix<double> M_g0_tau_dn(spins.size(), n_sites);
    ctaux_blas::general_matrix<double> g0_tau_up(spins.size(), n_sites);
    ctaux_blas::general_matrix<double> g0_tau_dn(spins.size(), n_sites);
    for(std::size_t q=0;q<spins.size();++q)
      for(int s2=0;s2<n_sites;++s2) {
        g0_tau_up(q,s2) = green0_spline(times[q]-tau, sites[q], s2, 0);
        g0_tau_dn(q,s2) = green0_spline(times[q]-tau, sites[q], s2, 1);
      }
    if (spins.size()>0) {
      M_up.matrix_right_multiply(g0_tau_up, M_g0_tau_up);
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
      transpose_and_matrix_right_multiply(g0_tau_up, M_g0_tau_up, Gt0_up, 1.);
      transpose_and_matrix_right_multiply(g0_tau_dn, M_g0_tau_dn, Gt0_dn, 1.);
    }
    // <c_i^+ c_i> = 1 - Gt0(i,i)
    for(int i=0; i<n_sites; ++i){
      density_up  [i] = 1.-Gt0_up(i,i);
      density_down[i] = 1.-Gt0_dn(i,i);
    }
  }

  std::vector<double> doubleoc(n_sites);
  std::vector<double> sz(n_sites);
  std::vector<double> szsq(n_sites);
  double sztot=0;
  for(int i=0;i<n_sites; ++i){
    doubleoc[i]=density_up[i]*density_down[i];
    sz[i]=density_up[i]-density_down[i];
    sztot+=sz[i];
    szsq[i]=sz[i]*sz[i]+Gt0_up(i,i)*(1.0 - Gt0_up(i,i)) + Gt0_dn(i,i)*(1.0 - Gt0_dn(i,i));
  }

  // <n_i,s n_j,s'> for s,s' = up up, up dn, dn up, dn dn, at 4*(i*n_sites+j)+(2s+s')
  std::vector<double> ni_nj(4*n_sites*n_sites);
  for(int i=0;i<n_sites;++i){
    for(int j=0;j<n_sites;++j){
      ni_nj[i*4*n_sites+4*j  ] = (density_up[i])*(density_up[j]);
      ni_nj[i*4*n_sites+4*j+1] = (density_up[i])*(density_down[j]);
      ni_nj[i*4*n_sites+4*j+2] = (density_down[i])*(density_up[j]);
      ni_nj[i*4*n_sites+4*j+3] = (density_down[i])*(density_down[j]);
      if (i==j){
        ni_nj[i*4*n_sites+4*j+0]+= Gt0_up(i,j)*(1.0 - Gt0_up(i,j));
        ni_nj[i*4*n_sites+4*j+3]+= Gt0_dn(i,j)*(1.0- Gt0_dn(i,j));
      }else{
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
    if(!std::isfinite(density_up[i]) || !std::isfinite(density_down[i])){
      std::cerr<<"encountered inf or nan on rank "<<mpi_rank<<" at site "<<i<<" of "<<n_sites
               <<", expansion order "<<N_up.size()<<" "<<N_dn.size()<<", tau "<<tau<<std::endl;
      throw std::runtime_error("in measuring density up or down: encountered inf or nan.");
    }
  }

  if (double_cell)
    green_function_frequency_afm();
  else
    green_function_frequency_normal();
}

void CTAUX::compute_M_matrices(){
  ctaux_blas::rsvector e_v_min_1_up(spins.size());
  ctaux_blas::rsvector e_v_min_1_down(spins.size());
  const double egm1=std::exp(gamma)-1;
  const double emgm1=std::exp(-gamma)-1;
  M_up.resize(N_up.size());
  M_dn.resize(N_dn.size());
  for(std::size_t i=0;i<spins.size();++i){
    e_v_min_1_up(i)=(spins[i]==-1?egm1:emgm1);   // exp(-gamma s_i) - 1
    e_v_min_1_down(i)=(spins[i]==-1?emgm1:egm1); // exp( gamma s_i) - 1
  }
  M_up.clear(); M_dn.clear();
  int one_int=1;
  for(int i=0;i<N_up.size();++i){
    ctaux_blas::daxpy_(&(N_up.size()),&(e_v_min_1_up(i)),&(N_up(i,0)),&one_int, &(M_up(i,0)),&one_int);
    ctaux_blas::daxpy_(&(N_dn.size()),&(e_v_min_1_down(i)),&(N_dn(i,0)),&one_int, &(M_dn(i,0)),&one_int);
  }
}
