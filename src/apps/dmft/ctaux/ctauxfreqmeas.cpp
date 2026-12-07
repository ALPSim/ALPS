/*****************************************************************************
 *
 * ALPS DMFT Project
 *
 * Copyright (C) 2012-2026 by Emanuel Gull
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

/// @file ctauxfreqmeas.cpp
/// @brief G(K, iw_n) from M with nonequispaced FFTs (NFFT3)
///
/// The sums sum_pq M_pq e^{i w_n (tau_p - tau_q)} e^{i K r_p} e^{-i K r_q} for all
/// fermionic w_n = (2n+1) pi/beta are the even coefficients of an adjoint NFFT of
/// length 2 n_matsubara at the nodes x_pq = (tau_p - tau_q)/(2 beta).

#include <cmath>
#include <stdexcept>

#include "ctauxsim.h"
#include "ctauxnames.h"
#include "nfft3.h"

namespace {
typedef std::vector<std::vector<std::complex<double> > > k_omega_table;

/// a plan for the nodes (tau_p - tau_q)/(2 beta) of the current configuration
void init_nfft_plan(nfft_plan &nfft, const std::vector<double> &times, double beta, int n_matsubara){
  const int size=times.size();
  nfft_init_1d(&nfft, 2*n_matsubara, size*size);
  for(int i=0; i<size;++i){
    for(int j=0; j<size;++j){
      nfft.x[i*size+j]=(times[i]-times[j])/(2.*beta);
    }
  }
  if(nfft.flags & PRE_ONE_PSI)
    nfft_precompute_one_psi(&nfft);
}

/// the phase of the shift by n_matsubara frequencies and of the half-integer frequencies
std::complex<double> times_phase(double tau_p, double tau_q, double beta, int n_matsubara, double x_pq){
  return std::exp(std::complex<double>(0., (tau_p-tau_q)*M_PI/beta+2*M_PI*n_matsubara*x_pq));
}

/// adjoint NFFT of coeff; result[n] is the coefficient of w_n
void run_nfft_kernel(nfft_plan &nfft, const std::vector<std::complex<double> > &coeff, std::vector<std::complex<double> > &result, int size, int n_matsubara){
  for(int p=0;p<size;++p){
    for(int q=0;q<size;++q){
      nfft.f[p*size+q][0]=coeff[p*size+q].real();
      nfft.f[p*size+q][1]=coeff[p*size+q].imag();
    }
  }
  nfft_adjoint(&nfft);
  for(int i=0;i<n_matsubara;i++){
    result[i]=std::complex<double>(nfft.f_hat[2*i][0],nfft.f_hat[2*i][1]);
  }
}
}

void CTAUX::recompute_green_matsubara_kspace(const ctaux_blas::general_matrix<double> &M_up, k_omega_table &bgm_diff_w_k_up,
                                             const ctaux_blas::general_matrix<double> &M_dn, k_omega_table &bgm_diff_w_k_dn) const{
  const int size=M_up.size1();
  const int size2=size*size;
  nfft_plan nfft;
  init_nfft_plan(nfft, times, beta, n_matsubara);

  std::vector<std::complex<double> > coeff_dn(size2);
  for(int k=0;k<n_sites;++k){
    for(int p=0;p<size;++p){
      for(int q=0;q<size;++q){
        std::complex<double> sites_exp=exp_iksite[k+n_sites*sites[p] ]*exp_miksite[k+n_sites*sites[q] ];
        std::complex<double> times_exp=times_phase(times[p], times[q], beta, n_matsubara, nfft.x[p*size+q]);
        std::complex<double> coeff=M_up(p,q)*times_exp*sites_exp;
        coeff_dn[p*size+q]        =M_dn(p,q)*times_exp*sites_exp;
        nfft.f[p*size+q][0]=coeff.real();
        nfft.f[p*size+q][1]=coeff.imag();
      }
    }
    nfft_adjoint(&nfft);
    for(int i=0;i<n_matsubara;i++){
      bgm_diff_w_k_up[k][i]=std::complex<double>(nfft.f_hat[2*i][0],nfft.f_hat[2*i][1]);
    }
    run_nfft_kernel(nfft, coeff_dn, bgm_diff_w_k_dn[k], size, n_matsubara);
  }
  nfft_finalize(&nfft);
}

void CTAUX::compute_green_matsubara_kspace_afm(const ctaux_blas::general_matrix<double> &M,
                                               k_omega_table &bgm_diff_w_K_K, k_omega_table &bgm_diff_w_K_Q,
                                               k_omega_table &bgm_diff_w_Q_K, k_omega_table &bgm_diff_w_Q_Q) const{
  const int size=M.size1();
  const int size2=size*size;
  if(n_sites%2 !=0) throw std::logic_error("problem in AFM calc: this only works on bipartite lattices!");
  nfft_plan nfft;
  init_nfft_plan(nfft, times, beta, n_matsubara);

  std::vector<std::complex<double> > coeff_K_K(size2), coeff_K_Q(size2), coeff_Q_K(size2), coeff_Q_Q(size2);
  for(int K=0;K<n_sites;K+=2){
    int Q=K+1; // the momenta are ordered so that K+1 is Q=K+(pi,pi)
    for(int p=0;p<size;++p){
      for(int q=0;q<size;++q){
        std::complex<double> sites_K_K_exp=exp_iksite[K+n_sites*sites[p] ]*exp_miksite[K+n_sites*sites[q] ];
        std::complex<double> sites_K_Q_exp=exp_iksite[K+n_sites*sites[p] ]*exp_miksite[Q+n_sites*sites[q] ];
        std::complex<double> sites_Q_K_exp=exp_iksite[Q+n_sites*sites[p] ]*exp_miksite[K+n_sites*sites[q] ];
        std::complex<double> sites_Q_Q_exp=exp_iksite[Q+n_sites*sites[p] ]*exp_miksite[Q+n_sites*sites[q] ];
        std::complex<double> times_exp=times_phase(times[p], times[q], beta, n_matsubara, nfft.x[p*size+q]);

        coeff_K_K[p*size+q]=M(p,q)*times_exp*sites_K_K_exp;
        coeff_K_Q[p*size+q]=M(p,q)*times_exp*sites_K_Q_exp;
        coeff_Q_K[p*size+q]=M(p,q)*times_exp*sites_Q_K_exp;
        coeff_Q_Q[p*size+q]=M(p,q)*times_exp*sites_Q_Q_exp;
      }
    }
    run_nfft_kernel(nfft, coeff_K_K, bgm_diff_w_K_K[K/2], size, n_matsubara);
    run_nfft_kernel(nfft, coeff_K_Q, bgm_diff_w_K_Q[K/2], size, n_matsubara);
    run_nfft_kernel(nfft, coeff_Q_K, bgm_diff_w_Q_K[K/2], size, n_matsubara);
    run_nfft_kernel(nfft, coeff_Q_Q, bgm_diff_w_Q_Q[K/2], size, n_matsubara);
  }
  nfft_finalize(&nfft);
}

/// G = G0 - G0 M G0/(beta n_sites) as 2x2 matrices in (K, Q)
void CTAUX::measure_green_matsubara_kspace_afm(const k_omega_table &bgm_diff_w_K_K, const k_omega_table &bgm_diff_w_K_Q,
                                               const k_omega_table &bgm_diff_w_Q_K, const k_omega_table &bgm_diff_w_Q_Q, int spin){
  // the blocks in the order of ctaux_names::blocks
  std::vector<std::vector<double> > G_re(4, std::vector<double>(n_matsubara)), G_im(4, std::vector<double>(n_matsubara));
  for(alps::gf::momentum_index k(0);k<n_sites;k+=2){
    for(alps::gf::matsubara_index i(0);i<n_matsubara;++i){
      two_by_two G0(
          green0_matsubara_kspace_doublecell(i,k  ,alps::gf::index(0), alps::gf::index(spin)),
          green0_matsubara_kspace_doublecell(i,k  ,alps::gf::index(1), alps::gf::index(spin)),
          green0_matsubara_kspace_doublecell(i,k+1,alps::gf::index(0), alps::gf::index(spin)),
          green0_matsubara_kspace_doublecell(i,k+1,alps::gf::index(1), alps::gf::index(spin)));
      two_by_two M(bgm_diff_w_K_K[k()/2][i()],bgm_diff_w_K_Q[k()/2][i()], bgm_diff_w_Q_K[k()/2][i()], bgm_diff_w_Q_Q[k()/2][i()]);
      two_by_two G=G0-(G0*M*G0)*(1./(beta*n_sites));
      for(int b=0;b<4;++b){
        G_re[b][i()]=G(b/2,b%2).real()*sign;
        G_im[b][i()]=G(b/2,b%2).imag()*sign;
      }
    }
    for(int b=0;b<4;++b){
      measurements[ctaux_names::G_omega_block(spin, "re", ctaux_names::blocks[b], k())] << G_re[b];
      measurements[ctaux_names::G_omega_block(spin, "im", ctaux_names::blocks[b], k())] << G_im[b];
    }
  }
}
