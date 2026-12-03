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


/// @file ctauxupdates.cpp
/// @brief implementation of the ctaux solver

#include <cmath>
#include "cluster.h"
#include "ctauxsim.h"
#include "nfft3.h"


using namespace std;
using namespace alps;


void CTAUX::recompute_green_matsubara_kspace(const blas::general_matrix<double> &M_up, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_k_up,
                                             const blas::general_matrix<double> &M_dn, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_k_dn
                                             ) const{
  //clock_t t_nfft_start=clock();
  int size=M_up.size1();
  int size2=size*size;
  //nfft calculation
  nfft_plan nfft;
  
  nfft_init_1d(&nfft,2*n_omega_meas, size2);
  
  for(int i=0; i<size;++i){
    for(int j=0; j<size;++j){
      nfft.x[i*size+j]=(times[i]-times[j])/(2.*beta);
    }
  }
  if(nfft.flags & PRE_ONE_PSI)
    nfft_precompute_one_psi(&nfft);
  //clock_t t_nfft_pre=clock();
  
  static std::vector<std::complex<double> > coeff_dn(size2); coeff_dn.resize(size2);
  for(int k=0;k<n_sites;++k){
    for(int p=0;p<size;++p){
      for(int q=0;q<size;++q){
        std::complex<double> sites_exp=exp_iksite[k+n_sites*sites[p] ]*exp_miksite[k+n_sites*sites[q] ];
        std::complex<double> times_exp=std::exp(std::complex<double>(0., (times[p]-times[q])*M_PI/beta+2*M_PI*n_omega_meas*nfft.x[p*size+q]));
        std::complex<double> coeff=M_up(p,q)*times_exp*sites_exp;
        coeff_dn[p*size+q]        =M_dn(p,q)*times_exp*sites_exp;
        nfft.f[p*size+q][0]=coeff.real();
        nfft.f[p*size+q][1]=coeff.imag();
      }
    }
    //ndft_adjoint(&nfft);
    nfft_adjoint(&nfft);
    for(int i=0;i<n_omega_meas;i++){
      bgm_diff_w_k_up[k][i]=std::complex<double>(nfft.f_hat[2*i][0],nfft.f_hat[2*i][1]);
    }
    
    for(int p=0;p<size;++p){
      for(int q=0;q<size;++q){
        nfft.f[p*size+q][0]=coeff_dn[p*size+q].real();
        nfft.f[p*size+q][1]=coeff_dn[p*size+q].imag();
      }
    }
    nfft_adjoint(&nfft);
    for(int i=0;i<n_omega_meas;i++){
      bgm_diff_w_k_dn[k][i]=std::complex<double>(nfft.f_hat[2*i][0],nfft.f_hat[2*i][1]);
    }
    
  }
  //clock_t t_nfft_fin=clock();
  nfft_finalize(&nfft);
  //clock_t t_nfft_post=clock();
  
  //std::cout<<"start time: "<<(t_nfft_pre-t_nfft_start)/(double)CLOCKS_PER_SEC<<std::endl;
  //std::cout<<"fft time: "<<(t_nfft_fin-t_nfft_pre)/(double)CLOCKS_PER_SEC<<std::endl;
  //std::cout<<"post time: "<<(t_nfft_post-t_nfft_fin)/(double)CLOCKS_PER_SEC<<std::endl;
}

/*void CTAUX::recompute_green_matsubara_realpace(const blas::general_matrix<double> &M_up, std::vector<std::vector<std::vector<std::complex<double> > > >&gf_ij_w_up,
 const blas::general_matrix<double> &M_dn, std::vector<std::vector<std::vector<std::complex<double> > > >&gf_ij_w_dn
 ) const{*/
/*void CTAUX::recompute_green_matsubara_realspace_twofreq(const blas::general_matrix<double> &M_up, std::vector<std::vector<std::vector<std::complex<double> > > >&gf_ij_wn_wm_up,
 const blas::general_matrix<double> &M_dn, std::vector<std::vector<std::vector<std::complex<double> > > >&gf_ij_wn_wm_dn
 ) const{
 int size=M_up.size1();
 for(int r1=0;r1<n_sites;++r1){
 for(int r2=0;r2<n_sites;++r2){
 for(int wn=0;wn<n_omega4;++wn){
 for(int wm=0;wm<n_omega4;++wm){
 std::complex<double> sum_up=0;
 std::complex<double> sum_dn=0;
 for(int p=0;p<size;++p){
 for(int q=0;q<size;++q){
 std::complex<double> times_exp=std::exp(std::complex<double>(0., ((2*wn+1)*times[p]-(2*wm+1)*times[q])*M_PI/beta));
 std::complex<double> coeff_up=M_up(p,q)*times_exp*green0_matsubara_realspace(wn,r1,sites[p],0)*green0_matsubara_realspace(wm,sites[q],r2,0);
 std::complex<double> coeff_dn=M_dn(p,q)*times_exp*green0_matsubara_realspace(wn,r1,sites[p],1)*green0_matsubara_realspace(wm,sites[q],r2,1);
 sum_up+=coeff_up;
 sum_dn+=coeff_dn;
 }
 }
 gf_ij_wn_wm_up[r1][r2][wn*n_omega4+wm]=-sum_up/beta+(wn==wm?green0_matsubara_realspace(wn,r1,r2,0):0.);
 gf_ij_wn_wm_dn[r1][r2][wn*n_omega4+wm]=-sum_dn/beta+(wn==wm?green0_matsubara_realspace(wn,r1,r2,1):0.);
 }
 }
 }
 }
 }*/
void run_nfft_kernel(nfft_plan &nfft, const std::vector<std::complex<double> > &coeff, std::vector<std::complex<double> > &bgm_diff, int size, int n_omega_meas){
  for(int p=0;p<size;++p){
    for(int q=0;q<size;++q){
      nfft.f[p*size+q][0]=coeff[p*size+q].real();
      nfft.f[p*size+q][1]=coeff[p*size+q].imag();
    }
  }
  nfft_adjoint(&nfft);
  for(int i=0;i<n_omega_meas;i++){
    bgm_diff[i]=std::complex<double>(nfft.f_hat[2*i][0],nfft.f_hat[2*i][1]);
  }
}
void CTAUX::recompute_green_matsubara_kspace_AFM(const blas::general_matrix<double> &M_up, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_K_up, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_Q_up,
                                                 const blas::general_matrix<double> &M_dn, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_K_dn, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_Q_dn
                                                 ) const{
  int size=M_up.size1();
  int size2=size*size;
  if(n_sites%2 !=0) throw std::logic_error("problem in AFM calc: this only works on bipartite lattices!");
  //nfft calculation
  nfft_plan nfft;
  
  nfft_init_1d(&nfft,2*n_omega_meas, size2);
  
  for(int i=0; i<size;++i){
    for(int j=0; j<size;++j){
      nfft.x[i*size+j]=(times[i]-times[j])/(2.*beta);
    }
  }
  if(nfft.flags & PRE_ONE_PSI)
    nfft_precompute_one_psi(&nfft);
  
  static std::vector<std::complex<double> > coeff_K_K_up(size2), coeff_K_K_dn(size2); coeff_K_K_up.resize(size2), coeff_K_K_dn.resize(size2);
  static std::vector<std::complex<double> > coeff_K_Q_up(size2), coeff_K_Q_dn(size2); coeff_K_Q_up.resize(size2), coeff_K_Q_dn.resize(size2);
  static std::vector<std::complex<double> > coeff_Q_K_up(size2), coeff_Q_K_dn(size2); coeff_Q_K_up.resize(size2), coeff_Q_K_dn.resize(size2);
  static std::vector<std::complex<double> > coeff_Q_Q_up(size2), coeff_Q_Q_dn(size2); coeff_Q_Q_up.resize(size2), coeff_Q_Q_dn.resize(size2);
  for(int K=0;K<n_sites;K+=2){
    int Q=K+1; //momenta are ordered so that K+1 is K+(pi,pi). Use Q=K+(pi,pi)
    for(int p=0;p<size;++p){
      for(int q=0;q<size;++q){
        std::complex<double> sites_K_K_exp=exp_iksite[K+n_sites*sites[p] ]*exp_miksite[K+n_sites*sites[q] ];
        std::complex<double> sites_K_Q_exp=exp_iksite[K+n_sites*sites[p] ]*exp_miksite[Q+n_sites*sites[q] ];
        std::complex<double> sites_Q_K_exp=exp_iksite[Q+n_sites*sites[p] ]*exp_miksite[K+n_sites*sites[q] ];
        std::complex<double> sites_Q_Q_exp=exp_iksite[Q+n_sites*sites[p] ]*exp_miksite[Q+n_sites*sites[q] ];
        std::complex<double> times_exp=std::exp(std::complex<double>(0., (times[p]-times[q])*M_PI/beta+2*M_PI*n_omega_meas*nfft.x[p*size+q]));
        
        coeff_K_K_up[p*size+q]=M_up(p,q)*times_exp*sites_K_K_exp;
        coeff_K_Q_up[p*size+q]=M_up(p,q)*times_exp*sites_K_Q_exp;
        coeff_Q_K_up[p*size+q]=M_up(p,q)*times_exp*sites_Q_K_exp;
        coeff_Q_Q_up[p*size+q]=M_up(p,q)*times_exp*sites_Q_Q_exp;
        
        coeff_K_K_dn[p*size+q]=M_dn(p,q)*times_exp*sites_K_K_exp;
        coeff_K_Q_dn[p*size+q]=M_dn(p,q)*times_exp*sites_K_Q_exp;
        coeff_Q_K_dn[p*size+q]=M_dn(p,q)*times_exp*sites_Q_K_exp;
        coeff_Q_Q_dn[p*size+q]=M_dn(p,q)*times_exp*sites_Q_Q_exp;
      }
    }
    //spin up, diagonal and offdiagonal entries
    run_nfft_kernel(nfft, coeff_K_K_up, bgm_diff_w_K_K_up[K], size, n_omega_meas);
    run_nfft_kernel(nfft, coeff_K_Q_up, bgm_diff_w_K_Q_up[K], size, n_omega_meas);
    run_nfft_kernel(nfft, coeff_Q_K_up, bgm_diff_w_K_Q_up[Q], size, n_omega_meas);
    run_nfft_kernel(nfft, coeff_Q_Q_up, bgm_diff_w_K_K_up[Q], size, n_omega_meas);
    
    //spin down, diagonal and offdiagonal entries
    run_nfft_kernel(nfft, coeff_K_K_dn, bgm_diff_w_K_K_dn[K], size, n_omega_meas);
    run_nfft_kernel(nfft, coeff_K_Q_dn, bgm_diff_w_K_Q_dn[K], size, n_omega_meas);
    run_nfft_kernel(nfft, coeff_Q_K_dn, bgm_diff_w_K_Q_dn[Q], size, n_omega_meas);
    run_nfft_kernel(nfft, coeff_Q_Q_dn, bgm_diff_w_K_K_dn[Q], size, n_omega_meas);
  }
  nfft_finalize(&nfft);
}

void CTAUX::compute_green_matsubara_kspace_afm(const blas::general_matrix<double> &M,
                                               std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_K, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_Q,
                                               std::vector<std::vector<std::complex<double> > > &bgm_diff_w_Q_K, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_Q_Q,int spin) const{
  int size=M.size1();
  int size2=size*size;
  if(n_sites%2 !=0) throw std::logic_error("problem in AFM calc: this only works on bipartite lattices!");
  //nfft calculation
  nfft_plan nfft;

  nfft_init_1d(&nfft,2*n_omega_meas, size2);

  for(int i=0; i<size;++i){
    for(int j=0; j<size;++j){
      nfft.x[i*size+j]=(times[i]-times[j])/(2.*beta);
    }
  }
  if(nfft.flags & PRE_ONE_PSI)
    nfft_precompute_one_psi(&nfft);

  static std::vector<std::complex<double> > coeff_K_K(size2); coeff_K_K.resize(size2);
  static std::vector<std::complex<double> > coeff_K_Q(size2); coeff_K_Q.resize(size2);
  static std::vector<std::complex<double> > coeff_Q_K(size2); coeff_Q_K.resize(size2);
  static std::vector<std::complex<double> > coeff_Q_Q(size2); coeff_Q_Q.resize(size2);
  for(int K=0;K<n_sites;K+=2){
    int Q=K+1; //momenta are ordered so that K+1 is K+(pi,pi). Use Q=K+(pi,pi)
    for(int p=0;p<size;++p){
      for(int q=0;q<size;++q){
        std::complex<double> sites_K_K_exp=exp_iksite[K+n_sites*sites[p] ]*exp_miksite[K+n_sites*sites[q] ];
        std::complex<double> sites_K_Q_exp=exp_iksite[K+n_sites*sites[p] ]*exp_miksite[Q+n_sites*sites[q] ];
        std::complex<double> sites_Q_K_exp=exp_iksite[Q+n_sites*sites[p] ]*exp_miksite[K+n_sites*sites[q] ];
        std::complex<double> sites_Q_Q_exp=exp_iksite[Q+n_sites*sites[p] ]*exp_miksite[Q+n_sites*sites[q] ];
        std::complex<double> times_exp=std::exp(std::complex<double>(0., (times[p]-times[q])*M_PI/beta+2*M_PI*n_omega_meas*nfft.x[p*size+q]));

        coeff_K_K[p*size+q]=M(p,q)*times_exp*sites_K_K_exp;
        coeff_K_Q[p*size+q]=M(p,q)*times_exp*sites_K_Q_exp;
        coeff_Q_K[p*size+q]=M(p,q)*times_exp*sites_Q_K_exp;
        coeff_Q_Q[p*size+q]=M(p,q)*times_exp*sites_Q_Q_exp;

      }
    }
    //spin up, diagonal and offdiagonal entries
    run_nfft_kernel(nfft, coeff_K_K, bgm_diff_w_K_K[K/2], size, n_omega_meas);
    run_nfft_kernel(nfft, coeff_K_Q, bgm_diff_w_K_Q[K/2], size, n_omega_meas);
    run_nfft_kernel(nfft, coeff_Q_K, bgm_diff_w_Q_K[K/2], size, n_omega_meas);
    run_nfft_kernel(nfft, coeff_Q_Q, bgm_diff_w_Q_Q[K/2], size, n_omega_meas);
  }
  nfft_finalize(&nfft);
}

void CTAUX::measure_green_matsubara_kspace_afm(std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_K, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_Q,
                                               std::vector<std::vector<std::complex<double> > > &bgm_diff_w_Q_K, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_Q_Q, int spin){

  std::vector<double> G_omega_K_K_re(n_omega_meas);
  std::vector<double> G_omega_K_K_im(n_omega_meas);
  std::vector<double> G_omega_K_Q_re(n_omega_meas);
  std::vector<double> G_omega_K_Q_im(n_omega_meas);
  std::vector<double> G_omega_Q_K_re(n_omega_meas);
  std::vector<double> G_omega_Q_K_im(n_omega_meas);
  std::vector<double> G_omega_Q_Q_re(n_omega_meas);
  std::vector<double> G_omega_Q_Q_im(n_omega_meas);
  for(alps::gf::momentum_index k(0);k<n_sites;k+=2){
    for(alps::gf::matsubara_index i(0);i<n_omega_meas;++i){
      two_by_two G0(
          green0_matsubara_kspace_doublecell(i,k  ,alps::gf::index(0), alps::gf::index(spin)),
          green0_matsubara_kspace_doublecell(i,k  ,alps::gf::index(1), alps::gf::index(spin)),
          green0_matsubara_kspace_doublecell(i,k+1,alps::gf::index(0), alps::gf::index(spin)),
          green0_matsubara_kspace_doublecell(i,k+1,alps::gf::index(1), alps::gf::index(spin)));
      two_by_two M(bgm_diff_w_K_K[k()/2][i()],bgm_diff_w_K_Q[k()/2][i()], bgm_diff_w_Q_K[k()/2][i()], bgm_diff_w_Q_Q[k()/2][i()]);
      two_by_two G=G0-(G0*M*G0)*(1./(beta*n_sites));
      G_omega_K_K_re[i()]=G(0,0).real()*sign;
      G_omega_K_K_im[i()]=G(0,0).imag()*sign;
      G_omega_K_Q_re[i()]=G(0,1).real()*sign;
      G_omega_K_Q_im[i()]=G(0,1).imag()*sign;
      G_omega_Q_K_re[i()]=G(1,0).real()*sign;
      G_omega_Q_K_im[i()]=G(1,0).imag()*sign;
      G_omega_Q_Q_re[i()]=G(1,1).real()*sign;
      G_omega_Q_Q_im[i()]=G(1,1).imag()*sign;
    }
    std::stringstream G_K_K_re_name, G_K_K_im_name;
    std::stringstream G_K_Q_re_name, G_K_Q_im_name;
    std::stringstream G_Q_K_re_name, G_Q_K_im_name;
    std::stringstream G_Q_Q_re_name, G_Q_Q_im_name;
    G_K_K_re_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_re_K_K"<<k();
    G_K_Q_re_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_re_K_Q"<<k();
    G_K_K_im_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_im_K_K"<<k();
    G_K_Q_im_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_im_K_Q"<<k();
    G_Q_K_re_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_re_Q_K"<<k();
    G_Q_Q_re_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_re_Q_Q"<<k();
    G_Q_K_im_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_im_Q_K"<<k();
    G_Q_Q_im_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_im_Q_Q"<<k();

    measurements[G_K_K_re_name.str().c_str()] <<(G_omega_K_K_re);
    measurements[G_K_K_im_name.str().c_str()] <<(G_omega_K_K_im);
    measurements[G_K_Q_re_name.str().c_str()] <<(G_omega_K_Q_re);
    measurements[G_K_Q_im_name.str().c_str()] <<(G_omega_K_Q_im);
    measurements[G_Q_K_re_name.str().c_str()] <<(G_omega_Q_K_re);
    measurements[G_Q_K_im_name.str().c_str()] <<(G_omega_Q_K_im);
    measurements[G_Q_Q_re_name.str().c_str()] <<(G_omega_Q_Q_re);
    measurements[G_Q_Q_im_name.str().c_str()] <<(G_omega_Q_Q_im);
  }
}


/*
void CTAUX::recompute_green_matsubara_kspace_slow(const blas::general_matrix<double> &M_up, std::vector<std::vector<std::vector<std::complex<double> > > >&gf_w_K_Kprime_up,
                                                  const blas::general_matrix<double> &M_dn, std::vector<std::vector<std::vector<std::complex<double> > > >&gf_w_K_Kprime_dn
                                                  ) const{
  if(green0_matsubara_kspace.shape()==diagonal) throw std::logic_error("shape of G0 not understood.");
  int size=M_up.size1();
  for(int w=0;w<n_omega_meas;++w){
    for(int K=0;K<n_sites;++K){
      for(int Kprime=0;Kprime<n_sites;++Kprime){
        gf_w_K_Kprime_up[K][Kprime][w]=green0_matsubara_kspace(w,K,Kprime,0);
        gf_w_K_Kprime_dn[K][Kprime][w]=green0_matsubara_kspace(w,K,Kprime,0);
      }
    }
    blas::general_matrix<std::complex<double> > Delta_up(n_sites,n_sites);
    blas::general_matrix<std::complex<double> > Delta_dn(n_sites,n_sites);
    Delta_up.clear();
    Delta_dn.clear();
    for(int L=0;L<n_sites;++L){
      for(int M=0;M<n_sites;++M){
        for(int p=0;p<size;++p){
          for(int q=0;q<size;++q){
            std::complex<double> times_exp=std::exp(std::complex<double>(0., (2*w+1)*(times[p]-times[q])*M_PI/beta));
            std::complex<double> sites_exp=exp_iksite[L+n_sites*sites[p] ]*exp_miksite[M+n_sites*sites[q] ];
            Delta_up(L,M)+=M_up(p,q)*times_exp*sites_exp/(beta*n_sites);
            Delta_dn(L,M)+=M_dn(p,q)*times_exp*sites_exp/(beta*n_sites);
          }
        }
        for(int K=0;K<n_sites;++K){
          for(int Kprime=0;Kprime<n_sites;++Kprime){
            gf_w_K_Kprime_up[K][Kprime][w]-=green0_matsubara_kspace(w,K,L,0)*Delta_up(L,M)*green0_matsubara_kspace(w,M,Kprime,0);
            gf_w_K_Kprime_dn[K][Kprime][w]-=green0_matsubara_kspace(w,K,L,1)*Delta_dn(L,M)*green0_matsubara_kspace(w,M,Kprime,1);
          }
        }
      }
    }
    //if(w==1){
    //  std::cout<<"Delta slow is: "<<std::endl<<Delta_up<<std::endl;
    //}
  }
}*/
