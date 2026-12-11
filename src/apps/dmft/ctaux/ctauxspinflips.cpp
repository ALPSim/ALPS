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

/// @file ctauxspinflips.cpp
/// @brief the spin-flip steps of a submatrix update

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "ctauxsim.h"

/// Attempts to flip up to phani_kmax distinct random spins, then updates N.
void CTAUX::flip_kmax_spins(){
  int N=spins.size();
  if(N==0) return;
  std::vector<int> attempted_spins(phani_kmax);
  for(int k=0;k<(phani_kmax>N?N:phani_kmax);++k){
    bool found_spin=true;
    int index;
    do{ // each spin at most once
      found_spin=true;
      index=random()*N;
      for(int i=0;i<k;++i){
        if(attempted_spins[i]==index) found_spin=false;
      }
    }while(!found_spin);
    attempted_spins[k]=index;
    double acceptance_rate=compute_flip_ratio(index);
    if(std::abs(acceptance_rate)>random()){
      if(acceptance_rate<0){
        sign*=-1.;
      }
      accept_flip(index);
    }
  }
  recompute_N_flip(G_up, dinv_up, Gamma_inv_up, N_up);
  recompute_N_flip(G_dn, dinv_dn, Gamma_inv_dn, N_dn);
  p_vec.resize(0);
  G_up.resize(spins.size()+phani_maxins, phani_kmax);
  G_dn.resize(spins.size()+phani_maxins, phani_kmax);
  G_up.clear(); G_dn.clear();
  old_spins=spins;
  Gamma_inv_up.resize(0);
  Gamma_inv_dn.resize(0);
  if((int)order != N_up.size()) throw std::logic_error("inconsistency: N_up.size() is not order after shrink.");
  phani_curins=0;
}

double CTAUX::compute_flip_ratio(int index){
  gamma_k_up = std::exp( 2.*gamma*spins[index]) -1.;
  gamma_k_dn = std::exp(-2.*gamma*spins[index]) -1.;
  double S_up= compute_green_up_old_old(index,index)-(1.+gamma_k_up)/gamma_k_up;
  double S_dn= compute_green_dn_old_old(index,index)-(1.+gamma_k_dn)/gamma_k_dn;

  R_up.resize(p_vec.size()); R_dn.resize(p_vec.size()); Q_up.resize(p_vec.size()); Q_dn.resize(p_vec.size());
  R_up_Gamma_inv_up.resize(p_vec.size());
  R_dn_Gamma_inv_dn.resize(p_vec.size());
  for(unsigned int i=0;i<p_vec.size();++i){
    R_up(i)=compute_green_up_old_old(index, p_vec[i]);
    R_dn(i)=compute_green_dn_old_old(index, p_vec[i]);
    Q_up(i)=compute_green_up_old_old(p_vec[i], index);
    Q_dn(i)=compute_green_dn_old_old(p_vec[i], index);
  }
  double prod_up=0, prod_dn=0;
  if(R_up.size()>0){
    Gamma_inv_up.left_multiply(R_up, R_up_Gamma_inv_up);
    Gamma_inv_dn.left_multiply(R_dn, R_dn_Gamma_inv_dn);
    for(int i=0;i<R_up_Gamma_inv_up.size();++i){
      prod_up+=R_up_Gamma_inv_up(i)*Q_up(i);
      prod_dn+=R_dn_Gamma_inv_dn(i)*Q_dn(i);
    }
  }
  S_tilde_up = 1./(S_up - prod_up);
  S_tilde_dn = 1./(S_dn - prod_dn);
  return gamma_k_up*gamma_k_dn/(S_tilde_up*S_tilde_dn);
}

/// Gamma_inv grows by the row and column of the flipped spin; G gains its column.
void CTAUX::accept_flip(int index){
  p_vec.push_back(index);
  const unsigned int last=p_vec.size()-1;

  if(Gamma_inv_up.size()>0){
    Gamma_inv_up_Q_up.resize(p_vec.size());
    Gamma_inv_dn_Q_dn.resize(p_vec.size());
    Gamma_inv_up.right_multiply(Q_up, Gamma_inv_up_Q_up);
    Gamma_inv_dn.right_multiply(Q_dn, Gamma_inv_dn_Q_dn);

    Gamma_inv_up.add_outer_product(Gamma_inv_up_Q_up, R_up_Gamma_inv_up, S_tilde_up);
    Gamma_inv_dn.add_outer_product(Gamma_inv_dn_Q_dn, R_dn_Gamma_inv_dn, S_tilde_dn);
  }
  Gamma_inv_up.resize(p_vec.size(), p_vec.size());
  Gamma_inv_dn.resize(p_vec.size(), p_vec.size());
  for(unsigned int k=0;k<last;++k){
    Gamma_inv_up(last, k)=-R_up_Gamma_inv_up(k)*S_tilde_up;
    Gamma_inv_dn(last, k)=-R_dn_Gamma_inv_dn(k)*S_tilde_dn;
    Gamma_inv_up(k, last)=-Gamma_inv_up_Q_up(k)*S_tilde_up;
    Gamma_inv_dn(k, last)=-Gamma_inv_dn_Q_dn(k)*S_tilde_dn;
  }
  Gamma_inv_up(last,last)=S_tilde_up;
  Gamma_inv_dn(last,last)=S_tilde_dn;

  for (unsigned int k=0;k<spins.size();++k){
    G_up(k, last) = compute_green_up_old_old(k, index);
    G_dn(k, last) = compute_green_dn_old_old(k, index);
  }
  dinv_up(last)=1./(1.+gamma_k_up);
  dinv_dn(last)=1./(1.+gamma_k_dn);
  spins[index]*=-1;
}

/// N after a spin-flip step: N minus the product of the columns G of the flipped
/// spins, Gamma_inv and the rows of N of the flipped spins; then the rows of the
/// flipped spins are scaled by D^{-1}.
void CTAUX::recompute_N_flip(const ctaux_blas::general_matrix<double> &G, const ctaux_blas::vector &dinv, const ctaux_blas::matrix &Gamma_inv, ctaux_blas::matrix &N){
  if(p_vec.size()==0) return;
  int newsize=N.size();
  ctaux_blas::general_matrix<double> &N_rows=flip_N_rows;
  ctaux_blas::matrix &N0=flip_N0;
  N_rows.resize(p_vec.size(), newsize);
  N0.resize_nocopy(newsize);

  for(unsigned int i=0;i<p_vec.size();++i){
    for(int j=0;j<N.size();++j){
      N_rows(i,j) = N(p_vec[i],j);
    }
  }
  for(int i=0;i<N.size();++i){
    for(int j=0;j<N.size();++j){
      N0(i,j)=N(i,j);
    }
  }

  char notrans='N';
  int pvecsize=p_vec.size();
  double one_double=1.;
  double minusone_double=-1.;
  double zero_double=0.;

  ctaux_blas::general_matrix<double> &tmp=flip_tmp;
  tmp.resize(p_vec.size(), newsize);
  ctaux_blas::dgemm_(&notrans, &notrans, &newsize, &pvecsize, &pvecsize, &one_double, &(N_rows(0,0)), &(N_rows.size2()),
               &(Gamma_inv(0,0)), &(Gamma_inv.memory_size()),
               &zero_double, &(tmp(0,0)), &(tmp.size2()));
  ctaux_blas::dgemm_(&notrans, &notrans, &newsize, &newsize, &pvecsize, &minusone_double, &(tmp(0,0)), &(tmp.size2()),
               &(G(0,0)), &(G.size2()),
               &one_double, &(N0(0,0)), &(N0.memory_size()));
  for(unsigned int i=0;i<p_vec.size();++i){
    for(int j=0;j<N0.size();++j){
      N0(p_vec[i],j)*=dinv(i);
    }
  }
  N0.swap(N);
}
