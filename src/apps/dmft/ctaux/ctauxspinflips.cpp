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


/// @file ctauxupdates.cpp
/// @brief implementation of the ctaux solver

#include <cmath>
#include <cluster.h>
#include "ctauxsim.h"

using namespace std;
using namespace alps;


void recompute_N_flip(const float_t_genmatrix&G0, const float_t_vector &dinv,  const float_t_matrix &Gamma_inv, float_t_matrix&N, const std::vector<int> &p_vec);

void CTAUX::flip_kmax_spins(){ //try to use the phani updates to flip kmax spins
  int N=spins.size();
  if(N==0) return; //nothing to flip.
  //clock_t spinflip_start=clock();
  std::vector<int> attempted_spins(phani_kmax);
  double rate=1;
  for(int k=0;k<(phani_kmax>N?N:phani_kmax);++k){ //perform kmax updates
    bool found_spin=true;
    int index;
    do{
      found_spin=true;
      index=random()*N;
      for(int i=0;i<k;++i){
        if(attempted_spins[i]==index) found_spin=false;
      }
    }while(!found_spin); //make sure we flip a spin only once.
    attempted_spins[k]=index;
    double acceptance_rate=compute_flip_ratio(index);
    //std::cout<<"spinflip acceptance rate: "<<acceptance_rate<<std::endl;
    if(std::abs(acceptance_rate)>random()){
      if(acceptance_rate<0){
        sign*=-1.;
      }
      accept_flip(index);
      rate*=acceptance_rate;
      //std::cout<<"accept: "<<index<<" "<<acceptance_rate<<std::endl;
    }else{
      ; //do nothing
    }
  }
  //the recompute step
  //clock_t recompute_spinflip_start=clock();
  //double detprodold=N_up.determinant()*N_dn.determinant();
  //std::cout<<"old det up: "<<N_up.determinant()<<" down: "<<N_dn.determinant()<<std::endl;
  recompute_N_flip(G_up, dinv_up, Gamma_inv_up, N_up, p_vec);
  recompute_N_flip(G_dn, dinv_dn, Gamma_inv_dn, N_dn, p_vec);
  //std::cout<<"new det up: "<<N_up.determinant()<<" down: "<<N_dn.determinant()<<std::endl;
  //double detprodnew=N_up.determinant()*N_dn.determinant();
  //std::cout<<"ratio: "<<detprodnew/detprodold<<" rec.: "<<1./rate<<std::endl;
  p_vec.resize(0);
  G_up.resize(spins.size()+phani_maxins, phani_kmax);
  G_dn.resize(spins.size()+phani_maxins, phani_kmax);
  G_up.clear(); G_dn.clear();
  old_spins.resize(spins.size());
  Gamma_inv_up.resize(0);
  Gamma_inv_dn.resize(0);
  std::copy(spins.begin(), spins.end(), old_spins.begin());
  //for(int i=0;i<spins.size();++i) std::cout<<"("<<spins[i]<<","<<sites[i]<<") "; std::cout<<std::endl;
  //if((std::abs(detprodnew/detprodold-1./rate)/std::abs(1./rate))>1.e-2) throw std::logic_error("relative error in spinflip too big!");
  if((int)order != N_up.size()) throw(std::logic_error("inconsistency: N_up.size() is not order after shrink."));
  phani_curins=0;
  /*clock_t recompute_spinflip_end=clock();
  static int z=0;
  z++;
  static int recompute_time=0;
  static int total_spinflip_time=0;
  total_spinflip_time+=recompute_spinflip_end-spinflip_start;
  recompute_time+=recompute_spinflip_end-recompute_spinflip_start;*/
  /*if(z%100==0){
    std::cout<<"total: "<<total_spinflip_time<<" recompute: "<<recompute_time<<std::endl;
    std::cout<<"ratio: "<<recompute_time/(double)total_spinflip_time<<std::endl;
    std::cout<<"current order: "<<order<<std::endl;
    total_spinflip_time=0;
    recompute_time=0;
  }*/
}

double CTAUX::compute_flip_ratio(int index){
  gamma_k_up = std::exp( 2.*gamma*spins[index]) -1.;
  gamma_k_dn = std::exp(-2.*gamma*spins[index]) -1.;
  S_up= compute_green_up_old_old(index,index)-(1.+gamma_k_up)/gamma_k_up;
  S_dn= compute_green_dn_old_old(index,index)-(1.+gamma_k_dn)/gamma_k_dn;

  R_up.resize(p_vec.size()); R_dn.resize(p_vec.size()); Q_up.resize(p_vec.size()); Q_dn.resize(p_vec.size());
  R_up_Gamma_inv_up.resize(p_vec.size());
  R_dn_Gamma_inv_dn.resize(p_vec.size());
  for(unsigned int i=0;i<p_vec.size();++i){
    R_up(i)=compute_green_up_old_old(index, p_vec[i]);
    R_dn(i)=compute_green_dn_old_old(index, p_vec[i]);
    Q_up(i)=compute_green_up_old_old(p_vec[i], index);
    Q_dn(i)=compute_green_dn_old_old(p_vec[i], index);
  }
  if(R_up.size()>0){
    Gamma_inv_up.left_multiply(R_up, R_up_Gamma_inv_up);
    Gamma_inv_dn.left_multiply(R_dn, R_dn_Gamma_inv_dn);
  }
  double prod_up=0, prod_dn=0;
  if(R_up.size()>0){
    for(int i=0;i<R_up_Gamma_inv_up.size();++i){
      prod_up+=R_up_Gamma_inv_up(i)*Q_up(i);
      prod_dn+=R_dn_Gamma_inv_dn(i)*Q_dn(i);
    }
  }
  S_tilde_up = 1./(S_up - prod_up);
  S_tilde_dn = 1./(S_dn - prod_dn);
//std::cout<<"returning flip rate. values are: "<<S_tilde_up<<std::endl;
//std::cout<<"returning flip rate. values are: "<<S_tilde_dn<<std::endl;
//std::cout<<"returning flip rate. values are: "<<gamma_k_up<<std::endl;
//std::cout<<"returning flip rate. values are: "<<gamma_k_dn<<std::endl;
  return gamma_k_up*gamma_k_dn/(S_tilde_up*S_tilde_dn);
}
void CTAUX::accept_flip(int index){
  p_vec.push_back(index);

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
  for(unsigned int k=0;k<p_vec.size()-1;++k){
    Gamma_inv_up(p_vec.size()-1, k)=-R_up_Gamma_inv_up(k)*S_tilde_up;
    Gamma_inv_dn(p_vec.size()-1, k)=-R_dn_Gamma_inv_dn(k)*S_tilde_dn;
    Gamma_inv_up(k, p_vec.size()-1)=-Gamma_inv_up_Q_up(k)*S_tilde_up;
    Gamma_inv_dn(k, p_vec.size()-1)=-Gamma_inv_dn_Q_dn(k)*S_tilde_dn;
  }
  Gamma_inv_up(p_vec.size()-1,p_vec.size()-1)=S_tilde_up;
  Gamma_inv_dn(p_vec.size()-1,p_vec.size()-1)=S_tilde_dn;

  //now fill in G:
  for (unsigned int k=0;k<spins.size();++k){
    G_up(k, p_vec.size()-1) = compute_green_up_old_old(k, index);
    G_dn(k, p_vec.size()-1) = compute_green_dn_old_old(k, index);
  }
  //and finally adjust dinv:
  dinv_up(p_vec.size()-1)=1./(1.+gamma_k_up);
  dinv_dn(p_vec.size()-1)=1./(1.+gamma_k_dn);
  spins[index]*=-1;
}
void recompute_N_flip(const float_t_genmatrix&G0, const float_t_vector &dinv,  const float_t_matrix &Gamma_inv, float_t_matrix&N, const std::vector<int> &p_vec){
  if(p_vec.size()==0) return; //no new spins added
  int newsize=N.size();
  static float_t_genmatrix N_new(p_vec.size(), newsize); //size of the new N
  static float_t_matrix N0(newsize);
  /*float_t_genmatrix N_new(p_vec.size(), newsize); //size of the new N
  float_t_matrix N0(newsize);*/
  N_new.resize(p_vec.size(), newsize);
  N0.resize_nocopy(newsize);

  //std::cout<<"pvec size: "<<p_vec.size()<<" newsize: "<<newsize<<" cur size: "<<N.size()<<std::endl;

  //      / N0       | 0 \  
  //  N0= |------------  |
  //      \ R_tilde  | 1 /

  //N_new is a p_vec.size() * (newsize) - matrix
  //computed the changed N_matrix entries
  for(unsigned int i=0;i<p_vec.size();++i){
    for(int j=0;j<N.size();++j){
      N_new(i,j) = N(p_vec[i],j);
    }
  }
  for(int i=0;i<N.size();++i){
    for(int j=0;j<N.size();++j){
      N0(i,j)=N(i,j);
    }
  }
  /*std::cout<<"N_new: "<<N_new<<std::endl;
  std::cout<<"N0: "<<N0<<std::endl;
  std::cout<<"N: "<<N<<std::endl;*/

  char notrans='N';
  int pvecsize=p_vec.size();
  double one_double=1.;
  double minusone_double=-1.;
  double zero_double=0.;
  
  static float_t_genmatrix tmp2(p_vec.size(), newsize);
  tmp2.resize(p_vec.size(), newsize);
  
  //std::cout<<cred<<"new code: Gamma inv: "<<cblack<<std::endl;
  //std::cout<<Gamma_inv<<std::endl;
  //std::cout<<"mult size: "<<newsize<<" "<<pvecsize<<" "<<pvecsize<<std::endl;
  blas::dgemm_(&notrans, &notrans, &newsize, &pvecsize,&pvecsize,&one_double, &(N_new(0,0)), &(N_new.size2()),
                                                     &(Gamma_inv(0,0)), &(Gamma_inv.memory_size()),
                                        &zero_double, &(tmp2(0,0)), &(tmp2.size2()));
  blas::dgemm_(&notrans, &notrans, &newsize, &newsize,&pvecsize,&minusone_double, &(tmp2(0,0)), &(tmp2.size2()),
                                                     &(G0(0,0)), &(G0.size2()),
                                        &one_double, &(N0(0,0)), &(N0.memory_size()));
  for(unsigned int i=0;i<p_vec.size();++i){
    for(int j=0;j<N0.size();++j){
      N0(p_vec[i],j)*=dinv(i);
    }
  }
  N0.swap(N);
  //std::cout<<"new N: "<<N<<std::endl;
}
