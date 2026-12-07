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
/// @brief the insertion and removal steps of a submatrix update (Gull et al., PRB 83, 075122 (2011))
///
/// A submatrix step proposes phani_maxins new spins (compute_new_green0) and makes
/// phani_maxins insertion or removal attempts. Gamma_inv is the inverse of the
/// matrix Gamma of the spins changed in this step (p_vec); N is updated only at the
/// end of the step (recompute_green_function).

#include <cmath>
#include <memory>
#include <stdexcept>

#include "ctauxsim.h"

double CTAUX::green0_spline(const double delta_t, const int s1, const int s2, const int flavor) const{
  const alps::gf::real_space_index r1(s1), r2(s2);
  const alps::gf::index f(flavor);
  if(delta_t*delta_t < almost_zero){
    return green0(alps::gf::itime_index(0),r1,r2,f);
  } else if(delta_t>0){
    double n= (delta_t*n_tau*temperature);
    int n_lower=(int)n;
    const double &g1=green0(alps::gf::itime_index(n_lower),r1,r2,f);
    const double &g2=green0(alps::gf::itime_index(n_lower+1),r1,r2,f);
    return g1+(g2-g1)*(n-n_lower);
  } else{
    // G0(-tau) = -G0(beta-tau)
    double n= ((beta+delta_t)*n_tau*temperature);
    int n_lower=(int)n;
    const double &g1=green0(alps::gf::itime_index(n_lower),r1,r2,f);
    const double &g2=green0(alps::gf::itime_index(n_lower+1),r1,r2,f);
    return -g1+(g1-g2)*(n-n_lower);
  }
}

/// Proposes the phani_maxins spins of this submatrix step at random times and sites,
/// and computes G0 between them and the configuration and G = N G0 for them.
void CTAUX::compute_new_green0(){
  new_times.resize(phani_maxins);
  new_sites.resize(phani_maxins);
  new_spins.resize(phani_maxins);
  green0_up_n_i.resize(phani_maxins, spins.size());
  green0_dn_n_i.resize(phani_maxins, spins.size());
  green0_up_i_n.resize(spins.size(),phani_maxins);
  green0_dn_i_n.resize(spins.size(),phani_maxins);
  G_up_old_new.resize(spins.size(),phani_maxins);
  G_dn_old_new.resize(spins.size(),phani_maxins);
  green0_up_n_n.resize(phani_maxins);
  green0_dn_n_n.resize(phani_maxins);

  for(int k=0;k<phani_maxins;++k){
    new_spins[k]=random()<0.5?-1:1;
    new_times[k]=random()*beta;
    new_sites[k]=(int)(random()*n_sites);
  }
  for(int k=0;k<phani_maxins;++k){
    for(std::size_t l=0;l<spins.size();++l){
      green0_up_n_i(k,l)=green0_spline(new_times[k]-times[l], new_sites[k], sites[l], 0);
      green0_dn_n_i(k,l)=green0_spline(new_times[k]-times[l], new_sites[k], sites[l], 1);
      green0_up_i_n(l,k)=green0_spline(times[l]-new_times[k], sites[l], new_sites[k], 0);
      green0_dn_i_n(l,k)=green0_spline(times[l]-new_times[k], sites[l], new_sites[k], 1);
    }
  }
  for(int k=0;k<phani_maxins;++k){
    for(int l=0;l<phani_maxins;++l){
      green0_up_n_n(k,l)=green0_spline(new_times[k]-new_times[l], new_sites[k], new_sites[l], 0);
      green0_dn_n_n(k,l)=green0_spline(new_times[k]-new_times[l], new_sites[k], new_sites[l], 1);
    }
  }
  phani_curins=0;
  // O(N^2 k), one of the most expensive steps
  if(spins.size()>0){
    N_up.matrix_right_multiply(green0_up_i_n, G_up_old_new);
    N_dn.matrix_right_multiply(green0_dn_i_n, G_dn_old_new);
  }
}

namespace {
/// D = A diag(v) C for column-major A (m x k, leading dimension lda), C (k x n, ldc)
/// and D (m x n, ldd): scales the columns of A by v, then multiplies with dgemm.
void gemm_scaled_columns(int m, int n, int k, const double *a, int lda, const double *v,
                         const double *c, int ldc, double *d, int ldd){
  std::unique_ptr<double[]> av(new double[static_cast<std::size_t>(m)*k]); // not zero-filled: every entry is written below
  for(int j=0;j<k;++j)
    for(int i=0;i<m;++i)
      av[i+static_cast<std::size_t>(j)*m]=v[j]*a[i+static_cast<std::size_t>(j)*lda];
  const char notrans='N';
  const double one=1., zero=0.;
  ctaux_blas::dgemm_(&notrans, &notrans, &m, &n, &k, &one, av.get(), &m, c, &ldc, &zero, d, &ldd);
}
}

/// R_tilde = G0(tau_new, tau_i) (e^V - 1) N, the rows of N for the proposed spins
void CTAUX::compute_r_tilde(){
  if(spins.size()==0) return;
  R_tilde_up.resize(phani_maxins, spins.size());
  R_tilde_dn.resize(phani_maxins, spins.size());

  ctaux_blas::rsvector egmm1 (spins.size());
  ctaux_blas::rsvector emgmm1(spins.size());
  for(std::size_t j=0;j<spins.size();++j){
    egmm1 (j)=(std::exp(-gamma*spins[j])-1);
    emgmm1(j)=(std::exp( gamma*spins[j])-1);
  }
  const int s=spins.size();
  gemm_scaled_columns(s, phani_maxins, s, &(N_up(0,0)), N_up.memory_size(), &(egmm1(0)),
                      &(green0_up_n_i(0,0)), green0_up_n_i.size2(), &(R_tilde_up(0,0)), s);
  gemm_scaled_columns(s, phani_maxins, s, &(N_dn(0,0)), N_dn.memory_size(), &(emgmm1(0)),
                      &(green0_dn_n_i(0,0)), green0_dn_n_i.size2(), &(R_tilde_dn(0,0)), s);
}

void CTAUX::update_single_spin(){
  if(random()<0.5){
    update_single_spin_up();
  }else{
    update_single_spin_down();
  }
}

/// insert the next proposed spin
void CTAUX::update_single_spin_up(){
  double ratio=1./compute_determinant_ratio_up();
  double acceptance_rate=K/(order+1)*ratio;
  if(std::abs(acceptance_rate)>random()){
    if(acceptance_rate<0){
      sign *=-1.;
    }
    accept_move_up();
  }else{
    new_spins[phani_curins-1]=0;
  }
}

/// remove a random spin: an old one, or one inserted in this step
void CTAUX::update_single_spin_down(){
  if(order==0) return;
  int site;
  int spin;
  bool newspin=false;
  do{
    site=(int)(random()*(spins.size()+phani_curins));
    newspin=(site>=(int)spins.size());
    spin=(newspin?new_spins[site-spins.size()]:spins[site]);
  }while(spin==0); // a spin that is still there
  double det_rat=1./(newspin?compute_determinant_ratio_down_newsite(site):compute_determinant_ratio_down(site));
  double acceptance_rate=(order/K)*det_rat;
  if(std::abs(acceptance_rate)>random()){
    if(acceptance_rate<0){
      sign*=-1.;
    }
    if(!newspin)
      accept_move_down(site);
    else
      accept_move_down_new(site);
  }
}

double CTAUX::compute_determinant_ratio_up(){
  int sub_k=p_vec.size();
  int thisindex=phani_curins++;
  gamma_k_up = std::exp(-gamma*new_spins[thisindex])-1.;
  gamma_k_dn = std::exp( gamma*new_spins[thisindex])-1.;
  for(int l=0;l<sub_k;++l){
    if(p_vec[l]<(int)spins.size()){
      s_up(l)=G_up_old_new(p_vec[l], thisindex);
      s_dn(l)=G_dn_old_new(p_vec[l], thisindex);
    }else{
      s_up(l)=new_spins[p_vec[l]-spins.size()]==0?0.:compute_green_up_new_new(p_vec[l]-spins.size(),thisindex);
      s_dn(l)=new_spins[p_vec[l]-spins.size()]==0?0.:compute_green_dn_new_new(p_vec[l]-spins.size(),thisindex);
    }
  }
  for(int l=0;l<sub_k;++l){
    if(p_vec[l]<(int)spins.size()){
      w_up(l)=compute_green_up_new_old(thisindex,p_vec[l]);
      w_dn(l)=compute_green_dn_new_old(thisindex,p_vec[l]);
    }else{
      w_up(l)=new_spins[p_vec[l]-spins.size()]==0?0.:compute_green_up_new_new(thisindex,p_vec[l]-spins.size());
      w_dn(l)=new_spins[p_vec[l]-spins.size()]==0?0.:compute_green_dn_new_new(thisindex,p_vec[l]-spins.size());
    }
  }
  double d_up=compute_green_up_new_new(thisindex,thisindex)-(1+gamma_k_up)/gamma_k_up;
  double d_dn=compute_green_dn_new_new(thisindex,thisindex)-(1+gamma_k_dn)/gamma_k_dn;

  // w Gamma_inv s
  double i_up=0, i_dn=0;
  if(sub_k>0){
    ctaux_blas::vector v_up(sub_k), v_dn(sub_k);
    Gamma_inv_up.right_multiply(s_up, v_up);
    Gamma_inv_dn.right_multiply(s_dn, v_dn);
    for(int i=0;i<sub_k;++i){
      i_up+=w_up(i)*v_up(i);
      i_dn+=w_dn(i)*v_dn(i);
    }
  }

  beta_up=d_up-i_up;
  beta_dn=d_dn-i_dn;
  return 1./(beta_up*gamma_k_up*beta_dn*gamma_k_dn);
}

double CTAUX::compute_determinant_ratio_down(int site){
  if(site>=(int)spins.size()) throw std::logic_error("wait until recompute before removing a newly inserted spin!");
  if(spins[site]==0) throw std::logic_error("trying to remove spin at site where entry is already zero!");
  int sub_k=(int)p_vec.size();
  // the removal gamma has the opposite sign of the insertion gamma
  gamma_k_up = std::exp( gamma*spins[site])-1.;
  gamma_k_dn = std::exp(-gamma*spins[site])-1.;

  for(int l=0;l<sub_k;++l){
    if(p_vec[l]<(int)spins.size()){
      s_up(l)=compute_green_up_old_old(p_vec[l],site);
      s_dn(l)=compute_green_dn_old_old(p_vec[l],site);
    }else{
      s_up(l)=new_spins[p_vec[l]-spins.size()]==0?0.:compute_green_up_new_old(p_vec[l]-spins.size(),site);
      s_dn(l)=new_spins[p_vec[l]-spins.size()]==0?0.:compute_green_dn_new_old(p_vec[l]-spins.size(),site);
    }
  }
  for(int l=0;l<sub_k;++l){
    if(p_vec[l]<(int)spins.size()){
      w_up(l)=compute_green_up_old_old(site,p_vec[l]);
      w_dn(l)=compute_green_dn_old_old(site,p_vec[l]);
    }else{
      w_up(l)=new_spins[p_vec[l]-spins.size()]==0?0.:G_up_old_new(site, p_vec[l]-spins.size());
      w_dn(l)=new_spins[p_vec[l]-spins.size()]==0?0.:G_dn_old_new(site, p_vec[l]-spins.size());
    }
  }
  double d_up=compute_green_up_old_old(site, site)-(1+gamma_k_up)/gamma_k_up;
  double d_dn=compute_green_dn_old_old(site, site)-(1+gamma_k_dn)/gamma_k_dn;

  // w Gamma_inv s
  double i_up=0, i_dn=0;
  if(sub_k>0){
    ctaux_blas::vector v_up(sub_k), v_dn(sub_k);
    Gamma_inv_up.right_multiply(s_up,v_up);
    Gamma_inv_dn.right_multiply(s_dn,v_dn);
    for(int i=0;i<sub_k;++i){
      i_up+=w_up(i)*v_up(i);
      i_dn+=w_dn(i)*v_dn(i);
    }
  }

  beta_up=d_up-i_up;
  beta_dn=d_dn-i_dn;
  return 1./(beta_up*gamma_k_up*beta_dn*gamma_k_dn);
}

/// Removing a spin inserted in this step only undoes its row and column of Gamma_inv.
double CTAUX::compute_determinant_ratio_down_newsite(int site){
  const int new_site=site-spins.size();
  if(new_site<0) throw std::logic_error("internal error with site index: <0 in new remove");
  if(new_spins[new_site]==0) throw std::logic_error("trying to remove spin at site where entry is already zero!");

  gamma_k_up = std::exp(-gamma*new_spins[new_site])-1.;
  gamma_k_dn = std::exp( gamma*new_spins[new_site])-1.;

  int oldindex=-1;
  for(unsigned int i=0;i<p_vec.size();++i){
    if(p_vec[i]==site) oldindex=i;
  }
  if(oldindex==-1) throw std::logic_error("trying to remove a spin that wasn't inserted before!");
  double Stilde_up=Gamma_inv_up(oldindex,oldindex);
  double Stilde_dn=Gamma_inv_dn(oldindex,oldindex);

  double ratio=Stilde_up*Stilde_dn;
  return 1./(ratio/(gamma_k_up*gamma_k_dn));
}

/// Gamma_inv grows by the row and column of the new spin (block-matrix inverse);
/// G gains the column of the new spin.
void CTAUX::accept_move_up(){
  int sub_k=p_vec.size();
  int index=(phani_curins-1)+spins.size();
  p_vec.push_back(index);

  ctaux_blas::vector Gammainv_s_up(sub_k);
  ctaux_blas::vector Gammainv_s_dn(sub_k);
  ctaux_blas::vector w_Gammainv_up(sub_k);
  ctaux_blas::vector w_Gammainv_dn(sub_k);
  if(sub_k > 0){
    Gamma_inv_up.right_multiply(s_up, Gammainv_s_up);
    Gamma_inv_dn.right_multiply(s_dn, Gammainv_s_dn);
    Gamma_inv_up.left_multiply(w_up, w_Gammainv_up);
    Gamma_inv_dn.left_multiply(w_dn, w_Gammainv_dn);
    Gamma_inv_up.add_outer_product(Gammainv_s_up, w_Gammainv_up, 1./beta_up);
    Gamma_inv_dn.add_outer_product(Gammainv_s_dn, w_Gammainv_dn, 1./beta_dn);
  }
  Gamma_inv_up.resize(sub_k+1);
  Gamma_inv_dn.resize(sub_k+1);
  for(int i=0;i<sub_k;++i){
    Gamma_inv_up(i,sub_k)=-Gammainv_s_up(i)/beta_up;
    Gamma_inv_dn(i,sub_k)=-Gammainv_s_dn(i)/beta_dn;
    Gamma_inv_up(sub_k,i)=-1./beta_up*w_Gammainv_up(i);
    Gamma_inv_dn(sub_k,i)=-1./beta_dn*w_Gammainv_dn(i);
  }
  Gamma_inv_up(sub_k,sub_k)=1./beta_up;
  Gamma_inv_dn(sub_k,sub_k)=1./beta_dn;

  dinv_up(sub_k)=1./(1.+gamma_k_up);
  dinv_dn(sub_k)=1./(1.+gamma_k_dn);

  order++;

  for(int l=0;l<(int) spins.size();++l){
    G_up(l, sub_k)=G_up_old_new(l, p_vec[sub_k]-spins.size());
    G_dn(l, sub_k)=G_dn_old_new(l, p_vec[sub_k]-spins.size());
  }
  for(int l=0;l<(int)new_spins.size();++l){
    G_up(spins.size()+l, sub_k)=compute_green_up_new_new(l, index-spins.size());
    G_dn(spins.size()+l, sub_k)=compute_green_dn_new_new(l, index-spins.size());
  }
}

/// as accept_move_up, for the removal of an old spin
void CTAUX::accept_move_down(int site){
  int sub_k=p_vec.size();
  p_vec.push_back(site);

  ctaux_blas::vector Gammainv_s_up(sub_k);
  ctaux_blas::vector Gammainv_s_dn(sub_k);
  ctaux_blas::vector w_Gammainv_up(sub_k);
  ctaux_blas::vector w_Gammainv_dn(sub_k);
  if(sub_k>0){
    Gamma_inv_up.right_multiply(s_up, Gammainv_s_up);
    Gamma_inv_dn.right_multiply(s_dn, Gammainv_s_dn);
    Gamma_inv_up.left_multiply(w_up, w_Gammainv_up);
    Gamma_inv_dn.left_multiply(w_dn, w_Gammainv_dn);
    Gamma_inv_up.add_outer_product(Gammainv_s_up, w_Gammainv_up, 1./beta_up);
    Gamma_inv_dn.add_outer_product(Gammainv_s_dn, w_Gammainv_dn, 1./beta_dn);
  }
  Gamma_inv_up.resize(sub_k+1);
  Gamma_inv_dn.resize(sub_k+1);
  for(int i=0;i<sub_k;++i){
    Gamma_inv_up(i,sub_k)=-Gammainv_s_up(i)/beta_up;
    Gamma_inv_dn(i,sub_k)=-Gammainv_s_dn(i)/beta_dn;
    Gamma_inv_up(sub_k,i)=-1./beta_up*w_Gammainv_up(i);
    Gamma_inv_dn(sub_k,i)=-1./beta_dn*w_Gammainv_dn(i);
  }
  Gamma_inv_up(sub_k,sub_k)=1./beta_up;
  Gamma_inv_dn(sub_k,sub_k)=1./beta_dn;

  dinv_up(sub_k)=1./(1.+gamma_k_up);
  dinv_dn(sub_k)=1./(1.+gamma_k_dn);

  order--;

  for(std::size_t l=0;l<spins.size();++l){
    G_up(l, sub_k)=compute_green_up_old_old(l, site);
    G_dn(l, sub_k)=compute_green_dn_old_old(l, site);
  }
  for(std::size_t l=0;l<new_spins.size();++l){
    G_up(spins.size()+l, sub_k)=compute_green_up_new_old(l, site);
    G_dn(spins.size()+l, sub_k)=compute_green_dn_new_old(l, site);
  }

  spins[site]=0;
}

/// Removes a spin inserted in this step: its row and column of Gamma_inv are
/// projected out and replaced by those of the unit matrix, and D^{-1} by 1.
void CTAUX::accept_move_down_new(int site){
  int oldindex=-1;
  int sub_k=p_vec.size();
  for(int i=0;i<sub_k;++i){
    if(p_vec[i]==site) oldindex=i;
  }
  if(oldindex==-1) throw std::logic_error("trying to remove a spin that wasn't inserted before!");

  dinv_up(oldindex)=1.;
  dinv_dn(oldindex)=1.;
  new_spins[site-spins.size()]=0;
  order--;

  ctaux_blas::vector Qtilde_up(sub_k);
  ctaux_blas::vector Qtilde_dn(sub_k);
  ctaux_blas::vector Rtilde_up(sub_k);
  ctaux_blas::vector Rtilde_dn(sub_k);
  for(int i=0;i<sub_k;++i){
    Qtilde_up(i)=Gamma_inv_up(oldindex,i);
    Qtilde_dn(i)=Gamma_inv_dn(oldindex,i);
    Rtilde_up(i)=Gamma_inv_up(i,oldindex);
    Rtilde_dn(i)=Gamma_inv_dn(i,oldindex);
  }
  double Stilde_up=Gamma_inv_up(oldindex,oldindex);
  double Stilde_dn=Gamma_inv_dn(oldindex,oldindex);

  for(int i=0;i<sub_k;++i){
    for(int j=0;j<sub_k;++j){
      if(i==oldindex || j==oldindex){
        Gamma_inv_up(i,j)=0;
        Gamma_inv_dn(i,j)=0;
      }else{
        Gamma_inv_up(i,j)-=Qtilde_up(j)*Rtilde_up(i)/Stilde_up;
        Gamma_inv_dn(i,j)-=Qtilde_dn(j)*Rtilde_dn(i)/Stilde_dn;
      }
    }
  }
  Gamma_inv_up(oldindex,oldindex)=1.;
  Gamma_inv_dn(oldindex,oldindex)=1.;
}

/// G between two proposed spins: R_tilde G0(tau_i, tau_new) + G0(tau_new, tau_new')
double CTAUX::compute_green_up_new_new(int i, int j){
  int one_int=1;
  int size=spins.size();
  return size>0?ctaux_blas::ddot_(&size,&(R_tilde_up(i,0)),&one_int,&(green0_up_i_n(0,j)),&(green0_up_i_n.size2()))+green0_up_n_n(i,j):green0_up_n_n(i,j);
}
double CTAUX::compute_green_dn_new_new(int i, int j){
  int one_int=1;
  int size=spins.size();
  return size>0?ctaux_blas::ddot_(&size,&(R_tilde_dn(i,0)),&one_int,&(green0_dn_i_n(0,j)),&(green0_dn_i_n.size2()))+green0_dn_n_n(i,j):green0_dn_n_n(i,j);
}

/// N for the end of the submatrix step, and an empty step
void CTAUX::recompute_green_function(){
  recompute_M();
  p_vec.resize(0);
  Gamma_inv_up.resize(0);
  Gamma_inv_dn.resize(0);
  G_up.resize(spins.size()+phani_maxins, phani_kmax);
  G_dn.resize(spins.size()+phani_maxins, phani_kmax);
  G_up.clear(); G_dn.clear();
  phani_curins=0;
}
