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
#include <memory>
#include "cluster.h"
#include "ctauxsim.h"

using namespace std;
using namespace alps;

double CTAUX::green0_spline(const double delta_t, const int s1, const int s2, const int flavor) const{
  if(delta_t*delta_t < almost_zero){
    return green0(alps::gf::itime_index(0),alps::gf::real_space_index(s1),alps::gf::real_space_index(s2),alps::gf::index(flavor));
  } else if(delta_t>0){
    double n= (delta_t*n_tau*temperature);
    int n_lower=(int)n;
    const double &g1=green0(alps::gf::itime_index(n_lower),alps::gf::real_space_index(s1),alps::gf::real_space_index(s2),alps::gf::index(flavor));
    const double &g2=green0(alps::gf::itime_index(n_lower+1),alps::gf::real_space_index(s1),alps::gf::real_space_index(s2),alps::gf::index(flavor));
    return g1+(g2-g1)*(n-n_lower);
  } else{
    double n= ((beta+delta_t)*n_tau*temperature);
    int n_lower=(int)n;
    const double &g1=green0(alps::gf::itime_index(n_lower),alps::gf::real_space_index(s1),alps::gf::real_space_index(s2),alps::gf::index(flavor));
    const double &g2=green0(alps::gf::itime_index(n_lower+1),alps::gf::real_space_index(s1),alps::gf::real_space_index(s2),alps::gf::index(flavor));
    return -g1+(g1-g2)*(n-n_lower);
  }
}

void CTAUX::update_single_spin(){
  if(random()<0.5){
    update_single_spin_up();
  }else{
    update_single_spin_down();
  }
}
void CTAUX::update_single_spin_down(){
  int N=spins.size();
  if(order!=0){ //try to move down.
    int site;
    int spin;
    bool newspin=false;
    do{
      //site=(int)(random()*(spins.size())); //pick a random aux spin
      site=(int)(random()*(spins.size()+phani_curins)); //pick a random aux spin
      newspin=(site>=(int)spins.size()?true:false);
      spin=(newspin?new_spins[site-spins.size()]:spins[site]);
      //std::cout<<"down: try: site: "<<site<<" out of: "<<(spins.size()+phani_curins)<<" newspin: "<<newspin<<" spin: "<<spin<<std::endl;
    }while(spin==0); //pick a site where we have a spin to remove, make sure it is not zero.
    //std::cout<<"order: "<<order<<"spins size: "<<spins.size()<<"removing: "<<spin<<" site: "<<site<<std::endl;
    //std::cout<<"removing spin no: "<<site<<" with value: "<<spin<<" is new: "<<newspin<<" true: "<<true<<std::endl;
    double det_rat=1./(newspin?compute_determinant_ratio_down_newsite(site):compute_determinant_ratio_down(site));
    double acceptance_rate=(order/K)*det_rat;
    //std::cout<<"remove: det rat: "<<det_rat<<" acc rat: "<<acceptance_rate<<std::endl;
    if(std::abs(acceptance_rate)>random()){
      //std::cout<<"accepting remove"<<std::endl;
      if(acceptance_rate<0){
        sign*=-1.;
      }
      if(!newspin)
        accept_move_down(site);
      else
        accept_move_down_new(site);
    }else{
      ; //do nothing
    }
  }
}
void CTAUX::update_single_spin_up(){
  int N=spins.size();
  //then try to move up
  double ratio=1./compute_determinant_ratio_up();
  double acceptance_rate=K/(order+1)*ratio;
  //std::cout<<"order is: "<<order<<" acceptance rate for moving up for K: "<<K<<" order+1 "<<order+1<<" ratio "<<ratio<<" total "<<acceptance_rate<<std::endl;
  if(std::abs(acceptance_rate)>random()){
    //if(order==2) std::cout<<"this is in accepting move up from 2 to 3"<<std::endl;
    if(acceptance_rate<0){
      sign *=-1.;
    }
    accept_move_up();
  }else{
    new_spins[phani_curins-1]=0;
  }
}

double CTAUX::compute_determinant_ratio_up(){
  //the actual update according to Phani's paper
  int sub_k=p_vec.size();
  int thisindex=phani_curins++;
  gamma_k_up = std::exp(-gamma*new_spins[thisindex])-1.;
  gamma_k_dn = std::exp( gamma*new_spins[thisindex])-1.;
  //std::cout<<"compute det rat up: spin number: "<<thisindex<<" (total: "<<thisindex+spins.size()<<")"<<std::endl;
  for(int l=0;l<sub_k;++l){
    if(p_vec[l]<(int)spins.size()){
      //s_up(l)=compute_green_up_old_new(p_vec[l],thisindex);
      //s_dn(l)=compute_green_dn_old_new(p_vec[l],thisindex);
      s_up(l)=G_up_old_new(p_vec[l], thisindex);
      s_dn(l)=G_dn_old_new(p_vec[l], thisindex);
      //if(s_up(l)-G_up_old_new(p_vec[l],thisindex)>1.e-10) throw(std::runtime_error("oops, wrong G!"));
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
  
  double i_up=0, i_dn=0;
  if(sub_k>0){
    /*if(Gamma_inv_up.size()!=sub_k){
      std::cout<<"sub_k is: "<<sub_k<<" Gamma_inv_up.size(): "<<Gamma_inv_up.size()<<std::endl;
      throw std::logic_error("not understood: size of gamma");
    }*/
    blas::vector v_up(sub_k), v_dn(sub_k);//TODO: make this static
    Gamma_inv_up.right_multiply(s_up, v_up);
    Gamma_inv_dn.right_multiply(s_dn, v_dn);
    for(int i=0;i<sub_k;++i){
      i_up+=w_up(i)*v_up(i);
      i_dn+=w_dn(i)*v_dn(i);
    }
  }
  
  beta_up=d_up-i_up;
  beta_dn=d_dn-i_dn;
  
  //this is R_k_up * R_k_dn
  //std::cout<<"trigsolve x: "<<x_up<<" y: "<<y_up<<std::endl;
  //std::cout<<"beta up: "<<beta_up<<" beta dn: "<<beta_dn<<std::endl;
  //std::cout<<"rate is: "<<1./(beta_up*gamma_k_up*beta_dn*gamma_k_dn)<<std::endl;
  //std::cout<<" in acc rate up: "<<beta_up*gamma_k_up<<" "<<beta_dn*gamma_k_dn<<std::endl;
  return 1./(beta_up*gamma_k_up*beta_dn*gamma_k_dn);
}
double CTAUX::compute_determinant_ratio_down(int site){
  if(site<(int)spins.size()){
    if(spins[site]==0) throw(std::logic_error("trying to remove spin at site where entry is already zero!"));
  }else {
    throw(std::logic_error("wait until recompute before removing a newly inserted spin!"));
  }
  int sub_k=(int)p_vec.size();
  gamma_k_up = std::exp( gamma*spins[site])-1.; //the removal gamma has the - at another place than the insertion gamma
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
      w_up(l)=new_spins[p_vec[l]-spins.size()]==0?0.:G_up_old_new(site, p_vec[l]-spins.size());//compute_green_up_old_new(site,p_vec[l]-spins.size());
      w_dn(l)=new_spins[p_vec[l]-spins.size()]==0?0.:G_dn_old_new(site, p_vec[l]-spins.size());//compute_green_dn_old_new(site,p_vec[l]-spins.size());
    }
  }
  double g_up_site_site, g_dn_site_site;
  g_up_site_site=compute_green_up_old_old(site, site);
  g_dn_site_site=compute_green_dn_old_old(site, site);
  
  double d_up=g_up_site_site-(1+gamma_k_up)/gamma_k_up;
  double d_dn=g_dn_site_site-(1+gamma_k_dn)/gamma_k_dn;

  double i_up=0, i_dn=0;
  if(sub_k>0){
    /*if(Gamma_inv_up.size()!=sub_k){
      std::cout<<"sub_k is: "<<sub_k<<" Gamma_inv_up.size(): "<<Gamma_inv_up.size()<<std::endl;
      throw std::logic_error("not understood: size of gamma");
    }*/
    blas::vector v_up(sub_k), v_dn(sub_k); //TODO: make this static
    Gamma_inv_up.right_multiply(s_up,v_up);
    Gamma_inv_dn.right_multiply(s_dn,v_dn);
    //std::cout<<"s is: "<<s_up<<" "<<s_dn<<std::endl;
    //std::cout<<"s is: "<<s_up<<" "<<s_dn<<std::endl;
    for(int i=0;i<sub_k;++i){
      i_up+=w_up(i)*v_up(i);
      i_dn+=w_dn(i)*v_dn(i);
    }
  }
  //std::cout<<"four parts are: "<<d_up<<" "<<i_up<<" "<<d_dn<<" "<<i_dn<<std::endl;

  beta_up=d_up-i_up;
  beta_dn=d_dn-i_dn;
  //this is R_k_up * R_k_dn
  return 1./(beta_up*gamma_k_up*beta_dn*gamma_k_dn);
}
void CTAUX::accept_move_up(){
  //accept move
  int sub_k=p_vec.size();
  int index=(phani_curins-1)+spins.size();
  p_vec.push_back(index);
  //std::cout<<"before L up: "<<L_up<<" U up: "<<U_up<<std::endl;
 
  /*if(sub_k != Gamma_inv_up.size()){
    std::cout<<"sub_k is: "<<sub_k<<std::endl;
    std::cout<<"Gamma size is: "<<Gamma_inv_up.size()<<std::endl;
    throw std::logic_error("check matrix size of Gamma_inv");
  }*/
  blas::vector Gammainv_s_up(Gamma_inv_up.size()); Gammainv_s_up.resize(Gamma_inv_up.size()); //TODO: make all of these static
  blas::vector Gammainv_s_dn(Gamma_inv_up.size()); Gammainv_s_dn.resize(Gamma_inv_up.size());
  blas::vector w_Gammainv_up(Gamma_inv_up.size()); w_Gammainv_up.resize(Gamma_inv_up.size());
  blas::vector w_Gammainv_dn(Gamma_inv_up.size()); w_Gammainv_dn.resize(Gamma_inv_up.size());

  if(sub_k > 0){
    //std::cout<<clgreen<<" in non-trivial part up "<<std::endl;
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
  
  ///recompute the G-matrix:
  for(int l=0;l<(int) spins.size();++l){
    G_up(l, sub_k)=G_up_old_new(l, p_vec[sub_k]-spins.size());
    G_dn(l, sub_k)=G_dn_old_new(l, p_vec[sub_k]-spins.size());
  }

  for(int l=0;l<(int)new_spins.size();++l){
    //compute contributions of all the changed Gs
    G_up(spins.size()+l, sub_k)=compute_green_up_new_new(l, index-spins.size());
    G_dn(spins.size()+l, sub_k)=compute_green_dn_new_new(l, index-spins.size());
  }
  /*std::cout<<cblue<<"done accept move up "<<cblack<<std::endl;
  std::cout<<Gamma_inv_up<<" "<<Gamma_inv_dn<<std::endl;*/
}
void CTAUX::accept_move_down(int site){
  
  int sub_k=p_vec.size();
  p_vec.push_back(site);
  blas::vector Gammainv_s_up(sub_k);
  blas::vector Gammainv_s_dn(sub_k);
  blas::vector w_Gammainv_up(sub_k);
  blas::vector w_Gammainv_dn(sub_k);
  
  if(sub_k>0){
   // std::cout<<clgreen<<" in non-trivial part down "<<std::endl;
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
  
  ///recompute the G-matrix:
  for(std::size_t l=0;l<spins.size();++l){
    //the contribution to the columns from the old spins
    G_up(l, sub_k)=compute_green_up_old_old(l, site);
    G_dn(l, sub_k)=compute_green_dn_old_old(l, site);
  }
  for(std::size_t l=0;l<new_spins.size();++l){
    //the contribution to the rows
    G_up(spins.size()+l, sub_k)=compute_green_up_new_old(l, site);
    G_dn(spins.size()+l, sub_k)=compute_green_dn_new_old(l, site);
  }
  
  spins[site]=0;
  //std::cout<<clblue<<"done accept move down."<<cblack<<std::endl;
  //std::cout<<Gamma_inv_up<<" "<<Gamma_inv_dn<<std::endl;
}

double CTAUX::compute_green_up_new_new(int i, int j){
  /*double g=0;
   for(int k=0;k<spins.size();++k){
   g+=R_tilde_up(i,k)*green0_up_i_n(k,j);
   }
   g+=green0_up_n_n(i,j);
   return g;*/
  int one_int=1;
  int size=spins.size();
  return size>0?blas::ddot_(&size,&(R_tilde_up(i,0)),&one_int,&(green0_up_i_n(0,j)),&(green0_up_i_n.size2()))+green0_up_n_n(i,j):green0_up_n_n(i,j);
  
}
double CTAUX::compute_green_dn_new_new(int i, int j){
  /*double g=0;
   for(int k=0;k<spins.size();++k){
   g+=R_tilde_dn(i,k)*green0_dn_i_n(k,j);
   }
   g+=green0_dn_n_n(i,j);
   return g;*/
  int one_int=1;
  int size=spins.size();
  return size>0?blas::ddot_(&size,&(R_tilde_dn(i,0)),&one_int,&(green0_dn_i_n(0,j)),&(green0_dn_i_n.size2()))+green0_dn_n_n(i,j):green0_dn_n_n(i,j);
}
namespace {
// D = A diag(v) C for column-major A (m x k, leading dimension lda), C (k x n, ldc)
// and D (m x n, ldd): scales the columns of A by v, then multiplies with dgemm.
void gemm_scaled_columns(int m, int n, int k, const double *a, int lda, const double *v,
                         const double *c, int ldc, double *d, int ldd){
  std::unique_ptr<double[]> av(new double[static_cast<std::size_t>(m)*k]); // not zero-filled: every entry is written below
  for(int j=0;j<k;++j)
    for(int i=0;i<m;++i)
      av[i+static_cast<std::size_t>(j)*m]=v[j]*a[i+static_cast<std::size_t>(j)*lda];
  const char notrans='N';
  const double one=1., zero=0.;
  blas::dgemm_(&notrans, &notrans, &m, &n, &k, &one, av.get(), &m, c, &ldc, &zero, d, &ldd);
}
}

void CTAUX::compute_r_tilde(){
/*Jakub says:
C. Further thing is in compute_r_tilde(), where the multiplication
>> R_tilde := N . expV . g0_n_i
is done in way which is fine for cache usage (first expV . g0_n_i), but which is not optimal if order>kmax, which shall be the usual case. The other order saves in this step quite a lot [for order=3000 it makes roughly 1h on 10000 sweeps].

-> to be changed once we have time.
*/
  if(spins.size()==0) return;
  R_tilde_up.resize(phani_maxins, spins.size());
  R_tilde_dn.resize(phani_maxins, spins.size());
  
  static blas::rsvector egmm1 (spins.size()); egmm1.resize(spins.size());
  static blas::rsvector emgmm1(spins.size()); emgmm1.resize(spins.size());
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

void CTAUX::compute_new_green0(){
  //generate new times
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
  //compute G0 for the new times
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
  //this is an O(N^2k) operation, one of the most expensive ones...
  //std::cout<<"recomputing G up old new"<<std::endl;
  //std::cout<<"sizes: "<<N_up.size1()<<" "<<N_up.size2()<<" "<<green0_up_i_n.size1()<<" "<<green0_up_i_n.size2()<<" "<<G_up_old_new.size1()<<" "<<G_up_old_new.size2()<<std::endl;
  //G_up_old_new.clear(); G_dn_old_new.clear();
  if(spins.size()>0){
    N_up.matrix_right_multiply(green0_up_i_n, G_up_old_new);
    N_dn.matrix_right_multiply(green0_dn_i_n, G_dn_old_new);
  }
}
void bennett(blas::matrix &L, blas::matrix &U, blas::vector &x, blas::vector &y, int size);
double CTAUX::compute_determinant_ratio_down_newsite(int site){
  //std::cout<<"computing down new: spins size: "<<spins.size()<<" newspins size: "<<new_spins.size()<<" currently inserted: "<<phani_curins<<std::endl;
  int new_site=site-spins.size();
  //std::cout<<"newsite: "<<new_site<<std::endl;
  if((unsigned int)site<new_spins.size()){
    if(new_spins[new_site]==0) throw(std::logic_error("trying to remove spin at site where entry is already zero!"));
  }else if(new_site<0){
    throw(std::logic_error("internal error with site index: <0 in new remove"));
  }

  ///std::cout<<"old gammainv: "<<Gamma_inv_up<<" "<<Gamma_inv_dn<<std::endl;

  int sub_k=p_vec.size();
  int i=0;
  gamma_k_up = std::exp(-gamma*new_spins[new_site])-1.;
  gamma_k_dn = std::exp( gamma*new_spins[new_site])-1.;
    
  //oldindex is the index in the Gamma matrix at which the spin that is flipped
  //back to zero is stored.
  int oldindex=-1;
  for(int i=0;i<sub_k;++i){
    if(p_vec[i]==site){
      oldindex=i;
    }
  }
  if(oldindex==-1) throw std::logic_error("dude, you're trying to remove a spin that wasn't inserted before!");
  double Stilde_up=Gamma_inv_up(oldindex,oldindex);
  double Stilde_dn=Gamma_inv_dn(oldindex,oldindex);

  double ratio=Stilde_up*Stilde_dn;
  
  return 1./(ratio/(gamma_k_up*gamma_k_dn));
  
}
void CTAUX::accept_move_down_new(int site){
  //std::cout<<clmagenta<<"accepting move down new : site: "<<site<<" order: "<<order<<" maxsite: "<<spins.size()+new_spins.size()-1<<cblack<<std::endl;
  int oldindex=-1;
  int sub_k=p_vec.size();
  for(int i=0;i<sub_k;++i){
    if(p_vec[i]==site){
      oldindex=i;
    }
  }
  if(oldindex==-1) throw std::logic_error("dude, you're trying to remove a spin that wasn't inserted before!");

  dinv_up(oldindex)=1.;
  dinv_dn(oldindex)=1.;
  //std::cout<<"site is: "<<site<<" spins size: "<<spins.size()<<" new site: "<<site-spins.size()<<std::endl;
  double gamma_k_up_old = std::exp(-gamma*new_spins[site-spins.size()])-1.;
  double gamma_k_dn_old = std::exp( gamma*new_spins[site-spins.size()])-1.;
  new_spins[site-spins.size()]=0;
  order--;
  blas::vector Qtilde_up(sub_k);
  blas::vector Qtilde_dn(sub_k);
  blas::vector Rtilde_up(sub_k);
  blas::vector Rtilde_dn(sub_k);

  for(int i=0;i<sub_k;++i){
    Qtilde_up(i)=Gamma_inv_up(oldindex,i);
    Qtilde_dn(i)=Gamma_inv_dn(oldindex,i);
    Rtilde_up(i)=Gamma_inv_up(i,oldindex);
    Rtilde_dn(i)=Gamma_inv_dn(i,oldindex);
  }
  double Stilde_up=Gamma_inv_up(oldindex,oldindex);
  double Stilde_dn=Gamma_inv_dn(oldindex,oldindex);

  //std::cout<<clmagenta<<"starting nontrivial remove."<<std::endl;
  //std::cout<<"old gamma inv: "<<Gamma_inv_up<<" "<<Gamma_inv_dn<<std::endl;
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
  
  //std::cout<<"new gamma inv up: "<<Gamma_inv_up<<std::endl;
  //std::cout<<"new gamma inv dn: "<<Gamma_inv_dn<<std::endl;
  //std::cout<<"spin removed was: "<<oldindex<<std::endl;
  //std::cout<<clmagenta<<"done accept move down new."<<cblack<<std::endl;


}
//compute LU -> LU + x'y -> L'U'
void bennett(blas::matrix &L, blas::matrix &U, blas::vector &x, blas::vector &y, int size){
  for(int i=0;i<size;++i){
    for(int j=0;j<i;++j){
      x(i)-= L(i,j)*x(j);
      L(i,j)+= x(i)*y(j);
    }
    U(i,i) += x(i)*y(i);
    y(i) = y(i)/U(i,i);
    for(int j=i+1;j<size;++j){
      U(i,j)+=x(i)*y(j);
      y(j)-=y(i)*U(i,j);
    }
  }
}
