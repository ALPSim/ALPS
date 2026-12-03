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
#include "cluster.h"
#include "ctauxsim.h"

using namespace std;
using namespace alps;

class neq0 { public: bool operator( )( int v ) { return v !=0; } };
class smaller_x {
public:
  smaller_x(int x){
    x_=x;
  }
  bool operator()(int v){
    return (v <x_);
  }
private:
  int x_;
};

void CTAUX::recompute_M(){
  if(p_vec.size()==0) return; //no spins changed
  
  
  
  int oldsize=N_up.size();
  
  
  n_added_spins=std::count_if(new_spins.begin(), new_spins.begin()+phani_curins, neq0());
  n_added_then_removed_spins=phani_curins-n_added_spins;
  n_deleted_spins=std::count_if(p_vec.begin(), p_vec.end(), smaller_x(oldsize));
  n_unchanged_spins=spins.size()-n_deleted_spins;
  n_total=n_added_spins+n_deleted_spins+n_unchanged_spins+n_added_then_removed_spins;
  //std::cout<<"n_added_spins, n_added_then_removed_spins, n_deleted_spins, n_unchanged_spins: "<<n_added_spins<<" "<<n_added_then_removed_spins<<" "<<n_deleted_spins<<" "<<n_unchanged_spins<<std::endl;
  
  std::vector<int> oldspin_new_index(oldsize, -1);
  std::vector<int> added_spin_index(n_added_spins+n_added_then_removed_spins);
  
  //put the deleted spins at the end
  int z=0;
  for(unsigned int i=0;i<p_vec.size();++i){
    if(p_vec[i]<oldsize){
      oldspin_new_index[p_vec[i]]=z+n_unchanged_spins+n_added_spins;
      z++;
    }
  }
  if(z!=n_deleted_spins) throw std::logic_error("inconsistency with deleted spins.");
  
  //put the spins that are not deleted in the beginning
  z=0;
  for(int i=0;i<oldsize;++i){
    if(oldspin_new_index[i]==-1){
      oldspin_new_index[i]=z++;
    }
  }
  if(z!=n_unchanged_spins) throw std::logic_error("inconsistency with invariant spins.");
  
  //put the added spins in between
  int j=0,k=0;
  for(int i=0;i<n_added_spins+n_added_then_removed_spins;++i){
    if(new_spins[i]!=0)
      added_spin_index[i]=n_unchanged_spins+j++;
    else{
      added_spin_index[i]=n_unchanged_spins+n_added_spins+n_deleted_spins+k++;
    }
  }
  if(j!=n_added_spins) throw std::logic_error("inconsistency with added spins.");
  if(k!=n_added_then_removed_spins) throw std::logic_error("inconsistency with added then removed spins.");
  
  
  //construct the reverse lookup
  std::vector<int> invariant_spins_old_index(n_unchanged_spins);
  std::vector<int> added_spins_old_index(n_added_spins);
  std::vector<int> deleted_spins_old_index(n_deleted_spins);
  std::vector<int> added_then_removed_spins_old_index(n_added_then_removed_spins);
  
  for(int i=0;i<oldsize;++i){
    if(oldspin_new_index[i]<n_unchanged_spins){
      invariant_spins_old_index[oldspin_new_index[i]]=i;
    }else{
      deleted_spins_old_index[oldspin_new_index[i]-n_added_spins-n_unchanged_spins]=i;
    }
  }
  for(int i=0;i<n_added_spins+n_added_then_removed_spins;++i){
    if(added_spin_index[i]<n_unchanged_spins+n_added_spins){
      added_spins_old_index[added_spin_index[i]-n_unchanged_spins]=i;
    }else{
      added_then_removed_spins_old_index[added_spin_index[i]-n_added_spins-n_unchanged_spins-n_deleted_spins]=i;
    }
  }
  
  std::vector<int> index_added_deleted;
  construct_index_added_deleted(index_added_deleted, n_unchanged_spins, n_added_spins, n_deleted_spins, oldsize, p_vec, oldspin_new_index, added_spin_index);
  
  // reorder the vector D^{-1}
  static float_t_vector dinv_reordered_up    (n_total);
  static float_t_vector dinv_reordered_dn    (n_total);
  reorder_dinv(dinv_reordered_up, dinv_up,  n_total,  n_unchanged_spins, oldsize, p_vec, added_spin_index, oldspin_new_index);
  reorder_dinv(dinv_reordered_dn, dinv_dn,  n_total,  n_unchanged_spins, oldsize, p_vec, added_spin_index, oldspin_new_index);
  //now reshuffle the matrices. start with Gamma:
  
  //              / added added  | added deleted   \
  // Gamma_inv = |-------------- + ----------------|
  //              \ deleted added| deleted deleted /
  //blas::rsvector dinv_added(n_added_spins);
  static blas::general_matrix<double> Gamma_inv_shuffled_up(n_added_spins+n_deleted_spins);
  static blas::general_matrix<double> Gamma_inv_shuffled_dn(n_added_spins+n_deleted_spins);
  construct_reshuffled_Gamma_inv(Gamma_inv_shuffled_up, Gamma_inv_up, n_added_spins,  n_deleted_spins, index_added_deleted);
  construct_reshuffled_Gamma_inv(Gamma_inv_shuffled_dn, Gamma_inv_dn, n_added_spins,  n_deleted_spins, index_added_deleted);
  
  //now reshuffle the matrices. Do matrix G:
  //              added  deleted
  //             /      |    \   invariant
  // Green     = |      |    |   added
  //             \xxxxxx|xxxx/   deleted (but unused, do not do)
  
  static blas::general_matrix<double> Green_reshuffled_up(n_unchanged_spins+n_added_spins, n_added_spins+n_deleted_spins);
  static blas::general_matrix<double> Green_reshuffled_dn(n_unchanged_spins+n_added_spins, n_added_spins+n_deleted_spins);
  construct_reshuffled_Green(Green_reshuffled_up, G_up,  n_unchanged_spins,  n_added_spins, n_deleted_spins, oldsize, invariant_spins_old_index, index_added_deleted, added_spins_old_index);
  construct_reshuffled_Green(Green_reshuffled_dn, G_dn,  n_unchanged_spins,  n_added_spins, n_deleted_spins, oldsize, invariant_spins_old_index, index_added_deleted, added_spins_old_index);
  
  //now reshuffle the matrices. Do matrix tilde N:
  //              invariant  added   deleted (unused, do not do)
  //             /         |        |xxxxxxxx\   added
  // tilde_N =   |---------+--------+--------|
  //             \         |        |xxxxxxxx/   deleted
  static blas::general_matrix<double> N_tilde_up(n_added_spins+n_deleted_spins, n_unchanged_spins+n_added_spins);
  static blas::general_matrix<double> N_tilde_dn(n_added_spins+n_deleted_spins, n_unchanged_spins+n_added_spins);
  construct_Ntilde(N_tilde_up, R_tilde_up, N_up, n_unchanged_spins, n_added_spins, n_deleted_spins, invariant_spins_old_index, added_spins_old_index, deleted_spins_old_index);
  construct_Ntilde(N_tilde_dn, R_tilde_dn, N_dn, n_unchanged_spins, n_added_spins, n_deleted_spins, invariant_spins_old_index, added_spins_old_index, deleted_spins_old_index);
  
  //compute the matrix A = G*Gamma_inv:
  //              added  deleted
  //             /      |    \   invariant
  //         A = |      |    |   added
  //             \xxxxxx|xxxx/   deleted (but unused, do not do)
  static blas::general_matrix<double> A_matrix_up(n_unchanged_spins+n_added_spins, n_added_spins+n_deleted_spins);
  static blas::general_matrix<double> A_matrix_dn(n_unchanged_spins+n_added_spins, n_added_spins+n_deleted_spins);
  compute_A_matrix(A_matrix_up, Green_reshuffled_up, Gamma_inv_shuffled_up, dinv_reordered_up,  n_unchanged_spins,  n_added_spins,  n_deleted_spins);
  compute_A_matrix(A_matrix_dn, Green_reshuffled_dn, Gamma_inv_shuffled_dn, dinv_reordered_dn,  n_unchanged_spins,  n_added_spins,  n_deleted_spins);
  
  //compute the matrix B:
  //              added  deleted
  //             /      |    \   invariant
  //         B = |      |    |   added
  //             \xxxxxx|xxxx/   deleted (but unused, do not do)
  static blas::general_matrix<double> B_matrix_up(n_unchanged_spins+n_added_spins, n_added_spins+n_deleted_spins);
  static blas::general_matrix<double> B_matrix_dn(n_unchanged_spins+n_added_spins, n_added_spins+n_deleted_spins);
  compute_B_matrix(B_matrix_up, A_matrix_up, dinv_reordered_up,  n_unchanged_spins,  n_added_spins,  n_deleted_spins);
  compute_B_matrix(B_matrix_dn, A_matrix_dn, dinv_reordered_dn,  n_unchanged_spins,  n_added_spins,  n_deleted_spins);
  
  //              invariant  added   deleted (unused, do not do)
  //             /         |        |xxxxxxxx\   invariant
  // N_final =   |         +        +xxxxxxxx|   added
  //             \xxxxxxxxx|xxxxxxxx|xxxxxxxx/   deleted (unused, not computed)
  //compute the final, shrunk N matrix:
  static blas::matrix N_final_up(n_unchanged_spins+n_added_spins, n_unchanged_spins+n_added_spins);
  static blas::matrix N_final_dn(n_unchanged_spins+n_added_spins, n_unchanged_spins+n_added_spins);
  compute_N_shrunk(N_final_up, N_up, R_tilde_up, B_matrix_up, N_tilde_up,  n_unchanged_spins,  n_added_spins,  n_deleted_spins, invariant_spins_old_index, added_spins_old_index);
  compute_N_shrunk(N_final_dn, N_dn, R_tilde_dn, B_matrix_dn, N_tilde_dn,  n_unchanged_spins,  n_added_spins,  n_deleted_spins, invariant_spins_old_index, added_spins_old_index);
  
  //this is the swap of the final N matrix.
  N_final_up.swap(N_up);
  N_final_dn.swap(N_dn);
  
  rebuild_spin_vector();
}
void CTAUX::construct_index_added_deleted(std::vector<int> &index_added_deleted, const int n_unchanged_spins, const int n_added_spins, const int n_deleted_spins, const int oldsize, const std::vector<int> &p_vec, const std::vector<int> &oldspin_new_index, const std::vector<int> &added_spin_index) const{
  index_added_deleted.resize(n_added_spins+n_deleted_spins);
  int z1=0;
  for(unsigned int i=0;i<p_vec.size();++i){
    int index_i;
    bool is_added_deleted=false;
    if(p_vec[i]<oldsize){
      index_i=oldspin_new_index[p_vec[i]]-n_unchanged_spins;
    }
    else{
      index_i=added_spin_index[p_vec[i]-oldsize]-n_unchanged_spins;
      if(added_spin_index[p_vec[i]-oldsize]>=n_unchanged_spins+n_added_spins){ /*std::cout<<"found extra index: "<<index_i<<" corresponding to: "<<i<<std::endl;*/ is_added_deleted=true;}
    }
    if(!is_added_deleted){
      index_added_deleted[index_i]=i;
    }
  }
  //std::cout<<"index added deleted: "; for(unsigned int i=0;i<index_added_deleted.size();++i) std::cout<<index_added_deleted[i]<<" "; std::cout<<std::endl;
}
void CTAUX::construct_reshuffled_Gamma_inv(blas::general_matrix<double> &Gamma_inv_shuffled, const float_t_matrix &Gamma_inv, int n_added_spins, int n_deleted_spins, const std::vector<int> &index_added_deleted) const{
  //now reshuffle the matrices. start with Gamma:
  
  //              / added added  | added deleted   \
  // Gamma_inv = |-------------- + ----------------|
  //              \ deleted added| deleted deleted /
  //blas::rsvector dinv_added(n_added_spins);
  Gamma_inv_shuffled.resize(n_added_spins+n_deleted_spins,n_added_spins+n_deleted_spins);
  for(int i=0;i<Gamma_inv_shuffled.size1();++i){
    for(int j=0;j<Gamma_inv_shuffled.size1();++j){
      Gamma_inv_shuffled(i,j)=Gamma_inv(index_added_deleted[i],index_added_deleted[j]);
    }
  }
}
void CTAUX::construct_reshuffled_Green(blas::general_matrix<double> &Green_reshuffled, const blas::general_matrix<double> &G0, int n_unchanged_spins, int n_added_spins, int n_deleted_spins, int oldsize, const std::vector<int> &invariant_spins_old_index, const std::vector<int> &index_added_deleted, const std::vector<int> &added_spins_old_index) const{
  Green_reshuffled.resize(n_unchanged_spins+n_added_spins, n_added_spins+n_deleted_spins);
  for(int i=0;i<n_unchanged_spins;++i){
    for(unsigned int j=0;j<index_added_deleted.size();++j){
      Green_reshuffled(i,j)=G0(invariant_spins_old_index[i], index_added_deleted[j]);
    }
  }
  for(int i=0;i<n_added_spins;++i){
    for(unsigned int j=0;j<index_added_deleted.size();++j){
      Green_reshuffled(i+n_unchanged_spins,j)=G0(added_spins_old_index[i]+oldsize, index_added_deleted[j]);
    }
  }
}
void CTAUX::construct_Ntilde(blas::general_matrix<double> &N_tilde, const blas::general_matrix<double> &R_tilde, const blas::matrix &N, int n_unchanged_spins, int n_added_spins, int n_deleted_spins, const std::vector<int> &invariant_spins_old_index, const std::vector<int> &added_spins_old_index, const std::vector<int> &deleted_spins_old_index) const{
  //now reshuffle the matrices. Do matrix tilde N:
  //              invariant  added   deleted(unused, do not do
  //             /         |        |xxxxxxxx\   added
  // tilde_N =   |---------+--------+--------|
  //             \         |        |xxxxxxxx/   deleted
  N_tilde.resize(n_added_spins+n_deleted_spins, n_unchanged_spins+n_added_spins);
  for(int i=0;i<n_added_spins;++i){
    for(int j=0;j<n_unchanged_spins;++j){
      N_tilde(i,j)=R_tilde(added_spins_old_index[i], invariant_spins_old_index[j]);
    }
    for(int j=0;j<n_added_spins;++j){
      N_tilde(i,j+n_unchanged_spins)=(i==j?1.:0.);
    }
  }
  for(int i=0;i<n_deleted_spins;++i){
    for(int j=0;j<n_unchanged_spins;++j){
      N_tilde(i+n_added_spins, j)=N(deleted_spins_old_index[i], invariant_spins_old_index[j]);
    }
    for(int j=0;j<n_added_spins;++j){
      N_tilde(i+n_added_spins, j+n_unchanged_spins)=0.;
    }
  }
}
void CTAUX::compute_A_matrix(blas::general_matrix<double> &A_matrix, const blas::general_matrix<double> &Green_reshuffled, const blas::general_matrix<double> &Gamma_inv_shuffled, const float_t_vector &dinv_reordered, int n_unchanged_spins, int n_added_spins, int n_deleted_spins)const{
  //compute the matrix A = G*Gamma_inv:
  //              added  deleted
  //             /      |    \   invariant
  //         A = |      |    |   added
  //             \xxxxxx|xxxx/   deleted (but unused, do not do)
  A_matrix.resize(n_unchanged_spins+n_added_spins, n_added_spins+n_deleted_spins);
  /*for(int i=0;i<n_unchanged_spins+n_added_spins;++i){
   for(int j=0;j<n_added_spins+n_deleted_spins;++j){
   A_matrix(i,j)=0.;
   for(int k=0;k<n_added_spins+n_deleted_spins;++k){
   A_matrix(i,j)+=Green_reshuffled(i,k)*Gamma_inv_shuffled(k,j);
   }
   }
   }*/
  if((n_unchanged_spins+n_added_spins>0) && (n_added_spins+n_deleted_spins >0)){
    Green_reshuffled.matrix_right_multiply(Gamma_inv_shuffled, A_matrix);
  }
  //A <- Dinv*A = Dinv G Gamma_inv
  for(int i=0;i<n_added_spins;++i){
    for(int j=0;j<n_added_spins+n_deleted_spins;++j){
      A_matrix(i+n_unchanged_spins,j)*=dinv_reordered(i+n_unchanged_spins);
    }
  }
}
void CTAUX::compute_B_matrix(blas::general_matrix<double> &B_matrix, const blas::general_matrix<double> &A_matrix, const float_t_vector &dinv_reordered, int n_unchanged_spins, int n_added_spins, int n_deleted_spins) const{
  //compute the matrix B:
  //              added  deleted
  //             /      |    \   invariant
  //         B = |      |    |   added
  //             \xxxxxx|xxxx/   deleted (but unused, do not do)
  B_matrix.resize(n_unchanged_spins+n_added_spins, n_added_spins+n_deleted_spins);
  for(int i=0;i<n_unchanged_spins+n_added_spins;++i){
    for(int j=0;j<n_added_spins+n_deleted_spins;++j){
      B_matrix(i,j)=-A_matrix(i,j);
    }
  }
  for(int i=0;i<n_added_spins;++i){
    B_matrix(i+n_unchanged_spins,i)+=dinv_reordered(i+n_unchanged_spins)-1;
  }
}
void CTAUX::compute_N_shrunk(blas::matrix &N_final, const blas::matrix &N, const blas::general_matrix<double> &R_tilde, const blas::general_matrix<double> &B_matrix, const blas::general_matrix<double> &N_tilde, int n_unchanged_spins, int n_added_spins, int n_deleted_spins, const std::vector<int> &invariant_spins_old_index, const std::vector<int> &added_spins_old_index) const{
  
  //              invariant  added   deleted(unused, do not do
  //             /         |        |xxxxxxxx\   invariant
  // N_final =   |         +        +xxxxxxxx|   added
  //             \xxxxxxxxx|xxxxxxxx|xxxxxxxx/   deleted (unused, not computed)
  //compute the final, shrunk N matrix:
  N_final.resize(n_unchanged_spins+n_added_spins, n_unchanged_spins+n_added_spins);
  //reshuffle N matrix
  for(int i=0;i<n_unchanged_spins;++i){
    for(int j=0;j<n_unchanged_spins;++j){
      N_final(i,j)=N(invariant_spins_old_index[i], invariant_spins_old_index[j]);
    }for(int j=0;j<n_added_spins;++j){
      N_final(i,j+n_unchanged_spins)=0.;
    }
  }for(int i=0;i<n_added_spins;++i){
    for(int j=0;j<n_unchanged_spins;++j){
      N_final(i+n_unchanged_spins, j)=R_tilde(added_spins_old_index[i],invariant_spins_old_index[j]);
    }for(int j=0;j<n_added_spins;++j){
      N_final(i+n_unchanged_spins, j+n_unchanged_spins)=(i==j?1.:0.);
    }
  }
  
  /*for(int i=0;i<n_unchanged_spins+n_added_spins;++i){
   for(int j=0;j<n_unchanged_spins+n_added_spins;++j){
   for(int k=0;k<n_added_spins+n_deleted_spins;++k){
   N_final(i,j)+=B_matrix(i,k)*N_tilde(k,j);
   }
   }
   }*/
  char notrans='N';
  double one_double=1.;
  if((N_tilde.size2()>0) && (B_matrix.size2()>0)){
    blas::dgemm_(&notrans, &notrans, &(N_tilde.size2()), &(B_matrix.size1()), &(B_matrix.size2()), &one_double, &(N_tilde(0,0)), &(N_tilde.size2()), &(B_matrix(0,0)),
                 &(B_matrix.size2()), &one_double, &(N_final(0,0)), &(N_final.memory_size()));
  }
}
void CTAUX::reorder_dinv(float_t_vector &dinv_reordered, const float_t_vector &dinv, int n_total, int n_unchanged_spins, int oldsize, const std::vector<int> &p_vec, const std::vector<int> &added_spin_index, const std::vector<int> &oldspin_new_index) const{
  // reorder the vector D^{-1}
  dinv_reordered    .resize(n_total);
  for(int i=0;i<n_total;++i) dinv_reordered(i)=-1;
  for(int i=0;i<n_unchanged_spins;++i) dinv_reordered(i)=1.;
  for(unsigned int i=0;i<p_vec.size();++i){
    if(p_vec[i]>=oldsize){
      int spinindex=p_vec[i]-oldsize;
      dinv_reordered(added_spin_index[spinindex])=dinv(i);
    }else{
      int spinindex=p_vec[i];
      dinv_reordered(oldspin_new_index[spinindex])=dinv(i);
    }
  }
}
void CTAUX::construct_M_deleted(const blas::general_matrix<double> &M, blas::general_matrix<double> & M_inv_inv,blas::general_matrix<double> & M_inv_del,blas::general_matrix<double> & M_del_inv,blas::general_matrix<double> & M_del_del, int n_unchanged_spins, int n_deleted_spins, const std::vector<int> &invariant_spins_old_index, const std::vector<int> &deleted_spins_old_index) const{
  for(int i=0;i<n_unchanged_spins;++i){
    for(int j=0;j<n_unchanged_spins;++j){
      M_inv_inv(i,j)=M(invariant_spins_old_index[i], invariant_spins_old_index[j]);
    }
    for(int j=0;j<n_deleted_spins;++j){
      M_inv_del(i,j)=M(invariant_spins_old_index[i], deleted_spins_old_index[j]);
    }
  }
  for(int i=0;i<n_deleted_spins;++i){
    for(int j=0;j<n_unchanged_spins;++j){
      M_del_inv(i,j)=M(deleted_spins_old_index[i], invariant_spins_old_index[j]);
    }
    for(int j=0;j<n_deleted_spins;++j){
      M_del_del(i,j)=M(deleted_spins_old_index[i], deleted_spins_old_index[j]);
    }
  }
}
void CTAUX::construct_M_added(const blas::matrix &N, blas::general_matrix<double> &M_inv_add, blas::general_matrix<double> &M_add_inv, blas::general_matrix<double> &M_add_add, int n_unchanged_spins, int n_added_spins, const std::vector<int> &invariant_spins_old_index, const std::vector<int> &added_spins_old_index, int sgn) const{
  for(int i=0;i<n_unchanged_spins;++i){
    for(int j=0;j<n_added_spins;++j){
      M_inv_add(i,j)=N(i,j+n_unchanged_spins)*(std::exp(-gamma*spins[invariant_spins_old_index[i]]*sgn)-1.); //the usual way of computing M
    }
  }
  for(int i=0;i<n_added_spins;++i){
    for(int j=0;j<n_unchanged_spins;++j){
      M_add_inv(i,j)=N(i+n_unchanged_spins,j)*(std::exp(-gamma*new_spins[added_spins_old_index[i]]*sgn)-1.);
    }
    for(int j=0;j<n_added_spins;++j){
      M_add_add(i,j)=N(i+n_unchanged_spins,j+n_unchanged_spins)*(std::exp(-gamma*new_spins[added_spins_old_index[i]]*sgn)-1.);
    }
  }
}
void CTAUX::construct_M_changed(blas::general_matrix<double> &M_inv_inv, blas::general_matrix<double> &B_matrix, const blas::general_matrix<double> &N_tilde, int n_unchanged_spins, int n_added_spins, int n_deleted_spins, const std::vector<int> &invariant_spins_old_index, int sgn) const{
  for(int i=0;i<n_unchanged_spins;++i){
    for(int j=0;j<n_added_spins+n_deleted_spins;++j){
      B_matrix(i,j)*=std::exp(-gamma*spins[invariant_spins_old_index[i]]*sgn)-1;
    }
  }
  for(int i=0;i<n_unchanged_spins;++i){
    for(int j=0;j<n_unchanged_spins;++j){
      for(int k=0;k<n_added_spins+n_deleted_spins;++k){
        M_inv_inv(i,j)+=B_matrix(i,k)*N_tilde(k,j);
      }
    }
  }
}
void CTAUX::rebuild_spin_vector(){
  for(int i=0;i<phani_curins;++i){
    spins.push_back(new_spins[i]);
    sites.push_back(new_sites[i]);
    times.push_back(new_times[i]);
  }
  static std::vector<int> shrunk_sites(order), shrunk_spins(order);
  static std::vector<double> shrunk_times(order);
  
  shrunk_sites.resize(order), shrunk_spins.resize(order), shrunk_times.resize(order);
  
  int nzero=0; for(std::size_t i=0;i<spins.size();++i) if (spins[i]==0) nzero++;
  if(order != spins.size()-nzero){
    std::cout<<"order is: "<<order<<" spins size: "<<spins.size()<<" nzero: "<<nzero<<std::endl;
    throw(std::logic_error("inconsistency: order and spins size do not match!"));
  }
  
  //std::cout<<"old size is: "<<N_up.size()<<" new order is: "<<order<<std::endl;
  for(std::size_t k=0,p=0;k<spins.size();++k){
    if(spins[k]==0) continue;
    shrunk_spins[p]=spins[k];
    shrunk_times[p]=times[k];
    shrunk_sites[p]=sites[k];
    p++;
  }
  //N_up.swap(N_up_new); N_dn.swap(N_dn_new);
  sites.swap(shrunk_sites);
  times.swap(shrunk_times);
  spins.swap(shrunk_spins);
  old_spins.resize(spins.size());
  std::copy(spins.begin(), spins.end(), old_spins.begin());
  
  //std::cout<<"N up has size: "<<N_up.size()<<" and memory size: "<<N_up.memory_size()<<std::endl;
  //if(order != (unsigned int)N_up.size()) throw(std::logic_error("inconsistency: N_up.size() is not order after shrink."));
}
void CTAUX::rescale_times_sites_spins(const std::vector<int> &invariant_spins_old_index, const std::vector<int> &added_spins_old_index, const std::vector<int> &deleted_spins_old_index){
  times_invariant.clear();
  times_added.clear();
  times_removed.clear();
  sites_invariant.clear();
  sites_added.clear();
  sites_removed.clear();
  spins_invariant.clear();
  spins_added.clear();
  
  //find invariant, added, and deleted spins and sites and times.
  for(std::size_t i=0;i<invariant_spins_old_index.size();++i){
    times_invariant.push_back(times[invariant_spins_old_index[i]]);
    sites_invariant.push_back(sites[invariant_spins_old_index[i]]);
    spins_invariant.push_back(spins[invariant_spins_old_index[i]]);
  }for(std::size_t i=0;i<deleted_spins_old_index.size();++i){
    times_removed.push_back(times[deleted_spins_old_index[i]]);
    sites_removed.push_back(sites[deleted_spins_old_index[i]]);
  }for(std::size_t i=0;i<added_spins_old_index.size();++i){
    times_added.push_back(new_times[added_spins_old_index[i]]);
    spins_added.push_back(new_spins[added_spins_old_index[i]]);
    sites_added.push_back(new_sites[added_spins_old_index[i]]);
  }
  if(times_added.size()!=(std::size_t)n_added_spins) throw std::logic_error("added has wrong size!");
  if(times_invariant.size()!=(std::size_t)n_unchanged_spins) throw std::logic_error("invariant has wrong size!");
  if(times_removed.size()!=(std::size_t)n_deleted_spins) throw std::logic_error("removed has wrong size!");
}
