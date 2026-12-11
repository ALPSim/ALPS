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

/// @file ctauxrecompute.cpp
/// @brief N after a submatrix step of insertions and removals (Gull et al., PRB 83, 075122 (2011))

#include <algorithm>
#include <iostream>
#include <stdexcept>

#include "ctauxsim.h"

/// After a submatrix step, the spins are ordered as
///   invariant (old spins kept) | added | deleted (old spins removed) | added, then removed
/// and N for the invariant and added spins is computed from the matrices of the step.
void CTAUX::recompute_M(){
  if(p_vec.size()==0) return; // no spins changed

  const int oldsize=N_up.size();
  const int n_added_spins=std::count_if(new_spins.begin(), new_spins.begin()+phani_curins, [](int s){ return s!=0; });
  const int n_added_then_removed_spins=phani_curins-n_added_spins;
  const int n_deleted_spins=std::count_if(p_vec.begin(), p_vec.end(), [oldsize](int p){ return p<oldsize; });
  const int n_unchanged_spins=spins.size()-n_deleted_spins;
  const int n_total=n_added_spins+n_deleted_spins+n_unchanged_spins+n_added_then_removed_spins;

  // the new position of each old spin and of each spin proposed in this step
  std::vector<int> oldspin_new_index(oldsize, -1);
  std::vector<int> added_spin_index(n_added_spins+n_added_then_removed_spins);

  int z=0;
  for(unsigned int i=0;i<p_vec.size();++i){
    if(p_vec[i]<oldsize){
      oldspin_new_index[p_vec[i]]=z+n_unchanged_spins+n_added_spins;
      z++;
    }
  }
  if(z!=n_deleted_spins) throw std::logic_error("inconsistency with deleted spins.");

  z=0;
  for(int i=0;i<oldsize;++i){
    if(oldspin_new_index[i]==-1){
      oldspin_new_index[i]=z++;
    }
  }
  if(z!=n_unchanged_spins) throw std::logic_error("inconsistency with invariant spins.");

  int j=0,k=0;
  for(int i=0;i<n_added_spins+n_added_then_removed_spins;++i){
    if(new_spins[i]!=0)
      added_spin_index[i]=n_unchanged_spins+j++;
    else
      added_spin_index[i]=n_unchanged_spins+n_added_spins+n_deleted_spins+k++;
  }
  if(j!=n_added_spins) throw std::logic_error("inconsistency with added spins.");
  if(k!=n_added_then_removed_spins) throw std::logic_error("inconsistency with added then removed spins.");

  // the reverse lookup: the old index of each spin of a group
  std::vector<int> invariant_spins_old_index(n_unchanged_spins);
  std::vector<int> added_spins_old_index(n_added_spins);
  std::vector<int> deleted_spins_old_index(n_deleted_spins);
  for(int i=0;i<oldsize;++i){
    if(oldspin_new_index[i]<n_unchanged_spins)
      invariant_spins_old_index[oldspin_new_index[i]]=i;
    else
      deleted_spins_old_index[oldspin_new_index[i]-n_added_spins-n_unchanged_spins]=i;
  }
  for(int i=0;i<n_added_spins+n_added_then_removed_spins;++i){
    if(added_spin_index[i]<n_unchanged_spins+n_added_spins)
      added_spins_old_index[added_spin_index[i]-n_unchanged_spins]=i;
  }

  std::vector<int> index_added_deleted;
  construct_index_added_deleted(index_added_deleted, n_unchanged_spins, n_added_spins, n_deleted_spins, oldsize, oldspin_new_index, added_spin_index);

  recompute_buffers &up=recompute_up, &dn=recompute_dn;
  reorder_dinv(up.dinv_reordered, dinv_up, n_total, n_unchanged_spins, oldsize, added_spin_index, oldspin_new_index);
  reorder_dinv(dn.dinv_reordered, dinv_dn, n_total, n_unchanged_spins, oldsize, added_spin_index, oldspin_new_index);

  construct_reshuffled_Gamma_inv(up.Gamma_inv_shuffled, Gamma_inv_up, n_added_spins, n_deleted_spins, index_added_deleted);
  construct_reshuffled_Gamma_inv(dn.Gamma_inv_shuffled, Gamma_inv_dn, n_added_spins, n_deleted_spins, index_added_deleted);

  construct_reshuffled_Green(up.Green_reshuffled, G_up, n_unchanged_spins, n_added_spins, n_deleted_spins, oldsize, invariant_spins_old_index, index_added_deleted, added_spins_old_index);
  construct_reshuffled_Green(dn.Green_reshuffled, G_dn, n_unchanged_spins, n_added_spins, n_deleted_spins, oldsize, invariant_spins_old_index, index_added_deleted, added_spins_old_index);

  construct_Ntilde(up.N_tilde, R_tilde_up, N_up, n_unchanged_spins, n_added_spins, n_deleted_spins, invariant_spins_old_index, added_spins_old_index, deleted_spins_old_index);
  construct_Ntilde(dn.N_tilde, R_tilde_dn, N_dn, n_unchanged_spins, n_added_spins, n_deleted_spins, invariant_spins_old_index, added_spins_old_index, deleted_spins_old_index);

  compute_A_matrix(up.A_matrix, up.Green_reshuffled, up.Gamma_inv_shuffled, up.dinv_reordered, n_unchanged_spins, n_added_spins, n_deleted_spins);
  compute_A_matrix(dn.A_matrix, dn.Green_reshuffled, dn.Gamma_inv_shuffled, dn.dinv_reordered, n_unchanged_spins, n_added_spins, n_deleted_spins);

  compute_B_matrix(up.B_matrix, up.A_matrix, up.dinv_reordered, n_unchanged_spins, n_added_spins, n_deleted_spins);
  compute_B_matrix(dn.B_matrix, dn.A_matrix, dn.dinv_reordered, n_unchanged_spins, n_added_spins, n_deleted_spins);

  compute_N_shrunk(up.N_final, N_up, R_tilde_up, up.B_matrix, up.N_tilde, n_unchanged_spins, n_added_spins, invariant_spins_old_index, added_spins_old_index);
  compute_N_shrunk(dn.N_final, N_dn, R_tilde_dn, dn.B_matrix, dn.N_tilde, n_unchanged_spins, n_added_spins, invariant_spins_old_index, added_spins_old_index);
  up.N_final.swap(N_up);
  dn.N_final.swap(N_dn);

  rebuild_spin_vector();
}

/// For each added or deleted spin, at its position (minus n_unchanged_spins) in the
/// new order: its index in p_vec, which is its row and column in Gamma_inv.
void CTAUX::construct_index_added_deleted(std::vector<int> &index_added_deleted, const int n_unchanged_spins, const int n_added_spins,
                                          const int n_deleted_spins, const int oldsize, const std::vector<int> &oldspin_new_index,
                                          const std::vector<int> &added_spin_index) const{
  index_added_deleted.resize(n_added_spins+n_deleted_spins);
  for(unsigned int i=0;i<p_vec.size();++i){
    int index_i;
    if(p_vec[i]<oldsize){
      index_i=oldspin_new_index[p_vec[i]]-n_unchanged_spins;
    }else{
      if(added_spin_index[p_vec[i]-oldsize]>=n_unchanged_spins+n_added_spins) continue; // added, then removed again
      index_i=added_spin_index[p_vec[i]-oldsize]-n_unchanged_spins;
    }
    index_added_deleted[index_i]=i;
  }
}

///               / added added   | added deleted   \
/// Gamma_inv =  |----------------+-----------------|
///               \ deleted added | deleted deleted /
void CTAUX::construct_reshuffled_Gamma_inv(ctaux_blas::general_matrix<double> &Gamma_inv_shuffled, const ctaux_blas::matrix &Gamma_inv,
                                           int n_added_spins, int n_deleted_spins, const std::vector<int> &index_added_deleted) const{
  Gamma_inv_shuffled.resize(n_added_spins+n_deleted_spins,n_added_spins+n_deleted_spins);
  for(int i=0;i<Gamma_inv_shuffled.size1();++i){
    for(int j=0;j<Gamma_inv_shuffled.size1();++j){
      Gamma_inv_shuffled(i,j)=Gamma_inv(index_added_deleted[i],index_added_deleted[j]);
    }
  }
}

/// The columns of G of the added and deleted spins, in the rows of the invariant
/// and the added spins.
void CTAUX::construct_reshuffled_Green(ctaux_blas::general_matrix<double> &Green_reshuffled, const ctaux_blas::general_matrix<double> &G,
                                       int n_unchanged_spins, int n_added_spins, int n_deleted_spins, int oldsize,
                                       const std::vector<int> &invariant_spins_old_index, const std::vector<int> &index_added_deleted,
                                       const std::vector<int> &added_spins_old_index) const{
  Green_reshuffled.resize(n_unchanged_spins+n_added_spins, n_added_spins+n_deleted_spins);
  for(int i=0;i<n_unchanged_spins;++i){
    for(unsigned int j=0;j<index_added_deleted.size();++j){
      Green_reshuffled(i,j)=G(invariant_spins_old_index[i], index_added_deleted[j]);
    }
  }
  for(int i=0;i<n_added_spins;++i){
    for(unsigned int j=0;j<index_added_deleted.size();++j){
      Green_reshuffled(i+n_unchanged_spins,j)=G(added_spins_old_index[i]+oldsize, index_added_deleted[j]);
    }
  }
}

///              invariant | added
///             /          |       \   added
/// N_tilde =  |-----------+-------|
///             \          |       /   deleted
void CTAUX::construct_Ntilde(ctaux_blas::general_matrix<double> &N_tilde, const ctaux_blas::general_matrix<double> &R_tilde, const ctaux_blas::matrix &N,
                             int n_unchanged_spins, int n_added_spins, int n_deleted_spins,
                             const std::vector<int> &invariant_spins_old_index, const std::vector<int> &added_spins_old_index,
                             const std::vector<int> &deleted_spins_old_index) const{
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

/// A = G Gamma_inv, with the rows of the added spins multiplied by D^{-1}
void CTAUX::compute_A_matrix(ctaux_blas::general_matrix<double> &A_matrix, const ctaux_blas::general_matrix<double> &Green_reshuffled,
                             const ctaux_blas::general_matrix<double> &Gamma_inv_shuffled, const ctaux_blas::vector &dinv_reordered,
                             int n_unchanged_spins, int n_added_spins, int n_deleted_spins) const{
  A_matrix.resize(n_unchanged_spins+n_added_spins, n_added_spins+n_deleted_spins);
  if((n_unchanged_spins+n_added_spins>0) && (n_added_spins+n_deleted_spins >0)){
    Green_reshuffled.matrix_right_multiply(Gamma_inv_shuffled, A_matrix);
  }
  for(int i=0;i<n_added_spins;++i){
    for(int j=0;j<n_added_spins+n_deleted_spins;++j){
      A_matrix(i+n_unchanged_spins,j)*=dinv_reordered(i+n_unchanged_spins);
    }
  }
}

/// B = -A, plus D^{-1} - 1 on the diagonal of the added spins
void CTAUX::compute_B_matrix(ctaux_blas::general_matrix<double> &B_matrix, const ctaux_blas::general_matrix<double> &A_matrix,
                             const ctaux_blas::vector &dinv_reordered, int n_unchanged_spins, int n_added_spins, int n_deleted_spins) const{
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

///                invariant   | added
///              / N(inv, inv) |  0  \   invariant
/// N_final =   |--------------+-----|               + B N_tilde
///              \ R_tilde     |  1  /   added
void CTAUX::compute_N_shrunk(ctaux_blas::matrix &N_final, const ctaux_blas::matrix &N, const ctaux_blas::general_matrix<double> &R_tilde,
                             const ctaux_blas::general_matrix<double> &B_matrix, const ctaux_blas::general_matrix<double> &N_tilde,
                             int n_unchanged_spins, int n_added_spins,
                             const std::vector<int> &invariant_spins_old_index, const std::vector<int> &added_spins_old_index) const{
  N_final.resize(n_unchanged_spins+n_added_spins, n_unchanged_spins+n_added_spins);
  for(int i=0;i<n_unchanged_spins;++i){
    for(int j=0;j<n_unchanged_spins;++j){
      N_final(i,j)=N(invariant_spins_old_index[i], invariant_spins_old_index[j]);
    }
    for(int j=0;j<n_added_spins;++j){
      N_final(i,j+n_unchanged_spins)=0.;
    }
  }
  for(int i=0;i<n_added_spins;++i){
    for(int j=0;j<n_unchanged_spins;++j){
      N_final(i+n_unchanged_spins, j)=R_tilde(added_spins_old_index[i],invariant_spins_old_index[j]);
    }
    for(int j=0;j<n_added_spins;++j){
      N_final(i+n_unchanged_spins, j+n_unchanged_spins)=(i==j?1.:0.);
    }
  }

  char notrans='N';
  double one_double=1.;
  if((N_tilde.size2()>0) && (B_matrix.size2()>0)){
    ctaux_blas::dgemm_(&notrans, &notrans, &(N_tilde.size2()), &(B_matrix.size1()), &(B_matrix.size2()), &one_double, &(N_tilde(0,0)), &(N_tilde.size2()), &(B_matrix(0,0)),
                 &(B_matrix.size2()), &one_double, &(N_final(0,0)), &(N_final.memory_size()));
  }
}

/// D^{-1} in the new order: 1 for invariant spins, -1 for spins that were added and removed again
void CTAUX::reorder_dinv(ctaux_blas::vector &dinv_reordered, const ctaux_blas::vector &dinv, int n_total, int n_unchanged_spins, int oldsize,
                         const std::vector<int> &added_spin_index, const std::vector<int> &oldspin_new_index) const{
  dinv_reordered.resize(n_total);
  for(int i=0;i<n_total;++i) dinv_reordered(i)=-1;
  for(int i=0;i<n_unchanged_spins;++i) dinv_reordered(i)=1.;
  for(unsigned int i=0;i<p_vec.size();++i){
    if(p_vec[i]>=oldsize)
      dinv_reordered(added_spin_index[p_vec[i]-oldsize])=dinv(i);
    else
      dinv_reordered(oldspin_new_index[p_vec[i]])=dinv(i);
  }
}

void CTAUX::rebuild_spin_vector(){
  for(int i=0;i<phani_curins;++i){
    spins.push_back(new_spins[i]);
    sites.push_back(new_sites[i]);
    times.push_back(new_times[i]);
  }

  const std::size_t nzero=std::count(spins.begin(), spins.end(), 0);
  if(order != spins.size()-nzero){
    std::cerr<<"order is: "<<order<<" spins size: "<<spins.size()<<" nzero: "<<nzero<<std::endl;
    throw std::logic_error("inconsistency: order and spins size do not match!");
  }

  std::vector<int> shrunk_sites(order), shrunk_spins(order);
  std::vector<double> shrunk_times(order);
  for(std::size_t k=0,p=0;k<spins.size();++k){
    if(spins[k]==0) continue;
    shrunk_spins[p]=spins[k];
    shrunk_times[p]=times[k];
    shrunk_sites[p]=sites[k];
    p++;
  }
  sites.swap(shrunk_sites);
  times.swap(shrunk_times);
  spins.swap(shrunk_spins);
  old_spins=spins;
}
