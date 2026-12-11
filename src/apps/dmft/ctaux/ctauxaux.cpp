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

/// @file ctauxaux.cpp
/// @brief reading G0, and N recomputed from scratch

#include <cmath>
#include <cstring>
#include <ctime>
#include <stdexcept>
#include <string>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "alps/hdf5.hpp"
#include "ctauxsim.h"

namespace {
/// A_inv = A^{-1}; overwrites A.
void matrix_inversion(ctaux_blas::matrix &A, ctaux_blas::matrix &A_inv){
  std::size_t size=A.size1(); assert(A.size1()==A.size2());
  if(A.size1()==0){
    A_inv.resize_nocopy(0);
    return;
  }
  // solve A A^{-1} = 1, starting from the unit matrix
  memset(&(A_inv(0,0)), 0, A_inv.memory_size()*A_inv.memory_size()*sizeof(double));
  for(uint i=0;i<size;++i){
    A_inv(i,i)=1;
  }
  if(A.size1()==1){
    if(A(0,0)==0.) throw std::runtime_error("the 1x1 N matrix to invert is singular");
    A_inv(0,0)=1./A(0,0);
  }else{
    int n=A.size();
    std::vector<int> ipiv(n);
    int info;
    ctaux_lapack::dgesv_(&n, &n, &(A(0,0)),&(A.memory_size()), ipiv.data(), &(A_inv(0,0)), &(A_inv.memory_size()), &info);
    if(info!=0) throw std::runtime_error("dgesv failed to invert the N matrix (info = "+std::to_string(info)+")");
  }
}
}

/// N = [e^V - G0 (e^V - 1)]^{-1} for the current configuration. After the first
/// call, compares with the N of the fast updates: the recompute interval is
/// halved when they differ by more than 1e-5 and doubled below 1e-8 (between 10
/// and 5000 sweeps), and the run stops above 1e-2.
void CTAUX::update_from_zero() {
  ctaux_blas::matrix N_up_bup(N_up.size());
  ctaux_blas::matrix N_dn_bup(N_dn.size());
  for(int i=0;i<N_up.size();++i){
    for(int j=0;j<N_up.size();++j){
      N_up_bup(i,j)=N_up(i,j);
      N_dn_bup(i,j)=N_dn(i,j);
    }
  }

  int n_spins(spins.size());
  std::vector<double> e_gammas_up(n_spins);
  std::vector<double> e_gammas_dn(n_spins);
  N_up.resize_nocopy(n_spins), N_dn.resize_nocopy(n_spins);

  for(int i=0;i<n_spins;++i){
    e_gammas_up[i]=std::exp(-gamma*spins[i]); // exp(-V)
    e_gammas_dn[i]=std::exp( gamma*spins[i]);
  }
  // N^{-1} = e^V - G0 (e^V-1)
  ctaux_blas::matrix N_inv_up(n_spins);
  ctaux_blas::matrix N_inv_dn(n_spins);
  ctaux_blas::matrix bare_green_up(n_spins);
  ctaux_blas::matrix bare_green_dn(n_spins);
  build_green0_matrix(0,bare_green_up);
  build_green0_matrix(1,bare_green_dn);
  for(int i=0;i<n_spins;++i){
    for(int j=0;j<n_spins;++j){
      N_inv_up(i,j)= -bare_green_up(i,j)*(e_gammas_up[j]-1);
      N_inv_dn(i,j)= -bare_green_dn(i,j)*(e_gammas_dn[j]-1);
    }
    N_inv_up(i,i)+=e_gammas_up[i];
    N_inv_dn(i,i)+=e_gammas_dn[i];
  }
  matrix_inversion(N_inv_up, N_up);
  matrix_inversion(N_inv_dn, N_dn);

  if(first_recompute){
    compute_M_matrices();
    first_recompute=false;
    return;
  }
  if(N_up.size()!=N_up_bup.size())
    throw std::logic_error("N_up and recomputed N_up have different size!");
  double max_up=0, max_dn=0;
  for(int i=0;i<N_up.size();++i){
    for(int j=0;j<N_up.size();++j){
      max_up=(std::abs(N_up(i,j)-N_up_bup(i,j))>max_up)?std::abs(N_up(i,j)-N_up_bup(i,j)):max_up;
      max_dn=(std::abs(N_dn(i,j)-N_dn_bup(i,j))>max_dn)?std::abs(N_dn(i,j)-N_dn_bup(i,j)):max_dn;
    }
  }
  double total_diff=max_up+max_dn;
  if(total_diff>1.e-5) recompute_interval/=2;
  if(total_diff<1.e-8) recompute_interval*=2;
  if(recompute_interval<10) recompute_interval=10;
  if(recompute_interval>5000) recompute_interval=5000;
  if(total_diff > 1.e-2){
    std::cerr<<"careful: total diff"<<total_diff<<std::endl;
    throw(std::runtime_error("inaccuracies: recompute: difference bigger than 1.e-2! If you see this decrease the recompute parameter or your results will be wrong."));
  }
}

/// Reads G0(K, iw_n) from solver.INFILE_H5GF on rank 0 and sets green0 to
/// G0(r1, r2, tau), with the sign convention of the updates, on all ranks.
void CTAUX::initialize_green0(const alps::params &p){
  if(double_cell)
    initialize_green0_double_cell(p);
  else
    initialize_green0_paramagnet(p);

  compute_exp_iksite(green0_matsubara_kspace.mesh2().points(), green0.mesh2().points());
}

void CTAUX::initialize_green0_paramagnet(const alps::params &p){
  if(mpi_rank==0){
    std::string h5gf_file =p["solver.INFILE_H5GF"];
    alps::hdf5::archive iar(h5gf_file);
    green0_matsubara_kspace.load(iar,"/G0");
    cluster_itime_kspace_gf green0_itime_kspace(alps::gf::itime_k_sigma_gf(green0.mesh1(), CT->momentum_mesh(), alps::gf::index_mesh(2)));
    cluster_itime_realspace_gf green0_itime_sc_rs(alps::gf::itime_r1_r2_sigma_gf(alps::gf::itime_mesh(beta, n_tau_plus_one), CT->real_space_mesh(), CT->real_space_mesh(),alps::gf::index_mesh(2)));

    alps::gf::fourier_frequency_to_time(green0_matsubara_kspace, green0_itime_kspace);
    green0_itime_sc_rs = dynamic_cast<const NormalStateClusterTransformer&>(*CT).transform_into_real_space(green0_itime_kspace);
    green0 = green0_itime_sc_rs*-1;
  }
#ifdef ALPS_HAVE_MPI
  const alps::mpi::communicator world;
  green0.broadcast(world, 0);
  green0_matsubara_kspace.broadcast(world, 0);
#endif
}

void CTAUX::initialize_green0_double_cell(const alps::params &p){
  if(mpi_rank==0){
    std::string h5gf_file =p["solver.INFILE_H5GF"];
    alps::hdf5::archive iar(h5gf_file);
    green0_matsubara_kspace_doublecell.load(iar,"/G0");
    double_cell_itime_kspace_gf green0_itime_kspace(alps::gf::itime_k_sigma1_sigma2_gf(green0.mesh1(), CT->momentum_mesh(), alps::gf::index_mesh(2), alps::gf::index_mesh(2)));
    cluster_itime_realspace_gf green0_itime_sc_rs(alps::gf::itime_r1_r2_sigma_gf(alps::gf::itime_mesh(beta, n_tau_plus_one), CT->real_space_mesh(), CT->real_space_mesh(),alps::gf::index_mesh(2)));

    alps::gf::fourier_frequency_to_time(green0_matsubara_kspace_doublecell, green0_itime_kspace);
    green0_itime_sc_rs = double_cell_into_real_space(*CT, green0_itime_kspace);
    green0 = green0_itime_sc_rs*-1;
  }
#ifdef ALPS_HAVE_MPI
  const alps::mpi::communicator world;
  green0.broadcast(world, 0);
  green0_matsubara_kspace_doublecell.broadcast(world, 0);
#endif
}

void CTAUX::compute_exp_iksite(const alps::gf::momentum_index_mesh::container_type &k_points, const alps::gf::real_space_index_mesh::container_type &rs_points) {
  exp_iksite.resize(n_sites*n_sites);
  exp_miksite.resize(n_sites*n_sites);
  for (int k=0; k<n_sites; ++k) {
    for (int i=0; i<n_sites; ++i) {
      double phase = 0.;
      for (int d=0; d<(int)k_points.shape()[1]; ++d){
        phase += k_points(k,d)*rs_points(i,d);
      }
      exp_iksite [k+n_sites*i]=std::complex<double>(cos(phase), sin(phase));
      exp_miksite[k+n_sites*i]=std::complex<double>(cos(phase),-sin(phase));
    }
  }
}

std::string print_hr_time(const std::chrono::system_clock::time_point &t){
  std::time_t tt = std::chrono::system_clock::to_time_t(t);
  struct tm * timeinfo;
  timeinfo= localtime(&tt);
  char buffer[80];
  strftime(buffer, 80, "%Y-%m-%d %H:%M:%S", timeinfo);
  return std::string(buffer);
}
