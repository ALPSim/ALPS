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


#include <stdexcept>
#include <fstream>

#include "cluster.h"

#include "ctauxaux.h"
#include "ctauxsim.h"


double determinant(const float_t_matrix &M){
  return M.determinant();
}
//invert matrix A and destroy it in the process.
void matrix_inversion(float_t_matrix &A, float_t_matrix &A_inv){
  std::size_t size=A.size1(); assert(A.size1()==A.size2());
  if(A.size1()==0){
    A_inv.resize_nocopy(0);
    return;
  }
  //build the unit matrix
  memset(&(A_inv(0,0)), 0, A_inv.memory_size()*A_inv.memory_size()*sizeof(float_type));
  for(uint i=0;i<size;++i){
    A_inv(i,i)=1;
  }
  //solve 1=A^{-1}A
  //destructive in-place solver - will overwrite unit matrix
  if(A.size1()==1){
    A_inv(0,0)=1./A(0,0);
  }else{
    int size=A.size();
    int ipiv[size];
    int info;
#ifdef FLOAT
    sgesv_(&size, &size, &(A(0,0)),&(A.memory_size()), ipiv, &(A_inv(0,0)), &(A_inv.memory_size()), &info);
#else
    lapack::dgesv_(&size, &size, &(A(0,0)),&(A.memory_size()), ipiv, &(A_inv(0,0)), &(A_inv.memory_size()), &info);
#endif
    if(info!=0) std::cerr<<"dgesv went wrong!!"<<std::endl;
  }
}
/// compute Green's function for given spin configuration from Green0
void CTAUX::update_from_zero() {

  static bool init=true;
  static float_t_matrix N_up_bup(N_up);
  static float_t_matrix N_dn_bup(N_dn);

  N_up_bup.resize_nocopy(N_up.size()); N_dn_bup.resize_nocopy(N_dn.size());
  for(int i=0;i<N_up.size();++i){
    for(int j=0;j<N_up.size();++j){
      N_up_bup(i,j)=N_up(i,j);
      N_dn_bup(i,j)=N_dn(i,j);
    }
  }

  int n_spins(spins.size());
  static std::vector<double> e_gammas_up(n_spins); e_gammas_up.resize(n_spins);
  static std::vector<double> e_gammas_dn(n_spins); e_gammas_dn.resize(n_spins);
  N_up.resize_nocopy(n_spins), N_dn.resize_nocopy(n_spins);

  for(int i=0;i<n_spins;++i){
    e_gammas_up[i]=std::exp(-gamma*spins[i]); //exp(- gamma * sigma * s) = exp( -V)
    e_gammas_dn[i]=std::exp( gamma*spins[i]); //exp(- gamma * sigma * s) = exp( -V)
    //if(spins[i]==0) throw(std::logic_error("you're trying to rebuild a noninteracting matrix N"));
  }
  // calculate N^{-1} = e^V - G0 (e^V-1).
  static float_t_matrix N_inv_up(n_spins); N_inv_up.resize_nocopy(n_spins);
  static float_t_matrix N_inv_dn(n_spins); N_inv_dn.resize_nocopy(n_spins);
  static float_t_matrix bare_green_up(n_spins); bare_green_up.resize_nocopy(n_spins);
  static float_t_matrix bare_green_dn(n_spins); bare_green_dn.resize_nocopy(n_spins);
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
  //std::cout<<"N inv up orig: "<<std::setprecision(20)<<N_inv_up<<std::endl;
  //std::cout<<"N inv dn orig: "<<N_inv_dn<<std::endl;
  matrix_inversion(N_inv_up, N_up); //this is a wonderful debug test for fastupdates but will fail for large matrices.
  matrix_inversion(N_inv_dn, N_dn);

  /*std::cout<<"N_up is: "<<N_up<<std::endl;
   std::cout<<"N_dn is: "<<N_dn<<std::endl;
   std::cout<<"N_up bup is: "<<N_up_bup<<std::endl;
   std::cout<<"N_dn bup is: "<<N_dn_bup<<std::endl;*/

  if(!init){
    //std::cout<<cred<<"no flipping this time."<<cblack<<std::endl;
    if(N_up.size()!=N_up_bup.size())
      throw std::logic_error("N_up and recomputed N_up have different size!");
    double max_up=0, max_dn=0;
    for(int i=0;i<N_up.size();++i){
      for(int j=0;j<N_up.size();++j){
        max_up=(std::abs(N_up(i,j)-N_up_bup(i,j))>max_up)?std::abs(N_up(i,j)-N_up_bup(i,j)):max_up;
        max_dn=(std::abs(N_dn(i,j)-N_dn_bup(i,j))>max_dn)?std::abs(N_dn(i,j)-N_dn_bup(i,j)):max_dn;
      }
    }
    //std::cout<<cmagenta<<"recompute diff: "<<max_up<<" "<<max_dn<<cblack<<std::endl;
    double max_up_m=0, max_dn_m=0;
    /*if(is_thermalized() && n_omega4 !=0){
     blas::matrix M_up_bup(M_up);
     blas::matrix M_dn_bup(M_dn);
     compute_M_matrices();
     std::cout<<M_up_bup.size()<<" "<<M_up.size()<<std::endl;
     for(int i=0;i<M_up.size();++i){
     for(int j=0;j<M_up.size();++j){
     max_up_m=(std::abs(M_up(i,j)-M_up_bup(i,j))>max_up_m)?std::abs(M_up(i,j)-M_up_bup(i,j)):max_up_m;
     max_dn_m=(std::abs(M_dn(i,j)-M_dn_bup(i,j))>max_dn_m)?std::abs(M_dn(i,j)-M_dn_bup(i,j)):max_dn_m;
     }
     }
     }*/
    double total_diff=max_up+max_dn+max_up_m+max_dn_m;
    if(total_diff>1.e-5) recompute_interval/=2;
    if(total_diff<1.e-8) recompute_interval*=2;
    if(recompute_interval<10) recompute_interval=10;
    if(recompute_interval>5000) recompute_interval=5000;
    // DEBUG:
    // if(total_diff>1.e-8)
    //   std::cout<<"rank: "<<mpi_rank<<" total diff: "<<total_diff<<" recompute interval: "<<recompute_interval<<std::endl;
    if(total_diff > 1.e-2){
      // DEBUG:
      // std::cout<<" max diff in N up is: "<<max_up<<std::endl;
      // std::cout<<" max diff in N dn is: "<<max_dn<<std::endl;
      // std::cout<<" max diff in M up is: "<<max_up_m<<std::endl;
      // std::cout<<" max diff in M dn is: "<<max_dn_m<<std::endl;
      // std::cerr<<"current rank is: "<<mpi_rank<<" order is: "<<order<<std::endl;
      // std::cerr<<"config is: "<<std::endl;
      // DEBUG:
      // for(unsigned int i=0;i<order;++i){
      //   std::cout<<i<<" "<<sites[i]<<" "<<times[i]<<" "<<spins[i]<<std::endl;
      // }
      std::cerr<<"careful: total diff"<<total_diff<<std::endl;
      throw(std::runtime_error("inaccuracies: recompute: difference bigger than 1.e-2! If you see this decrease the recompute parameter or your results will be wrong."));
    }
  }else{
    compute_M_matrices();
    init=false;
  }
}

void CTAUX::initialize_green0(const alps::params& p){

  //this function gets parms and clusterhandler as an input and sets:
  //
  // green0 to the real space tau G0
  // green0_matsubara_realspace to the real space matsubara G0
  // green0_matsubara_kspace to the k-space matsubara G0
  // exp_iksite to the exponential vector
  // exp_miksite to the conjugate of exp_iksite
  // momenta to the cluster momenta
  initialize_green0(p, mpi_rank);
}


void CTAUX::initialize_green0(const alps::params &p, int rank){
  if(p["dca.AFM_SELFCONSISTENCY"] || p["dca.CO_SELFCONSISTENCY"])
    initialize_green0_double_cell(p,rank);
  else
    initialize_green0_paramagnet(p,rank);
}
void CTAUX::initialize_green0_paramagnet(const alps::params &p, int rank){
  if(rank==0){
    std::string h5gf_file =p["solver.INFILE_H5GF"];

    // initialize G0
    alps::hdf5::archive iar(h5gf_file);
    green0_matsubara_kspace.load(iar,"/G0");
    cluster_itime_kspace_gf green0_itime_kspace(alps::gf::itime_k_sigma_gf(green0.mesh1(), CT->momentum_mesh(), alps::gf::index_mesh(2)));

    cluster_itime_realspace_gf green0_itime_sc_rs(alps::gf::itime_r1_r2_sigma_gf(alps::gf::itime_mesh(beta, n_tau_plus_one), CT->real_space_mesh(), CT->real_space_mesh(),alps::gf::index_mesh(2)));

    alps::gf::fourier_frequency_to_time(green0_matsubara_kspace, green0_itime_kspace);
    green0_itime_sc_rs = CT->transform_into_real_space(green0_itime_kspace);
    green0 = green0_itime_sc_rs*-1;

    const alps::mpi::communicator world;
    green0.broadcast(world, 0);
    green0_matsubara_kspace.broadcast(world, 0);
  }else{
    const alps::mpi::communicator world;
    green0.broadcast(world, 0);
    green0_matsubara_kspace.broadcast(world, 0);
  }

  //now need to load exp(i k site):
  alps::gf::momentum_index_mesh k_mesh = green0_matsubara_kspace.mesh2();
  alps::gf::momentum_index_mesh::container_type k_points=k_mesh.points();
  alps::gf::real_space_index_mesh rs_mesh = green0.mesh2();
  alps::gf::real_space_index_mesh::container_type rs_points=rs_mesh.points();
  compute_exp_iksite(k_points, rs_points);
}
void CTAUX::initialize_green0_double_cell(const alps::params &p, int rank){
  if(rank==0){
    std::string h5gf_file =p["solver.INFILE_H5GF"];

    // initialize G0
    alps::hdf5::archive iar(h5gf_file);
    green0_matsubara_kspace_doublecell.load(iar,"/G0");
    double_cell_itime_kspace_gf green0_itime_kspace(alps::gf::itime_k_sigma1_sigma2_gf(green0.mesh1(), CT->momentum_mesh(), alps::gf::index_mesh(2), alps::gf::index_mesh(2)));
    cluster_itime_realspace_gf green0_itime_sc_rs(alps::gf::itime_r1_r2_sigma_gf(alps::gf::itime_mesh(beta, n_tau_plus_one), CT->real_space_mesh(), CT->real_space_mesh(),alps::gf::index_mesh(2)));

    alps::gf::fourier_frequency_to_time(green0_matsubara_kspace_doublecell, green0_itime_kspace);
    green0_itime_sc_rs = CT->transform_into_real_space(green0_itime_kspace);
    green0 = green0_itime_sc_rs*-1;

    const alps::mpi::communicator world;
    green0.broadcast(world, 0);
    green0_matsubara_kspace_doublecell.broadcast(world, 0);
  }else{
    const alps::mpi::communicator world;
    green0.broadcast(world, 0);
    green0_matsubara_kspace_doublecell.broadcast(world, 0);
  }

  //now need to load exp(i k site):
  alps::gf::momentum_index_mesh k_mesh = green0_matsubara_kspace.mesh2();
  alps::gf::momentum_index_mesh::container_type k_points=k_mesh.points();
  alps::gf::real_space_index_mesh rs_mesh = green0.mesh2();
  alps::gf::real_space_index_mesh::container_type rs_points=rs_mesh.points();
  compute_exp_iksite(k_points, rs_points);
}

void CTAUX::compute_exp_iksite(const alps::gf::momentum_index_mesh::container_type &k_points, const alps::gf::real_space_index_mesh::container_type &rs_points) {
  //
//  std::ofstream rs_points_file("rs_ij_points.dat");
//  std::ofstream krplus_points_file("exp_piksite.dat");
//  std::ofstream krmin_points_file("exp_miksite.dat");
  exp_iksite.resize(n_sites*n_sites);
  exp_miksite.resize(n_sites*n_sites);
  for (int k=0; k<n_sites; ++k) {
    //write rs points
    if (k_points.shape()[1] ==2) {
      //    std::cout<<k<<" "<<rs_points[k][0]<<" "<<rs_points[k][1]<<std::endl;
      //rs_points_file<<k<<" "<<rs_points[k][0]<<" "<<rs_points[k][1]<<std::endl;
    }
    if (k_points.shape()[1] ==1) {
      //     std::cout<<k<<" "<<rs_points[k][0]<<std::endl;
      //rs_points_file<<k<<" "<<rs_points[k][0]<<std::endl;
    }


    for (int i=0; i<n_sites; ++i) {
      double phase = 0.;
      for (int d=0; d<k_points.shape()[1]; ++d){
        phase += k_points(k,d)*rs_points(i,d);
      }

      exp_iksite [k+n_sites*i]=std::complex<double>(cos(phase), sin(phase));
      exp_miksite[k+n_sites*i]=std::complex<double>(cos(phase),-sin(phase));

      // write rspoints to file

      //krplus_points_file<<k<<" "<<i<<" "<<exp_iksite[k+n_sites*i].real()<<" "<<exp_iksite[k+n_sites*i].imag()<<std::endl;
      //krmin_points_file<<k<<" "<<i<<" "<<exp_miksite[k+n_sites*i].real()<<" "<<exp_miksite[k+n_sites*i].imag()<<std::endl;
    }
  }
}


void trigsolve_lower(const blas::matrix &A, const blas::vector&b, blas::vector &s, const int size){
  for(int k=0;k<size;++k){
    s(k)=b(k);
    for(int l=0;l<k;++l){
      s(k)-=A(k,l)*s(l);
    }
    s(k)/=A(k,k);
  }
}
void trigsolve_upper(const blas::matrix &A, const blas::vector&b, blas::vector &s, const int size){
  //solve U^Ts=b
  for(int k=0;k<size;++k){
    s(k)=b(k);
    for(int l=0;l<k;++l){
      s(k)-=A(l,k)*s(l);
    }
    s(k)/=A(k,k);
  }
}

void triginvert_upper(const blas::matrix &A, blas::matrix &Ainv, int size){
  Ainv=A;
  if(size <1) return;
  //std::cout<<"A size is: "<<A.size()<<" mem size is: "<<A.memory_size()<<std::endl;
  //std::cout<<A<<std::endl;
  char uplo='L', diag='N'; //L because of Lapack convention
  int info;
  lapack::dtrtri_(&uplo, &diag, &size, &(Ainv(0,0)), &(Ainv.memory_size()),&info);
  //std::cout<<" size is: "<<size<<" info is: "<<info<<std::endl;
  if(info!=0) throw std::runtime_error("singular matrix in upper matrix inversion - lapack sent back nonzero error code");
}
void triginvert_lower(const blas::matrix &A, blas::matrix &Ainv, int size){
  Ainv=A;
  //std::cout<<"A size is: "<<A.size()<<" mem size is: "<<A.memory_size()<<std::endl;
  if(size <1) return;
  char uplo='U', diag='U'; //U because of Lapack convention
  int info;
  lapack::dtrtri_(&uplo, &diag, &size, &(Ainv(0,0)), &(Ainv.memory_size()),&info);
  if(info!=0) throw std::runtime_error("singular matrix in lower matrix inversion - lapack sent back nonzero error code");
}
std::string print_hr_time(const system_clock::time_point &t){
  std::time_t tt = std::chrono::system_clock::to_time_t(t);
  struct tm * timeinfo;
  timeinfo= localtime(&tt);
  char buffer[80];
  strftime(buffer, 80, "%Y-%m-%d %H:%M:%S", timeinfo);
  return std::string(buffer);
}
