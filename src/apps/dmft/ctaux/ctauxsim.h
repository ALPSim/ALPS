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

/// @file ctauxsim.h
/// @brief header file for the CTAUX simulation

#ifndef ALPS_DMFT_CTAUXSIM_H
#define ALPS_DMFT_CTAUXSIM_H


#include <stack>
#include <queue>
#include <vector>
#include <iostream>
#include <algorithm>
#include <cmath>
#include <ctime>

#include "nfft3.h"

#include "alps/mc/api.hpp"
#include "alps/mc/mcbase.hpp"
#include "alps/params.hpp"

#include "ctauxaux.h"

typedef alps::accumulators::LogBinningAccumulator<std::vector<double> > vec_obs_t;
typedef alps::accumulators::LogBinningAccumulator<double> obs_t;

typedef alps::accumulators::NoBinningAccumulator<std::vector<double> > no_bin_vec_obs_t;
typedef alps::accumulators::NoBinningAccumulator<double> no_bin_obs_t;

typedef alps::accumulators::MeanAccumulator<std::vector<double> > mean_vec_obs_t;
typedef alps::accumulators::MeanAccumulator<double> mean_obs_t;


typedef blas::general_matrix<double> float_t_genmatrix;
typedef blas::vector float_t_vector;
typedef blas::rsvector float_t_rsvector;

using std::chrono::system_clock;

///This class implements the CTAUX algorithm.
class CTAUX: public alps::mcbase
{
public:
	///
  CTAUX(const alps::mcbase::parameters_type& p, int rank);
  virtual ~CTAUX(){}
  ///perform one CTAUX step
  void update();
  void measure();
  double fraction_completed() const;
  ///true once this rank has run for MAX_TIME seconds
  bool time_is_up() const;
  ///return true if the simulation has been thermalized
  unsigned long sweeps_done() const { return sweeps; }
  bool is_thermalized(){ return sweeps>thermalization_sweeps?true:false;}
  ///return a value between zero and one, one meaning that the simulation is about to end.
  
  
  ///compute matrix Green's function from the vector.
  void build_green0_matrix(const int spin, float_t_matrix & green_matrix) const;
  double green0_spline(const double delta_t, const int zone) const;
  double green0_spline(const double delta_t, const int s1, const int s2, const int zone) const;
  ///recompute matrix - roundoff errors. Incremental updates to avoid bad conditioning of inversion
  void update_from_zero();

  ///DCA frequency measurement
  void recompute_green_matsubara_kspace(const blas::general_matrix<double> &M_up, std::vector<std::vector<std::complex<double> > > & bgm_diff_w_k_up, const blas::general_matrix<double> &M_dn, std::vector<std::vector<std::complex<double> > > & bgm_diff_w_k_down) const;
  void recompute_green_matsubara_kspace_AFM(const blas::general_matrix<double> &M_up, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_K_up, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_Q_up, const blas::general_matrix<double> &M_dn, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_K_dn, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_Q_dn) const;
  void compute_green_matsubara_kspace_afm(const blas::general_matrix<double> &M,
                                     std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_K, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_Q,
                                     std::vector<std::vector<std::complex<double> > > &bgm_diff_w_Q_K, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_Q_Q,int spin) const;
  void measure_green_matsubara_kspace_afm(std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_K, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_Q,
      std::vector<std::vector<std::complex<double> > > &bgm_diff_w_Q_K, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_Q_Q, int spin);

  
  //incremental update functions
  void recompute_M();
  void construct_index_added_deleted(std::vector<int> &index_added_deleted, const int n_unchanged_spins, const int n_added_spins, const int n_deleted_spins, const int oldsize, const std::vector<int> &p_vec, const std::vector<int> &oldspin_new_index, const std::vector<int> &added_spin_index) const;
  void construct_reshuffled_Gamma_inv(blas::general_matrix<double> &Gamma_inv_shuffled, const float_t_matrix &Gamma_inv, int n_added_spins, int n_deleted_spins, const std::vector<int> &index_added_deleted) const;
  void construct_reshuffled_Green(blas::general_matrix<double> &Green_reshuffled, const blas::general_matrix<double> &G0, int n_unchanged_spins, int n_added_spins, int n_deleted_spins, int oldsize, const std::vector<int> &invariant_spins_old_index, const std::vector<int> &index_added_deleted, const std::vector<int> &added_spins_old_index) const;
  void construct_Ntilde(blas::general_matrix<double> &N_tilde, const blas::general_matrix<double> &R_tilde, const blas::matrix &N, int n_unchanged_spins, int n_added_spins, int n_deleted_spins, const std::vector<int> &invariant_spins_old_index, const std::vector<int> &added_spins_old_index, const std::vector<int> &deleted_spins_old_index) const;
  void compute_A_matrix(blas::general_matrix<double> &A_matrix, const blas::general_matrix<double> &Green_reshuffled, const blas::general_matrix<double> &Gamma_inv_shuffled, const float_t_vector &dinv_reordered, int n_unchanged_spins, int n_added_spins, int n_deleted_spins)const;
  void compute_B_matrix(blas::general_matrix<double> &B_matrix, const blas::general_matrix<double> &A_matrix, const float_t_vector &dinv_reordered, int n_unchanged_spins, int n_added_spins, int n_deleted_spins) const;
  void compute_N_shrunk(blas::matrix &N_final, const blas::matrix &N, const blas::general_matrix<double> &R_tilde, const blas::general_matrix<double> &B_matrix, const blas::general_matrix<double> &N_tilde, int n_unchanged_spins, int n_added_spins, int n_deleted_spins, const std::vector<int> &invariant_spins_old_index, const std::vector<int> &added_spins_old_index) const;
  void reorder_dinv(float_t_vector &dinv_reordered, const float_t_vector &dinv, int n_total, int n_unchanged_spins, int oldsize, const std::vector<int> &p_vec, const std::vector<int> &added_spin_index, const std::vector<int> &oldspin_new_index) const;
  void construct_M_deleted(const blas::general_matrix<double> &M, blas::general_matrix<double> & M_inv_inv,blas::general_matrix<double> & M_inv_del,blas::general_matrix<double> & M_del_inv,blas::general_matrix<double> & M_del_del, int n_unchanged_spins, int n_deleted_spins, const std::vector<int> &invariant_spins_old_index, const std::vector<int> &deleted_spins_old_index) const;
  void construct_M_added(const blas::matrix &N, blas::general_matrix<double> &M_inv_add, blas::general_matrix<double> &M_add_inv, blas::general_matrix<double> &M_add_add, int n_unchanged_spins, int n_added_spins, const std::vector<int> &invariant_spins_old_index, const std::vector<int> &added_spins_old_index, int sgn) const;
  void construct_M_changed(blas::general_matrix<double> &M_inv_inv, blas::general_matrix<double> &B_matrix, const blas::general_matrix<double> &N_tilde, int n_unchanged_spins, int n_added_spins, int n_deleted_spins, const std::vector<int> &invariant_spins_old_index, int sgn) const;
  void rebuild_spin_vector();
  void compute_B_twiddle(blas::general_matrix<double> &B_twiddle_matrix_up, blas::general_matrix<double> &B_twiddle_matrix_dn, const blas::general_matrix<double> &B_matrix_up, const blas::general_matrix<double> &B_matrix_dn, const std::vector<int> &spins) const;
  void compute_M_inc(blas::general_matrix<double> &M_inc_up, blas::general_matrix<double> &M_inc_dn, const blas::general_matrix<double> &B_twiddle_matrix_up, const blas::general_matrix<double> &B_twiddle_matrix_dn, const blas::general_matrix<double> &N_tilde_up, const blas::general_matrix<double> &N_tilde_dn) const;
  void recompute_green_matsubara_realspace_twofreq(const blas::general_matrix<double> &M_up, std::vector<std::vector<std::vector<std::complex<double> > > >&gf_ij_w_up,
                                                   const blas::general_matrix<double> &M_dn, std::vector<std::vector<std::vector<std::complex<double> > > >&gf_ij_w_dn
                                                   ) const;
  void rescale_times_sites_spins(const std::vector<int> &invariant_spins_old_index, const std::vector<int> &added_spins_old_index, const std::vector<int> &deleted_spins_old_index);
  void compute_exponential_factors(const std::vector<int> &invariant_spins_old_index, const std::vector<int> &deleted_spins_old_index);
  void recompute_green_matsubara_kspace_twofreq(); //compute the g(omega_1, omega_2)
  void recompute_green_matsubara_kspace_twofreq_fft(); //compute the g(omega_1, omega_2) with nfft
  void recompute_green_matsubara_kspace_slow(const blas::general_matrix<double> &M_up, std::vector<std::vector<std::vector<std::complex<double> > > >&gf_w_K_Kprime_up,const blas::general_matrix<double> &M_dn, std::vector<std::vector<std::vector<std::complex<double> > > >&gf_w_K_Kprime_dn) const;

  //compute the g(omega_1, omega_2) with nfft incremental
  void recompute_green_matsubara_kspace_twofreq_diff(const int n_added_spins, const int n_deleted_spins, const int n_unchanged_spins,
                                                             const blas::general_matrix<double> &M_add_add,
                                                             const blas::general_matrix<double> &M_del_del,
                                                             const blas::general_matrix<double> &M_add_inv,
                                                             const blas::general_matrix<double> &M_inv_add,
                                                             const blas::general_matrix<double> &M_del_inv,
                                                             const blas::general_matrix<double> &M_inv_del,
                                                             const blas::general_matrix<double> &M_inv_inv,
                                                             const blas::general_matrix<double> &B_matrix,
                                                             const blas::general_matrix<double> &N_tilde,
                                                             const std::vector<int> &invariant_spins_old_index, const std::vector<int> &added_spins_old_index, const std::vector<int> &deleted_spins_old_index,
                                                             std::vector<std::vector<std::vector<std::complex<double> > > >&gf_k1_k2_wn_wm_diff_pos_pos, const int spin) const;
  void twoparticle_fft_kernel(int outer_loop_index, int inner_loop_index, const std::vector<int > &sites_vector, const std::complex<double> *exp_sites_vector, double times_sgn, const std::vector<double > &times_vector,const  blas::general_matrix<double> &M, std::vector<std::vector<std::complex<double> > >&result, bool transpose_input, bool transpose_output, nfft_plan &plan) const;
  void twoparticle_kernel(int outer_loop_index, int inner_loop_index, const std::vector<int > &sites_vector, const std::complex<double> *exp_sites_vector, double times_sgn, const std::vector<double > &times_vector,const  blas::general_matrix<double> &M, std::vector<std::vector<std::complex<double> > >&result, bool transpose_input, bool transpose_output, nfft_plan &plan) const;
  void twoparticle_fft_kernel_vector_add(int outer_loop_index, int inner_loop_index, int k, const double &prefactor, const std::vector<int > &sites_vector, const std::complex<double> *exp_sites_vector, double times_sgn, const std::vector<double > &times_vector,const  std::vector<std::complex<double> > &M, std::vector<std::complex<double> > &result, bool transpose_input, bool transpose_output, nfft_plan &plan) const;
  void measure_green_matsubara_kspace_twofreq();
  void compute_green_matsubara_kspace_4point();
  void update_single_spin();
  void update_single_spin_up();
  void update_single_spin_down();
  
  void recompute_green_function();
  inline double compute_green_up_old_old(int i, int j);
  inline double compute_green_dn_old_old(int i, int j);
  inline double compute_green_up_old_new(int i, int j);
  inline void compute_green_up_allold_new(double *green_i_j, const int inc_green_i_j, const int j);
  inline void compute_green_dn_allold_new(double *green_i_j, const int inc_green_i_j, const int j);
  inline double compute_green_dn_old_new(int i, int j);
  inline double compute_green_up_new_old(int i, int j);
  inline double compute_green_dn_new_old(int i, int j);
  double compute_green_up_new_new(int i, int j);
  double compute_green_dn_new_new(int i, int j);
  void   compute_r_tilde();
  double compute_determinant_ratio_up();
  double compute_determinant_ratio_down(int site);
  double compute_determinant_ratio_down_newsite(int site);
  void accept_move_up();
  void accept_move_down(int s);
  void accept_move_down_new(int s);
  void test();
  
  void compute_M_matrices();

  void compute_new_green0();
  void shrink_N();
  
  void green_function_frequency();
  void green_function_frequency_normal();
  void green_function_frequency_afm();

  void flip_kmax_spins();
  double compute_flip_ratio(int spin);
  void accept_flip(int spin);
  void collect();
  
  void initialize_green0(const alps::params &p);

  void initialize_green0(const alps::params &p, int rank);
  void initialize_green0_paramagnet(const alps::params &p, int rank);
  void initialize_green0_double_cell(const alps::params &p, int rank);
  ///precompute exp(iksite) and exp(- iksite)
  void compute_exp_iksite(const alps::gf::momentum_index_mesh::container_type &k_points, const alps::gf::real_space_index_mesh::container_type &rs_points);

  void evaluate_results(const alps::results_type<CTAUX>::type &results, const alps::params &p, const std::string &outfile_name);

  void compute_double_cell_G_omega_from_ALPS(double_cell_matsubara_kspace_gf &green_result_matsubara, const alps::results_type<CTAUX>::type &results) const;

  static void define_parameters(alps::params &p);


protected:

  //Physics Parameters
  const double beta;                   // inverse temperature
  const double temperature;            // inverse of beta 
  const double u;                      // Single Site Hubbard U
  const int n_sites;                   // number of sites in a cluster problem
  const bool antiferromagnetic;
  
  //Algorithm Control Parameters
  int n_tau;                     // number of time slices
  double n_tau_plus_one;         // number of time slices plus one.
  int n_matsubara;               // number of matsubara frequencies
  double n_tau_inv;              // inverse of number of time slices
  double n_tau_plus_one_inv;     // inverse of number of time slices plus one.
  int N_meas;                    // number of sweeps with single-spin updates
  int nflip;                     // number of spinflip submatrix moves
  int start_slices;     // number of slices to start with.
  int max_orders;       // size of vector for order measurement
  unsigned long recompute_interval;        // time after which to recompute G0 and N
  bool disthist;                 // accumulate distance histogram.
  bool measure_time;             // optimization / profiling parameter
  bool try_swap;                 // should we try to swap up and down during recompute?
  
  //Algorithm Variables
  double gamma;                  // the CTAUX gamma parameter according to Rombouts
  double K;                      // the CTAUX mu parameter according to Rombouts. Corresponds to our K parameter.
  double almost_zero;            // zero minus roundoff errors

  //Cluster specific stuff
  std::shared_ptr<ClusterTransformer> CT;

  cluster_itime_realspace_gf green0; // the bath GF, as it is used in the algorithm.
  cluster_matsubara_realspace_gf green0_matsubara_realspace; // the bath GF, as it is used in the algorithm.
  cluster_matsubara_kspace_gf green0_matsubara_kspace; //the bath GF in k-space for k-space measurements in DCA
  double_cell_matsubara_kspace_gf green0_matsubara_kspace_doublecell;
  
  
  std::vector<int> spins;        // auxiliary Ising spins: -1, 0, or 1. 0 for non-interacting.
  std::vector<int> old_spins;    // auxiliary Ising spins at the time of recompute: -1, or 1.
  std::vector<double> times;     // position of the time slices
  std::vector<int> sites;        // site for cluster interactions
  double sign;                   // the 'sign' variable
  
  
  //submatrix update variables
  int phani_kmax;                // maximum number of vertex insertion/removal/flip
  int phani_maxins;              // maximum number of vertex insertions
  int phani_curins;              // current number of vertex insertions
  unsigned int order;            // the current expansion order
  float_t_genmatrix G_up;        //the Green's function matrix
  float_t_genmatrix G_dn;
  float_t_genmatrix G_up_old_new;  
  float_t_genmatrix G_dn_old_new;
  
  float_t_matrix N_up;           //the N times N matrix N, with G=N*G0
  float_t_matrix N_dn;
  
  float_t_matrix M_up;           //the M-matrix, inverse of G.
  float_t_matrix M_dn;
  
  
  float_t_matrix Gamma_inv_up_new; //the k times k matrix gamma as L*U, in case of a removal move we currently need the precomputed LU
  float_t_matrix Gamma_inv_dn_new;
  float_t_vector s_up;  //auxiliary vectors
  float_t_vector s_dn;
  float_t_vector w_up;
  float_t_vector w_dn;
  
  float_t_vector x_up, x_dn;
  float_t_vector y_up, y_dn;
  
  float_t_matrix Gamma_inv_up, Gamma_inv_dn;
  float_t_vector dinv_up, dinv_dn; //the Phani inverse D-matrix
  
  float_type d_up, d_dn; //the Phani d-vector
  float_type gamma_k_up, gamma_k_dn; //the Phani d-vector
  float_type beta_up, beta_dn;
  std::vector<int> p_vec; //for permutations
  
  std::vector<double> new_times;
  std::vector<int> new_sites;
  std::vector<int> new_spins;
  
  float_t_vector green0_up_vec, green0_dn_vec;    //entries of G0 for newly inserted row
  float_t_genmatrix green0_up_n_i, green0_dn_n_i; //Green0(tau_new - tau_i)
  float_t_genmatrix green0_up_i_n, green0_dn_i_n; //Green0(tau_i - tau_new)
  float_t_matrix green0_up_n_n, green0_dn_n_n;    //Green0(tau_new - tau_new')
  float_t_genmatrix R_tilde_up, R_tilde_dn;
  
  //spinflip stuff
  double S_up, S_dn;
  double S_tilde_up, S_tilde_dn;
  float_t_rsvector R_up, R_dn;
  float_t_rsvector Q_up, Q_dn;
  float_t_rsvector R_up_Gamma_inv_up, R_dn_Gamma_inv_dn;
  float_t_rsvector Gamma_inv_up_Q_up, Gamma_inv_dn_Q_dn;
  //DCA specific stuff
  std::vector<std::complex<double> > exp_iksite;  //exp( i K * site) - vector
  std::vector<std::complex<double> > exp_miksite; //exp(-i K * site) - vector
  std::vector<std::vector< double > > momenta; //cluster momenta
  std::vector<std::vector< int > > momenta_sum;  //cluster momenta index for two summed momenta
  std::vector<std::vector< int > > momenta_diff; //cluster momenta index for two subtracted momenta
  int dimensionality;

  int n_omega_meas;
  
  double exp_gamma, exp_mgamma, inv_expgammam1, inv_expmgammam1;
  
  //timers
  system_clock::time_point det_rat_up_time_start, det_rat_up_time_end;
  system_clock::time_point det_rat_up_acc_time_start, det_rat_up_acc_time_mid, det_rat_up_acc_time_mid2, det_rat_up_acc_time_end;
  system_clock::time_point ins_start,  ins_acc, ins_end;
  system_clock::time_point rem_start,  rem_acc, rem_end;
  system_clock::time_point meas_start,  meas_end, nfft_end;
  system_clock::time_point update_start,  update_end, total_time;
  system_clock::time_point recomp_start,  recomp_end;
  system_clock::time_point green0_start, r_start, sspin_start;

  std::chrono::duration<double, std::milli> update_duration;
  std::chrono::duration<double, std::milli> green0_duration;
  std::chrono::duration<double, std::milli> spinupdate_duration;
  std::chrono::duration<double, std::milli> r_duration;
  std::chrono::duration<double, std::milli> recomp_duration;
  
  //MPI specific stuff
  int mpi_rank;
  
  //timing stuff
  system_clock::time_point end_time;
  system_clock::time_point start_time;
  
  unsigned long sweeps;
  unsigned long total_sweeps;
  unsigned long thermalization_sweeps;
  std::string dumpname;
  
  
  //frequency measurement stuff
  std::vector<std::complex<double> > exp_iomega_tau_invariant;
  std::vector<std::complex<double> > exp_iomega_tau_deleted;
  std::vector<std::complex<double> > exp_iomega_tau_added;
  std::vector<std::complex<double> > exp_iomega_tau_lasttime;
  
  //this is for the incremental M update
  std::vector<double> times_invariant;
  std::vector<double> times_added;
  std::vector<double> times_removed;
  std::vector<int> sites_invariant;
  std::vector<int> sites_added;
  std::vector<int> sites_removed;
  std::vector<int> spins_invariant;
  std::vector<int> spins_added;
  
  int n_added_spins;
  int n_added_then_removed_spins;
  int n_deleted_spins;
  int n_unchanged_spins;
  int n_total;
 
};
/// G(K, tau) of the double unit cell in real space (ctauxcluster.cpp)
cluster_itime_realspace_gf double_cell_into_real_space(const ClusterTransformer &CT, const double_cell_itime_kspace_gf &G);
/// attach to G the tail orders 1 to 3 that follow from the tail of G0 and the Hartree
/// terms of the interaction, for the measured densities on each site (ctauxcluster.cpp)
void attach_hartree_tail(cluster_matsubara_kspace_gf &G, const cluster_matsubara_kspace_gf &G0, double U,
                         const std::vector<double> &n_up, const std::vector<double> &n_dn);
void attach_hartree_tail(double_cell_matsubara_kspace_gf &G, const double_cell_matsubara_kspace_gf &G0, double U,
                         const std::vector<double> &n_up, const std::vector<double> &n_dn, const ClusterTransformer &CT);

inline double CTAUX::compute_green_up_old_old(int i, int j){
  //compute Green's function according to Gij = (Nij e^Vj - delta_ij)/(e^Vj -1)
  double expterm   =(old_spins[j]==1?exp_mgamma:exp_gamma);
  double invexpterm=(old_spins[j]==1?inv_expmgammam1:inv_expgammam1);
  return (N_up(i,j)*expterm-(i==j?1.:0.))*invexpterm;
}
inline double CTAUX::compute_green_dn_old_old(int i, int j){
  double expterm   =(old_spins[j]==1?exp_gamma:exp_mgamma);
  double invexpterm=(old_spins[j]==1?inv_expgammam1:inv_expmgammam1);
  return (N_dn(i,j)*expterm-(i==j?1:0))*invexpterm;
}
inline double CTAUX::compute_green_up_old_new(int i, int j){
  int one_int=1;
  int size=spins.size();
  return blas::ddot_(&size,&(N_up(i,0)),&one_int,&(green0_up_i_n(0,j)),&(green0_up_i_n.size2()));
}
inline void CTAUX::compute_green_up_allold_new(double *green_i_j, const int inc_green_i_j, const int j){
  double one_double=1.;
  double zero_double=0.;
  int size=spins.size();
  char trans='T';
  blas::dgemv_(&trans, &size, &size, &one_double, &(N_up(0,0)),
               &(N_up.memory_size()), &(green0_up_i_n(0,j)), &(green0_up_i_n.size2()), &zero_double, green_i_j, &inc_green_i_j);
  return;
}
inline void CTAUX::compute_green_dn_allold_new(double *green_i_j, const int inc_green_i_j, const int j){
  double one_double=1.;
  double zero_double=0.;
  int size=spins.size();
  char trans='T';
  blas::dgemv_(&trans, &size, &size, &one_double, &(N_dn(0,0)),
               &(N_dn.memory_size()), &(green0_dn_i_n(0,j)), &(green0_dn_i_n.size2()), &zero_double, green_i_j, &inc_green_i_j);
  return;
}
inline double CTAUX::compute_green_dn_old_new(int i, int j){
  int one_int=1;
  int size=spins.size();
  return blas::ddot_(&size,&(N_dn(i,0)),&one_int,&(green0_dn_i_n(0,j)),&(green0_dn_i_n.size2()));
}
inline double CTAUX::compute_green_up_new_old(int i, int j){
  double expterm=((old_spins[j]==1)?exp_mgamma*inv_expmgammam1:exp_gamma*inv_expgammam1);
  return R_tilde_up(i,j)*expterm;
}
inline double CTAUX::compute_green_dn_new_old(int i, int j){
  double expterm=((old_spins[j]==1)?exp_gamma*inv_expgammam1:exp_mgamma*inv_expmgammam1);
  return R_tilde_dn(i,j)*expterm;
}


#define cblack "\033[22;30m"
#define cred "\033[22;31m"
#define cgreen "\033[22;32m"
#define cbrown "\033[22;33m"
#define cblue "\033[22;34m"
#define cmagenta "\033[22;35m"
#define ccyan "\033[22;36m"
#define cgray "\033[22;37m"
#define cundef "\033[22;38m"
#define cdgray "\033[01;30m"
#define clred "\033[01;31m"
#define clgreen "\033[01;32m"
#define clyellow "\033[01;33m"
#define clblue "\033[01;34m"
#define clmagenta "\033[01;35m"
#define clcyan "\033[01;36m"
#define cwhite "\033[01;37m"

#endif
