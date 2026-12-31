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
/// @brief the CT-AUX cluster impurity solver with submatrix updates

#ifndef ALPS_DMFT_CTAUXSIM_H
#define ALPS_DMFT_CTAUXSIM_H

#include <chrono>
#include <complex>
#include <memory>
#include <string>
#include <vector>

#include "alps/gf/fourier.hpp"
#include "alps/input/ctaux.hpp"
#include "alps/mc/api.hpp"
#include "alps/mc/mcbase.hpp"
#include "alps/params.hpp"

#include "blasheader.h"
#include "cluster.h"
#include "general_matrix.h"
#include "matrix.h"

/// The CT-AUX algorithm with submatrix updates (Gull et al., PRB 83, 075122 (2011))
/// for the cluster impurity problems of the DCA, in the normal state and in the
/// double unit cell (antiferromagnetic or charge-ordered). The auxiliary spins s_i
/// at times tau_i on sites r_i couple to the electrons through
/// exp(V) = exp(gamma s_i sigma); N = [exp(V) - G0 (exp(V) - 1)]^{-1} is updated in
/// submatrix steps, and G(K, iw_n) is measured with nonequispaced FFTs.
class CTAUX : public alps::mcbase {
public:
  CTAUX(const alps::mcbase::parameters_type &p, int rank);
  /// the citation component of CITATIONS.yaml for these parameters: ctaux, or
  /// ctaux_ph, ctaux_pp, ctaux_ph_pp with the two-particle channels measured
  static std::string citation_component(const alps::input::ctaux_parameters &p);

  /// ctaux.N_MEAS sweeps, each a submatrix step of insertions and removals and nflip spin-flip steps
  void update();
  void measure();
  /// fraction of this rank's measurement sweeps (ctaux.SWEEPS) that are done
  double fraction_completed() const;
  /// true once this rank has run for MAX_TIME seconds
  bool time_is_up() const;
  unsigned long sweeps_done() const { return sweeps; }

  /// write G(K, iw_n) and G(K, tau) of the collected results to outfile_name
  void evaluate_results(const alps::results_type<CTAUX>::type &results, const std::string &outfile_name);

private:
  CTAUX(const alps::mcbase::parameters_type &parms, int rank, const alps::input::ctaux_parameters &p);

  typedef alps::accumulators::LogBinningAccumulator<std::vector<double> > vec_obs_t;
  typedef alps::accumulators::LogBinningAccumulator<double> obs_t;
  typedef std::chrono::system_clock system_clock;

  bool is_thermalized() const { return sweeps > thermalization_sweeps; }

  // initialization (ctauxaux.cpp)
  void initialize_green0(const std::string &infile);
  void initialize_green0_paramagnet(const std::string &infile);
  void initialize_green0_double_cell(const std::string &infile);
  /// precompute exp(i K r) and exp(-i K r)
  void compute_exp_iksite(const alps::gf::momentum_index_mesh::container_type &k_points,
                          const alps::gf::real_space_index_mesh::container_type &rs_points);
  /// recompute N from scratch for the current configuration and adapt recompute_interval to the roundoff
  void update_from_zero();

  // G0 (ctauxupdates.cpp, ctauxmeasurements.cpp)
  /// G0(delta_t) between sites s1 and s2, linearly interpolated, antiperiodic in beta
  double green0_spline(const double delta_t, const int s1, const int s2, const int flavor) const;
  /// the matrix G0(tau_i - tau_j) of the current configuration
  void build_green0_matrix(const int spin, ctaux_blas::matrix &green_matrix) const;

  // insertion and removal submatrix steps (ctauxupdates.cpp)
  void compute_new_green0();
  void compute_r_tilde();
  void update_single_spin();
  void update_single_spin_up();
  void update_single_spin_down();
  double compute_determinant_ratio_up();
  double compute_determinant_ratio_down(int site);
  double compute_determinant_ratio_down_newsite(int site);
  void accept_move_up();
  void accept_move_down(int site);
  void accept_move_down_new(int site);
  void recompute_green_function();

  // the Green's function entries of the submatrix step, G = (N e^V - 1)/(e^V - 1)
  inline double compute_green_up_old_old(int i, int j);
  inline double compute_green_dn_old_old(int i, int j);
  inline double compute_green_up_new_old(int i, int j);
  inline double compute_green_dn_new_old(int i, int j);
  double compute_green_up_new_new(int i, int j);
  double compute_green_dn_new_new(int i, int j);

  // N after a submatrix step of insertions and removals (ctauxrecompute.cpp)
  void recompute_M();
  void construct_index_added_deleted(std::vector<int> &index_added_deleted, const int n_unchanged_spins, const int n_added_spins,
                                     const int n_deleted_spins, const int oldsize, const std::vector<int> &oldspin_new_index,
                                     const std::vector<int> &added_spin_index) const;
  void construct_reshuffled_Gamma_inv(ctaux_blas::general_matrix<double> &Gamma_inv_shuffled, const ctaux_blas::matrix &Gamma_inv,
                                      int n_added_spins, int n_deleted_spins, const std::vector<int> &index_added_deleted) const;
  void construct_reshuffled_Green(ctaux_blas::general_matrix<double> &Green_reshuffled, const ctaux_blas::general_matrix<double> &G,
                                  int n_unchanged_spins, int n_added_spins, int n_deleted_spins, int oldsize,
                                  const std::vector<int> &invariant_spins_old_index, const std::vector<int> &index_added_deleted,
                                  const std::vector<int> &added_spins_old_index) const;
  void construct_Ntilde(ctaux_blas::general_matrix<double> &N_tilde, const ctaux_blas::general_matrix<double> &R_tilde, const ctaux_blas::matrix &N,
                        int n_unchanged_spins, int n_added_spins, int n_deleted_spins,
                        const std::vector<int> &invariant_spins_old_index, const std::vector<int> &added_spins_old_index,
                        const std::vector<int> &deleted_spins_old_index) const;
  void compute_A_matrix(ctaux_blas::general_matrix<double> &A_matrix, const ctaux_blas::general_matrix<double> &Green_reshuffled,
                        const ctaux_blas::general_matrix<double> &Gamma_inv_shuffled, const ctaux_blas::vector &dinv_reordered,
                        int n_unchanged_spins, int n_added_spins, int n_deleted_spins) const;
  void compute_B_matrix(ctaux_blas::general_matrix<double> &B_matrix, const ctaux_blas::general_matrix<double> &A_matrix,
                        const ctaux_blas::vector &dinv_reordered, int n_unchanged_spins, int n_added_spins, int n_deleted_spins) const;
  void compute_N_shrunk(ctaux_blas::matrix &N_final, const ctaux_blas::matrix &N, const ctaux_blas::general_matrix<double> &R_tilde,
                        const ctaux_blas::general_matrix<double> &B_matrix, const ctaux_blas::general_matrix<double> &N_tilde,
                        int n_unchanged_spins, int n_added_spins,
                        const std::vector<int> &invariant_spins_old_index, const std::vector<int> &added_spins_old_index) const;
  void reorder_dinv(ctaux_blas::vector &dinv_reordered, const ctaux_blas::vector &dinv, int n_total, int n_unchanged_spins, int oldsize,
                    const std::vector<int> &added_spin_index, const std::vector<int> &oldspin_new_index) const;
  /// append the inserted spins to the configuration and drop the removed ones
  void rebuild_spin_vector();

  // spin-flip submatrix steps (ctauxspinflips.cpp)
  void flip_kmax_spins();
  double compute_flip_ratio(int index);
  void accept_flip(int index);
  /// N after a spin-flip submatrix step
  void recompute_N_flip(const ctaux_blas::general_matrix<double> &G, const ctaux_blas::vector &dinv, const ctaux_blas::matrix &Gamma_inv, ctaux_blas::matrix &N);

  // measurements (ctauxmeasurements.cpp, ctauxfreqmeas.cpp)
  /// M = (e^V - 1) N, the matrix of the measurement estimators
  void compute_M_matrices();
  void green_function_frequency();
  void green_function_frequency_normal();
  void green_function_frequency_afm();
  /// sum_pq M_pq e^{i w_n (tau_p - tau_q)} e^{i K (r_p - r_q)} for all K and w_n, for both spins
  void recompute_green_matsubara_kspace(const ctaux_blas::general_matrix<double> &M_up, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_k_up,
                                        const ctaux_blas::general_matrix<double> &M_dn, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_k_dn) const;
  /// the same in the double unit cell, for the momenta K and Q=K+(pi,pi) of each block
  void compute_green_matsubara_kspace_afm(const ctaux_blas::general_matrix<double> &M,
                                          std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_K, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_Q,
                                          std::vector<std::vector<std::complex<double> > > &bgm_diff_w_Q_K, std::vector<std::vector<std::complex<double> > > &bgm_diff_w_Q_Q) const;
  void measure_green_matsubara_kspace_afm(const std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_K, const std::vector<std::vector<std::complex<double> > > &bgm_diff_w_K_Q,
                                          const std::vector<std::vector<std::complex<double> > > &bgm_diff_w_Q_K, const std::vector<std::vector<std::complex<double> > > &bgm_diff_w_Q_Q, int spin);
  // two-particle measurement (ctauxfourpoint.cpp)
  /// g(K1 w1, K2 w2) at [K1][K2][(w1+w4_range)*2*w4_range+(w2+w4_range)]
  typedef std::vector<std::vector<std::vector<std::complex<double> > > > twofreq_gf_type;
  void set_k_vectors_to_sample();
  void define_fourpoint_observables(bool binning);
  void recompute_green_matsubara_kspace_4point();
  void compute_spin_channel_vertex(const twofreq_gf_type &g_twofreq_up, const twofreq_gf_type &g_twofreq_dn);

  void compute_double_cell_G_omega_from_ALPS(double_cell_matsubara_kspace_gf &green_result_matsubara, const alps::results_type<CTAUX>::type &results) const;

  // physics parameters
  const double beta;
  const double temperature;            // 1/beta
  const double u;                      // Hubbard U
  const int n_sites;                   // cluster sites
  const bool double_cell;              // AFM or CO double unit cell instead of the normal state

  // algorithm parameters
  int n_tau;                           // imaginary time points of G0
  double n_tau_plus_one;
  int n_matsubara;                     // Matsubara frequencies measured
  int N_meas;                          // sweeps between measurements
  int nflip;                           // spin-flip submatrix steps per sweep
  int start_slices;                    // auxiliary spins of the random initial configuration
  int max_orders;                      // length of the histogram of expansion orders
  unsigned long recompute_interval;    // sweeps between recomputations of N from scratch (adapted to the roundoff)
  bool first_recompute = true;          // the first update_from_zero computes M instead of checking N
  bool measure_time;                   // print timings (rank 0, first sweeps)

  double gamma;                        // cosh(gamma) = 1 + beta U n_sites/(2K)
  double K;                            // ctaux.K
  double almost_zero;                  // delta_t^2 below which delta_t counts as zero

  std::shared_ptr<ClusterTransformer> CT;

  cluster_itime_realspace_gf green0;   // G0(r1, r2, tau), as used by the updates
  cluster_matsubara_kspace_gf green0_matsubara_kspace;                  // G0(K, iw_n), normal state
  double_cell_matsubara_kspace_gf green0_matsubara_kspace_doublecell;   // G0(K, iw_n), double unit cell

  // the configuration
  std::vector<int> spins;              // auxiliary spins: -1 or 1, 0 for removed ones during a submatrix step
  std::vector<int> old_spins;          // auxiliary spins at the start of the submatrix step
  std::vector<double> times;
  std::vector<int> sites;
  double sign;
  unsigned int order;                  // expansion order

  // submatrix steps (Gull et al., PRB 83, 075122 (2011))
  int phani_kmax;                      // ctaux.KMAX: insertions, removals or flips per submatrix step
  int phani_maxins;                    // insertion attempts per step, kmax/2
  int phani_curins;                    // insertion attempts made in this step
  ctaux_blas::general_matrix<double> G_up, G_dn;               // the columns of G of the changed spins
  ctaux_blas::general_matrix<double> G_up_old_new, G_dn_old_new;
  ctaux_blas::matrix N_up, N_dn;             // N, G = N G0
  ctaux_blas::matrix M_up, M_dn;             // M = (e^V - 1) N
  ctaux_blas::vector s_up, s_dn, w_up, w_dn; // the new row and column of Gamma
  ctaux_blas::matrix Gamma_inv_up, Gamma_inv_dn;
  ctaux_blas::vector dinv_up, dinv_dn;       // D^{-1}
  double gamma_k_up, gamma_k_dn;
  double beta_up, beta_dn;
  std::vector<int> p_vec;              // the spins changed in this step

  std::vector<double> new_times;       // the spins proposed for insertion in this step
  std::vector<int> new_sites;
  std::vector<int> new_spins;
  ctaux_blas::general_matrix<double> green0_up_n_i, green0_dn_n_i;  // G0(tau_new - tau_i)
  ctaux_blas::general_matrix<double> green0_up_i_n, green0_dn_i_n;  // G0(tau_i - tau_new)
  ctaux_blas::matrix green0_up_n_n, green0_dn_n_n;                  // G0(tau_new - tau_new')
  ctaux_blas::general_matrix<double> R_tilde_up, R_tilde_dn;

  // scratch space of recompute_M for each spin, kept between steps so that it is not reallocated
  struct recompute_buffers {
    ctaux_blas::vector dinv_reordered;
    ctaux_blas::general_matrix<double> Gamma_inv_shuffled, Green_reshuffled, N_tilde, A_matrix, B_matrix;
    ctaux_blas::matrix N_final;
  };
  recompute_buffers recompute_up, recompute_dn;
  // scratch space of recompute_N_flip, shared by both spins
  ctaux_blas::general_matrix<double> flip_N_rows, flip_tmp;
  ctaux_blas::matrix flip_N0;

  // spin flips
  double S_tilde_up, S_tilde_dn;
  ctaux_blas::rsvector R_up, R_dn;
  ctaux_blas::rsvector Q_up, Q_dn;
  ctaux_blas::rsvector R_up_Gamma_inv_up, R_dn_Gamma_inv_dn;
  ctaux_blas::rsvector Gamma_inv_up_Q_up, Gamma_inv_dn_Q_dn;

  // exp(i K r) and exp(-i K r) at k + n_sites*r
  std::vector<std::complex<double> > exp_iksite;
  std::vector<std::complex<double> > exp_miksite;

  double exp_gamma, exp_mgamma, inv_expgammam1, inv_expmgammam1;

  // timings printed by rank 0
  system_clock::time_point update_start, update_end, meas_start;
  system_clock::time_point recomp_start, recomp_end;
  system_clock::time_point green0_start, r_start, sspin_start;
  std::chrono::duration<double, std::milli> update_duration{0.};
  std::chrono::duration<double, std::milli> green0_duration{0.};
  std::chrono::duration<double, std::milli> spinupdate_duration{0.};
  std::chrono::duration<double, std::milli> r_duration{0.};
  std::chrono::duration<double, std::milli> recomp_duration{0.};

  int mpi_rank;
  system_clock::time_point end_time;
  system_clock::time_point start_time;

  // two-particle measurement
  bool measure_fourpoint;              // ctaux.FOURPOINT_MEAS_TYPE = MEAS_SPIN_CHANNEL_VERTEX
  bool measure_ph, measure_pp;         // the channels of ctaux.FOURPOINT_CHANNELS
  int n_omega4;                        // fermionic frequencies -n_omega4, ..., n_omega4-1 of G4
  int n_omega4_bose;                   // bosonic frequencies -n_omega4_bose, ..., n_omega4_bose of G4
  int w4_range;                        // fermionic frequencies -w4_range, ..., w4_range-1 of g(K1 w1, K2 w2)
  int dimensionality;
  std::vector<std::vector<double> > momenta;      // cluster momenta
  std::vector<std::vector<int> > momenta_sum;     // index of K+K'
  std::vector<std::vector<int> > momenta_diff;    // index of K-K'
  std::vector<std::pair<int,int> > k_vectors_to_sample;
  std::vector<int> vertex_symmetry_map;           // (K, K', Q) at K*n^2+K'*n+Q to the representative of its class
  std::vector<int> vertex_multiplicity_map;       // size of the class of a representative, 0 for the others
  // scratch space of the two-particle measurement, kept between measurements
  twofreq_gf_type g_twofreq_up, g_twofreq_dn;
  std::vector<std::vector<std::complex<double> > > coeff_up, coeff_dn;
  std::vector<std::vector<std::vector<std::vector<std::complex<double> > > > > G4_ph_ud, G4_ph_uu, G4_pp_ud, G4_pp_uu;

  unsigned long sweeps;
  unsigned long total_sweeps;
  unsigned long thermalization_sweeps;
};

/// G(K, tau) of the double unit cell in real space (ctauxcluster.cpp)
cluster_itime_realspace_gf double_cell_into_real_space(const ClusterTransformer &CT, const double_cell_itime_kspace_gf &G);
/// attach to G the tail orders 1 to 3 that follow from the tail of G0 and the Hartree
/// terms of the interaction, for the measured densities on each site (ctauxcluster.cpp)
void attach_hartree_tail(cluster_matsubara_kspace_gf &G, const cluster_matsubara_kspace_gf &G0, double U,
                         const std::vector<double> &n_up, const std::vector<double> &n_dn);
void attach_hartree_tail(double_cell_matsubara_kspace_gf &G, const double_cell_matsubara_kspace_gf &G0, double U,
                         const std::vector<double> &n_up, const std::vector<double> &n_dn, const ClusterTransformer &CT);

std::string print_hr_time(const std::chrono::system_clock::time_point &t);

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
inline double CTAUX::compute_green_up_new_old(int i, int j){
  double expterm=((old_spins[j]==1)?exp_mgamma*inv_expmgammam1:exp_gamma*inv_expgammam1);
  return R_tilde_up(i,j)*expterm;
}
inline double CTAUX::compute_green_dn_new_old(int i, int j){
  double expterm=((old_spins[j]==1)?exp_gamma*inv_expgammam1:exp_mgamma*inv_expmgammam1);
  return R_tilde_dn(i,j)*expterm;
}

#endif
