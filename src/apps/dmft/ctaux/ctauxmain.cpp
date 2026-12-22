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

/// @file ctauxmain.cpp
/// @brief the ctaux program, and the evaluation of the results

#include <exception>
#include <iostream>

#include "alps/config.hpp"
#include "alps/cli.hpp"
#include "alps/utilities/citations.hpp"
#include "alps/hdf5.hpp"
#include "alps/accumulators.hpp"
#include "alps/mc/api.hpp"
#include "alps/utilities/signal.hpp"
#ifdef ALPS_HAVE_MPI
#include "alps/mc/mpiadapter.hpp"
#endif

#include "ctauxsim.h"
#include "ctauxnames.h"

#ifdef ALPS_HAVE_MPI
typedef alps::mcmpiadapter<CTAUX> sim_type;
#else
typedef CTAUX sim_type;
#endif

int main(int argc, char *argv[]) {
  // --help, --license and --citations need no parameter file.
  if (alps::handle_cli_information(argc, argv, "ctaux", [] {
        alps::params parms;
        parms.description("ctaux: CT-AUX cluster impurity solver with submatrix updates, run by dca.\n"
                          "usage: ctaux <parameter file> [--NAME=value ...]");
        alps::input::define_ctaux_parameters(parms);
        parms.print_help(std::cout);
      }))
    return 0;
#ifdef ALPS_HAVE_MPI
  alps::mpi::environment env(argc, argv);
  alps::mpi::communicator comm;
  const int rank=comm.rank();
#else
  const int rank=0;
#endif
  // ctaux's own checks throw; report them and exit with an error instead of
  // ending in std::terminate. Under MPI one failing rank aborts the run, so the
  // others do not wait for it in collect_results.
  try {
    alps::parameters_type<CTAUX>::type parms(argc, (const char**)argv);
    alps::input::define_ctaux_parameters(parms);
    const alps::input::ctaux_parameters input=alps::input::read_ctaux_parameters(parms);
    if(input.cluster.nambu){
      if(rank==0)
        std::cerr<<"ctaux solves the normal state and the AFM and CO double unit cell; it has no Nambu (sc.NAMBU) solver."<<std::endl;
      return 1;
    }
    if(rank==0){
      std::cout << "#################################################"<<std::endl;
      std::cout << "### ALPS CT-AUX cluster impurity solver       ###"<<std::endl;
      std::cout << "### Copyright Emanuel Gull, 2009 - 2026       ###"<<std::endl;
      std::cout << "### Licensed under the MIT license            ###"<<std::endl;
      std::cout << "#################################################"<<std::endl;
      alps::print_citations(std::cout, CTAUX::citation_component(input));
      std::cout<<"the parameters are: "<<parms<<std::endl;
    }
#ifdef ALPS_HAVE_MPI
    sim_type sim(parms, comm);
    if(rank==0)
      std::cout<<"running on "<<comm.size()<<" MPI ranks"<<std::endl;
#else
    sim_type sim(parms, rank);
#endif
    // Each rank runs until it has done its ctaux.SWEEPS measurement sweeps, has run
    // for MAX_TIME seconds, or receives a signal. The checks are local to the rank,
    // so a rank that finishes does not wait for the others until the results are
    // collected. (The run loop of alps::mcmpiadapter checks completion only on a
    // wall-clock schedule, so it ran many more sweeps than requested.)
    {
      alps::signal signals;
      while(sim.CTAUX::fraction_completed()<1. && !sim.time_is_up() && signals.empty()){
        sim.update();
        sim.measure();
      }
      if(rank==0)
        std::cout<<"rank 0 stopped after "<<sim.sweeps_done()<<" sweeps"
                 <<(sim.CTAUX::fraction_completed()>=1.?"":(signals.empty()?" (MAX_TIME reached)":" (signal received)"))<<std::endl;
    }
    alps::results_type<CTAUX>::type results = alps::collect_results(sim);

    if(rank==0)
    {
      alps::hdf5::archive ar("sim.h5","w");
      ar << alps::make_pvp("/parameters", parms);
      ar << alps::make_pvp("/simulation/results", results);

      sim.evaluate_results(results, input.outfile);
    }
#ifdef ALPS_HAVE_MPI
    comm.barrier();
#endif
  } catch (const std::exception &e) {
    std::cerr<<"ctaux: error on rank "<<rank<<": "<<e.what()<<std::endl;
#ifdef ALPS_HAVE_MPI
    if(comm.size()>1) alps::mpi::environment::abort(1);
#endif
    return 1;
  }
  return 0;
}

void CTAUX::evaluate_results(const alps::results_type<CTAUX>::type &results, const std::string &outfile_name){
  std::cout<<"computing G(omega) and G(tau)"<<std::endl;
  std::cout<<"getting measurements."<<std::endl;
  double sign=results["Sign"].mean<double>();
  std::cout << "Average sign = " << sign << std::endl;

  std::vector<double> density_up=(results["density_up"]/results["Sign"]).mean<std::vector<double> >();
  std::vector<double> density_down=(results["density_down"]/results["Sign"]).mean<std::vector<double> >();

  if (!double_cell) {
    cluster_matsubara_kspace_gf green_result_matsubara(green0_matsubara_kspace);
    cluster_itime_kspace_gf green_result_itime(alps::gf::itime_k_sigma_gf(alps::gf::itime_mesh(beta, n_tau_plus_one), CT->momentum_mesh(), alps::gf::index_mesh(2)));
    for (alps::gf::momentum_index k(0); k < n_sites; ++k) {
      for (int spin=0; spin<2; ++spin) {
        std::vector<double> G_re=(results[ctaux_names::G_omega(spin, "re", k())]/results["Sign"]).mean<std::vector<double> >();
        std::vector<double> G_im=(results[ctaux_names::G_omega(spin, "im", k())]/results["Sign"]).mean<std::vector<double> >();
        for (alps::gf::matsubara_index i(0); i < n_matsubara; ++i)
          green_result_matsubara(i, k, alps::gf::index(spin)) = std::complex<double>(G_re[i()], G_im[i()]);
      }
    }

    double densities[2]={0., 0.};
    for (unsigned i = 0; i < density_up.size(); ++i) densities[0] += density_up[i];
    densities[0] /= density_up.size();
    for (unsigned i = 0; i < density_down.size(); ++i) densities[1] += density_down[i];
    densities[1] /= density_down.size();
    std::cout << "Solver:densities=" << densities[0] << " " << densities[1] << std::endl;

    attach_hartree_tail(green_result_matsubara, green0_matsubara_kspace, u, density_up, density_down);
    alps::gf::fourier_frequency_to_time(green_result_matsubara, green_result_itime);
    alps::hdf5::archive ar(outfile_name, "w");
    green_result_matsubara.save(ar, "/G_omega");
    green_result_itime.save(ar, "/G_tau");
  } else {
    double_cell_matsubara_kspace_gf green_result_matsubara(green0_matsubara_kspace_doublecell);
    double_cell_itime_kspace_gf green_result_itime(alps::gf::itime_k_sigma1_sigma2_gf(alps::gf::itime_mesh(beta, n_tau+1), CT->momentum_mesh(), alps::gf::index_mesh(2), alps::gf::index_mesh(2)));
    compute_double_cell_G_omega_from_ALPS(green_result_matsubara, results);
    attach_hartree_tail(green_result_matsubara, green0_matsubara_kspace_doublecell, u, density_up, density_down, *CT);
    alps::gf::fourier_frequency_to_time(green_result_matsubara, green_result_itime);
    alps::hdf5::archive ar(outfile_name, "w");
    green_result_matsubara.save(ar, "/G_omega");
    green_result_itime.save(ar, "/G_tau");
  }
}

/// G(K, iw_n) of the double unit cell: the 2x2 blocks (K, Q=K+(pi,pi)) are stored at
/// the momenta K (first index 0: K_K, 1: K_Q) and K+1 (0: Q_K, 1: Q_Q).
void CTAUX::compute_double_cell_G_omega_from_ALPS(double_cell_matsubara_kspace_gf &green_result_matsubara, const alps::results_type<CTAUX>::type &results) const{
  for(int k=0;k<n_sites;k+=2){
    for(int spin=0;spin<2;++spin){
      for(int b=0;b<4;++b){
        const char *block=ctaux_names::blocks[b];
        std::vector<double> G_re=(results[ctaux_names::G_omega_block(spin, "re", block, k)]/results["Sign"]).mean<std::vector<double> >();
        std::vector<double> G_im=(results[ctaux_names::G_omega_block(spin, "im", block, k)]/results["Sign"]).mean<std::vector<double> >();
        for(int i=0;i<n_matsubara;++i){
          green_result_matsubara(alps::gf::matsubara_index(i),alps::gf::momentum_index(k+b/2),alps::gf::index(b%2),alps::gf::index(spin))=std::complex<double>(G_re[i], G_im[i]);
        }
      }
    }
  }
}
