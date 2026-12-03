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
#include "cluster.h"

using namespace boost::numeric::operators;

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
        CTAUX::define_parameters(parms);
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
  alps::parameters_type<CTAUX>::type parms(argc, (const char**)argv);
  CTAUX::define_parameters(parms);
  if(parms["sc.NAMBU"].as<bool>()){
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
    alps::print_citations(std::cout, "ctaux");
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

    sim.evaluate_results(results, parms, parms["solver.OUTFILE_H5GF"].as<std::string>());
  }
#ifdef ALPS_HAVE_MPI
  comm.barrier();
#endif
}


void CTAUX::evaluate_results(const alps::results_type<CTAUX>::type &results, const alps::params &p, const std::string &outfile_name){
  ///////////////here comes the evaluation of the Green's function
  std::cout<<"computing G(omega) and G(tau)"<<std::endl;

  //define the GF in the format in which they are measured and in which they are passed on to the SC condition
  cluster_matsubara_kspace_gf green_result_matsubara_meas(green0_matsubara_kspace);
  cluster_itime_kspace_gf     green_result_itime_meas    (alps::gf::itime_k_sigma_gf(alps::gf::itime_mesh(beta, n_tau_plus_one), CT->momentum_mesh(), alps::gf::index_mesh(2)));


  std::cout<<"getting measurements."<<std::endl;
  // get measurements
  double sign  =results["Sign"].mean<double>();
  std::cout << "Average sign = " << sign << std::endl;

  if (!antiferromagnetic) {
    for (alps::gf::momentum_index k(0); k < n_sites; ++k) {
      std::stringstream G_up_re_name, G_up_im_name;
      std::stringstream G_down_re_name, G_down_im_name;
      G_up_re_name << "G_omega_up_re" << k();
      G_up_im_name << "G_omega_up_im" << k();
      G_down_re_name << "G_omega_down_re" << k();
      G_down_im_name << "G_omega_down_im" << k();
      std::vector<double> G_up_re_mean = (results[G_up_re_name.str()] / results["Sign"]).mean<std::vector<double> >();
      std::vector<double> G_up_im_mean = (results[G_up_im_name.str()] / results["Sign"]).mean<std::vector<double> >();
      std::vector<double> G_up_re_error = (results[G_up_re_name.str()] / results["Sign"]).error<std::vector<double> >();
      std::vector<double> G_up_im_error = (results[G_up_im_name.str()] / results["Sign"]).error<std::vector<double> >();
      std::vector<double> G_down_re_mean = (results[G_down_re_name.str()] / results["Sign"]).mean<std::vector<double> >();
      std::vector<double> G_down_im_mean = (results[G_down_im_name.str()] / results["Sign"]).mean<std::vector<double> >();
      std::vector<double> G_down_re_error = (results[G_down_re_name.str()] / results["Sign"]).error<std::vector<double> >();
      std::vector<double> G_down_im_error = (results[G_down_im_name.str()] / results["Sign"]).error<std::vector<double> >();
      for (alps::gf::matsubara_index i(0); i < n_omega_meas; ++i) {
        green_result_matsubara_meas(i, k, alps::gf::index(0)) = std::complex<double>(G_up_re_mean[i()], G_up_im_mean[i()]);
        green_result_matsubara_meas(i, k, alps::gf::index(1)) = std::complex<double>(G_down_re_mean[i()], G_down_im_mean[i()]);
      }
    }


    std::vector<double> density_up = (results["density_up"] / results["Sign"]).mean<std::vector<double> >();
    std::vector<double> density_down = (results["density_down"] / results["Sign"]).mean<std::vector<double> >();
    std::vector<double> densities(2, 0.);
    for (unsigned i = 0; i < density_up.size(); ++i) {
      densities[0] += density_up[i];
    }
    densities[0] /= density_up.size();
    for (unsigned i = 0; i < density_down.size(); ++i) {
      densities[1] += density_down[i];
    }
    densities[1] /= density_down.size();
    std::cout << "Solver:densities=" << densities[0] << " " << densities[1] << std::endl;
    attach_hartree_tail(green_result_matsubara_meas, green0_matsubara_kspace, u, density_up, density_down);

    alps::gf::fourier_frequency_to_time(green_result_matsubara_meas, green_result_itime_meas);

    //here we need to write the hdf5 file for the framework
    {
      alps::hdf5::archive ar(outfile_name, "w");
      green_result_matsubara_meas.save(ar, "/G_omega");
      green_result_itime_meas.save(ar, "/G_tau");
    }
  } else {
      double_cell_itime_kspace_gf green_result_tau(alps::gf::itime_k_sigma1_sigma2_gf(alps::gf::itime_mesh(beta, n_tau+1), CT ->momentum_mesh(), alps::gf::index_mesh(2), alps::gf::index_mesh(2)));
      double_cell_matsubara_kspace_gf green_result_matsubara(green0_matsubara_kspace_doublecell);
      compute_double_cell_G_omega_from_ALPS(green_result_matsubara, results);

      std::vector<double> density_up=(results["density_up"  ]/results["Sign"]).mean <std::vector<double> >();
      std::vector<double> density_down=(results["density_down"]/results["Sign"]).mean <std::vector<double> >();
      std::vector<double> densities(2, 0.);
      for (unsigned i=0; i<density_up.size(); ++i) {
        densities[0] += density_up[i];
      }
      densities[0] /= density_up.size();
      for (unsigned i=0; i<density_down.size(); ++i) {
        densities[1] += density_down[i];
      }
      densities[1] /= density_down.size();
      attach_hartree_tail(green_result_matsubara, green0_matsubara_kspace_doublecell, u, density_up, density_down, *CT);

      alps::gf::fourier_frequency_to_time(green_result_matsubara, green_result_tau);
      alps::hdf5::archive ar_out(outfile_name, "w");
      green_result_matsubara.save(ar_out, "/G_omega");
      green_result_tau.save(ar_out, "/G_tau");
  }
}

void CTAUX::compute_double_cell_G_omega_from_ALPS(double_cell_matsubara_kspace_gf &green_result_matsubara, const alps::results_type<CTAUX>::type &results) const{
  for(unsigned k=0;k<n_sites;k+=2){
    for(int spin=0;spin<2;++spin){
      std::stringstream G_K_K_re_name, G_K_K_im_name;
      std::stringstream G_K_Q_re_name, G_K_Q_im_name;
      std::stringstream G_Q_K_re_name, G_Q_K_im_name;
      std::stringstream G_Q_Q_re_name, G_Q_Q_im_name;
      G_K_K_re_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_re_K_K"<<k;
      G_K_K_im_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_im_K_K"<<k;
      G_K_Q_re_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_re_K_Q"<<k;
      G_K_Q_im_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_im_K_Q"<<k;
      G_Q_K_re_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_re_Q_K"<<k;
      G_Q_K_im_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_im_Q_K"<<k;
      G_Q_Q_re_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_re_Q_Q"<<k;
      G_Q_Q_im_name<<"G_omega_"<<(spin==0?"up":"dn")<<"_im_Q_Q"<<k;
      std::vector<double> G_K_K_re_mean  =(results[G_K_K_re_name.str()]/results["Sign"]).mean<std::vector<double> >();
      std::vector<double> G_K_K_im_mean  =(results[G_K_K_im_name.str()]/results["Sign"]).mean<std::vector<double> >();
      std::vector<double> G_K_Q_re_mean  =(results[G_K_Q_re_name.str()]/results["Sign"]).mean<std::vector<double> >();
      std::vector<double> G_K_Q_im_mean  =(results[G_K_Q_im_name.str()]/results["Sign"]).mean<std::vector<double> >();
      std::vector<double> G_Q_K_re_mean  =(results[G_Q_K_re_name.str()]/results["Sign"]).mean<std::vector<double> >();
      std::vector<double> G_Q_K_im_mean  =(results[G_Q_K_im_name.str()]/results["Sign"]).mean<std::vector<double> >();
      std::vector<double> G_Q_Q_re_mean  =(results[G_Q_Q_re_name.str()]/results["Sign"]).mean<std::vector<double> >();
      std::vector<double> G_Q_Q_im_mean  =(results[G_Q_Q_im_name.str()]/results["Sign"]).mean<std::vector<double> >();
      for(unsigned i=0;i<n_omega_meas;++i){
        green_result_matsubara(alps::gf::matsubara_index(i),alps::gf::momentum_index(k  ),alps::gf::index(0),alps::gf::index(spin))=std::complex<double>(G_K_K_re_mean[i], G_K_K_im_mean[i]);
        green_result_matsubara(alps::gf::matsubara_index(i),alps::gf::momentum_index(k  ),alps::gf::index(1),alps::gf::index(spin))=std::complex<double>(G_K_Q_re_mean[i], G_K_Q_im_mean[i]);
        green_result_matsubara(alps::gf::matsubara_index(i),alps::gf::momentum_index(k+1),alps::gf::index(0),alps::gf::index(spin))=std::complex<double>(G_Q_K_re_mean[i], G_Q_K_im_mean[i]);
        green_result_matsubara(alps::gf::matsubara_index(i),alps::gf::momentum_index(k+1),alps::gf::index(1),alps::gf::index(spin))=std::complex<double>(G_Q_Q_re_mean[i], G_Q_Q_im_mean[i]);
      }
    }
  }

  std::ofstream g_omega_file("g_omega_doublecell.dat"); g_omega_file<<std::setprecision(14);
  g_omega_file<<green_result_matsubara;
}

