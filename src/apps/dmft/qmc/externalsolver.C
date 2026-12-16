/*****************************************************************************
 *
 * ALPS DMFT Project
 *
 * Copyright (C) 2005 - 2010 by Emanuel Gull <gull@phys.columbia.edu>
 *                              Philipp Werner <werner@itp.phys.ethz.ch>,
 *                              Sebastian Fuchs <fuchs@theorie.physik.uni-goettingen.de>
 *                              Matthias Troyer <troyer@comp-phys.org>
 *
 *
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

/* $Id: externalsolver.C 360 2009-06-01 02:32:00Z gullc $ */

/// @file externalsolver.C
/// @brief implements the external solver
/// @sa ExternalSolver
#include <utility> // Boost.Math 1.76 includes this inside a namespace.
#include <boost/math/constants/constants.hpp>
#include "externalsolver.h"
#include <alps/utilities/fs/absolute.hpp>
#include "fouriertransform.h"
#include "U_matrix.h"
#include "retarded_interaction.h"
#include "bandstructure.h"
#include <cstdlib>
#include <fstream>
#include "boost/tuple/tuple.hpp"
#include "alps/parser/parser.h"
#include <alps/parameter_input.hpp>
#include "alps/utilities/vectorio.hpp"
#include "alps/utilities/temporary_filename.hpp"
#include "alps/numeric/isnan.hpp"
#include "alps/numeric/isinf.hpp"
#include <alps/utilities/os.hpp>

ExternalSolver::ExternalSolver(const std::filesystem::path& executable, const alps::Parameters& parms)
: exe_(alps::fs::absolute(executable,alps::bin_directory())),
  parms_(parms)
{
}


void print_green_itime(std::ostream &os, const itime_green_function_t &v, const double beta, const shape_t shape);

namespace {
/// K'(0+) of the retarded interaction (RET_INT_K, or cthyb.RET_INT_K), or 0.
/// The solvers shift U -> U - 2K'(0) and mu -> mu + K'(0), so half filling
/// is at an orbital energy sum_j U(f,j)/2 - FLAVORS K'(0).
double retarded_Kp0(const alps::input::dmft_parameters& input) {
  if (!input.ret_int_k)
    return 0.;
  return read_retarded_interaction(*input.ret_int_k, input.k_in_hdf5, input.n_tau).Kp[0];
}

/// The orbital energy of each flavor for the impurity solver: MU plus the
/// shift sum_j U(f,j)/2 - FLAVORS K'(0) of that flavor, which puts half
/// filling at MU = 0 for every flavor, minus or plus the field H. It says so
/// once per run.
std::vector<double> orbital_energies(const U_matrix& U, double Kp0, double mu, double h, unsigned n_orbital) {
  std::vector<double> energies(n_orbital);
  for (unsigned f = 0; f < n_orbital; ++f)
    energies[f] = mu + U.mu_shift(f) - n_orbital * Kp0 + (h == 0 ? 0. : (f % 2 ? h : -h));
  static bool reported = false;
  if (!reported) {
    reported = true;
    std::cout << "dmft: MU is measured from half filling: the impurity solver gets the orbital energy "
                 "MU + sum_j U(f,j)/2" << (Kp0 == 0 ? "" : " - FLAVORS K'(0)") << (h == 0 ? "" : " -+ H")
              << " for flavor f, so MU = 0 is half filling for every flavor";
    if (Kp0 != 0)
      std::cout << " (K'(0) = " << Kp0 << " of the retarded interaction)";
    std::cout << ". Orbital energies:";
    for (unsigned f = 0; f < n_orbital; ++f)
      std::cout << " " << energies[f];
    std::cout << std::endl;
  }
  return energies;
}
}

void prepare_parms_for_hybridization(alps::Parameters& p, const alps::input::dmft_parameters& input,
                                     const std::string& infile, alps::hdf5::archive& solver_input) {
  double mu=input.mu.value();
  U_matrix U(input);
  double h = input.h;
  unsigned n_orbital=input.flavors;
  const std::vector<double> mu_vector = orbital_energies(U, retarded_Kp0(input), mu, h, n_orbital);
  
  //changed convention in the hybridization solvers:
  if (input.n_matsubara>0) // not given in an imaginary-time loop that reads G0TAU_INPUT
    p["N_MATSUBARA"]=input.n_matsubara;
  p["N_TAU"]=input.n_tau;
  p["N_ORBITALS"]=input.flavors;
  p["DELTA_IN_HDF5"]=1;
  p["DELTA"]=infile;
  if (h==0 && U.uniform_mu_shift()) {
    p["MU"]=mu_vector[0];
  } else {
    p["MU_VECTOR"]=infile;
    p["MU_IN_HDF5"]=1;
    solver_input<<alps::make_pvp("/MUvector",mu_vector);
    p.erase("MU");
  }
  p["DMFT_FRAMEWORK"]=1;
}

// ct-hyb-segment reads the same /Delta as hybridization, but differs in its
// parameters: its own options carry a "cthyb." prefix, its sweeps are single
// updates rather than N_MEAS updates, it adds U/2 to MU, and it reads U,
// Uprime and cthyb.J (or a dense U_MATRIX). The interaction matrix and orbital
// energies of the DMFT loop are therefore passed explicitly, as /Umatrix and
// /MUvector in the input file.
void prepare_parms_for_cthyb_segment(alps::Parameters& p, const alps::input::dmft_parameters& input,
                                     const std::string& infile, alps::hdf5::archive& solver_input) {
  if (input.sweeps && !p.defined("cthyb.SWEEPS"))
    p["cthyb.SWEEPS"] = *input.sweeps * input.n_meas;
  if (input.thermalization && !p.defined("cthyb.THERMALIZATION"))
    p["cthyb.THERMALIZATION"] = *input.thermalization * input.n_meas;
  for (const std::string& option : alps::input::cthyb_segment_options()) {
    const std::string prefixed = "cthyb." + option;
    if (p.defined(option) && !p.defined(prefixed))
      p[prefixed] = p[option];
  }
  // As for hybridization, G(tau) is measured and Fourier transformed here with
  // the high-frequency tail; the measured G(i omega_n) is noisy at large n.
  if (!p.defined("cthyb.MEASURE_freq"))
    p["cthyb.MEASURE_freq"] = 0;
  const unsigned n_orbital = input.flavors;
  p["FLAVORS"] = input.flavors;
  const U_matrix U(input);
  std::vector<double> u_matrix(n_orbital * n_orbital);
  for (unsigned i = 0; i < n_orbital; ++i)
    for (unsigned j = 0; j < n_orbital; ++j)
      u_matrix[i * n_orbital + j] = U(i, j);
  solver_input << alps::make_pvp("/Umatrix", u_matrix);
  p["U_MATRIX"] = infile;
  p["UMATRIX_IN_HDF5"] = 1;

  const double mu = input.mu.value();
  const double h = input.h;
  const std::vector<double> mu_vector = orbital_energies(U, retarded_Kp0(input), mu, h, n_orbital);
  solver_input << alps::make_pvp("/MUvector", mu_vector);
  p["MU_VECTOR"] = infile;
  p["MU_IN_HDF5"] = 1;
  p.erase("MU");

  p["cthyb.DELTA"] = infile;
  p["cthyb.DELTA_IN_HDF5"] = 1;
  p["cthyb.DMFT_FRAMEWORK"] = 1;
}

void ExternalSolver::prepare_parms(alps::Parameters& p, const alps::input::dmft_parameters& input,
                                   const std::string& infile, alps::hdf5::archive& solver_input) const {
  if (exe_.filename() == "ct-hyb-segment")
    prepare_parms_for_cthyb_segment(p, input, infile, solver_input);
  else
    prepare_parms_for_hybridization(p, input, infile, solver_input);
}

ImpuritySolver::result_type ExternalSolver::solve(const itime_green_function_t& G0, const alps::input::dmft_parameters& parms)
{
  alps::Parameters p(parms_);
  p["H"]=parms.h;
  unsigned int n_tau=parms.n_tau;
  unsigned int n_site     =parms.sites;
  unsigned int n_orbital  =parms.flavors;
  //   BOOST_ASSERT(alps::is_master());
  std::string infile;
  std::string outfile; 
  if(parms.tmpname){
    infile=*parms.tmpname+std::string(".in.h5");
    outfile=*parms.tmpname+std::string(".out.h5");
  } else{
    infile= alps::temporary_filename("alps_external_solver_in_");
    outfile= alps::temporary_filename("alps_external_solver_out_");
  }
  p["INFILE"]=infile;
  p["OUTFILE"]=outfile;
  
  // write input file
  {
    alps::hdf5::archive solver_input(infile, "a");
    if(parms.sc_write_delta){
      //write \Delta(\tau)
      //note: G0 is the full G
      
      SemicircleBandstructure bethe_parm(parms);  // to get the second moment(s) of the band structure
      itime_green_function_t Delta_itime(n_tau+1, 1, n_orbital);
      bool AFM=parms.antiferromagnet;
      for (int f = 0; f < n_orbital; ++f) {
        int f_=AFM?(f%2==0?f+1:f-1):f;
        for (int i = 0; i <= n_tau; ++i) {
          Delta_itime(i, f) = bethe_parm.second_moment(f) * G0(i, f_);
        }
      }
      Delta_itime.write_hdf5(solver_input, "/Delta");
      std::ofstream Delta_itime_file("Delta_itime.dat"); print_green_itime(Delta_itime_file,Delta_itime, parms.beta, diagonal);
      
      prepare_parms(p,parms,infile,solver_input);
    } else {
      G0.write_hdf5(solver_input, "/G0");
    }
  }
  alps::write_parameter_file(infile, p);

  call(infile,outfile);
  
  // read the output
  itime_green_function_t g(n_tau+1, n_site, n_orbital);
  {
    alps::hdf5::archive ar(outfile, "r");
    g.read_hdf5(ar, "/G_tau");
  }
  std::filesystem::remove(outfile);
  return g;
}

MatsubaraImpuritySolver::result_type ExternalSolver::solve_omega(const matsubara_green_function_t& G0_omega, const alps::input::dmft_parameters& parms)
{
  alps::Parameters p(parms_);
  p["H"]=parms.h;
  unsigned int n_matsubara=parms.n_matsubara;
  unsigned int n_tau=parms.n_tau;
  unsigned int n_site     =parms.sites;
  unsigned int n_orbital  =parms.flavors;
  std::string infile;
  std::string outfile;
  if(parms.tmpname){
    infile=*parms.tmpname+std::string(".in.h5");
    outfile=*parms.tmpname+std::string(".out.h5");
  } else{
    infile= alps::temporary_filename("alps_external_solver_in_");
    outfile= alps::temporary_filename("alps_external_solver_out_");
  }
  p["INFILE"]=infile;
  p["OUTFILE"]=outfile;
  {
    alps::hdf5::archive solver_input(infile, "a");
    if(parms.sc_write_delta){
      //write Delta(i\omega_n) along with \Delta(\tau)
      
      double beta=parms.beta;
      double mu=parms.mu.value();
      double h = parms.h;
      FFunctionFourierTransformer Fourier(parms);
      matsubara_green_function_t Delta_matsubara(n_matsubara, 1, n_orbital);
      itime_green_function_t Delta_itime(n_tau+1, 1, n_orbital);
      for (int f = 0; f < n_orbital; ++f) {
        double hsign = f%2 ? h : -h;
        for (int i = 0; i < n_matsubara; ++i) {
          Delta_matsubara(i, f) = -1. / G0_omega(i, f) + (std::complex < double >(mu+hsign, (2. * i + 1) * boost::math::constants::pi<double>() / beta));
        }
      }
      Fourier.backward_ft(Delta_itime, Delta_matsubara);
      Delta_matsubara.write_hdf5(solver_input, "/Delta_omega");
      Delta_itime.write_hdf5(solver_input, "/Delta");
      std::ofstream Delta_matsubara_file("Im_delta_matsubara.dat"); print_imag_green_matsubara(Delta_matsubara_file, Delta_matsubara, beta, diagonal);
      std::ofstream Delta_itime_file("Delta_itime.dat"); print_green_itime(Delta_itime_file,Delta_itime, beta, diagonal);
      
      prepare_parms(p,parms,infile,solver_input);
    }
    G0_omega.write_hdf5(solver_input, "/G0");
  }
  // /G0 is a Matsubara Green's function, which solvers read only in DMFT mode
  p["DMFT_FRAMEWORK"]=1;
  alps::write_parameter_file(infile, p);

  call(infile,outfile);
  
  matsubara_green_function_t G_omega(n_matsubara, n_site, n_orbital);
  itime_green_function_t G_tau(n_tau+1, n_site, n_orbital);
  alps::hdf5::archive ar(outfile, "r");
  if (ar.is_group("G_omega")) {    
    G_omega.read_hdf5(ar, "/G_omega");
    G_tau.read_hdf5(ar, "/G_tau");
  } else { // Fourier: G_tau -> G_omega
    G_tau.read_hdf5(ar, "/G_tau");
    boost::shared_ptr < FourierTransformer > fourier_ptr;
    std::cout<<"converting ALPS parameters"<<std::endl;
    std::vector<double>n(n_orbital,0.);
    for(unsigned int u=0;u<n_orbital;u++){
      n[u]=-G_tau(n_tau,0,0,u);  // convention used in the selfconsistency: G(tau=beta^-,orbital)=-density(orbital); same on the output of hybridization solver
    }
    FourierTransformer::generate_transformer_U(parms, fourier_ptr, n);
    fourier_ptr->forward_ft(G_tau,G_omega);
  }
    
  //this is a safety check for impurity solvers.
  for(std::size_t i=0;i<n_orbital; ++i){
    for(std::size_t j=0;j<n_site;++j){
      for(std::size_t k=0;k<n_site;++k){
        for(std::size_t l=0;l<n_tau+1;++l){ 
          if(alps::numeric::isnan(G_tau(l,j,k,i)) || alps::numeric::isinf(G_tau(l,j,k,i))) {
            std::cerr<<"freq: "<<l<<" sites: "<<j<<" "<<k<<" spin: "<<i<<std::endl;
            std::cerr<<G_tau(l,j,k,i)<<" "<<std::endl;
            throw std::runtime_error("returned imag time Green's function contains nan or inf.");
          }
        }
        for(std::size_t l=0;l<n_matsubara;++l){ 
          if(alps::numeric::isnan(G_omega(l,j,k,i).real()) || alps::numeric::isnan(G_omega(l,j,k,i).imag())|| alps::numeric::isinf(G_omega(l,j,k,i).real()) || alps::numeric::isinf(G_omega(l,j,k,i).imag())) {
            std::cerr<<"freq: "<<l<<" sites: "<<j<<" "<<k<<" spin: "<<i<<std::endl;
            std::cerr<<G_omega(l,j,k,i).real()<<" "<<G_omega(l,j,k,i).imag()<<std::endl;
            throw std::runtime_error("returned freq Green's function contains nan or inf.");
          }
        }
      }
    }
  }
  std::filesystem::remove(outfile);
  return std::make_pair(G_omega, G_tau);
}


void ExternalSolver::call(std::string const& infile, std::string const& outfile)
{
  
  // call the external solver program
  std::string command = "\""+exe_.string() + "\" " + infile + " " + outfile; 
  //the line above won't work if the exe string has spaces in it.
  //we need to use quotes if it has spaces - where does it not work?
  std::cerr << "Calling external solver " << exe_.string() << " as: "<<command<<std::endl;
  int result = std::system(command.c_str());
  if (result)
    boost::throw_exception(std::runtime_error("System error code " +boost::lexical_cast<std::string>(result) + " encountered when executing command:\n"+command));
  
  std::filesystem::remove(infile);
  
  if (!std::filesystem::exists(outfile))
    boost::throw_exception(std::runtime_error("The external impurity solver failed to write the output file named " + outfile));
}
