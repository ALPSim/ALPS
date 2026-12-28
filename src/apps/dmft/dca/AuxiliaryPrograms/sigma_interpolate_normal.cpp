// Copyright (C) 2005-2026 by Emanuel Gull
// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

#include<iostream>
#include<fstream>
#include<stdexcept>
#include<vector>
#include<complex>
#include<cmath>
#include<cstdlib>



#include "cluster.h"
#include "sigma_interpolation.h"


void define_parameters_commandline(alps::params &p){
  p.define<std::string>("pfile_old", "old parameter file");
  p.define<std::string>("pfile_new", "new parameter file");
  p.define<std::string>("sigma", "self energy file (in GFTools hdf5 format)");
  p.define<std::string>("path", "/Sigma","hdf5 path to self energy");
  p.define<std::string>("g0", "hdf5 path to the G0 obtained with the interpolated self-energy");
}
alps::input::dca_cluster_parameters read_pfile(const std::string &file){
  alps::params p(file);
  alps::input::define_dca_selfconsistency_parameters(p);
  alps::input::define_dca_cluster_parameters(p);
  // this tool works in the normal state, whatever the file says
  p["sc.NAMBU"]=false;
  p["dca.CO_SELFCONSISTENCY"]=false;
  return alps::input::read_dca_cluster_parameters(p);
}

void run(int argc, char **argv){
  alps::params p(argc, (const char**)argv);
  define_parameters_commandline(p);
  if (p.help_requested(std::cout)) {
    exit(0);
  }

  //parse parameters: open old and new parameter file
  const alps::input::dca_cluster_parameters parms_old=read_pfile(p["pfile_old"].as<std::string>());
  const alps::input::dca_cluster_parameters parms_new=read_pfile(p["pfile_new"].as<std::string>());
  // the Green's functions here have 2 flavors (2x2 in Nambu space) (#471)
  for (const alps::input::dca_cluster_parameters* parms : {&parms_old, &parms_new})
    if (parms->flavors != 2)
      throw std::invalid_argument("FLAVORS = " + std::to_string(parms->flavors)
                                  + ": the self-energy interpolation works for FLAVORS = 2.");
  
  //general error check
  double beta_old=parms_old.beta;
  double mu_old=parms_old.mu;
  double nsites_old=parms_old.sites;
  int nfreq_old = parms_old.n_matsubara;
  
  double beta_new=parms_new.beta;
  double mu_new=parms_new.mu;
  int nfreq_new=parms_new.n_matsubara;
  double nsites_new=parms_new.sites;
  
  std::cout<<"main parameters: "<<std::endl;
  std::cout<<"new beta: "<<beta_new<<"(old: "<<beta_old<<")"<<std::endl;
  std::cout<<"new mu: "<<mu_new<<"(old: "<<mu_old<<")"<<std::endl;

  //create old and new cluster transformers
  NormalStateClusterTransformer CT_old(parms_old);
  NormalStateClusterTransformer CT_new(parms_new);
  
  //definition of Green's functions
  cluster_matsubara_kspace_gf selfenergy_orig(alps::gf::omega_k_sigma_gf(alps::gf::matsubara_positive_mesh(beta_old,nfreq_old),CT_old.momentum_mesh(), alps::gf::index_mesh(2)));
  cluster_matsubara_kspace_gf selfenergy_kspace_interp(alps::gf::omega_k_sigma_gf(alps::gf::matsubara_positive_mesh(beta_old,nfreq_old),CT_new.momentum_mesh(), alps::gf::index_mesh(2)));
  cluster_matsubara_kspace_gf selfenergy_new(alps::gf::omega_k_sigma_gf(alps::gf::matsubara_positive_mesh(beta_new,nfreq_new),CT_new.momentum_mesh(), alps::gf::index_mesh(2)));
  cluster_matsubara_kspace_gf green_new(alps::gf::omega_k_sigma_gf(alps::gf::matsubara_positive_mesh(beta_new,nfreq_new),CT_new.momentum_mesh(), alps::gf::index_mesh(2)));
  cluster_matsubara_kspace_gf green0_new(alps::gf::omega_k_sigma_gf(alps::gf::matsubara_positive_mesh(beta_new,nfreq_new),CT_new.momentum_mesh(), alps::gf::index_mesh(2)));
  
  //open and read in self-energy; load() takes the meshes from the file
  const cluster_matsubara_kspace_gf expected_meshes(selfenergy_orig);
  {
    alps::hdf5::archive ar(p["sigma"].as<std::string>());
    selfenergy_orig.load(ar, p["path"].as<std::string>());
    std::ofstream s_file("sigma_orig.dat"); s_file<<selfenergy_orig;
  }
  
  //interpolate cluster geometry in k-space
  std::string cluster_name_new=parms_new.lattice;
  std::string cluster_name_old=parms_old.lattice;
  if(cluster_name_new != cluster_name_old){
    throw std::invalid_argument("you are trying to interpolate different clusters. Please reimplement using gftools");
  }
  selfenergy_kspace_interp=selfenergy_orig;
  
  //interpolate for new temperature
  // The self-energy is given on the old frequencies and wanted on the new ones.
  if(selfenergy_orig.mesh1().extent()!=nfreq_old)
    throw std::invalid_argument("the self-energy has "+std::to_string(selfenergy_orig.mesh1().extent())
                                +" Matsubara frequencies, but NMATSUBARA of the old parameter file is "
                                +std::to_string(nfreq_old));
  if(std::abs(selfenergy_orig.mesh1().beta()-beta_old)>1e-10*beta_old)
    throw std::invalid_argument("the self-energy is given at beta="+std::to_string(selfenergy_orig.mesh1().beta())
                                +", but BETA of the old parameter file is "+std::to_string(beta_old));
  if(selfenergy_orig.mesh1().statistics()!=alps::gf::statistics::FERMIONIC)
    throw std::invalid_argument(p["sigma"].as<std::string>()+": the self-energy is not on fermionic Matsubara frequencies.");
  // the momenta of the old cluster and 2 flavors (#471); beta and the
  // frequencies are checked above, beta only to a relative 1e-10
  if(!(selfenergy_orig.mesh2()==expected_meshes.mesh2() && selfenergy_orig.mesh3()==expected_meshes.mesh3()))
    throw std::invalid_argument(p["sigma"].as<std::string>()+": the self-energy is not on the momenta of the old cluster"
                                " (dca.LATTICE of the old parameter file) with 2 flavors.");
  std::vector<double> matsubara_freqs_old(nfreq_old);
  std::vector<double> matsubara_freqs_new(nfreq_new);
  for(int i=0;i<nfreq_old;++i) matsubara_freqs_old[i]=(2.*i+1)*M_PI/beta_old;
  for(int i=0;i<nfreq_new;++i) matsubara_freqs_new[i]=(2.*i+1)*M_PI/beta_new;

  for(alps::gf::momentum_index j(0);j<nsites_new;++j){
    for(alps::gf::index flavor(0);flavor<2;++flavor){
      std::vector<double> sigma_real(nfreq_old);
      std::vector<double> sigma_imag(nfreq_old);
      for(alps::gf::matsubara_index i(0);i<nfreq_old;++i){
        sigma_real[i()]=selfenergy_kspace_interp(i,j,flavor).real();
        sigma_imag[i()]=selfenergy_kspace_interp(i,j,flavor).imag();
      }
      std::cout<<"interpolating vector of size: "<<sigma_real.size()<<std::endl;
      std::vector<double> sigma_real_interp=sigma_interpolation::interpolate(matsubara_freqs_old, sigma_real, matsubara_freqs_new, false);
      std::vector<double> sigma_imag_interp=sigma_interpolation::interpolate(matsubara_freqs_old, sigma_imag, matsubara_freqs_new, true);
      for (alps::gf::matsubara_index i(0); i<nfreq_new; ++i){
        selfenergy_new(i,j,flavor) = std::complex<double>(sigma_real_interp[i()], sigma_imag_interp[i()]);
      }
    }
  }
  //compute the self consistency: G0 from the interpolated sigma
  {
    std::ofstream s_file("sigma_in.dat"); s_file<<selfenergy_new;
  }
  std::cout<<"...running self-consistency..."<<std::endl;
  CT_new.matsubara_k_sum(green_new, selfenergy_new);
  CT_new.dyson_get_green0(green0_new, selfenergy_new, green_new);
 
  { 
    std::string filename_new=p["g0"];
    alps::hdf5::archive ar(filename_new, alps::hdf5::archive::WRITE);
    green0_new    .save(ar, "/G0");
    green_new     .save(ar, "/G");
    selfenergy_new.save(ar, "/Sigma");
  }
}


int main(int argc, char **argv){
  try {
    run(argc, argv);
    return 0;
  } catch (const std::exception& e) {
    std::cerr << argv[0] << ": " << e.what() << std::endl;
    return 1;
  }
}
