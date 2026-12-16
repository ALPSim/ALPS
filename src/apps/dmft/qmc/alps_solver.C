/*****************************************************************************
 *
 * ALPS DMFT Project
 *
 * Copyright (C) 2005 - 2009 by Emanuel Gull <gull@phys.columbia.edu>
 *                              Philipp Werner <werner@itp.phys.ethz.ch>,
 *                              Sebastian Fuchs <fuchs@theorie.physik.uni-goettingen.de>
 *                              Matthias Troyer <troyer@comp-phys.org>
 *
 *
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

/* $Id: alps_solver.C 342 2009-01-28 22:31:54Z fuchs $ */

#include "alps_solver.h"
#include "xml.h"
#include "types.h"
#include <boost/assert.hpp>
#include <alps/osiris/comm.h>
#include <alps/parameter_input.hpp>
#include <alps/scheduler/options.h>
#include <vector>
#include <utility>
#include <sstream>

#define DEFAULT_CHECK_TIME 300

alps::ImpuritySolver::ImpuritySolver(const scheduler::Factory& factory, const Parameters& parms,
                                     const std::string& basename, int max_time_in_seconds, int argc, char** argv)
  : parms_(parms), basename_(basename)
{
#ifdef ALPS_HAVE_MPI
	comm_init(argc,argv, true);
#else
	comm_init(argc,argv, false);
#endif
	if(is_master()){
    alps::scheduler::NoJobfileOptions opt(1,argv);
    unsigned int max_time = max_time_in_seconds;
    if (max_time < DEFAULT_CHECK_TIME) { opt.checkpoint_time=max_time; opt.max_check_time=max_time; opt.min_check_time=max_time; }
    else {
      unsigned int checks = (max_time + DEFAULT_CHECK_TIME - 1) / DEFAULT_CHECK_TIME;
      opt.checkpoint_time=(max_time+checks-1)/checks;
      opt.max_check_time=opt.checkpoint_time; opt.min_check_time=opt.checkpoint_time; 
    }
    master_scheduler = new alps::scheduler::SingleScheduler(opt,factory);
	} else{ //a slave lives for many iterations...
    alps::scheduler::NoJobfileOptions opt(1,argv);
    alps::scheduler::Scheduler *slave_scheduler = new alps::scheduler::Scheduler(opt,factory);
    slave_scheduler->run();
    delete slave_scheduler;
    comm_exit();
    exit(0);
	}
}


alps::ImpuritySolver::~ImpuritySolver()
{
  scheduler::stop_single();
}


int alps::ImpuritySolver::solve_it(Parameters const& p)
{
  if (is_master())
  {
    master_scheduler->create_task(p);
    return master_scheduler->run();
  }
  else{
    std::cerr<<"a slave should never reach this section."<<std::endl;
    abort();
  }
}


itime_green_function_t  alps::ImpuritySolver::solve(const itime_green_function_t & G0, const input::dmft_parameters& p)
{
  BOOST_ASSERT(is_master());
  
  alps::Parameters parms(parms_);
  parms["H"]=p.h;
  //std::filesystem::remove(basename_+".h5");
  alps::write_parameter_file(basename_+".h5", parms);
  
  std::ostringstream G0_text;
  alps::oxstream G0_xml(G0_text);
  write_itime(G0_xml,G0);
  parms["G0"] = G0_text.str();
  
  int res=solve_it(parms);
  //std::filesystem::remove(basename_+".h5");
  if (res)
    boost::throw_exception(
                           std::runtime_error(" solver finished with nonzero exit code"));
  
  // now extract the resuls
  itime_green_function_t G = 
  dynamic_cast<ImpurityTask*>(get_task())->get_result();
  
  clear(); // destroy the simulation
  return G;
}

std::pair<matsubara_green_function_t, itime_green_function_t>
alps::ImpuritySolver::solve_omega(const matsubara_green_function_t& G0_omega, const input::dmft_parameters& p)
{
  parms_["H"]=p.h;
  return solve_omega(G0_omega);
}

std::pair<matsubara_green_function_t, itime_green_function_t>
alps::ImpuritySolver::solve_omega(const matsubara_green_function_t& G0_omega)
{
  BOOST_ASSERT(is_master());
  alps::Parameters parms(parms_);
  
  //std::filesystem::remove(basename_+".h5");
  alps::write_parameter_file(basename_+".h5", parms);
  
  std::ostringstream G0_omega_text;
  alps::oxstream G0_omega_xml(G0_omega_text);
  
  write_freq(G0_omega_xml,G0_omega);
  parms["G0(omega)"] = G0_omega_text.str();
  int res=solve_it(parms);
  //std::filesystem::remove(basename_+".h5");
  if (res)
    boost::throw_exception(
                           std::runtime_error(" solver finished with nonzero exit code"));
  
  std::pair<matsubara_green_function_t, itime_green_function_t> G = 
  dynamic_cast<MatsubaraImpurityTask*>(get_task())
  ->get_result();
  clear(); // destroy the simulation
  return G;
  
}



