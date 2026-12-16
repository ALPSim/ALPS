// Copyright (C) 2026 ALPS collaboration. SPDX-License-Identifier: MIT
//
// Library entry point of the segment-picture CT-HYB solver, shared by the
// ct-hyb-segment program, the Python binding and the tests.
#include <alps/solvers.hpp>
#include "hyb.hpp"
#include "hybevaluate.hpp"
#include <alps/utilities/signal.hpp>
#include <alps/utilities/copyright.hpp>
#include <ctime>
#include <iostream>
#include <stdexcept>
#ifdef ALPS_HAVE_MPI
#include <alps/mc/mpiadapter.hpp>
#endif

namespace cthyb_segment {
int global_mpi_rank;
}

namespace {
using namespace cthyb_segment;
#ifdef ALPS_HAVE_MPI
using sim_type = alps::mcmpiadapter<hybridization>;
#else
using sim_type = hybridization;
#endif

//stops the simulation if time > end_time or if signals received.
// Prints the parameters that have a value. Alternative inputs (U or U_MATRIX, ...)
// are defined without defaults, so the stream operator of alps::params would also
// report the unused ones as missing, although the run is correctly specified.
void print_parameters(std::ostream& out, alps::params const& parameters) {
  out << "Parameters :" << std::endl;
  for (alps::params::const_iterator it = parameters.begin(); it != parameters.end(); ++it)
    if (!it->second.empty()) { out << "  " << it->first << " = "; print(out, it->second, true) << std::endl; }
}

bool stop_requested(std::time_t end_time) {
  static alps::signal signal;
  return !signal.empty() || std::time(nullptr) > end_time;
}

//post processing: collect Green functions and write them into the output
//file; computes the vertex at the very end
void master_final_tasks(const alps::results_type<hybridization>::type &results,
                        const alps::input::ct_hyb_segment_parameters &input,
                        const std::string &output_name){
  alps::hdf5::archive solver_output(output_name, "a");

  evaluate_basics(results,input,solver_output);
  evaluate_gtau(results,input,solver_output);
  evaluate_freq(results,input,solver_output);
  evaluate_legendre(results,input,solver_output);
  evaluate_nnt(results,input,solver_output);
  evaluate_nnw(results,input,solver_output);
  evaluate_sector_statistics(results,input,solver_output);
  evaluate_2p(results, input, solver_output);
}
}

void alps::solvers::cthyb_segment(alps::params const& input, std::string const& output_file) {
  alps::params parameters(input);
  // Alternative inputs (U or U_MATRIX, MU or MU_VECTOR, ...) are defined
  // without defaults and checked when they are read, so has_missing() does not apply.
  sim_type::define_parameters(parameters);
  const alps::input::ct_hyb_segment_parameters hyb = alps::input::read_ct_hyb_segment_parameters(parameters);

  const std::time_t deadline = std::time(nullptr) + static_cast<std::time_t>(hyb.max_time);
#ifndef ALPS_HAVE_MPI
  global_mpi_rank=0;
  sim_type s(parameters,global_mpi_rank);
#else
  alps::mpi::communicator c;
  c.barrier();
  global_mpi_rank=c.rank();
  sim_type s(parameters, c);
#endif
  if (global_mpi_rank==0) {
    alps::print_copyright(std::cout, "cthyb_segment");
    print_parameters(std::cout, parameters);
  }

  //run the simulation
  s.run([deadline] { return stop_requested(deadline); });

  //on the master: collect MC results and store them in file, then postprocess
  if (global_mpi_rank==0){
    alps::results_type<hybridization>::type results = collect_results(s);
    std::string output_path = hyb.basepath+"/simulation/results";
    alps::save_results(results, parameters, output_file, output_path);
    master_final_tasks(results, hyb, output_file);
  }
#ifdef ALPS_HAVE_MPI
  else{ //on any slave: send back results to master.
    collect_results(s);
  }
  c.barrier();
#endif
}
