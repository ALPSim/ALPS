/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 2001-2005 by Matthias Troyer <troyer@comp-phys.org>,
*                            Simon Trebst <trebst@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id$ */

#include "WRun.h"
#include <iomanip>
//#include <alps/osiris/std/set.h>

void WRun::print_copyright(std::ostream& out)
{
  out << "Worm algorithm quantum Monte Carlo simulation v2.0\n"
      << "  copyright (c) 1997-2007 by Simon Trebst <trebst@comp-phys.org>\n"
      << "                          and Matthias Troyer <troyer@comp-phys.org>\n"
      << "\n";
}



//- Constructor/setup run -------------------------------------------------

WRun::WRun(const alps::ProcessList& w, const alps::Parameters& myparms,int n)
  : WRun(w,myparms,n,alps::input::read_worm_parameters(myparms))
{
}

WRun::WRun(const alps::ProcessList& w, const alps::Parameters& myparms,int n,
           const alps::input::worm_parameters& input)
  : QMCRun<>(w,myparms,n,input.number_of_particles.has_value()),
    canonical(input.number_of_particles.has_value()),
    number_of_bosons(input.number_of_particles.value_or(0)),
    corrections_upwards(0),
    corrections_downwards(0),
    preadjustment_done(false),
    adjustment_done(false),
    adjust_parameter(input.adjust_parameter),
    worm_head(2,wormhead_type(graph(),kinks)),
    stat(4),
    steps(0),
    min_number(input.min_number),
    max_number(input.max_number),
    eta(beta*input.eta),
    thermal_sweeps(input.thermalization),
    skip_measurements(input.skip),
    measurements_done(skip_measurements),
    have_worm(false),
    chain_kappa(input.chain_kappa),
    num_kinks(num_sites()),
    worms_per_kink(input.worms_per_kink),
    worms_per_update(1.),
    log_numeric_limits_double(std::log(std::numeric_limits<double>::max())),
    Sign(1),
    nonlocal(input.nonlocal),
    use_1D_stiffness(input.use_1D_stiffness),  //@#$br
    chain_number(num_sites()),
    bond_type(alps::get_or_default(alps::bond_type_t(),graph(),0)),
    boundary_crossing(alps::get_or_default(alps::boundary_crossing_t(),graph(),alps::boundary_crossing()))
{

  // no site compressibility measurements yet
  measure_site_compressibility_=false;
  
  if(measure_green_function_)
    boost::throw_exception(std::runtime_error(
      "MEASURE[Green Function] is not available in the worm application: it has no "
      "working estimator for the Green's function. Remove the parameter, or use "
      "dirloop_sse, which measures it."));
  if(eta<0)
    boost::throw_exception(std::out_of_range("negative eta is illegal"));
  if(thermal_sweeps<0)
    boost::throw_exception( std::out_of_range("negative thermalization is illegal"));
  
  // kinks
  if(!where.empty()) {
    int vol = num_sites();
    kinks.resize(vol);
    initial_state_.resize(vol,state_type());
  }
  
  // model
  initialize_site_states();
  initialize_hamiltonian();        
  // print_hamiltonian();

  // subintervals for non-local interactions
  subinterval.clear();
  subinterval_valid = false;
  current_head_num = 0;

  create_observables();
}

//- Dumps -----------------------------------------------------------------

void WRun::save(alps::ODump& dump) const
{
  dump << 100 << num_kinks << worms_per_update << initial_state_ << steps << kinks << Sign << last_id_;
}

void WRun::load(alps::IDump& dump)
{
  int version;
  dump >> version >> num_kinks >> worms_per_update;
  if(!where.empty())
    dump >> initial_state_ >> steps >> kinks >> Sign >> last_id_;
} 
