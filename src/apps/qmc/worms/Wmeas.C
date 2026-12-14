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

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>

void WRun::create_observables()
{
  create_common_observables();
  
  measurements << alps::RealVectorObservable("Statistics");
  // winding numbers need lattice directions; a <GRAPH> has none (dimension 0)
  if (dimension() > 0) {
    measurements << alps::make_observable(alps::RealVectorObservable("Winding number^2"), is_signed_);

    if(use_1D_stiffness){   //@#$br: take care of D=1 ---> need a histogram of the winding numbers
       measurements << alps::make_observable(alps::RealVectorObservable("Winding number histogram"), is_signed_); 
    }
  }
  else {
    measurements.removeObservable("Stiffness");
    std::cerr << "The lattice has no periodic lattice directions: winding numbers and the stiffness are not measured.\n";
  }
  
  // warn a user if using the D>1 stiffness estimator in 1D  
  //if(1==dimension() && !use_1D_stiffness){
  //  std::cout<<" *** Warning: using the <W^2> estimator for the stiffness \n *** Consider switching USE_1D_STIFFNESS=true \n" ;
  //}


 
  if (nonlocal) {
    measurements << alps::RealObservable("Ratio time intervals");
    measurements << alps::RealObservable("Ratio time intervals 2");
    measurements << alps::RealObservable("Time interval");
    measurements << alps::RealVectorObservable("Statistics time intervals");
  }
  
  site_iterator it,end;
  num_chains=0;
  if (chain_kappa) {
    measurements << alps::make_observable(alps::RealVectorObservable("Chain density"), is_signed_);
    measurements << alps::make_observable(alps::RealVectorObservable("Chain density^2"), is_signed_);
    // the chains are the rows of unit cells with equal second cell index n_2,
    // as in the ladder or the square lattice. Rows of equal y would not do:
    // on the triangular lattice they are not at integer y. "where" is empty
    // while the scheduler only loads the run information.
    if (!where.empty()) {
      // the sites of a lattice are numbered cell by cell, in the order of
      // cells(), with the vertices of the unit cell innermost; check it
      // through the coordinates, which also refuses depleted lattices and GRAPHs
      const unit_cell_type::graph_type& cell_graph = alps::graph::graph(unit_cell());
      const std::size_t nv = boost::num_vertices(cell_graph);
      bool cell_rows = dimension()>=2 && nv>0;
      std::size_t s = 0;
      cell_iterator c, cend;
      if (cell_rows)
        for (boost::tie(c,cend)=cells(); c!=cend && cell_rows; ++c) {
          unit_cell_type::graph_type::vertex_iterator v, vend;
          for (boost::tie(v,vend)=boost::vertices(cell_graph); v!=vend && cell_rows; ++v, ++s) {
            if (s>=num_sites() || offset(*c).size()<2) { cell_rows = false; break; }
            const vector_type x = coordinate(*c, boost::get(alps::coordinate_t(),cell_graph,*v));
            const vector_type& y = coordinate(site(s));
            if (x.size()!=y.size()) { cell_rows = false; break; }
            for (std::size_t d=0; d<x.size(); ++d)
              if (std::abs(x[d]-y[d]) > 1e-8*(1.+std::abs(x[d]))) cell_rows = false;
            chain_number[s]=int(offset(*c)[1]);
            num_chains=std::max(num_chains,chain_number[s]+1);
          }
        }
      if (!cell_rows || s!=num_sites() || num_chains==0)
        boost::throw_exception(std::runtime_error(
          "CHAIN_KAPPA needs a LATTICE of dimension 2 or more without depleted sites: "
          "the chains are the rows of unit cells with equal second cell index. "
          "Remove CHAIN_KAPPA or use such a lattice."));
      chain_size.assign(num_chains,0.);
      for (s=0; s<num_sites(); ++s)
        chain_size[chain_number[s]]+=1.;
    }
  }
}

int WRun::get_particle_number() {
  double n=0.;
  for (int i=0;i<num_sites();i++)
    n += QMCRun<>::diagonal_matrix_element["n"][site_type(i)][initial_state(i)];
  return static_cast<int>(n);
}

void WRun::adjustment() {

  std::cerr << "Starting adjustment\n";
  int number_of_bosons=static_cast<int>(parms["NUMBER_OF_PARTICLES"]);
  double correction=static_cast<double>(parms["CORRECTION"]);

  if ((corrections_upwards==0||corrections_downwards==0)&&steps%25==0) {
    // coarse adjustment
    if (number_of_bosons>get_particle_number()) {
      parms[adjust_parameter] = static_cast<double>(parms[adjust_parameter]) + 10.*correction;
      corrections_upwards++;
    }
    else {
      parms[adjust_parameter] = static_cast<double>(parms[adjust_parameter]) - 10.*correction;
      corrections_downwards++;
    }
    std::cerr << "Init\n";
    initialize_hamiltonian();
  }
  else
    if (!preadjustment_done&&steps%25==0)
      preadjustment_done = true;
  
  if (!adjustment_done&&preadjustment_done) {
    // fine adjustment
    nob.push_back(get_particle_number());
    if (steps%60==0) {
      double n=0.;
      // averaging of measured number of bosons over last 50 steps
      for (int i=10;i<nob.size();i++)
        n += nob[i];
      n /= (nob.size()-10);
      nob.clear();
      // check if average is close enough to number_of_bosons
      if (fabs(number_of_bosons-n)<number_of_bosons/200.) {
        adjustment_done = true;
        std::cout << "Adjusted parameter is " << static_cast<double>(parms[adjust_parameter]) << ".\n";
        std::cout << "Adjustment took " << steps << " steps.\n";
        if (steps>thermal_sweeps/4.) {
          std::cout << "Adjustment took longer than 25 % of thermalization phase.\n";
          exit(1);
        }
      }
      else {
        if (number_of_bosons>n)
          parms[adjust_parameter] = static_cast<double>(parms[adjust_parameter]) + correction;
        else
          parms[adjust_parameter] = static_cast<double>(parms[adjust_parameter]) - correction;
    std::cerr << "Init\n";
        initialize_hamiltonian();
      }
    }
  }
  std::cerr << "Done adjustment\n";
}

void WRun::make_meas()
{
  std::vector<std::vector<double> > const& matrix_element_n = QMCRun<>::diagonal_matrix_element["n"];

  // measure energy and particle numbers
  double energy=0.;
  std::vector<state_type> local(num_sites());
  std::valarray<double> chain_n(num_chains);

  for (int i=0;i<num_sites();i++) {
    // determine energy
    state_type s=initial_state(i);
    if (nonlocal)
      energy += H0(site(i)) - kinks[i].size()/(2.*beta);
    else
      energy += onsite_energy(s,i) -kinks[i].size()/(2.*beta);

    local[i]=s;
    if (chain_kappa)
      chain_n[chain_number[i]]+=matrix_element_n[site_type(i)][s];
  }

  if (!do_common_measurements(Sign,local))
    return;

  double vol = num_sites();

  measurements["Statistics"]  << stat; 
  measurements["Energy"] << energy*Sign;
  measurements["Energy Density"] << energy/vol*Sign;

  if (dimension() > 0)
    measure_winding_numbers();

  if(chain_kappa) {
    for (int c=0; c<num_chains; ++c)
      chain_n[c]/=chain_size[c];
    
    std::valarray<double> chain_n2 = chain_n*chain_n;

    chain_n  *= Sign;
    chain_n2 *= Sign;

    measurements["Chain density"] << chain_n;
    measurements["Chain density^2"] << chain_n2;
  }

}   // WRun::make_meas


void WRun::measure_winding_numbers()
{
  bond_iterator bi, bi_end;

  std::vector<int> bond_dir(dimension());
  std::valarray<double> winding_number(0., dimension());
  for(boost::tie(bi, bi_end) = bonds(); bi != bi_end; ++bi) {
    int s1 = source(*bi);
    int s2 = target(*bi);
    vector_type v=bond_vector_relative(*bi);

    for(int d=0; d<dimension(); ++d)
      bond_dir[d] = boundary_crossing[*bi].crosses(d);
    
    cyclic_iterator i1 = first_kink(s1);
    cyclic_iterator i2 = first_kink(s2);
    if (i1.valid() && i2.valid()) {
      while(true) {
        if (i1->time() == i2->time()) {
          int hop_dir = (i1->state() > (i1-1)->state() ? -1 : 1);
          for(int d=0; d<dimension(); ++d) {
            winding_number[d]+=hop_dir*v[d];
          }
        }
        if (i1->time()<i2->time()) {
          ++i1;
          if (i1==first_kink(s1))
            break;
        }
        else {
          ++i2;
          if (i2==first_kink(s2))
            break;
        } 
      }
    }
  }
  std::valarray<double> winding_number2(0., dimension());
  winding_number2 = winding_number*winding_number;

  if(use_1D_stiffness){
     // @#$br : record the winding numbers = -1, 0, 1
     //         the vector entries are 0,1,2, respectively            
     std::valarray<double> winding_numberz(3);
     for(int i=0; i<3;++i){  winding_numberz[i]=0. ;}
     // the winding number is an integer computed from doubles: round it,
     // since (int) truncated 0.999... to 0
     const long w = std::lround(winding_number[0]);
     if( std::labs(w) <= 1 ) {
          winding_numberz[w+1]+=Sign ; 
          measurements["Winding number histogram"]  << winding_numberz ; //*Sign; 
     }
  }
  else{
     // determine stiffness
     double stiffness=0.;
     for(int d=0; d<dimension(); ++d) {
        stiffness += winding_number[d]*winding_number[d];
     }
     measurements["Stiffness"] << stiffness*Sign/(dimension()*beta);
  }

  winding_number2 *= Sign;
  measurements["Winding number^2"] << winding_number2;
}
