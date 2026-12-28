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

/* $Id: externalsolver.h 157 2006-04-04 15:11:22Z gullc $ */

#ifndef ALPS_DMFT_EXTERNALSOLVER_H
#define ALPS_DMFT_EXTERNALSOLVER_H

/// @file externalsolver.h
/// @brief declares the external solver
/// @sa ExternalSolver

#include "solver.h"
#include <alps/parameter.h>
#include <filesystem>

/// @brief An impurity solver calling an external executable to solve the 
///        impurity problem
/// 
/// The ExternalSolver receives the path to an executable in the constructor. 
/// This executable will be called to solve the impurity problem. The executable
/// should take two arguments: the name of an input file and the name of an 
/// output file. Both files have to conform to the XML schema for impurity 
/// solvers that is currently being developed
///

class ExternalSolver 
 : public ImpuritySolver
 , public MatsubaraImpuritySolver 
{
public:
    /// @param executable the path to the executable
    /// @param parms the parameters passed on to the executable
    ExternalSolver(const std::filesystem::path& executable, const alps::Parameters& parms) ;
  
    ImpuritySolver::result_type solve(
              const itime_green_function_t& G0
            , const alps::input::dmft_parameters& parms);
    
    MatsubaraImpuritySolver::result_type solve_omega(
              const matsubara_green_function_t& G0_omega
            , const alps::input::dmft_parameters& parms );
    private:
    /// adapt the parameters to a solver that reads the hybridization function
    void prepare_parms(alps::Parameters& p, const alps::input::dmft_parameters& input,
                       const std::string& infile, alps::hdf5::archive& solver_input) const;
    /// call the executable
    void call(std::string const& infile, std::string const& outfile);
      
    ///path to the solver executable
    std::filesystem::path exe_;
    ///parameters passed on to the executable
    alps::Parameters parms_;
};



#endif
