/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 2001-2003 by Rene Villiger <rvilliger@smile.ch>,
*                            Prakash Dayal <prakash@comp-phys.org>,
*                            Matthias Troyer <troyer@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id: rayleigh.h,v 1.13 2004/02/15 23:30:42 troyer Exp $ */

#ifndef IETL_RAYLEIGH_H
#define IETL_RAYLEIGH_H

// Include the interface of the vector type (e.g. ietl/interface/eigen.h) first.
#include <ietl/traits.h>
#include <ietl/complex.h>
#include <ietl/vectorspace.h>
#include <cmath>
#include <limits>
#include <utility>

// REQUIRES class SOLVER
//
//    void solver(MATRIX matrix, MAGNITUDE_TYPE rho, VECTOR_TYPE v, VECTOR_TYPE y)
// 
// Solves the equation
//    y = (A - rho*I)^{-1} * v
//
// and throws if it cannot. When rho has converged to an eigenvalue, A - rho*I is
// singular; the exception then ends the iteration. If (rho, v) is not an
// eigenpair the exception is passed on to the caller.
//

namespace ietl
{
  template <class MATRIX, class GEN, class SOLVER, class ITER, class VS>
  std::pair<typename ietl::number_traits<typename vectorspace_traits<VS>::scalar_type>::magnitude_type,
            typename vectorspace_traits<VS>::vector_type>
  rayleigh(const MATRIX& matrix, 
               GEN& gen, 
               SOLVER& solver, 
               ITER& iter,
               const VS& vec )
  {
    typedef typename vectorspace_traits<VS>::vector_type vector_type;
    typedef typename vectorspace_traits<VS>::scalar_type scalar_type;
    typedef typename ietl::number_traits<scalar_type>::magnitude_type magnitude_type;
         
    vector_type y = new_vector(vec);
    vector_type v = new_vector(vec);
    magnitude_type rho;
    magnitude_type theta;

    // v = y / |y|_2 and \rho_1 = \rho(v)
    ietl::generate(y,gen);
    ietl::project(y,vec);
    v = (1./ietl::two_norm(y))*y;
    ietl::mult(matrix, v, y);
    rho = ietl::real(ietl::dot(y, v) / ietl::two_norm(v));
    const magnitude_type scale = ietl::two_norm(y); // |A v|, of the order of |A|
    
    // start iteration
    do {
      // y = (A - \rho_k I)^{-1} v  (if singular stop iteration)
      try {
        solver(matrix, rho, v, y);
      }
      catch (...) {
        ietl::mult(matrix, v, y);
        y -= rho*v;
        if (ietl::two_norm(y) > std::sqrt(std::numeric_limits<magnitude_type>::epsilon())*scale)
          throw;
        break; // A - rho*I is singular: converged
      }
        
      theta = ietl::two_norm(y);
            
      // \rho_{k+1} = \rho_k + y^\star * v / theta^2
      rho += ietl::real(ietl::dot(y,v) / (theta*theta));
      v=(1./theta)*y;
      ++iter;
      // if \theta > \varepsilon_M ^{-1/2}, stop
    }  while(!iter.finished(1./(theta*theta),0.));
         
    // accept \lambda = \rho_k for most recent k and x=v
    return std::make_pair(rho, v);
  }
}

#endif
            
         
