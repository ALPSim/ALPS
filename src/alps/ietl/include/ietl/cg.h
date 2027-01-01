/*****************************************************************************
 *
 * ALPS Project: Algorithms and Libraries for Physics Simulations
 *
 * ALPS Libraries
 *
 * Copyright (C) 2001-2011 by Bela Bauer <bauerb@phys.ethz.ch>
 *
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
 *
 *****************************************************************************/
 
#ifndef IETL_CG_H
#define IETL_CG_H
 
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

#include <ietl/complex.h>
 
// Conjugate gradients for a Hermitian positive definite A. Stops when the norm of
// the residual b - A x is at most abs_tol.
// Note: does not raise any exceptions on failure! Returns the iterate with the
// smallest residual then, e.g. for a singular A if the system has no solution.
 
namespace ietl
{
    class ietl_cg
    {
    private:
        std::size_t max_iter;
        bool verbose;
        
    public:
        ietl_cg(std::size_t max_iter = 100, bool verbose = false)
        : max_iter(max_iter)
        , verbose(verbose) { }
        
        template<class Vector, class Matrix>
        Vector operator()(Matrix const & A, Vector const & b, Vector const & x0, double abs_tol = 1e-6)
        {   
            std::vector<double> rho(2);
        
            // I assume cheap default-constructibility for now
            Vector x, p, q;
        
            mult(A, x0, x);
            Vector r = b - x;
            
            x = x0;
            Vector best = x0;
            double best_norm = two_norm(r);
            double norm_a = 0; // largest |A p| / |p|: a lower bound of the norm of A
        
            for (std::size_t k = 1; k <= max_iter; ++k)
            {
                rho[0] = rho[1];
                rho[1] = two_norm(r);
                rho[1] *= rho[1];
                if (verbose)
                    std::cout << "Iteration " << k << ", resid = " << std::sqrt(rho[1]) << std::endl;
                if (std::sqrt(rho[1]) <= abs_tol)
                    return x;
                if (std::sqrt(rho[1]) < best_norm) {
                    best = x;
                    best_norm = std::sqrt(rho[1]);
                }
                
                if (k == 1)
                    p = r;
                else {
                    double beta = rho[1]/rho[0];
                    p = r + beta*p;
                }
            
                mult(A, p, q);
                double const norm_p = two_norm(p);
                norm_a = std::max(norm_a, double(two_norm(q)) / norm_p);
                double const pq = ietl::real(dot(p, q)); // real for a Hermitian A
                if (std::abs(pq) <= 100 * std::numeric_limits<double>::epsilon() * norm_a * norm_p * norm_p)
                    return best; // p is in the null space of A up to rounding
                double alpha = rho[1]/pq;
                x += alpha*p;
                r -= alpha*q;
            }
            
            return two_norm(r) < best_norm ? x : best;
        }
    };
}
 
#endif

