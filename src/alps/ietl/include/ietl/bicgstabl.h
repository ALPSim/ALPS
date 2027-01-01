/*****************************************************************************
 *
 * ALPS Project: Algorithms and Libraries for Physics Simulations
 *
 * ALPS Libraries
 *
 * Copyright (C) 2011 by Robin Jaeger <jaegerr@phys.ethz.ch>
 *
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
 *
 *****************************************************************************/


// algorithm according to 
// "Bicgstab(l) For Linear Equations Involving Unsymmetric Matrices With Complex Spectrum (1993)" p. 21 
#ifndef IETL_BICGSTABL_H
#define IETL_BICGSTABL_H
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <vector>
#include <Eigen/Core>
#include <ietl/traits.h>
#include <ietl/complex.h>

namespace ietl {

    // Returns the last iterate if the residual does not reach abs_tol in maxiter
    // iterations, or if the recursion breaks down, as it can for a singular A.
    template<class SCALAR>
    class ietl_bicgstabl
    {
    protected:
        unsigned int BICGSTAB_L;
        size_t maxiter;
        bool verbose;
        
    public:
        ietl_bicgstabl(unsigned int b, size_t maxiter = 100, bool verbose = false)
        : BICGSTAB_L(b)
        , maxiter(maxiter)
        , verbose(verbose)
        { }
        
        template <class VECTOR, class MATRIX>
        VECTOR operator() (const MATRIX& A,
                           const VECTOR& b,
                           const VECTOR& x0,
                           typename number_traits<SCALAR>::magnitude_type abs_tol = 1e-6)
        {
            typedef VECTOR vector_t;
            typedef SCALAR scalar_t;
            typedef typename number_traits<SCALAR>::magnitude_type magnitude_t;
            typedef std::vector<vector_t> vector_set_t;
            typedef Eigen::Matrix<scalar_t, Eigen::Dynamic, Eigen::Dynamic> matrix_t;

            size_t k (0);
            scalar_t rho0(1), rho1, omega(1), alpha(0), beta, gamma;
            vector_t x(x0), rtilde;
            vector_set_t u(BICGSTAB_L+1), r(BICGSTAB_L+1);
            u[0] = b;
            u[0] *= scalar_t(0);

            matrix_t tau(BICGSTAB_L,BICGSTAB_L);
            std::vector<scalar_t> gamma0(BICGSTAB_L), gamma1(BICGSTAB_L), gamma2(BICGSTAB_L), sigma(BICGSTAB_L);

            mult(A, x0, rtilde);
            r[0] = b;
            r[0] -= rtilde;
            rtilde = r[0];

            magnitude_t normr = two_norm(r[0]);
            magnitude_t const norm_rtilde = normr;
            magnitude_t const tiny = 100 * std::numeric_limits<magnitude_t>::epsilon();
            magnitude_t norm_a = 0; // largest |A v| / |v|: a lower bound of the norm of A
            bool breakdown = false;

            for(size_t iter = 1; iter <= maxiter && normr > abs_tol; ++iter, k+=BICGSTAB_L)
            {
                rho0 *= -omega;
                size_t l = BICGSTAB_L; // degree of the stabilization; smaller after a breakdown

                for(size_t j = 0; j < BICGSTAB_L; ++j)
                {
                    if(rho0 == scalar_t(0)) {
                        breakdown = true;
                        l = j;
                        break;
                    }
                    rho1 = dot(rtilde,r[j]);
                    beta = alpha * rho1/rho0;
                    rho0 = rho1;

                    for(size_t i = 0; i < j+1; ++i)
                    {
                        u[i] *= -beta;
                        u[i] += r[i];
                    }

                    mult(A, u[j], u[j+1]);
                    gamma = dot(rtilde, u[j+1]);
                    magnitude_t const norm_u = two_norm(u[j]);
                    if(norm_u > 0)
                        norm_a = std::max(norm_a, magnitude_t(two_norm(u[j+1])) / norm_u);
                    if(std::abs(gamma) <= tiny * norm_rtilde * norm_a * norm_u) {
                        breakdown = true;
                        l = j;
                        break;
                    }
                    alpha = rho0/gamma;

                    for(size_t i = 0; i < j+1; ++i)
                        r[i] -= alpha * u[i+1];

                    x += alpha * u[0];
                    if(two_norm(r[0]) <= abs_tol) // the stabilization step would divide by zero
                        return x;
                    mult(A, r[j], r[j+1]);
                }

                for(size_t j = 0; j < l; ++j)
                {
                    // r[j+1] = A r[j] before both are orthogonalized
                    magnitude_t const norm_r = two_norm(r[j+1]);
                    for(size_t i = 0; i < j; ++i)
                    {
                        tau(i,j) = dot(r[i+1],r[j+1]) / sigma[i];
                        r[j+1] -= tau(i,j) * r[i+1];
                    }
                    magnitude_t const norm_orth = two_norm(r[j+1]);
                    if(norm_orth <= tiny * std::max(norm_r, norm_a * magnitude_t(two_norm(r[0])))) {
                        breakdown = true;
                        l = j;
                        break;
                    }
                    sigma[j] = dot(r[j+1],r[j+1]);
                    gamma1[j] = dot(r[j+1],r[0]) / sigma[j];
                }
                if(l == 0)
                    return x;

                gamma0[l-1] = omega = gamma1[l-1];

                for(int j = int(l)-2; j >= 0; --j)
                {
                    gamma0[j] = gamma1[j];
                    for(size_t i = j+1; i < l; ++i)
                        gamma0[j] -= tau(j,i) * gamma0[i]; //fix?
                }

                for(size_t j = 0; j < l-1; ++j)
                {
                    gamma2[j] = gamma0[j+1];
                    for(size_t i = j+1; i < l-1; ++i)
                       gamma2[j] += tau(j,i) * gamma0[i+1];
                }

                x += gamma0[0] * r[0];
                r[0] -= gamma1[l-1] * r[l];
                u[0] -= gamma0[l-1] * u[l];

                for(size_t j = 0; j < l-1; ++j)
                {
                    u[0] -= gamma0[j] * u[j+1];
                    x += gamma2[j] * r[j+1];
                    r[0] -= gamma1[j] * r[j+1];
                }

                normr = two_norm(r[0]);
                if(breakdown)
                    return x;

                if(verbose)
                    std::cout << "BiCGstab("<<BICGSTAB_L<<") Iteration " << iter <<",\t Residual = "<<normr<<"\n";

            }// outer loop

            //if(two_norm(r[0]) > abs_tol)
            //    throw std::runtime_error("BiCGstab failed to converge.");

            return x;
        }
    };

} //end namespace ietl
#endif
