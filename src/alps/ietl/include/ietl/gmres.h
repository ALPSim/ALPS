/*****************************************************************************
 *
 * ALPS Project: Algorithms and Libraries for Physics Simulations
 *
 * ALPS Libraries
 *
 * Copyright (C) 2011 by Bela Bauer <bauerb@phys.ethz.ch>
 *
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
 *
 *****************************************************************************/
 
#ifndef IETL_GMRES_H
#define IETL_GMRES_H
 
#include <ietl/complex.h>
#include <Eigen/Core>
#include <cmath>
#include <complex>
#include <cstddef>
#include <iostream>
#include <limits>
#include <vector>
 
// Some parts of this code are based on IML++, http://math.nist.gov/iml++/

namespace ietl
{
    namespace detail
    {
        // A Givens rotation [c s; -conj(s) c] with real c that maps (dx, dy)
        // to (r, 0). For complex numbers the IML++ formulas are not unitary.
        template<class T>
        void GeneratePlaneRotation(T dx, T dy, typename real_type<T>::type & cs, T & sn)
        {
            using std::abs;
            using std::sqrt;
            typedef typename real_type<T>::type R;
            R const ax = abs(dx), ay = abs(dy);
            if (ay == R()) {
                cs = 1; sn = 0;
            } else if (ax == R()) {
                cs = 0; sn = ietl::conj(dy) / ay;
            } else {
                R const scale = ax + ay;
                R const norm = scale * sqrt((ax/scale)*(ax/scale) + (ay/scale)*(ay/scale));
                cs = ax / norm;
                sn = (dx / ax) * ietl::conj(dy) / norm;
            }
        }
        
        template<class T>
        void ApplyPlaneRotation(T & dx, T & dy, typename real_type<T>::type cs, T sn)
        {
            T r0 = cs * dx + sn * dy;
            T r1 = -ietl::conj(sn) * dx + cs * dy;
            dx = r0;
            dy = r1;
        }
        
        // Back substitution with the upper triangle of H(0:k, 0:k).
        template<class T>
        std::vector<T> Update(Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic> const & H, std::vector<T> const & S, std::size_t k)
        {
            std::vector<T> y(S.begin(), S.begin()+k);
            for (int i = int(k)-1; i >= 0; --i) {
                y[i] /= H(i,i);
                for (int j = i-1; j >= 0; --j)
                    y[j] -= H(j,i) * y[i];
            }
            return y;
        }
    }
    
    // GMRES without restart: at most max_iter Krylov vectors. Returns the
    // approximate solution of A x = b, starting from x0; stops when the
    // residual norm falls below abs_tol.
    class ietl_gmres
    {
    private:
        std::size_t max_iter;
        bool verbose;
        
    public:
        ietl_gmres(std::size_t max_iter = 100, bool verbose = false)
        : max_iter(max_iter)
        , verbose(verbose) { }
        
        template<class Vector, class Matrix>
        Vector operator()(Matrix const & A,
            Vector const & b,
            Vector const & x0,
            double abs_tol = 1e-6)
        {   
            typedef typename Vector::value_type T;
            typedef typename real_type<T>::type R;
            std::vector<T> s(max_iter+1), sn(max_iter+1);
            std::vector<R> cs(max_iter+1);
            std::vector<Vector> v(max_iter+1);
            
            Vector r, w;
            
            mult(A, x0, v[0]);
            r = b - v[0];
            s[0] = two_norm(r);
            
            if (std::abs(s[0]) < abs_tol || max_iter == 0) {
                if (verbose)
                    std::cout << "Already done with x0." << std::endl;
                return x0;
            }
            
            v[0] = r / s[0];
            
            Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic> H =
                Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>::Zero(max_iter+1, max_iter+1);
            std::size_t used = 0; // Krylov vectors in the solution
            
            for (std::size_t i = 0; i < max_iter; ++i)
            {
                mult(A, v[i], w);
                R const norm_av = two_norm(w);
                for (std::size_t k = 0; k <= i; ++k) {
                    H(k,i) = dot(v[k], w);
                    w -= H(k,i) * v[k];
                }
                
                R const norm_w = two_norm(w);
                H(i+1, i) = norm_w;
                
                for (std::size_t k = 0; k < i; ++k)
                    detail::ApplyPlaneRotation(H(k,i), H(k+1,i), cs[k], sn[k]);
                
                detail::GeneratePlaneRotation(H(i,i), H(i+1,i), cs[i], sn[i]);
                detail::ApplyPlaneRotation(H(i,i), H(i+1,i), cs[i], sn[i]);
                detail::ApplyPlaneRotation(s[i], s[i+1], cs[i], sn[i]);
                // A singular A maps v[i] into the space of the previous vectors:
                // v[i] cannot reduce the residual, and the space does not grow.
                // Rounding leaves H(i,i) at about epsilon * |A v[i]| instead of 0.
                if (std::abs(H(i,i)) <= 100 * std::numeric_limits<R>::epsilon() * norm_av)
                    break;
                used = i+1;
                
                if (verbose)
                    std::cout << "GMRES iteration " << i << ", resid = " << std::abs(s[i+1]) << std::endl;
                
                // A zero w means the Krylov space is invariant: the solution is exact.
                if (std::abs(s[i+1]) < abs_tol || norm_w == R())
                    break;
                if (i+1 < max_iter)
                    v[i+1] = w / norm_w;
            }
            
            std::vector<T> y = detail::Update(H, s, used);
            r = x0;
            for (std::size_t k = 0; k < used; ++k)
                r += y[k] * v[k];
            return r;
        }
    };
}
 
#endif
