/***************************************************************************
 * $Id: simple_arnoldi.h,v 1.34 2004/06/29 08:31:02 troyer Exp $
 *
 * Copyright (C) 2010 by Bela Bauer <bauerb@phys.ethz.ch>
 *
* Permission is hereby granted, free of charge, to any person obtaining
* a copy of this software and associated documentation files (the “Software”),
* to deal in the Software without restriction, including without limitation
* the rights to use, copy, modify, merge, publish, distribute, sublicense,
* and/or sell copies of the Software, and to permit persons to whom the
* Software is furnished to do so, subject to the following conditions:
*
* The above copyright notice and this permission notice shall be included
* in all copies or substantial portions of the Software.
*
* THE SOFTWARE IS PROVIDED “AS IS”, WITHOUT WARRANTY OF ANY KIND, EXPRESS
* OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
* FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
* AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
* LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
* FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
* DEALINGS IN THE SOFTWARE.
 *
 **************************************************************************/

#ifndef IETL_ARNOLDI_H
#define IETL_ARNOLDI_H

#include <ietl/complex.h>
#include <ietl/iteration.h>
#include <ietl/vectorspace.h>

#include <Eigen/Core>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace ietl {
    namespace detail {
        typedef Eigen::Matrix<std::complex<double>, Eigen::Dynamic, 1> arnoldi_values;
        typedef Eigen::Matrix<std::complex<double>, Eigen::Dynamic, Eigen::Dynamic> arnoldi_vectors;
        
        // Eigenvalues and unit-norm eigenvectors of the Hessenberg matrix.
        inline bool arnoldi_eigen(Eigen::MatrixXd const& H, arnoldi_values& evals, arnoldi_vectors& evecs)
        {
            Eigen::EigenSolver<Eigen::MatrixXd> solver(H);
            if (solver.info() != Eigen::Success) return false;
            evals = solver.eigenvalues();
            evecs = solver.eigenvectors();
            return true;
        }
        
        inline bool arnoldi_eigen(Eigen::MatrixXcd const& H, arnoldi_values& evals, arnoldi_vectors& evecs)
        {
            Eigen::ComplexEigenSolver<Eigen::MatrixXcd> solver(H);
            if (solver.info() != Eigen::Success) return false;
            evals = solver.eigenvalues();
            evecs = solver.eigenvectors();
            return true;
        }
    }
    
    template<class T>
    class arnoldi_iteration : public basic_iteration<T>
    {
    public:
        arnoldi_iteration(unsigned int max_iter_, unsigned int desired_eigenvalues__, T reltol_, T abstol_)
            : basic_iteration<T>(max_iter_, reltol_, abstol_)
            , desired_eigenvalues_(desired_eigenvalues__)
        { }
        
        unsigned int desired_eigenvalues() { return desired_eigenvalues_; }
        
    protected:
        unsigned int desired_eigenvalues_;
    };
    
    // The eigenvalues with the largest real part of a general matrix, with
    // Arnoldi's method without restarts: the Krylov space grows by one vector
    // per iteration, up to max_iter vectors. Converged when the residual
    // estimate of every desired Ritz pair meets the tolerances; otherwise
    // iter.error_code() is 1 after max_iter iterations.
    template<class Matrix, class VS, class Gen>
    class simple_arnoldi
    {
    public:
        typedef typename vectorspace_traits<VS>::vector_type vector_type;
        typedef typename vectorspace_traits<VS>::scalar_type scalar_type;
        typedef typename vectorspace_traits<VS>::magnitude_type magnitude_type;
        
        simple_arnoldi(Matrix &mat_, VS &vs_, Gen &rng_)
            : mat(mat_)
            , vs(vs_)
            , rng(rng_)
        { }
        
        template<class Iter>
        void calculate_eigenvalues(Iter &iter, bool verbose = false)
        {
            const unsigned int nev = iter.desired_eigenvalues();
            if (nev == 0)
                throw std::invalid_argument("simple_arnoldi: no eigenvalues requested");
            std::vector<vector_type> vectors;
            
            vector_type w = new_vector(vs);
            generate(w, rng);
            project(w, vs);
            w /= two_norm(w);
            
            h_matrix_type H = h_matrix_type::Zero(1,1);
            magnitude_type normw;
            
            vectors.push_back(w);
            
            unsigned int j = 0;
            do {
                ietl::mult(mat, vectors[j], w);
                // Gram-Schmidt twice: one pass loses orthogonality, and with
                // it the Ritz values turn spurious.
                for (int pass = 0; pass < 2; ++pass)
                    for (unsigned int i = 0; i <= j; ++i) {
                        scalar_type h = ietl::dot(vectors[i], w);
                        H(i,j) += h;
                        w -= h*vectors[i];
                    }

                normw = ietl::two_norm(w);
                // relative to H: rounding leaves a tiny w in an invariant space
                const bool invariant = !(normw > 10 * std::numeric_limits<magnitude_type>::epsilon() * H.norm());
                
                if (j+1 >= nev || invariant) {
                    detail::arnoldi_values values;
                    detail::arnoldi_vectors evecs;
                    if (!detail::arnoldi_eigen(H, values, evecs))
                        throw std::runtime_error("simple_arnoldi: the Hessenberg eigenproblem failed");
                    std::vector<int> order(values.size());
                    std::iota(order.begin(), order.end(), 0);
                    std::stable_sort(order.begin(), order.end(),
                        [&values](int a, int b) { return values(a).real() > values(b).real(); });
                    // The residual of Ritz pair (theta, V y) is |h_{j+1,j}| |y_j|.
                    const unsigned int found = std::min<unsigned int>(nev, values.size());
                    double resid = 0;
                    for (unsigned int k = 0; k < found; ++k)
                        resid = std::max(resid, std::abs(evecs(j, order[k])) * double(normw));
                    if (verbose) {
                        std::cout << "Arnoldi iteration " << j << ": residual = " << resid;
                        std::cout << " norm(w) = " << normw << std::endl;
                    }
                    evals.resize(values.size());
                    for (int k = 0; k < values.size(); ++k)
                        evals[k] = values(order[k]);
                    if (invariant) {
                        // The Krylov space is invariant: its Ritz values are exact,
                        // but it may hold fewer than nev eigenvalues.
                        if (found < nev)
                            iter.fail(2, "the Krylov space has fewer eigenvalues than requested");
                        break;
                    }
                    if (iter.finished(resid, std::abs(evals[nev-1])))
                        break;
                }
                
                H.conservativeResize(j+2, j+2);
                H.row(j+1).setZero();
                H.col(j+1).setZero();
                
                H(j+1,j) = normw;
                w /= normw;
                vectors.push_back(w);
                ++j;
                ++iter;
            } while (true);
        }
        
        std::complex<double> get_eigenvalue(int i)
        {
            return evals.at(i);
        }
        
    protected:    
        typedef Eigen::Matrix<scalar_type, Eigen::Dynamic, Eigen::Dynamic> h_matrix_type;
        
        Matrix& mat;
        VS &vs;
        Gen &rng;
        
        std::vector< std::complex<double> > evals;
    };
    
}

#endif
