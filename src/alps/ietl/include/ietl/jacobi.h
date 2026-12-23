/*****************************************************************************
 *
 * ALPS Project: Algorithms and Libraries for Physics Simulations
 *
 * ALPS Libraries
 *
 * Copyright (C) 2001-2011 by Rene Villiger <rvilliger@smile.ch>,
 *                            Prakash Dayal <prakash@comp-phys.org>,
 *                            Matthias Troyer <troyer@comp-phys.org>
 *                            Bela Bauer <bauerb@phys.ethz.ch>
 *
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

/* $Id: jacobi.h,v 1.6 2003/09/05 08:12:38 troyer Exp $ */

// Jacobi-Davidson for one extreme (smallest or largest) eigenpair of a
// Hermitian matrix, without restart: the search space grows by one vector per
// iteration.
#ifndef IETL_JACOBI_H
#define IETL_JACOBI_H

#include <ietl/traits.h>
#include <ietl/complex.h>
#include <ietl/fmatrix.h>
#include <ietl/vectorspace.h>
 
#include <ietl/cg.h>
#include <ietl/gmres.h>

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/LU>

#include <complex>
#include <stdexcept>
#include <vector>

#include <boost/function.hpp>

namespace ietl
{
    enum DesiredEigenvalue { Largest, Smallest };
    
    template <class MATRIX, class VS>
    class jcd_left_preconditioner
    {
    public:
        typedef typename vectorspace_traits<VS>::vector_type vector_type;
        typedef typename vectorspace_traits<VS>::scalar_type scalar_type;
        typedef typename ietl::number_traits<scalar_type>::magnitude_type magnitude_type;
        
        // K is a dense matrix close to A, with elements K(i,j). max_iter is
        // not used: the correction equation is solved directly with K - theta.
        // K = A makes this Rayleigh quotient iteration, which can converge to
        // an interior eigenvalue instead of the extreme one.
        jcd_left_preconditioner(const MATRIX& matrix, const VS& vec, const int& max_iter);
        void operator()(const vector_type& u, const magnitude_type& theta, const vector_type& r, vector_type& t, const magnitude_type& rel_tol);
        
    private:
        MATRIX K;
        VS vecspace_;
        int n_;
        int max_iter_;
    };
    
    template <class MATRIX, class VS>
    class jcd_simple_solver
    {
    public:
        typedef typename vectorspace_traits<VS>::vector_type vector_type;
        typedef typename vectorspace_traits<VS>::scalar_type scalar_type;
        typedef typename ietl::number_traits<scalar_type>::magnitude_type magnitude_type;
        
        jcd_simple_solver(const MATRIX& matrix, const VS& vec);
        void operator()(const vector_type& u, const magnitude_type& theta, const vector_type& r, vector_type& t, const magnitude_type& rel_tol);
        
    private:
        MATRIX matrix_;
        VS vecspace_;
        int n_;
    };
    
    template<class Matrix, class VS, class Vector>
    class jcd_solver_operator
    {
    public:
        typedef typename vectorspace_traits<VS>::vector_type vector_type;
        typedef typename vectorspace_traits<VS>::scalar_type scalar_type;
        typedef typename ietl::number_traits<scalar_type>::magnitude_type magnitude_type;
        
        jcd_solver_operator(const vector_type& u,
            const magnitude_type& theta,
            const vector_type& r,
            const Matrix & m)
        : u_(u), r_(r), theta_(theta), m_(m) { }
        
        void operator()(vector_type const & x, vector_type & y) const;
        
    private:
        vector_type const & u_, r_;
        magnitude_type const & theta_;
        Matrix const & m_;
    };
    
    template<class Matrix, class VS, class Vector>
    void mult(jcd_solver_operator<Matrix, VS, Vector> const & m,
        typename jcd_solver_operator<Matrix, VS, Vector>::vector_type const & x,
        typename jcd_solver_operator<Matrix, VS, Vector>::vector_type & y)
    {
        m(x,y);
    }
    
    // kept for backward compatibility
    template<class Matrix, class VS>
    class jcd_gmres_solver
    {
    public:
        typedef typename vectorspace_traits<VS>::vector_type vector_type;
        typedef typename vectorspace_traits<VS>::scalar_type scalar_type;
        typedef typename ietl::number_traits<scalar_type>::magnitude_type magnitude_type;
        
        jcd_gmres_solver(Matrix const & matrix, VS const & vec,
            std::size_t max_iter = 5, bool verbose = false)
        : matrix_(matrix)
        , vecspace_(vec)
        , n_(vec_dimension(vec))
        , max_iter_(max_iter)
        , verbose_(verbose) { }
        
        void operator()(const vector_type& u,
                        const magnitude_type& theta,
                        const vector_type& r, vector_type& t,
                        const magnitude_type& rel_tol)
        {
            jcd_solver_operator<Matrix, VS, vector_type> op(u, theta, r, matrix_);
            ietl_gmres gmres(max_iter_, verbose_);
            
            vector_type inh = -r;
            
            // initial guess for better convergence
            t = -r + ietl::dot(u,r)/ietl::dot(u,u)*u;
            if (max_iter_ > 0)
                t = gmres(op, inh, t, rel_tol);
        }
        
    private:
        Matrix const & matrix_;
        VS vecspace_;
        std::size_t n_, max_iter_;
        bool verbose_;
    };
    
    template<class Matrix, class VS>
    class jcd_solver
    {
    public:
        typedef typename vectorspace_traits<VS>::vector_type vector_type;
        typedef typename vectorspace_traits<VS>::scalar_type scalar_type;
        typedef typename ietl::number_traits<scalar_type>::magnitude_type magnitude_type;
        
        template<class Solver>
        jcd_solver(Matrix const & matrix,
                   VS const & vec,
                   Solver solv)
        : matrix_(matrix)
        , vecspace_(vec)
        , solv_(solv)
        , n_(vec_dimension(vec)) { }
        
        template<class Solver>
        void replace_solver(Solver solv) { solv_ = solv; }
        
        void operator()(const vector_type& u,
                        const magnitude_type& theta,
                        const vector_type& r, vector_type& t,
                        const magnitude_type& rel_tol)
        {
            jcd_solver_operator<Matrix, VS, vector_type> op(u, theta, r, matrix_);
            
            vector_type inh = -r;
            
            // initial guess for better convergence
            t = -r + ietl::dot(u,r)/ietl::dot(u,u)*u;
            t = solv_(op, inh, t, rel_tol);
        }
        
    private:
        Matrix const & matrix_;
        VS vecspace_;
        boost::function<vector_type(jcd_solver_operator<Matrix, VS, vector_type> const &, vector_type const &, vector_type const &, double)> solv_;
        std::size_t n_;
    };
    
    template <class MATRIX, class VS>
    class jacobi_davidson
    {
    public:
        typedef typename vectorspace_traits<VS>::vector_type vector_type;
        typedef typename vectorspace_traits<VS>::scalar_type scalar_type;
        typedef typename ietl::number_traits<scalar_type>::magnitude_type magnitude_type;
        
        
        jacobi_davidson(const MATRIX& matrix, 
                        const VS& vec,
                        DesiredEigenvalue desired = Largest);
        ~jacobi_davidson();
        
        template <class GEN, class SOLVER, class ITER>
        std::pair<magnitude_type, vector_type> calculate_eigenvalue(const GEN& gen, 
                                                                    SOLVER& solver,
                                                                    ITER& iter);
        
    private:
        void get_extremal_eigenvalue(magnitude_type& theta, std::vector<scalar_type>& s, int dim);
        MATRIX const & matrix_;
        VS vecspace_;
        int n_;
        FortranMatrix<scalar_type> M;
        magnitude_type atol_;
        DesiredEigenvalue desired_;
    };
    
    template <class MATRIX, class VS>
    jcd_simple_solver<MATRIX, VS>::jcd_simple_solver(const MATRIX& matrix, const VS& vec) :
    matrix_(matrix),
    vecspace_(vec)
    {
        n_ = vec_dimension(vecspace_);
    }
    
    template <class MATRIX, class VS>
    void jcd_simple_solver<MATRIX, VS>::operator()(const vector_type& u, const magnitude_type& theta, const vector_type& r, vector_type& t, const magnitude_type& rel_tol)
    {
       //for (int i=0;i<n_;i++)
         //  t[i] = -r[i] / ( matrix_(i,i) - theta );
        // std::cout << "Preconditioner, theta = " << theta << std::endl;
        // t = -1*r / (1-theta);
        t = -r + ietl::dot(u,r)/ietl::dot(u,u)*u;
    }
    
    template<class Matrix, class VS, class Vector>
    void jcd_solver_operator<Matrix, VS, Vector>::operator()(vector_type const & x, vector_type & y) const
    {
        // calculate (1-uu*)(A-theta*1)(1-uu*)
        
        vector_type t, t2, t3;
        // t2 = (1-uu*) x
        scalar_type ust = dot(u_, x);
        t2 = x - ust*u_;
        
        // y = (A-theta*1) t2
        mult(m_, t2, t3);
        y = t3 - theta_*t2;
        
        // t = (1-uu*) y
        ust = dot(u_, y);
        t = y - ust*u_;
        
        y = t;
    }
    
    template <class MATRIX, class VS>
    jcd_left_preconditioner<MATRIX, VS>::jcd_left_preconditioner(const MATRIX& matrix, const VS& vec, const int& max_iter) :
    K(matrix),
    vecspace_(vec),
    max_iter_(max_iter)
    {
        n_ = vec_dimension(vecspace_);
    }
    
    template <class MATRIX, class VS>
    void jcd_left_preconditioner<MATRIX, VS>::operator()(const vector_type& u, const magnitude_type& theta, const vector_type& r, vector_type& t, const magnitude_type& rel_tol)
    {
        // One-step approximation of Sleijpen and van der Vorst, with
        // K_theta = K - theta I:
        //   t = -K_theta^{-1} r + (u* K_theta^{-1} r)/(u* K_theta^{-1} u) K_theta^{-1} u,
        // which is orthogonal to u, and the exact correction for K = A.
        typedef Eigen::Matrix<scalar_type, Eigen::Dynamic, Eigen::Dynamic> dense_matrix;
        typedef Eigen::Matrix<scalar_type, Eigen::Dynamic, 1> dense_vector;
        dense_matrix Ktheta(n_, n_);
        for (int j = 0; j < n_; ++j)
            for (int i = 0; i < n_; ++i)
                Ktheta(i,j) = K(i,j);
        Ktheta.diagonal().array() -= theta;
        Eigen::PartialPivLU<dense_matrix> lu(Ktheta);
        
        dense_vector uu(n_), rr(n_);
        for (int i = 0; i < n_; ++i) {
            uu(i) = u[i];
            rr(i) = r[i];
        }
        dense_vector u_hat = lu.solve(uu);
        dense_vector r_hat = lu.solve(rr);
        scalar_type mu = uu.dot(u_hat);  // Eigen's dot conjugates the first argument
        dense_vector tt = -r_hat + (uu.dot(r_hat) / mu) * u_hat;
        if (!tt.allFinite())
            throw std::runtime_error("jcd_left_preconditioner: K - theta is singular");
        t = r;
        for (int i = 0; i < n_; ++i)
            t[i] = tt(i);
    }
    
    // C L A S S :   J A C O B I _ D A V I D S O N ////////////////////////////////////
    
    template <class MATRIX, class VS>
    jacobi_davidson<MATRIX, VS>::jacobi_davidson(const MATRIX& matrix, const VS& vec, DesiredEigenvalue desired) : 
    matrix_(matrix),
    vecspace_(vec),
    M(1,1),
    desired_(desired)
    {
        //      n_ = vecspace_.vec_dimension();
        n_ = vec_dimension(vecspace_);
    }
    
    template <class MATRIX, class VS>
    jacobi_davidson<MATRIX, VS>::~jacobi_davidson()
    {
        
    }
    
//    template<class Vector>
//    Vector orthogonalize(Vector input, std::vector<Vector> const & against)
//    {
//        
//    }
    
    template <class MATRIX, class VS> 
    template <class GEN, class SOLVER, class ITER>
    std::pair<typename jacobi_davidson<MATRIX,VS>::magnitude_type, typename jacobi_davidson<MATRIX,VS>::vector_type> 
    jacobi_davidson<MATRIX, VS>::calculate_eigenvalue(const GEN& gen,
                                                      SOLVER& solver,
                                                      ITER& iter)
    {
        vector_type t  = new_vector(vecspace_);
        vector_type u  = new_vector(vecspace_);
        vector_type uA = new_vector(vecspace_);
        // vector_type vA = new_vector(vecspace_);
        vector_type r  = new_vector(vecspace_);
        std::vector<scalar_type> s(iter.max_iterations());
        std::vector<vector_type> V(iter.max_iterations());
        std::vector<vector_type> VA(iter.max_iterations());
        unsigned int i,j;
        M.resize(iter.max_iterations(), iter.max_iterations());
        magnitude_type theta, tau;
        magnitude_type kappa = 0.25;
        magnitude_type rel_tol;
        atol_ = iter.absolute_tolerance();
        
        // Start with t=v_o, starting guess
        ietl::generate(t,gen);
        ietl::project(t,vecspace_);
        
        // Start iteration
        do
        {
            // Modified Gram-Schmidt Orthogonalization with Refinement
            tau = ietl::two_norm(t);
            for (i=1;i<=iter.iterations();i++)
                t -= ietl::dot(V[i-1],t)*V[i-1];
            if (ietl::two_norm(t) < kappa * tau)
                for (i=1;i<=iter.iterations();i++)
                    t -= ietl::dot(V[i-1],t) * V[i-1];
            
            // Project out orthogonal subspace
            ietl::project(t,vecspace_);
            
            // v_m = t / |t|_2,  v_m^A = A v_m
            V[iter.iterations()] = t/ietl::two_norm(t);
            ietl::mult(matrix_, V[iter.iterations()], VA[iter.iterations()]);
            
            // for i=1, ..., iter
            //   M_{i,m} = v_i ^\star v_m ^A
            // end for
            for (i=1;i<=iter.iterations()+1;i++)
                M(i-1,iter.iterations()) = ietl::dot(V[i-1], VA[iter.iterations()]);
            
            // compute the largest eigenpair (\theta, s) of M (|s|_2 = 1)
            get_extremal_eigenvalue(theta,s,iter.iterations()+1);
            
            // u = V s
            u = V[0] * s[0];
            for (j=1;j<=iter.iterations();j++)
                u += V[j] * s[j];
            
            // u^A = V^A s
            // ietl::mult(matrix_,u,uA);
            uA = VA[0] * s[0];
            for (j=1;j<=iter.iterations();++j)
                uA += VA[j] * s[j];
            
            ietl::project(uA,vecspace_);
            
            // r = u^A - \theta u
            r = uA-theta*u;
//            std::cout << "Iteration " << iter.iterations() << ", resid = " << ietl::two_norm(r) << std::endl;
            
            // if (|r|_2 < \epsilon) stop
            ++iter;
            if (iter.finished(ietl::two_norm(r),theta))
                break;
            
            // solve (approximately) a t orthogonal to u from
            //   (I-uu^\star)(A-\theta I)(I- uu^\star)t = -r
            rel_tol = 1. / pow(2.,double(iter.iterations()+1));
            vector_type told = t;
            // The solver amplifies the levels next to its shift. theta starts inside
            // the spectrum, where the search would settle on a level. So begin with a
            // Krylov space of 10 vectors, then shift outwards by |r| (see jd.h).
            const magnitude_type norm_r = ietl::two_norm(r);
            const magnitude_type shift = desired_ == Largest ? theta + norm_r : theta - norm_r;
            if (iter.iterations() < 10)
                t = r;
            else
                solver(u, shift, r, t, rel_tol);
            // std::cout << "Orthogonal? " << ietl::dot(t, u) << std::endl;
            // std::cout << "Expansion? " << ietl::dot(t, told) << std::endl;
        } while (true);
        
        // accept lambda=theta and x=u
        return std::make_pair(theta, u);
    }
    
    template <class MATRIX, class VS>
    void jacobi_davidson<MATRIX, VS>::get_extremal_eigenvalue(magnitude_type& theta, std::vector<scalar_type>& s, int dim)
    {
        // M holds the upper triangle of the projected Hermitian matrix.
        typedef Eigen::Matrix<scalar_type, Eigen::Dynamic, Eigen::Dynamic> dense_matrix;
        dense_matrix M_(dim, dim);
        for (int j = 0; j < dim; ++j)
            for (int i = 0; i <= j; ++i) {
                M_(i,j) = M(i,j);
                M_(j,i) = ietl::conj(M(i,j));
            }
        Eigen::SelfAdjointEigenSolver<dense_matrix> solver(M_);
        if (solver.info() != Eigen::Success)
            throw std::runtime_error("jacobi_davidson: the projected eigenproblem failed");
        // eigenvalues come in ascending order
        const int k = (desired_ == Largest) ? dim - 1 : 0;
        theta = solver.eigenvalues()(k);
        for (int i = 0; i < dim; ++i)
            s[i] = solver.eigenvectors()(i,k);
    }
    
}
#endif
