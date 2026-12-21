/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                                 *
 * ALPS Project: Algorithms and Libraries for Physics Simulations                  *
 *                                                                                 *
 * ALPS Libraries                                                                  *
 *                                                                                 *
 * Copyright (C) 2010 - 2013 by Andreas Hehn <hehn@phys.ethz.ch>                   *
 *                                                                                 *
 * ALPS Project: https://alps.comp-phys.org/                                       *
 * SPDX-License-Identifier: MIT                                                    *
 *                                                                                 *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef ALPS_NUMERIC_MATRIX_GEMM_HPP
#define ALPS_NUMERIC_MATRIX_GEMM_HPP
#include <alps/numeric/lapack.hpp>
#include <alps/numeric/matrix/detail/debug_output.hpp>
#include <alps/numeric/matrix/is_blas_dispatchable.hpp>
#include <algorithm>
#include <cassert>


namespace alps {
namespace numeric {

    template <typename T, typename MemoryBlock> class matrix;
    template <typename Matrix> class transpose_view;

    namespace detail {
        // How BLAS reads a factor of a product: the stored matrix, its leading
        // dimension, and whether the factor is that matrix or its transpose.
        template <typename T>
        struct blas_operand
        {
            const T* data;
            int leading_dimension;
            char trans;
        };

        template <typename T, typename MemoryBlock>
        blas_operand<T> make_blas_operand(matrix<T,MemoryBlock> const& m)
        {
            return { &m(0,0), lapack::to_int(m.stride2()), 'N' };
        }

        template <typename T, typename MemoryBlock>
        blas_operand<T> make_blas_operand(transpose_view<matrix<T,MemoryBlock> > const& m)
        {
            return { &m(0,0), lapack::to_int(m.stride1()), 'T' };
        }
    } // namespace detail

    //
    // Default matrix matrix multiplication implementations
    // May be overlaoded for special Matrix types
    //

    template<typename MatrixA, typename MatrixB, typename MatrixC>
    void gemm(MatrixA const& a, MatrixB const& b, MatrixC& c, boost::mpl::false_)
    {
        using std::fill;
        assert( num_cols(a) == num_rows(b) );
        assert( num_rows(c) == num_rows(a) );
        assert( num_cols(c) == num_cols(b) );
        // Simple matrix matrix multiplication
        for(std::size_t j=0; j < num_cols(b); ++j)
        {
            std::pair<typename MatrixC::col_element_iterator,typename MatrixC::col_element_iterator> range = col(c,j);
            fill(range.first, range.second, typename MatrixC::value_type(0));
            for(std::size_t k=0; k < num_cols(a); ++k)
                for(std::size_t i=0; i < num_rows(a); ++i)
                    c(i,j) += a(i,k) * b(k,j);
        }
    }


    template<typename MatrixA, typename MatrixB, typename MatrixC>
    void gemm(MatrixA const& a, MatrixB const& b, MatrixC& c, boost::mpl::true_)
    {
        ALPS_NUMERIC_MATRIX_DEBUG_OUTPUT( "using blas gemm for " << typeid(a).name() << " " << typeid(b).name() << " -> " << typeid(c).name() );
        typedef typename MatrixA::value_type value_type;
        if (num_rows(c) == 0 || num_cols(c) == 0)
            return;
        if (num_cols(a) == 0)
        {
            // An empty sum: BLAS has no valid leading dimension for empty factors.
            for(std::size_t j=0; j < num_cols(c); ++j)
                for(std::size_t i=0; i < num_rows(c); ++i)
                    c(i,j) = value_type(0);
            return;
        }
        const detail::blas_operand<value_type> oa = detail::make_blas_operand(a);
        const detail::blas_operand<value_type> ob = detail::make_blas_operand(b);
        lapack::gemm(oa.trans, ob.trans,
                     lapack::to_int(num_rows(c)), lapack::to_int(num_cols(c)), lapack::to_int(num_cols(a)),
                     value_type(1), oa.data, oa.leading_dimension, ob.data, ob.leading_dimension,
                     value_type(0), &c(0,0), lapack::to_int(c.stride2()));
    }

    // The classic gemm - as known from Fortran - writing the result to argument c
    template<typename MatrixA, typename MatrixB, typename MatrixC>
    void gemm(MatrixA const & a, MatrixB const & b, MatrixC & c)
    {
        assert( num_cols(a) == num_rows(b) );
        assert( num_rows(c) == num_rows(a) );
        assert( num_cols(c) == num_cols(b) );
        // TODO this check should also involve MatrixC
        gemm(a,b,c,is_blas_dispatchable<MatrixA,MatrixB>());
    }

} // end namespace numeric
} // end namespace alps

#endif // ALPS_NUMERIC_MATRIX_GEMM_HPP
