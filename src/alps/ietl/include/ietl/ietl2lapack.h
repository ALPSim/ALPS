/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 2001-2010 by Prakash Dayal <prakash@comp-phys.org>,
*                            Matthias Troyer <troyer@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id: ietl2lapack.h,v 1.9 2003/12/05 09:24:01 tprosser Exp $ */

#ifndef IETL_LAPACK_H
#define IETL_LAPACK_H

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cstddef>
#include <vector>
#include <cassert>

#undef minor

// Eigenvalues and eigenvectors of the Lanczos tridiagonal matrix, computed
// with Eigen's symmetric tridiagonal QR solver. The functions keep the names
// and conventions of the LAPACK routine dstev that they used to call: the
// eigenvalues come in ascending order, and the return value is 0 on success.

namespace ietl2lapack {

  namespace detail {
    template <class Vector>
    int stev(const Vector& alpha, const Vector& beta, Vector& eval,
             typename Vector::value_type* z, std::size_t ldz, std::ptrdiff_t size) {
      typedef typename Vector::value_type real_type;
      typedef Eigen::Matrix<real_type, Eigen::Dynamic, Eigen::Dynamic> matrix_type;
      typedef Eigen::Matrix<real_type, Eigen::Dynamic, 1> vector_type;
      assert(size >= 0);
      const std::size_t n = size > 0 ? std::size_t(size) : alpha.size();
      assert(eval.size() >= n);
      assert(alpha.size() >= n);
      assert(beta.size() >= n);
      if (n == 0) return 0;
      // Eigen's tridiagonal solver does not scale its input, and its deflation
      // test is not scale invariant: it loses accuracy on matrices with very
      // small entries and fails on very large ones. So solve T / |T|_max.
      vector_type diagonal = Eigen::Map<const vector_type>(&alpha[0], n);
      vector_type subdiagonal = Eigen::Map<const vector_type>(n > 1 ? &beta[0] : 0, n - 1);
      real_type scale = diagonal.cwiseAbs().maxCoeff();
      if (n > 1) scale = (std::max)(scale, subdiagonal.cwiseAbs().maxCoeff());
      if (!(scale > 0)) scale = 1;  // the zero matrix
      diagonal /= scale;
      subdiagonal /= scale;
      Eigen::SelfAdjointEigenSolver<matrix_type> solver;
      solver.computeFromTridiagonal(diagonal, subdiagonal,
                                    z ? Eigen::ComputeEigenvectors : Eigen::EigenvaluesOnly);
      if (solver.info() != Eigen::Success) return 1;
      Eigen::Map<vector_type>(&eval[0], n) = scale * solver.eigenvalues();
      if (z)
        Eigen::Map<matrix_type, 0, Eigen::OuterStride<> >(z, n, n, Eigen::OuterStride<>(ldz))
          = solver.eigenvectors();
      return 0;
    }
  }

  /// Eigenvalues of the n x n tridiagonal matrix with diagonal alpha and
  /// subdiagonal beta (n = 0: the size of alpha).
  template<class Vector>
    int stev(const Vector& alpha, const Vector& beta, Vector& eval, std::ptrdiff_t n) {
    return detail::stev(alpha, beta, eval, 0, 1, n);
  }

  /// As above; the columns of z are the orthonormal eigenvectors.
  template<class Vector, class FortranMatrix>
    int stev(const Vector& alpha, const Vector& beta, Vector& eval, FortranMatrix& z, std::ptrdiff_t n) {
    return detail::stev(alpha, beta, eval, z.data(), z.minor(), n);
  }

}
#endif
