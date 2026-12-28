/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 1997-2009 by Synge Todo <wistaria@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#ifndef LOOPER_LAPACK_H
#define LOOPER_LAPACK_H

#include <cmath>
#include <complex>
#include <stdexcept>

#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>
#include <Eigen/SVD>

//
// solve_llsp: solving linear least-squares problem
//

template <typename T, typename R, typename A>
inline T solve_llsp(
  const boost::numeric::ublas::matrix<T, R, A>& a,
  const boost::numeric::ublas::vector<T>& b,
  boost::numeric::ublas::vector<T>& x,
  double tol = 1.0e-10)
{
  typedef Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic> eigen_matrix;
  typedef Eigen::Matrix<T, Eigen::Dynamic, 1> eigen_vector;

  int const m = a.size1();
  int const n = a.size2();

  eigen_matrix ea(m, n);
  eigen_vector eb(m);
  for (int i = 0; i < m; ++i) {
    eb(i) = b(i);
    for (int j = 0; j < n; ++j) ea(i,j) = a(i,j);
  }

  // SVD; singular values below tol times the largest one count as zero
  Eigen::JacobiSVD<eigen_matrix> svd(ea, Eigen::ComputeThinU | Eigen::ComputeThinV);
  svd.setThreshold(tol);
  eigen_vector const ex = svd.solve(eb);
  for (int i = 0; i < n; ++i) x(i) = ex(i);

  // return the condition number of the Matrix A, i.e. sigma(max)/sigma(min)
  return svd.singularValues()(0) / svd.singularValues()(svd.singularValues().size()-1);
}

#endif // ! LOOPER_LAPACK_H
