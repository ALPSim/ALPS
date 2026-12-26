/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 1997-2006 by Synge Todo <wistaria@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#ifndef LOOPER_LAPACK_H
#define LOOPER_LAPACK_H

#include <cassert>
#include <cmath>
#include <complex>
#include <stdexcept>

#include <Eigen/SVD>

namespace looper {

//
// solve_llsp: solving linear least-squares problem
//

template <typename T>
inline double solve_llsp(
  const Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>& a,
  const Eigen::Matrix<T, Eigen::Dynamic, 1>& b,
  Eigen::Matrix<T, Eigen::Dynamic, 1>& x,
  double tol = 1.0e-10)
{
  // SVD; singular values below tol times the largest one count as zero
  Eigen::JacobiSVD<Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic> >
    svd(a, Eigen::ComputeThinU | Eigen::ComputeThinV);
  svd.setThreshold(tol);
  x = svd.solve(b);

  // return residual
  return (a * x - b).norm();
}

} // end namespace looper

#endif // ! LOOPER_LAPACK_H
