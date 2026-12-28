/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 1994-2003 by Matthias Troyer <troyer@itp.phys.ethz.ch>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id$ */

#include <alps/expression.h>

#include <alps/model/hamiltonian_matrix.hpp>


int main()
{
#ifndef BOOST_NO_EXCEPTIONS
try {
#endif

  alps::Parameters parms;
  std::cin >> parms;

  alps::hamiltonian_matrix<Eigen::SparseMatrix<alps::Expression, Eigen::RowMajor> > ham(parms);

  // print all elements of the sparse matrix, one row per line
  std::cout << Eigen::Matrix<alps::Expression, Eigen::Dynamic, Eigen::Dynamic>(ham.matrix()).format(
                 Eigen::IOFormat(Eigen::StreamPrecision, Eigen::DontAlignCols, ", ", "\n", "[", "]")) << "\n";

#ifndef BOOST_NO_EXCEPTIONS
}
catch (std::exception& exc) {
  std::cerr << exc.what() << "\n";
  return -1;
}
catch (...) {
  std::cerr << "Fatal Error: Unknown Exception!\n";
  return -2;
}
#endif
}

