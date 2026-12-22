/***************************************************************************
 * $Id$
 *
 * Copyright (C) 2026 ALPS Collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 **************************************************************************/

#ifndef ALPS_EXPRESSION_EIGEN_H
#define ALPS_EXPRESSION_EIGEN_H

// Lets Eigen matrices hold symbolic expressions, for example
// Eigen::SparseMatrix<alps::Expression> as the matrix type of
// alps::hamiltonian_matrix.

#include <alps/expression/expression.h>
#include <Eigen/Core>

namespace Eigen {

template <class T>
struct NumTraits<alps::expression::Expression<T> > : GenericNumTraits<alps::expression::Expression<T> >
{
  typedef alps::expression::Expression<T> Real;
  typedef alps::expression::Expression<T> NonInteger;
  typedef alps::expression::Expression<T> Nested;
  typedef alps::expression::Expression<T> Literal;
  enum {
    IsComplex = 0,
    IsInteger = 0,
    IsSigned = 1,
    RequireInitialization = 1,
    ReadCost = HugeCost,
    AddCost = HugeCost,
    MulCost = HugeCost
  };
  static int digits10() { return 0; }
};

} // end namespace Eigen

#endif // ALPS_EXPRESSION_EIGEN_H
