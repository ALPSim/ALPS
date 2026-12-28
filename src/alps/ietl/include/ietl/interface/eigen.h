/***************************************************************************
 * $Id$
 *
 * Copyright (C) 2026 ALPS Collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 **************************************************************************/

#ifndef IETL_INTERFACE_EIGEN_H
#define IETL_INTERFACE_EIGEN_H

// The IETL solvers on Eigen: column vectors Eigen::Matrix<T, Dynamic, 1> with
// any Eigen matrix, dense or sparse. A row-major sparse matrix gives the
// fastest product with a vector.

#include <Eigen/Core>
#include <algorithm>
#include <ietl/traits.h>

namespace ietl {

    template <class T, class Gen>
    inline void generate(Eigen::Matrix<T, Eigen::Dynamic, 1>& c, const Gen& gen) {
        std::generate(c.data(), c.data() + c.size(), gen);
    }

    template <class T>
    inline void clear(Eigen::Matrix<T, Eigen::Dynamic, 1>& c) {
        c.setZero();
    }

    /// the scalar product <x|y>, antilinear in x
    template <class T>
    inline T dot(Eigen::Matrix<T, Eigen::Dynamic, 1> const& x,
                 Eigen::Matrix<T, Eigen::Dynamic, 1> const& y) {
        return x.dot(y);
    }

    template <class T>
    inline typename number_traits<T>::magnitude_type
    two_norm(Eigen::Matrix<T, Eigen::Dynamic, 1> const& x) {
        return x.norm();
    }

    template <class T>
    inline void copy(Eigen::Matrix<T, Eigen::Dynamic, 1> const& x,
                     Eigen::Matrix<T, Eigen::Dynamic, 1>& y) {
        y = x;
    }

    /// y = m x; x and y must be different vectors
    template <class M, class T>
    inline void mult(Eigen::EigenBase<M> const& m,
                     Eigen::Matrix<T, Eigen::Dynamic, 1> const& x,
                     Eigen::Matrix<T, Eigen::Dynamic, 1>& y) {
        y.noalias() = m.derived() * x;
    }
}

#endif // IETL_INTERFACE_EIGEN_H
