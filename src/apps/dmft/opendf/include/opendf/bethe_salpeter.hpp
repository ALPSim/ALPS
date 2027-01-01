/*****************************************************************************
 *
 * ALPS DMFT Project: OpenDF
 *
 * Copyright (C) 2015-2017 by Andrey E. Antipov
 * Copyright (C) 2026 by the ALPS collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

#pragma once

#include <Eigen/Core>

#include <complex>

namespace opendf {

using matrix_type = Eigen::MatrixXcd;

/// The ladder (Bethe-Salpeter) equation  F = V + V chi F  for a vertex V and a bubble chi
/// that is diagonal in the fermionic frequency:  F = (1 - V chi)^{-1} V.
///
/// The ladder series converges only when all eigenvalues of V chi have modulus below one;
/// an eigenvalue with real part 1 marks an instability, and beyond it the ladder sum has no
/// physical meaning. Neither solver hides that: check converged() or leading_eigenvalue().
class bethe_salpeter {
public:
    /// The vertex is not copied and must outlive this object.
    bethe_salpeter(Eigen::VectorXcd const& bubble, matrix_type const& vertex);
    bethe_salpeter(Eigen::VectorXcd const&, matrix_type&&) = delete;

    /// F by LU decomposition of (1 - V chi). If det is given, it receives det(1 - V chi).
    /// The result is meaningless if the matrix is singular: check the determinant or
    /// leading_eigenvalue().
    matrix_type solve_inversion(std::complex<double>* det = nullptr) const;

    /// F by fixed-point iteration, F <- mix (V + V chi F) + (1 - mix) F, starting from V,
    /// for at most n_iter iterations or until the change (Frobenius norm) is below tol.
    /// converged() tells afterwards whether tol was reached. A series that diverges also ends
    /// when the change exceeds 1e100, so that the result stays finite.
    matrix_type solve_iterations(int n_iter, double mix, double tol = 1e-8);
    bool converged() const { return converged_; }

    /// The second-order term V chi V.
    matrix_type second_order() const;

    /// The eigenvalue of V chi with the largest real part. NaN if V chi is not finite, or if
    /// the eigenvalue solver does not converge: then the eigenvalue is unknown, which says
    /// nothing about F. max_iterations limits the solver (0: its default).
    std::complex<double> leading_eigenvalue(int max_iterations = 0) const;

private:
    Eigen::VectorXcd bubble_;
    matrix_type const& vertex_;
    bool converged_ = false;
};

} // namespace opendf
