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

#include "opendf/bethe_salpeter.hpp"

#include <Eigen/Eigenvalues>
#include <Eigen/LU>

#include <limits>
#include <stdexcept>

namespace opendf {

bethe_salpeter::bethe_salpeter(Eigen::VectorXcd const& bubble, matrix_type const& vertex)
    : bubble_(bubble), vertex_(vertex)
{
    if (vertex.rows() != vertex.cols() || vertex.rows() != bubble.size())
        throw std::invalid_argument("bethe_salpeter: the vertex must be square and match the bubble");
}

matrix_type bethe_salpeter::solve_inversion(std::complex<double>* det) const
{
    const Eigen::Index n = vertex_.rows();
    matrix_type one_minus = matrix_type::Identity(n, n) - vertex_ * bubble_.asDiagonal();
    Eigen::PartialPivLU<matrix_type> lu(one_minus);
    if (det) *det = lu.determinant();
    return lu.solve(vertex_);
}

matrix_type bethe_salpeter::solve_iterations(int n_iter, double mix, double tol)
{
    const matrix_type v_chi = vertex_ * bubble_.asDiagonal();
    matrix_type f = vertex_;
    converged_ = false;
    for (int n = 0; n < n_iter && !converged_; ++n) {
        matrix_type f_new = (vertex_ + v_chi * f) * mix + (1.0 - mix) * f;
        const double change = (f_new - f).norm();
        converged_ = change <= tol;
        f.swap(f_new);
        if (!(change < 1e100)) break; // diverges: stop before the numbers overflow
    }
    return f;
}

matrix_type bethe_salpeter::second_order() const { return vertex_ * bubble_.asDiagonal() * vertex_; }

std::complex<double> bethe_salpeter::leading_eigenvalue(int max_iterations) const
{
    // chi^1/2 V chi^1/2 has the eigenvalues of V chi and is better balanced: on V chi itself the
    // QR iteration can stall, for example for a V that does not depend on frequency (rank one).
    const Eigen::VectorXcd root = bubble_.array().sqrt();
    const matrix_type kernel = root.asDiagonal() * vertex_ * root.asDiagonal();
    if (!kernel.allFinite()) return std::numeric_limits<double>::quiet_NaN();
    Eigen::ComplexEigenSolver<matrix_type> es(kernel.rows());
    if (max_iterations > 0) es.setMaxIterations(max_iterations);
    es.compute(kernel, false);
    if (es.info() != Eigen::Success) return std::numeric_limits<double>::quiet_NaN();
    auto const& ev = es.eigenvalues();
    std::complex<double> lead = ev[0];
    for (Eigen::Index i = 1; i < ev.size(); ++i) {
        // of a (numerically) degenerate pair, e.g. complex conjugates: the larger imaginary part
        const double tie = 1e-10 * (1.0 + std::abs(lead.real()));
        if (ev[i].real() > lead.real() + tie || (ev[i].real() > lead.real() - tie && ev[i].imag() > lead.imag()))
            lead = ev[i];
    }
    return lead;
}

} // namespace opendf
