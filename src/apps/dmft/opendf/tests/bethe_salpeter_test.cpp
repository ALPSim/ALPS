/*****************************************************************************
 *
 * ALPS DMFT Project: OpenDF
 *
 * Copyright (C) 2026 by the ALPS collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

#include <opendf/bethe_salpeter.hpp>

#include <gtest/gtest.h>

using namespace opendf;

// For a diagonal problem the ladder is a geometric series: F = v / (1 - v chi).
TEST(bethe_salpeter, diagonal_problem)
{
    Eigen::VectorXcd chi(3);
    chi << 0.5, std::complex<double>(0.2, 0.1), -0.4;
    matrix_type v = matrix_type::Zero(3, 3);
    v.diagonal() << 0.8, 1.5, 2.0;
    bethe_salpeter bs(chi, v);
    std::complex<double> det;
    const matrix_type f = bs.solve_inversion(&det);
    std::complex<double> expected_det = 1.0;
    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(std::abs(f(i, i) - v(i, i) / (1.0 - v(i, i) * chi[i])), 0.0, 1e-14);
        EXPECT_NEAR(std::abs(bs.second_order()(i, i) - v(i, i) * chi[i] * v(i, i)), 0.0, 1e-14);
        expected_det *= 1.0 - v(i, i) * chi[i];
    }
    EXPECT_NEAR(std::abs(det - expected_det), 0.0, 1e-14);
    EXPECT_NEAR(std::abs(bs.leading_eigenvalue() - 0.4), 0.0, 1e-14); // 0.8 * 0.5

    const matrix_type f_iter = bs.solve_iterations(200, 1.0);
    EXPECT_TRUE(bs.converged());
    EXPECT_LT((f - f_iter).norm(), 1e-7);
}

TEST(bethe_salpeter, iteration_matches_inversion_for_a_full_matrix)
{
    const int n = 6;
    matrix_type v(n, n);
    Eigen::VectorXcd chi(n);
    for (int i = 0; i < n; ++i) {
        chi[i] = std::complex<double>(0.1 + 0.02 * i, 0.01 * i);
        for (int j = 0; j < n; ++j) v(i, j) = std::complex<double>(0.3 / (1 + i + j), 0.05 * (i - j));
    }
    bethe_salpeter bs(chi, v);
    const matrix_type f = bs.solve_inversion();
    // F = V + V chi F
    EXPECT_LT((f - v - v * chi.asDiagonal() * f).norm(), 1e-13);
    const matrix_type f_iter = bs.solve_iterations(500, 0.7);
    EXPECT_TRUE(bs.converged());
    EXPECT_LT((f - f_iter).norm(), 1e-6);
}

// A constant (rank-one) vertex c gives F = c / (1 - c sum_w chi(w)) in every element.
TEST(bethe_salpeter, constant_vertex_closed_form)
{
    const int n = 5;
    Eigen::VectorXcd chi(n);
    for (int i = 0; i < n; ++i) chi[i] = std::complex<double>(0.05 * (i + 1), -0.02 * i);
    const std::complex<double> c(0.9, 0.1);
    const matrix_type v = matrix_type::Constant(n, n, c);
    bethe_salpeter bs(chi, v);
    const std::complex<double> expected = c / (1.0 - c * chi.sum());
    EXPECT_LT((bs.solve_inversion() - matrix_type::Constant(n, n, expected)).norm(), 1e-13);
    EXPECT_NEAR(std::abs(bs.leading_eigenvalue() - c * chi.sum()), 0.0, 1e-13);
}

// Two eigenvalues beyond 1: the determinant of 1 - V chi is positive, so its sign does not
// reveal the divergence; the leading eigenvalue does, and the iteration does not converge.
TEST(bethe_salpeter, divergence_with_positive_determinant)
{
    Eigen::VectorXcd chi = Eigen::VectorXcd::Ones(3);
    matrix_type v = matrix_type::Zero(3, 3);
    v.diagonal() << 2.0, 3.0, 0.5;
    bethe_salpeter bs(chi, v);
    std::complex<double> det;
    bs.solve_inversion(&det);
    EXPECT_GT(det.real(), 0.0);
    EXPECT_NEAR(bs.leading_eigenvalue().real(), 3.0, 1e-13);
    bs.solve_iterations(50, 1.0);
    EXPECT_FALSE(bs.converged());
    EXPECT_TRUE(bs.solve_iterations(1000, 1.0).allFinite()); // 3^1000 is not a double
    EXPECT_FALSE(bs.converged());
}

TEST(bethe_salpeter, size_mismatch)
{
    Eigen::VectorXcd chi = Eigen::VectorXcd::Ones(2);
    matrix_type v = matrix_type::Zero(3, 3);
    EXPECT_THROW({ bethe_salpeter bs(chi, v); }, std::invalid_argument);
}
