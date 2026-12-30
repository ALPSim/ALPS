// SPDX-License-Identifier: MIT

#include "test_matrices.hpp"

#include <ietl/simple_arnoldi.h>

using namespace ietl_test;

// Q T Q^H with T block upper triangular: non-normal, known eigenvalues.
template <class T>
matrix<T> similar_to(matrix<T> const& triangular)
{
    const std::size_t n = triangular.rows();
    matrix<T> a = triangular;
    for (unsigned k = 0; k < 3; ++k) {
        vector<T> w = random_vector<T>(n, 20 + k);
        w /= w.norm();
        const matrix<T> h = matrix<T>::Identity(n, n) - 2. * w * w.adjoint();
        const matrix<T> ha = h * a;
        a = ha * h;
    }
    return a;
}

template <class T>
std::vector<std::complex<double>> leading(matrix<T>& a, unsigned count, int& error)
{
    space<T> vs(a.rows());
    generator<T> gen;
    ietl::simple_arnoldi<matrix<T>, space<T>, generator<T>> solver(a, vs, gen);
    ietl::arnoldi_iteration<double> iter(a.rows(), count, 1e-10, 1e-10);
    solver.calculate_eigenvalues(iter);
    error = iter.error_code();
    std::vector<std::complex<double>> result;
    for (unsigned i = 0; i < count; ++i)
        result.push_back(solver.get_eigenvalue(i));
    return result;
}

// The requested eigenvalues are those with the largest real part, here 5 and
// 3 +- 2i. The seven far to the left converge first and must not count.
TEST(Arnoldi, RealMatrixWithAComplexPair)
{
    const std::size_t n = 60;
    matrix<double> t = matrix<double>::Zero(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        t(i, i) = i < 10 ? -1000. - 100. * i : 2. - 0.05 * i;
        if (i + 1 < n)
            t(i, i + 1) = 0.3;
    }
    t(0, 0) = 5.;
    t(1, 1) = t(2, 2) = 3.;
    t(1, 2) = 2.;
    t(2, 1) = -2.; // 3 +- 2i
    matrix<double> a = similar_to(t);
    int error;
    const auto found = leading(a, 3, error);
    EXPECT_EQ(error, 0);
    EXPECT_NEAR(std::abs(found[0] - 5.), 0., 1e-7);
    EXPECT_NEAR(found[1].real(), 3., 1e-7);
    EXPECT_NEAR(std::abs(found[1].imag()), 2., 1e-7);
    EXPECT_NEAR(std::abs(found[2] - std::conj(found[1])), 0., 1e-7);
}

TEST(Arnoldi, ComplexMatrix)
{
    using C = std::complex<double>;
    const std::size_t n = 60;
    matrix<C> t = matrix<C>::Zero(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        t(i, i) = C(-double(i), 0.5 * (i % 3));
        if (i + 1 < n)
            t(i, i + 1) = C(0.2, 0.1);
    }
    t(0, 0) = C(5., 1.);
    t(1, 1) = C(3., -2.);
    matrix<C> a = similar_to(t);
    int error;
    const auto found = leading(a, 2, error);
    EXPECT_EQ(error, 0);
    EXPECT_NEAR(std::abs(found[0] - C(5., 1.)), 0., 1e-8);
    EXPECT_NEAR(std::abs(found[1] - C(3., -2.)), 0., 1e-8);
}

// The Krylov space of diag(1,2,3,3,3,3) has dimension 3: the recursion ends
// there, with exact eigenvalues.
TEST(Arnoldi, InvariantSubspace)
{
    matrix<double> a = matrix<double>::Zero(6, 6);
    for (int i = 0; i < 6; ++i)
        a(i, i) = std::min(i + 1, 3);
    int error;
    const auto found = leading(a, 2, error);
    EXPECT_EQ(error, 0);
    EXPECT_NEAR(std::abs(found[0] - 3.), 0., 1e-10);
    EXPECT_NEAR(std::abs(found[1] - 2.), 0., 1e-10);
}

// A spectrum far from zero: each new vector is a small difference of large ones.
// Orthogonalized only once, it gave the eigenvalues 0 and 0.
TEST(Arnoldi, SpectrumFarFromZero)
{
    const std::size_t n = 60;
    matrix<double> a = matrix<double>::Zero(n, n);
    for (std::size_t i = 0; i < n; ++i)
        a(i, i) = -100. - double(i * i) / (n * n);
    a(0, 0) = -99.;
    int error;
    const auto found = leading(a, 2, error);
    EXPECT_EQ(error, 0);
    EXPECT_NEAR(std::abs(found[0] - a(0, 0)), 0., 1e-8);
    EXPECT_NEAR(std::abs(found[1] - a(1, 1)), 0., 1e-8);
}
