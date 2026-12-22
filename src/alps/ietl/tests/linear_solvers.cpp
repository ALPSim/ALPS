// SPDX-License-Identifier: MIT

#include "test_matrices.hpp"

#include <ietl/bicgstabl.h>
#include <ietl/cg.h>
#include <ietl/gmres.h>

using namespace ietl_test;

template <class T> class LinearSolvers : public ::testing::Test {
protected:
    static constexpr std::size_t n = 40;
    static constexpr double tolerance = 1e-9;
    const vector<T> b = random_vector<T>(n, 5);
    const vector<T> x0 = random_vector<T>(n, 6);

    static matrix<T> general()
    {
        matrix<T> a = 6. * matrix<T>::Identity(n, n);
        generator<T> gen(3);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                a(i, j) += gen();
        return a;
    }
    double error(matrix<T> const& a, vector<T> const& x) const
    {
        return (b - a * x).norm();
    }
};
using Scalars = ::testing::Types<double, std::complex<double>>;
TYPED_TEST_SUITE(LinearSolvers, Scalars);

// abs_tol bounds the norm of the residual b - A x.
// GMRES needs at most n steps.
TYPED_TEST(LinearSolvers, GmresReachesTheTolerance)
{
    const auto a = this->general();
    const auto x = ietl::ietl_gmres(this->n)(a, this->b, this->x0, this->tolerance);
    EXPECT_LT(this->error(a, x), 2 * this->tolerance);
}

TYPED_TEST(LinearSolvers, BicgstablReachesTheTolerance)
{
    const auto a = this->general();
    for (unsigned l : {1u, 2u, 4u}) {
        const auto x = ietl::ietl_bicgstabl<TypeParam>(l, 200)(a, this->b, this->x0, this->tolerance);
        EXPECT_LT(this->error(a, x), 2 * this->tolerance) << "l = " << l;
    }
}

TYPED_TEST(LinearSolvers, CgReachesTheTolerance)
{
    std::vector<double> spectrum;
    for (std::size_t i = 0; i < this->n; ++i)
        spectrum.push_back(1. + i);
    const auto a = with_spectrum<TypeParam>(spectrum);
    const auto x = ietl::ietl_cg(200)(a, this->b, this->x0, this->tolerance);
    EXPECT_LT(this->error(a, x), 2 * this->tolerance);
}

// A multiple of the identity is solved by the first Krylov vector.
TYPED_TEST(LinearSolvers, OneStepSolution)
{
    using T = TypeParam;
    const matrix<T> a = 2. * matrix<T>::Identity(this->n, this->n);
    EXPECT_LT(this->error(a, ietl::ietl_gmres(10)(a, this->b, this->x0, 1e-12)), 1e-12);
    EXPECT_LT(this->error(a, ietl::ietl_cg(10)(a, this->b, this->x0, 1e-12)), 1e-12);
    for (unsigned l : {1u, 2u})
        EXPECT_LT(this->error(a, ietl::ietl_bicgstabl<T>(l, 10)(a, this->b, this->x0, 1e-12)), 1e-12);
}

// Singular systems without a solution: GMRES returns the least-squares solution
// in its Krylov space. Rounding leaves the vanishing pivot at about 1e-17, not 0.
TYPED_TEST(LinearSolvers, GmresWithASingularMatrix)
{
    using T = TypeParam;
    const vector<T> zero = vector<T>::Zero(2);
    matrix<T> a = matrix<T>::Zero(2, 2);
    a(0, 0) = 1.;
    vector<T> b(2);
    for (double b0 : {0., 1.}) {
        b << b0, 1.;
        const vector<T> x = ietl::ietl_gmres(5)(a, b, zero, 1e-10);
        EXPECT_LT((x - b0 * b).norm(), 1e-12) << "b0 = " << b0;
    }

    a.setConstant(0.1);
    b << 1., 0.3;
    const vector<T> x = ietl::ietl_gmres(5)(a, b, zero, 1e-10);
    EXPECT_LT((x - 5. * b).norm(), 1e-12);
}
