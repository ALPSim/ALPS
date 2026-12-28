// SPDX-License-Identifier: MIT

#include "test_matrices.hpp"

#include <ietl/bandlanczos.h>

#include <stdexcept>

using namespace ietl_test;

template <class T> class BandLanczos : public ::testing::Test {};
using Scalars = ::testing::Types<double, std::complex<double>>;
TYPED_TEST_SUITE(BandLanczos, Scalars);

// Two start vectors resolve a double level, which is the point of the method.
TYPED_TEST(BandLanczos, LowestLevelsWithDegeneracy)
{
    using T = TypeParam;
    const std::vector<double> low = {-3., -2., -2., -1.};
    const matrix<T> a = with_spectrum<T>(levels_below_band(low, 46));
    const space<T> vs(50);
    ietl::bandlanczos<matrix<T>, space<T>> solver(a, vs, 2);
    ietl::bandlanczos_iteration_nlowest<double> iter(100, 1e-10, 1e-9, 1e-8, true, 3);
    solver.calculate_eigenvalues(iter, generator<T>());
    ASSERT_EQ(solver.eigenvalues().size(), 3u);
    EXPECT_NEAR(solver.eigenvalues()[0], -3., 1e-10);
    EXPECT_NEAR(solver.eigenvalues()[1], -2., 1e-10);
    EXPECT_NEAR(solver.eigenvalues()[2], -1., 1e-10);
    EXPECT_EQ(solver.multiplicities()[0], 1);
    EXPECT_EQ(solver.multiplicities()[1], 2);
    EXPECT_EQ(solver.multiplicities()[2], 1);

    solver.calculate_eigenvectors(iter, generator<T>());
    ASSERT_EQ(solver.eigenvectors().size(), 3u);
    for (int i = 0; i < 3; ++i)
        EXPECT_LT(residual(a, solver.eigenvalues()[i], solver.eigenvectors()[i]), 1e-7);
}

TYPED_TEST(BandLanczos, HighestLevels)
{
    using T = TypeParam;
    std::vector<double> spectrum = levels_below_band({}, 47);
    spectrum.insert(spectrum.end(), {2., 3., 4.});
    const matrix<T> a = with_spectrum<T>(spectrum);
    const space<T> vs(50);
    ietl::bandlanczos<matrix<T>, space<T>> solver(a, vs, 2);
    ietl::bandlanczos_iteration_nhighest<double> iter(100, 1e-10, 1e-9, 1e-8, true, 2);
    solver.calculate_eigenvalues(iter, generator<T>());
    ASSERT_EQ(solver.eigenvalues().size(), 2u);
    EXPECT_NEAR(solver.eigenvalues()[0], 4., 1e-10);
    EXPECT_NEAR(solver.eigenvalues()[1], 3., 1e-10);
    solver.calculate_eigenvectors(iter, generator<T>());
    for (int i = 0; i < 2; ++i)
        EXPECT_LT(residual(a, solver.eigenvalues()[i], solver.eigenvectors()[i]), 1e-7);
}

// The block Krylov space of a small matrix is exhausted before max_iter.
TYPED_TEST(BandLanczos, SmallMatrixIsSolvedExactly)
{
    using T = TypeParam;
    const matrix<T> a = with_spectrum<T>({-1., 2., 2., 5.});
    const space<T> vs(4);
    ietl::bandlanczos<matrix<T>, space<T>> solver(a, vs, 2);
    ietl::bandlanczos_iteration_nlowest<double> iter(30, 1e-10, 1e-30, 1e-8, false, 3);
    solver.calculate_eigenvalues(iter, generator<T>());
    ASSERT_EQ(solver.eigenvalues().size(), 3u);
    EXPECT_NEAR(solver.eigenvalues()[0], -1., 1e-12);
    EXPECT_NEAR(solver.eigenvalues()[1], 2., 1e-12);
    EXPECT_NEAR(solver.eigenvalues()[2], 5., 1e-12);
    EXPECT_EQ(solver.multiplicities()[1], 2);
}

// The convergence test must not read before the first element of an eigenvector.
// Only the sanitizers see that reliably.
TEST(BandLanczosLimits, FewerLevelsThanStartVectors)
{
    const matrix<double> a = with_spectrum<double>({1., 2., 3., 4., 5., 6.});
    ietl::bandlanczos<matrix<double>, space<double>> solver(a, space<double>(6), 3);
    ietl::bandlanczos_iteration_nlowest<double> iter(50, 1e-8, 1e-10, 1e-10, true, 1);
    solver.calculate_eigenvalues(iter, generator<double>());
    EXPECT_NEAR(solver.eigenvalues().at(0), 1., 1e-9);
}

TEST(BandLanczosLimits, TooFewLevelsIsAnError)
{
    const matrix<double> a = matrix<double>::Identity(4, 4);
    ietl::bandlanczos<matrix<double>, space<double>> solver(a, space<double>(4), 2);
    ietl::bandlanczos_iteration_nlowest<double> iter(50, 1e-8, 1e-10, 1e-10, true, 2);
    EXPECT_THROW(solver.calculate_eigenvalues(iter, generator<double>()), std::runtime_error);
}
