// SPDX-License-Identifier: MIT

#include "test_matrices.hpp"

#include <ietl/iteration.h>
#include <ietl/lanczos.h>

#include <iterator>

using namespace ietl_test;

template <class T> class Lanczos : public ::testing::Test {};
using Scalars = ::testing::Types<double, std::complex<double>>;
TYPED_TEST_SUITE(Lanczos, Scalars);

// Levels closer than eps^(2/3) |lambda|_max, about 1e-10 here, count as one.

TYPED_TEST(Lanczos, LowestLevelsAndVectors)
{
    using T = TypeParam;
    const std::vector<double> low = {-3., -2.5, -1.};
    const matrix<T> a = with_spectrum<T>(levels_below_band(low, 97));
    const space<T> vs(100);
    ietl::lanczos<matrix<T>, space<T>> solver(a, vs);
    ietl::lanczos_iteration_nlowest<double> iter(300, 3);
    solver.calculate_eigenvalues(iter, generator<T>());
    EXPECT_EQ(iter.error_code(), 0);
    const std::vector<double> found(solver.eigenvalues().begin(), solver.eigenvalues().begin() + 3);

    std::vector<vector<T>> vectors;
    ietl::Info<double> info;
    solver.eigenvectors(found.begin(), found.end(), std::back_inserter(vectors), info, generator<T>());
    ASSERT_EQ(vectors.size(), 3u);
    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(found[i], low[i], 1e-9);
        EXPECT_EQ(info.error_info(i), ietl::Info<double>::ok);
        EXPECT_NEAR(vectors[i].norm(), 1., 1e-8);
        EXPECT_LT(residual(a, low[i], vectors[i]), 1e-8);
    }
}

TYPED_TEST(Lanczos, HighestLevels)
{
    using T = TypeParam;
    std::vector<double> spectrum = levels_below_band({}, 97);
    spectrum.insert(spectrum.end(), {2., 3.5, 4.});
    const matrix<T> a = with_spectrum<T>(spectrum);
    const space<T> vs(100);
    ietl::lanczos<matrix<T>, space<T>> solver(a, vs);
    ietl::lanczos_iteration_nhighest<double> iter(300, 3);
    solver.calculate_eigenvalues(iter, generator<T>());
    EXPECT_EQ(iter.error_code(), 0);
    const std::vector<double>& found = solver.eigenvalues();
    ASSERT_GE(found.size(), 3u);
    EXPECT_NEAR(found[found.size() - 1], 4., 1e-9);
    EXPECT_NEAR(found[found.size() - 2], 3.5, 1e-9);
    EXPECT_NEAR(found[found.size() - 3], 2., 1e-9);
}

// Adding a constant to the matrix shifts its spectrum. Long after convergence
// each level must still appear once, whatever the sign of the constant.
TEST(LanczosGhosts, ShiftedSpectrumHasNoDuplicates)
{
    const std::vector<double> low = {-2.2, -1.9, -1.6, -1.3, -1.};
    for (double shift : {0., 1e3, -1e3, 1e5, -1e5}) {
        std::vector<double> spectrum = levels_below_band(low, 295);
        matrix<double> a = matrix<double>::Zero(300, 300);
        for (int i = 0; i < 300; ++i)
            a(i, i) = spectrum[i] + shift;
        const space<double> vs(300);
        ietl::lanczos<matrix<double>, space<double>> solver(a, vs);
        ietl::fixed_lanczos_iteration<double> iter(250);
        solver.calculate_eigenvalues(iter, generator<double>());
        const std::vector<double>& found = solver.eigenvalues();
        ASSERT_GE(found.size(), low.size());
        for (std::size_t i = 0; i < low.size(); ++i)
            EXPECT_NEAR(found[i] - shift, low[i], 1e-6) << "shift " << shift << ", level " << i;
    }
}

// When the Krylov space is an invariant subspace the recursion ends with
// beta = 0 and the T matrix is exact.
TEST(LanczosBreakdown, ZeroMatrix)
{
    const matrix<double> a = matrix<double>::Zero(4, 4);
    const space<double> vs(4);
    ietl::lanczos<matrix<double>, space<double>> solver(a, vs);
    ietl::lanczos_iteration_nlowest<double> iter(40, 1);
    solver.calculate_eigenvalues(iter, generator<double>());
    ASSERT_EQ(solver.eigenvalues().size(), 1u);
    EXPECT_EQ(solver.eigenvalues()[0], 0.);

    const std::vector<double> found = solver.eigenvalues();
    std::vector<vector<double>> vectors;
    ietl::Info<double> info;
    solver.eigenvectors(found.begin(), found.end(), std::back_inserter(vectors), info, generator<double>());
    ASSERT_EQ(vectors.size(), 1u);
    EXPECT_EQ(info.error_info(0), ietl::Info<double>::ok);
    EXPECT_NEAR(vectors[0].norm(), 1., 1e-12);
}

TEST(LanczosBreakdown, TwoLevelSubspace)
{
    // sigma_x on sites 0 and 1, nothing else; the start vector is (1,0,0,0)
    matrix<double> a = matrix<double>::Zero(4, 4);
    a(0, 1) = a(1, 0) = 1.;
    struct first_site {
        int calls = 0;
        double operator()() { return calls++ == 0 ? 1. : 0.; }
    };
    const space<double> vs(4);
    ietl::lanczos<matrix<double>, space<double>> solver(a, vs);
    ietl::fixed_lanczos_iteration<double> iter(10);
    solver.calculate_eigenvalues(iter, first_site());
    const std::vector<double> found = solver.eigenvalues();
    ASSERT_EQ(found.size(), 2u);
    EXPECT_NEAR(found[0], -1., 1e-14);
    EXPECT_NEAR(found[1], 1., 1e-14);
    std::vector<vector<double>> vectors;
    ietl::Info<double> info;
    solver.eigenvectors(found.begin(), found.end(), std::back_inserter(vectors), info, first_site());
    ASSERT_EQ(vectors.size(), 2u);
    EXPECT_LT(residual(a, -1., vectors[0]), 1e-14);
    EXPECT_LT(residual(a, 1., vectors[1]), 1e-14);
    EXPECT_NEAR(vectors[0].norm(), 1., 1e-14);
}

// The identity has one distinct level: asking for two is an error, for one is not.
TEST(LanczosLimits, TooFewLevelsIsAnError)
{
    const matrix<double> a = matrix<double>::Identity(4, 4);
    for (unsigned wanted : {1u, 2u}) {
        ietl::lanczos<matrix<double>, space<double>> solver(a, space<double>(4));
        ietl::lanczos_iteration_nlowest<double> iter(40, wanted);
        solver.calculate_eigenvalues(iter, generator<double>());
        EXPECT_EQ(solver.eigenvalues().size(), 1u);
        EXPECT_EQ(iter.error_code() == 0, wanted == 1);
    }
    // A fixed number of steps may end early: the result is exact.
    ietl::lanczos<matrix<double>, space<double>> solver(a, space<double>(4));
    ietl::fixed_lanczos_iteration<double> iter(40);
    solver.calculate_eigenvalues(iter, generator<double>());
    EXPECT_EQ(iter.error_code(), 0);
}

// All levels equal up to rounding or a tiny spread: beta is tiny but not zero,
// and the next Lanczos vector is not orthogonal to the first.
TYPED_TEST(Lanczos, NearlyConstantMatrix)
{
    using T = TypeParam;
    const int n = 10;
    for (double spread : {0., 1e-13}) {
        matrix<T> a = 0.3 * matrix<T>::Identity(n, n);
        for (int i = 0; i < n; ++i)
            a(i, i) += spread * i;
        for (unsigned seed = 1; seed <= 5; ++seed) {
            const space<T> vs(n);
            ietl::lanczos<matrix<T>, space<T>> solver(a, vs);
            ietl::lanczos_iteration_nlowest<double> iter(40, 1);
            solver.calculate_eigenvalues(iter, generator<T>(seed));
            const std::vector<double> found = solver.eigenvalues();
            ASSERT_EQ(found.size(), 1u);
            EXPECT_NEAR(found[0], 0.3, 1e-11);
            if (spread == 0.)
                EXPECT_EQ(solver.diagonal().size(), 1u);
            std::vector<vector<T>> vectors;
            ietl::Info<double> info;
            solver.eigenvectors(found.begin(), found.end(), std::back_inserter(vectors), info, generator<T>(seed));
            EXPECT_EQ(info.error_info(0), ietl::Info<double>::ok);
            EXPECT_NEAR(vectors[0].norm(), 1., 1e-12) << "spread " << spread << ", seed " << seed;
            EXPECT_LT(residual(a, 0.3, vectors[0]), 1e-11);
        }
    }
}
