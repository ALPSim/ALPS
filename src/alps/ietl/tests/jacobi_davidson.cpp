// SPDX-License-Identifier: MIT

#include "test_matrices.hpp"

#include <numeric>
#include <stdexcept>

// ietl/jd.h finds the product with the preconditioner only if it is declared first.
template <class T> struct diagonal_preconditioner { ietl_test::vector<T> inverse; };
namespace ietl {
template <class T>
void mult(diagonal_preconditioner<T> const& k, ietl_test::vector<T> const& x, ietl_test::vector<T>& y)
{
    y = k.inverse.cwiseProduct(x);
}
}

#include <ietl/jd.h>
#include <ietl/lanczos.h>

using namespace ietl_test;

template <class T> class JacobiDavidson : public ::testing::Test {
protected:
    const std::vector<double> low = {-3., -2.4, -2., -1.5};
    const matrix<T> a = with_spectrum<T>(levels_below_band(low, 76));
    space<T> vs{80};
    generator<T> gen;

    // Close levels can converge in either order, so compare them sorted.
    void check(ietl::jd<matrix<T>, space<T>>& solver, std::vector<double> expected)
    {
        ASSERT_EQ(solver.eigenvalues().size(), expected.size());
        std::sort(expected.begin(), expected.end());
        std::vector<std::size_t> order(expected.size());
        std::iota(order.begin(), order.end(), std::size_t(0));
        std::sort(order.begin(), order.end(), [&](std::size_t i, std::size_t j) {
            return solver.eigenvalue(i) < solver.eigenvalue(j);
        });
        for (std::size_t i = 0; i < expected.size(); ++i) {
            EXPECT_NEAR(solver.eigenvalue(order[i]), expected[i], 1e-10);
            EXPECT_LT(residual(a, expected[i], solver.eigenvector(order[i])), 1e-6);
            for (std::size_t j = 0; j <= i; ++j)
                EXPECT_NEAR(std::abs(solver.eigenvector(order[j]).dot(solver.eigenvector(order[i]))), i == j, 1e-8);
        }
    }
};
using Scalars = ::testing::Types<double, std::complex<double>>;
TYPED_TEST_SUITE(JacobiDavidson, Scalars);

TYPED_TEST(JacobiDavidson, LowestLevelsWithRestarts)
{
    ietl::jd<matrix<TypeParam>, space<TypeParam>> solver(this->a, this->vs);
    ietl::jd_iteration<double> iter(200, 5, 8);
    solver.eigensystem(iter, this->gen, 4, ietl::ietl_gmres(5));
    this->check(solver, {-3., -2.4, -2., -1.5});
}

TYPED_TEST(JacobiDavidson, HighestLevels)
{
    ietl::jd<matrix<TypeParam>, space<TypeParam>> solver(this->a, this->vs);
    ietl::jd_iteration<double> iter(200);
    solver.eigensystem(iter, this->gen, 2, ietl::ietl_bicgstabl<TypeParam>(2, 10), true);
    this->check(solver, {1., 74. / 75.});
}

// Many BiCGSTAB(l) steps exhaust the Krylov space of the correction equation,
// which is close to singular. The correction must stay finite.
TYPED_TEST(JacobiDavidson, ManyInnerSteps)
{
    for (unsigned seed = 1; seed <= 20; ++seed) {
        ietl::jd<matrix<TypeParam>, space<TypeParam>> solver(this->a, this->vs);
        ietl::jd_iteration<double> iter(200);
        generator<TypeParam> gen(seed);
        EXPECT_NO_THROW(solver.eigensystem(iter, gen, 2, ietl::ietl_bicgstabl<TypeParam>(1, 40))) << "seed " << seed;
    }
}

// The first Ritz values lie inside the band. An accurate inner solver must not
// draw the search to a level there, which is most likely for a large matrix.
TYPED_TEST(JacobiDavidson, AccurateInnerSolverFindsTheOuterLevels)
{
    using T = TypeParam;
    const int n = 1000;
    for (double sign : {1., -1.}) {
        diagonal_preconditioner<T> a{vector<T>(n)}; // used as a diagonal matrix
        a.inverse(0) = -0.5 * sign;
        a.inverse(1) = -0.3 * sign;
        for (int i = 2; i < n; ++i)
            a.inverse(i) = sign * (i - 2) / (n - 3);
        space<T> vs(n);
        for (unsigned seed = 1; seed <= 10; ++seed) {
            ietl::jd<diagonal_preconditioner<T>, space<T>> solver(a, vs);
            ietl::jd_iteration<double> iter(200);
            generator<T> gen(seed);
            solver.eigensystem(iter, gen, 2, ietl::ietl_gmres(20), sign < 0);
            EXPECT_NEAR(solver.eigenvalue(0), -0.5 * sign, 1e-8) << "seed " << seed;
            EXPECT_NEAR(solver.eigenvalue(1), -0.3 * sign, 1e-8) << "seed " << seed;
        }
    }
}

// Next to the ground state the first level converges at once, before the search
// space is large enough to find the second one.
TYPED_TEST(JacobiDavidson, FindsTheSecondLevelFromAnAccurateGroundState)
{
    using T = TypeParam;
    const int n = 1000;
    diagonal_preconditioner<T> a{vector<T>(n)}; // used as a diagonal matrix
    a.inverse(0) = -0.5;
    a.inverse(1) = -0.3;
    for (int i = 2; i < n; ++i)
        a.inverse(i) = (i - 2.) / (n - 3);
    space<T> vs(n);
    for (unsigned seed = 1; seed <= 10; ++seed) {
        generator<T> gen(seed);
        vector<T> noise(n);
        for (int i = 0; i < n; ++i)
            noise(i) = gen();
        vector<T> start = 1e-7 / noise.norm() * noise;
        start(0) += T(1);
        int i = 0;
        auto start_vector = [&] { return start(i++); };
        ietl::jd<diagonal_preconditioner<T>, space<T>> solver(a, vs);
        ietl::jd_iteration<double> iter(200);
        solver.eigensystem(iter, start_vector, 2, ietl::ietl_gmres(20));
        EXPECT_NEAR(solver.eigenvalue(0), -0.5, 1e-8) << "seed " << seed;
        EXPECT_NEAR(solver.eigenvalue(1), -0.3, 1e-8) << "seed " << seed;
    }
}

TYPED_TEST(JacobiDavidson, PreconditionedLevels)
{
    using T = TypeParam;
    // growing diagonal, weak random Hermitian coupling
    const std::size_t n = 80;
    matrix<T> a = matrix<T>::Zero(n, n);
    generator<T> gen(9);
    for (std::size_t i = 0; i < n; ++i) {
        a(i, i) = 1. + double(i * i);
        for (std::size_t j = 0; j < i; ++j) {
            a(i, j) = 0.05 * gen();
            a(j, i) = ietl::conj(a(i, j));
        }
    }
    ietl::lanczos<matrix<T>, space<T>> reference(a, this->vs);
    ietl::lanczos_iteration_nlowest<double> reference_iter(1000, 3);
    reference.calculate_eigenvalues(reference_iter, generator<T>());

    diagonal_preconditioner<T> k{vector<T>(n)};
    for (std::size_t i = 0; i < n; ++i)
        k.inverse(i) = 1. / (a(i, i) - 0.9);
    ietl::jd<matrix<T>, space<T>> solver(a, this->vs);
    ietl::jd_iteration<double> iter(300);
    solver.eigensystem(iter, gen, 3, k, ietl::ietl_gmres(5));
    for (int i = 0; i < 3; ++i)
        EXPECT_NEAR(solver.eigenvalue(i), reference.eigenvalues()[i], 1e-6);
}

// The last vector of Q is the current Ritz vector and changes in every step; the
// correction must be orthogonal to the one in use.
TYPED_TEST(JacobiDavidson, PreconditionedCorrectionIsOrthogonal)
{
    using T = TypeParam;
    const std::size_t n = 80;
    diagonal_preconditioner<T> k{vector<T>(n)};
    for (std::size_t i = 0; i < n; ++i)
        k.inverse(i) = 1. / (1. + i);
    std::vector<vector<T>> q(1);
    ietl::ietl_gmres gmres(5);
    ietl::jd_iteration<double> iter(10);
    ietl::solver::left_prec_solver<ietl::ietl_gmres, matrix<T>, space<T>, diagonal_preconditioner<T>>
        solver(gmres, this->a, q, this->vs, k);
    for (unsigned step = 0; step < 2; ++step) {
        q[0] = random_vector<T>(n, 30 + step);
        q[0] /= q[0].norm();
        vector<T> r = random_vector<T>(n, 40 + step), t;
        solver(-3., r, t, iter);
        EXPECT_GT(t.norm(), 1e-3);
        EXPECT_NEAR(std::abs(q[0].dot(t)), 0., 1e-10) << "step " << step;
    }
}

// Interior levels: those above the target, starting next to it.
TYPED_TEST(JacobiDavidson, LevelsAboveATarget)
{
    for (double target : {-2.7, -2.3}) {
        ietl::jd<matrix<TypeParam>, space<TypeParam>> solver(this->a, this->vs);
        ietl::jd_iteration<double> iter(300);
        ietl::ietl_gmres gmres(20);
        solver.eigensystem_harmonic(iter, this->gen, 2, target, gmres);
        if (target < -2.4)
            this->check(solver, {-2.4, -2.});
        else
            this->check(solver, {-2., -1.5});
    }
}

// The solver must not settle on a level before the one next to the target is in
// its search space. That depends on the start vector.
TYPED_TEST(JacobiDavidson, LevelNextToTheTarget)
{
    const matrix<TypeParam> even = with_spectrum<TypeParam>(levels_below_band({}, 80));
    const double level = 60. / 79., target = 59.7 / 79.;
    int missed = 0;
    for (unsigned seed = 1; seed <= 40; ++seed) {
        ietl::jd<matrix<TypeParam>, space<TypeParam>> solver(even, this->vs);
        ietl::jd_iteration<double> iter(300);
        ietl::ietl_gmres gmres(60);
        generator<TypeParam> gen(seed);
        solver.eigensystem_harmonic(iter, gen, 1, target, gmres);
        missed += std::abs(solver.eigenvalue(0) - level) > 1e-6;
    }
    // A miss stays possible, and which seed has it depends on rounding.
    EXPECT_LE(missed, 1);
}

// A level just below the target gives a large harmonic Ritz value, which must
// not loosen the convergence test.
TYPED_TEST(JacobiDavidson, TargetJustAboveALevel)
{
    for (unsigned seed = 1; seed <= 8; ++seed) {
        ietl::jd<matrix<TypeParam>, space<TypeParam>> solver(this->a, this->vs);
        ietl::jd_iteration<double> iter(300);
        ietl::ietl_gmres gmres(20);
        generator<TypeParam> gen(seed);
        solver.eigensystem_harmonic(iter, gen, 1, -2.4 + 1e-3, gmres);
        this->check(solver, {-2.});
    }
}

TYPED_TEST(JacobiDavidson, TargetOnALevelIsAnError)
{
    ietl::jd<matrix<TypeParam>, space<TypeParam>> solver(this->a, this->vs);
    ietl::jd_iteration<double> iter(300);
    ietl::ietl_gmres gmres(20);
    EXPECT_THROW(solver.eigensystem_harmonic(iter, this->gen, 2, -2.4, gmres), std::runtime_error);
}

// A call that runs out of steps must not leave its vector behind.
TYPED_TEST(JacobiDavidson, RetryAfterAnError)
{
    ietl::jd<matrix<TypeParam>, space<TypeParam>> solver(this->a, this->vs);
    ietl::jd_iteration<double> too_few(3), iter(200);
    EXPECT_THROW(solver.eigensystem(too_few, this->gen, 1, ietl::ietl_gmres(5)), std::runtime_error);
    solver.eigensystem(iter, this->gen, 2, ietl::ietl_gmres(5));
    this->check(solver, {-3., -2.4});
}
