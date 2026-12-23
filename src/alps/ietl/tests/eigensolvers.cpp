// SPDX-License-Identifier: MIT

#include "test_matrices.hpp"

// ietl/jacobi.h finds the matrix product only if it is declared first.
template <class T> struct diagonal_matrix { ietl_test::vector<T> d; };
namespace ietl {
template <class T>
void mult(diagonal_matrix<T> const& a, ietl_test::vector<T> const& x, ietl_test::vector<T>& y)
{
    y = a.d.cwiseProduct(x);
}
}

#include <ietl/bicgstabl.h>
#include <ietl/inverse.h>
#include <ietl/iteration.h>
#include <ietl/jacobi.h>
#include <ietl/power.h>
#include <ietl/rayleigh.h>

#include <stdexcept>

using namespace ietl_test;

// y = (A - sigma)^-1 x by Gaussian elimination; throws if A - sigma is exactly singular.
struct direct_solver {
    template <class T>
    void operator()(matrix<T> const& a, double sigma, vector<T> const& x, vector<T>& y) const
    {
        const std::size_t n = a.rows();
        matrix<T> m = a - sigma * matrix<T>::Identity(n, n);
        y = x;
        for (std::size_t k = 0; k < n; ++k) {
            std::size_t p = k;
            for (std::size_t i = k + 1; i < n; ++i)
                if (std::abs(m(i, k)) > std::abs(m(p, k)))
                    p = i;
            if (m(p, k) == T(0))
                throw std::runtime_error("singular matrix");
            for (std::size_t j = k; j < n; ++j)
                std::swap(m(k, j), m(p, j));
            std::swap(y(k), y(p));
            for (std::size_t i = k + 1; i < n; ++i) {
                const T factor = m(i, k) / m(k, k);
                for (std::size_t j = k; j < n; ++j)
                    m(i, j) -= factor * m(k, j);
                y(i) -= factor * y(k);
            }
        }
        for (std::size_t k = n; k-- > 0;) {
            for (std::size_t j = k + 1; j < n; ++j)
                y(k) -= m(k, j) * y(j);
            y(k) /= m(k, k);
        }
    }
};

struct broken_solver {
    template <class T>
    void operator()(matrix<T> const&, double, vector<T> const&, vector<T>&) const
    {
        throw std::runtime_error("out of memory");
    }
};

template <class T> class Eigensolvers : public ::testing::Test {
protected:
    const std::vector<double> spectrum = levels_below_band({-5., -3., -2.}, 37);
    const matrix<T> a = with_spectrum<T>(spectrum);
    const space<T> vs{40};
    generator<T> gen;
};
using Scalars = ::testing::Types<double, std::complex<double>>;
TYPED_TEST_SUITE(Eigensolvers, Scalars);

TYPED_TEST(Eigensolvers, PowerFindsTheLargestMagnitude)
{
    ietl::basic_iteration<double> iter(500, 1e-10, 1e-10);
    const auto result = ietl::power(this->a, this->gen, iter, this->vs);
    EXPECT_EQ(iter.error_code(), 0);
    EXPECT_NEAR(std::abs(result.first + 5.), 0., 1e-10);
    EXPECT_LT(residual(this->a, -5., result.second), 1e-9);
}

TYPED_TEST(Eigensolvers, InverseIterationFindsTheLevelNearTheShift)
{
    ietl::basic_iteration<double> iter(100, 1e-10, 1e-10);
    const auto result = ietl::inverse(this->a, this->gen, direct_solver(), iter, -2.9, this->vs);
    EXPECT_EQ(iter.error_code(), 0);
    EXPECT_NEAR(result.first, -3., 1e-10);
    EXPECT_LT(residual(this->a, -3., result.second), 1e-9);
}

TYPED_TEST(Eigensolvers, RayleighIterationConvergesToAnEigenpair)
{
    ietl::basic_iteration<double> iter(100, 1e-14, 1e-14);
    direct_solver solver;
    const auto result = ietl::rayleigh(this->a, this->gen, solver, iter, this->vs);
    EXPECT_EQ(iter.error_code(), 0);
    double distance = 10.;
    for (double level : this->spectrum)
        distance = std::min(distance, std::abs(level - result.first));
    EXPECT_LT(distance, 1e-12);
    EXPECT_LT(residual(this->a, result.first, result.second), 1e-10);
}

TYPED_TEST(Eigensolvers, AFailedLinearSolverIsAnError)
{
    ietl::basic_iteration<double> iter(100, 1e-10, 1e-10);
    broken_solver solver;
    EXPECT_THROW(ietl::inverse(this->a, this->gen, solver, iter, -2.9, this->vs), std::runtime_error);
    EXPECT_THROW(ietl::rayleigh(this->a, this->gen, solver, iter, this->vs), std::runtime_error);
}

// The Rayleigh quotient can hit an eigenvalue exactly. A - rho is then
// singular, which means convergence and not failure.
TEST(Rayleigh, SingularShiftIsConvergence)
{
    const matrix<double> a = 2. * matrix<double>::Identity(4, 4);
    const space<double> vs(4);
    auto ones = [] { return 1.; };
    direct_solver solver;
    ietl::basic_iteration<double> iter(10, 1e-14, 1e-14);
    const auto result = ietl::rayleigh(a, ones, solver, iter, vs);
    EXPECT_EQ(result.first, 2.);
    EXPECT_LT(residual(a, 2., result.second), 1e-14);
}

TYPED_TEST(Eigensolvers, JacobiDavidsonFindsBothEnds)
{
    using T = TypeParam;
    using space_type = space<T>;
    ietl::jcd_gmres_solver<matrix<T>, space_type> gmres(this->a, this->vs);
    ietl::jcd_solver<matrix<T>, space_type> bicgstab(this->a, this->vs, ietl::ietl_bicgstabl<T>(2, 5));
    auto check = [&](ietl::DesiredEigenvalue which, double level, auto& solver) {
        ietl::jacobi_davidson<matrix<T>, space_type> jd(this->a, this->vs, which);
        ietl::basic_iteration<double> iter(40, 1e-9, 1e-9);
        const auto result = jd.calculate_eigenvalue(this->gen, solver, iter);
        EXPECT_EQ(iter.error_code(), 0);
        EXPECT_NEAR(result.first, level, 1e-9);
        EXPECT_LT(residual(this->a, level, result.second), 1e-7);
    };
    check(ietl::Smallest, -5., gmres);
    check(ietl::Largest, 1., gmres);
    check(ietl::Smallest, -5., bicgstab);
    check(ietl::Largest, 1., bicgstab);
}

// The first Ritz values lie inside the band. An accurate inner solver must not
// draw the search to a level there, which is most likely for a large matrix.
TYPED_TEST(Eigensolvers, JacobiDavidsonWithAnAccurateInnerSolver)
{
    using T = TypeParam;
    const int n = 1000;
    for (double sign : {1., -1.}) {
        diagonal_matrix<T> a{vector<T>(n)};
        a.d(0) = -500 * sign;
        a.d(1) = -300 * sign;
        for (int i = 2; i < n; ++i)
            a.d(i) = sign * 1000 * (i - 2) / (n - 3);
        const space<T> large(n);
        ietl::jcd_gmres_solver<diagonal_matrix<T>, space<T>> gmres(a, large, 20);
        for (unsigned seed = 1; seed <= 10; ++seed) {
            ietl::jacobi_davidson<diagonal_matrix<T>, space<T>> jd(a, large, sign > 0 ? ietl::Smallest : ietl::Largest);
            ietl::basic_iteration<double> iter(100, 1e-9, 1e-6);
            const auto result = jd.calculate_eigenvalue(generator<T>(seed), gmres, iter);
            EXPECT_EQ(iter.error_code(), 0);
            EXPECT_NEAR(result.first, -500 * sign, 1e-6) << "seed " << seed;
        }
    }
}

// |A v| vanishes with the eigenvalue and cannot be the scale of its residual.
TEST(RayleighLimits, EigenvalueZero)
{
    const std::size_t n = 6;
    matrix<double> a = matrix<double>::Zero(n, n);
    for (std::size_t i = 0; i < n; ++i)
        a(i, i) = i;
    const auto solver = [](matrix<double> const& m, double sigma, vector<double> const& x, vector<double>& y) {
        for (std::size_t i = 0; i < x.size(); ++i) {
            if (std::abs(m(i, i) - sigma) < 1e-14)
                throw std::runtime_error("singular matrix");
            y(i) = x(i) / (m(i, i) - sigma);
        }
    };
    vector<double> start = vector<double>::Constant(n, 0.01);
    start(0) = 1.; // close to the level 0
    std::size_t next = 0;
    auto gen = [&] { return start(next++); };
    ietl::basic_iteration<double> iter(50, 0., 1e-40);
    const auto result = ietl::rayleigh(a, gen, solver, iter, space<double>(n));
    EXPECT_NEAR(result.first, 0., 1e-14);
}
