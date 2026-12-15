/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

// The eigensolvers of alps/numeric/lapack.hpp on an open tight-binding chain,
// whose spectrum is known: E_k = -2 cos(k pi / (n+1)), k = 1..n. The complex
// case threads a flux through the hopping, which leaves the spectrum of an
// open chain unchanged.

#include <alps/numeric/lapack.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

namespace {

const int n = 12;
const int lda = n + 3;  // a leading dimension larger than the matrix
const double pi = 3.141592653589793238462643383279502884;

double exact(int k) { return -2. * std::cos(k * pi / (n + 1)); }

double conj(double x) { return x; }
std::complex<double> conj(std::complex<double> x) { return std::conj(x); }

template <class T> T hopping();
template <> double hopping<double>() { return -1.; }
template <> std::complex<double> hopping<std::complex<double> >() { return -std::polar(1., 0.3); }

// only the upper triangle is filled; the lower one holds a value that must not be read
template <class T> std::vector<T> chain()
{
    std::vector<T> a(lda * n, T(77.));
    for (int j = 0; j < n; ++j)
        for (int i = 0; i <= j; ++i)
            a[i + lda * j] = (i + 1 == j) ? hopping<T>() : T(0.);
    return a;
}

template <class T, class Solver> void check(Solver solve)
{
    const std::vector<T> h = chain<T>();
    std::vector<T> a = h;
    std::vector<double> w(n);
    solve('V', 'U', n, a.data(), lda, w.data());
    for (int k = 0; k < n; ++k)
        EXPECT_NEAR(exact(k + 1), w[k], 1e-13);
    // H v = E v for every normalized eigenvector, with H rebuilt from its upper triangle
    for (int k = 0; k < n; ++k) {
        double norm = 0.;
        for (int i = 0; i < n; ++i)
            norm += std::norm(a[i + lda * k]);
        EXPECT_NEAR(1., norm, 1e-13);
        for (int i = 0; i < n; ++i) {
            T hv = 0.;
            for (int j = 0; j < n; ++j)
                hv += (i <= j ? h[i + lda * j] : conj(h[j + lda * i])) * a[j + lda * k];
            EXPECT_NEAR(0., std::abs(hv - w[k] * a[i + lda * k]), 1e-13);
        }
    }
    std::vector<T> b = h;
    std::vector<double> w_only(n);
    solve('N', 'U', n, b.data(), lda, w_only.data());
    for (int k = 0; k < n; ++k)
        EXPECT_NEAR(exact(k + 1), w_only[k], 1e-13);
}

typedef void (*real_solver)(char, char, int, double*, int, double*);
typedef void (*complex_solver)(char, char, int, std::complex<double>*, int, double*);

}  // namespace

namespace lapack = alps::numeric::lapack;

TEST(Lapack, RealSymmetricChain)
{
    check<double>(static_cast<real_solver>(&lapack::syevd));
    check<double>(static_cast<real_solver>(&lapack::syev));
    check<double>(static_cast<real_solver>(&lapack::eigh));
}

TEST(Lapack, ComplexHermitianChain)
{
    check<std::complex<double> >(static_cast<complex_solver>(&lapack::heevd));
    check<std::complex<double> >(static_cast<complex_solver>(&lapack::heev));
    check<std::complex<double> >(static_cast<complex_solver>(&lapack::eigh));
}

// With eigenvectors the divide-and-conquer workspace of 2 n^2 numbers leaves
// LAPACK's 32-bit range at about 32000 rows. The solvers refuse before they
// touch the matrix, which is what lets eigh fall back to the QR solver.
TEST(Lapack, OversizedWorkspaceIsRefused)
{
    double a = 5., w = 0.;
    std::complex<double> c = 5.;
    EXPECT_THROW(lapack::syevd('V', 'U', 40000, &a, 40000, &w), std::length_error);
    EXPECT_THROW(lapack::heevd('V', 'U', 40000, &c, 40000, &w), std::length_error);
    EXPECT_EQ(5., a);
    EXPECT_EQ(5., c.real());
}
