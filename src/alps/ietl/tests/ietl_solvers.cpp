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

// The IETL eigensolvers jd.h, jacobi.h, bandlanczos.h and simple_arnoldi.h
// against a dense Eigen solve of the same matrix. The matrices are 2D grids:
// the Laplacian (real symmetric, degenerate on a square grid), the Laplacian
// with a magnetic flux (complex Hermitian) and with a convection term (not
// symmetric).

#include <boost/numeric/ublas/vector.hpp>
#include <ietl/interface/ublas.h>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <complex>
#include <random>
#include <vector>

#include <gtest/gtest.h>

namespace {

typedef std::complex<double> complex_t;

template <class T> struct test_types {
  typedef Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic> matrix;
  typedef boost::numeric::ublas::vector<T> vector;
};

// A dense matrix, applied to IETL vectors with element access.
template <class T> struct dense_operator {
  typename test_types<T>::matrix a;
  T operator()(int i, int j) const { return a(i, j); }
};

template <class T> T phase(double) { return T(1); }
template <> complex_t phase<complex_t>(double angle) { return std::polar(1., angle); }

// L x M grid, Dirichlet boundaries. flux: Peierls phase per plaquette (complex
// T only); conv: centered convection along x, which breaks the symmetry.
template <class T>
typename test_types<T>::matrix grid(int L, int M, double flux = 0, double conv = 0) {
  typename test_types<T>::matrix a = test_types<T>::matrix::Zero(L * M, L * M);
  for (int i = 0; i < L; ++i)
    for (int j = 0; j < M; ++j) {
      int k = i * M + j;
      a(k, k) = 4;
      if (i > 0) a(k, k - M) = -1 - conv;
      if (i < L - 1) a(k, k + M) = -1 + conv;
      if (j > 0) a(k, k - 1) = -phase<T>(-flux * i);
      if (j < M - 1) a(k, k + 1) = -phase<T>(flux * i);
    }
  return a;
}

std::vector<double> dense_eigenvalues(Eigen::MatrixXd const& a) {
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> s(a, Eigen::EigenvaluesOnly);
  return std::vector<double>(s.eigenvalues().data(), s.eigenvalues().data() + a.rows());
}
std::vector<double> dense_eigenvalues(Eigen::MatrixXcd const& a) {
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> s(a, Eigen::EigenvaluesOnly);
  return std::vector<double>(s.eigenvalues().data(), s.eigenvalues().data() + a.rows());
}

template <class T> T random_value(std::mt19937& engine) {
  return std::uniform_real_distribution<double>(-1, 1)(engine);
}
template <> complex_t random_value<complex_t>(std::mt19937& engine) {
  std::uniform_real_distribution<double> d(-1, 1);
  double re = d(engine);
  return complex_t(re, d(engine));
}

// IETL copies its generator; this one draws from a shared engine.
template <class T> struct generator {
  std::mt19937* engine;
  T operator()() const { return random_value<T>(*engine); }
};

// A generator that holds its own state, so that a copy repeats its numbers.
template <class T> struct value_generator {
  std::mt19937 engine;
  T operator()() { return random_value<T>(engine); }
};

// |A x - lambda x| for a normalized x
template <class T>
double residual(dense_operator<T> const& a, typename test_types<T>::vector const& x, double lambda) {
  double r2 = 0, x2 = 0;
  for (int i = 0; i < a.a.rows(); ++i) {
    T ax = 0;
    for (int j = 0; j < a.a.cols(); ++j) ax += a.a(i, j) * x[j];
    r2 += std::norm(ax - lambda * x[i]);
    x2 += std::norm(x[i]);
  }
  return std::sqrt(r2 / x2);
}

}  // namespace

namespace ietl {
template <class T, class V>
void mult(dense_operator<T> const& a, V const& x, V& y) {
  y.resize(x.size());
  for (int i = 0; i < a.a.rows(); ++i) {
    T s = 0;
    for (int j = 0; j < a.a.cols(); ++j) s += a.a(i, j) * x[j];
    y[i] = s;
  }
}

// Jacobi (diagonal) preconditioner for jd's left-preconditioned solver.
template <class T> struct diagonal_preconditioner {
  typename test_types<T>::matrix const* a;
  double shift;
};
template <class T, class V>
void mult(diagonal_preconditioner<T> const& k, V const& x, V& y) {
  y.resize(x.size());
  for (std::size_t i = 0; i < x.size(); ++i) y[i] = x[i] / ((*k.a)(i, i) - k.shift);
}
}  // namespace ietl

#include <ietl/bandlanczos.h>
#include <ietl/jacobi.h>
#include <ietl/jd.h>
#include <ietl/simple_arnoldi.h>

namespace {

const double tolerance = 1e-8;

template <class T> class IetlSolvers : public ::testing::Test {};
typedef ::testing::Types<double, complex_t> scalar_types;
TYPED_TEST_SUITE(IetlSolvers, scalar_types);

// A rectangular grid, so that the lowest and highest eigenvalues are simple.
template <class T> dense_operator<T> rectangle() {
  return dense_operator<T>{grid<T>(7, 9, 0.4)};
}

TYPED_TEST(IetlSolvers, JacobiDavidsonQRLowestAndHighest) {
  typedef TypeParam T;
  typedef typename test_types<T>::vector V;
  typedef ietl::vectorspace<V> VS;
  dense_operator<T> a = rectangle<T>();
  std::vector<double> exact = dense_eigenvalues(a.a);
  const int n = a.a.rows(), k = 4;
  VS vs(n);
  std::mt19937 engine(42);
  generator<T> gen{&engine};
  for (bool highest : {false, true}) {
    ietl::jd_iteration<double> iter(2000, 8, 20, tolerance, tolerance);
    ietl::jd<dense_operator<T>, VS> solver(a, vs);
    solver.eigensystem(iter, gen, k, ietl::ietl_gmres(10), highest);
    ASSERT_EQ(solver.eigenvalues().size(), std::size_t(k));
    for (int i = 0; i < k; ++i) {
      double expected = highest ? exact[n - 1 - i] : exact[i];
      EXPECT_NEAR(solver.eigenvalue(i), expected, 1e-7) << (highest ? "highest " : "lowest ") << i;
      EXPECT_LT(residual(a, solver.eigenvector(i), solver.eigenvalue(i)), 1e-6);
    }
  }
}

TYPED_TEST(IetlSolvers, JacobiDavidsonQRWithPreconditioner) {
  typedef TypeParam T;
  typedef typename test_types<T>::vector V;
  typedef ietl::vectorspace<V> VS;
  dense_operator<T> a = rectangle<T>();
  std::vector<double> exact = dense_eigenvalues(a.a);
  const int k = 3;
  VS vs(a.a.rows());
  std::mt19937 engine(7);
  generator<T> gen{&engine};
  ietl::diagonal_preconditioner<T> prec{&a.a, exact[0] - 0.5};
  ietl::jd_iteration<double> iter(2000, 8, 20, tolerance, tolerance);
  ietl::jd<dense_operator<T>, VS> solver(a, vs);
  ietl::ietl_gmres gmres(5);
  solver.eigensystem(iter, gen, k, prec, gmres);
  for (int i = 0; i < k; ++i) {
    EXPECT_NEAR(solver.eigenvalue(i), exact[i], 1e-7) << i;
    EXPECT_LT(residual(a, solver.eigenvector(i), solver.eigenvalue(i)), 1e-6);
  }
}

TYPED_TEST(IetlSolvers, JacobiDavidsonHarmonicInterior) {
  typedef TypeParam T;
  typedef typename test_types<T>::vector V;
  typedef ietl::vectorspace<V> VS;
  dense_operator<T> a = rectangle<T>();
  std::vector<double> exact = dense_eigenvalues(a.a);
  // eigensystem_harmonic finds the eigenvalues closest to tau from above
  const double tau = 3.1;
  exact.erase(exact.begin(), std::upper_bound(exact.begin(), exact.end(), tau));
  const int k = 2;
  VS vs(a.a.rows());
  std::mt19937 engine(3);
  generator<T> gen{&engine};
  ietl::jd_iteration<double> iter(4000, 10, 30, tolerance, tolerance);
  ietl::jd<dense_operator<T>, VS> solver(a, vs);
  ietl::ietl_gmres gmres(20);
  solver.eigensystem_harmonic(iter, gen, k, tau, gmres);
  ASSERT_EQ(solver.eigenvalues().size(), std::size_t(k));
  for (int i = 0; i < k; ++i) {
    EXPECT_NEAR(solver.eigenvalue(i), exact[i], 1e-6) << i;
    EXPECT_LT(residual(a, solver.eigenvector(i), solver.eigenvalue(i)), 1e-5);
  }
}

TYPED_TEST(IetlSolvers, JacobiDavidsonSingleEigenpair) {
  typedef TypeParam T;
  typedef typename test_types<T>::vector V;
  typedef ietl::vectorspace<V> VS;
  typedef typename test_types<T>::matrix M;
  dense_operator<T> a = rectangle<T>();
  std::vector<double> exact = dense_eigenvalues(a.a);
  const int n = a.a.rows();
  VS vs(n);
  std::mt19937 engine(11);
  generator<T> gen{&engine};
  {
    ietl::basic_iteration<double> iter(200, tolerance, tolerance);
    ietl::jacobi_davidson<dense_operator<T>, VS> jd(a, vs, ietl::Smallest);
    ietl::jcd_gmres_solver<dense_operator<T>, VS> gmres(a, vs, 10);
    std::pair<double, V> r = jd.calculate_eigenvalue(gen, gmres, iter);
    EXPECT_EQ(iter.error_code(), 0);
    EXPECT_NEAR(r.first, exact[0], 1e-7);
    EXPECT_LT(residual(a, r.second, r.first), 1e-6);
  }
  {
    ietl::basic_iteration<double> iter(200, tolerance, tolerance);
    ietl::jacobi_davidson<dense_operator<T>, VS> jd(a, vs, ietl::Largest);
    M k = a.a;  // a preconditioner close to A
    k.diagonal() *= T(1.05);
    ietl::jcd_left_preconditioner<M, VS> prec(k, vs, 0);
    std::pair<double, V> r = jd.calculate_eigenvalue(gen, prec, iter);
    EXPECT_EQ(iter.error_code(), 0);
    EXPECT_NEAR(r.first, exact[n - 1], 1e-7);
    EXPECT_LT(residual(a, r.second, r.first), 1e-6);
  }
}

// A square grid has degenerate eigenvalues; a block of 3 finds them with their
// multiplicities.
TYPED_TEST(IetlSolvers, BandLanczosDegenerateEigenvalues) {
  typedef TypeParam T;
  typedef typename test_types<T>::vector V;
  typedef ietl::vectorspace<V> VS;
  dense_operator<T> a{grid<T>(8, 8)};
  std::vector<double> exact = dense_eigenvalues(a.a);
  // distinct dense eigenvalues and their multiplicities
  std::vector<double> distinct;
  std::vector<int> multiplicity;
  for (double e : exact) {
    if (!distinct.empty() && e - distinct.back() < 1e-8) {
      ++multiplicity.back();
    } else {
      distinct.push_back(e);
      multiplicity.push_back(1);
    }
  }
  ASSERT_GT(*std::max_element(multiplicity.begin(), multiplicity.begin() + 4), 1);
  const int evs = 4;
  VS vs(a.a.rows());
  value_generator<T> gen{std::mt19937(5)};
  ietl::bandlanczos<dense_operator<T>, VS> solver(a, vs, 3);
  ietl::bandlanczos_iteration_nlowest<double> iter(200, 1e-10, 1e-10, 1e-7, false, evs);
  solver.calculate_eigenvalues(iter, gen);
  solver.calculate_eigenvectors(iter, gen);
  ASSERT_EQ(solver.eigenvalues().size(), std::size_t(evs));
  for (int i = 0; i < evs; ++i) {
    EXPECT_NEAR(solver.eigenvalues()[i], distinct[i], 1e-8) << i;
    EXPECT_EQ(solver.multiplicities()[i], multiplicity[i]) << i;
    EXPECT_LT(residual(a, solver.eigenvectors()[i], solver.eigenvalues()[i]), 1e-6) << i;
  }
}

// The eigenvalues with the largest real part of a non-symmetric matrix: minus
// the grid with convection, and for complex numbers also with a flux. Its
// rightmost eigenvalues lie close to zero.
TYPED_TEST(IetlSolvers, ArnoldiLargestRealPart) {
  typedef TypeParam T;
  typedef typename test_types<T>::vector V;
  typedef ietl::vectorspace<V> VS;
  dense_operator<T> a{-grid<T>(12, 12, 0.3, 0.4)};
  Eigen::ComplexEigenSolver<typename test_types<complex_t>::matrix> dense(a.a.template cast<complex_t>());
  std::vector<complex_t> exact(dense.eigenvalues().data(), dense.eigenvalues().data() + a.a.rows());
  std::sort(exact.begin(), exact.end(), [](complex_t x, complex_t y) { return x.real() > y.real(); });
  const unsigned int k = 4;
  VS vs(a.a.rows());
  std::mt19937 engine(9);
  generator<T> gen{&engine};
  ietl::arnoldi_iteration<double> iter(a.a.rows(), k, 1e-9, 1e-9);
  ietl::simple_arnoldi<dense_operator<T>, VS, generator<T> > solver(a, vs, gen);
  solver.calculate_eigenvalues(iter);
  EXPECT_EQ(iter.error_code(), 0);
  for (unsigned int i = 0; i < k; ++i)
    EXPECT_LT(std::abs(solver.get_eigenvalue(i) - exact[i]), 1e-6) << i << " " << solver.get_eigenvalue(i) << " " << exact[i];
}

// The linear solver that jd.h and jacobi.h use for the correction equation,
// on a non-Hermitian system.
TYPED_TEST(IetlSolvers, GmresSolvesLinearSystem) {
  typedef TypeParam T;
  typedef typename test_types<T>::vector V;
  typedef typename test_types<T>::matrix M;
  dense_operator<T> a{grid<T>(6, 6, 0.3, 0.4)};
  a.a.diagonal().array() += T(1);
  const int n = a.a.rows();
  std::mt19937 engine(13);
  V b(n), x0(n);
  for (int i = 0; i < n; ++i) {
    b[i] = random_value<T>(engine);
    x0[i] = 0;
  }
  V x = ietl::ietl_gmres(n)(a, b, x0, 1e-12);
  Eigen::Matrix<T, Eigen::Dynamic, 1> xx(n), bb(n);
  for (int i = 0; i < n; ++i) {
    xx(i) = x[i];
    bb(i) = b[i];
  }
  EXPECT_LT((a.a * xx - bb).norm(), 1e-10 * bb.norm());
  EXPECT_LT((xx - M(a.a).partialPivLu().solve(bb)).norm(), 1e-9 * xx.norm());

  // 2 + u w*: the Krylov space of any b has dimension 2, so two GMRES steps
  // give the exact solution
  Eigen::Matrix<T, Eigen::Dynamic, 1> u(n), w(n);
  for (int i = 0; i < n; ++i) {
    u(i) = random_value<T>(engine);
    w(i) = random_value<T>(engine);
  }
  dense_operator<T> low_rank{M(M::Identity(n, n) * T(2) + u * w.adjoint())};
  x = ietl::ietl_gmres(n)(low_rank, b, x0, 1e-12);
  for (int i = 0; i < n; ++i) xx(i) = x[i];
  EXPECT_LT((low_rank.a * xx - bb).norm(), 1e-10 * bb.norm());

  // a random matrix, which needs all n Krylov vectors
  dense_operator<T> random{M(n, n)};
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) random.a(i, j) = random_value<T>(engine);
  x = ietl::ietl_gmres(n)(random, b, x0, 1e-12);
  for (int i = 0; i < n; ++i) xx(i) = x[i];
  EXPECT_LT((random.a * xx - bb).norm(), 1e-10 * bb.norm());
}

}  // namespace
