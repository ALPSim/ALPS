/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* Copyright (C) 2026 by the ALPS collaboration
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

// The covariance of two observables against the covariance of their bin
// means, computed here from the same series: sum_k (a_k - a)(b_k - b) / (K (K-1))
// for K bins with means a_k, b_k.

#include <alps/alea.h>
#include <alps/alea/mcdata.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <valarray>
#include <vector>

namespace {

const int measurements = 1024;

double first(int i) { return std::sin(0.37 * i) + 0.01 * (i % 7); }
double second(int i) { return std::cos(0.11 * i * i) - 0.5 * first(i); }
double third(int i) { return double((i * i) % 13); }

std::vector<double> bin_means(double (*f)(int), std::size_t bin_size, std::size_t bins)
{
  std::vector<double> means(bins, 0.);
  for (std::size_t k = 0; k < bins; ++k) {
    for (std::size_t i = 0; i < bin_size; ++i)
      means[k] += f(k * bin_size + i);
    means[k] /= bin_size;
  }
  return means;
}

double expected(double (*f)(int), double (*g)(int), std::size_t bin_size, std::size_t bins)
{
  std::vector<double> a = bin_means(f, bin_size, bins), b = bin_means(g, bin_size, bins);
  double abar = 0., bbar = 0.;
  for (std::size_t k = 0; k < bins; ++k) {
    abar += a[k] / bins;
    bbar += b[k] / bins;
  }
  double sum = 0.;
  for (std::size_t k = 0; k < bins; ++k)
    sum += (a[k] - abar) * (b[k] - bbar);
  return sum / (bins * (bins - 1.));
}

} // namespace

TEST(McdataCovariance, ScalarObservables)
{
  alps::RealObservable a("a"), b("b");
  for (int i = 0; i < measurements; ++i) {
    a << first(i);
    b << second(i);
  }
  alps::alea::mcdata<double> da(a), db(b);
  ASSERT_GT(da.bin_number(), 1u);
  const double reference = expected(first, second, da.bin_size(), da.bin_number());
  EXPECT_NEAR(da.covariance(db), reference, 1e-14);
  EXPECT_NEAR(da.accurate_covariance(db), reference, 1e-14);
}

TEST(McdataCovariance, VectorObservables)
{
  double (*x[2])(int) = {first, second};
  double (*y[3])(int) = {second, third, first};
  alps::RealVectorObservable a("a"), b("b");
  for (int i = 0; i < measurements; ++i) {
    std::valarray<double> va(2), vb(3);
    for (int p = 0; p < 2; ++p)
      va[p] = x[p](i);
    for (int q = 0; q < 3; ++q)
      vb[q] = y[q](i);
    a << va;
    b << vb;
  }
  alps::alea::mcdata<std::vector<double> > da(a), db(b);
  ASSERT_GT(da.bin_number(), 1u);
  const Eigen::MatrixXd cov = da.covariance(db);
  const Eigen::MatrixXd accurate = da.accurate_covariance(db);
  ASSERT_EQ(cov.rows(), 2);
  ASSERT_EQ(cov.cols(), 3);
  ASSERT_EQ(accurate.rows(), 2);
  ASSERT_EQ(accurate.cols(), 3);
  for (int p = 0; p < 2; ++p)
    for (int q = 0; q < 3; ++q) {
      const double reference = expected(x[p], y[q], da.bin_size(), da.bin_number());
      EXPECT_NEAR(cov(p, q), reference, 1e-13) << "element (" << p << "," << q << ")";
      EXPECT_NEAR(accurate(p, q), reference, 1e-13) << "element (" << p << "," << q << ")";
    }
}

TEST(McdataCovariance, ObservableEvaluator)
{
  alps::RealVectorObservable a("a");
  for (int i = 0; i < measurements; ++i) {
    std::valarray<double> va(2);
    va[0] = first(i);
    va[1] = third(i);
    a << va;
  }
  alps::RealVectorObsevaluator ea(a), eb(a);
  const Eigen::MatrixXd cov = ea.covariance(eb);
  ASSERT_EQ(cov.rows(), 2);
  ASSERT_EQ(cov.cols(), 2);
  alps::alea::mcdata<std::vector<double> > da(a);
  EXPECT_NEAR(cov(0, 1), expected(first, third, da.bin_size(), da.bin_number()), 1e-13);
  EXPECT_NEAR(cov(1, 0), cov(0, 1), 1e-15);
  // covariance() subtracts two numbers of the size of the squared mean (about 36
  // here), so it is less accurate than accurate_covariance()
  EXPECT_NEAR(cov(1, 1), expected(third, third, da.bin_size(), da.bin_number()), 1e-10);
}
