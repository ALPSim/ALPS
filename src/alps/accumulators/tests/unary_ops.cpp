/*
 * Copyright (C) 1998-2018 ALPS Collaboration. See COPYRIGHT.TXT
 * All rights reserved. Use is subject to license terms. See LICENSE.TXT
 */

#include <alps/config.hpp>
#include <alps/accumulators.hpp>
#include "gtest/gtest.h"

#include <cmath>
#include <random>
//This program illustrates a problem with taking an inverse of an observable.

template <typename A>
void test_inversion(void)
{
  typedef typename alps::accumulators::value_type<typename A::accumulator_type>::type T; 
  srand48(0);
  alps::accumulators::accumulator_set measurements;
  measurements<<A("one_half");
  const int samples=1000;

  for(int count=0;count<samples;++count){
      measurements["one_half"]<<drand48();
  }

  alps::accumulators::result_set results(measurements);

  //we have measured about 0.5:
  {
    T xmean=results["one_half"].mean<T>();
    EXPECT_NEAR(xmean, T(0.5), 1.e-1);
  }

  //the inverse of 1/2 should be around two:
  {
    T xmean=results["one_half"].inverse().mean<T>();
    EXPECT_NEAR(xmean, T(2.0), 1.e-1);
  }
  
  //the inverse of 1/2 times 2 should be around four:
  {
    const alps::accumulators::result_wrapper& res=T(2.)/results["one_half"];
    T xmean=res.mean<T>();
    EXPECT_NEAR(xmean, T(4.0), 1.e-1);
  }
}

template <typename A>
void test_negation(void)
{
  typedef typename alps::accumulators::value_type<typename A::accumulator_type>::type T; 
  srand48(0);
  alps::accumulators::accumulator_set measurements;
  measurements<<A("one_half");
  const int samples=1000;

  for(int count=0;count<samples;++count){
      measurements["one_half"]<<drand48();
  }

  alps::accumulators::result_set results(measurements);

  //we have measured about 0.5:
  {
    T xmean=results["one_half"].mean<T>();
    EXPECT_NEAR(xmean, T(0.5), 1.e-1);
  }

  //the negation of 1/2 should be around minus 1/2:
  {
    T xmean=(-results["one_half"]).mean<T>();
    EXPECT_NEAR(xmean, T(-0.5), 1.e-1);
  }
  
  // the difference of exact(1/2) and measured(1/2) should be around zero:
  {
    const alps::accumulators::result_wrapper& res=T(0.5) - results["one_half"];
    T xmean=res.mean<T>();
    EXPECT_NEAR(xmean, T(0.0), 1.e-1);
  }
}

#define MAKE_TEST(atype,dtype,func) TEST(accumulators, func ## _ ## atype ## _ ## dtype) { test_ ## func< alps::accumulators::atype<dtype> >(); } 

MAKE_TEST(FullBinningAccumulator,double,inversion)
MAKE_TEST(LogBinningAccumulator,double,inversion)
MAKE_TEST(NoBinningAccumulator,double,inversion)
MAKE_TEST(MeanAccumulator,double,inversion)

MAKE_TEST(FullBinningAccumulator,double,negation)
MAKE_TEST(LogBinningAccumulator,double,negation)
MAKE_TEST(NoBinningAccumulator,double,negation)
MAKE_TEST(MeanAccumulator,double,negation)

// The error of f(x) is |f'(x)| times the error of x. With full binning it comes
// from a jackknife, which gives another estimate of the same error.
template <typename A>
void test_function_errors(double tolerance)
{
  using alps::accumulators::result_wrapper;
  alps::accumulators::accumulator_set measurements;
  measurements<<A("x");
  std::mt19937_64 random(17);
  std::normal_distribution<double> noise(0.5, 0.1);
  for(int count=0;count<20000;++count){
      measurements["x"]<<noise(random);
  }
  const alps::accumulators::result_set results(measurements);
  const result_wrapper& x=results["x"];
  const double m=x.mean<double>();
  const struct { const char* name; result_wrapper result; double slope; } functions[]={
      {"sin", sin(x), std::cos(m)}, {"cos", cos(x), std::sin(m)}, {"tan", tan(x), 1/std::pow(std::cos(m),2)},
      {"sinh", sinh(x), std::cosh(m)}, {"cosh", cosh(x), std::sinh(m)}, {"tanh", tanh(x), 1/std::pow(std::cosh(m),2)},
      {"asin", asin(x), 1/std::sqrt(1-m*m)}, {"acos", acos(x), 1/std::sqrt(1-m*m)}, {"atan", atan(x), 1/(1+m*m)},
      {"sq", sq(x), 2*m}, {"cb", cb(x), 3*m*m}, {"sqrt", sqrt(x), 0.5/std::sqrt(m)}, {"cbrt", cbrt(x), std::cbrt(m)/(3*m)},
      {"log", log(x), 1/m}, {"abs", abs(x), 1}, {"inverse", x.inverse(), 1/(m*m)}};
  for (const auto& f : functions) {
      const double expected=f.slope*x.error<double>();
      EXPECT_NEAR(f.result.template error<double>(), expected, tolerance*expected) << f.name;
  }
}

TEST(accumulators, function_errors_NoBinningAccumulator) { test_function_errors<alps::accumulators::NoBinningAccumulator<double> >(1e-10); }
TEST(accumulators, function_errors_LogBinningAccumulator) { test_function_errors<alps::accumulators::LogBinningAccumulator<double> >(1e-10); }
TEST(accumulators, function_errors_FullBinningAccumulator) { test_function_errors<alps::accumulators::FullBinningAccumulator<double> >(0.2); }
