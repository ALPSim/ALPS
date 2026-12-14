/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 1998-2026 ALPS Collaboration
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/


// Grid checks adapted from CQMP/Maxent test/gridTest.cpp at
// a3992534228b0de732e033ae23154969724814be: combine the odd/even cases,
// supply ALPS parameters directly, and check finite, ordered grid points.
#include "maxent.hpp"
#include "eigen_lapack.hpp"
#include "maxent_grid.hpp"
#include "maxent_kernel.hpp"

#include <gtest/gtest.h>
#include <alps/testing/temporary_directory.hpp>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
alps::input::maxent_parameters read(alps::params parameters) {
  alps::input::define_maxent_parameters(parameters);
  return alps::input::read_maxent_parameters(parameters);
}
}

TEST(MaxEntDefaultModel, TabulatedInterpolationAndExtrapolation) {
  alps::testing::TemporaryDirectory temporary;
  const auto filename = temporary.path() / "model.dat";
  {
    std::ofstream model(filename.string());
    model << "\n  # comment\n\n-2 0.08 trailing annotation\n0 0.10\n\n2 0.12\n\n";
  }
  alps::input::maxent_parameters parameters{};
  parameters.default_model = filename.string();
  parameters.omega_min = -3.0;
  parameters.omega_max = 3.0;
  TabFunction model(parameters);
  for (double omega : {-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0})
    EXPECT_NEAR(model(omega), 0.10 + 0.01 * omega, 1e-14);
}

TEST(MaxEntDefaultModel, RejectInvalidTables) {
  alps::testing::TemporaryDirectory temporary;
  const auto filename = temporary.path() / "model.dat";
  alps::input::maxent_parameters parameters{};
  parameters.default_model = filename.string();
  parameters.omega_min = -2.0;
  parameters.omega_max = 2.0;
  for (const char* contents : {"", "# comment only\n", "0 1\n",
                               "-2 1\ninvalid row\n2 1\n", "-2 1\n0\n2 1\n",
                               "-2 1\n-2 1\n", "2 1\n-2 1\n"}) {
    SCOPED_TRACE(contents);
    {
      std::ofstream model(filename.string());
      model << contents;
    }
    EXPECT_THROW(TabFunction invalid(parameters), std::invalid_argument);
  }
}

TEST(MaxEntSVD, RectangularThinFactors) {
  matrix_type tall(5, 3);
  tall << 3, 0, 0,
          4, 0, 0,
          0, 0, 1,
          0, 3, 0,
          0, 0, 0;
  for (bool transpose : {false, true}) {
    const matrix_type original = transpose ? matrix_type(tall.transpose()) : tall;
    SCOPED_TRACE(transpose ? "wide" : "tall");
    matrix_type input = original;
    // Previous allocations assumed NDAT <= NFREQ, leaving singular values and
    // factor columns unwritten when the input kernel had more rows than columns.
    const auto rows = input.rows(), columns = input.cols();
    const double poison = std::numeric_limits<double>::quiet_NaN();
    vector_type singular = vector_type::Constant(rows, poison);
    matrix_type left = matrix_type::Constant(rows, rows, poison);
    matrix_type right = matrix_type::Constant(rows, columns, poison);
    lapack_svd(input, singular, right, left);
    ASSERT_EQ(singular.size(), 3);
    ASSERT_EQ(left.rows(), rows);
    ASSERT_EQ(left.cols(), 3);
    ASSERT_EQ(right.rows(), 3);
    ASSERT_EQ(right.cols(), columns);
    ASSERT_TRUE(singular.allFinite());
    ASSERT_TRUE(left.allFinite());
    ASSERT_TRUE(right.allFinite());
    EXPECT_NEAR(singular[0], 5.0, 1e-12);
    EXPECT_NEAR(singular[1], 3.0, 1e-12);
    EXPECT_NEAR(singular[2], 1.0, 1e-12);
    EXPECT_LT((left * singular.asDiagonal() * right - original).norm(), 1e-12);
  }
}

TEST(MaxEntGrid, EndpointsAndOrdering) {
  // LogarithmicBoundsAndSymmetry checks the log grid more strictly.
  for (int count : {5, 128, 2001}) {
    for (const char* name : {"Lorentzian", "half lorentzian", "half-lorentzian", "Quadratic",
                             "linear"}) {
      SCOPED_TRACE(std::string(name) + ": " + std::to_string(count));
      alps::input::maxent_parameters parameters{};
      parameters.nfreq = count;
      parameters.frequency_grid = name;
      parameters.cut = 0.01;
      parameters.spread = 4.0;
      parameters.log_min = 1e-4;
      grid points(parameters);
      ASSERT_EQ(points.t_array().size(), static_cast<std::size_t>(count + 1));
      EXPECT_NEAR(points(0), 0.0, 1e-10);
      EXPECT_NEAR(points(count), 1.0, 1e-10);
      for (int index = 1; index <= count; ++index) {
        ASSERT_TRUE(std::isfinite(points(index)));
        ASSERT_GT(points(index), points(index - 1));
      }
      if (count % 2 == 0 && std::string(name).rfind("half", 0) != 0)
        EXPECT_NEAR(points(count / 2), 0.5, 1e-10);
    }
  }
}

TEST(MaxEntGrid, RejectDegenerateLorentzianCut) {
  for (const char* name : {"Lorentzian", "half lorentzian"}) {
    SCOPED_TRACE(name);
    alps::input::maxent_parameters parameters{};
    parameters.nfreq = 31;
    parameters.frequency_grid = name;
    parameters.cut = 0.5;
    EXPECT_THROW(grid invalid(parameters), std::invalid_argument);
    parameters.cut = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(grid invalid(parameters), std::invalid_argument);
  }
}

TEST(MaxEntGrid, LogarithmicBoundsAndSymmetry) {
  alps::input::maxent_parameters parameters{};
  parameters.frequency_grid = "log";
  parameters.cut = 0.01;
  parameters.log_min = 1e-4;
  for (int count : {3, 4, 5, 31, 129, 2000, 2001}) {
    SCOPED_TRACE(count);
    parameters.nfreq = count;
    grid points(parameters);
    ASSERT_EQ(points.t_array().size(), static_cast<std::size_t>(count + 1));
    EXPECT_NEAR(points(0), 0.0, 1e-14);
    EXPECT_NEAR(points(count), 1.0, 1e-14);
    for (int index=0; index<=count; ++index) {
      EXPECT_NEAR(points(index) + points(count-index), 1.0, 1e-14);
      if (index > 0)
        EXPECT_GT(points(index), points(index-1));
    }
    if (count % 2 != 0) {
      EXPECT_NEAR(points(count/2), 0.5 - 1e-4, 1e-14);
      EXPECT_NEAR(points(count/2+1), 0.5 + 1e-4, 1e-14);
    }
  }
  for (int count : {0, 1, 2}) {
    parameters.nfreq = count;
    EXPECT_THROW(grid invalid(parameters), std::invalid_argument);
  }
  parameters.nfreq = 5;
  for (double minimum : {-1.0, 0.0, 0.5, 1.0, std::numeric_limits<double>::quiet_NaN()}) {
    parameters.log_min = minimum;
    EXPECT_THROW(grid invalid(parameters), std::invalid_argument);
  }
}

// Exact zeroth Legendre moment and parity identities independently check the
// closed-form Legendre kernel, including its regular limit at zero frequency.
TEST(MaxEntKernel, FermionicLegendreMoments) {
  constexpr double beta = 2.5;
  alps::params parameters;
  parameters["NDAT"] = 4;
  parameters["NFREQ"] = 3;
  parameters["BETA"] = beta;
  parameters["DATASPACE"] = std::string("legendre");
  parameters["KERNEL"] = std::string("fermionic");
  parameters["PARTICLE_HOLE_SYMMETRY"] = false;
  vector_type frequencies(3);
  frequencies << -1.0, 0.0, 1.0;
  vector_type input_grid = vector_type::Zero(4);
  kernel continuation(read(parameters), frequencies, input_grid);
  ASSERT_EQ(continuation.getDataspaceType(), legendre_dataspace);
  ASSERT_EQ(continuation.getKernelType(), legendre_fermionic_kernel);
  const auto& values = continuation();
  ASSERT_EQ(values.rows(), 4);
  ASSERT_EQ(values.cols(), 3);
  ASSERT_TRUE(values.allFinite());
  EXPECT_NEAR(values(0, 0), -std::tanh(beta / 2.0), 1e-10);
  EXPECT_NEAR(values(0, 1), -beta / 2.0, 1e-10);
  EXPECT_NEAR(values(0, 2), -std::tanh(beta / 2.0), 1e-10);
  for (int order = 1; order < 4; ++order) {
    EXPECT_NEAR(values(order, 1), 0.0, 1e-10);
    EXPECT_NEAR(values(order, 0), (order % 2 ? -1.0 : 1.0) * values(order, 2), 1e-10);
  }
}

// The time-bosonic kernel is even in omega, tends to T at omega = 0 and to
// |omega|/2 * coth(beta*|omega|/2) at tau = 0 and beta. Upstream's form
// overflows there for beta*omega < -709 and replaces the NaN by 0.
TEST(MaxEntKernel, TimeBosonicLimitsWithoutOverflow) {
  constexpr double beta = 100.0;
  constexpr int count = 5;
  alps::params parameters;
  parameters["NDAT"] = count;
  parameters["NFREQ"] = 7;
  parameters["BETA"] = beta;
  parameters["DATASPACE"] = std::string("time");
  parameters["KERNEL"] = std::string("bosonic");
  parameters["PARTICLE_HOLE_SYMMETRY"] = false;
  vector_type frequencies(7);
  frequencies << -10.0, -1.0, -1e-12, 0.0, 1e-12, 1.0, 10.0;
  vector_type input_grid = vector_type::Zero(count);
  kernel continuation(read(parameters), frequencies, input_grid);
  ASSERT_EQ(continuation.getKernelType(), time_bosonic_kernel);
  const auto& values = continuation();
  ASSERT_TRUE(values.allFinite());
  for (int i = 0; i < count; ++i) {
    SCOPED_TRACE(i);
    // Without TAU_i the imaginary times are uniform from 0 to beta.
    const double tau = i * beta / (count - 1);
    EXPECT_DOUBLE_EQ(input_grid(i), tau);
    EXPECT_EQ(values(i, 3), 1.0 / beta);
    EXPECT_NEAR(values(i, 2), 1.0 / beta, 1e-12 / beta);
    for (int j = 0; j < 3; ++j)
      EXPECT_EQ(values(i, j), values(i, 6 - j));
    const double omega = 1.0;
    const double expected = 0.5 * omega * (std::exp(-omega * tau) + std::exp(-omega * (beta - tau)))
        / (1.0 - std::exp(-omega * beta));
    EXPECT_NEAR(values(i, 5), expected, 1e-14 * expected + 1e-300);
  }
  const double endpoint = 5.0 / std::tanh(beta * 10.0 / 2.0);
  for (int i : {0, count - 1}) {
    EXPECT_NEAR(values(i, 0), endpoint, 1e-14 * endpoint);
    EXPECT_NEAR(values(i, 6), endpoint, 1e-14 * endpoint);
  }
}

TEST(MaxEntKernel, ComplexBosonicConvention) {
  alps::params parameters;
  parameters["NDAT"] = 4;
  parameters["NFREQ"] = 2;
  parameters["BETA"] = 2.0 * std::acos(-1.0);
  parameters["DATASPACE"] = std::string("frequency");
  parameters["KERNEL"] = std::string("bosonic");
  parameters["PARTICLE_HOLE_SYMMETRY"] = false;
  vector_type frequencies(2);
  frequencies << -1.0, 2.0;
  vector_type input_grid = vector_type::Zero(4);
  kernel continuation(read(parameters), frequencies, input_grid);
  ASSERT_EQ(continuation.getKernelType(), frequency_bosonic_kernel);
  // Omega / (i*nu - Omega) at nu=0 and nu=1, with real/imaginary rows.
  matrix_type expected(4, 2);
  expected << -1.0, -1.0,
               0.0,  0.0,
              -0.5, -0.8,
               0.5, -0.4;
  ASSERT_TRUE(continuation().allFinite());
  EXPECT_LT((continuation() - expected).norm(), 1e-12);
}

TEST(MaxEntParameters, RejectUnsupportedContinuations) {
  alps::params parameters;
  parameters["NDAT"] = 4;
  parameters["NFREQ"] = 3;
  parameters["BETA"] = 2.5;
  parameters["DATASPACE"] = std::string("legendre");
  parameters["KERNEL"] = std::string("bosonic");
  parameters["PARTICLE_HOLE_SYMMETRY"] = false;
  vector_type frequencies(3);
  frequencies << -1.0, 0.0, 1.0;
  vector_type input_grid = vector_type::Zero(4);
  EXPECT_THROW(kernel(read(parameters), frequencies, input_grid), std::invalid_argument);

  parameters["BACKCONTINUE"] = true;
  parameters["COVARIANCE_MATRIX"] = std::string("HDF5");
  EXPECT_THROW(alps::input::define_maxent_parameters(parameters), std::invalid_argument);

  // An input file that names COVARIANCE_MATRIX, even empty, selects HDF5
  // covariance input; supplied text is how files and dicts reach params.
  alps::params from_file;
  from_file.supply("BACKCONTINUE", "1");
  from_file.supply("DATA_IN_HDF5", "1");
  from_file.supply("COVARIANCE_MATRIX", "");
  EXPECT_THROW(alps::input::define_maxent_parameters(from_file), std::invalid_argument);
}
