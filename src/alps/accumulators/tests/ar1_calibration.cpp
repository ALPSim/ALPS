/*
 * Copyright (C) 2026 ALPS collaboration. SPDX-License-Identifier: MIT
 */

// Error bars against exact values. The AR(1) process
//     x_t = phi x_{t-1} + sqrt(1 - phi^2) xi_t,   xi_t ~ N(0, 1),
// started from its stationary distribution, has unit variance, integrated
// autocorrelation time tau = phi / (1 - phi) in the accumulators' convention
// (error^2 = (1 + 2 tau) var / N), and a known variance of the sample mean.

#include "alps/accumulators.hpp"
#include "alps/accumulators/convergence.hpp"
#include "gtest/gtest.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace acc = alps::accumulators;

namespace {

const double phi = 0.9;
const long samples = 1L << 18;
const int replicas = 8;

// Box-Muller on mt19937_64's raw output, which the C++ standard fixes;
// std::normal_distribution differs between standard libraries.
class normal {
  public:
    explicit normal(std::uint64_t seed) : engine_(seed) {}
    double operator()() {
        const double pi = 3.14159265358979323846;
        double u1 = (engine_() >> 11) * 0x1.0p-53;
        double u2 = (engine_() >> 11) * 0x1.0p-53;
        return std::sqrt(-2 * std::log1p(-u1)) * std::cos(2 * pi * u2);
    }
  private:
    std::mt19937_64 engine_;
};

// Exact standard deviation of the mean of n samples.
double exact_error(long n) {
    double var = ((1 + phi) / (1 - phi) - 2 * phi * (1 - std::pow(phi, n)) / (n * (1 - phi) * (1 - phi))) / n;
    return std::sqrt(var);
}

struct averages {
    double no_binning_error = 0, log_binning_error = 0, full_binning_error = 0;
    double log_binning_tau = 0, full_binning_tau = 0;
};

averages run() {
    averages avg;
    for (int r = 0; r < replicas; ++r) {
        acc::accumulator_set measurements;
        measurements << acc::NoBinningAccumulator<double>("no_binning")
                     << acc::LogBinningAccumulator<double>("log_binning")
                     << acc::FullBinningAccumulator<double>("full_binning");
        normal xi(1000003u * r + 17);
        double x = xi();
        for (long t = 0; t < samples; ++t) {
            measurements["no_binning"] << x;
            measurements["log_binning"] << x;
            measurements["full_binning"] << x;
            x = phi * x + std::sqrt(1 - phi * phi) * xi();
        }
        acc::result_set results(measurements);
        avg.no_binning_error += results["no_binning"].error<double>() / replicas;
        avg.log_binning_error += results["log_binning"].error<double>() / replicas;
        avg.full_binning_error += results["full_binning"].error<double>() / replicas;
        avg.log_binning_tau += results["log_binning"].autocorrelation<double>() / replicas;
        avg.full_binning_tau += results["full_binning"].autocorrelation<double>() / replicas;
    }
    return avg;
}

}

TEST(AccumulatorCalibration, AR1) {
    const averages avg = run();
    const double error = exact_error(samples);
    const double tau = phi / (1 - phi);

    // Binning recovers the exact error. Each replica's estimate scatters by
    // about 9%, from the 256 bins it uses, so the average of 8 by about 3%.
    EXPECT_NEAR(1.0, avg.log_binning_error / error, 0.12);
    EXPECT_NEAR(1.0, avg.full_binning_error / error, 0.12);
    EXPECT_NEAR(tau, avg.log_binning_tau, 0.25 * tau);
    EXPECT_NEAR(tau, avg.full_binning_tau, 0.25 * tau);

    // No binning ignores the correlation: its error is the naive
    // sqrt(var / N), smaller by sqrt((1 - phi) / (1 + phi)).
    EXPECT_NEAR(std::sqrt((1 - phi) / (1 + phi)), avg.no_binning_error / error, 0.02);
}

// Merged runs have enough bins to use longer ones than each run alone.
// Averages the squared error over the replicas, whose expectation is exact.
TEST(AccumulatorCalibration, AR1MergedRuns) {
    const int runs = 100, replicas = 20;
    // Bins of 512 leave out half of the first runs and none of the second.
    for (long length : {1000L, 1024L}) {
        double square = 0, tau = 0;
        for (int r = 0; r < replicas; ++r) {
            acc::accumulator_set merged;
            merged << acc::LogBinningAccumulator<double>("x");
            normal xi(1000003u * r + 17);
            for (int run = 0; run < runs; ++run) {
                acc::accumulator_set one;
                one << acc::LogBinningAccumulator<double>("x");
                double x = xi();
                for (long t = 0; t < length; ++t) {
                    one["x"] << x;
                    x = phi * x + std::sqrt(1 - phi * phi) * xi();
                }
                merged.merge(one);
            }
            const acc::result_set results(merged);
            square += std::pow(results["x"].error<double>(), 2) / replicas;
            tau += results["x"].autocorrelation<double>() / replicas;
        }
        const double exact = exact_error(length) / std::sqrt(double(runs));
        EXPECT_NEAR(1.0, std::sqrt(square) / exact, 0.08) << length;
        EXPECT_NEAR(phi / (1 - phi), tau, 0.15 * phi / (1 - phi)) << length;
    }
}

// A merged accumulator can go on measuring, vectors too. The mean is far from 0,
// so that a single bin of a wrong length would dominate the error.
TEST(AccumulatorCalibration, AR1MeasuringAfterAMerge) {
    typedef std::vector<double> vector;
    const double mean = 100;
    const long cases[][3] = {{1000, 300, 20000}, {1000, 5000, 20000}, {0, 1000, 20000}, {3, 5, 20000}};
    const int replicas = 40;
    for (const auto & lengths : cases) {
        double square = 0;
        for (int r = 0; r < replicas; ++r) {
            acc::accumulator_set merged, other;
            merged << acc::LogBinningAccumulator<vector>("x");
            other << acc::LogBinningAccumulator<vector>("x");
            normal xi(1000003u * r + 17);
            for (int part = 0; part < 3; ++part) {
                acc::accumulator_set & target = part == 1 ? other : merged;
                double x = xi();
                for (long t = 0; t < lengths[part]; ++t) {
                    target["x"] << vector{mean + x, mean - 2 * x};
                    x = phi * x + std::sqrt(1 - phi * phi) * xi();
                }
                if (part == 1)
                    merged.merge(other);
            }
            square += std::pow(acc::result_set(merged)["x"].error<vector>().at(1) / 2, 2) / replicas;
        }
        const long total = lengths[0] + lengths[1] + lengths[2];
        EXPECT_NEAR(1.0, std::sqrt(square) / exact_error(total), 0.12) << lengths[0] << " and " << lengths[1];
    }
}

// The error of runs that are too short is too small and marked as not converged.
// The second element is uncorrelated, so its error is right in every case.
TEST(AccumulatorCalibration, AR1Convergence) {
    typedef std::vector<double> vector;
    typedef std::vector<int> flags;
    const struct { int runs; long length; bool enough; } cases[] = {
        {1, 2700, false}, {100, 90, false}, {100, 9000, true}};
    for (const auto & c : cases) {
        acc::accumulator_set merged;
        merged << acc::LogBinningAccumulator<vector>("x");
        normal xi(17);
        for (int run = 0; run < c.runs; ++run) {
            acc::accumulator_set one;
            one << acc::LogBinningAccumulator<vector>("x");
            double x = xi();
            for (long t = 0; t < c.length; ++t) {
                one["x"] << vector{x, xi()};
                x = phi * x + std::sqrt(1 - phi * phi) * xi();
            }
            merged.merge(one);
        }
        const flags expected{c.enough ? alps::CONVERGED : alps::NOT_CONVERGED, alps::CONVERGED};
        const acc::result_set results(merged);
        const double ratio = results["x"].error<vector>()[0] * std::sqrt(double(c.runs)) / exact_error(c.length);
        EXPECT_NEAR(1.0, ratio, c.enough ? 0.15 : 0.5) << c.runs << " runs of " << c.length;
        EXPECT_EQ(expected, results["x"].converged_errors<vector>()) << c.runs << " runs of " << c.length;
        EXPECT_EQ(expected, merged["x"].result()->converged_errors<vector>());
        EXPECT_EQ(expected, (results["x"] / 2).converged_errors<vector>());

        std::ostringstream printed;
        printed << results["x"];
        EXPECT_EQ(c.enough, printed.str().find("WARNING: ERROR NOT CONVERGED (1 of 2 elements)") == std::string::npos)
            << printed.str();
    }
}

// White noise with a slowly changing amplitude, on top of a large mean: x and
// x^2 are nearly uncorrelated, but the variance <x^2> - <x>^2 is not.
TEST(AccumulatorCalibration, ConvergenceOfAFunctionOfResults) {
    const struct { double phi; int converged; } cases[] = {
        {0, alps::CONVERGED}, {0.995, alps::NOT_CONVERGED}};
    for (const auto & c : cases) {
        acc::accumulator_set measurements;
        measurements << acc::FullBinningAccumulator<double>("x") << acc::FullBinningAccumulator<double>("x2")
                     << acc::FullBinningAccumulator<double>("noise");
        normal xi(17);
        double slow = xi();
        for (long t = 0; t < 6000; ++t) {
            const double x = 10 + std::exp(slow / 2) * xi();
            measurements["x"] << x;
            measurements["x2"] << x * x;
            measurements["noise"] << 50 * xi();
            slow = c.phi * slow + std::sqrt(1 - c.phi * c.phi) * xi();
        }
        const acc::result_set results(measurements);
        const acc::result_wrapper & x = results["x"], & x2 = results["x2"];
        const acc::result_wrapper variance = x2 - x * x;
        EXPECT_EQ(alps::CONVERGED, x.converged_errors<double>()) << c.phi;
        EXPECT_EQ(alps::CONVERGED, x2.converged_errors<double>()) << c.phi;
        EXPECT_EQ(c.converged, variance.converged_errors<double>()) << c.phi;
        EXPECT_EQ(c.converged, (-variance / 2 + 1).converged_errors<double>()) << c.phi;
        // no better than what it was computed from, even if other noise dominates
        EXPECT_EQ(c.converged, (x + variance).converged_errors<double>()) << c.phi;
        EXPECT_EQ(c.converged, (results["noise"] + variance).converged_errors<double>()) << c.phi;
        EXPECT_EQ(c.converged, (variance + results["noise"]).converged_errors<double>()) << c.phi;
    }
}

// The signs of the means and of constant factors change neither errors nor flags.
template <typename A> class SignsOfMeans : public ::testing::Test {};
typedef ::testing::Types<acc::NoBinningAccumulator<double>, acc::LogBinningAccumulator<double>,
                         acc::FullBinningAccumulator<double> > sign_types;
TYPED_TEST_CASE(SignsOfMeans, sign_types);

template <typename A> int flag(acc::result_wrapper const & r) { return r.converged_errors<double>(); }
template <> int flag<acc::NoBinningAccumulator<double> >(acc::result_wrapper const &) { return alps::CONVERGED; }

TYPED_TEST(SignsOfMeans, ErrorsAndConvergence) {
    acc::accumulator_set measurements;
    measurements << TypeParam("a") << TypeParam("minus_a") << TypeParam("b") << TypeParam("one");
    normal xi(17);
    for (long t = 0; t < 20000; ++t) {
        const double a = 10 + xi();
        measurements["a"] << a;
        measurements["minus_a"] << -a;
        measurements["b"] << 10 + xi();
        measurements["one"] << 1.;
    }
    const acc::result_set results(measurements);
    const acc::result_wrapper & a = results["a"], & minus_a = results["minus_a"], & b = results["b"];
    const acc::result_wrapper & one = results["one"];
    const acc::result_wrapper positive[] = {a * b, b * a, a / b, b / a, a * 2, a / 2};
    const acc::result_wrapper negative[] = {minus_a * b, b * minus_a, minus_a / b, b / minus_a, a * -2, a / -2};
    for (int i = 0; i < 6; ++i) {
        const double error = positive[i].template error<double>();
        EXPECT_GT(error, 0) << i;
        EXPECT_NEAR(error, negative[i].template error<double>(), 1e-10 * error) << i;
        EXPECT_NE(alps::NOT_CONVERGED, flag<TypeParam>(positive[i])) << i;
        EXPECT_EQ(flag<TypeParam>(positive[i]), flag<TypeParam>(negative[i])) << i;
    }
    EXPECT_EQ(alps::CONVERGED, flag<TypeParam>(one * one)); // only rounding errors
}

// Result files have the flag where pyalps.checkConvergence reads it.
TEST(AccumulatorCalibration, SavedConvergence) {
    const std::string name = "accumulators_saved_convergence.h5";
    std::remove(name.c_str());
    acc::accumulator_set measurements;
    measurements << acc::LogBinningAccumulator<double>("log_binning")
                 << acc::FullBinningAccumulator<double>("full_binning");
    normal xi(17);
    double x = xi();
    for (long t = 0; t < 2700; ++t) {
        measurements["log_binning"] << x;
        measurements["full_binning"] << x;
        x = phi * x + std::sqrt(1 - phi * phi) * xi();
    }
    acc::result_set results(measurements);
    results.insert("ratio", std::make_shared<acc::result_wrapper>(results["full_binning"] / (results["full_binning"] + 2)));
    {
        alps::hdf5::archive ar(name, "w");
        ar["/simulation/results"] << results;
    }
    alps::hdf5::archive ar(name, "r");
    acc::result_set loaded;
    ar["/simulation/results"] >> loaded;
    for (const char * observable : {"log_binning", "full_binning", "ratio"}) {
        int saved = -1;
        ar["/simulation/results/" + std::string(observable) + "/mean/error_convergence"] >> saved;
        EXPECT_EQ(alps::NOT_CONVERGED, saved) << observable;
        EXPECT_EQ(alps::NOT_CONVERGED, loaded[observable].converged_errors<double>()) << observable;
    }
    ar.close();
    std::remove(name.c_str());
}
