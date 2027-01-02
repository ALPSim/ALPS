// Copyright (C) 2026 ALPS collaboration. SPDX-License-Identifier: MIT
// The observable layer on ALEA v2, <alps/alea/observables.hpp>, held to the
// same answers as the libraries it is meant to replace.
#include "streams.hpp"

#include <alps/alea.hpp>
#include <alps/alea/observables.hpp>
#include <alps/alea/observables_io.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <valarray>
#include <vector>

namespace {

using alps::alea::histogram;
using alps::alea::observable;
using alps::alea::observable_set;
using alps::alea::observable_result;
using alps::alea::result_set;
using statistics_test::ar1_exact_error;
using statistics_test::ar1_series;
using statistics_test::binned_error;

const std::size_t n = std::size_t(1) << 16;

// The textbook jackknife of f over equally long bins of several series.
struct jackknife {
    double mean, error;
};

template <typename F> jackknife hand_jackknife(const std::vector<std::vector<double> > & series, std::size_t bins, F f) {
    const std::size_t length = series[0].size() / bins;
    std::vector<double> total(series.size(), 0.);
    std::vector<std::vector<double> > bin(series.size(), std::vector<double>(bins, 0.));
    for (std::size_t s = 0; s < series.size(); ++s)
        for (std::size_t t = 0; t < bins * length; ++t) {
            bin[s][t / length] += series[s][t];
            total[s] += series[s][t];
        }
    std::vector<double> mean(series.size()), left(series.size());
    for (std::size_t s = 0; s < series.size(); ++s)
        mean[s] = total[s] / (bins * length);
    const double full = f(mean);
    double sum = 0, sum2 = 0;
    for (std::size_t b = 0; b < bins; ++b) {
        for (std::size_t s = 0; s < series.size(); ++s)
            left[s] = (total[s] - bin[s][b]) / ((bins - 1) * length);
        // The pseudo-value of bin b.
        const double value = bins * full - (bins - 1) * f(left);
        sum += value;
        sum2 += value * value;
    }
    const double average = sum / bins;
    return {average, std::sqrt((sum2 / bins - average * average) / (bins - 1))};
}

}

// One stream: the layer reports what the engine's binning analysis reports,
// and its bins are the hand-computed ones.
TEST(Observables, ScalarMatchesEngineAndHandBins)
{
    const std::vector<double> values = ar1_series(20261116, 0.9, n);
    observable_set set;
    set << observable("x") << observable("plain").without_bins();
    alps::alea::autocorr_acc<double> engine(1);
    for (double value : values) {
        set["x"] << value;
        set["plain"] << value;
        engine << value;
    }
    EXPECT_EQ(set["x"].count(), n);
    const result_set results = set.results();
    const observable_result x = results["x"], plain = results["plain"];
    const alps::alea::autocorr_result<double> reference = engine.finalize();

    EXPECT_EQ(x.count(), n);
    EXPECT_EQ(x.mean(), std::accumulate(values.begin(), values.end(), 0.) / n);
    EXPECT_EQ(x.error(), reference.stderror()[0]);
    EXPECT_NEAR(x.error(), binned_error(values, 512), 1e-10 * x.error());
    EXPECT_EQ(x.tau(), reference.tau()[0]);
    EXPECT_EQ(x.converged(), alps::alea::CONVERGED);
    EXPECT_NEAR(x.binning_errors()[4], binned_error(values, 16), 1e-10 * x.error());

    ASSERT_TRUE(x.has_bins());
    EXPECT_EQ(x.bin_size(), 512u);
    const std::vector<std::vector<double> > bins = x.bin_means();
    ASSERT_EQ(bins.size(), 128u);
    for (std::size_t i = 0; i < bins.size(); ++i)
        ASSERT_NEAR(bins[i][0], std::accumulate(values.begin() + 512 * i, values.begin() + 512 * (i + 1), 0.) / 512, 1e-13);

    // Without bins: the naive error, no autocorrelation time, no jackknife.
    EXPECT_EQ(plain.mean(), x.mean());
    EXPECT_NEAR(plain.error(), binned_error(values, 1), 1e-10 * plain.error());
    EXPECT_TRUE(std::isnan(plain.tau()));
    EXPECT_FALSE(plain.has_bins());
}

TEST(Observables, VectorLearnsItsSizeAndKeepsIt)
{
    observable_set set;
    set << observable("v").labels({"first", "second"});
    statistics_test::normal xi(3);
    std::vector<double> first, second;
    for (int t = 0; t < 4096; ++t) {
        first.push_back(xi());
        second.push_back(2 + 3 * xi());
        set["v"] << std::vector<double>({first.back(), second.back()});
    }
    EXPECT_THROW(set["v"] << 1.0, std::invalid_argument);

    const observable_result v = set.results()["v"];
    ASSERT_EQ(v.size(), 2u);
    EXPECT_EQ(v.labels()[1], "second");
    EXPECT_NEAR(v.mean_vector()[1], std::accumulate(second.begin(), second.end(), 0.) / 4096, 1e-13);
    EXPECT_NEAR(v.error_vector()[0], binned_error(first, 32), 1e-10);
    EXPECT_NEAR(v.error_vector()[1], binned_error(second, 32), 1e-10);
    EXPECT_THROW(v.mean(), std::logic_error);
}

// y = x + noise: the covariance of the means is ((1, 1), (1, 1.25)) / N, and
// its diagonal is the squared error.
TEST(Observables, CovarianceOfAVector)
{
    observable_set set;
    set << observable("v");
    statistics_test::normal xi(17);
    for (std::size_t t = 0; t < n; ++t) {
        const double x = xi();
        set["v"] << std::vector<double>({x, x + 0.5 * xi()});
    }
    const observable_result v = set.results()["v"];
    const std::vector<std::vector<double> > cov = v.covariance();
    EXPECT_NEAR(cov[0][0] * n, 1.0, 0.3);
    EXPECT_NEAR(cov[0][1] * n, 1.0, 0.3);
    EXPECT_NEAR(cov[1][1] * n, 1.25, 0.35);
    EXPECT_EQ(cov[0][1], cov[1][0]);
    EXPECT_NEAR(std::sqrt(cov[1][1]), v.error_vector()[1], 1e-12);
}

// U = <x^4> / <x^2>^2 = 3 with error sqrt(24 / N), as in nonlinear.cpp. The
// layer's answer is the textbook jackknife over its 128 bins, however the
// expression is written.
TEST(Observables, FunctionsAreOneJackknifeOverMeasuredBins)
{
    observable_set set;
    set << observable("A") << observable("B") << observable("plain").without_bins() << observable("rare");
    statistics_test::normal xi(424242);
    std::vector<std::vector<double> > series(2);
    for (std::size_t t = 0; t < n; ++t) {
        const double x = xi();
        series[0].push_back(x * x);
        series[1].push_back(x * x * x * x);
        set["A"] << series[0].back();
        set["B"] << series[1].back();
        set["plain"] << x;
        if (t % 3 == 0)
            set["rare"] << x;
    }
    const result_set results = set.results();
    const observable_result a = results["A"], b = results["B"];
    const jackknife expected =
        hand_jackknife(series, 128, [](const std::vector<double> & m) { return m[1] / (m[0] * m[0]); });

    const observable_result written = b / (a * a);
    const observable_result direct = alps::alea::transform(
        [](const std::vector<double> & m) { return std::vector<double>(1, m[1] / (m[0] * m[0])); }, {a, b});
    const observable_result stepwise = b / apply([](double m) { return m * m; }, a) * 1.0 + 0.0;
    for (const observable_result & u : {written, direct, stepwise}) {
        EXPECT_NEAR(u.mean(), expected.mean, 1e-11);
        EXPECT_NEAR(u.error(), expected.error, 1e-11);
    }
    EXPECT_NEAR(3.0, written.mean(), 4 * std::sqrt(24.0 / n));
    EXPECT_NEAR(1.0, written.error() / std::sqrt(24.0 / n), 0.25);

    // A step evaluates its own function only, at the means and once per bin,
    // and never at a point that was not measured.
    std::size_t calls = 0;
    observable_result sum = alps::alea::transform([&calls](const std::vector<double> & m) {
        ++calls;
        if (std::abs(m[0] - 3) > 1)
            throw std::domain_error("far from the mean of B");
        return m;
    }, {b});
    const std::size_t once = calls;
    EXPECT_LE(once, 129u);
    for (int i = 1; i != 50; ++i)
        sum = sum + b;
    EXPECT_EQ(calls, once);
    EXPECT_NEAR(sum.mean(), 50 * b.mean(), 1e-10);
    EXPECT_NEAR(sum.error() / (50 * (b * 1.0).error()), 1, 1e-10);

    // No bins, or bins that do not line up: an error, not a guess.
    EXPECT_THROW(a * results["plain"], std::invalid_argument);
    EXPECT_THROW(a * results["rare"], std::invalid_argument);
}

// The sign s is +1 with probability 0.8, and O = 1 + 0.3 s + xi. The
// samples are s O: <s O> = 0.9 and <s> = 0.6, so the ratio is 1.5. Its error
// follows from Var(s O) = 1.64, Var(s) = 0.64 and Cov(s O, s) = 0.64.
// White noise with a slowly changing amplitude, on top of a large mean: x and
// x^2 are nearly uncorrelated, but the variance <x^2> - <x>^2 is not, and its
// error is too small. The flag of a function looks at its own bins as well.
TEST(Observables, ConvergenceOfAFunction)
{
    for (const double phi : {0., 0.995}) {
        observable_set set;
        set << observable("x") << observable("x2") << observable("noise") << observable("one");
        statistics_test::normal xi(17);
        double slow = xi();
        for (int t = 0; t < 6000; ++t) {
            const double x = 10 + std::exp(slow / 2) * xi();
            set["x"] << x;
            set["x2"] << x * x;
            set["noise"] << 50 * xi();
            set["one"] << 1.;
            slow = phi * slow + std::sqrt(1 - phi * phi) * xi();
        }
        const result_set results = set.results();
        const observable_result x = results["x"], x2 = results["x2"], noise = results["noise"];
        const observable_result variance = x2 - x * x;
        const alps::alea::error_convergence expected = phi == 0 ? alps::alea::CONVERGED : alps::alea::NOT_CONVERGED;
        EXPECT_EQ(x.converged(), alps::alea::CONVERGED) << phi;
        EXPECT_EQ(x2.converged(), alps::alea::CONVERGED) << phi;
        EXPECT_EQ(variance.converged(), expected) << phi;
        EXPECT_EQ((-variance / 2 + 1).converged(), expected) << phi;
        // no better than what it was computed from, even if other noise dominates
        EXPECT_EQ((noise + variance).converged(), expected) << phi;
        // only rounding errors
        EXPECT_EQ((results["one"] * results["one"]).converged(), alps::alea::CONVERGED);
    }
}

// The noise of the sign hides slow fluctuations in the samples and in the
// sign, and cancels in their ratio. The flag must look at the ratio.
TEST(Observables, ConvergenceOfASignedObservable)
{
    for (const double phi : {0., 0.998}) {
        observable_set set;
        set << observable("Sign") << observable("O").signed_by("Sign") << observable("SO");
        statistics_test::normal xi(29);
        double slow = xi();
        for (int t = 0; t < 65536; ++t) {
            const double sign = xi.uniform() < 0.8 ? 1. : -1.;
            set["Sign"] << sign;
            set["O"] << sign * (10 + 0.1 * slow);
            set["SO"] << sign * (10 + 0.1 * slow);
            slow = phi * slow + std::sqrt(1 - phi * phi) * xi();
        }
        const result_set results = set.results();
        EXPECT_EQ(results["O"].converged(), phi == 0 ? alps::alea::CONVERGED : alps::alea::NOT_CONVERGED) << phi;
        EXPECT_EQ(results["O"].converged(), (results["SO"] / results["Sign"]).converged()) << phi;
    }
}

// After one sample the values are known and their errors are not.
TEST(Observables, OneSample)
{
    observable_set set;
    set << observable("Sign") << observable("O").signed_by("Sign") << observable("x");
    set["Sign"] << 1.;
    set["O"] << 3.;
    set["x"] << 2.;
    const result_set results = set.results();
    const observable_result square = results["x"] * results["x"];
    EXPECT_EQ(results["x"].mean(), 2);
    EXPECT_EQ(square.mean(), 4);
    EXPECT_EQ(results["O"].mean(), 3);
    EXPECT_FALSE(std::isfinite(square.error()));
    EXPECT_FALSE(std::isfinite(results["O"].error()));
}

TEST(Observables, SignedObservableIsARatioByJackknife)
{
    const double exact_error = std::sqrt((1.64 / 0.36 + 0.81 * 0.64 / 0.1296 - 2 * 0.9 * 0.64 / 0.216) / n);
    observable_set set;
    set << observable("Sign") << observable("O").signed_by("Sign");
    statistics_test::normal xi(8128);
    std::vector<std::vector<double> > series(2);
    for (std::size_t t = 0; t < n; ++t) {
        const double sign = xi.uniform() < 0.8 ? 1. : -1.;
        series[0].push_back(sign * (1 + 0.3 * sign + xi()));
        series[1].push_back(sign);
        set["Sign"] << sign;
        set["O"] << series[0].back();
    }
    const result_set results = set.results();
    const observable_result ratio = results["O"];
    const jackknife expected = hand_jackknife(series, 128, [](const std::vector<double> & m) { return m[0] / m[1]; });
    EXPECT_EQ(ratio.sign(), "Sign");
    EXPECT_NEAR(ratio.mean(), expected.mean, 1e-11);
    EXPECT_NEAR(ratio.error(), expected.error, 1e-11);
    EXPECT_NEAR(1.5, ratio.mean(), 4 * exact_error);
    EXPECT_NEAR(1.0, ratio.error() / exact_error, 0.25);

    // The covariance is that of the ratio; its bins would be those of s O.
    EXPECT_NEAR(ratio.covariance()[0][0], ratio.error() * ratio.error(), 1e-14);
    EXPECT_THROW(ratio.bin_means(), std::logic_error);

    // In a function, the signed observable is still numerator over sign.
    const jackknife squared =
        hand_jackknife(series, 128, [](const std::vector<double> & m) { return m[0] * m[0] / (m[1] * m[1]); });
    EXPECT_NEAR((ratio * ratio).error(), squared.error, 1e-11);

    observable_set orphan;
    orphan << observable("O").signed_by("Sign");
    orphan["O"] << 1.0;
    EXPECT_THROW(orphan.results(), std::runtime_error);
}

// Eight independent runs at phi = 0.9, merged: counts add up, no sample is
// lost, and the error is that of the pooled data (as ManyRuns in merge.cpp).
TEST(Observables, MergedRunsPoolTheirStatistics)
{
    const int runs = 8, replicas = 40;
    const std::size_t run_length = std::size_t(1) << 13;
    double error = 0, sum = 0;
    for (int r = 0; r < replicas; ++r) {
        observable_set pooled;
        sum = 0;
        for (int k = 0; k < runs; ++k) {
            observable_set run;
            run << observable("x") << histogram("h", -1, 1);
            for (double value : ar1_series(104729u * r + 31u * k + 7, 0.9, run_length)) {
                run["x"] << value;
                run["h"] << (value > 0 ? 1 : -1);
                sum += value;
            }
            pooled.merge(run.results());
        }
        const result_set results = pooled.results();
        ASSERT_EQ(results["x"].count(), runs * run_length);
        ASSERT_NEAR(results["x"].mean(), sum / (runs * run_length), 1e-13);
        ASSERT_EQ(results["h"].histogram()[0] + results["h"].histogram()[2], runs * run_length);
        ASSERT_EQ(results["h"].histogram()[1], 0u);
        error += results["x"].error() / replicas;
    }
    const double pooled_error = ar1_exact_error(0.9, run_length) / std::sqrt(double(runs));
    EXPECT_GE(error / pooled_error, 0.9);
    EXPECT_LE(error / pooled_error, 1.05);
}

TEST(Observables, DeclarationsAndReset)
{
    observable_set set;
    set << observable("x") << histogram("h", 0, 9);
    EXPECT_THROW(set << observable("x"), std::invalid_argument);
    EXPECT_THROW(set["y"], std::out_of_range);
    EXPECT_THROW(set["h"] << 10, std::out_of_range);
    EXPECT_THROW(set["h"] << 0.5, std::out_of_range);
    EXPECT_THROW(set.results()["x"].mean(), std::runtime_error);

    set["x"] << 1.0;
    set["h"] << 3;
    observable_set copy = set;
    set.reset();
    EXPECT_EQ(set["x"].count(), 0u);
    EXPECT_EQ(set["h"].count(), 0u);
    EXPECT_EQ(copy["x"].count(), 1u);
    EXPECT_THROW(set["x"] << std::vector<double>(), std::invalid_argument);
    EXPECT_THROW(set["h"] << std::vector<double>(), std::invalid_argument);
    // A ratio needs bins.
    EXPECT_THROW(set << observable("s").signed_by("Sign").without_bins(), std::invalid_argument);
    EXPECT_THROW(set << histogram("s", 0, 1).signed_by("Sign"), std::invalid_argument);
    // After a reset the size may be chosen again.
    set["x"] << std::vector<double>({1., 2.});
    EXPECT_EQ(set.results()["x"].size(), 2u);
    EXPECT_EQ(copy.results()["h"].histogram()[3], 1u);
}

// An observable outside a set, one fixed to numbers, and a set that shares
// the observable it is given.
TEST(Observables, HandlesAndFixedSizes)
{
    alps::alea::accumulator energy(observable("E").components(1));
    energy << 1.0 << 3.0;
    EXPECT_THROW(energy << std::vector<double>({1., 2.}), std::invalid_argument);
    EXPECT_EQ(energy.result().mean(), 2.0);

    observable_set set;
    set.insert("energy", energy);
    set["energy"] << 8.0;
    EXPECT_EQ(energy.count(), 3u);
    EXPECT_EQ(set.results()["energy"].mean(), 4.0);
    set.erase("energy");
    EXPECT_FALSE(set.has("energy"));
    EXPECT_THROW(set.erase("energy"), std::out_of_range);
    EXPECT_EQ(energy.result().mean(), 4.0);

    result_set results;
    results.insert("twice", energy.result() * 2.0);
    results.insert("energy", energy.result());
    EXPECT_NEAR(results.select({"twice"})["twice"].mean(), 8.0, 1e-13);
    EXPECT_FALSE(results.select({"twice"}).has("energy"));
    std::ostringstream printed;
    printed << results["energy"];
    EXPECT_EQ(printed.str().substr(0, 6), "4 +/- ");

    alps::alea::accumulator density(observable("n").signed_by("Sign"));
    EXPECT_THROW(density.result(), std::logic_error);
}

// A sample given as a vector makes the observable a vector, also with one
// component, so that it is written as an array; packing, merging and
// arithmetic keep that, and a reduction to one number is a number.
TEST(Observables, OneComponentVectorStaysAVector)
{
    observable_set set;
    set << observable("number") << observable("vector");
    for (int i = 0; i != 256; ++i) {
        set["number"] << double(i % 4);
        set["vector"] << std::valarray<double>(double(i % 4), 1);
    }
    const alps::alea::result_set results = alps::alea::unpack(alps::alea::pack(set.results()));
    EXPECT_TRUE(results["number"].is_scalar());
    EXPECT_FALSE(results["vector"].is_scalar());
    EXPECT_EQ(results["vector"].size(), 1u);
    EXPECT_DOUBLE_EQ(results["vector"].mean_vector()[0], 1.5);
    EXPECT_FALSE((2. * results["vector"]).is_scalar());

    observable_set merged;
    merged.merge(results);
    EXPECT_FALSE(merged.results()["vector"].is_scalar());

    const alps::alea::observable_result sum = alps::alea::transform(
        [](const std::vector<double> &x) { return std::vector<double>(1, x[0] + x[1]); },
        {results["number"], results["vector"]});
    EXPECT_TRUE(sum.is_scalar());
    EXPECT_DOUBLE_EQ(sum.mean(), 3.);
}

// Scaling and shifting by a number is exact and needs no bins; any other
// function of a result without bins is refused.
TEST(Observables, ConstantsCombineWithResultsWithoutBins)
{
    observable_set set;
    set << observable("plain").without_bins();
    for (int i = 0; i != 100; ++i)
        set["plain"] << double(i % 4);
    const observable_result plain = set.results()["plain"];
    const observable_result shifted = 1. - 2. * plain / 4. + 3.;
    EXPECT_FALSE(shifted.has_bins());
    EXPECT_EQ(shifted.count(), plain.count());
    EXPECT_DOUBLE_EQ(shifted.mean(), 4. - plain.mean() / 2.);
    EXPECT_DOUBLE_EQ(shifted.error(), plain.error() / 2.);
    EXPECT_DOUBLE_EQ(shifted.variance_vector()[0], plain.variance_vector()[0] / 4.);
    EXPECT_DOUBLE_EQ((-plain).mean(), -plain.mean());
    EXPECT_THROW(1. / plain, std::invalid_argument);
    // Of a signed observable, the ratio is scaled.
    observable_set with_sign;
    with_sign << observable("Sign") << observable("O").signed_by("Sign");
    for (int i = 0; i != 512; ++i) {
        with_sign["Sign"] << (i % 5 ? 1. : -1.);
        with_sign["O"] << std::vector<double>({double(i % 7), 1.});
    }
    const observable_result ratio = with_sign.results()["O"];
    const observable_result scaled = alps::alea::linear(ratio, {1, 0}, {2., 1.}, {0., 3.}, false);
    EXPECT_EQ(scaled.mean_vector()[0], 2. * ratio.mean_vector()[1]);
    EXPECT_EQ(scaled.error_vector()[1], ratio.error_vector()[0]);
    EXPECT_NEAR((scaled * scaled).error_vector()[0], 4. * (ratio * ratio).error_vector()[1], 1e-12);
    EXPECT_THROW(plain * plain, std::invalid_argument);
}

// Independent runs joined: counts add up, the error is that of independent
// runs, and the bins are kept for functions of results.
TEST(Observables, JoinedRunsKeepTheirBins)
{
    std::vector<observable_result> runs, uneven;
    for (int run = 0; run != 2; ++run) {
        observable_set set;
        set << observable("x").bins(8);
        for (int i = 0; i != 1024 * (run + 1); ++i)
            set["x"] << double((i * 7 + run) % 5);
        (run == 0 ? runs : uneven).push_back(set.results()["x"]);
        if (run == 0) {
            observable_set twin;
            twin << observable("x").bins(8);
            for (int i = 0; i != 1024; ++i)
                twin["x"] << double((i * 3) % 5);
            runs.push_back(twin.results()["x"]);
        }
    }
    const observable_result joined = alps::alea::join(runs);
    EXPECT_EQ(joined.count(), 2048u);
    EXPECT_DOUBLE_EQ(joined.mean(), (runs[0].mean() + runs[1].mean()) / 2.);
    EXPECT_DOUBLE_EQ(joined.error(), std::hypot(runs[0].error(), runs[1].error()) / 2.);
    ASSERT_TRUE(joined.has_bins());
    EXPECT_EQ(joined.bin_means().size(), 16u);
    const observable_result square = joined * joined;    // jackknife, bias corrected
    EXPECT_NEAR(square.mean(), joined.mean() * joined.mean(), 0.1 * square.error());

    const observable_result mixed = alps::alea::join({runs[0], uneven[0]});
    EXPECT_EQ(mixed.count(), 1024u + 2048u);
    // Pairs of the shorter bins make bins of the longer ones: 8 / 2 + 8.
    EXPECT_EQ(mixed.bin_size(), 256u);
    const std::vector<std::vector<double> > bins = mixed.bin_means(), shorter = runs[0].bin_means();
    ASSERT_EQ(bins.size(), 12u);
    EXPECT_DOUBLE_EQ(bins[0][0], (shorter[0][0] + shorter[1][0]) / 2.);
    EXPECT_DOUBLE_EQ(bins[4][0], uneven[0].bin_means()[0][0]);
}
