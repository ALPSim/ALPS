// Copyright (C) 2026 ALPS collaboration. SPDX-License-Identifier: MIT
// Merging runs. Splitting one stream over two accumulators and merging them
// must give the count and mean of the whole stream and a calibrated error; and
// merging many independent runs, the shape of every MPI production run, must
// not shorten the bins so far that the error is under-reported.
#include "streams.hpp"

#include <alps/alea.h>
#include <alps/alea.hpp>
#include <alps/accumulators.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <vector>

namespace {

using statistics_test::ar1_exact_error;
using statistics_test::ar1_series;

const double phi = 0.5;
const std::size_t n = std::size_t(1) << 15;

struct estimate {
    std::size_t count;
    double mean, error;
};

// The lowest level holds every sample, and the others full batches only.
void expect_full_batches(const alps::alea::autocorr_result<double> & result)
{
    for (std::size_t level = 1; level < result.nlevel(); ++level) {
        const double length = std::size_t(1) << level;
        EXPECT_EQ(result.level(level).count2(), length * result.level(level).count()) << "level " << level;
        EXPECT_GT(result.level(level).count(), 0) << "level " << level;
    }
}

// The split point: half, or a place that is not a bin boundary at any level.
class SplitMerge : public ::testing::TestWithParam<std::size_t> {
  protected:
    SplitMerge() : values(ar1_series(77, phi, n)) {
        for (double value : values)
            mean += value / n;
    }
    void expect_whole(const estimate & merged, const char * library) const {
        EXPECT_EQ(merged.count, n) << library;
        EXPECT_NEAR(merged.mean, mean, 1e-13) << library;
        // One estimate from at least 128 bins scatters by 6%; the finite bin
        // length costs less than 1% at this phi.
        EXPECT_NEAR(1.0, merged.error / ar1_exact_error(phi, n), 0.3) << library;
    }
    std::vector<double> values;
    double mean = 0;
};

}

TEST_P(SplitMerge, Alea)
{
    alps::ObservableSet first, second;
    first << alps::RealObservable("x");
    second << alps::RealObservable("x");
    for (std::size_t t = 0; t < n; ++t)
        (t < GetParam() ? first : second)["x"] << values[t];
    first << second;
    const alps::RealObsevaluator merged = first["x"];
    if (GetParam() * 2 == n) {
        expect_whole({merged.count(), merged.mean(), merged.error()}, "ALEA");
    } else {
        // ALEA merges runs from their full bins: the samples of an unfinished
        // bin (16 of 10000 and 240 of 22768 here) do not enter the merged
        // mean, so it is the mean of the whole stream only to a fraction of
        // the error.
        const double exact = ar1_exact_error(phi, n);
        EXPECT_NEAR(double(merged.count()), double(n), 0.01 * n);
        EXPECT_NEAR(merged.mean(), mean, 0.1 * exact);
        EXPECT_NEAR(1.0, merged.error() / exact, 0.3);
    }
}

TEST_P(SplitMerge, Accumulators)
{
    namespace acc = alps::accumulators;
    acc::accumulator_set first, second;
    first << acc::LogBinningAccumulator<double>("x");
    second << acc::LogBinningAccumulator<double>("x");
    for (std::size_t t = 0; t < n; ++t)
        (t < GetParam() ? first : second)["x"] << values[t];
    first.merge(second);
    const acc::result_set results(first);
    expect_whole({results["x"].count(), results["x"].mean<double>(), results["x"].error<double>()}, "accumulators");
}

TEST_P(SplitMerge, AleaV2Batch)
{
    alps::alea::batch_acc<double> first(1), second(1);
    for (std::size_t t = 0; t < n; ++t)
        (t < GetParam() ? first : second) << values[t];
    first << second.finalize();
    const alps::alea::batch_result<double> merged = first.finalize();
    expect_whole({merged.count(), merged.mean()[0], merged.stderror()[0]}, "ALEA v2 batch");
}

TEST_P(SplitMerge, AleaV2Autocorr)
{
    using alps::alea::autocorr_acc;
    using alps::alea::autocorr_result;
    autocorr_acc<double> first(1), second(1), whole(1);
    for (std::size_t t = 0; t < n; ++t) {
        (t < GetParam() ? first : second) << values[t];
        whole << values[t];
    }
    const autocorr_result<double> second_result = second.finalize();
    autocorr_result<double> merged;
    const auto merge = [&] {
        first << second_result;
        merged = first.finalize();
    };
    ASSERT_NO_THROW(merge());
    expect_whole({merged.count(), merged.mean()[0], merged.stderror()[0]}, "ALEA v2 autocorr");
    expect_full_batches(merged);

    if (GetParam() * 2 == n) {
        // Split at a bin boundary of every level below the top: the per-level
        // sums of the merged accumulators are those of the whole stream.
        const autocorr_result<double> reference = whole.finalize();
        for (std::size_t level = 0; level < 14; ++level)
            EXPECT_NEAR(reference.level(level).stderror()[0], merged.level(level).stderror()[0],
                        1e-10 * reference.level(level).stderror()[0]) << "level " << level;
    }
}

INSTANTIATE_TEST_SUITE_P(Splits, SplitMerge, ::testing::Values(n / 2, std::size_t(10000), std::size_t(22768)));

namespace {

// Eight independent runs of 2^13 samples at phi = 0.9, merged; averaged over
// replicas to make the comparison sharp. The exact error of the pooled mean is
// that of one run divided by sqrt(8).
const double slow = 0.9;
const int runs = 8;
const std::size_t run_length = std::size_t(1) << 13;
const int replicas = 40;
const double pooled_error = ar1_exact_error(slow, run_length) / std::sqrt(double(runs));
const double floor_ = 0.9;

std::uint64_t run_seed(int replica, int run) { return 104729u * replica + 31u * run + 7; }

}

TEST(ManyRuns, Alea)
{
    double error = 0;
    for (int r = 0; r < replicas; ++r) {
        alps::ObservableSet pooled;
        for (int k = 0; k < runs; ++k) {
            alps::ObservableSet run;
            run << alps::RealObservable("x");
            for (double value : ar1_series(run_seed(r, k), slow, run_length))
                run["x"] << value;
            pooled << run;
        }
        error += alps::RealObsevaluator(pooled["x"]).error() / replicas;
    }
    EXPECT_GE(error / pooled_error, floor_);
    EXPECT_LE(error / pooled_error, 1.05);
}

TEST(ManyRuns, Accumulators)
{
    namespace acc = alps::accumulators;
    double error = 0;
    for (int r = 0; r < replicas; ++r) {
        acc::accumulator_set pooled;
        pooled << acc::LogBinningAccumulator<double>("x");
        for (int k = 0; k < runs; ++k) {
            acc::accumulator_set run;
            run << acc::LogBinningAccumulator<double>("x");
            for (double value : ar1_series(run_seed(r, k), slow, run_length))
                run["x"] << value;
            pooled.merge(run);
        }
        error += acc::result_set(pooled)["x"].error<double>() / replicas;
    }
    EXPECT_GE(error / pooled_error, floor_);
    EXPECT_LE(error / pooled_error, 1.05);
}

TEST(ManyRuns, AleaV2)
{
    double autocorr_error = 0, batch_error = 0;
    for (int r = 0; r < replicas; ++r) {
        alps::alea::autocorr_acc<double> pooled_autocorr(1);
        alps::alea::batch_acc<double> pooled_batch(1);
        for (int k = 0; k < runs; ++k) {
            alps::alea::autocorr_acc<double> autocorr(1);
            alps::alea::batch_acc<double> batch(1);
            for (double value : ar1_series(run_seed(r, k), slow, run_length)) {
                autocorr << value;
                batch << value;
            }
            pooled_autocorr << autocorr.finalize();
            pooled_batch << batch.finalize();
        }
        autocorr_error += pooled_autocorr.finalize().stderror()[0] / replicas;
        batch_error += pooled_batch.finalize().stderror()[0] / replicas;
    }
    EXPECT_GE(autocorr_error / pooled_error, floor_);
    EXPECT_LE(autocorr_error / pooled_error, 1.05);
    // Merged batches are appended and added pairwise: 256 batches of 256
    // samples here, where one run alone has batches of 32.
    EXPECT_GE(batch_error / pooled_error, floor_);
    EXPECT_LE(batch_error / pooled_error, 1.05);
}

// A run without samples changes nothing, also not the levels above its own.
TEST(ManyRuns, AleaV2EmptyRun)
{
    alps::alea::autocorr_acc<double> acc(1);
    for (double value : ar1_series(3, phi, 4097))
        acc << value;
    const alps::alea::autocorr_result<double> before = acc.result();
    acc << alps::alea::autocorr_acc<double>(1).finalize();
    EXPECT_TRUE(before == acc.result());
}

// Neither levels that are added late nor merged runs bring in unfinished batches.
TEST(ManyRuns, AleaV2FullBatches)
{
    alps::alea::autocorr_acc<double> acc(1);
    std::size_t total = 0;
    for (std::size_t length : {17, 1000, 40000, 3, 8192, 8192, 70000}) {
        alps::alea::autocorr_acc<double> run(1);
        for (double value : ar1_series(length, phi, length))
            run << value;
        acc << run.finalize();
        for (int t = 0; t < 500; ++t)
            acc << 0.5;
        total += length + 500;
        const alps::alea::autocorr_result<double> merged = acc.result();
        ASSERT_EQ(merged.count(), total);
        expect_full_batches(merged);
    }
}

// Many runs of a length that leaves an unfinished batch at every level, so that
// one batch in two to five would be an unfinished one.
TEST(ManyRuns, AleaV2UnfinishedBatches)
{
    const struct { double phi; std::size_t runs, length; } cases[] = {{0, 100, 600}, {0, 127, 520}, {0.9, 100, 4800}};
    for (const auto & test : cases) {
        const int repeats = 20;
        const double exact = ar1_exact_error(test.phi, test.length) / std::sqrt(double(test.runs));
        double square = 0, tau = 0;
        for (int r = 0; r < repeats; ++r) {
            alps::alea::autocorr_acc<double> pooled(1);
            for (std::size_t k = 0; k < test.runs; ++k) {
                alps::alea::autocorr_acc<double> run(1);
                for (double value : ar1_series(1000 * r + k + 1, test.phi, test.length))
                    run << value;
                pooled << run.finalize();
            }
            const alps::alea::autocorr_result<double> result = pooled.finalize();
            EXPECT_EQ(result.count(), test.runs * test.length);
            square += std::pow(result.stderror()[0], 2) / repeats;
            tau += result.tau()[0] / repeats;
        }
        const double exact_tau = test.phi / (1 - test.phi);
        EXPECT_NEAR(std::sqrt(square) / exact, 1, 0.06) << test.runs << " runs of " << test.length;
        EXPECT_NEAR(tau, exact_tau, 0.06 + 0.1 * exact_tau) << test.runs << " runs of " << test.length;
    }
}

// Results that were merged before can be merged again, whatever the lengths of
// the runs were: their batches can be longer than those of a single run.
template <typename T>
class MergedRuns : public ::testing::Test {};
using value_types = ::testing::Types<double, std::complex<double>>;
TYPED_TEST_SUITE(MergedRuns, value_types);

TYPED_TEST(MergedRuns, AleaV2MergeAgain)
{
    using T = TypeParam;
    const auto run = [](std::size_t length) {
        alps::alea::autocorr_acc<T> acc(2);
        for (double value : ar1_series(length, phi, length))
            acc << std::vector<T>{T(value), T(-2 * value)};
        return acc;
    };
    double sum = 0;
    std::size_t total = 0;
    alps::alea::autocorr_acc<T> all(2);
    for (std::size_t length : {1007, 3000, 517, 2049, 10007}) {
        alps::alea::autocorr_acc<T> pair = run(length);
        pair << run(length / 3).finalize();
        const alps::alea::autocorr_result<T> merged = pair.finalize();
        sum += std::real(merged.mean()[0]) * merged.count();
        total += length + length / 3;
        ASSERT_NO_THROW(all << merged);
    }
    const alps::alea::autocorr_result<T> result = all.finalize();
    ASSERT_EQ(result.count(), total);
    EXPECT_NEAR(std::real(result.mean()[0]), sum / total, 1e-13);
    EXPECT_NEAR(result.stderror()[0] / ar1_exact_error(phi, total), 1, 0.3);
    EXPECT_NEAR(std::real(result.mean()[1]), -2 * sum / total, 1e-13);
    EXPECT_NEAR(result.stderror()[1], 2 * result.stderror()[0], 1e-10);
}

TEST(ManyRuns, AleaV2RefusesOtherBatches)
{
    alps::alea::autocorr_acc<double> pairs(1), quadruples(1, 1, 4), longer(1, 8);
    for (double value : ar1_series(3, phi, 1000)) {
        pairs << value;
        quadruples << value;
        longer << value;
    }
    EXPECT_THROW(pairs << quadruples.result(), std::invalid_argument);
    EXPECT_THROW(quadruples << pairs.result(), std::invalid_argument);
    EXPECT_THROW(pairs << longer.result(), std::invalid_argument);
    EXPECT_THROW(longer << pairs.result(), std::invalid_argument);
}

// Batches of unknown batch size, as in files of ALPS 3.1: the longest is a full
// one, shorter ones are put together.
TEST(ManyRuns, AleaV2BatchSizeNotRecorded)
{
    alps::alea::batch_data<double> data(1, 6);
    data.count() << 8, 8, 8, 4, 4, 2;
    data.batch() << 8, 16, 24, 16, 16, 10;
    alps::alea::batch_acc<double> acc(1, 16);
    acc << alps::alea::batch_result<double>(data);
    const alps::alea::batch_result<double> result = acc.finalize();
    EXPECT_EQ(result.store().batch_size(), 8);
    EXPECT_EQ(result.count(), 34);
    EXPECT_EQ((result.store().count().array() == 8).count(), 4);
    EXPECT_NEAR(result.mean()[0], 90 / 34., 1e-15);
}

// Batches of unequal length, as after a reduction over ranks some of which ran
// longer: 10 with the samples of 30 ranks, 90 with those of one.
TEST(ManyRuns, AleaV2UnequalBatches)
{
    const int replicas = 400;
    statistics_test::normal xi(99);
    double squared_error = 0, variance_of_mean = 0;
    for (int r = 0; r < replicas; ++r) {
        alps::alea::batch_data<double> data(1, 100);
        for (int i = 0; i < 100; ++i) {
            data.count()(i) = i < 10 ? 30 : 1;
            data.batch()(0, i) = std::sqrt(double(data.count()(i))) * xi();
        }
        const alps::alea::batch_result<double> result(data);
        squared_error += std::pow(result.stderror()[0], 2) / replicas;
        variance_of_mean += std::pow(result.mean()[0], 2) / replicas;
        EXPECT_NEAR(result.cov()(0, 0) / result.observations(), std::pow(result.stderror()[0], 2), 1e-14);
    }
    EXPECT_NEAR(squared_error * 390, 1, 0.03);      // 390 samples of variance 1
    EXPECT_NEAR(variance_of_mean * 390, 1, 0.25);
}

// The variance of a constant may round to a negative number.
TEST(Constants, AleaV2HasNoError)
{
    for (int k = 1; k <= 40; ++k) {
        alps::alea::autocorr_acc<double> autocorr(1);
        alps::alea::var_acc<double> var(1);
        alps::alea::cov_acc<double> cov(1);
        for (int t = 0; t < 1000; ++t) {
            autocorr << k / 7.;
            var << k / 7.;
            cov << k / 7.;
        }
        EXPECT_NEAR(autocorr.finalize().stderror()[0], 0, 1e-7) << k;
        EXPECT_NEAR(var.finalize().stderror()[0], 0, 1e-7) << k;
        EXPECT_NEAR(cov.finalize().stderror()[0], 0, 1e-7) << k;
    }
}
