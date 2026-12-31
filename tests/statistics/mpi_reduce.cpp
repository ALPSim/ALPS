// Copyright (C) 2026 ALPS collaboration. SPDX-License-Identifier: MIT
// Reduction over MPI ranks against a serial merge of the same slices: the
// reduction only changes how the partial sums travel, so the result on the
// root must be the serial one to rounding.
#include "streams.hpp"

#include <alps/alea.hpp>
#include <alps/alea/observables.hpp>
#include <alps/accumulators.hpp>
#include <alps/utilities/mpi.hpp>

#include <gtest/gtest.h>

#include <cmath>
#include <numeric>
#include <random>
#include <vector>

namespace {

const double phi = 0.5;
const std::size_t total = 3 * (std::size_t(1) << 14);

// Rank r of size ranks measures the r-th contiguous slice of one stream.
struct slices {
    slices() : values(statistics_test::ar1_series(4711, phi, total)), size(comm.size()), length(total / size) {
        for (std::size_t t = 0; t < length * size; ++t)
            mean += values[t] / (length * size);
    }
    const double * begin(int rank) const { return values.data() + rank * length; }
    alps::mpi::communicator comm;
    std::vector<double> values;
    std::size_t size, length;
    double mean = 0;
};

template <typename Acc> Acc fill(const slices & s, int rank) {
    Acc acc(1);
    for (std::size_t t = 0; t < s.length; ++t)
        acc << s.begin(rank)[t];
    return acc;
}

void expect_calibrated(double error, const slices & s) {
    // One estimate from at least 128 bins, as in merge.cpp.
    EXPECT_NEAR(1.0, error / statistics_test::ar1_exact_error(phi, s.length * s.size), 0.3);
}

}

TEST(MpiReduce, AleaV2Autocorr)
{
    using namespace alps::alea;
    const slices s;
    autocorr_result<double> reduced = fill<autocorr_acc<double> >(s, s.comm.rank()).result();
    reduced.reduce(mpi_reducer(s.comm, 0));
    if (s.comm.rank() != 0)
        return;

    autocorr_acc<double> serial = fill<autocorr_acc<double> >(s, 0);
    for (std::size_t rank = 1; rank < s.size; ++rank)
        serial << fill<autocorr_acc<double> >(s, rank).result();
    const autocorr_result<double> expected = serial.finalize();

    EXPECT_EQ(reduced.count(), s.length * s.size);
    EXPECT_NEAR(reduced.mean()[0], s.mean, 1e-13);
    // Merging one after the other adds levels as the count grows; the
    // reduction keeps the levels of the longest run.
    ASSERT_LE(reduced.nlevel(), expected.nlevel());
    for (std::size_t level = 0; level + 1 < reduced.nlevel(); ++level)
        EXPECT_NEAR(expected.level(level).stderror()[0], reduced.level(level).stderror()[0],
                    1e-10 * expected.level(level).stderror()[0]) << "level " << level;
    expect_calibrated(reduced.stderror()[0], s);
}

TEST(MpiReduce, AleaV2Batch)
{
    using namespace alps::alea;
    const slices s;
    batch_result<double> reduced = fill<batch_acc<double> >(s, s.comm.rank()).result();
    reduced.reduce(mpi_reducer(s.comm, 0));
    if (s.comm.rank() != 0)
        return;

    batch_acc<double> serial = fill<batch_acc<double> >(s, 0);
    for (std::size_t rank = 1; rank < s.size; ++rank)
        serial << fill<batch_acc<double> >(s, rank).result();
    const batch_result<double> expected = serial.finalize();

    EXPECT_EQ(reduced.count(), s.length * s.size);
    EXPECT_NEAR(reduced.mean()[0], s.mean, 1e-13);
    // The two coarsen at different points and need not have the same batches.
    EXPECT_NEAR(1.0, reduced.stderror()[0] / expected.stderror()[0], 0.2);
    expect_calibrated(reduced.stderror()[0], s);
    // As large as the batches of one run, at any number of ranks
    EXPECT_EQ(reduced.store().num_batches(), 256u);
}

// Ranks that disagree by far more than their own errors, as if each were stuck
// in another state. The error must show it, also with more ranks than batches.
TEST(MpiReduce, AleaV2DisagreeingRanks)
{
    using namespace alps::alea;
    const slices s;
    if (s.size == 1)
        return;
    for (const std::size_t num_batches : {std::size_t(256), std::size_t(2)}) {
        batch_acc<double> acc(1, num_batches);
        for (std::size_t t = 0; t < s.length; ++t)
            acc << 100. * s.comm.rank() + s.begin(s.comm.rank())[t];
        batch_result<double> reduced = acc.finalize();
        reduced.reduce(mpi_reducer(s.comm, 0));
        if (s.comm.rank() != 0)
            continue;
        // The means of the ranks are 100 apart, so n batches scatter by 50 or
        // more and the error is at least 50 / sqrt(n).
        const double n = (reduced.store().count().array() != 0).count();
        ASSERT_GE(n, std::min(s.size, num_batches));
        EXPECT_NEAR(reduced.mean()[0], 50. * (s.size - 1), 1);
        EXPECT_GT(reduced.stderror()[0], 40 / std::sqrt(n));
    }
}

// One rank has only just started when the job stops. Merged into another run,
// the result must keep its batches.
TEST(MpiReduce, AleaV2ShortRankThenMerge)
{
    using namespace alps::alea;
    const slices s;
    if (s.size == 1)
        return;
    const bool last = s.comm.rank() + 1 == int(s.size);
    batch_acc<double> run(1);
    for (std::size_t t = 0; t < (last ? 3 : s.length); ++t)
        run << s.begin(s.comm.rank())[t];
    batch_result<double> reduced = run.finalize();
    reduced.reduce(mpi_reducer(s.comm, 0));
    if (s.comm.rank() != 0)
        return;
    batch_acc<double> pooled = fill<batch_acc<double> >(s, int(s.size) - 1);
    pooled << reduced;
    const batch_result<double> merged = pooled.finalize();
    const double exact = statistics_test::ar1_exact_error(phi, merged.count());
    EXPECT_NEAR(1.0, merged.stderror()[0] / exact, 0.3);
}

// As a merge does, the reduction refuses runs with different batch sizes, and
// every rank learns of it.
TEST(MpiReduce, AleaV2DifferentBatchSizes)
{
    using namespace alps::alea;
    const slices s;
    if (s.size == 1)
        return;
    autocorr_acc<double> run(1, s.comm.rank() == 0 ? 1 : 8);
    for (std::size_t t = 0; t < s.length; ++t)
        run << s.begin(s.comm.rank())[t];
    autocorr_result<double> result = run.finalize();
    EXPECT_THROW(result.reduce(mpi_reducer(s.comm, 0)), std::invalid_argument);
}

// Ranks with runs of different lengths, as after a time limit: rank r holds
// 2^(15 - 2r) samples, so the ranks differ in their number of levels and in
// their batch sizes. No sample may be lost, at any level.
TEST(MpiReduce, AleaV2UnequalRuns)
{
    using namespace alps::alea;
    const slices s;
    const auto length = [](std::size_t rank) { return std::size_t(1) << (15 - 2 * rank); };
    std::size_t total_length = 0;
    double sum = 0;
    for (std::size_t rank = 0; rank < s.size; ++rank) {
        total_length += length(rank);
        sum = std::accumulate(s.begin(rank), s.begin(rank) + length(rank), sum);
    }
    autocorr_acc<double> autocorr(1);
    batch_acc<double> batch(1);
    for (std::size_t t = 0; t < length(s.comm.rank()); ++t) {
        autocorr << s.begin(s.comm.rank())[t];
        batch << s.begin(s.comm.rank())[t];
    }
    autocorr_result<double> autocorr_reduced = autocorr.finalize();
    batch_result<double> batch_reduced = batch.finalize();
    autocorr_reduced.reduce(mpi_reducer(s.comm, 0));
    batch_reduced.reduce(mpi_reducer(s.comm, 0));
    if (s.comm.rank() != 0)
        return;

    EXPECT_NEAR(autocorr_reduced.mean()[0], sum / total_length, 1e-13);
    EXPECT_EQ(autocorr_reduced.count(), total_length);
    for (std::size_t level = 0; level < autocorr_reduced.nlevel(); ++level) {
        // Runs shorter than a batch have none in that level.
        const std::size_t batch = std::size_t(1) << level;
        std::size_t in_batches = 0;
        for (std::size_t rank = 0; rank < s.size; ++rank)
            in_batches += length(rank) / batch * batch;
        EXPECT_EQ(autocorr_reduced.level(level).count(), in_batches) << "level " << level;
    }
    EXPECT_EQ(batch_reduced.count(), total_length);
    EXPECT_NEAR(batch_reduced.mean()[0], sum / total_length, 1e-13);
    // The longest run fills all 256 batches with 128 samples each, and coarsens
    // them to its share. The others follow in batches of the same length.
    const std::size_t batch_size = s.size == 1 ? 128 : s.size == 2 ? 256 : 512;
    if (s.size <= 3) {    // later ranks measure less than that
        EXPECT_EQ(batch_reduced.store().batch_size(), batch_size);
        EXPECT_EQ(batch_reduced.store().count()(total_length / batch_size - 1), batch_size);
    }
}

// After such a reduction the bins differ in length. The error of a ratio and
// the covariance still have to be the scatter of the reduced means.
TEST(MpiReduce, UnequalRunsErrorIsScatter)
{
    using namespace alps::alea;
    alps::mpi::communicator comm;
    const std::size_t replicas = 300, length = 4096 >> (2 * comm.rank());
    std::mt19937_64 engine(17 + comm.rank());
    std::normal_distribution<double> normal;
    double error = 0, covariance = 0, ratios = 0, ratios2 = 0, means2 = 0;
    for (std::size_t replica = 0; replica < replicas; ++replica) {
        observable_set set;
        set << observable("Sign") << observable("x").signed_by("Sign");
        for (std::size_t t = 0; t < length; ++t) {
            const double sign = normal(engine) > -0.8 ? 1 : -1;
            set["Sign"] << sign;
            set["x"] << sign * normal(engine);
        }
        result_set reduced = set.results();
        reduced.reduce(mpi_reducer(comm, 0));
        if (comm.rank() != 0)
            continue;
        const double ratio = reduced["x"].mean(), mean = reduced["Sign"].mean() - (1 - 2 * 0.2118553985833967);
        error += reduced["x"].error() / replicas;
        covariance += reduced["Sign"].covariance()[0][0] / replicas;
        ratios += ratio / replicas;
        ratios2 += ratio * ratio / replicas;
        means2 += mean * mean / replicas;
    }
    if (comm.rank() != 0)
        return;
    // 300 replicas know a standard deviation to 4%.
    EXPECT_NEAR(error / std::sqrt(ratios2 - ratios * ratios), 1, 0.15);
    EXPECT_NEAR(std::sqrt(covariance / means2), 1, 0.15);
}

// The observable layer: a set reduced over the ranks is the set of the runs
// merged one after the other. Rank 0 has not measured "late" at all.
TEST(MpiReduce, ObservableSet)
{
    using namespace alps::alea;
    const slices s;
    if (s.size == 1)
        return;
    const auto fill_set = [&s](int rank) {
        observable_set set;
        set << observable("x") << observable("plain").without_bins() << observable("late") << histogram("h", 0, 1);
        for (std::size_t t = 0; t < s.length; ++t) {
            const double value = s.begin(rank)[t];
            set["x"] << value;
            set["plain"] << value;
            set["h"] << (value > 0 ? 1 : 0);
            if (rank != 0)
                set["late"] << std::vector<double>({value, -value});
        }
        return set;
    };
    result_set reduced = fill_set(s.comm.rank()).results();
    reduced.reduce(mpi_reducer(s.comm, 0));
    if (s.comm.rank() != 0) {
        EXPECT_TRUE(reduced.names().empty());
        return;
    }

    observable_set serial = fill_set(0);
    for (std::size_t rank = 1; rank < s.size; ++rank)
        serial.merge(fill_set(rank).results());
    const result_set expected = serial.results();

    EXPECT_EQ(reduced["x"].count(), s.length * s.size);
    EXPECT_NEAR(reduced["x"].mean(), s.mean, 1e-13);
    EXPECT_NEAR(reduced["x"].error(), expected["x"].error(), 1e-10 * expected["x"].error());
    expect_calibrated(reduced["x"].error(), s);
    EXPECT_NEAR(reduced["plain"].error(), expected["plain"].error(), 1e-10 * expected["plain"].error());
    EXPECT_EQ(reduced["h"].histogram(), expected["h"].histogram());
    EXPECT_EQ(reduced["late"].count(), s.length * (s.size - 1));
    EXPECT_NEAR(reduced["late"].mean_vector()[1], expected["late"].mean_vector()[1], 1e-13);
    // The bins of the reduced set line up for a function of results. The two
    // sets coarsen at different points and need not have the same bins.
    const observable_result square = reduced["x"] * reduced["x"], expected_square = expected["x"] * expected["x"];
    EXPECT_NEAR(square.error(), expected_square.error(), 0.2 * expected_square.error());
}

// A function of results and a signed observable take their errors from the bins
// and must show ranks that disagree, too.
TEST(MpiReduce, DisagreeingRanksShowInFunctions)
{
    using namespace alps::alea;
    const slices s;
    if (s.size == 1)
        return;
    observable_set set;
    set << observable("Sign") << observable("x") << observable("signed").signed_by("Sign");
    for (std::size_t t = 0; t < s.length; ++t) {
        const double value = 100. * s.comm.rank() + s.begin(s.comm.rank())[t];
        set["Sign"] << 1.;
        set["x"] << value;
        set["signed"] << value;
    }
    result_set reduced = set.results();
    reduced.reduce(mpi_reducer(s.comm, 0));
    if (s.comm.rank() != 0)
        return;
    // At most 128 bins that scatter by 50 or more
    EXPECT_GT(reduced["signed"].error(), 50 / std::sqrt(128.));
    EXPECT_GT((reduced["x"] + reduced["x"]).error(), 100 / std::sqrt(128.));
    EXPECT_EQ(reduced["signed"].converged(), NOT_CONVERGED);
}

TEST(MpiReduce, Accumulators)
{
    namespace acc = alps::accumulators;
    const slices s;
    const auto fill_set = [&s](int rank) {
        acc::accumulator_set set;
        set << acc::LogBinningAccumulator<double>("x");
        for (std::size_t t = 0; t < s.length; ++t)
            set["x"] << s.begin(rank)[t];
        return set;
    };
    acc::accumulator_set reduced = fill_set(s.comm.rank());
    reduced["x"].collective_merge(s.comm, 0);
    if (s.comm.rank() != 0)
        return;

    acc::accumulator_set serial = fill_set(0);
    for (std::size_t rank = 1; rank < s.size; ++rank)
        serial.merge(fill_set(rank));
    const acc::result_set expected(serial), results(reduced);

    EXPECT_EQ(results["x"].count(), s.length * s.size);
    EXPECT_NEAR(results["x"].mean<double>(), s.mean, 1e-13);
    EXPECT_NEAR(expected["x"].error<double>(), results["x"].error<double>(), 1e-10 * expected["x"].error<double>());
    expect_calibrated(results["x"].error<double>(), s);
}

// A set's results are reduced in place unless something else holds them; then
// they are copied and stay as they were. Both ways give the same numbers.
TEST(MpiReduce, SharedResultsAreCopied)
{
    using namespace alps::alea;
    const slices s;
    observable_set set;
    set << observable("x") << observable("plain").without_bins();
    for (std::size_t t = 0; t < s.length; ++t) {
        set["x"] << s.begin(s.comm.rank())[t];
        set["plain"] << std::vector<double>({s.begin(s.comm.rank())[t], 1.0});
    }
    const result_set before = set.results();
    result_set shared = before;
    shared.reduce(mpi_reducer(s.comm, 0));
    result_set alone = set.results();
    alone.reduce(mpi_reducer(s.comm, 0));

    const result_set fresh = set.results();
    for (const char *name : {"x", "plain"}) {
        EXPECT_EQ(before[name].count(), s.length);
        EXPECT_EQ(before[name].mean_vector(), fresh[name].mean_vector());
        EXPECT_EQ(before[name].error_vector(), fresh[name].error_vector());
    }
    if (s.comm.rank() != 0)
        return;
    for (const char *name : {"x", "plain"}) {
        EXPECT_EQ(alone[name].count(), s.length * s.size);
        EXPECT_EQ(alone[name].mean_vector(), shared[name].mean_vector());
        EXPECT_EQ(alone[name].error_vector(), shared[name].error_vector());
    }
}

// The reducer sends a large observable in pieces of 4 MiB; every piece lands
// in its place.
TEST(MpiReduce, LargeObservableInPieces)
{
    using namespace alps::alea;
    alps::mpi::communicator comm;
    const std::size_t n = (std::size_t(1) << 19) + 5;   // just over one piece of doubles
    observable_set set;
    set << observable("big").without_bins();
    std::vector<double> x(n);
    for (int sample = 0; sample < 2; ++sample) {
        for (std::size_t i = 0; i < n; ++i)
            x[i] = comm.rank() + 1e-6 * i + sample;
        set["big"] << x;
    }
    result_set results = set.results();
    results.reduce(mpi_reducer(comm, 0));
    if (comm.rank() != 0)
        return;
    const std::vector<double> mean = results["big"].mean_vector();
    ASSERT_EQ(mean.size(), n);
    for (std::size_t i : {std::size_t(0), (std::size_t(1) << 19) - 1, std::size_t(1) << 19, n - 1})
        EXPECT_NEAR(mean[i], 0.5 * (comm.size() - 1) + 1e-6 * i + 0.5, 1e-12) << i;
}

// Ranks that do not agree all learn it, instead of waiting for each other or
// adding up different things.
TEST(MpiReduce, DisagreementThrowsOnEveryRank)
{
    using namespace alps::alea;
    alps::mpi::communicator comm;
    if (comm.size() == 1)
        return;
    const bool last = comm.rank() == comm.size() - 1;
    observable_set names, sizes, ranges, functions;
    names << observable(last ? "a" : "b");
    names[last ? "a" : "b"] << 1.;
    sizes << observable("x");
    sizes["x"] << std::vector<double>(last ? 2 : 3, 1.);
    ranges << histogram("h", 0, last ? 3 : 4);
    functions << observable("x");
    for (int i = 0; i != 256; ++i)
        functions["x"] << double(i % 4);
    result_set derived = functions.results();
    derived.insert("f", derived["x"] * derived["x"]);
    for (result_set results : {names.results(), sizes.results(), ranges.results(), derived})
        EXPECT_THROW(results.reduce(mpi_reducer(comm, 0)), std::invalid_argument);
}
