// Copyright (C) 2026 ALPS collaboration. SPDX-License-Identifier: MIT
// The observable layer in files and messages: results written and read back,
// checkpoints, and results sent to another process.
#include "streams.hpp"

#include <alps/alea/observables.hpp>
#include <alps/alea/observables_io.hpp>
#include <alps/hdf5.hpp>
#include <alps/testing/temporary_directory.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace {

using namespace alps::alea;

observable_set declare() {
    observable_set set;
    set << observable("x") << observable("plain").without_bins() << observable("v").labels({"a", "b"})
        << observable("Sign") << observable("O").signed_by("Sign") << histogram("h", 0, 9) << observable("unused");
    return set;
}

// Samples first to last - 1 of one fixed stream.
void measure(observable_set & set, std::size_t first, std::size_t last) {
    statistics_test::ar1 correlated(77, 0.7);
    statistics_test::normal xi(78);
    for (std::size_t t = 0; t < last; ++t) {
        const double x = correlated();
        const double sign = xi.uniform() < 0.8 ? 1. : -1.;
        const double o = sign * (1 + 0.3 * sign + xi());
        const int bin = static_cast<int>(10 * xi.uniform());
        if (t < first)
            continue;
        set["x"] << x;
        set["plain"] << x;
        set["v"] << std::vector<double>({x, 2 * x + o});
        set["Sign"] << sign;
        set["O"] << o;
        set["h"] << bin;
    }
}

void expect_same(const std::vector<double> & a, const std::vector<double> & b) {
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (a[i] != a[i])
            EXPECT_NE(b[i], b[i]);
        else
            EXPECT_EQ(a[i], b[i]);
    }
}

// Two sets of results that must agree in every number, bit for bit.
void expect_same(const result_set & a, const result_set & b) {
    ASSERT_EQ(a.names(), b.names());
    for (const std::string & name : a.names()) {
        SCOPED_TRACE(name);
        ASSERT_EQ(a[name].count(), b[name].count());
        ASSERT_EQ(a[name].size(), b[name].size());
        if (name == "h") {
            EXPECT_EQ(a[name].histogram(), b[name].histogram());
            continue;
        }
        if (a[name].count() == 0)
            continue;
        expect_same(a[name].mean_vector(), b[name].mean_vector());
        expect_same(a[name].error_vector(), b[name].error_vector());
        expect_same(a[name].tau_vector(), b[name].tau_vector());
        expect_same(a[name].variance_vector(), b[name].variance_vector());
        EXPECT_EQ(a[name].converged_vector(), b[name].converged_vector());
        EXPECT_EQ(a[name].labels(), b[name].labels());
        ASSERT_EQ(a[name].has_bins(), b[name].has_bins());
        expect_same(a[name].binning_errors(), b[name].binning_errors());
    }
}

}

// 2^13 samples fill 128 bins of 64 exactly, so the file holds every sample
// and a function of the results read back is the function of the originals.
TEST(ObservableFiles, ResultsReadBackAsWritten)
{
    alps::testing::TemporaryDirectory temporary;
    const std::string filename = (temporary.path() / "results.h5").string();
    observable_set set = declare();
    measure(set, 0, std::size_t(1) << 13);
    const result_set written = set.results();
    {
        alps::hdf5::archive archive(filename, "w");
        save_results(archive, "/simulation/results", written);
    }
    alps::hdf5::archive archive(filename, "r");
    const result_set read = load_results(archive, "/simulation/results");
    expect_same(written, read);
    EXPECT_EQ(read["O"].sign(), "Sign");
    EXPECT_EQ(read["x"].bin_size(), 64u);
    ASSERT_EQ(read["x"].bin_means().size(), 128u);
    EXPECT_NEAR(read["x"].bin_means()[5][0], written["x"].bin_means()[5][0], 1e-15);

    const observable_result ratio = written["x"] / written["O"], ratio_read = read["x"] / read["O"];
    EXPECT_NEAR(ratio.mean(), ratio_read.mean(), 1e-12);
    EXPECT_NEAR(ratio.error(), ratio_read.error(), 1e-12);
    EXPECT_THROW(read["x"] * read["plain"], std::invalid_argument);

    // The layout of SCHEMA.md: what a 3.1 reader looks for is where it was,
    // and the internals of the old accumulators are gone.
    for (const char * path : {"count", "mean/value", "mean/error", "mean/error_convergence", "variance/value",
                              "tau/value", "timeseries/data", "binning/binsize", "binning/error"})
        EXPECT_TRUE(archive.is_data(std::string("/simulation/results/x/") + path)) << path;
    for (const char * path : {"sum", "sum2", "timeseries/logbinning", "timeseries/data2", "timeseries/partialbin"})
        EXPECT_FALSE(archive.is_data(std::string("/simulation/results/x/") + path)) << path;
    EXPECT_TRUE(archive.is_scalar("/simulation/results/x/mean/value"));
    EXPECT_FALSE(archive.is_scalar("/simulation/results/v/mean/value"));
    EXPECT_TRUE(archive.is_attribute("/simulation/results/x/timeseries/data/@binsize"));
    EXPECT_FALSE(archive.is_data("/simulation/results/x/timeseries/count"));
    // Without it ALPS 3.1 takes the bins for sums.
    EXPECT_TRUE(archive.is_attribute("/simulation/results/x/@cannotrebin"));
    EXPECT_TRUE(archive.is_data("/simulation/results/Sign * O/timeseries/data"));
    EXPECT_TRUE(archive.is_attribute("/simulation/results/O/@sign"));
    EXPECT_TRUE(archive.is_data("/simulation/results/h/histogram"));

    // Stored results are not accumulated data: no merging, no continuing.
    EXPECT_THROW(set.merge(read), std::invalid_argument);
    observable_set other;
    EXPECT_THROW(load_checkpoint(archive, "/simulation/results", other), std::runtime_error);
}

// Saved after 5000 of 8000 samples and continued from the file, a run ends
// bit for bit where the uninterrupted run ends.
TEST(ObservableFiles, CheckpointContinuesExactly)
{
    alps::testing::TemporaryDirectory temporary;
    const std::string filename = (temporary.path() / "checkpoint.h5").string();
    observable_set whole = declare(), first = declare();
    measure(whole, 0, 8000);
    {
        // The second checkpoint replaces the first, which has fewer levels.
        alps::hdf5::archive archive(filename, "w");
        measure(first, 0, 300);
        save_checkpoint(archive, "/checkpoint/measurements", first);
        measure(first, 300, 5000);
        save_checkpoint(archive, "/checkpoint/measurements", first);
    }
    observable_set resumed;
    resumed << observable("x") << observable("extra");
    {
        alps::hdf5::archive archive(filename, "r");
        load_checkpoint(archive, "/checkpoint/measurements", resumed);
    }
    EXPECT_TRUE(resumed.has("extra"));
    EXPECT_EQ(resumed["x"].count(), 5000u);
    measure(resumed, 5000, 8000);
    whole << observable("extra");
    expect_same(whole.results(), resumed.results());
    const observable_result a = whole.results()["x"] * whole.results()["O"],
                            b = resumed.results()["x"] * resumed.results()["O"];
    EXPECT_EQ(a.mean(), b.mean());
    EXPECT_EQ(a.error(), b.error());
}

// Results sent as bytes arrive as they were and can be merged on arrival.
TEST(ObservableFiles, PackedResultsMergeLikeTheOriginals)
{
    observable_set first = declare(), second = declare();
    measure(first, 0, 3000);
    measure(second, 3000, 8000);
    const result_set sent = second.results();
    const result_set received = unpack(pack(sent));
    expect_same(sent, received);

    observable_set direct = first, by_message = first;
    direct.merge(sent);
    by_message.merge(received);
    expect_same(direct.results(), by_message.results());
    EXPECT_EQ(direct.results()["x"].count(), 8000u);
    EXPECT_THROW(unpack("not packed results"), std::runtime_error);
}

// Bins of earlier versions: a result of pyalps or ALPSCore (marked
// "@cannotrebin") holds bin means, an observable as measured bin sums, and so
// does one an evaluator wrote, which has no "@binsize".
TEST(ObservableFiles, EarlierBinsAreMeansOrSums)
{
    alps::testing::TemporaryDirectory temporary;
    const std::string name = (temporary.path() / "earlier.h5").string();
    {
        alps::hdf5::archive archive(name, "w");
        for (const char * group : {"/r/pyalps", "/r/measured", "/r/evaluator"}) {
            const std::string path = group;
            const bool means = path == "/r/pyalps";
            archive[path + "/count"] << std::uint64_t(64);
            archive[path + "/mean/value"] << 2.5;
            archive[path + "/mean/error"] << 0.5;
            archive[path + "/timeseries/data"] << (means ? std::vector<double>({1., 2., 3., 4.})
                                                         : std::vector<double>({16., 32., 48., 64.}));
            if (path != "/r/evaluator")
                archive[path + "/timeseries/data/@binsize"] << std::uint64_t(16);
            if (means)
                archive[path + "/@cannotrebin"] << false;
        }
    }
    alps::hdf5::archive archive(name, "r");
    const result_set results = load_results(archive, "/r");
    for (const char * group : {"pyalps", "measured", "evaluator"}) {
        SCOPED_TRACE(group);
        const observable_result r = results[group];
        ASSERT_TRUE(r.has_bins());
        EXPECT_EQ(r.bin_size(), 16u);
        const std::vector<std::vector<double> > bins = r.bin_means();
        ASSERT_EQ(bins.size(), 4u);
        for (std::size_t i = 0; i < 4; ++i)
            EXPECT_EQ(bins[i][0], i + 1.);
    }
}

// A function of results of ALPS 2 to 3.1 has the function of each bin where
// others have their bins. Only its jackknife can enter another function.
TEST(ObservableFiles, EarlierFunctionsUseTheirJackknife)
{
    alps::testing::TemporaryDirectory temporary;
    const std::string name = (temporary.path() / "derived.h5").string();
    // y = x * x from eight bins of x
    const std::vector<double> x = {1.1, 0.9, 1.3, 0.8, 1.0, 1.2, 0.7, 1.4};
    const double k = x.size(), sum = std::accumulate(x.begin(), x.end(), 0.);
    std::vector<double> jackknife(1, sum / k * sum / k), of_bins;
    for (double value : x) {
        jackknife.push_back(std::pow((sum - value) / (k - 1), 2));
        of_bins.push_back(16 * value * value);
    }
    {
        alps::hdf5::archive archive(name, "w");
        for (const char * group : {"/r/evaluator", "/r/pyalps", "/r/without"}) {
            const std::string path = group;
            archive[path + "/count"] << std::uint64_t(128);
            archive[path + "/mean/value"] << 1.1;
            archive[path + "/mean/error"] << 0.17;
            archive[path + "/timeseries/data"] << of_bins;
            archive[path + (path == "/r/pyalps" ? "/@cannotrebin" : "/@nonlinearoperations")] << true;
            if (path != "/r/without")
                archive[path + "/jacknife/data"] << jackknife;
        }
    }
    alps::hdf5::archive archive(name, "r");
    const result_set results = load_results(archive, "/r");
    EXPECT_FALSE(results["without"].has_bins());

    observable_set measured;
    measured << observable("x");
    for (double value : x)
        measured["x"] << value;
    const observable_result direct = apply([](double x) { return 3 / (x * x); }, measured.results()["x"]);
    for (const char * group : {"evaluator", "pyalps"}) {
        const observable_result chained = 3. / results[group];
        // To first order in the scatter of the bins
        EXPECT_NEAR(chained.mean() / direct.mean(), 1, 0.01) << group;
        EXPECT_NEAR(chained.error() / direct.error(), 1, 0.05) << group;
        const observable_result same = apply([](double y) { return y; }, results[group]);
        EXPECT_NEAR(same.error(), (measured.results()["x"] * measured.results()["x"]).error(), 1e-12);
    }
}

// A function of results can enter further functions after it was read, with the
// same bins as the measured ones. It has no bins of its own to look at.
TEST(ObservableFiles, FunctionsKeepTheirJackknife)
{
    alps::testing::TemporaryDirectory temporary;
    observable_set set = declare();
    measure(set, 0, 8192);
    result_set written = set.results();
    const observable_result ratio = (written["v"] + 3.) / (written["x"] + 5.);
    written.insert("ratio", ratio);
    written.insert("scaled", 2. * ratio);
    alps::hdf5::archive archive((temporary.path() / "function.h5").string(), "w");
    save_results(archive, "/r", written);
    save_results(archive, "/again", load_results(archive, "/r"));
    save_result(archive, "/alone", written["O"]);
    for (const char *group : {"/r", "/again"}) {
        const result_set read = load_results(archive, group);
        EXPECT_EQ(read["ratio"].error_vector(), ratio.error_vector());
        EXPECT_THROW(read["ratio"].bin_means(), std::logic_error);
        for (std::size_t i = 0; i != 2; ++i) {
            const observable_result expected = ratio * (written["x"] + 5.),
                                    product = read["ratio"] * (read["x"] + 5.);
            EXPECT_NEAR(product.mean_vector()[i], expected.mean_vector()[i], 1e-4) << group;
            EXPECT_NEAR(product.error_vector()[i] / expected.error_vector()[i], 1, 1e-3) << group;
            EXPECT_NEAR((read["scaled"] - 2. * read["ratio"]).error_vector()[i], 0, 1e-14) << group;
        }
    }
    const observable_result alone = load_result(archive, "/alone");
    EXPECT_NEAR((alone * alone).error() / (written["O"] * written["O"]).error(), 1, 1e-2);
}

// Runs of different lengths leave bins of different lengths. The file says how
// long each is.
TEST(ObservableFiles, UnequalBins)
{
    alps::testing::TemporaryDirectory temporary;
    const std::string name = (temporary.path() / "unequal.h5").string();
    observable_set set, other;
    set << observable("x");
    other << observable("x");
    statistics_test::normal xi(5);
    for (int t = 0; t != 4100; ++t)
        set["x"] << 1 + xi();
    for (int t = 0; t != 3070; ++t)
        other["x"] << 1 + xi();
    set.merge(other.results());
    const observable_result written = set.results()["x"];
    {
        alps::hdf5::archive archive(name, "w");
        save_results(archive, "/r", set.results());
    }
    alps::hdf5::archive archive(name, "r");
    ASSERT_TRUE(archive.is_data("/r/x/timeseries/count"));
    const observable_result read = load_results(archive, "/r")["x"];
    EXPECT_NEAR((read * read).mean(), (written * written).mean(), 1e-12);
    EXPECT_NEAR((read * read).error(), (written * written).error(), 1e-12);
}

// What cannot be read says so when it is used, and does not keep the rest of
// the file from being read.
TEST(ObservableFiles, UnreadableGroupsAreReportedOnUse)
{
    alps::testing::TemporaryDirectory temporary;
    const std::string name = (temporary.path() / "mixed.h5").string();
    observable_set set;
    set << observable("x") << histogram("h", 0, 3);
    set["x"] << 2.;
    set["h"] << 1;
    {
        alps::hdf5::archive archive(name, "w");
        save_results(archive, "/r", set.results());
        archive["/r/h/@stepsize"] << 2;
        archive["/r/no count/mean/value"] << 1.;
    }
    alps::hdf5::archive archive(name, "a");
    const result_set results = load_results(archive, "/r");
    EXPECT_EQ(results["x"].mean(), 2.);
    EXPECT_THROW(results["h"].mean(), std::runtime_error);
    EXPECT_THROW(results["no count"].mean(), std::runtime_error);
    EXPECT_THROW(save_results(archive, "/s", results), std::runtime_error);
}

// A signed result read on its own finds its samples and its sign beside it.
// One that has lost them is not written as if the ratio were the samples.
TEST(ObservableFiles, SignedResultOnItsOwn)
{
    alps::testing::TemporaryDirectory temporary;
    observable_set set = declare();
    measure(set, 0, 8192);
    const result_set written = set.results();
    alps::hdf5::archive archive((temporary.path() / "signed.h5").string(), "w");
    save_results(archive, "/r", written);
    const observable_result alone = load_result(archive, "/r/O");
    EXPECT_NEAR((alone * alone).error(), (written["O"] * written["O"]).error(), 1e-12);

    archive.delete_group("/r/Sign * O");
    result_set lost;
    lost.insert("O", load_result(archive, "/r/O"));
    EXPECT_FALSE(lost["O"].has_bins());
    save_results(archive, "/s", lost);
    EXPECT_FALSE(archive.is_group("/s/Sign * O"));
    EXPECT_EQ(load_results(archive, "/s")["O"].error(), written["O"].error());

    // An unsigned O replaces the signed one with its samples.
    observable_set plain;
    plain << observable("O");
    plain["O"] << 1.;
    save_results(archive, "/t", written);
    save_results(archive, "/t", plain.results());
    EXPECT_FALSE(archive.is_group("/t/Sign * O"));
}

// A file that already holds results or a checkpoint has only the new ones
// afterwards, and a handle taken before a checkpoint is loaded stays valid.
TEST(ObservableFiles, WritingAgainLeavesNothingBehind)
{
    alps::testing::TemporaryDirectory temporary;
    const std::string name = (temporary.path() / "again.h5").string();
    observable_set first, second;
    first << observable("x") << observable("gone");
    second << observable("x").without_bins();
    for (int i = 0; i != 512; ++i) {
        first["x"] << std::vector<double>({double(i), 1.});
        first["gone"] << 1.;
        second["x"] << double(i % 2);
    }
    {
        alps::hdf5::archive archive(name, "w");
        for (const observable_set *set : {&first, &second}) {
            save_results(archive, "/r", set->results());
            save_checkpoint(archive, "/c", *set);
        }
    }
    alps::hdf5::archive archive(name, "r");
    const observable_result x = load_results(archive, "/r")["x"];
    EXPECT_EQ(x.mean(), 0.5);
    EXPECT_FALSE(x.has_bins());

    observable_set continued;
    continued << observable("x").without_bins();
    alps::alea::accumulator handle = continued["x"];
    load_checkpoint(archive, "/c", continued);
    EXPECT_EQ(continued.names(), std::vector<std::string>({"x"}));
    handle << 1.;
    EXPECT_EQ(continued["x"].count(), 513u);
}

// Functions of results have no samples to send or merge.
// The runs of a signed observable and its sign differ: no ratio can be formed.
// The message says so. A program learns of it only at the end of its run, so
// all else is saved, with the samples of that observable.
TEST(ObservableFiles, BinsThatDoNotLineUp)
{
    observable_set set, other;
    set << observable("A") << observable("Sign") << observable("O").signed_by("Sign");
    other << observable("Sign");
    for (int i = 0; i != 100; ++i) {
        set["A"] << 1.;
        set["Sign"] << 1.;
        set["O"] << double(i);
        other["Sign"] << 1.;
    }
    set.merge(other.results());
    std::ostringstream out;
    out << set.results();
    EXPECT_NE(out.str().find("O: The bins needed for 'O' do not line up"), std::string::npos) << out.str();
    EXPECT_NE(out.str().find("Sign: 1 +/- 0"), std::string::npos) << out.str();
    alps::testing::TemporaryDirectory temporary;
    alps::hdf5::archive archive((temporary.path() / "r.h5").string(), "w");
    EXPECT_THROW(save_results(archive, "/r", set.results()), std::runtime_error);
    EXPECT_FALSE(archive.is_group("/r/O"));
    const result_set saved = load_results(archive, "/r");
    EXPECT_EQ(saved["A"].count(), 100u);
    EXPECT_EQ(saved["Sign"].count(), 200u);
    EXPECT_EQ(saved["Sign * O"].mean(), 49.5);
}

TEST(ObservableFiles, FunctionsOfResultsAreNotSentOrMerged)
{
    observable_set set;
    set << observable("a@b/c");
    for (int i = 0; i != 512; ++i)
        set["a@b/c"] << double(i % 4);
    result_set results = set.results();
    results.insert("twice", results["a@b/c"] * results["a@b/c"]);
    EXPECT_THROW(pack(results), std::invalid_argument);
    observable_set merged;
    merged << observable("a@b/c");
    EXPECT_THROW(merged.merge(results), std::invalid_argument);
    EXPECT_EQ(merged["a@b/c"].count(), 0u);     // not half merged
    results.erase("twice");
    results.insert("other name", results["a@b/c"]);
    observable_set renamed;
    renamed.merge(results.select({"other name"}));
    EXPECT_EQ(renamed.results()["other name"].mean(), 1.5);

    alps::testing::TemporaryDirectory temporary;
    alps::hdf5::archive archive((temporary.path() / "names.h5").string(), "w");
    save_results(archive, "/r", results);
    EXPECT_EQ(load_results(archive, "/r")["a@b/c"].mean(), 1.5);
}
