// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// Estimators of dirloop_sse and worm agree with other estimators of the same
// run. The target defines DIRLOOP_SSE_EXECUTABLE, WORM_EXECUTABLE and
// PARAMETER2XML_EXECUTABLE. Checks 1-3 compare averages from one run; check
// 4 uses exact diagonalization:
//
// 1. Hard-core bosons on a periodic chain of 8 sites whose site types
//    alternate, with mu0 = 1 on type 0 and mu1 = -1 on type 1. The chain is
//    bipartite with the sublattices equal to the site types. Both estimators
//    below are linear in "Local Density" n_i of the same configurations, so
//    their averages agree with it to the digits of the output file:
//    - "Site Type Density"[t], the mean of n_i over the sites of type t. It
//      was divided by the number of all sites (half the value here).
//    - "Checkerboard Charge Order", sum_i p_i n_i / N with p_i = +1 or -1 on
//      the two sublattices. It was divided by N^2.
// 2. The antiferromagnetic spin-1/2 ring of 3 sites, which has a sign problem
//    (<Sign> about 0.7 at T = 0.5). "Spin Correlations"
//    (MEASURE[Correlations]) must agree with the custom correlation Sz:Sz of
//    the same run. It was not weighted with the sign, so it came out divided
//    by <Sign>.
// 3. worm only, hard-core bosons:
//    - USE_1D_STIFFNESS on a ring of 6 sites: the winding number histogram
//      has weight at -1 and +1. The winding number was truncated with (int),
//      so a computed 0.999... counted as 0 and the histogram was (0, 1, 0).
//    - CHAIN_KAPPA on an open 3x2 lattice: "Chain density^2" is at least the
//      square of "Chain density". It squared a vector of zeros and was 0. The
//      finished run can be loaded again (worm parm.out.xml).
//    - CHAIN_KAPPA on the triangular lattice, filled completely: 4 chains,
//      the rows of unit cells, each of density 1. The chains were the rows of
//      equal integer part of y, which merged two rows into one and gave 3
//      chains with densities 1.6, 0.8 and 0.8.
//    - CHAIN_KAPPA on a chain, which has no rows, stops with an error. It read
//      past the end of an empty vector.
// 4. MEASURE[CBS Order] for spins 1/2 on a square plaquette with one
//    diagonal, all couplings antiferromagnetic, which has a sign problem.
//    With c = |sum_i (-1)^(x_i+y_i) Sz_i|^2 / N, "CBS Order", "^2" and "^4"
//    must agree with <c>, <c^2> and <c^4> from exact diagonalization. The
//    powers were taken of c times the sign, which lost the sign.

#include <array>
#include <cmath>
#include <filesystem>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "gtest/gtest.h"

#include "alps/testing/program.hpp"
#include "alps/testing/temporary_directory.hpp"

namespace {
namespace fs = std::filesystem;
using alps::testing::ProgramResult;
using Parameters = std::vector<std::pair<std::string, std::string>>;

const char* const lattices = R"(<LATTICES>
<LATTICE name="chain lattice" dimension="1"><BASIS><VECTOR>1</VECTOR></BASIS></LATTICE>
<UNITCELL name="alternating" dimension="1">
  <VERTEX type="0"/><VERTEX type="1"/>
  <EDGE type="0"><SOURCE vertex="1" offset="0"/><TARGET vertex="2" offset="0"/></EDGE>
  <EDGE type="0"><SOURCE vertex="2" offset="0"/><TARGET vertex="1" offset="1"/></EDGE>
</UNITCELL>
<LATTICE name="square lattice" dimension="2"><BASIS><VECTOR>1 0</VECTOR><VECTOR>0 1</VECTOR></BASIS></LATTICE>
<UNITCELL name="diagonal" dimension="2">
  <VERTEX/>
  <EDGE><SOURCE vertex="1" offset="0 0"/><TARGET vertex="1" offset="1 0"/></EDGE>
  <EDGE><SOURCE vertex="1" offset="0 0"/><TARGET vertex="1" offset="0 1"/></EDGE>
  <EDGE><SOURCE vertex="1" offset="0 0"/><TARGET vertex="1" offset="1 1"/></EDGE>
</UNITCELL>
<LATTICEGRAPH name="plaquette with diagonal">
  <FINITELATTICE><LATTICE ref="square lattice"/><EXTENT dimension="1" size="2"/><EXTENT dimension="2" size="2"/>
  <BOUNDARY type="open"/></FINITELATTICE>
  <UNITCELL ref="diagonal"/>
</LATTICEGRAPH>
<LATTICEGRAPH name="alternating chain lattice">
  <FINITELATTICE><LATTICE ref="chain lattice"/><EXTENT dimension="1" size="L"/>
  <BOUNDARY type="periodic"/></FINITELATTICE>
  <UNITCELL ref="alternating"/>
</LATTICEGRAPH>
</LATTICES>
)";

// The means and errors of an average: one entry for a scalar, one per index
// for a vector.
struct Average {
    std::vector<double> means, errors;
};
using Averages = std::map<std::string, Average>;

// The text between begin and the following end, from from on; from is moved
// past end, or set to npos if there is none.
std::string next_between(const std::string& text, const std::string& begin, const std::string& end,
                         std::size_t& from) {
    const std::size_t start = text.find(begin, from);
    const std::size_t stop = start == std::string::npos ? start : text.find(end, start + begin.size());
    if (stop == std::string::npos) {
        from = std::string::npos;
        return "";
    }
    from = stop + end.size();
    return text.substr(start + begin.size(), stop - start - begin.size());
}

// The value of the element tag in text (its attributes skipped), or NaN.
double element(const std::string& text, const std::string& tag) {
    std::size_t at = 0;
    const std::string body = next_between(text, "<" + tag, "</" + tag + ">", at);
    return at == std::string::npos ? NAN : std::stod(body.substr(body.find('>') + 1));
}

// The scalar and vector averages of the task (not those of its runs, under
// MCRUN) in a task's XML output file.
Averages read_averages(const fs::path& file) {
    std::string xml = alps::testing::read_file(file);
    for (std::size_t run; (run = xml.find("<MCRUN")) != std::string::npos;) {
        const std::size_t stop = xml.find("</MCRUN>", run);
        xml.erase(run, stop == std::string::npos ? std::string::npos : stop + 8 - run);
    }
    std::size_t at = 0;
    std::string task = next_between(xml, "<AVERAGES>", "</AVERAGES>", at);
    Averages averages;
    for (std::size_t from = 0;;) {
        const std::string vector = next_between(task, "<VECTOR_AVERAGE name=\"", "</VECTOR_AVERAGE>", from);
        if (from == std::string::npos)
            break;
        Average& average = averages[vector.substr(0, vector.find('"'))];
        for (std::size_t in = 0;;) {
            const std::string scalar = next_between(vector, "<SCALAR_AVERAGE", "</SCALAR_AVERAGE>", in);
            if (in == std::string::npos)
                break;
            average.means.push_back(element(scalar, "MEAN"));
            average.errors.push_back(element(scalar, "ERROR"));
        }
    }
    // The scalar averages, outside the vector averages.
    for (std::size_t v; (v = task.find("<VECTOR_AVERAGE")) != std::string::npos;)
        task.erase(v, task.find("</VECTOR_AVERAGE>", v) + 17 - v);
    for (std::size_t from = 0;;) {
        const std::string scalar = next_between(task, "<SCALAR_AVERAGE name=\"", "</SCALAR_AVERAGE>", from);
        if (from == std::string::npos)
            break;
        averages[scalar.substr(0, scalar.find('"'))] = {{element(scalar, "MEAN")}, {element(scalar, "ERROR")}};
    }
    return averages;
}

struct TaskRun {
    ProgramResult result;  // of the application
    Averages averages;     // empty if it failed
};

// Runs the application on the parameters, with THERMALIZATION=1000 and
// SWEEPS=20000 unless they say otherwise; with reload, then loads the
// finished run again.
TaskRun run(const std::string& program, Parameters parameters, bool reload = false) {
    alps::testing::TemporaryDirectory work;
    // not lattices.xml, which would hide the default library from the other runs
    alps::testing::write_file(work.path() / "alternating.xml", lattices);
    std::string parm;
    std::map<std::string, std::string> defaults = {{"THERMALIZATION", "1000"}, {"SWEEPS", "20000"}};
    for (const auto& [name, value] : parameters)
        defaults.erase(name);
    for (const auto& [name, value] : defaults)
        parm += name + "=" + value + "\n";
    for (const auto& [name, value] : parameters)
        parm += name + "=" + value + "\n";
    alps::testing::write_file(work.path() / "parm", parm);
    const alps::testing::RunOptions options{work.path(), "", {{"ALPS_NO_CITATIONS", "1"}}};
    const ProgramResult convert = alps::testing::run_program({PARAMETER2XML_EXECUTABLE, "parm"}, options);
    if (!convert.ok()) {
        ADD_FAILURE() << "parameter2xml: " << convert.report();
        return {convert, {}};
    }
    const ProgramResult result =
        alps::testing::run_program({program, "--Tmin", "1", "--Tmax", "1", "--write-xml", "parm.in.xml"}, options);
    if (!result.ok())
        return {result, {}};
    if (reload) {
        const ProgramResult again =
            alps::testing::run_program({program, "--Tmin", "1", "--Tmax", "1", "parm.out.xml"}, options);
        EXPECT_TRUE(again.ok()) << "the finished run parm.out.xml could not be loaded: " << again.report();
    }
    return {result, read_averages(work.path() / "parm.task1.out.xml")};
}

// The means of an average, after checking that the run succeeded.
std::vector<double> means(const TaskRun& run, const std::string& name) {
    EXPECT_TRUE(run.result.ok()) << run.result.report();
    const auto found = run.averages.find(name);
    if (found == run.averages.end()) {
        ADD_FAILURE() << name << " missing from the output";
        return {};
    }
    return found->second.means;
}

// The output file rounds the means; a wrong normalisation is off by a factor
// 1.4 or more.
void expect_agree(const std::string& label, const std::vector<double>& got, const std::vector<double>& expected) {
    bool agree = got.size() == expected.size();
    for (std::size_t i = 0; agree && i < got.size(); ++i)
        agree = std::abs(got[i] - expected[i]) <= 1e-4 * std::abs(expected[i]) + 1e-9;
    EXPECT_TRUE(agree) << label << " = " << ::testing::PrintToString(got) << ", expected "
                       << ::testing::PrintToString(expected);
}

// <c>, <c^2>, <c^4> on the plaquette with one diagonal, from exp(-beta H) of
// its 16x16 Heisenberg matrix, by scaling and squaring of a Taylor series.
std::array<double, 3> exact_cbs_moments(double beta) {
    const int n = 4, states = 1 << n;
    const std::pair<int, int> bonds[] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 2}};
    const int parity[] = {1, -1, 1, -1};
    using Matrix = std::vector<std::vector<double>>;
    Matrix h(states, std::vector<double>(states));
    for (int s = 0; s < states; ++s)
        for (const auto& [i, j] : bonds) {
            const int si = (s >> i) & 1, sj = (s >> j) & 1;
            h[s][s] += si == sj ? 0.25 : -0.25;
            if (si != sj)
                h[s ^ (1 << i) ^ (1 << j)][s] += 0.5;
        }
    const auto multiply = [&](const Matrix& x, const Matrix& y) {
        Matrix z(states, std::vector<double>(states));
        for (int i = 0; i < states; ++i)
            for (int k = 0; k < states; ++k)
                for (int j = 0; j < states; ++j)
                    z[i][j] += x[i][k] * y[k][j];
        return z;
    };
    const int steps = 10;
    Matrix a = h;
    for (auto& row : a)
        for (auto& x : row)
            x *= -beta / (1 << steps);
    Matrix w(states, std::vector<double>(states)), term;
    for (int i = 0; i < states; ++i)
        w[i][i] = 1;
    term = w;
    for (int order = 1; order < 20; ++order) {
        term = multiply(term, a);
        for (int i = 0; i < states; ++i)
            for (int j = 0; j < states; ++j) {
                term[i][j] /= order;
                w[i][j] += term[i][j];
            }
    }
    for (int i = 0; i < steps; ++i)
        w = multiply(w, w);
    double z = 0;
    std::array<double, 3> moments{};
    for (int s = 0; s < states; ++s) {
        double m = 0;
        for (int i = 0; i < n; ++i)
            m += parity[i] * (((s >> i) & 1) ? 0.5 : -0.5);
        const double c = m * m / n;
        z += w[s][s];
        moments[0] += w[s][s] * c;
        moments[1] += w[s][s] * c * c;
        moments[2] += w[s][s] * c * c * c * c;
    }
    for (auto& moment : moments)
        moment /= z;
    return moments;
}

class QmcEstimators : public ::testing::TestWithParam<std::pair<const char*, const char*>> {
protected:
    std::string name() const { return GetParam().first; }
    std::string program() const { return GetParam().second; }
};

TEST_P(QmcEstimators, SiteTypeDensityAndCheckerboardOrder) {
    const TaskRun result = run(program(), {{"LATTICE", "\"alternating chain lattice\""},
                                       {"LATTICE_LIBRARY", "\"alternating.xml\""}, {"L", "4"},
                                       {"MODEL", "\"hardcore boson\""}, {"t", "1"}, {"mu0", "1"}, {"mu1", "-1"},
                                       {"T", "0.5"}, {"SEED", "4741"}, {"MEASURE[Local Density]", "1"},
                                       {"MEASURE[Site Type Density]", "1"}});
    const std::vector<double> local = means(result, "Local Density");
    ASSERT_EQ(local.size(), 8u) << ::testing::PrintToString(local);
    // sites alternate between type 0 (even index) and type 1 (odd index)
    double even = 0, odd = 0;
    for (std::size_t i = 0; i < local.size(); ++i)
        (i % 2 ? odd : even) += local[i];
    expect_agree(name() + ": Site Type Density", means(result, "Site Type Density"), {even / 4, odd / 4});
    // which sublattice has parity +1 is the lattice's choice
    std::vector<double> order = means(result, "Checkerboard Charge Order");
    for (auto& x : order)
        x = std::abs(x);
    expect_agree(name() + ": |Checkerboard Charge Order|", order, {std::abs(even - odd) / 8});
    EXPECT_GE(std::abs(even - odd) / 8, 0.1) << "the two site types have nearly equal densities: "
                                              << ::testing::PrintToString(local);
}

TEST_P(QmcEstimators, CorrelationsAreWeightedWithTheSign) {
    const TaskRun result = run(program(), {{"LATTICE", "\"chain lattice\""}, {"L", "3"}, {"MODEL", "\"spin\""},
                                       {"J", "1"}, {"T", "0.5"}, {"SWEEPS", "100000"}, {"SEED", "4742"},
                                       {"MEASURE[Correlations]", "1"},
                                       {"MEASURE_CORRELATIONS[Custom SzSz]", "\"Sz:Sz\""}});
    const std::vector<double> sign = means(result, "Sign");
    ASSERT_EQ(sign.size(), 1u);
    EXPECT_LE(sign[0], 0.9) << "the ring has no sign problem; the check would not see one";
    expect_agree(name() + ": Spin Correlations", means(result, "Spin Correlations"), means(result, "Custom SzSz"));
}

TEST_P(QmcEstimators, CbsOrderMomentsKeepTheSign) {
    const TaskRun result = run(program(), {{"LATTICE", "\"plaquette with diagonal\""},
                                       {"LATTICE_LIBRARY", "\"alternating.xml\""}, {"MODEL", "\"spin\""},
                                       {"J", "1"}, {"T", "0.5"}, {"SWEEPS", "200000"}, {"SEED", "4745"},
                                       {"MEASURE[CBS Order]", "1"}});
    ASSERT_TRUE(result.result.ok()) << result.result.report();
    const auto exact = exact_cbs_moments(1 / 0.5);
    const char* names[] = {"CBS Order", "CBS Order^2", "CBS Order^4"};
    for (int k = 0; k < 3; ++k) {
        const auto found = result.averages.find(names[k]);
        ASSERT_NE(found, result.averages.end()) << names[k] << " missing from the output";
        const double mean = found->second.means.at(0), error = found->second.errors.at(0);
        EXPECT_LE(std::abs(mean - exact[k]), 4 * error + 1e-3 * exact[k])
            << name() << ": " << names[k] << " = " << mean << " +- " << error << ", exact " << exact[k];
    }
}

INSTANTIATE_TEST_SUITE_P(Applications, QmcEstimators,
                         ::testing::Values(std::make_pair("dirloop_sse", DIRLOOP_SSE_EXECUTABLE),
                                           std::make_pair("worm", WORM_EXECUTABLE)),
                         [](const auto& info) { return std::string(info.param.first); });

TEST(WormEstimators, WindingNumbersOfPlusAndMinusOne) {
    const TaskRun result = run(WORM_EXECUTABLE, {{"LATTICE", "\"chain lattice\""}, {"L", "6"},
                                             {"MODEL", "\"hardcore boson\""}, {"t", "1"}, {"mu", "0"},
                                             {"T", "0.25"}, {"SWEEPS", "100000"}, {"SEED", "4743"},
                                             {"USE_1D_STIFFNESS", "1"}});
    const std::vector<double> histogram = means(result, "Winding number histogram");
    ASSERT_GE(histogram.size(), 3u) << ::testing::PrintToString(histogram);
    EXPECT_GE(std::min(histogram[0], histogram[2]), 0.05)
        << "winding numbers -1 and +1 missing from the histogram " << ::testing::PrintToString(histogram);
}

TEST(WormEstimators, ChainDensitySquaredIsAtLeastTheSquare) {
    const TaskRun result = run(WORM_EXECUTABLE, {{"LATTICE", "\"open square lattice\""}, {"L", "3"}, {"W", "2"},
                                             {"MODEL", "\"hardcore boson\""}, {"t", "1"}, {"mu", "0.3"}, {"V", "1"},
                                             {"T", "0.5"}, {"SEED", "4744"}, {"CHAIN_KAPPA", "1"}},
                           true);
    ASSERT_TRUE(result.result.ok()) << result.result.report();
    const auto density = result.averages.find("Chain density"), square = result.averages.find("Chain density^2");
    ASSERT_NE(density, result.averages.end());
    ASSERT_NE(square, result.averages.end());
    ASSERT_EQ(density->second.means.size(), square->second.means.size());
    ASSERT_FALSE(density->second.means.empty());
    for (std::size_t i = 0; i < density->second.means.size(); ++i) {
        const double n = density->second.means[i], n_error = density->second.errors[i];
        const double n2 = square->second.means[i], n2_error = square->second.errors[i];
        // <n^2> >= <n>^2, within the error bars
        EXPECT_GE(n2 + 3 * n2_error, n * n - 6 * std::abs(n) * n_error)
            << "Chain density^2 = " << n2 << " +- " << n2_error << " below Chain density squared " << n * n;
    }
}

TEST(WormEstimators, ChainsOfTheFilledTriangularLattice) {
    const TaskRun result = run(WORM_EXECUTABLE, {{"LATTICE", "\"triangular lattice\""}, {"L", "4"}, {"W", "4"},
                                             {"MODEL", "\"hardcore boson\""}, {"t", "1"}, {"mu", "30"},
                                             {"T", "0.5"}, {"SWEEPS", "2000"}, {"SEED", "4746"},
                                             {"CHAIN_KAPPA", "1"}});
    expect_agree("worm: Chain density, full triangular lattice", means(result, "Chain density"), {1, 1, 1, 1});
}

TEST(WormEstimators, ChainKappaOnAChainIsRefused) {
    const TaskRun result = run(WORM_EXECUTABLE, {{"LATTICE", "\"chain lattice\""}, {"L", "4"},
                                             {"MODEL", "\"hardcore boson\""}, {"t", "1"}, {"T", "0.5"},
                                             {"CHAIN_KAPPA", "1"}});
    EXPECT_FALSE(result.result.ok()) << result.result.report();
    EXPECT_TRUE(result.result.says("CHAIN_KAPPA needs a LATTICE")) << result.result.report();
}

} // namespace
