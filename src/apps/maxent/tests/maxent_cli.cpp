// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// The maxent program: its command line, the input it refuses, its text output
// against its HDF5 output, bootstrap seeding and the citation notice. The
// target defines MAXENT_EXECUTABLE.

#include <cmath>
#include <filesystem>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "gtest/gtest.h"

#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/vector.hpp>

#include "alps/testing/program.hpp"
#include "alps/testing/temporary_directory.hpp"

namespace {
namespace fs = std::filesystem;
using alps::testing::ProgramResult;
using alps::testing::run_program;
using alps::testing::write_file;

std::set<fs::path> entries(const fs::path& dir) {
    std::set<fs::path> found;
    for (const auto& entry : fs::directory_iterator(dir))
        found.insert(entry.path());
    return found;
}

class MaxentCli : public ::testing::Test {
protected:
    // Runs maxent in the test's directory; help and rejected input create no
    // files there, neither scientific output nor crash artifacts.
    ProgramResult run(const std::vector<std::string>& arguments) {
        const auto before = entries(work.path());
        std::vector<std::string> command = {MAXENT_EXECUTABLE};
        command.insert(command.end(), arguments.begin(), arguments.end());
        const ProgramResult result = run_program(command, {work.path()});
        EXPECT_EQ(entries(work.path()), before) << "maxent created files";
        return result;
    }
    // A reported failure, not an abort, with a diagnostic naming the cause.
    static void expect_failure(const ProgramResult& result, const std::string& diagnostic) {
        EXPECT_EQ(result.status, 1) << "expected a reported failure, not an abort\n" << result.report();
        EXPECT_NE(result.err.find("maxent:"), std::string::npos) << result.report();
        EXPECT_NE(result.err.find(diagnostic), std::string::npos) << result.report();
    }
    alps::testing::TemporaryDirectory work;
};

TEST_F(MaxentCli, HelpWithoutInput) {
    const ProgramResult result = run({"--help"});
    EXPECT_EQ(result.status, 0) << result.report();
    EXPECT_NE(result.out.find("--input-file"), std::string::npos) << result.out;
    EXPECT_NE(result.out.find("--output-file"), std::string::npos) << result.out;
    EXPECT_EQ(result.err, "");
}

TEST_F(MaxentCli, InformationQueriesRejectInputBeforeLoading) {
    const std::string missing = (work.path() / "not present.in.h5").string();
    for (const std::string query : {"--help", "--license", "--citations"}) {
        SCOPED_TRACE(query);
        const ProgramResult result = run({query, "--input-file", missing});
        expect_failure(result, "without calculation arguments");
        EXPECT_EQ(result.out.find("Recommended citations for "), std::string::npos) << result.out;
    }
}

TEST_F(MaxentCli, MissingInput) { expect_failure(run({}), "No job file specified"); }

TEST_F(MaxentCli, UnknownOption) { expect_failure(run({"--not-a-maxent-option"}), "--not-a-maxent-option"); }

TEST_F(MaxentCli, MissingFile) {
    expect_failure(run({(work.path() / "not present.in.h5").string()}), "not present.in.h5");
}

TEST_F(MaxentCli, InvalidArchive) {
    const auto invalid = work.path() / "invalid.in.h5";
    write_file(invalid, "This is not an HDF5 archive.\n");
    expect_failure(run({"--input-file", invalid.string()}), "invalid.in.h5");
}

// A run on the Green's function of two poles, at -1 with weight 0.6 and at 1
// with 0.4, on 16 imaginary times at beta = 4, scaled by NORM.
const double beta = 4, norm = 2.5;
const int count = 16, frequencies = 48, alphas = 6;

using Value = std::variant<int, double, std::string>;
using Parameters = std::map<std::string, Value>;

struct Input {
    Parameters overrides;
    std::vector<double> covariance;  // written as /Covariance if not empty
    std::vector<double> error;       // /Error; default norm * 0.001
};

ProgramResult solve(const fs::path& dir, const Input& input = {}) {
    const fs::path source = dir / "input.h5";
    Parameters parameters = {
        {"BETA", beta}, {"NDAT", count}, {"NFREQ", frequencies}, {"N_ALPHA", alphas}, {"ALPHA_MIN", 0.1},
        {"ALPHA_MAX", 20.0}, {"MAX_IT", 120}, {"MAX_TIME", 60}, {"NORM", norm}, {"OMEGA_MIN", -4.0},
        {"OMEGA_MAX", 4.0}, {"DEFAULT_MODEL", std::string("flat")}, {"FREQUENCY_GRID", std::string("linear")},
        {"DATASPACE", std::string("time")}, {"KERNEL", std::string("fermionic")}, {"PARTICLE_HOLE_SYMMETRY", 0},
        {"TEXT_OUTPUT", 1}, {"SELF", 1}, {"DATA_IN_HDF5", 1}, {"DATA", source.string()},
        {"BASENAME", (dir / "result").string()}};
    for (const auto& [name, value] : input.overrides)
        parameters[name] = value;
    std::vector<double> data(count);
    for (int i = 0; i < count; ++i) {
        const double tau = beta * i / (count - 1);
        for (const auto& [pole, weight] : {std::pair<double, double>{-1, 0.6}, {1, 0.4}})
            data[i] -= norm * weight * std::exp(-tau * pole) / (1 + std::exp(-beta * pole));
    }
    {
        alps::hdf5::archive archive(source.string(), "w");
        archive << alps::make_pvp("/Data", data);
        archive << alps::make_pvp("/Error", input.error.empty() ? std::vector<double>(count, norm * 0.001)
                                                                : input.error);
        if (!input.covariance.empty())
            archive << alps::make_pvp("/Covariance", input.covariance);
        for (const auto& [name, value] : parameters)
            std::visit([&, name = name](const auto& v) { archive << alps::make_pvp("/parameters/" + name, v); },
                       value);
    }
    // The run prints its citation notice unless ALPS_NO_CITATIONS is set.
    return run_program({"env", "-u", "ALPS_NO_CITATIONS", MAXENT_EXECUTABLE, source.string()}, {dir});
}

bool has_result(const fs::path& dir) {
    for (const auto& entry : fs::directory_iterator(dir))
        if (entry.path().filename().string().rfind("result", 0) == 0)
            return true;
    return false;
}

using Table = std::vector<std::vector<double>>;

// The rows of a text table, which has the given shape and finite values.
Table table(const fs::path& file, std::size_t rows, std::size_t columns) {
    Table values;
    std::istringstream lines(alps::testing::read_file(file));
    for (std::string line; std::getline(lines, line);) {
        if (line.find_first_not_of(" \t\r") == std::string::npos || line[line.find_first_not_of(" \t")] == '#')
            continue;
        std::istringstream words(line);
        std::vector<double> row;
        for (double x; words >> x;)
            row.push_back(x);
        values.push_back(row);
    }
    EXPECT_EQ(values.size(), rows) << file;
    for (const auto& row : values) {
        EXPECT_EQ(row.size(), columns) << file;
        for (double x : row)
            EXPECT_TRUE(std::isfinite(x)) << file;
    }
    return values;
}

// Whether |actual - expected| <= atol + rtol |expected|, as numpy's allclose.
void expect_close(const std::string& what, double actual, double expected, double rtol, double atol = 0) {
    EXPECT_LE(std::abs(actual - expected), atol + rtol * std::abs(expected))
        << what << ": " << actual << ", expected " << expected;
}

std::vector<double> read_vector(alps::hdf5::archive& archive, const std::string& path) {
    std::vector<double> values;
    archive >> alps::make_pvp(path, values);
    return values;
}

TEST(MaxentOutput, TextColumnsAgreeWithTheHdf5Output) {
    alps::testing::TemporaryDirectory work;
    const ProgramResult result = solve(work.path());
    ASSERT_TRUE(result.ok()) << result.report();
    const fs::path dir = work.path();
    // The original diagnostic has three columns, including normalized bin mass.
    const Table diagnostic = table(dir / "deltaOmega.dat", frequencies, 3);
    for (std::size_t i = 0; i < diagnostic.size(); ++i) {
        EXPECT_EQ(diagnostic[i].at(0), double(i));
        expect_close("bin width", diagnostic[i].at(1), 8.0 / frequencies, 5.1e-6);
        expect_close("bin mass", diagnostic[i].at(2), 1.0 / frequencies, 5.1e-6);
    }
    alps::hdf5::archive archive((dir / "result.out.h5").string(), "r");
    const std::vector<double> omega = read_vector(archive, "spectrum/omega");
    ASSERT_EQ(omega.size(), std::size_t(frequencies));
    for (const auto& [label, key] : {std::pair<std::string, std::string>{"avspec", "average"},
                                     {"maxspec", "maximum"}, {"chispec", "chi"}}) {
        SCOPED_TRACE(label);
        const std::vector<double> spectrum = read_vector(archive, "spectrum/" + key);
        const Table ordinary = table(dir / ("result." + label + ".dat"), frequencies, 3);
        for (std::size_t i = 0; i < ordinary.size(); ++i) {
            expect_close("omega", ordinary[i].at(0), omega[i], 5.1e-6);
            expect_close("spectrum", ordinary[i].at(1), spectrum.at(i), 5.1e-6, 1e-12);
            expect_close("default model", ordinary[i].at(2), norm / 8.0, 5.1e-6);
        }
        if (label != "chispec") {
            // Existing SELF outputs have two columns and Im Sigma = -pi*A.
            const Table self_energy = table(dir / ("result." + label + "_self.dat"), frequencies, 2);
            for (std::size_t i = 0; i < self_energy.size(); ++i) {
                expect_close("omega", self_energy[i].at(0), omega[i], 5.1e-6);
                expect_close("Im Sigma", self_energy[i].at(1), -M_PI * spectrum.at(i), 5.1e-6, 1e-12);
            }
        }
    }
    const std::vector<double> alpha = read_vector(archive, "alpha/values");
    const std::vector<double> probability = read_vector(archive, "alpha/probability");
    const Table prob = table(dir / "result.prob.dat", alphas, 2);
    for (std::size_t i = 0; i < prob.size(); ++i) {
        expect_close("alpha", prob[i].at(0), alpha.at(i), 5.1e-6);
        expect_close("probability", prob[i].at(1), probability.at(i), 5.1e-6);
    }
    table(dir / "result.chi2.dat", alphas, 2);
    table(dir / "result.spex.dat", alphas * frequencies, 2);
    table(dir / "result.fits.dat", alphas * count, 4);
}

// GENERATE_ERR draws from SEED (default 42), so equal seeds reproduce the
// bootstrap columns and a different seed changes them.
TEST(MaxentOutput, BootstrapErrorsFollowTheSeed) {
    alps::testing::TemporaryDirectory work;
    std::map<std::string, Table> errors;
    for (const auto& [label, seed] : {std::pair<std::string, int>{"default", 0}, {"42", 42}, {"7", 7}}) {
        const fs::path dir = work.path() / ("seed-" + label);
        fs::create_directory(dir);
        Input input{{{"GENERATE_ERR", 1}, {"TEXT_OUTPUT", 0}, {"SELF", 0}}};
        if (seed)
            input.overrides["SEED"] = seed;
        const ProgramResult result = solve(dir, input);
        ASSERT_TRUE(result.ok()) << label << ": " << result.report();
        errors[label] = table(dir / "result.booterr.dat", frequencies, 4);
    }
    EXPECT_EQ(errors["default"], errors["42"]);
    bool bootstrap_differs = false;
    for (std::size_t i = 0; i < errors["7"].size(); ++i) {
        EXPECT_EQ(errors["7"][i].at(0), errors["42"][i].at(0));
        EXPECT_EQ(errors["7"][i].at(1), errors["42"][i].at(1));
        bootstrap_differs |= errors["7"][i].at(2) != errors["42"][i].at(2) ||
                             errors["7"][i].at(3) != errors["42"][i].at(3);
    }
    EXPECT_TRUE(bootstrap_differs) << "SEED=7 gave the bootstrap columns of SEED=42";
}

// Input the solver cannot use is an error naming the cause, before any output.
TEST(MaxentOutput, RefusedInputNamesTheCauseAndWritesNothing) {
    alps::testing::TemporaryDirectory work;
    // Linear extrapolation of this table is negative beyond |omega| = 3.
    const fs::path model = work.path() / "narrow_model.dat";
    write_file(model, "-2 0.1\n0 0.4\n2 0.1\n");
    std::vector<double> covariance(count * count, 0.0), error(count, norm * 0.001);
    for (int i = 0; i < count; ++i)
        covariance[i * count + i] = 1e-12;
    error[5] = 0;
    const std::vector<std::pair<std::string, Input>> cases = {
        {"all covariance eigenvalues",
         {{{"COVARIANCE_MATRIX", std::string("HDF5")}, {"CM_EIGENVALUE_CUTOFF", 1e-10}}, covariance}},
        {"Default model point < 0", {{{"DEFAULT_MODEL", model.string()}}}},
        {"N_ALPHA must be at least 2", {{{"N_ALPHA", 1}}}},
        {"data error is zero or not finite at index 5", {{}, {}, error}},
        {"frequency grid edges are not finite and increasing",
         {{{"FREQUENCY_GRID", std::string("Lorentzian")}, {"CUT", 0.5}}}},
        {"SIGMA_NORMALIZATION is zero", {{{"ENFORCE_NORMALIZATION", 1}, {"SIGMA_NORMALIZATION", 0.0}}}}};
    for (const auto& [diagnostic, input] : cases) {
        SCOPED_TRACE(diagnostic);
        const fs::path dir = work.path() / ("rejected-" + diagnostic.substr(0, diagnostic.find(' ')));
        fs::create_directory(dir);
        const ProgramResult result = solve(dir, input);
        EXPECT_EQ(result.status, 1) << result.report();
        EXPECT_NE(result.err.find(diagnostic), std::string::npos) << result.report();
        EXPECT_FALSE(has_result(dir));
        EXPECT_FALSE(fs::exists(dir / "deltaOmega.dat"));
    }
}

// The solver prints its citations once per run, and not for rejected input.
TEST(MaxentOutput, TheCitationNoticeOncePerRun) {
    alps::testing::TemporaryDirectory work;
    const ProgramResult result = solve(work.path());
    ASSERT_TRUE(result.ok()) << result.report();
    std::size_t notices = 0;
    const std::string notice = "Recommended citations for ALPS maximum entropy";
    for (auto at = result.out.find(notice); at != std::string::npos; at = result.out.find(notice, at + 1))
        ++notices;
    EXPECT_EQ(notices, 1u) << result.out;
    for (const auto& entry : fs::directory_iterator(work.path()))
        if (entry.path().filename().string().rfind("result", 0) == 0)
            fs::remove(entry.path());
    const ProgramResult rejected = solve(work.path(), {{{"NDAT", 0}}});
    EXPECT_EQ(rejected.status, 1) << rejected.report();
    EXPECT_EQ(rejected.out.find("Recommended citations for"), std::string::npos) << rejected.out;
    EXPECT_FALSE(has_result(work.path())) << "rejected input must not write output";
}

} // namespace
