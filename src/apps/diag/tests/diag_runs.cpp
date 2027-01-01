// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// Runs of sparsediag, fulldiag and fulldiag_evaluate on small spin chains. The
// target defines SPARSEDIAG_EXECUTABLE, FULLDIAG_EXECUTABLE and
// FULLDIAG_EVALUATE_EXECUTABLE.

#include <cmath>
#include <filesystem>
#include <regex>
#include <string>
#include <vector>

#include "gtest/gtest.h"

#include "alps/testing/program.hpp"
#include "alps/testing/temporary_directory.hpp"

namespace {
namespace fs = std::filesystem;
using alps::testing::ProgramResult;
using alps::testing::read_file;
using alps::testing::run_program;
using alps::testing::write_file;

ProgramResult run(const std::vector<std::string>& command, const fs::path& directory) {
    return run_program(command, {directory, "", {{"ALPS_NO_CITATIONS", "1"}}});
}

std::string task(const std::string& parameters) {
    return "<SIMULATION><PARAMETERS>\n" + parameters + "</PARAMETERS></SIMULATION>\n";
}

std::string parameter(const std::string& name, const std::string& value) {
    return "<PARAMETER name=\"" + name + "\">" + value + "</PARAMETER>\n";
}

// A job of the tasks <name>.in.xml, writing <name>.out.xml.
std::string job(const std::vector<std::string>& tasks) {
    std::string xml = "<JOB><OUTPUT file=\"job.out.xml\"/>";
    for (const auto& name : tasks)
        xml += "<TASK status=\"new\"><INPUT file=\"" + name + ".in.xml\"/><OUTPUT file=\"" + name +
               ".out.xml\"/></TASK>";
    return xml + "</JOB>\n";
}

// The text from the first begin after from up to the following end.
std::string between(const std::string& text, const std::string& begin, const std::string& end) {
    const auto start = text.find(begin);
    if (start == std::string::npos) {
        ADD_FAILURE() << "no " << begin << " in\n" << text;
        return "";
    }
    const auto from = start + begin.size();
    return text.substr(from, text.find(end, from) - from);
}

class DiagInvalidParameter : public ::testing::TestWithParam<const char*> {};

// A NUMBER_EIGENVALUES that is not an integer is an error naming it.
TEST_P(DiagInvalidParameter, NamesNumberEigenvalues) {
    alps::testing::TemporaryDirectory work;
    write_file(work.path() / "task.in.xml",
               task(parameter("LATTICE", "chain lattice") + parameter("MODEL", "spin") + parameter("L", "4") +
                    parameter("J", "1") + parameter("NUMBER_EIGENVALUES", "2.5")));
    write_file(work.path() / "job.in.xml", job({"task"}));
    const ProgramResult result = run({GetParam(), "job.in.xml"}, work.path());
    EXPECT_FALSE(result.ok()) << result.report();
    EXPECT_NE(result.err.find("parameter 'NUMBER_EIGENVALUES'"), std::string::npos) << result.report();
}

INSTANTIATE_TEST_SUITE_P(Applications, DiagInvalidParameter,
                         ::testing::Values(SPARSEDIAG_EXECUTABLE, FULLDIAG_EXECUTABLE),
                         [](const auto& info) { return info.index == 0 ? "sparsediag" : "fulldiag"; });

class DiagMomentumSectors : public ::testing::TestWithParam<const char*> {};

// MEASURE_LOCAL is not evaluated in momentum sectors: the program says so.
TEST_P(DiagMomentumSectors, WarnsThatLocalMeasurementsAreLeftOut) {
    alps::testing::TemporaryDirectory work;
    const std::string ring = parameter("LATTICE", "chain lattice") + parameter("MODEL", "spin") +
                             parameter("L", "6") + parameter("J", "1") + parameter("CONSERVED_QUANTUMNUMBERS", "Sz") +
                             parameter("Sz_total", "0") + parameter("MEASURE_LOCAL[Local Sz]", "Sz");
    write_file(work.path() / "sectors.in.xml", task(ring));
    write_file(work.path() / "sites.in.xml", task(ring + parameter("TRANSLATION_SYMMETRY", "false")));
    write_file(work.path() / "job.in.xml", job({"sectors", "sites"}));
    const ProgramResult result = run({GetParam(), "job.in.xml"}, work.path());
    ASSERT_TRUE(result.ok()) << result.report();
    const std::string warning = "MEASURE_LOCAL is not evaluated in momentum sectors";
    const auto first = result.err.find(warning);
    ASSERT_NE(first, std::string::npos) << result.report();
    EXPECT_EQ(result.err.find(warning, first + 1), std::string::npos) << "printed more than once\n" << result.report();
    EXPECT_EQ(read_file(work.path() / "sectors.out.xml").find("Local Sz</"), std::string::npos);
}

INSTANTIATE_TEST_SUITE_P(Applications, DiagMomentumSectors,
                         ::testing::Values(SPARSEDIAG_EXECUTABLE, FULLDIAG_EXECUTABLE),
                         [](const auto& info) { return info.index == 0 ? "sparsediag" : "fulldiag"; });

// A field h = x on the 2x2x1 inhomogeneous anisotropic cubic lattice: without
// exchange the ground state has the spins at x = 1 down, E = -2 * 1/2 = -1.
TEST(SparsediagInhomogeneousLattice, AnisotropicCubicLatticeTakesSiteDependentFields) {
    alps::testing::TemporaryDirectory work;
    write_file(work.path() / "task.in.xml",
               task(parameter("LATTICE", "inhomogeneous anisotropic simple cubic lattice") + parameter("L", "2") +
                    parameter("W", "2") + parameter("H", "1") + parameter("MODEL", "spin") + parameter("J", "0") +
                    parameter("h", "x")));
    write_file(work.path() / "job.in.xml", job({"task"}));
    const ProgramResult result = run({SPARSEDIAG_EXECUTABLE, "--write-xml", "job.in.xml"}, work.path());
    ASSERT_TRUE(result.ok()) << result.report();
    const std::string xml = read_file(work.path() / "task.out.xml");
    EXPECT_NEAR(std::stod(between(xml, "<MEAN>", "</MEAN>")), -1., 1e-10) << xml;
}

// A task with field h, run by fulldiag and evaluated over a range of fields.
struct FieldRun {
    std::string averages, plot;
};

FieldRun run_with_field(const fs::path& dir, const std::string& h) {
    fs::create_directory(dir);
    write_file(dir / "task.in.xml",
               task(parameter("LATTICE", "chain lattice") + parameter("MODEL", "spin") + parameter("L", "4") +
                    parameter("J", "1") + parameter("CONSERVED_QUANTUMNUMBERS", "Sz") + parameter("T", "0.5") +
                    parameter("h", h)));
    write_file(dir / "job.in.xml", job({"task"}));
    const ProgramResult fulldiag = run({FULLDIAG_EXECUTABLE, "--write-xml", "job.in.xml"}, dir);
    EXPECT_TRUE(fulldiag.ok()) << "h = " << h << ": " << fulldiag.report();
    if (!fs::exists(dir / "task.out.xml")) {
        ADD_FAILURE() << "h = " << h << ": no XML output";
        return {};
    }
    const std::string xml = read_file(dir / "task.out.xml");
    std::smatch averages;
    EXPECT_TRUE(std::regex_search(xml, averages, std::regex("<AVERAGES>[\\s\\S]*</AVERAGES>")))
        << "h = " << h << ": the XML output has no averages";
    // The plots are over fields measured from h, so a wrong h shifts them.
    const ProgramResult evaluate = run({FULLDIAG_EVALUATE_EXECUTABLE, "--T_MIN", "0.1", "--T_MAX", "1", "--DELTA_T",
                                        "0.1", "--H_MIN", "0", "--H_MAX", "1", "--DELTA_H", "0.5", "task.out.xml"},
                                       dir);
    EXPECT_TRUE(evaluate.ok()) << "h = " << h << ": " << evaluate.report();
    if (!fs::exists(dir / "task.plot.magnetization.xml")) {
        ADD_FAILURE() << "h = " << h << ": no magnetization plot";
        return {averages.str(), ""};
    }
    return {averages.str(), read_file(dir / "task.plot.magnetization.xml")};
}

// A field given as an expression (h = J/2) gives the results of its value.
TEST(FulldiagFieldExpression, GivesTheResultsOfItsValue) {
    alps::testing::TemporaryDirectory work;
    const FieldRun expression = run_with_field(work.path() / "expression", "J/2");
    const FieldRun number = run_with_field(work.path() / "number", "0.5");
    EXPECT_EQ(expression.averages, number.averages);
    EXPECT_NE(expression.averages.find("Magnetization"), std::string::npos) << expression.averages;
    EXPECT_EQ(expression.plot, number.plot);
}

// A temperature or field that is blank or cannot be evaluated is an error
// naming it, not a plot of NaN.
TEST(FulldiagFieldExpression, ABlankOrUnevaluableValueIsAnError) {
    alps::testing::TemporaryDirectory work;
    run_with_field(work.path() / "expression", "J/2");
    for (const auto& [name, value] : {std::pair<std::string, std::string>{"T", " "}, {"h", "K/2"}}) {
        const ProgramResult result =
            run({FULLDIAG_EVALUATE_EXECUTABLE, "--T", "0.5", "--" + name, value, "task.out.xml"}, work.path() / "expression");
        EXPECT_FALSE(result.ok()) << name << " = '" << value << "': " << result.report();
        EXPECT_NE(result.err.find("parameter '" + name + "'"), std::string::npos)
            << name << " = '" << value << "': " << result.report();
    }
}

// The ground-state value of a measurement, at index for a vector measurement.
double ground_state(const std::string& ground, const std::string& name, const std::string& index = "") {
    std::string text = ground, key = "<SCALAR_AVERAGE name=\"" + name + "\"><MEAN>";
    if (!index.empty()) {
        text = between(text, "<VECTOR_AVERAGE name=\"" + name + "\">", "</VECTOR_AVERAGE>");
        key = "<SCALAR_AVERAGE indexvalue=\"" + index + "\"><MEAN>";
    }
    const std::string value = between(text, key, "</MEAN>");
    return value.empty() ? NAN : std::stod(value);
}

// One MEASURE_AVERAGE, MEASURE_LOCAL and MEASURE_STRUCTURE_FACTOR key and two
// MEASURE_CORRELATIONS keys, on the open four-site Heisenberg chain: every
// measurement appears under its bracketed name with the exact ground-state
// value. The chain is open because local measurements are skipped on
// translation-invariant lattices.
class FulldiagMeasureOperators : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        work = new alps::testing::TemporaryDirectory;
        const std::string chain = parameter("LATTICE", "open chain lattice") + parameter("MODEL", "spin") +
                                  parameter("L", "4") + parameter("J", "1") +
                                  parameter("CONSERVED_QUANTUMNUMBERS", "Sz");
        write_file(work->path() / "task.in.xml",
                   task(chain + parameter("Sz_total", "1") + parameter("MEASURE_AVERAGE[Magnetization]", "Sz") +
                        parameter("MEASURE_LOCAL[Local magnetization]", "Sz") +
                        parameter("MEASURE_CORRELATIONS[Spin correlations]", "Sz:Sz") +
                        parameter("MEASURE_CORRELATIONS[Transverse correlations]", "Splus:Sminus") +
                        parameter("MEASURE_STRUCTURE_FACTOR[Structure factor]", "Sz")));
        write_file(work->path() / "task2.in.xml",
                   task(chain + parameter("Sz_total", "0") + parameter("MEASURE_STRUCTURE_FACTOR[Structure factor]", "Sz")));
        write_file(work->path() / "job.in.xml", job({"task", "task2"}));
        result = new ProgramResult(run({FULLDIAG_EXECUTABLE, "--write-xml", "job.in.xml"}, work->path()));
    }
    static void TearDownTestSuite() {
        delete result;
        delete work;
    }
    void SetUp() override { ASSERT_TRUE(result->ok()) << result->report(); }
    static std::string ground(const std::string& name) {
        return between(read_file(work->path() / name), "<EIGENSTATE number=\"0\">", "</EIGENSTATE>");
    }
    static alps::testing::TemporaryDirectory* work;
    static ProgramResult* result;
};

alps::testing::TemporaryDirectory* FulldiagMeasureOperators::work = nullptr;
ProgramResult* FulldiagMeasureOperators::result = nullptr;

// Sz_total = 1: E = -1/4 - 1/sqrt(2); <Sz_0> = (2 + sqrt(2))/8,
// <Sz_1> = (2 - sqrt(2))/8; <Sz_0 Sz_3> = sqrt(2)/8; <S+_0 S-_3> = -(2 - sqrt(2))/8;
// S(q = 0) = Sz_total^2/L. "Splus:Sminus" is not symmetric in its operators:
// its on-site value is 1/2 + <Sz>, and would be 1/2 - <Sz> with the two swapped.
TEST_F(FulldiagMeasureOperators, EveryMeasurementOfTheGroundState) {
    const std::string g = ground("task.out.xml");
    const double r = std::sqrt(2.);
    EXPECT_NEAR(ground_state(g, "Energy"), -0.25 - 1 / r, 1e-9);
    EXPECT_NEAR(ground_state(g, "Magnetization"), 0.25, 1e-9);
    EXPECT_NEAR(ground_state(g, "Local magnetization", "( 0 )"), (2 + r) / 8, 1e-9);
    EXPECT_NEAR(ground_state(g, "Local magnetization", "( 1 )"), (2 - r) / 8, 1e-9);
    EXPECT_NEAR(ground_state(g, "Local magnetization", "( 3 )"), (2 + r) / 8, 1e-9);
    EXPECT_NEAR(ground_state(g, "Spin correlations", "( 0 ) -- ( 0 )"), 0.25, 1e-9);
    EXPECT_NEAR(ground_state(g, "Spin correlations", "( 0 ) -- ( 3 )"), r / 8, 1e-9);
    EXPECT_NEAR(ground_state(g, "Transverse correlations", "( 0 ) -- ( 0 )"), 0.5 + (2 + r) / 8, 1e-9);
    EXPECT_NEAR(ground_state(g, "Transverse correlations", "( 0 ) -- ( 3 )"), -(2 - r) / 8, 1e-9);
    EXPECT_NEAR(ground_state(g, "Structure factor", "( 0 )"), 0.25, 1e-9);
}

// Sz_total = 0, the singlet ground state with E = -(3 + 2 sqrt(3))/4: S(q) =
// 0, 0.188996, 0.622008, 0.188996 at q = 0, pi/2, pi, -pi/2, from an
// independent diagonalization of the six-state sector. Unlike for
// Sz_total = 1, the values differ between momenta.
TEST_F(FulldiagMeasureOperators, StructureFactorOfTheSinglet) {
    const std::string g = ground("task2.out.xml");
    EXPECT_NEAR(ground_state(g, "Structure factor", "( 0 )"), 0, 1e-9);
    EXPECT_NEAR(ground_state(g, "Structure factor", "( 1.5708 )"), 0.188995766, 1e-9);
    EXPECT_NEAR(ground_state(g, "Structure factor", "( 3.14159 )"), 0.622008468, 1e-9);
    EXPECT_NEAR(ground_state(g, "Structure factor", "( -1.5708 )"), 0.188995766, 1e-9);
}

} // namespace
