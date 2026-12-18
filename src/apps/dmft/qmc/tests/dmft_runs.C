// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT
//
// Runs of the dmft program: a parameter file it cannot rewrite, the cases the
// imaginary-time loop refuses (#388), and the MAX_ORDER warning of the
// interaction-expansion solver (#389). The target defines DMFT_EXECUTABLE.

#include <cctype>
#include <filesystem>
#include <string>
#include <utility>
#include <vector>

#include <unistd.h>

#include "gtest/gtest.h"

#include "alps/testing/program.hpp"
#include "alps/testing/temporary_directory.hpp"

namespace {
namespace fs = std::filesystem;
using alps::testing::ProgramResult;
using alps::testing::read_file;
using alps::testing::run_program;
using alps::testing::write_file;

bool contains(const std::string& text, const std::string& part) { return text.find(part) != std::string::npos; }

// A finished run succeeds when it cannot rewrite its parameter file, with a
// warning; otherwise it rewrites it without one.
const std::string hirsch_fye = R"(SOLVER = "Hirsch-Fye"
OMEGA_LOOP = 1
ANTIFERROMAGNET = 1
H = 0
H_INIT = 0.0225
FLAVORS = 2
SITES = 1
SYMMETRIZATION = 0
N = 16
NMATSUBARA = 64
N_MEAS = 100
BETA = 6
U = 3
MU = 0
t = 0.707106781186547
SEED = 0
SWEEPS = 200
THERMALIZATION = 20
MAX_TIME = 20
MAX_IT = 1
CONVERGED = 0.003
TOLERANCE = 0.001
)";

void run_with_parameter_file(bool read_only) {
    alps::testing::TemporaryDirectory work;
    const auto parm = work.path() / "parm";
    write_file(parm, hirsch_fye);
    if (read_only) {
        fs::permissions(parm, fs::perms::owner_read);
        if (access(parm.c_str(), W_OK) == 0)
            GTEST_SKIP() << "the parameter file stays writable (running as root)";
    }
    const ProgramResult result = run_program({DMFT_EXECUTABLE, "parm"}, {work.path()});
    ASSERT_TRUE(result.ok()) << result.report();
    EXPECT_TRUE(fs::exists(work.path() / "parm.h5"));
    EXPECT_EQ(contains(result.err, "Warning: could not rewrite parameter file 'parm'"), read_only) << result.err;
    EXPECT_EQ(read_file(parm) == hirsch_fye, read_only) << read_file(parm);
}

TEST(DmftParameterFile, IsRewrittenAfterTheRun) { run_with_parameter_file(false); }

TEST(DmftParameterFile, ARunThatCannotRewriteItStillSucceeds) { run_with_parameter_file(true); }

// The imaginary-time loop (OMEGA_LOOP = 0) builds the next hybridization
// function from the Bethe-lattice condition Delta(tau) = t^2 G(tau), so it ran
// the Bethe lattice whatever TWODBS or DOSFILE said, and printed "Semicircular
// DOS". A solver that does not read the hybridization function needs an
// imaginary-time Hilbert transform, which does not exist: the run failed after
// the first solver run. Both are refused before a solver runs. The Matsubara
// loop (OMEGA_LOOP = 1) runs both, and the allowed imaginary-time cases still
// get past the checks: a missing initial G0 file ends those runs before any
// solver runs.
ProgramResult imaginary_time_run(const std::string& lines) {
    alps::testing::TemporaryDirectory work;
    write_file(work.path() / "dos.dat", "-1 0.5\n0 0.5\n1 0.5\n");
    write_file(work.path() / "parameters",
               "N=8\nNMATSUBARA=8\nBETA=1\nU=1\nMU=0\nH=0\nFLAVORS=2\nSITES=1\nCONVERGED=0.01\n"
               "SYMMETRIZATION=true\nt=0.5\nN_MEAS=1\nG0TAU_INPUT=\"missing-green-function\"\n"
               "G0OMEGA_INPUT=\"missing-green-function\"\n" + lines);
    return run_program({DMFT_EXECUTABLE, "parameters"}, {work.path()});
}

void expect_refused(const std::string& lines, const std::string& message) {
    const ProgramResult result = imaginary_time_run(lines);
    EXPECT_FALSE(result.ok()) << lines << result.report();
    std::string error = result.err;
    while (!error.empty() && std::isspace(static_cast<unsigned char>(error.back())))
        error.pop_back();
    error.erase(0, error.find_first_not_of(" \t\n"));
    EXPECT_EQ(error.rfind(message, 0), 0u) << lines << result.report();
    EXPECT_FALSE(contains(error, "\n")) << lines << result.report();
    // refused before a solver or the lattice is set up
    EXPECT_FALSE(contains(result.out, "using external solver")) << lines << result.report();
    EXPECT_FALSE(contains(result.out, "Semicircular DOS")) << lines << result.report();
}

void expect_accepted(const std::string& lines) {
    const ProgramResult result = imaginary_time_run(lines);
    EXPECT_FALSE(result.ok()) << lines << result.report();
    EXPECT_TRUE(contains(result.err, "could not open inital G0 file")) << lines << result.report();
    EXPECT_FALSE(contains(result.err, "imaginary-time loop")) << lines << result.report();
}

const std::vector<std::pair<std::string, std::string>> lattices = {
    {"TWODBS", "1"}, {"TWODBS", "\"hexagonal\""}, {"DOSFILE", "\"dos.dat\""}};

class DmftImaginaryTimeLoop : public ::testing::TestWithParam<const char*> {};

TEST_P(DmftImaginaryTimeLoop, SupportsOnlyTheBetheLattice) {
    const std::string solver = GetParam();
    for (const auto& [key, value] : lattices) {
        expect_refused("SOLVER=\"" + solver + "\"\nOMEGA_LOOP=0\n" + key + "=" + value + "\n",
                       "The imaginary-time loop (OMEGA_LOOP = 0) supports only the Bethe lattice (semicircular "
                       "DOS), and would ignore " + key + "; set OMEGA_LOOP = 1 for " + key + ".");
        // the Matsubara loop has the general Hilbert transform
        expect_accepted("SOLVER=\"" + solver + "\"\nOMEGA_LOOP=1\n" + key + "=" + value + "\n");
    }
    expect_accepted("SOLVER=\"" + solver + "\"\nOMEGA_LOOP=0\n");
}

INSTANTIATE_TEST_SUITE_P(Solvers, DmftImaginaryTimeLoop, ::testing::Values("hybridization", "ct-hyb-segment"),
                         [](const auto& info) { return info.index == 0 ? "hybridization" : "ct_hyb_segment"; });

TEST(DmftImaginaryTimeLoop, OtherSolversNeedTheMatsubaraLoop) {
    for (const std::string solver : {"some-solver", "/usr/local/bin/some-solver"}) {
        expect_refused("SOLVER=\"" + solver + "\"\nOMEGA_LOOP=0\n",
                       "SOLVER = " + solver + " needs the Matsubara loop; set OMEGA_LOOP = 1. The imaginary-time loop");
        // SC_WRITE_DELTA = 1 hands any solver the hybridization function
        expect_accepted("SOLVER=\"" + solver + "\"\nOMEGA_LOOP=0\nSC_WRITE_DELTA=1\n");
    }
}

TEST(DmftImaginaryTimeLoop, TheReplacedHybridizationSolverIsNamed) {
    const ProgramResult result = imaginary_time_run("SOLVER=\"Hybridization\"\nOMEGA_LOOP=0\n");
    EXPECT_FALSE(result.ok()) << result.report();
    EXPECT_TRUE(contains(result.err, "replaced by a standalone hybridzation solver")) << result.report();
}

// The built-in interaction-expansion solver warns when the expansion order
// reached MAX_ORDER (#389): it samples the series cut at that order, which
// changes the results (n = 0.581 instead of 0.569 with MAX_ORDER = 4 here).
// The default MAX_ORDER is not reached and gives no warning.
ProgramResult interaction_expansion_run(const std::string& extra) {
    alps::testing::TemporaryDirectory work;
    write_file(work.path() / "parm", R"(SOLVER = "Interaction Expansion";
SITES = 1; FLAVORS = 2; SYMMETRIZATION = 1; ANTIFERROMAGNET = 0;
BETA = 5; U = 2; MU = 0.5; H = 0; t = 1; ALPHA = -0.01;
N = 100; NMATSUBARA = 100; OMEGA_LOOP = 1; MAX_IT = 1; CONVERGED = 0.003;
SWEEPS = 50000; THERMALIZATION = 2000; MAX_TIME = 60; SEED = 7;
)" + extra);
    return run_program({DMFT_EXECUTABLE, "parm"}, {work.path()});
}

TEST(DmftInteractionExpansion, WarnsWhenTheOrderReachedMaxOrder) {
    const ProgramResult result = interaction_expansion_run("MAX_ORDER = 4;\n");
    ASSERT_TRUE(result.ok()) << result.report();
    EXPECT_TRUE(contains(result.err, "WARNING: CT-INT: the expansion order was at MAX_ORDER = 4 in ")) << result.err;
    EXPECT_TRUE(contains(result.err, "the results are those of the expansion up to order 4, not of the full model."))
        << result.err;
}

TEST(DmftInteractionExpansion, TheDefaultMaxOrderGivesNoWarning) {
    const ProgramResult result = interaction_expansion_run("");
    ASSERT_TRUE(result.ok()) << result.report();
    EXPECT_FALSE(contains(result.err, "MAX_ORDER")) << result.err;
}

} // namespace
