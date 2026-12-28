// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// Runs of fulldiag on parameter files: FCIDUMP output of several tasks, and
// MEASURE_ENERGY=false. The target defines FULLDIAG_EXECUTABLE,
// FULLDIAG_EVALUATE_EXECUTABLE, PARAMETER2XML_EXECUTABLE and
// CONVERT2XML_EXECUTABLE.

#include <filesystem>
#include <regex>
#include <sstream>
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

class FulldiagRuns : public ::testing::Test {
protected:
    // Writes the parameter file name, converts it and runs fulldiag on it.
    ProgramResult fulldiag(const std::string& name, const std::string& parameters) {
        write_file(work.path() / name, parameters);
        const ProgramResult convert = run({PARAMETER2XML_EXECUTABLE, name});
        EXPECT_TRUE(convert.ok()) << convert.report();
        return run({FULLDIAG_EXECUTABLE, name + ".in.xml"});
    }
    ProgramResult run(const std::vector<std::string>& command) { return run_program(command, {work.path()}); }
    // The integral (11|11), U of the two-site Hubbard chain, in an FCIDUMP.
    std::string u_in(const std::string& file) {
        std::istringstream lines(read_file(work.path() / file));
        static const std::regex integral("^ *(\\S+) +1 +1 +1 +1$");
        std::smatch match;
        for (std::string line; std::getline(lines, line);)
            if (std::regex_match(line, match, integral))
                return match[1];
        return "<no (11|11) in " + file + ">";
    }
    alps::testing::TemporaryDirectory work;
};

// Whether an FCIDUMP value is u.0...e+00.
bool is_u(const std::string& value, const std::string& u) {
    return std::regex_match(value, std::regex(u + "\\.0+e\\+00"));
}

const std::string hubbard_dimer = "LATTICE=\"chain lattice\"\nL=2\nMODEL=\"fermion Hubbard\"\n";

// Tasks with their own FCIDUMP each write theirs.
TEST_F(FulldiagRuns, EachTaskWritesItsOwnFcidump) {
    const ProgramResult result = fulldiag("own", hubbard_dimer + "Nup_total=1\nNdown_total=1\n"
                                                 "{ U=2; FCIDUMP=\"u2.fcidump\" }\n{ U=8; FCIDUMP=\"u8.fcidump\" }\n");
    EXPECT_TRUE(result.ok()) << result.report();
    EXPECT_PRED2(is_u, u_in("u2.fcidump"), "2");
    EXPECT_PRED2(is_u, u_in("u8.fcidump"), "8");
}

// A second task naming the same FCIDUMP cannot be created, so the scheduler
// reports it, runs the other tasks and exits non-zero. The first task's file
// is written once and never overwritten.
TEST_F(FulldiagRuns, ASharedFcidumpIsWrittenOnceAndRefusedForTheSecondTask) {
    const ProgramResult result =
        fulldiag("shared", hubbard_dimer + "Nup_total=1\nNdown_total=1\nFCIDUMP=\"shared.fcidump\"\n{ U=2 }\n{ U=8 }\n");
    EXPECT_FALSE(result.ok()) << result.report();
    const std::string output = result.out + result.err;
    EXPECT_TRUE(std::regex_search(output, std::regex("shared.fcidump is also the FCIDUMP of [^\n]*shared.task1.in.xml; "
                                                     "give each task its own FCIDUMP")))
        << output;
    std::size_t writes = 0;
    for (auto at = output.find("Wrote FCIDUMP"); at != std::string::npos; at = output.find("Wrote FCIDUMP", at + 1))
        ++writes;
    EXPECT_EQ(writes, 1u) << output;
    EXPECT_PRED2(is_u, u_in("shared.fcidump"), "2");
}

// A task that fixes only Nup_total and scans the Ndown sectors still runs.
TEST_F(FulldiagRuns, OnlyNupTotalScansTheNdownSectors) {
    const ProgramResult result = fulldiag("lone", hubbard_dimer + "CONSERVED_QUANTUMNUMBERS=\"Nup,Ndown\"\n"
                                                  "Nup_total=1\nFCIDUMP=\"lone.fcidump\"\n{ U=2 }\n");
    EXPECT_TRUE(result.ok()) << result.report();
    EXPECT_TRUE(result.says("only Nup_total is set")) << result.report();
    EXPECT_PRED2(is_u, u_in("lone.fcidump"), "2");
}

// MEASURE_ENERGY=false without custom measurements writes no per-sector
// results. The file is still readable by fulldiag_evaluate and convert2xml.
TEST_F(FulldiagRuns, WithoutMeasurementsTheOutputIsStillReadable) {
    const ProgramResult result =
        fulldiag("noenergy", "LATTICE=\"chain lattice\"\nL=6\nMODEL=\"spin\"\nJ=1\nCONSERVED_QUANTUMNUMBERS=\"Sz\"\n"
                             "T=0.5\nh=0.3\nMEASURE_ENERGY=false\n");
    ASSERT_TRUE(result.ok()) << result.report();
    const ProgramResult evaluate = run({FULLDIAG_EVALUATE_EXECUTABLE, "--T_MIN", "0.1", "--T_MAX", "1", "--DELTA_T",
                                        "0.3", "noenergy.task1.out.xml"});
    EXPECT_TRUE(evaluate.ok()) << evaluate.report();
    EXPECT_TRUE(fs::exists(work.path() / "noenergy.task1.plot.energy.xml")) << evaluate.report();
    const ProgramResult convert = run({CONVERT2XML_EXECUTABLE, "noenergy.task1.out.xml"});
    ASSERT_TRUE(convert.ok()) << convert.report();
    const std::string task = read_file(work.path() / "noenergy.task1.out.xml");
    EXPECT_NE(task.find("<EIGENVALUES"), std::string::npos) << task;
}

} // namespace
