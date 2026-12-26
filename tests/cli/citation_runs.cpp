// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// The recommended-citation notices of the programs, serial or under MPI
// (citation_test.hpp). The target defines CITATION_PROGRAMS, "name,path,
// component" of each program, separated by '|', and LOOP_EXECUTABLE and
// DMFT_EXECUTABLE when they are built. Under MPI only the information
// options run.

#include <cctype>
#include <filesystem>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "gtest/gtest.h"

#include "alps/testing/program.hpp"
#include "alps/testing/temporary_directory.hpp"

#include "citation_test.hpp"

namespace {
using namespace citation_test;

struct Program {
    std::string name, path, component;
};

std::vector<Program> programs() {
    std::vector<Program> list;
    for (const auto& entry : split(CITATION_PROGRAMS, '|')) {
        const auto fields = split(entry, ',');
        list.push_back({fields.at(0), fields.at(1), fields.at(2)});
    }
    return list;
}

class CitationCli : public ::testing::TestWithParam<Program> {};

// The information options answer without simulation files and create none.
TEST_P(CitationCli, InformationOptions) {
    const Program& program = GetParam();
    const std::string expected = catalog(program.component).details;
    for (const bool disabled : {false, true})
        for (const std::string argument : {"--help", "-h", "--license", "-l", "--citations"})
            for (const bool mpi_flag : {false, true}) {
                std::vector<std::string> command = {program.path, argument};
                if (mpi_flag)
                    command.push_back("--mpi");
                SCOPED_TRACE(argument + (mpi_flag ? " --mpi" : "") + (disabled ? ", ALPS_NO_CITATIONS=1" : ""));
                alps::testing::TemporaryDirectory work;
                const ProgramResult result = run(work.path(), command, disabled);
                EXPECT_TRUE(fs::is_empty(work.path())) << "the information query created files";
                ASSERT_TRUE(result.ok()) << result.report();
                if (argument == "--citations") {
                    EXPECT_EQ(result.out, expected) << "expected exactly the catalog notice";
                } else {
                    EXPECT_EQ(count(result.out, "Recommended citations for "), 0u) << result.out;
                    if (argument == "--help" || argument == "-h")
                        EXPECT_EQ(count(result.out, "Information options (no simulation input required):"), 1u)
                            << result.out;
                    else
                        EXPECT_EQ(count(result.out, "Licensed under the MIT License"), 1u) << result.out;
                }
            }
}

// Ambiguous queries fail before opening input or printing citations.
TEST_P(CitationCli, AmbiguousQueriesFail) {
    for (const std::vector<std::string> arguments :
         {std::vector<std::string>{"--help", "--citations"}, std::vector<std::string>{"--citations", "missing.in.h5"}}) {
        std::vector<std::string> command = {GetParam().path};
        command.insert(command.end(), arguments.begin(), arguments.end());
        SCOPED_TRACE(arguments[0] + " " + arguments[1]);
        alps::testing::TemporaryDirectory work;
        const ProgramResult result = run(work.path(), command, false);
        EXPECT_TRUE(fs::is_empty(work.path()));
        EXPECT_FALSE(result.ok()) << result.report();
        EXPECT_EQ(count(result.out, "Recommended citations for "), 0u) << result.out;
        EXPECT_NE(result.err.find("without calculation arguments"), std::string::npos) << result.err;
    }
}

INSTANTIATE_TEST_SUITE_P(Programs, CitationCli, ::testing::ValuesIn(programs()), [](const auto& info) {
    std::string name = info.param.name;
    for (char& c : name)
        if (!std::isalnum(static_cast<unsigned char>(c)))
            c = '_';
    return name;
});

#if defined(LOOP_EXECUTABLE) && !defined(CITATION_MPIEXEC)
// A tiny real looper run: two stdin tasks share one startup notice.
TEST(CitationStartup, TwoTasksShareOneNotice) {
    const std::string expected = catalog("looper").text;
    const fs::path xml = alps::testing::xml_path();
    const std::string parameters = "LATTICE_LIBRARY=\"" + (xml / "lattices.xml").string() + "\"\nMODEL_LIBRARY=\"" +
                                   (xml / "models.xml").string() +
                                   "\"\nLATTICE=\"chain lattice\"\nMODEL=\"spin\"\nlocal_S=1/2\nL=4\nJ=1\n"
                                   "THERMALIZATION=2\nSWEEPS=8\nSEED=17\nALGORITHM=\"loop\"\n{T=1;}\n{T=2;}\n";
    std::string numerical_stdout;
    for (const bool disabled : {false, true}) {
        SCOPED_TRACE(disabled ? "ALPS_NO_CITATIONS=1" : "with the notice");
        alps::testing::TemporaryDirectory work;
        const ProgramResult result = run(work.path(), {LOOP_EXECUTABLE}, disabled, parameters);
        ASSERT_TRUE(result.ok()) << result.report();
        const std::size_t n = disabled ? 0 : 1;
        EXPECT_EQ(count(result.err, expected), n) << result.err;
        EXPECT_EQ(count(result.err, "Recommended citations for "), n) << result.err;
        EXPECT_NE(result.err.find("copyright (c)"), std::string::npos) << result.err;
        EXPECT_NE(result.err.find("Licensed under the MIT License."), std::string::npos) << result.err;
        EXPECT_EQ(count(result.out, "Recommended citations for "), 0u) << result.out;
        EXPECT_EQ(result.out.rfind("[input parameters]", 0), 0u) << result.out;
        EXPECT_EQ(count(result.out, "[results]"), 2u) << result.out;
        if (disabled)
            EXPECT_EQ(result.out, numerical_stdout);
        else
            numerical_stdout = result.out;
    }
}
#endif

#if defined(DMFT_EXECUTABLE) && !defined(CITATION_MPIEXEC)
ProgramResult dmft(const std::string& parameters, bool disabled) {
    alps::testing::TemporaryDirectory work;
    alps::testing::write_file(work.path() / "parameters", parameters);
    return run(work.path(), {DMFT_EXECUTABLE, "parameters"}, disabled);
}

// The notices of dmft and of the built-in solver it selects. A missing initial
// Green function ends each run deterministically after the solver is
// selected, independent of Monte Carlo convergence.
TEST(CitationDmft, BuiltInSolversAddTheirNotice) {
    for (const auto& [solver, component, own] :
         {std::tuple<std::string, std::string, std::string>{"Hirsch-Fye", "hirschfye", "TOLERANCE=0.0001"},
          {"Interaction Expansion", "interaction", "ALPHA=-0.01"}})
        for (const bool disabled : {false, true}) {
            SCOPED_TRACE(solver + (disabled ? ", ALPS_NO_CITATIONS=1" : ""));
            const ProgramResult result = dmft(
                "SOLVER=\"" + solver + "\"\nOMEGA_LOOP=1\nN=8\nNMATSUBARA=8\nBETA=1\nU=1\nMU=0\nH=0\nFLAVORS=2\n"
                "SITES=1\nCONVERGED=0.01\nSYMMETRIZATION=true\nt=0.5\nSWEEPS=1\nTHERMALIZATION=0\n" + own +
                "\nG0TAU_INPUT=\"missing-green-function\"\nG0OMEGA_INPUT=\"missing-green-function\"\n", disabled);
            EXPECT_FALSE(result.ok()) << result.report();
            EXPECT_NE(result.err.find("could not open inital G0 file"), std::string::npos) << result.report();
            for (const std::string key : {std::string("dmft"), component})
                EXPECT_EQ(count(result.out, catalog(key).text), disabled ? 0u : 1u) << key << "\n" << result.out;
            EXPECT_EQ(count(result.out, "Recommended citations for "), disabled ? 0u : 2u) << result.out;
        }
}

// Both built-in solvers read G0 in Matsubara frequencies only; the
// imaginary-time loop rejects them before any notice or computation.
TEST(CitationDmft, BuiltInSolversNeedTheMatsubaraLoop) {
    for (const std::string solver : {"Hirsch-Fye", "Interaction Expansion", "hirschfye", "interaction"}) {
        const ProgramResult result = dmft("SOLVER=\"" + solver + "\"\nOMEGA_LOOP=0\nN=8\nNMATSUBARA=8\nBETA=1\nMU=0\n"
                                          "CONVERGED=0.01\nSYMMETRIZATION=true\nt=0.5\n", false);
        EXPECT_FALSE(result.ok()) << solver << ": " << result.report();
        EXPECT_NE(result.err.find("needs the Matsubara loop; set OMEGA_LOOP = 1"), std::string::npos)
            << solver << ": " << result.report();
    }
}

// dmft refuses ATOMIC in both loops, for any solver, before any computation
// (#347). The missing G0 file stops a run that accepted ATOMIC before any
// QMC. The ATOMIC message is all dmft reports: a warning followed by a later
// error is not a refusal.
TEST(CitationDmft, AtomicIsRefused) {
    for (const auto& [solver, omega] : {std::pair<std::string, int>{"Interaction Expansion", 1}, {"hybridization", 0}})
        for (const int value : {0, 1}) {
            const ProgramResult result =
                dmft("SOLVER=\"" + solver + "\"\nOMEGA_LOOP=" + std::to_string(omega) + "\nN=8\nBETA=1\nATOMIC=" +
                     std::to_string(value) + "\nG0OMEGA_INPUT=\"missing-green-function\"\n"
                     "G0TAU_INPUT=\"missing-green-function\"\n", false);
            EXPECT_FALSE(result.ok()) << solver << ": " << result.report();
            std::string error = result.err;
            error.erase(0, error.find_first_not_of(" \t\r\n"));
            error.erase(error.find_last_not_of(" \t\r\n") + 1);
            EXPECT_EQ(error.rfind("dmft no longer supports ATOMIC", 0), 0u) << solver << ": " << result.report();
            EXPECT_EQ(error.find('\n'), std::string::npos) << solver << ": " << result.report();
        }
}
#endif

} // namespace
