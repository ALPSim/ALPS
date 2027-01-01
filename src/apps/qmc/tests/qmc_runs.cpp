// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// Runs of the quantum Monte Carlo programs on inputs they once got wrong:
// dirloop_sse's growing cutoff, the models qwl refuses, and parameters loop
// and worm cannot honour. The target defines PARAMETER2XML_EXECUTABLE,
// CONVERT2XML_EXECUTABLE, and LOOP_EXECUTABLE, DIRLOOP_SSE_EXECUTABLE,
// WORM_EXECUTABLE, QWL_EXECUTABLE and QWL_EVALUATE_EXECUTABLE for the
// programs that are built.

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

// Runs command in dir, without the citation notice.
ProgramResult run(const fs::path& dir, const std::vector<std::string>& command) {
    return alps::testing::run_program(command, {dir, "", {{"ALPS_NO_CITATIONS", "1"}}});
}

// Writes the parameter file dir/name and converts it to dir/name.in.xml.
void prepare(const fs::path& dir, const std::string& name, const std::string& parameters) {
    alps::testing::write_file(dir / name, parameters);
    const ProgramResult convert = run(dir, {PARAMETER2XML_EXECUTABLE, name});
    ASSERT_TRUE(convert.ok()) << "parameter2xml " << name << ": " << convert.report();
}

#ifdef DIRLOOP_SSE_EXECUTABLE
// A short thermalisation leaves the cutoff too small for the measurement
// sweeps. The run used to stop with "nnonzero reached the maximum value"; it
// now has to finish and still reproduce the exact energy and specific heat.
// The specific heat, C = <n^2> - <n>^2 - <n>, depends on the tail of the
// expansion order that a fixed cutoff truncates. The reference is exact
// diagonalisation of the S=1/2 Heisenberg ring with L=8 at T=0.5.
TEST(DirloopSseCutoff, GrowsWhenTheExpansionOrderNearsIt) {
    alps::testing::TemporaryDirectory work;
    alps::testing::write_file(work.path() / "task.in.xml",
                              "<SIMULATION><PARAMETERS><PARAMETER name=\"LATTICE\">chain lattice</PARAMETER>"
                              "<PARAMETER name=\"MODEL\">spin</PARAMETER><PARAMETER name=\"local_S\">1/2</PARAMETER>"
                              "<PARAMETER name=\"J\">1</PARAMETER><PARAMETER name=\"L\">8</PARAMETER>"
                              "<PARAMETER name=\"T\">0.5</PARAMETER><PARAMETER name=\"THERMALIZATION\">20</PARAMETER>"
                              "<PARAMETER name=\"SWEEPS\">50000</PARAMETER><PARAMETER name=\"SEED\">1</PARAMETER>"
                              "</PARAMETERS></SIMULATION>");
    alps::testing::write_file(work.path() / "job.in.xml",
                              "<JOB><OUTPUT file=\"job.out.xml\"/><TASK status=\"new\"><INPUT file=\"task.in.xml\"/>"
                              "<OUTPUT file=\"task.out.xml\"/></TASK></JOB>");
    const ProgramResult result =
        run(work.path(), {DIRLOOP_SSE_EXECUTABLE, "--Tmin", "1", "--Tmax", "1", "--write-xml", "job.in.xml"});
    ASSERT_TRUE(result.ok()) << result.report();
    // The means of every scalar average in the file, the last one of each name.
    const std::string xml = alps::testing::read_file(work.path() / "task.out.xml");
    std::map<std::string, double> means;
    const std::string begin = "<SCALAR_AVERAGE name=\"";
    for (std::size_t at = xml.find(begin); at != std::string::npos; at = xml.find(begin, at + 1)) {
        const std::size_t name = at + begin.size(), mean = xml.find("<MEAN", at);
        means[xml.substr(name, xml.find('"', name) - name)] = std::stod(xml.substr(xml.find('>', mean) + 1));
    }
    ASSERT_TRUE(means.count("Energy Density") && means.count("n") && means.count("n^2")) << xml;
    const double energy = means["Energy Density"];
    const double specific_heat = means["n^2"] - means["n"] * means["n"] - means["n"];
    EXPECT_NEAR(energy, -0.343209, 0.006);       // seed-to-seed spread 0.0017
    EXPECT_NEAR(specific_heat, 2.90657, 0.35);  // whole ring, beta^2 (<H^2> - <H>^2); spread 0.098
}
#endif

#if defined(QWL_EXECUTABLE) && defined(QWL_EVALUATE_EXECUTABLE)
// qwl reads only one matrix element of each bond and builds a Heisenberg
// coupling from it, has no site terms, and samples |weights|. It used to give
// the plain Heisenberg result for an XXZ coupling, ignore a field, and be
// about 20 error bars off on a frustrated ring, all with exit status 0
// (#387). With J = 0 it never finished (the test's timeout catches that), and
// on a single site it crashed. These inputs now stop with an error that names
// the reason. Models qwl does simulate, a ferromagnet and a ladder with
// couplings of both signs, still run.
const std::string ring = "LATTICE=\"chain lattice\"\nMODEL=\"spin\"\nL=4\nJ=1\nSEED=1234\n";

std::string replaced(std::string text, const std::string& from, const std::string& to) {
    return text.replace(text.find(from), from.size(), to);
}

ProgramResult qwl(const fs::path& dir, const std::string& parameters) {
    prepare(dir, "parm", parameters);
    return run(dir, {QWL_EXECUTABLE, "--Tmin", "1", "--Tmax", "1", "parm.in.xml"});
}

TEST(QwlSupportedModels, RefusesWhatItCannotSimulate) {
    const std::vector<std::pair<std::string, std::string>> refused = {
        {ring + "Jz=1\nJxy=0.3\nCUTOFF=60\n", "only the Heisenberg model J S_i.S_j"},
        {ring + "h=1\nCUTOFF=60\n", "without site terms"},
        {replaced(ring, "L=4", "L=3") + "CUTOFF=60\n", "frustrated model"},
        {replaced(ring, "J=1", "J=0") + "CUTOFF=60\n", "nonzero coupling"},
        {replaced(ring, "L=4", "L=1") + "CUTOFF=60\n", "nonzero coupling"}};
    for (const auto& [parameters, message] : refused) {
        alps::testing::TemporaryDirectory work;
        const ProgramResult result = qwl(work.path(), parameters);
        EXPECT_FALSE(result.ok()) << parameters << result.report();
        EXPECT_TRUE(result.says(message)) << parameters << "expected '" << message << "': " << result.report();
    }
}

TEST(QwlSupportedModels, RunsAFerromagnetAndALadderWithCouplingsOfBothSigns) {
    for (const std::string parameters :
         {replaced(replaced(ring, "L=4", "L=3"), "J=1", "J=-1") + "CUTOFF=60\n",
          std::string("LATTICE=\"ladder\"\nMODEL=\"spin\"\nL=4\nJ0=1\nJ1=-0.5\nSEED=1234\nCUTOFF=60\n")}) {
        alps::testing::TemporaryDirectory work;
        const ProgramResult result = qwl(work.path(), parameters);
        EXPECT_TRUE(result.ok()) << parameters << result.report();
    }
}

// x is the coordinate of a bond on a lattice with inhomogeneous bonds. qwl
// could not evaluate it. The couplings of this open chain of four sites are
// 0.5, 1.5 and 2.5; the reference is exact diagonalisation at T = 1. The
// seed-to-seed spread is about 0.007.
TEST(QwlSupportedModels, CouplingsFollowTheCoordinateOfTheBond) {
    alps::testing::TemporaryDirectory work;
    alps::testing::write_file(work.path() / "bonds.xml", R"(<LATTICES>
<LATTICEGRAPH name="bond chain">
  <FINITELATTICE>
    <LATTICE dimension="1"><BASIS><VECTOR>1</VECTOR></BASIS></LATTICE>
    <EXTENT dimension="1" size="4"/>
    <BOUNDARY type="open"/>
  </FINITELATTICE>
  <UNITCELL dimension="1">
    <VERTEX/>
    <EDGE><SOURCE vertex="1" offset="0"/><TARGET vertex="1" offset="1"/></EDGE>
  </UNITCELL>
  <INHOMOGENEOUS><EDGE/></INHOMOGENEOUS>
</LATTICEGRAPH>
</LATTICES>)");
    const ProgramResult result = qwl(work.path(), "LATTICE_LIBRARY=\"bonds.xml\"\nLATTICE=\"bond chain\"\n"
                                                  "MODEL=\"spin\"\nJ=\"x\"\nSEED=1\nCUTOFF=100\n");
    ASSERT_TRUE(result.ok()) << result.report();
    const ProgramResult evaluate = run(work.path(), {QWL_EVALUATE_EXECUTABLE, "--T_MIN", "1", "--T_MAX", "1",
                                                     "--DELTA_T", "1", "parm.task1.out.xml"});
    ASSERT_TRUE(evaluate.ok()) << evaluate.report();
    const std::string plot = alps::testing::read_file(work.path() / "parm.task1.plot.energy.xml");
    const std::size_t energy = plot.find("<y>");
    ASSERT_NE(energy, std::string::npos) << plot;
    EXPECT_NEAR(std::stod(plot.substr(energy + 3)), -0.424236, 0.035);
}

// On a lattice with inhomogeneous sites, qwl looks up the terms by the type of
// the site, not its number, and still refuses a site term.
TEST(QwlSupportedModels, InhomogeneousSites) {
    const std::string chain = replaced(ring, "chain lattice", "inhomogeneous chain lattice") + "CUTOFF=60\n";
    alps::testing::TemporaryDirectory work;
    const ProgramResult result = qwl(work.path(), chain);
    EXPECT_TRUE(result.ok()) << result.report();
    alps::testing::TemporaryDirectory other;
    const ProgramResult refused = qwl(other.path(), chain + "h=\"x\"\n");
    EXPECT_FALSE(refused.ok()) << refused.report();
    EXPECT_TRUE(refused.says("without site terms")) << refused.report();
}

// The coefficients stop at the expansion order CUTOFF. With CUTOFF=16 the
// 4-site Heisenberg ring at T = 0.5 still has weight at the highest order,
// and qwl_evaluate says so; with CUTOFF=60 it does not.
TEST(QwlSupportedModels, QwlEvaluateWarnsBelowTheCutoff) {
    for (const auto& [cutoff, warns] : {std::pair<int, bool>{16, true}, {60, false}}) {
        alps::testing::TemporaryDirectory work;
        const ProgramResult result = qwl(work.path(), ring + "CUTOFF=" + std::to_string(cutoff) + "\n");
        ASSERT_TRUE(result.ok()) << "CUTOFF=" << cutoff << ": " << result.report();
        const ProgramResult evaluate = run(work.path(), {QWL_EVALUATE_EXECUTABLE, "--T_MIN", "0.5", "--T_MAX", "1",
                                                         "--DELTA_T", "0.5", "parm.task1.out.xml"});
        EXPECT_TRUE(evaluate.ok()) << "CUTOFF=" << cutoff << ": " << evaluate.report();
        EXPECT_EQ(evaluate.says("expansion order reaches"), warns) << "CUTOFF=" << cutoff << ": " << evaluate.report();
    }
}
#endif

#ifdef LOOP_EXECUTABLE
// loop has no estimator for the Green's function. A task that asks for it
// stops with an error that names the parameter, before the run (#420).
TEST(LoopRefusedParameters, GreenFunction) {
    alps::testing::TemporaryDirectory work;
    prepare(work.path(), "chain", "ALGORITHM=\"loop\"\nLATTICE=\"chain lattice\"\nL=4\nMODEL=\"spin\"\n"
                                  "local_S=1/2\nJ=1\nT=1\nTHERMALIZATION=100\nSWEEPS=500\n"
                                  "MEASURE[Green Function]=true\n");
    const ProgramResult result = run(work.path(), {LOOP_EXECUTABLE, "chain.in.xml"});
    EXPECT_FALSE(result.ok()) << result.report();
    EXPECT_TRUE(result.says("MEASURE[Green Function] is not available in the loop application")) << result.report();
}
#endif

#ifdef WORM_EXECUTABLE
// Parameters the worm cannot honour stop the task with an error that names
// them, instead of a result that silently ignores them:
// - MEASURE[Green Function]: the worm has no estimator for it (it reported zeros).
// - MEASURE[Site Compressibility]: neither has it one for this.
// - MIN_NUMBER, MAX_NUMBER: read but never used (#386).
// - NONLOCAL=0 with a diagonal bond term: gave the result for V=0 (#616).
TEST(WormRefusedParameters, NameWhatTheyCannotHonour) {
    const std::vector<std::pair<std::string, std::string>> refused = {
        {"MEASURE[Green Function]=true", "MEASURE[Green Function] is not available in the worm application"},
        {"MEASURE[Site Compressibility]=true",
         "MEASURE[Site Compressibility] is not available in the worm application"},
        {"MIN_NUMBER=1", "MIN_NUMBER and MAX_NUMBER have no effect"},
        {"MAX_NUMBER=2", "MIN_NUMBER and MAX_NUMBER have no effect"},
        {"V=1\nNONLOCAL=0", "NONLOCAL=0 ignores diagonal bond terms"}};
    for (const auto& [line, message] : refused) {
        alps::testing::TemporaryDirectory work;
        prepare(work.path(), "parm", "LATTICE=\"chain lattice\"\nL=4\nMODEL=\"hardcore boson\"\nt=1\nmu=0.2\nT=1\n"
                                     "THERMALIZATION=100\nSWEEPS=500\n" + line + "\n");
        const ProgramResult result = run(work.path(), {WORM_EXECUTABLE, "--Tmin", "1", "parm.in.xml"});
        EXPECT_FALSE(result.ok()) << line << ": " << result.report();
        EXPECT_TRUE(result.says(message)) << line << ": " << result.report();
    }
}

// A <GRAPH> lattice has no periodic lattice directions to count winding
// numbers along. The worm runs anyway, says that it skips the winding numbers
// and the stiffness, and produces the other results.
TEST(WormGraphLattice, RunsWithoutWindingNumbers) {
    alps::testing::TemporaryDirectory work;
    alps::testing::write_file(work.path() / "lattices.xml", R"(<LATTICES>
<GRAPH name="triangle" vertices="3">
  <EDGE type="0" source="1" target="2"/>
  <EDGE type="0" source="2" target="3"/>
  <EDGE type="0" source="3" target="1"/>
</GRAPH>
</LATTICES>
)");
    prepare(work.path(), "triangle", "LATTICE_LIBRARY=\"lattices.xml\"\nLATTICE=\"triangle\"\n"
                                     "MODEL=\"boson Hubbard\"\nt=1\nU=4\nmu=1\nNmax=2\nT=0.5\n"
                                     "THERMALIZATION=100\nSWEEPS=500\nSEED=7\n");
    const ProgramResult result = run(work.path(), {WORM_EXECUTABLE, "--Tmin", "1", "triangle.in.xml"});
    ASSERT_TRUE(result.ok()) << result.report();
    EXPECT_TRUE(result.says("no periodic lattice directions: winding numbers and the stiffness are not measured"))
        << result.report();
    const ProgramResult convert = run(work.path(), {CONVERT2XML_EXECUTABLE, "triangle.task1.out.xml"});
    ASSERT_TRUE(convert.ok()) << convert.report();
    const std::string task = alps::testing::read_file(work.path() / "triangle.task1.out.xml");
    EXPECT_NE(task.find("name=\"Energy\""), std::string::npos) << task;
    EXPECT_EQ(task.find("Winding"), std::string::npos) << task;
    EXPECT_EQ(task.find("Stiffness"), std::string::npos) << task;
}
#endif

} // namespace
