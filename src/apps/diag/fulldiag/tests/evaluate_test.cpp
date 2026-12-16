/*****************************************************************************
 *
 * ALPS Project Applications
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

// fulldiag_evaluate end to end: parameter2xml, fulldiag and fulldiag_evaluate
// (or convert2xml) run on small spin chains, and the plots are compared with a
// dense diagonalization. The target defines PARAMETER2XML, FULLDIAG,
// FULLDIAG_EVALUATE and CONVERT2XML.

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

#include "gtest/gtest.h"

#include "alps/testing/temporary_directory.hpp"

namespace {
namespace fs = std::filesystem;

std::string read_file(const fs::path& file) {
  std::ifstream in(file);
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

// Runs a command in dir; returns its exit status and its output in `output`.
int run(const fs::path& dir, const std::string& command, std::string& output) {
  const fs::path log = dir / "command.log";
  const std::string line = "cd \"" + dir.string() + "\" && " + command + " > \"" + log.string() + "\" 2>&1";
  const int status = std::system(line.c_str());
  output = read_file(log);
  return status;
}

void run_ok(const fs::path& dir, const std::string& command) {
  std::string output;
  ASSERT_EQ(run(dir, command, output), 0) << command << " failed:\n" << output;
}

// parameter2xml and fulldiag on the parameter file `name` in dir
void diagonalize(const fs::path& dir, const std::string& name, const std::string& parameters) {
  std::ofstream(dir / name) << parameters;
  ASSERT_NO_FATAL_FAILURE(run_ok(dir, "\"" PARAMETER2XML "\" " + name));
  ASSERT_NO_FATAL_FAILURE(run_ok(dir, "\"" FULLDIAG "\" " + name + ".in.xml"));
}

// The y values of each <set> of a plot file.
std::vector<std::vector<double> > plot_sets(const fs::path& file) {
  const std::string xml = read_file(file);
  std::vector<std::vector<double> > sets;
  const std::regex set("<set[^>]*>([\\s\\S]*?)</set>"), y("<y>([^<]*)</y>");
  for (std::sregex_iterator s(xml.begin(), xml.end(), set), end; s != end; ++s) {
    const std::string body = (*s)[1];
    sets.emplace_back();
    for (std::sregex_iterator v(body.begin(), body.end(), y); v != end; ++v)
      sets.back().push_back(std::stod((*v)[1]));
  }
  return sets;
}

void expect_values(const fs::path& file, std::size_t set, const std::vector<double>& expected) {
  ASSERT_TRUE(fs::exists(file)) << file << " was not written";
  const auto sets = plot_sets(file);
  ASSERT_GT(sets.size(), set) << file << ":\n" << read_file(file);
  ASSERT_EQ(sets[set].size(), expected.size()) << file << ":\n" << read_file(file);
  for (std::size_t i = 0; i < expected.size(); ++i)
    EXPECT_NEAR(sets[set][i], expected[i], 1e-6) << file << ", set " << set << ", value " << i;
}

// Heisenberg ring of 6 sites: <Sz_i Sz_i> = 1/4, and <Sz_i Sz_i+1> from a
// dense diagonalization at T = 0.5 and 1.
const std::string ring = R"(LATTICE="chain lattice"
L=6
MODEL="spin"
local_S=1/2
J=1
CONSERVED_QUANTUMNUMBERS="Sz"
MEASURE_CORRELATIONS[zz]="Sz"
MEASURE_STRUCTURE_FACTOR[Sq]="Sz"
)";

// fulldiag_evaluate crashed reading the vector measurements back, and
// convert2xml left them out (#422). Local measurements are only taken
// without translation symmetry.
void check_measurements(const std::string& name, const std::string& parameters) {
  alps::testing::TemporaryDirectory tmp;
  const fs::path& dir = tmp.path();
  ASSERT_NO_FATAL_FAILURE(diagonalize(dir, name, parameters));
  const std::string out = name + ".task1.out.xml";
  ASSERT_NO_FATAL_FAILURE(run_ok(dir, "\"" FULLDIAG_EVALUATE "\" --T_MIN 0.5 --T_MAX 1 --DELTA_T 0.5 " + out));
  expect_values(dir / (name + ".task1.measurements.zz.plot.xml"), 0, {0.25, 0.25});
  expect_values(dir / (name + ".task1.measurements.zz.plot.xml"), 1, {-0.1167611025, -0.0684605870});
  EXPECT_TRUE(fs::exists(dir / (name + ".task1.measurements.Sq.plot.xml")));
  ASSERT_NO_FATAL_FAILURE(run_ok(dir, "\"" CONVERT2XML "\" " + out));
  EXPECT_NE(read_file(dir / out).find("<VECTOR_AVERAGE name=\"zz\">"), std::string::npos)
      << "convert2xml wrote no zz values";
  if (parameters.find("MEASURE_LOCAL") != std::string::npos)
    EXPECT_TRUE(fs::exists(dir / (name + ".task1.measurements.loc.plot.xml")));
}

TEST(FulldiagEvaluate, VectorMeasurements) {
  check_measurements("ring", ring);
}

TEST(FulldiagEvaluate, VectorMeasurementsWithoutTranslationSymmetry) {
  check_measurements("ring", ring + "TRANSLATION_SYMMETRY=false\nMEASURE_LOCAL[loc]=\"Sz\"\n");
}

// XXZ chain of 6 sites run at h = 0.3
const std::string chain = R"(LATTICE="open chain lattice"
MODEL="spin"
local_S=1/2
L=6
Jz=0.7
Jxy=1
h=0.3
)";
const std::string range = " --T_MIN 0.5 --T_MAX 1.5 --DELTA_T 0.5 ";

// --H (or --h) evaluates a versus-T run at another field by shifting each
// level by -m (h - h_run) (#305). At h = 0.8 the energy per site, the
// magnetization per site and the total Energy measurement must be those of a
// dense diagonalization at h = 0.8.
TEST(FulldiagEvaluate, OtherField) {
  alps::testing::TemporaryDirectory tmp;
  const fs::path& dir = tmp.path();
  ASSERT_NO_FATAL_FAILURE(diagonalize(dir, "run", chain + "CONSERVED_QUANTUMNUMBERS=\"Sz\"\n"));
  for (const std::string option : {"--H", "--h"}) {
    SCOPED_TRACE(option);
    for (const char* plot : {"plot.energy.xml", "plot.magnetization.xml", "measurements.Energy.plot.xml"})
      fs::remove(dir / (std::string("run.task1.") + plot));
    ASSERT_NO_FATAL_FAILURE(run_ok(dir, "\"" FULLDIAG_EVALUATE "\"" + range + option + " 0.8 run.task1.out.xml"));
    expect_values(dir / "run.task1.plot.energy.xml", 0, {-0.332712690, -0.226329265, -0.166431248});
    expect_values(dir / "run.task1.plot.magnetization.xml", 0, {0.172183154, 0.134226838, 0.103863566});
    expect_values(dir / "run.task1.measurements.Energy.plot.xml", 0, {-1.996276138, -1.357975592, -0.998587487});
  }
}

// With Sz_total fixed, the run has one Sz sector, labelled by its Sz, and all
// levels shift by -Sz_total (h - h_run): the energies of that sector at h = 0.8.
TEST(FulldiagEvaluate, OtherFieldWithFixedSzTotal) {
  alps::testing::TemporaryDirectory tmp;
  const fs::path& dir = tmp.path();
  ASSERT_NO_FATAL_FAILURE(diagonalize(dir, "fixed", chain + "CONSERVED_QUANTUMNUMBERS=\"Sz\"\nSz_total=1\n"));
  ASSERT_NO_FATAL_FAILURE(run_ok(dir, "\"" FULLDIAG_EVALUATE "\"" + range + "--H 0.8 fixed.task1.out.xml"));
  expect_values(dir / "fixed.task1.plot.energy.xml", 0, {-0.363911803, -0.274882453, -0.232846644});
  expect_values(dir / "fixed.task1.plot.magnetization.xml", 0, {1. / 6, 1. / 6, 1. / 6});
  expect_values(dir / "fixed.task1.measurements.Energy.plot.xml", 0, {-2.183470818, -1.649294718, -1.397079864});
}

// Without Sz labelling the sectors the shift is impossible and is refused,
// while evaluating at the run's own field still works.
TEST(FulldiagEvaluate, OtherFieldNeedsSzSectors) {
  alps::testing::TemporaryDirectory tmp;
  const fs::path& dir = tmp.path();
  ASSERT_NO_FATAL_FAILURE(diagonalize(dir, "noqn", chain));
  ASSERT_NO_FATAL_FAILURE(run_ok(dir, "\"" FULLDIAG_EVALUATE "\"" + range + "noqn.task1.out.xml"));
  std::string output;
  EXPECT_NE(run(dir, "\"" FULLDIAG_EVALUATE "\"" + range + "--H 0.8 noqn.task1.out.xml", output), 0);
  EXPECT_NE(output.find("Add Sz to CONSERVED_QUANTUMNUMBERS"), std::string::npos) << output;
}
}  // namespace
