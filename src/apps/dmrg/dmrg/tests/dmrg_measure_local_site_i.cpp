// SPDX-License-Identifier: MIT

// MEASURE_LOCAL and MEASURE_AVERAGE take an expression on site i (or the name
// of a bond operator). dmrg refuses one that refers to another site, such as
// exchange(i,j), with a message naming these parameters.

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

#include "gtest/gtest.h"

#include "alps/testing/temporary_directory.hpp"

namespace {

std::string run_dmrg(const std::filesystem::path& dir, const std::string& measure_local) {
  std::ofstream(dir / "parm") << "LATTICE=\"open chain lattice\"\n"
                                 "MODEL=\"spin\"\n"
                                 "local_S=1/2\n"
                                 "L=4\n"
                                 "CONSERVED_QUANTUMNUMBERS=\"Sz\"\n"
                                 "Sz_total=0\n"
                                 "SWEEPS=2\n"
                                 "MAXSTATES=20\n"
                                 "MEASURE_LOCAL[x]=\""
                              << measure_local << "\"\n";
  const std::string command = "cd \"" + dir.string() + "\" && \"" PARAMETER2XML_EXECUTABLE
                              "\" parm && \"" DMRG_EXECUTABLE "\" parm.in.xml > out.txt 2> err.txt";
  std::system(command.c_str());
  std::ifstream err(dir / "err.txt");
  return std::string(std::istreambuf_iterator<char>(err), {});
}

TEST(dmrg, measure_local_refuses_expression_on_other_site) {
  alps::testing::TemporaryDirectory dir;
  const std::string error_output = run_dmrg(dir.path(), "exchange(i,j)");
  EXPECT_NE(error_output.find("MEASURE_LOCAL"), std::string::npos) << error_output;
}

} // namespace
