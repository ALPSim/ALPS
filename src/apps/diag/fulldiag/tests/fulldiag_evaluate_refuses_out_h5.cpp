// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT

// fulldiag writes a task's results to task1.out.xml and task1.out.h5.
// fulldiag_evaluate reads the .out.xml file, and its usage says so. A file
// whose name does not end in .out.xml, such as the .out.h5 file, is refused
// with an error naming the file, and nothing is evaluated from it.

#include <alps/testing/temporary_directory.hpp>
#include <gtest/gtest.h>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

namespace {

namespace fs = std::filesystem;

int run(fs::path const& dir, std::string const& command, std::string const& log) {
  return std::system(("cd \"" + dir.string() + "\" && " + command + " > " + log + " 2>&1").c_str());
}

int evaluate(fs::path const& dir, std::string const& file) {
  return run(dir,
             "\"" FULLDIAG_EVALUATE_EXECUTABLE "\" --T_MIN 0.5 --T_MAX 1.0 --DELTA_T 0.5 \"" + file + "\"",
             "evaluate.log");
}

std::string read_file(fs::path const& file) {
  std::ifstream in(file);
  std::stringstream text;
  text << in.rdbuf();
  return text.str();
}

TEST(FulldiagEvaluate, RefusesFilesNotNamedOutXml) {
  alps::testing::TemporaryDirectory temporary;
  fs::path const dir = temporary.path();
  fs::copy_file(fs::path(ALPS_TEST_SOURCE_DIR) / "tests" / "spin1_chain_fulldiag", dir / "spin1_chain");
  ASSERT_EQ(run(dir, "\"" PARAMETER2XML_EXECUTABLE "\" spin1_chain", "parameter2xml.log"), 0);
  // --write-xml puts the spectrum into the .out.xml file, so a copy of it
  // evaluates on its own.
  ASSERT_EQ(run(dir, "\"" FULLDIAG_EXECUTABLE "\" --write-xml spin1_chain.in.xml", "fulldiag.log"), 0)
      << read_file(dir / "fulldiag.log");

  ASSERT_EQ(run(dir, "\"" FULLDIAG_EVALUATE_EXECUTABLE "\" --help", "help.log"), 0);
  EXPECT_NE(read_file(dir / "help.log").find(".out.xml"), std::string::npos) << read_file(dir / "help.log");

  evaluate(dir, "spin1_chain.task1.out.h5");
  std::string const log = read_file(dir / "evaluate.log");
  EXPECT_NE(log.find("Expected the .out.xml file of a task, got: spin1_chain.task1.out.h5"), std::string::npos)
      << log;

  fs::copy_file(dir / "spin1_chain.task1.out.xml", dir / ".out.xml");
  EXPECT_NE(evaluate(dir, ".out.xml"), 0);
}

} // namespace
