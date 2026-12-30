// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT
#include <gtest/gtest.h>

#include "alps/testing/temporary_directory.hpp"
#include "dmrg_run.hpp"

using namespace dmrg_test;

// Two tasks with scratch directories of their own remove their files there
// and leave other files alone.
TEST(DmrgScratch, TasksRemoveOnlyTheirOwnFiles)
{
  alps::testing::TemporaryDirectory work;
  const fs::path dir = work.path();
  std::string parameters = R"(LATTICE="open chain lattice"
MODEL="spin"
CONSERVED_QUANTUMNUMBERS="N,Sz"
Sz_total=0
L=8
J=1
SWEEPS=2
NUMBER_EIGENVALUES=1
MAXSTATES=20
CHECKPOINT=0
)";
  for (const std::string task : {"1", "2"}) {
    const fs::path scratch = dir / ("scratch" + task);
    fs::create_directory(scratch);
    write(scratch / "block_ALPS_unrelated", "keep me");
    parameters += "{ TEMP_DIRECTORY=\"" + scratch.string() + "\"; }\n";
  }
  prepare(dir, "parameters", parameters);
  const Outcome run = dmrg(dir, "parameters");
  ASSERT_TRUE(run.ok()) << run.output;

  for (const std::string task : {"1", "2"}) {
    SCOPED_TRACE("task " + task);
    EXPECT_TRUE(fs::exists(dir / ("parameters.task" + task + ".out.xml")));
    const fs::path scratch = dir / ("scratch" + task);
    std::vector<std::string> remaining;
    for (const auto& entry : fs::directory_iterator(scratch))
      remaining.push_back(entry.path().filename().string());
    EXPECT_EQ(remaining, std::vector<std::string>{"block_ALPS_unrelated"});
    EXPECT_EQ(read(scratch / "block_ALPS_unrelated"), "keep me");
  }
}
