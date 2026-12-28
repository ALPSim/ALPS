// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// p2h5 writes one parameter set and refuses other input with a message. The
// target defines P2H5_EXECUTABLE.

#include <filesystem>
#include <string>
#include <utility>

#include "gtest/gtest.h"

#include "alps/testing/program.hpp"
#include "alps/testing/temporary_directory.hpp"

namespace {
using alps::testing::ProgramResult;
using alps::testing::run_program;

ProgramResult p2h5(const std::string& input, const std::filesystem::path& output) {
    return run_program({P2H5_EXECUTABLE, output.string()}, {{}, input});
}

TEST(P2h5Cli, WritesOneParameterSet) {
    alps::testing::TemporaryDirectory work;
    const auto output = work.path() / "parms.h5";
    const ProgramResult result = p2h5("U = 3\nSOLVER = \"hybridization\"\n", output);
    EXPECT_TRUE(result.ok()) << result.report();
    EXPECT_TRUE(std::filesystem::exists(output));
}

TEST(P2h5Cli, RefusesSeveralRunsAndNamesParameter2hdf5) {
    alps::testing::TemporaryDirectory work;
    const auto output = work.path() / "parms.h5";
    for (const auto& [input, runs] : {std::pair<std::string, std::string>{"L = 4\n{ T = 1 }\n", "1 run"},
                                      {"L = 4\n{ T = 1 }\n{ T = 2 }\n", "2 runs"}}) {
        const ProgramResult result = p2h5(input, output);
        EXPECT_FALSE(result.ok()) << result.report();
        EXPECT_NE(result.err.find(runs), std::string::npos) << result.err;
        EXPECT_NE(result.err.find("parameter2hdf5"), std::string::npos) << result.err;
        EXPECT_FALSE(std::filesystem::exists(output));
    }
}

TEST(P2h5Cli, ASyntaxErrorIsReportedAsP2h5s) {
    alps::testing::TemporaryDirectory work;
    const ProgramResult result = p2h5("U = = 3\n", work.path() / "parms.h5");
    EXPECT_FALSE(result.ok()) << result.report();
    EXPECT_EQ(result.err.rfind("p2h5: ", 0), 0u) << result.err;
}

TEST(P2h5Cli, WithoutAnOutputFileItPrintsTheUsage) {
    const ProgramResult result = run_program({P2H5_EXECUTABLE});
    EXPECT_FALSE(result.ok()) << result.report();
    EXPECT_NE(result.err.find("usage"), std::string::npos) << result.err;
}

} // namespace
