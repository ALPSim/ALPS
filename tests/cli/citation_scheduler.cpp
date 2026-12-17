// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// The citation notices of the scheduler entry points, through the probe
// citation_runtime.cpp, serial or under MPI (citation_test.hpp). The target
// defines CITATION_RUNTIME_EXECUTABLE.

#include <string>
#include <utility>
#include <vector>

#include "gtest/gtest.h"

#include "alps/testing/temporary_directory.hpp"

#include "citation_test.hpp"

namespace {
using namespace citation_test;

// The scheduler entry points: embedded single-run startup, the parallel
// stdin scheduler, and the --citations queries, which leave MPI to an owning
// caller.
TEST(CitationRuntime, NoticesOfTheSchedulerEntryPoints) {
    const bool mpi = !launcher().empty();
    const std::vector<std::pair<std::string, std::string>> modes = {
        {"single", "spinmc"}, {"parapack", "looper"}, {"owned-query", "spinmc"}, {"single-query", "spinmc"}};
    std::string numerical_stdout;
    for (const auto& [mode, component] : modes) {
        const bool query = mode == "owned-query" || mode == "single-query";
        std::vector<std::string> command = {CITATION_RUNTIME_EXECUTABLE, mode};
        if (query)
            command.push_back("--citations");
        else if (mpi && mode == "parapack")
            command.push_back("--mpi");
        const std::string expected = query ? catalog(component).details : catalog(component).text;
        for (const bool disabled : {false, true}) {
            SCOPED_TRACE(mode + (disabled ? ", ALPS_NO_CITATIONS=1" : ""));
            alps::testing::TemporaryDirectory work;
            const ProgramResult result = run(work.path(), command, disabled, "SEED=17; {} {}");
            ASSERT_TRUE(result.ok()) << result.report();
            const std::string& notices = mode == "parapack" ? result.err : result.out;
            const std::size_t n = disabled && !query ? 0 : 1;
            EXPECT_EQ(count(notices, expected), n) << notices;
            EXPECT_EQ(count(notices, "Recommended citations for "), n) << notices;
            if (mode == "parapack") {
                EXPECT_EQ(count(result.out, "Recommended citations for "), 0u) << result.out;
                EXPECT_EQ(result.out.rfind("[input parameters]", 0), 0u) << result.out;
                EXPECT_EQ(count(result.out, "[input parameters]"), 2u) << result.out;
                if (mpi) {
                    for (int rank = 0; rank < 2; ++rank)
                        EXPECT_EQ(count(result.out, "[results " + std::to_string(rank) + "]"), 2u) << result.out;
                } else {
                    EXPECT_EQ(count(result.out, "[results]"), 2u) << result.out;
                }
                // The notice changes nothing else.
                if (disabled)
                    EXPECT_EQ(result.out, numerical_stdout);
                else
                    numerical_stdout = result.out;
            } else if (query) {
                EXPECT_EQ(result.out, expected);
            }
            if (!query) {
                EXPECT_NE(notices.find("copyright (c)"), std::string::npos) << notices;
                EXPECT_NE(notices.find("Licensed under the MIT License."), std::string::npos) << notices;
            }
        }
    }
}

} // namespace
