// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// Runs of alps2fcidump on the parameter files of this directory: terms that
// the compared sectors do not show, and terms that leave ALPS's sectors
// (issue #607). The target defines ALPS2FCIDUMP_EXECUTABLE and FCIDUMP_TESTS,
// this directory.

#include <filesystem>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "gtest/gtest.h"

#include "alps/testing/program.hpp"
#include "alps/testing/temporary_directory.hpp"

namespace {
namespace fs = std::filesystem;

alps::testing::ProgramResult alps2fcidump(std::vector<std::string> options, const std::string& parameters,
                                          const fs::path& file) {
    options.insert(options.begin(), ALPS2FCIDUMP_EXECUTABLE);
    options.push_back(parameters);
    options.push_back(file.string());
    return alps::testing::run_program(options, {FCIDUMP_TESTS});
}

// The export fails with the message and writes no file.
void expect_refused(const std::vector<std::string>& options, const std::string& parameters,
                    const std::string& message) {
    alps::testing::TemporaryDirectory work;
    const auto result = alps2fcidump(options, parameters, work.path() / "FCIDUMP");
    EXPECT_FALSE(result.ok()) << result.report();
    EXPECT_NE(result.err.find(message), std::string::npos) << result.report();
    EXPECT_TRUE(fs::is_empty(work.path())) << "a refused export left a file";
}
}  // namespace

// The sectors with up to four electrons do not show a term on five.
TEST(Alps2Fcidump, RefusesNSiteTermBeyondTheCheckedSectors) {
    expect_refused({}, "five_body.par", "acts on 5 electrons at once");
    expect_refused({"--general"}, "five_body.par", "acts on 5 electrons at once");
}

// The user did not fix Nup and Ndown; the tool did.
TEST(Alps2Fcidump, SpinFlipInASpinConservingBasisNamesTheBasisToUse) {
    expect_refused({"--general"}, "transverse_field.par", "a BASIS that fixes N alone");
}

// Hopping of a down electron between sites 1 and 3 of a three-site term acts
// on one electron, whatever else is on its sites, so --check 2 accepts it.
TEST(Alps2Fcidump, NSiteTermCountsElectronsNotSites) {
    alps::testing::TemporaryDirectory work;
    const fs::path file = work.path() / "FCIDUMP";
    const auto result = alps2fcidump({"--general", "--check", "2"}, "nsite_hopping.par", file);
    ASSERT_TRUE(result.ok()) << result.report();

    const std::string text = alps::testing::read_file(file);
    const std::size_t end = text.find("&END");
    ASSERT_NE(end, std::string::npos) << text;
    std::istringstream lines(text.substr(end + 4));
    std::map<std::vector<int>, double> integrals;
    double value;
    std::vector<int> index(4);
    while (lines >> value >> index[0] >> index[1] >> index[2] >> index[3])
        integrals[index] = value;
    // spin orbitals 2 and 6 are the down orbitals of sites 1 and 3
    const std::map<std::vector<int>, double> expected = {{{2, 6, 0, 0}, -1.}, {{6, 2, 0, 0}, -1.}};
    EXPECT_EQ(integrals, expected) << text;
}
