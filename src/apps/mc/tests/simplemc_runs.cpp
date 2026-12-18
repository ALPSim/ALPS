// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// simplemc averages of open classical spin chains agree with the exact ones.
// The target defines SIMPLEMC_EXECUTABLE and PARAMETER2XML_EXECUTABLE.

#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "gtest/gtest.h"

#include "alps/testing/mc_hypothesis.hpp"
#include "alps/testing/program.hpp"
#include "alps/testing/temporary_directory.hpp"

#include "classical_chain.hpp"

namespace {
using alps::testing::ProgramResult;

// Each case is an open chain of L = 8 classical spins with H = -J sum s_i.s_j
// at T = 1, ferromagnetic and antiferromagnetic, for the Ising, XY and
// Heisenberg algorithms. Every average is compared with its exact value in
// units of its own error bar; all comparisons share one level.
TEST(SimplemcExact, OpenChains) {
    const int length = 8;
    const double temperature = 1;
    // algorithm, model, the average of one spin component and the number of components
    const std::vector<std::tuple<std::string, std::string, std::string, int>> models = {
        {"ising", "Ising", "Magnetization Density^2", 1},
        {"xy", "XY", "Magnetization Density X^2", 2},
        {"heisenberg", "Heisenberg", "Magnetization Density Z^2", 3}};
    std::string tasks;
    std::vector<std::pair<std::string, std::map<std::string, double>>> cases;
    int size = 0;
    for (const auto& [algorithm, model, component, n] : models)
        for (const int coupling : {1, -1}) {
            const std::string seed = std::to_string(4801 + cases.size());
            tasks += "{ ALGORITHM=\"" + algorithm + "\"; J=" + std::to_string(coupling) + "; SEED=" + seed + " }\n";
            const double k = coupling / temperature;
            const double m2 = classical_chain::magnetization_squared(model, k, length);
            std::map<std::string, double> exact = {
                {"Energy Density", classical_chain::energy_density(model, k, coupling, length)},
                {"Specific Heat", classical_chain::specific_heat(model, k, length)},
                {"Magnetization Density^2", m2}};
            if (n > 1)
                exact[component] = m2 / n;  // each component carries 1/n of <M^2>
            size += int(exact.size());
            cases.emplace_back(model + " J=" + std::to_string(coupling) + " (SEED=" + seed + ")", exact);
        }
    alps::testing::TemporaryDirectory work;
    alps::testing::write_file(work.path() / "parm", "LATTICE=\"open chain lattice\"\nL=8\nT=1.0\n"
                                                    "THERMALIZATION=10000\nSWEEPS=1000000\n" + tasks);
    for (const std::vector<std::string>& command :
         {std::vector<std::string>{PARAMETER2XML_EXECUTABLE, "parm"},
          std::vector<std::string>{SIMPLEMC_EXECUTABLE, "--write-xml", "parm.in.xml"}}) {
        const ProgramResult result =
            alps::testing::run_program(command, {work.path(), "", {{"ALPS_NO_CITATIONS", "1"}}});
        ASSERT_TRUE(result.ok()) << command.front() << ": " << result.report();
    }
    mc_hypothesis::family family(size);
    for (std::size_t i = 0; i < cases.size(); ++i)
        family.expect(cases[i].first,
                      mc_hypothesis::read_averages(work.path() / ("parm.task" + std::to_string(i + 1) + ".out.xml")),
                      cases[i].second);
}

} // namespace
