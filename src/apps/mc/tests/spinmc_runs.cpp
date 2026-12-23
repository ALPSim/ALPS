// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// spinmc reproduces exact results of small systems, and stops with an error
// on inputs it cannot run correctly. The target defines SPINMC_EXECUTABLE.

#include <filesystem>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "gtest/gtest.h"

#include "alps/testing/mc_hypothesis.hpp"
#include "alps/testing/program.hpp"
#include "alps/testing/temporary_directory.hpp"

#include "classical_chain.hpp"

namespace {
namespace fs = std::filesystem;
using alps::testing::ProgramResult;
using alps::testing::write_file;
using Parameters = std::vector<std::pair<std::string, std::string>>;

std::string task(const Parameters& parameters) {
    std::string text = "<SIMULATION><PARAMETERS>";
    for (const auto& [name, value] : parameters)
        text += "<PARAMETER name=\"" + name + "\">" + value + "</PARAMETER>";
    return text + "</PARAMETERS></SIMULATION>";
}

std::string job(int tasks) {
    std::string xml = "<JOB><OUTPUT file=\"job.out.xml\"/>";
    for (int i = 1; i <= tasks; ++i) {
        const std::string n = std::to_string(i);
        xml += "<TASK status=\"new\"><INPUT file=\"task" + n + ".in.xml\"/><OUTPUT file=\"task" + n +
               ".out.xml\"/></TASK>";
    }
    return xml + "</JOB>";
}

// Runs spinmc on the tasks in dir.
ProgramResult spinmc(const fs::path& dir, const std::vector<Parameters>& tasks) {
    for (std::size_t i = 0; i < tasks.size(); ++i)
        write_file(dir / ("task" + std::to_string(i + 1) + ".in.xml"), task(tasks[i]));
    write_file(dir / "job.in.xml", job(int(tasks.size())));
    return alps::testing::run_program({SPINMC_EXECUTABLE, "--Tmin", "1", "--Tmax", "1", "--write-xml", "job.in.xml"},
                                      {dir, "", {{"ALPS_NO_CITATIONS", "1"}}});
}

struct ExactCase {
    std::string name;
    Parameters parameters;
    std::map<std::string, double> exact;
};

std::string seed(const Parameters& parameters) {
    for (const auto& [name, value] : parameters)
        if (name == "SEED")
            return value;
    return "?";
}

// - Non-symmetric coupling on a Heisenberg dimer: the reference is the
//   two-sphere integral of exp(beta s1.J.s2) at T=0.7 (Gauss-Legendre in
//   cos(theta), uniform in phi). The local update used to give -0.1989.
// - Ising chain of 6 sites in a field, with the default update: the reference
//   enumerates the 64 states. The default used to be the cluster update,
//   which ignores the field and gave the h=0 magnetization 0. The same chain
//   in the opposite field has the same "Magnetization along Field"; it used
//   to come out with the opposite sign.
// - 3-state Potts models with antiferromagnetic bonds, with the default
//   update: a ring of 8 sites (transfer-matrix value) and a 4x2 ladder with
//   ferromagnetic legs and antiferromagnetic rungs (enumeration of the 3^8
//   states). The default used to be the cluster update, which never joins an
//   antiferromagnetic bond: infinite temperature (energy density 1/3) on the
//   ring and -3.54 instead of -4.68 on the ladder.
// - J' sets the second bond type, as in the model library's spin model: J'=0
//   on the anisotropic square lattice leaves four independent Ising rings of
//   4 sites, E = -4 N (t + t^3) / (1 + t^4) with t = tanh(J/T). J' used to be
//   ignored.
// Each average is compared with its exact value in units of its error bar,
// all comparisons sharing one level.
TEST(SpinmcExact, SmallSystems) {
    const std::vector<ExactCase> cases = {
        {"nonsymmetric coupling",
         {{"LATTICE", "dimer"}, {"MODEL", "Heisenberg"}, {"T", "0.7"}, {"UPDATE", "local"},
          {"THERMALIZATION", "5000"}, {"SWEEPS", "100000"}, {"SEED", "2873"}, {"J", "1 0.5 0 -0.5 1 0 0 0 1"}},
         {{"Energy Density", -0.241965}}},
        {"default update in a field",
         {{"LATTICE", "chain lattice"}, {"L", "6"}, {"MODEL", "Ising"}, {"T", "1.5"}, {"J", "1"}, {"h", "0.3"},
          {"THERMALIZATION", "5000"}, {"SWEEPS", "1000000"}, {"SEED", "2873"}},
         {{"Energy", -5.28997}, {"Magnetization along Field", 0.58619}}},
        {"Ising chain in a negative field",
         {{"LATTICE", "chain lattice"}, {"L", "6"}, {"MODEL", "Ising"}, {"T", "1.5"}, {"J", "1"}, {"h", "-0.3"},
          {"THERMALIZATION", "5000"}, {"SWEEPS", "200000"}, {"SEED", "2873"}},
         {{"Energy", -5.28997}, {"Magnetization along Field", 0.58619}}},
        {"antiferromagnetic Potts model",
         {{"LATTICE", "chain lattice"}, {"L", "8"}, {"MODEL", "Potts"}, {"q", "3"}, {"J", "-1"}, {"T", "1"},
          {"THERMALIZATION", "5000"}, {"SWEEPS", "200000"}, {"SEED", "41"}},
         {{"Energy Density", 0.155324}}},
        {"Potts model with couplings of both signs",
         {{"LATTICE", "ladder"}, {"L", "4"}, {"MODEL", "Potts"}, {"q", "3"}, {"J0", "1"}, {"J1", "-1"}, {"T", "1"},
          {"THERMALIZATION", "5000"}, {"SWEEPS", "200000"}, {"SEED", "41"}},
         {{"Energy", -4.676918}}},
        {"J' sets the second bond type",
         {{"LATTICE", "anisotropic square lattice"}, {"L", "4"}, {"MODEL", "Ising"}, {"T", "1.5"}, {"J", "1"},
          {"J'", "0"}, {"THERMALIZATION", "5000"}, {"SWEEPS", "200000"}, {"SEED", "2873"}},
         {{"Energy", -11.19957}}},
    };
    int size = 0;
    for (const auto& c : cases)
        size += int(c.exact.size());
    mc_hypothesis::family family(size);
    for (const auto& c : cases) {
        alps::testing::TemporaryDirectory work;
        const ProgramResult result = spinmc(work.path(), {c.parameters});
        ASSERT_TRUE(result.ok()) << c.name << ": " << result.report();
        family.expect(c.name + " (SEED=" + seed(c.parameters) + ")",
                      mc_hypothesis::read_averages(work.path() / "task1.out.xml"), c.exact);
    }
}

// Two of the four equally likely states have m^2 = 1, the others 0.
// Two accepted flips per sweep preserve parity and give a constant series.
TEST(SpinmcExact, FreeIsingDimerLocalParity) {
    Parameters parameters = {{"LATTICE", "dimer"}, {"MODEL", "Ising"}, {"S", "1"}, {"T", "1.25"},
                             {"J", "0"}, {"UPDATE", "local"}, {"THERMALIZATION", "1000"},
                             {"SWEEPS", "40000"}, {"SEED", "2873"}};
    mc_hypothesis::family family(2);
    for (bool onsite : {false, true}) {
        if (onsite)
            parameters.emplace_back("D", "0");
        const std::string label = onsite ? "D=0" : "D omitted";
        SCOPED_TRACE(label + " (SEED=" + seed(parameters) + ")");
        alps::testing::TemporaryDirectory work;
        const ProgramResult result = spinmc(work.path(), {parameters});
        ASSERT_TRUE(result.ok()) << result.report();
        const auto averages = mc_hypothesis::read_averages(work.path() / "task1.out.xml");
        family.expect(label, averages, {{"Magnetization^2", 0.5}});
    }
}

// A negative T, both T and beta, a two-component Potts field (only the second
// number was used), cluster updates for an antiferromagnetic Potts model, and
// both J' and J1 stop with an error instead of a result.
TEST(SpinmcExact, RefusesWhatItCannotRunCorrectly) {
    const Parameters ising_ring = {{"LATTICE", "chain lattice"}, {"L", "8"}, {"MODEL", "Ising"}, {"J", "1"},
                                   {"SWEEPS", "100"}};
    const auto with = [](Parameters parameters, const Parameters& changes) {
        for (const auto& [name, value] : changes) {
            bool replaced = false;
            for (auto& entry : parameters)
                if (entry.first == name) {
                    entry.second = value;
                    replaced = true;
                }
            if (!replaced)
                parameters.emplace_back(name, value);
        }
        return parameters;
    };
    const Parameters potts_ring = with(ising_ring, {{"MODEL", "Potts"}, {"q", "3"}, {"T", "1"}});
    const std::vector<std::pair<Parameters, std::string>> refused = {
        {with(ising_ring, {{"T", "-1.5"}}), "temperature T must be positive"},
        {with(ising_ring, {{"T", "1.5"}, {"beta", "0.1"}}), "either T or beta"},
        {with(potts_ring, {{"h", "0.5 0"}}), "one value for h"},
        {with(potts_ring, {{"J", "-1"}, {"UPDATE", "cluster"}}), "antiferromagnetic coupling"},
        {with(ising_ring, {{"LATTICE", "ladder"}, {"L", "4"}, {"T", "1.5"}, {"J'", "0.5"}, {"J1", "0.5"}}),
         "either J' or J1"},
    };
    for (const auto& [parameters, message] : refused) {
        alps::testing::TemporaryDirectory work;
        const ProgramResult result = spinmc(work.path(), {parameters});
        EXPECT_FALSE(result.ok()) << message << ": " << result.report();
        EXPECT_NE(result.err.find(message), std::string::npos) << message << ": " << result.report();
    }
}

// Cluster updates give the exact squared uniform and staggered magnetizations
// of an open chain. The staggered one used to equal the uniform one for the
// XY model and for the antiferromagnetic Heisenberg model.
TEST(SpinmcCluster, MagnetizationsOfAnOpenChain) {
    const int length = 8;
    const double temperature = 0.5;
    const std::vector<std::pair<std::string, int>> cases = {{"XY", 1}, {"XY", -1}, {"Heisenberg", 1}, {"Heisenberg", -1}};
    std::vector<Parameters> tasks;
    for (std::size_t i = 0; i < cases.size(); ++i)
        tasks.push_back({{"LATTICE", "open chain lattice"}, {"L", std::to_string(length)}, {"T", "0.5"},
                         {"MODEL", cases[i].first}, {"J", std::to_string(cases[i].second)}, {"UPDATE", "cluster"},
                         {"THERMALIZATION", "5000"}, {"SWEEPS", "200000"}, {"SEED", std::to_string(2874 + i)}});
    alps::testing::TemporaryDirectory work;
    const ProgramResult result = spinmc(work.path(), tasks);
    ASSERT_TRUE(result.ok()) << result.report();
    mc_hypothesis::family family(2 * int(cases.size()));
    for (std::size_t i = 0; i < cases.size(); ++i) {
        const auto& [model, coupling] = cases[i];
        const double k = coupling / temperature;
        family.expect(model + " J=" + std::to_string(coupling) + " (SEED=" + std::to_string(2874 + i) + ")",
                      mc_hypothesis::read_averages(work.path() / ("task" + std::to_string(i + 1) + ".out.xml")),
                      {{"Magnetization^2", classical_chain::magnetization_squared(model, k, length)},
                       {"Staggered Magnetization^2", classical_chain::magnetization_squared(model, k, length, true)}});
    }
}

} // namespace
