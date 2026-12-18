// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// Quantum Monte Carlo averages of spin-1/2 chains agree with exact
// diagonalization, for loop, dirloop_sse and worm. The target defines
// LOOP_EXECUTABLE, DIRLOOP_SSE_EXECUTABLE, WORM_EXECUTABLE,
// PARAMETER2XML_EXECUTABLE and, in Debug builds, QMC_EXACT_SHORT.
//
// Each case is a spin-1/2 XXZ chain at T = 0.5,
//
//     H = sum_<ij> [Jz Sz_i Sz_j + Jxy/2 (S+_i S-_j + S-_i S+_j)] - h sum_i Sz_i,
//
// small enough for exact diagonalization. The exact values are from
// exact_spin_chain.py (full diagonalization from the formula, independent of
// ALPS's model library), for example `exact_spin_chain.py 8 0.5 1 1 0 periodic`.
// Every average is compared with its exact value in units of its own error
// bar; all comparisons for one application share one level.
//
// The applications report "Susceptibility" as beta <M^2> / L, which is the
// susceptibility only when <M> = 0, so it is compared only at h = 0.
//
// Debug builds are about ten times slower: there no run has more than 200000
// sweeps, fewer are too few for a converged binning analysis of worm. The
// comparison stays valid with larger error bars; the Debug build then checks
// that the assertions hold and the averages are not far off, and the Release
// builds catch the small biases.

#include <algorithm>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "gtest/gtest.h"

#include "alps/testing/mc_hypothesis.hpp"
#include "alps/testing/program.hpp"
#include "alps/testing/temporary_directory.hpp"

namespace {
using alps::testing::ProgramResult;
using Exact = std::map<std::string, double>;
using Parameters = std::vector<std::pair<std::string, std::string>>;

const Exact heisenberg_8 = {  // exact_spin_chain.py 8 0.5 1 1 0 periodic
    {"Energy Density", -0.3432093}, {"Specific Heat", 0.363321}, {"Magnetization^2", 0.5722053},
    {"Staggered Magnetization^2", 4.885447}, {"Susceptibility", 0.1430513}, {"Staggered Susceptibility", 0.957736}};
const Exact xxz_8_field = {  // exact_spin_chain.py 8 0.5 0.5 1 0.3 periodic
    {"Energy Density", -0.2741086}, {"Specific Heat", 0.3236334}, {"Magnetization Density", 0.06466709},
    {"Magnetization^2", 1.136245}, {"Staggered Magnetization^2", 3.45142}, {"Staggered Susceptibility", 0.6126951}};
const Exact ising_like_4_field = {  // exact_spin_chain.py 4 0.5 2 1 0.3 periodic
    {"Energy Density", -0.6118493}, {"Magnetization Density", 0.009665461}, {"Magnetization^2", 0.07217696},
    {"Staggered Magnetization^2", 3.11454}};
const Exact ising_like_4 = {  // exact_spin_chain.py 4 0.5 2 1 0 periodic
    {"Energy Density", -0.6137794}, {"Magnetization^2", 0.06133107}, {"Staggered Magnetization^2", 3.138704},
    {"Susceptibility", 0.03066553}};

Exact only(const Exact& exact, const std::vector<std::string>& names) {
    Exact some;
    for (const auto& name : names)
        some[name] = exact.at(name);
    return some;
}

struct Case {
    std::string label;
    Parameters parameters;  // with SWEEPS and SEED
    Exact exact;
};

const std::string& value(const Parameters& parameters, const std::string& name) {
    for (const auto& entry : parameters)
        if (entry.first == name)
            return entry.second;
    throw std::invalid_argument("no parameter " + name);
}

void expect_exact(const std::string& application, const std::string& program, const std::vector<Case>& cases) {
    int size = 0;
    for (const auto& c : cases)
        size += int(c.exact.size());
    mc_hypothesis::family family(size);
    for (const auto& c : cases) {
        std::string parm = "LATTICE=\"chain lattice\"\nMODEL=\"spin\"\nT=0.5\nTHERMALIZATION=10000\n";
        for (const auto& [name, v] : c.parameters) {
            std::string text = v;
#ifdef QMC_EXACT_SHORT
            if (name == "SWEEPS")
                text = std::to_string(std::min(std::stol(v), 200000L));
#endif
            parm += name + "=" + text + "\n";
        }
        alps::testing::TemporaryDirectory work;
        alps::testing::write_file(work.path() / "parm", parm);
        std::vector<std::string> run = {program, "--write-xml", "parm.in.xml"};
        if (application != "loop")
            run.insert(run.begin() + 1, {"--Tmin", "1", "--Tmax", "1"});
        for (const auto& command : {std::vector<std::string>{PARAMETER2XML_EXECUTABLE, "parm"}, run}) {
            const ProgramResult result =
                alps::testing::run_program(command, {work.path(), "", {{"ALPS_NO_CITATIONS", "1"}}});
            ASSERT_TRUE(result.ok()) << c.label << ": " << command.front() << ": " << result.report();
        }
        family.expect(application + " " + c.label + " (SEED=" + value(c.parameters, "SEED") + ")",
                      mc_hypothesis::read_averages(work.path() / "parm.task1.out.xml"), c.exact);
    }
}

#ifdef LOOP_EXECUTABLE
TEST(QmcExact, Loop) {
    expect_exact("loop", LOOP_EXECUTABLE, {
        // The SSE loop algorithm has no longitudinal field
        {"path integral, XXZ L=8 Jz=0.5 h=0.3",
         {{"ALGORITHM", "\"loop\""}, {"L", "8"}, {"Jz", "0.5"}, {"Jxy", "1"}, {"h", "0.3"}, {"SWEEPS", "200000"},
          {"SEED", "4711"}},
         xxz_8_field},
        {"SSE, Heisenberg L=8",
         {{"ALGORITHM", "\"loop; sse\""}, {"L", "8"}, {"J", "1"}, {"SWEEPS", "200000"}, {"SEED", "4712"}},
         heisenberg_8}});
}
#endif

#ifdef DIRLOOP_SSE_EXECUTABLE
TEST(QmcExact, DirloopSse) {
    expect_exact("dirloop_sse", DIRLOOP_SSE_EXECUTABLE, {
        // INITIAL_CUTOFF: the operator string only grows during thermalization
        // (#299), and on about 1 seed in 40 this case stops with "nnonzero
        // reached the maximum value" without it.
        {"Heisenberg L=8",
         {{"L", "8"}, {"J", "1"}, {"INITIAL_CUTOFF", "100"}, {"SWEEPS", "200000"}, {"SEED", "4721"}},
         only(heisenberg_8, {"Energy Density", "Magnetization^2", "Staggered Magnetization^2", "Susceptibility"})},
        {"XXZ L=4 Jz=2 h=0.3",
         {{"L", "4"}, {"Jz", "2"}, {"Jxy", "1"}, {"h", "0.3"}, {"SWEEPS", "200000"}, {"SEED", "4722"}},
         ising_like_4_field}});
}
#endif

#ifdef WORM_EXECUTABLE
TEST(QmcExact, Worm) {
    expect_exact("worm", WORM_EXECUTABLE, {
        // With a diagonal bond term (Jz) the fluctuations of the conserved
        // magnetization were 3 % high, 5 to 6 error bars at this length.
        {"XXZ L=4 Jz=2", {{"L", "4"}, {"Jz", "2"}, {"Jxy", "1"}, {"SWEEPS", "1000000"}, {"SEED", "4731"}},
         ising_like_4},
        {"XXZ L=8 Jz=0.5 h=0.3",
         {{"L", "8"}, {"Jz", "0.5"}, {"Jxy", "1"}, {"h", "0.3"}, {"SWEEPS", "200000"}, {"SEED", "4732"}},
         only(xxz_8_field, {"Energy Density", "Magnetization Density", "Magnetization^2",
                            "Staggered Magnetization^2"})}});
}
#endif

} // namespace
