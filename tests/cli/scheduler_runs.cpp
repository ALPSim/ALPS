// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// Jobs run by the scheduler of the applications: tasks that cannot be
// created, the end of a Monte Carlo run at SWEEPS, and parallel runs of one
// task. The target defines the programs that are built as
// <NAME>_EXECUTABLE (SPARSEDIAG, WORM, SPINMC, QWL, QWL_EVALUATE) and, for
// MPI, SCHEDULER_MPIEXEC: the launcher, its process-count flag and its
// preflags, separated by '|'. Built without it, it has the serial cases;
// with it, only the MPI cases.

#include <chrono>
#include <filesystem>
#include <regex>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "gtest/gtest.h"

#include "alps/testing/program.hpp"
#include "alps/testing/temporary_directory.hpp"

namespace {
namespace fs = std::filesystem;
using alps::testing::ProgramResult;
using alps::testing::read_file;
using alps::testing::write_file;
using Parameters = std::vector<std::pair<std::string, std::string>>;

ProgramResult run(const fs::path& dir, const std::vector<std::string>& command) {
    return alps::testing::run_program(command, {dir, "", {{"ALPS_NO_CITATIONS", "1"}}});
}

std::string task(const Parameters& parameters) {
    std::string text = "<SIMULATION><PARAMETERS>";
    for (const auto& [name, value] : parameters)
        text += "<PARAMETER name=\"" + name + "\">" + value + "</PARAMETER>";
    return text + "</PARAMETERS></SIMULATION>\n";
}

// A job of the tasks <name>.in.xml, writing <name>.out.xml.
std::string job(const std::vector<std::string>& tasks) {
    std::string xml = "<JOB><OUTPUT file=\"job.out.xml\"/>";
    for (const auto& name : tasks)
        xml += "<TASK status=\"new\"><INPUT file=\"" + name + ".in.xml\"/><OUTPUT file=\"" + name +
               ".out.xml\"/></TASK>";
    return xml + "</JOB>\n";
}

// The text of the first <tag ...>...</tag> at or after from, or "".
std::string element(const std::string& xml, const std::string& tag, std::size_t from = 0) {
    const std::size_t start = xml.find("<" + tag, from);
    if (start == std::string::npos)
        return "";
    const std::size_t body = xml.find('>', start) + 1;
    return xml.substr(body, xml.find("</" + tag + ">", body) - body);
}

#if !defined(SCHEDULER_MPIEXEC) && (defined(SPARSEDIAG_EXECUTABLE) || defined(WORM_EXECUTABLE))
// A job whose first task names an unknown lattice and whose second task file
// is missing: the third task still runs, the failures are reported on
// stderr, and the exit status is 2. Diagonalization fails while the scheduler
// reads the task, Monte Carlo when it creates the workers, so one application
// of each kind runs it.
class SchedulerTaskFailure : public ::testing::TestWithParam<std::pair<const char*, const char*>> {};

TEST_P(SchedulerTaskFailure, TheOtherTasksRun) {
    alps::testing::TemporaryDirectory work;
    const auto parameters = [](const std::string& lattice) {
        return task({{"LATTICE", lattice}, {"MODEL", "spin"}, {"L", "4"}, {"J", "1"},
                     {"CONSERVED_QUANTUMNUMBERS", "Sz"}, {"Sz_total", "0"}, {"NUMBER_EIGENVALUES", "1"},
                     {"T", "1"}, {"THERMALIZATION", "20"}, {"SWEEPS", "200"}});
    };
    write_file(work.path() / "bad.in.xml", parameters("no such lattice"));
    write_file(work.path() / "good.in.xml", parameters("chain lattice"));
    write_file(work.path() / "job.in.xml", job({"bad", "missing", "good"}));
    const ProgramResult result = run(work.path(), {GetParam().second, "job.in.xml"});
    EXPECT_EQ(result.status, 2) << result.report();
    for (const std::string expected : {"cannot create task 1 from [^\n]*bad.in.xml: [^\n]*no such lattice",
                                       "cannot create task 2 from [^\n]*missing.in.xml: file does not exist",
                                       "2 of 3 tasks could not be created"})
        EXPECT_TRUE(std::regex_search(result.err, std::regex(expected))) << expected << "\n" << result.report();
    EXPECT_TRUE(fs::exists(work.path() / "good.out.h5")) << "the valid task did not run\n" << result.report();
    // A restart from the checkpointed job retries the failed tasks.
    const std::string checkpoint = read_file(work.path() / "job.out.xml");
    std::vector<std::string> statuses;
    static const std::regex status("status=\"[a-z]+\"");
    for (std::sregex_iterator m(checkpoint.begin(), checkpoint.end(), status), end; m != end; ++m)
        statuses.push_back(m->str());
    EXPECT_EQ(statuses, (std::vector<std::string>{"status=\"new\"", "status=\"new\"", "status=\"finished\""}))
        << checkpoint;
}

INSTANTIATE_TEST_SUITE_P(Applications, SchedulerTaskFailure,
                         ::testing::Values(
#ifdef SPARSEDIAG_EXECUTABLE
                             std::make_pair("sparsediag", SPARSEDIAG_EXECUTABLE)
#endif
#if defined(SPARSEDIAG_EXECUTABLE) && defined(WORM_EXECUTABLE)
                             ,
#endif
#ifdef WORM_EXECUTABLE
                             std::make_pair("worm", WORM_EXECUTABLE)
#endif
                                 ),
                         [](const auto& info) { return std::string(info.param.first); });
#endif

#ifdef SCHEDULER_MPIEXEC
// The MPI launcher and its flags, then n processes.
std::vector<std::string> mpiexec(int processes) {
    std::vector<std::string> words;
    std::istringstream parts(SCHEDULER_MPIEXEC);
    for (std::string part; std::getline(parts, part, '|');)
        if (!part.empty())
            words.push_back(part);
    // launcher, flag, n, preflags...
    words.insert(words.begin() + 2, std::to_string(processes));
    return words;
}
#endif

#ifdef SPINMC_EXECUTABLE
// spinmc runs a job of three tasks twice with the same SEEDs and the default
// check times. Each task takes exactly SWEEPS measurements, gives the same
// energy to the last digit, and ends when the work is done instead of at the
// next check, 60 s after the start. With MPI, the second run uses MPI with
// one run per task (--Nmax 1) and gives the same results as the serial run.
using Energies = std::vector<std::tuple<std::string, std::string, std::string>>;  // count, mean, error

Energies run_sweeps(const fs::path& dir, std::vector<std::string> command) {
    fs::create_directory(dir);
    const int seeds[] = {2873, 511, 77};
    std::vector<std::string> names;
    for (int i = 0; i < 3; ++i) {
        names.push_back("task" + std::to_string(i));
        write_file(dir / (names.back() + ".in.xml"),
                   task({{"LATTICE", "square lattice"}, {"L", "4"}, {"MODEL", "Ising"}, {"J", "1"},
                         {"T", "2.269186"}, {"UPDATE", "cluster"}, {"THERMALIZATION", "2000"}, {"SWEEPS", "20000"},
                         {"SEED", std::to_string(seeds[i])}}));
    }
    write_file(dir / "job.in.xml", job(names));
    command.insert(command.end(), {"--write-xml", "job.in.xml"});
    const auto start = std::chrono::steady_clock::now();
    const ProgramResult result = run(dir, command);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    EXPECT_TRUE(result.ok()) << result.report();
    // The default check interval is 60 s: a run that waits for it is too slow.
    EXPECT_LT(seconds, 40) << "the run waited for the scheduler's next check";
    Energies energies;
    for (const auto& name : names) {
        const std::string xml = read_file(dir / (name + ".out.xml"));
        const std::size_t energy = xml.find("<SCALAR_AVERAGE name=\"Energy\"");
        if (energy == std::string::npos) {
            ADD_FAILURE() << name << " has no Energy";
            continue;
        }
        energies.emplace_back(element(xml, "COUNT", energy), element(xml, "MEAN", energy),
                              element(xml, "ERROR", energy));
    }
    return energies;
}

void expect_stops_at_sweeps_and_reproducible(const std::vector<std::string>& second) {
    alps::testing::TemporaryDirectory work;
    const Energies first = run_sweeps(work.path() / "first", {SPINMC_EXECUTABLE});
    ASSERT_EQ(first.size(), 3u);
    for (const auto& energy : first)
        EXPECT_EQ(std::get<0>(energy), "20000") << "measurements, expected SWEEPS = 20000";
    EXPECT_EQ(run_sweeps(work.path() / "second", second), first) << "two runs with the same SEEDs differ";
}

#ifndef SCHEDULER_MPIEXEC
TEST(SchedulerSweeps, StopsAtSweepsAndIsReproducible) {
    expect_stops_at_sweeps_and_reproducible({SPINMC_EXECUTABLE});
}
#else
TEST(SchedulerSweepsMpi, OneRunPerTaskGivesTheSerialResults) {
    std::vector<std::string> command = mpiexec(2);
    command.insert(command.end(), {SPINMC_EXECUTABLE, "--mpi", "--Nmax", "1"});
    expect_stops_at_sweeps_and_reproducible(command);
}
#endif
#endif

#if defined(SCHEDULER_MPIEXEC) && defined(QWL_EXECUTABLE) && defined(QWL_EVALUATE_EXECUTABLE)
// A qwl run stores its coefficients only when it finishes. Three runs of one
// task under MPI are all merged, and the energy of the 8-site spin-1/2
// Heisenberg ring at T=0.1 agrees with exact diagonalization (ground state
// -0.456387 per site plus the triplet's thermal weight).
TEST(SchedulerQwlRunsMpi, EveryRunContributes) {
    alps::testing::TemporaryDirectory work;
    write_file(work.path() / "task.in.xml",
               task({{"LATTICE", "chain lattice"}, {"MODEL", "spin"}, {"local_S", "1/2"}, {"J", "1"}, {"L", "8"},
                     {"CUTOFF", "200"},
                     // the final stage has to outlast several of the scheduler's checks
                     {"SWEEPS", "600000"}, {"SEED", "11"}}));
    write_file(work.path() / "job.in.xml", job({"task"}));
    std::vector<std::string> command = mpiexec(3);
    command.insert(command.end(), {QWL_EXECUTABLE, "--mpi", "--Tmin", "1", "--Tmax", "1", "--write-xml", "job.in.xml"});
    const ProgramResult result = run(work.path(), command);
    ASSERT_TRUE(result.ok()) << result.report();
    const std::string xml = read_file(work.path() / "task.out.xml");
    const std::size_t coefficients = xml.find("<VECTOR_AVERAGE name=\"Coefficients\"");
    ASSERT_NE(coefficients, std::string::npos) << "no run stored its coefficients";
    EXPECT_EQ(element(xml, "COUNT", coefficients), "3") << "runs that stored their coefficients, of 3";
    const ProgramResult evaluate = run(work.path(), {QWL_EVALUATE_EXECUTABLE, "task.out.xml"});
    ASSERT_TRUE(evaluate.ok()) << evaluate.report();
    const std::string plot = read_file(work.path() / "task.plot.energy.xml");
    const std::string point = element(plot, "point");
    EXPECT_NEAR(std::stod(element(point, "x")), 0.1, 1e-9);
    EXPECT_NEAR(std::stod(element(point, "y")), -0.4554, 0.01);
}
#endif

} // namespace
