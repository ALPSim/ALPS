/*****************************************************************************
 *
 * ALPS DMFT Project: OpenDF
 *
 * Copyright (C) 2026 by the ALPS collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

// Runs opendf with mpirun. OPENDF_MPIEXEC is the launcher, its process-count flag and its
// preflags, separated by '|'.
#include <gtest/gtest.h>

#include <alps/hdf5/archive.hpp>

#include <cstdlib>
#include <fstream>
#include <functional>
#include <iterator>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <sys/wait.h>
#include <vector>

#include "test_utils.hpp"

namespace {

struct result {
    int code;
    std::string log;
};

result run(std::string const& command)
{
    const std::string log = opendf_test::temp_file("mpi.log");
    const int status = std::system((command + " > " + log + " 2>&1").c_str());
    std::ifstream in(log);
    return {WIFEXITED(status) ? WEXITSTATUS(status) : -1,
            std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>())};
}

/// opendf alone, or with this number of processes if it is not 0.
result opendf_run(int processes, std::string const& arguments)
{
    std::string command;
    if (processes > 0) {
        std::istringstream parts(OPENDF_MPIEXEC);
        int i = 0;
        for (std::string part; std::getline(parts, part, '|');) {
            if (!part.empty()) command += "'" + part + "' ";
            if (++i == 2) command += std::to_string(processes) + " "; // launcher, flag, n, preflags
        }
    }
    return run(command + OPENDF_EXECUTABLE + " --lattice=square --inp_section=atomic " + arguments);
}

std::string atomic_file(std::string const& name, std::string const& arguments)
{
    const std::string file = opendf_test::temp_file(name);
    EXPECT_EQ(run(std::string(OPENDF_ATOMIC_EXECUTABLE) + " --nfermionic=6 " + arguments + " --output=" + file).code, 0);
    return file;
}

int count(std::string const& text, std::string const& word)
{
    int n = 0;
    for (std::size_t at = text.find(word); at != std::string::npos; at = text.find(word, at + 1)) ++n;
    return n;
}

/// All numbers below /df, without the parameters, which hold the run time and the file name.
std::map<std::string, std::vector<double>> numbers(std::string const& file)
{
    alps::hdf5::archive ar(file, "r");
    std::map<std::string, std::vector<double>> out;
    const std::function<void(std::string const&)> collect = [&](std::string const& path) {
        for (std::string const& name : ar.list_children(path)) {
            const std::string child = path + "/" + name;
            if (child == "/df/parameters" || child == "/df/input_sources") continue;
            if (ar.is_group(child)) {
                collect(child);
            } else {
                const std::vector<std::size_t> shape = ar.extent(child);
                std::vector<double>& v = out[child];
                v.assign(std::accumulate(shape.begin(), shape.end(), std::size_t(1), std::multiplies<std::size_t>()), 0.0);
                if (ar.is_scalar(child))
                    ar.read(child, v.front());
                else
                    ar.read(child, v.data(), shape);
            }
        }
    };
    collect("/df");
    return out;
}

} // namespace

// The same bits with any number of processes, also with more processes than (W, q) points (here
// 3 with nbosonic = 1), and a file and a log written by one process only.
TEST(mpi, results_do_not_depend_on_the_number_of_processes)
{
    const std::string input = atomic_file("mpi_input.h5", "--U=4 --beta=1 --nbosonic=2");
    const std::string output = opendf_test::temp_file("mpi_output.h5");
    struct {
        int processes;
        std::string arguments;
    } const cases[] = {{2, "--kpts=6 --nbosonic=2 --fluct_diag=1 --add_lattice_bubble=1"},
                       {3, "--kpts=6 --fluct_diag=1 --add_lattice_bubble=1"},
                       {5, "--kpts=2 --nbosonic=1"}};
    for (auto const& c : cases) {
        const std::string arguments = c.arguments + " --input=" + input + " --output=" + output;
        ASSERT_EQ(opendf_run(0, arguments).code, 0);
        const auto serial = numbers(output);
        EXPECT_GT(serial.size(), 50u);

        std::filesystem::remove(output);
        const result parallel = opendf_run(c.processes, arguments);
        ASSERT_EQ(parallel.code, 0) << parallel.log;
        EXPECT_EQ(count(parallel.log, "Saved in "), 1) << parallel.log;
        EXPECT_EQ(count(parallel.log, "Running on " + std::to_string(c.processes) + " MPI processes"), 1) << parallel.log;
        EXPECT_TRUE(numbers(output) == serial) << c.processes << " processes: " << c.arguments;

        // the root process gives the saved dual Green's function to the others
        const result resumed = opendf_run(c.processes, arguments + " --resume");
        EXPECT_EQ(resumed.code, 0) << resumed.log;
        EXPECT_EQ(count(resumed.log, "DF iteration "), 1) << resumed.log;
    }
}

// A mistake that the root process finds stops all of them, with the message once and the exit
// code of the serial program.
TEST(mpi, errors_and_divergence_stop_all_processes)
{
    const std::string output = opendf_test::temp_file("mpi_error.h5");
    const result missing = opendf_run(2, "--kpts=4 --input=missing.h5 --output=" + output);
    EXPECT_EQ(missing.code, 1) << missing.log;
    EXPECT_EQ(count(missing.log, "Error: No file missing.h5"), 1) << missing.log;
    EXPECT_FALSE(std::filesystem::exists(output));

    const std::string input = atomic_file("mpi_divergent.h5", "--U=16 --beta=8");
    const result divergent = opendf_run(3, "--kpts=4 --n_bs_iter=2 --input=" + input + " --output=" + output);
    EXPECT_EQ(divergent.code, 2) << divergent.log;
    EXPECT_EQ(count(divergent.log, "No results were saved"), 1) << divergent.log;
    {
        alps::hdf5::archive ar(output, "r");
        EXPECT_TRUE(ar.is_data("/df/status/ladder_valid"));
        EXPECT_FALSE(ar.is_group("/df/glat"));
    }
    // One iteration, in which the ladder diverges at points of a process that does not write
    const auto results = [&](int processes, std::string const& arguments) {
        opendf_run(processes, "--kpts=4 --input=" + input + " --output=" + output + arguments);
        return numbers(output);
    };
    const auto serial = results(0, " --df_sc_iter=1");
    EXPECT_GT(serial.at("/df/status/bs_unsummed").at(0), 0);
    EXPECT_TRUE(results(3, " --df_sc_iter=1") == serial);

    // All iterations: they return below the instability, and the results are saved.
    const auto returned = results(0, "");
    EXPECT_EQ(returned.at("/df/status/ladder_valid").at(0), 1);
    EXPECT_EQ(returned.at("/df/status/converged").at(0), 1);
    EXPECT_GT(returned.size(), 50u);
    EXPECT_TRUE(results(3, "") == returned);
}
