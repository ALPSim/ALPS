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

// Runs the executables: what is written, and what the exit code says.
#include <gtest/gtest.h>

#include <alps/hdf5/archive.hpp>

#include <cstdlib>
#include <string>
#include <sys/wait.h>

#include "test_utils.hpp"

namespace {

int run(std::string const& command)
{
    const int status = std::system((command + " > /dev/null 2>&1").c_str());
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

std::string atomic_file(std::string const& name, double U, double beta)
{
    const std::string file = opendf_test::temp_file(name);
    EXPECT_EQ(run(std::string(OPENDF_ATOMIC_EXECUTABLE) + " --U=" + std::to_string(U) + " --beta=" +
                  std::to_string(beta) + " --nfermionic=8 --nbosonic=1 --output=" + file),
              0);
    return file;
}

const std::string opendf_exe = OPENDF_EXECUTABLE;

} // namespace

// A valid run, into the input file, then a resumed one.
TEST(cli, run_and_resume)
{
    const std::string file = atomic_file("cli_valid.h5", 4.0, 1.0);
    const std::string common = " --lattice=square --kpts=4 --input=" + file + " --inp_section=atomic --output=" + file;
    ASSERT_EQ(run(opendf_exe + common), 0);
    int iterations = 0;
    {
        alps::hdf5::archive ar(file, "r");
        bool valid = false, converged = false;
        ar["/df/status/ladder_valid"] >> valid;
        ar["/df/status/converged"] >> converged;
        ar["/df/status/iterations"] >> iterations;
        EXPECT_TRUE(valid);
        EXPECT_TRUE(converged);
        EXPECT_GT(iterations, 1);
        EXPECT_TRUE(ar.is_group("/df/glat"));
        EXPECT_TRUE(ar.is_group("/atomic/F00")); // the input is still there
    }
    // Starting from the converged solution takes one iteration.
    ASSERT_EQ(run(opendf_exe + common + " --resume=1"), 0);
    {
        alps::hdf5::archive ar(file, "r");
        int resumed = 0;
        ar["/df/status/iterations"] >> resumed;
        EXPECT_EQ(resumed, 1);
    }
    // ... but not for another lattice.
    EXPECT_NE(run(opendf_exe + common + " --resume=1 --t=2"), 0);
}

// Beyond the instability of the Hubbard atom "DMFT solution" (U = 16, beta = 8) the ladder
// diverges: exit code 2, and no results in the file, neither new nor old.
TEST(cli, divergent_ladder)
{
    const std::string input = atomic_file("cli_divergent.h5", 16.0, 8.0);
    const std::string output = atomic_file("cli_valid2.h5", 4.0, 1.0);
    const std::string lattice = " --lattice=square --kpts=4 --inp_section=atomic";
    ASSERT_EQ(run(opendf_exe + lattice + " --input=" + output + " --output=" + output), 0);

    EXPECT_EQ(run(opendf_exe + lattice + " --input=" + input + " --output=" + output), 2);
    {
        alps::hdf5::archive ar(output, "r");
        bool valid = true;
        int divergent = 0;
        ar["/df/status/ladder_valid"] >> valid;
        ar["/df/status/divergent_points"] >> divergent;
        EXPECT_FALSE(valid);
        EXPECT_GT(divergent, 0);
        EXPECT_FALSE(ar.is_group("/df/glat"));
    }
    // On request the flagged result is saved.
    EXPECT_EQ(run(opendf_exe + lattice + " --allow_bs_divergence=1 --input=" + input + " --output=" + output), 0);
    {
        alps::hdf5::archive ar(output, "r");
        bool valid = true;
        ar["/df/status/ladder_valid"] >> valid;
        EXPECT_FALSE(valid);
        EXPECT_TRUE(ar.is_group("/df/glat"));
    }
}

// Not converged is reported, but is not an error.
TEST(cli, not_converged)
{
    const std::string file = atomic_file("cli_nc.h5", 4.0, 1.0);
    EXPECT_EQ(run(opendf_exe + " --lattice=square --kpts=4 --df_sc_iter=1 --inp_section=atomic --input=" + file +
                  " --output=" + file),
              0);
    alps::hdf5::archive ar(file, "r");
    bool converged = true;
    ar["/df/status/converged"] >> converged;
    EXPECT_FALSE(converged);
}
