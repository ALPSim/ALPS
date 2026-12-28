#include <gtest/gtest.h>
#include <alps/testing/temporary_directory.hpp>
// Copyright (C) 2026 ALPS Collaboration
// Part of the ALPS Project — see LICENSE.txt for full license text.
// SPDX-License-Identifier: MIT
//
// Serialization/behaviour lock for ExternalSolver::solve() (the
// imaginary-time path): the OUTFILE value persisted into the input
// archive's /parameters group must be the OUTPUT filename, not the input
// filename. solve() used to set p["OUTFILE"] = infile (a copy-paste slip),
// while its Matsubara twin solve_omega() correctly uses outfile.
//
// In-tree this is latent — the bundled solver exes take the output path
// from argv[2] and ignore the archive's OUTFILE — but an out-of-tree
// external solver that reads OUTFILE from the input archive would be
// handed the wrong (input) path. This test pins the persisted value.
//
// Mechanism: point the solver at a non-existent executable. solve() writes
// and closes the input archive (with /parameters), then call() runs
// std::system on the bogus command, gets a non-zero result and throws —
// before it would delete the input archive on a successful run. We then
// reopen the input archive and assert /parameters/OUTFILE == the output
// filename.

#include "externalsolver.h"
#include "green_function.h"

#include <alps/parameter.h>
#include <alps/hdf5.hpp>

#include <cstdio>
#include <filesystem>
#include <stdexcept>
#include <string>

TEST(DmftRegression, externalsolver_outfile_param) {
  alps::testing::TemporaryDirectory temporary;
  const std::string tmpbase = (temporary.path() / "solver").string();
  const std::string infile  = tmpbase + ".in.h5";
  const std::string outfile = tmpbase + ".out.h5";
  std::error_code ec;
  std::filesystem::remove(infile, ec);
  std::filesystem::remove(outfile, ec);

  alps::input::dmft_parameters parms{};
  parms.tmpname = tmpbase;   // makes infile/outfile deterministic
  parms.n_tau   = 10;
  parms.sites   = 1;
  parms.flavors = 2;
  // No sc_write_delta: solve() writes /G0 directly (no bandstructure needed).

  itime_green_function_t G0(/*ntime*/ 11, /*nsite*/ 1, /*nflavor*/ 2);
  for (unsigned i = 0; i <= 10; ++i) { G0(i, 0) = -0.5; G0(i, 1) = -0.5; }

  // A solver path that does not exist -> std::system returns non-zero ->
  // call() throws after writing (but before deleting) the input archive.
  ExternalSolver solver(
      std::filesystem::path("alps_nonexistent_solver_outfile_param_lock"), alps::Parameters());
  EXPECT_THROW(solver.solve(G0, parms), std::exception);
  ASSERT_TRUE(std::filesystem::exists(infile));

  alps::Parameters written;
  {
    alps::hdf5::archive ar(infile, "r");
    ar >> alps::make_pvp("/parameters", written);
  }
  std::filesystem::remove(infile, ec);

  const std::string got = written["OUTFILE"];
  EXPECT_EQ(got, outfile);
}
