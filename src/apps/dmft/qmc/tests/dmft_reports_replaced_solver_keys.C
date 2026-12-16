// Copyright (C) 2026 ALPS Collaboration
// Part of the ALPS Project — see LICENSE.txt for full license text.
// SPDX-License-Identifier: MIT
//
// With SOLVER = ct-hyb-segment, dmft rewrites some of the solver's keys in the
// solver's input file. A value given for such a key has no effect, so dmft has
// to report it as unused. The keys are read from the input file ExternalSolver
// writes, so a key it starts to overwrite is checked too.

#include "externalsolver.h"
#include "green_function.h"

#include <alps/hdf5.hpp>
#include <alps/input/dmft.hpp>
#include <alps/parameter.h>
#include <alps/testing/temporary_directory.hpp>
#include <gtest/gtest.h>

#include <complex>
#include <filesystem>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using text_input = std::map<std::string, std::string>;

text_input segment_input(std::filesystem::path const & directory, bool omega_loop) {
  return {{"SOLVER", (directory / "ct-hyb-segment").string()}, {"TMPNAME", (directory / "solver").string()},
          {"BASENAME", "parm"}, {"OMEGA_LOOP", omega_loop ? "1" : "0"}, {"BETA", "5"}, {"MU", "0"}, {"U", "2"},
          {"J", "0.2"}, {"FLAVORS", "4"}, {"t", "1"}, {"N", "10"}, {"NMATSUBARA", "10"}, {"CONVERGED", "0.1"},
          {"SYMMETRIZATION", "1"}, {"N_MEAS", "10"}, {"SC_WRITE_DELTA", "1"}};
}

alps::params dmft_params(text_input const & text) {
  alps::params p;
  for (auto const & [name, value] : text)
    p.supply(name, value);
  alps::input::define_dmft_parameters(p);
  return p;
}

// The parameters dmft writes for the solver, starting from `passed`. The
// solver does not exist, so the call fails after the input file is written.
alps::Parameters written_for_solver(text_input const & text, alps::Parameters const & passed) {
  alps::params p = dmft_params(text);
  alps::input::dmft_parameters const input = alps::input::read_dmft_parameters(p);
  ExternalSolver solver(input.solver, passed);
  std::string const infile = *input.tmpname + ".in.h5";
  std::filesystem::remove(infile);
  if (input.omega_loop) {
    matsubara_green_function_t G0(input.n_matsubara, 1, input.flavors);
    for (unsigned i = 0; i < input.n_matsubara; ++i)
      for (unsigned f = 0; f < input.flavors; ++f)
        G0(i, f) = std::complex<double>(0., -0.5);
    EXPECT_THROW(solver.solve_omega(G0, input), std::exception);
  } else {
    itime_green_function_t G0(input.n_tau + 1, 1, input.flavors);
    for (unsigned i = 0; i <= input.n_tau; ++i)
      for (unsigned f = 0; f < input.flavors; ++f)
        G0(i, f) = -0.5;
    EXPECT_THROW(solver.solve(G0, input), std::exception);
  }
  alps::Parameters written;
  alps::hdf5::archive ar(infile, "r");
  ar >> alps::make_pvp("/parameters", written);
  return written;
}

void expect_replaced_keys_reported(bool omega_loop) {
  alps::testing::TemporaryDirectory const directory;
  std::filesystem::path const cwd = std::filesystem::current_path();
  std::filesystem::current_path(directory.path());  // the solver input step writes text files here
  text_input const text = segment_input(directory.path(), omega_loop);
  std::vector<std::string> keys;
  for (auto const & parameter : written_for_solver(text, alps::Parameters()))
    keys.push_back(parameter.key());
  ASSERT_FALSE(keys.empty());
  std::string const given = "-7";
  for (std::string const & key : keys) {
    text_input with_key = text;
    with_key[key] = given;
    alps::params p = dmft_params(with_key);
    if (p.defined(key))
      continue;  // dmft reads it
    alps::Parameters passed;
    passed[key] = given;
    if (static_cast<std::string>(written_for_solver(text, passed)[key]) == given)
      continue;  // the solver gets the value given
    std::ostringstream out;
    EXPECT_TRUE(alps::input::dmft_has_unused_parameters(p, alps::input::read_dmft_parameters(p), out)) << key;
    EXPECT_NE(out.str().find(key), std::string::npos) << key << ": " << out.str();
  }
  std::filesystem::current_path(cwd);
}

}  // namespace

TEST(DmftExternalSolver, ReportsSegmentKeysItReplacesInTheImaginaryTimeLoop) {
  expect_replaced_keys_reported(false);
}

TEST(DmftExternalSolver, ReportsSegmentKeysItReplacesInTheMatsubaraLoop) {
  expect_replaced_keys_reported(true);
}
