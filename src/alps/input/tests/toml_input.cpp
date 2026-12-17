// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/spinmc.hpp>
#include <alps/input/toml.hpp>
#include <alps/parameter_input.hpp>
#include <alps/testing/temporary_directory.hpp>
#include <gtest/gtest.h>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using value_map = std::map<std::string, std::string>;

std::filesystem::path write(alps::testing::TemporaryDirectory const & dir, std::string const & name,
                            std::string const & text) {
    std::filesystem::path const file = dir.path() / name;
    std::ofstream(file) << text;
    return file;
}

std::vector<value_map> values(alps::ParameterList const & list) {
    std::vector<value_map> result;
    for (alps::Parameters const & parameters : list) {
        value_map run;
        for (alps::Parameter const & p : parameters)
            run[p.key()] = p.value().c_str();
        result.push_back(run);
    }
    return result;
}

std::string const spinmc_toml = R"(solver = "spinmc"

[lattice]
name = "square lattice"

[lattice.parameters]
L = 4

[model]
name = "Heisenberg"

[model.parameters]
J = 1
"J'" = 0.5
h = [0, 0, 0.3]
g = "2*1.5"

[monte_carlo]
thermalization = 1_000
sweeps = 100_000
update = "local"

[[runs]]
monte_carlo.temperature = 0.1234567890123

[[runs]]
monte_carlo.temperature = 0.25
monte_carlo.seed = 7
)";

// The labelled TOML file gives the runs of the same input written as
// parameter text, and spinmc reads them into its struct.
TEST(TomlInput, SpinmcFileGivesTheRunsOfItsParameterText) {
    alps::testing::TemporaryDirectory dir;
    auto const text = write(dir, "parm", R"(LATTICE = "square lattice"
L = 4
MODEL = "Heisenberg"
J = 1
J' = 0.5
h = "0 0 0.3"
g = 2*1.5
THERMALIZATION = 1000
SWEEPS = 100000
UPDATE = "local"
{ T = 0.1234567890123 }
{ T = 0.25; SEED = 7 }
)");
    auto const toml = write(dir, "parm.toml", spinmc_toml);

    alps::ParameterList const runs = alps::read_parameter_list(toml);
    EXPECT_EQ(values(runs), values(alps::read_parameter_list(text)));

    // runs = [...] is a key of the top level, so it comes before the first table.
    std::string const tables = spinmc_toml.substr(0, spinmc_toml.find("[[runs]]"));
    std::string const inline_runs = "solver = \"spinmc\"\nruns = [\n  { monte_carlo.temperature = 0.1234567890123 },\n"
                                    "  { monte_carlo.temperature = 0.25, monte_carlo.seed = 7 },\n]\n"
                                    + tables.substr(tables.find('\n') + 1);
    EXPECT_EQ(values(alps::read_parameter_list(write(dir, "inline.toml", inline_runs))), values(runs));

    ASSERT_EQ(runs.size(), 2u);
    alps::input::spinmc_parameters const second = alps::input::read_spinmc_parameters(runs[1]);
    EXPECT_DOUBLE_EQ(second.beta, 4.);
    EXPECT_DOUBLE_EQ(second.g, 3.);
    EXPECT_EQ(second.sweeps, 100000u);
    EXPECT_EQ(second.thermalization, 1000u);
    EXPECT_EQ(alps::input::read_spinmc_coupling(runs[1], 1), "0.5");

    // The labels the file above does not use.
    auto const other_text = write(dir, "other", R"(LATTICE = "chain lattice"
LATTICE_LIBRARY = "lattices.xml"
MODEL = "Heisenberg"
CONVENTION = "quantum"
beta = 2
SWEEPS = 1000
BASESEED = 42
PRINT_SWEEPS = 10
ERROR_VARIABLE = "Energy"
ERROR_LIMIT = 0.01
)");
    auto const other_toml = write(dir, "other.toml", R"(solver = "spinmc"

[lattice]
name = "chain lattice"
library = "lattices.xml"

[model]
name = "Heisenberg"
convention = "quantum"

[monte_carlo]
beta = 2
sweeps = 1000
base_seed = 42
print_sweeps = 10
error_variable = "Energy"
error_limit = 0.01
)");
    EXPECT_EQ(values(alps::read_parameter_list(other_toml)), values(alps::read_parameter_list(other_text)));
}

// A sweep runs every combination of its values, the axis written first
// changing slowest, as the same runs written out as parameter text.
TEST(TomlInput, SweepGivesEveryCombinationOfItsValues) {
    alps::testing::TemporaryDirectory dir;
    auto const text = write(dir, "parm", R"(LATTICE = "chain lattice"
L = 8
MODEL = "Heisenberg"
SWEEPS = 1000
{ T = 0.5; h = "0 0 0.1" }
{ T = 0.5; h = "0 0 0.2" }
{ T = 1; h = "0 0 0.1" }
{ T = 1; h = "0 0 0.2" }
)");
    auto const toml = write(dir, "parm.toml", R"(solver = "spinmc"

[lattice]
name = "chain lattice"
parameters.L = 8

[model]
name = "Heisenberg"

[monte_carlo]
sweeps = 1000

[sweep]
monte_carlo.temperature = [0.5, 1]
model.parameters.h = [[0, 0, 0.1], [0, 0, 0.2]]
)");
    EXPECT_EQ(values(alps::read_parameter_list(toml)), values(alps::read_parameter_list(text)));
}

// Input spinmc would not read is an error, not silently dropped.
TEST(TomlInput, RejectsWhatSpinmcDoesNotRead) {
    alps::testing::TemporaryDirectory dir;
    auto const rejects = [&](std::string const & text) {
        auto const file = write(dir, "reject.toml", text);
        EXPECT_THROW(alps::read_parameter_list(file), std::runtime_error) << text;
    };
    std::string const solver = "solver = \"spinmc\"\n";
    rejects("[monte_carlo]\nsweeps = 10\n");                                   // no solver
    rejects("solver = \"worm\"\n[monte_carlo]\nsweeps = 10\n");                // not read from TOML yet
    rejects(solver + "[monte_carlo]\ntemperatur = 1\n");                       // no such label
    rejects(solver + "[output]\ndirectory = \"results\"\n");                   // no such table
    rejects(solver + "SWEEPS = 10\n");                                         // a key outside the tables
    rejects(solver + "[monte_carlo.parameters]\nT = 1\n");                     // no free parameters here
    rejects(solver + "[model.parameters]\nT = 1\n");                           // T is monte_carlo.temperature
    rejects(solver + "[lattice.parameters]\nJ = 1\n[model.parameters]\nJ = 2\n"); // J set twice
    rejects(solver + "[model.parameters]\nJ = true\n");                        // booleans are not values
    rejects(solver + "[model.parameters]\nJ = [[1, 0], [0, 1]]\n");            // nor nested arrays
    rejects(solver + "[model.parameters]\nJ = inf\n");
    rejects(solver + "[monte_carlo]\ntemperature = [0.5, 1]\n");              // a label takes one value                         // nor infinities
    rejects(solver + "[[runs]]\nmonte_carlo.temperatur = 1\n");               // labels are checked in runs
    rejects(solver + "[model]\nname = \"Ising\"\nname = \"XY\"\n");           // not valid TOML
    rejects(solver + "[sweep]\nmonte_carlo.temperatur = [1, 2]\n");          // labels are checked in sweeps
    rejects(solver + "[sweep]\nmonte_carlo.temperature = 1\n");              // a sweep takes an array
    rejects(solver + "[sweep]\nmonte_carlo.temperature = []\n");             // of one or more values
    rejects(solver + "[sweep]\n");                                            // and has at least one
    rejects(solver + "[monte_carlo]\ntemperature = 1\n[sweep]\nmonte_carlo.temperature = [1, 2]\n"); // set and swept
    rejects(solver + "[sweep]\nmonte_carlo.temperature = [1, 2]\n[[runs]]\nmonte_carlo.seed = 1\n"); // both

    auto const two_runs = write(dir, "runs.toml", spinmc_toml);
    EXPECT_THROW(alps::read_parameter_file(two_runs), std::runtime_error);
    EXPECT_THROW(alps::read_params_file(two_runs), std::runtime_error);
}

}
