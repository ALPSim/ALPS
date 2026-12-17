// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_TOML_HPP
#define ALPS_INPUT_TOML_HPP

#include <alps/parameter.h>
#include <alps/config.h>

#include <filesystem>

// Labelled TOML input. The key solver names the program, and the program's
// tables hold its parameters under readable labels, such as
// monte_carlo.temperature for T. Each label is read into the parameter it
// stands for, so the program reads a TOML file as it reads parameter text.
//
// Free-form parameters, such as lattice sizes and model couplings, go in a
// table's parameters subtable, under their own names.
//
// solver only chooses the labels: the parameters read from the file, and the
// task files parameter2xml writes from them, do not record it, and no program
// checks it.
//
// A file without [[runs]] or [sweep] is one run. Each [[runs]] table, or
// each entry of runs = [ {...}, ... ], is one run: the values of the tables
// with the run's values put over them. A [sweep] gives arrays in place of
// values, such as monte_carlo.temperature = [0.5, 1.0], and makes one run
// for every combination of them; the axis written first changes slowest.
// Each element of a sweep's array is one value, so a vector parameter is
// swept as an array of arrays: model.parameters.h = [[0, 0, 0.1], [0, 0, 0.2]]
// is two runs, and [0, 0, 0.1] would be three runs of one number each. A
// swept value must not also be set in the tables, and a file has [[runs]] or
// [sweep], not both.
//
// Strings stay text, so expressions such as "1/beta" are evaluated by the
// program as in parameter text. Numbers are written as text that reads back
// to the same value. In a parameters table, an array of numbers or strings
// becomes its elements separated by spaces, as spinmc reads its coupling
// matrices; a label takes one value. Booleans, dates,
// nested arrays and labels a program does not have are rejected.
//
// Read only by spinmc so far; see alps/input/spinmc.hpp for its labels.
namespace alps { namespace input {

    ALPS_DECL ParameterList read_toml_parameter_list(std::filesystem::path const & filename);

} }

#endif
