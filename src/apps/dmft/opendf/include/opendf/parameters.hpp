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

#pragma once

#include <alps/params.hpp>

#include <ostream>
#include <set>
#include <string>

namespace opendf {

/// True, after listing them on `out`, if `p` has parameters that `known` does not define, from
/// the command line, a parameter file or an archive. `records` are the values that a program adds
/// to the parameters it saves: they may come back with an archive, but cannot be given.
bool has_unknown_parameters(alps::params const& p, alps::params const& known, std::set<std::string> const& records,
                            std::ostream& out);

/// Throws for what alps::params would take for a parameter file or fail on with a stack trace: a value
/// separated from its name (--name value), and an HDF5 file without parameters, such as the input data.
void check_arguments(int argc, char const* const* argv, alps::params const& known);

/// Throws if results cannot be written to this file: no permission, a directory, or a file with other
/// content than HDF5, which would be replaced.
void check_writable(std::string const& file);

} // namespace opendf
