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

} // namespace opendf
