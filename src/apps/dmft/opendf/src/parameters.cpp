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

#include "opendf/parameters.hpp"

#include <alps/hdf5/archive.hpp>

#include <sstream>

namespace opendf {

bool has_unknown_parameters(alps::params const& p, alps::params const& known, std::set<std::string> const& records,
                            std::ostream& out)
{
    alps::params archived;
    if (p.is_restored()) {
        alps::hdf5::archive ar(p.get_archive_name(), "r");
        ar["/parameters"] >> archived;
    }
    alps::params unknown;
    for (auto const& s : p.supplied_text()) {
        if (known.defined(s.first)) continue;
        const auto old = archived.supplied_text().find(s.first);
        const bool from_archive = old != archived.supplied_text().end() && old->second == s.second;
        if (!(from_archive && records.count(s.first))) unknown.supply(s.first, s.second);
    }
    // An archive written by alps::params also restores definitions, which are not in supplied_text().
    for (auto const& v : p) {
        if (known.defined(v.first) || records.count(v.first) || p.supplied(v.first)) continue;
        std::ostringstream text;
        text << v.second;
        unknown.supply(v.first, text.str());
    }
    return unknown.has_unused(out);
}

} // namespace opendf
