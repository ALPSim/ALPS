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
#include "opendf/io.hpp"

#include <alps/hdf5/archive.hpp>

#include <cerrno>
#include <filesystem>
#include <sstream>
#include <stdexcept>
#include <system_error>

#include <unistd.h>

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

void check_arguments(int argc, char const* const* argv, alps::params const& known)
{
    std::set<std::string> flags{"help"};
    for (auto const& v : known)
        if (v.second.isType<bool>()) flags.insert(v.first);
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--") return; // only parameter files follow
        if (arg.find('=') != std::string::npos) continue;
        if (arg.substr(0, 1) == "-") {
            const std::string name = arg.substr(arg.substr(0, 2) == "--" ? 2 : 1);
            if (known.defined(name) && !flags.count(name))
                throw std::invalid_argument("Write --" + name + "=" + (i + 1 < argc ? argv[i + 1] : "value") +
                                            ", with = between the name and the value");
        } else if (std::filesystem::is_regular_file(arg)) {
            bool data = false;
            try {
                data = !alps::hdf5::archive(arg, "r").is_group("/parameters");
            } catch (std::exception const&) { // not HDF5: a parameter file
            }
            if (data) throw std::invalid_argument(arg + " has no parameters. If it is the data, write --input=" + arg);
        }
    }
}

void check_writable(std::string const& file)
{
    namespace fs = std::filesystem;
    const std::string cannot = "Cannot write output=" + file + ": ";
    if (fs::is_directory(file)) throw std::runtime_error(cannot + "it is a directory");
    const fs::path dir = fs::path(file).has_parent_path() ? fs::path(file).parent_path() : fs::path(".");
    if (::access(fs::exists(file) ? file.c_str() : dir.c_str(), W_OK) != 0)
        throw std::runtime_error(cannot + std::generic_category().message(errno));
    if (fs::is_regular_file(file) && fs::file_size(file) > 0) try {
            io::open_input(file);
        } catch (std::exception const&) {
            throw std::runtime_error(cannot + "the file exists and is not HDF5, or is still being written");
        }
}

} // namespace opendf
