// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// Shared by the citation tests: the catalog's notices, from
// citations_data.inc, which .github/scripts/generate_citations.py writes and
// the citation_catalog test keeps current, and a runner that sets or removes
// ALPS_NO_CITATIONS. With CITATION_MPIEXEC (the launcher, its process-count
// flag and its preflags, separated by '|') the programs run on two processes.
#pragma once

#include <filesystem>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "alps/testing/program.hpp"

namespace citation_test {
namespace fs = std::filesystem;
using alps::testing::ProgramResult;

struct citation_entry {
    const char* component;
    const char* text;     // the startup notice
    const char* details;  // the notice of --citations
    const char* bibtex;   // the output of --bibtex
};

#include "citations_data.inc"

inline const citation_entry& catalog(const std::string& component) {
    for (const auto& entry : citation_entries)
        if (component == entry.component)
            return entry;
    throw std::invalid_argument("no citation component " + component);
}

inline std::size_t count(const std::string& text, const std::string& part) {
    std::size_t n = 0;
    for (auto at = text.find(part); at != std::string::npos; at = text.find(part, at + part.size()))
        ++n;
    return n;
}

inline std::vector<std::string> split(const std::string& text, char separator) {
    std::vector<std::string> parts;
    std::istringstream stream(text);
    for (std::string part; std::getline(stream, part, separator);)
        if (!part.empty())
            parts.push_back(part);
    return parts;
}

// The MPI launcher for two processes, or nothing.
inline std::vector<std::string> launcher() {
#ifdef CITATION_MPIEXEC
    std::vector<std::string> words = split(CITATION_MPIEXEC, '|');
    words.insert(words.begin() + 2, "2");
    return words;
#else
    return {};
#endif
}

// Runs the program in dir with the launcher, with or without
// ALPS_NO_CITATIONS. The variable is removed from the environment otherwise.
inline ProgramResult run(const fs::path& dir, std::vector<std::string> command, bool disabled,
                         const std::string& input = "") {
    std::vector<std::string> line = {"env", "-u", "ALPS_NO_CITATIONS"};
    if (disabled)
        line.push_back("ALPS_NO_CITATIONS=1");
    const auto prefix = launcher();
    line.insert(line.end(), prefix.begin(), prefix.end());
    line.insert(line.end(), command.begin(), command.end());
    return alps::testing::run_program(line, {dir, input});
}

} // namespace citation_test
