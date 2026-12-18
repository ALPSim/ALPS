// SPDX-License-Identifier: MIT

// Runs a program for a test and captures its exit status, output and errors.
// The test target passes the program as $<TARGET_FILE:...> in a compile
// definition. POSIX only: the command runs through /bin/sh.
#pragma once

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <sys/wait.h>

#include "alps/testing/temporary_directory.hpp"

namespace alps::testing {

struct ProgramResult {
    int status;          // exit status; 128 + n when signal n ended it
    std::string out;     // standard output
    std::string err;     // standard error
    bool ok() const { return status == 0; }
    // Whether the output or the errors contain text.
    bool says(const std::string& text) const {
        return out.find(text) != std::string::npos || err.find(text) != std::string::npos;
    }
    // Status, output and errors, for a failed assertion's message.
    std::string report() const {
        return "exit status " + std::to_string(status) + "\n--- stdout\n" + out + "--- stderr\n" + err;
    }
};

struct RunOptions {
    std::filesystem::path directory;                           // working directory; default: the current one
    std::string input;                                         // standard input
    std::vector<std::pair<std::string, std::string>> environment;  // variables set for the program
};

inline std::string shell_quoted(const std::string& text) {
    std::string result = "'";
    for (char c : text)
        result += c == '\'' ? std::string("'\\''") : std::string(1, c);
    return result + "'";
}

inline void write_file(const std::filesystem::path& file, const std::string& text) {
    std::ofstream stream(file, std::ios::binary);
    if (!(stream << text))
        throw std::runtime_error("cannot write " + file.string());
}

inline std::string read_file(const std::filesystem::path& file) {
    std::ifstream stream(file, std::ios::binary);
    if (!stream)
        throw std::runtime_error("cannot read " + file.string());
    std::ostringstream text;
    text << stream.rdbuf();
    return text.str();
}

// Runs command (the program and its arguments, not interpreted by the shell).
inline ProgramResult run_program(const std::vector<std::string>& command, const RunOptions& options = {}) {
    if (command.empty())
        throw std::invalid_argument("run_program: no command");
    const TemporaryDirectory capture;
    const auto in = capture.path() / "in", out = capture.path() / "out", err = capture.path() / "err";
    write_file(in, options.input);
    std::string line;
    if (!options.directory.empty())
        line += "cd " + shell_quoted(options.directory.string()) + " && ";
    line += "exec env";
    for (const auto& [name, value] : options.environment)
        line += " " + shell_quoted(name + "=" + value);
    for (const auto& word : command)
        line += " " + shell_quoted(word);
    line += " <" + shell_quoted(in.string()) + " >" + shell_quoted(out.string()) + " 2>" + shell_quoted(err.string());
    const int wait_status = std::system(line.c_str());
    if (wait_status == -1)
        throw std::runtime_error("cannot run " + line);
    const int status = WIFEXITED(wait_status) ? WEXITSTATUS(wait_status)
                     : WIFSIGNALED(wait_status) ? 128 + WTERMSIG(wait_status) : -1;
    return {status, read_file(out), read_file(err)};
}

// The ALPS XML directory (lattices.xml, models.xml) that alps_add_gtest sets.
inline std::filesystem::path xml_path() {
    const char* path = std::getenv("ALPS_XML_PATH");
    if (!path)
        throw std::runtime_error("ALPS_XML_PATH is not set");
    return path;
}

} // namespace alps::testing
