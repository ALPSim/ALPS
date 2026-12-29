// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// Runs of the dmrg program for the tests: write a parameter file, convert it
// with parameter2xml and run dmrg on it in a directory of the test's own.
// The test target defines DMRG_EXECUTABLE and PARAMETER2XML_EXECUTABLE; CTest
// sets ALPS_XML_PATH. dmrg needs flock, so these tests are POSIX only.
#pragma once

#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace dmrg_test {
namespace fs = std::filesystem;

// The exit status and the output (stdout and stderr) of a command.
struct Outcome {
  int status;
  std::string output;
  bool ok() const { return status == 0; }
  bool says(const std::string& text) const { return output.find(text) != std::string::npos; }
};

inline std::string quoted(const std::string& text)
{
  std::string result = "'";
  for (char c : text)
    result += c == '\'' ? std::string("'\\''") : std::string(1, c);
  return result + "'";
}

// Runs a shell command in dir.
inline Outcome shell(const fs::path& dir, const std::string& command)
{
  const std::string line = "cd " + quoted(dir.string()) + " && { " + command + "\n} 2>&1";
  FILE* pipe = popen(line.c_str(), "r");
  if (!pipe)
    throw std::runtime_error("cannot run " + line);
  std::string output;
  char buffer[4096];
  for (std::size_t n; (n = std::fread(buffer, 1, sizeof buffer, pipe)) > 0;)
    output.append(buffer, n);
  return {pclose(pipe), output};
}

inline void write(const fs::path& file, const std::string& text)
{
  std::ofstream(file) << text;
}

inline std::string read(const fs::path& file)
{
  std::ifstream in(file);
  std::ostringstream text;
  text << in.rdbuf();
  return text.str();
}

// text with its only occurrence of from replaced by to.
inline std::string replaced(std::string text, const std::string& from, const std::string& to)
{
  const std::size_t at = text.find(from);
  if (at == std::string::npos || text.find(from, at + 1) != std::string::npos)
    throw std::invalid_argument("\"" + from + "\" is not in the text exactly once");
  return text.replace(at, from.size(), to);
}

// The directory CTest gives in ALPS_XML_PATH.
inline fs::path xml_path()
{
  const char* path = std::getenv("ALPS_XML_PATH");
  if (!path)
    throw std::runtime_error("ALPS_XML_PATH is not set");
  return path;
}

// models.xml of ALPS with the given models added.
inline std::string models_with(const std::string& models)
{
  return replaced(read(xml_path() / "models.xml"), "</MODELS>", models + "</MODELS>");
}

// Writes dir/name and converts it to dir/name.in.xml.
inline void prepare(const fs::path& dir, const std::string& name, const std::string& parameters)
{
  write(dir / name, parameters);
  const Outcome run = shell(dir, quoted(PARAMETER2XML_EXECUTABLE) + " " + quoted(name));
  if (!run.ok())
    throw std::runtime_error("parameter2xml " + name + " failed:\n" + run.output);
}

// Runs dmrg on dir/name.in.xml. hook sets ALPS_DMRG_CHECKPOINT_TEST, with
// which dmrg simulates failures.
inline Outcome dmrg(const fs::path& dir, const std::string& name, const std::string& hook = "")
{
  const std::string environment = hook.empty() ? "" : "ALPS_DMRG_CHECKPOINT_TEST=" + quoted(hook) + " ";
  return shell(dir, environment + quoted(DMRG_EXECUTABLE) + " --write-xml " + quoted(name + ".in.xml"));
}

// The energy in a task's result file, or "" if there is none.
inline std::string energy(const fs::path& result)
{
  static const std::regex mean("<SCALAR_AVERAGE name=\"Energy\"><MEAN>([^<]+)</MEAN>");
  const std::string xml = read(result);
  std::smatch match;
  return std::regex_search(xml, match, mean) ? match[1].str() : std::string();
}

// The means of a VECTOR_AVERAGE in a task's result file.
inline std::vector<double> vector_means(const fs::path& result, const std::string& name)
{
  const std::string xml = read(result);
  const std::size_t begin = xml.find("<VECTOR_AVERAGE name=\"" + name + "\"");
  if (begin == std::string::npos)
    return {};
  const std::string block = xml.substr(begin, xml.find("</VECTOR_AVERAGE>", begin) - begin);
  static const std::regex mean("<MEAN>([^<]+)</MEAN>");
  std::vector<double> means;
  for (std::sregex_iterator m(block.begin(), block.end(), mean), end; m != end; ++m)
    means.push_back(std::stod((*m)[1].str()));
  return means;
}

} // namespace dmrg_test
