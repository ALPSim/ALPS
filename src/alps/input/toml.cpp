// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/toml.hpp>
#include "toml_labels.hpp"

#include <toml++/toml.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

namespace alps { namespace input {

    namespace {

        using detail::toml_program;
        using detail::toml_table;

        // Where a value came from, such as "monte_carlo.temperature" or
        // "model.parameters.J", and the parameter and text it gives.
        struct entry {
            std::string parameter;
            std::string value;
        };
        using entries = std::map<std::string, entry>;

        class reader {
        public:
            reader(std::filesystem::path const & file, toml_program const & program) : file_(file), program_(program) {
                for (toml_table const & table : program.tables)
                    for (auto const & label : table.labels)
                        labelled_[label.second] = table.name + "." + label.first;
            }

            [[noreturn]] void fail(toml::node const & node, std::string const & message) const {
                throw std::runtime_error(file_.string() + ":" + std::to_string(node.source().begin.line) + ": "
                                         + message);
            }

            // The tables of the program in root, or in one [[runs]] table.
            void read_tables(toml::table const & root, entries & out, bool run) const {
                for (auto && [key, node] : root) {
                    std::string const name(key.str());
                    if (!run && (name == "solver" || name == "runs"))
                        continue;
                    toml_table const * table = find_table(name);
                    if (!table)
                        fail(node, (run ? "runs." : "") + name + " is not an input of " + program_.solver
                                   + "; it reads the tables " + table_names());
                    toml::table const * values = node.as_table();
                    if (!values)
                        fail(node, name + " must be a table");
                    read_table(*table, *values, out);
                }
            }

        private:
            void read_table(toml_table const & table, toml::table const & values, entries & out) const {
                for (auto && [key, node] : values) {
                    std::string const label(key.str());
                    std::string const path = table.name + "." + label;
                    if (label == "parameters" && table.free_parameters) {
                        toml::table const * parameters = node.as_table();
                        if (!parameters)
                            fail(node, path + " must be a table");
                        for (auto && [parameter_key, parameter_node] : *parameters) {
                            std::string const parameter(parameter_key.str());
                            auto const labelled = labelled_.find(parameter);
                            if (labelled != labelled_.end())
                                fail(parameter_node, path + "." + parameter + ": set " + parameter + " as "
                                                     + labelled->second);
                            out[path + "." + parameter] = {parameter, value(parameter_node, path + "." + parameter)};
                        }
                        continue;
                    }
                    auto const found = std::find_if(table.labels.begin(), table.labels.end(),
                                                    [&](auto const & l) { return l.first == label; });
                    if (found == table.labels.end())
                        fail(node, path + " is not an input of " + program_.solver + "; [" + table.name
                                   + "] has " + label_names(table));
                    out[path] = {found->second, value(node, path)};
                }
            }

            toml_table const * find_table(std::string const & name) const {
                for (toml_table const & table : program_.tables)
                    if (table.name == name)
                        return &table;
                return nullptr;
            }

            std::string table_names() const {
                std::string names;
                for (toml_table const & table : program_.tables)
                    names += (names.empty() ? "" : ", ") + table.name;
                return names;
            }

            static std::string label_names(toml_table const & table) {
                std::string names;
                for (auto const & label : table.labels)
                    names += (names.empty() ? "" : ", ") + label.first;
                if (table.free_parameters)
                    names += " and a parameters table";
                return names;
            }

            // The shortest text that reads back to x.
            static std::string number(double x) {
                char buffer[32];
                for (int precision = 1;; ++precision) {
                    std::snprintf(buffer, sizeof buffer, "%.*g", precision, x);
                    if (precision >= 17 || std::strtod(buffer, nullptr) == x)
                        return buffer;
                }
            }

            std::string scalar(toml::node const & node, std::string const & path) const {
                if (auto const * s = node.as_string())
                    return s->get();
                if (auto const * i = node.as_integer())
                    return std::to_string(i->get());
                if (auto const * f = node.as_floating_point()) {
                    if (!std::isfinite(f->get()))
                        fail(node, path + " is not a finite number");
                    return number(f->get());
                }
                fail(node, path + ": a value is a string, a number, or an array of them");
            }

            std::string value(toml::node const & node, std::string const & path) const {
                toml::array const * array = node.as_array();
                if (!array)
                    return scalar(node, path);
                if (array->empty())
                    fail(node, path + " is an empty array");
                std::string text;
                for (toml::node const & element : *array)
                    text += (text.empty() ? "" : " ") + scalar(element, path);
                return text;
            }

            std::filesystem::path file_;
            toml_program const & program_;
            std::map<std::string, std::string> labelled_; // parameter, its label
        };

        toml_program const * find_program(std::string const & solver) {
            for (toml_program const * program : {&detail::spinmc_toml_labels()})
                if (program->solver == solver)
                    return program;
            return nullptr;
        }

        Parameters to_parameters(entries const & values, std::filesystem::path const & file) {
            std::map<std::string, std::string> source; // parameter, where it was set
            Parameters parameters;
            for (auto const & [path, e] : values) {
                auto const [previous, inserted] = source.emplace(e.parameter, path);
                if (!inserted)
                    throw std::runtime_error(file.string() + ": " + e.parameter + " is set by both "
                                             + previous->second + " and " + path);
                parameters[e.parameter] = e.value;
            }
            return parameters;
        }

    }

    ParameterList read_toml_parameter_list(std::filesystem::path const & filename) {
        toml::table root;
        try {
            root = toml::parse_file(filename.string());
        } catch (toml::parse_error const & e) {
            throw std::runtime_error(filename.string() + ":" + std::to_string(e.source().begin.line) + ": "
                                     + std::string(e.description()));
        }

        toml::node const * solver = root.get("solver");
        if (!solver || !solver->is_string())
            throw std::runtime_error(filename.string() + ": solver, the program the file is for, must be given "
                                     "as a string, such as solver = \"spinmc\"");
        toml_program const * program = find_program(solver->as_string()->get());
        if (!program)
            throw std::runtime_error(filename.string() + ":" + std::to_string(solver->source().begin.line)
                                     + ": TOML input is read only for solver = \"spinmc\"");

        reader const read(filename, *program);
        entries common;
        read.read_tables(root, common, false);

        ParameterList list;
        toml::node const * runs = root.get("runs");
        if (!runs) {
            list.push_back(to_parameters(common, filename));
            return list;
        }
        toml::array const * run_array = runs->as_array();
        if (!run_array || !run_array->is_array_of_tables() || run_array->empty())
            read.fail(*runs, "runs must be one or more [[runs]] tables");
        for (toml::node const & run : *run_array) {
            entries values = common;
            read.read_tables(*run.as_table(), values, true);
            list.push_back(to_parameters(values, filename));
        }
        return list;
    }

} }
