/*****************************************************************************
 *
 * ALPS DMFT Project: OpenDF
 *
 * Copyright (C) 2015-2017 by Andrey E. Antipov
 * Copyright (C) 2026 by the ALPS collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

// opendf_atomic: writes the exact solution of the half-filled Hubbard atom as an opendf input.

#include <opendf/atomic_limit.hpp>
#include <opendf/io.hpp>
#include <opendf/parameters.hpp>

#include <alps/cli.hpp>
#include <alps/hdf5/archive.hpp>
#include <alps/params.hpp>

#include <iostream>
#include <stdexcept>

namespace {

void define_parameters(alps::params& p)
{
    p.description("Atomic-limit input for opendf: Green's function, hybridization function and vertex of the "
                  "half-filled Hubbard atom.");
    p.define<double>("U", 16, "Hubbard interaction")
        .define<double>("beta", 1, "inverse temperature")
        .define<int>("nfermionic", 40, "number of positive fermionic frequencies")
        .define<int>("nbosonic", 1, "number of non-negative bosonic frequencies")
        .define<int>("dim", 2, "dimension of the hypercubic lattice, for the hybridization function: that of the lattice in opendf, 1 for "
                     "cubic1d, 2 for square, and so on")
        .define<double>("t", 1.0, "hopping, for the hybridization function: that in opendf")
        .define<std::string>("output", "output.h5", "output file")
        .define<std::string>("section", "atomic", "group of the output file to write");
}

} // namespace

int main(int argc, char* argv[])
{
    try {
        // --help, --license, --citations and --bibtex need no parameters.
        if (alps::handle_cli_information(argc, argv, "opendf", [] {
                alps::params p;
                define_parameters(p);
                p.print_help(std::cout);
            }))
            return 0;
        alps::params known;
        define_parameters(known);
        opendf::check_arguments(argc, argv, known);
        alps::params p(argc, argv);
        define_parameters(p);
        if (p.help_requested(std::cout)) return 0;
        if (opendf::has_unknown_parameters(p, known, {}, std::cerr)) {
            std::cerr << "Error: opendf_atomic does not have these parameters. See opendf_atomic --help." << std::endl;
            return 1;
        }
        const std::string output_file = p["output"], section = p["section"];
        if (section.empty()) throw std::invalid_argument("section must have a name");
        opendf::check_writable(output_file);
        const opendf::df_input in =
            opendf::atomic_limit_input(p["U"], p["beta"], p["nfermionic"], p["nbosonic"], p["dim"], p["t"]);
        std::cout << "Saving data to " << output_file << " /" << section << std::endl;
        alps::hdf5::archive ar(output_file, "w");
        opendf::io::write_input(ar, section, in);
        return 0;
    } catch (std::exception const& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
}
