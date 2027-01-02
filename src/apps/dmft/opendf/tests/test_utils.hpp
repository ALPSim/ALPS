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

#include <opendf/ladder_df.hpp>

#include <filesystem>
#include <string>
#include <unistd.h>

namespace opendf_test {

/// A file name in the temporary directory; the file is removed first.
inline std::string temp_file(std::string const& name)
{
    const std::filesystem::path path =
        std::filesystem::temp_directory_path() / ("opendf_test_" + std::to_string(::getpid()) + "_" + name);
    std::filesystem::remove(path);
    return path.string();
}

/// Parameters for a quiet run. Mixing 1, not the default 0.5: a single iteration is then a full step,
/// whose result is known, and the inputs for cycling iterations were found with it.
inline opendf::df_parameters quiet()
{
    opendf::df_parameters p;
    p.verbose = false;
    p.df_sc_mix = 1.0;
    return p;
}

/// An input with zero vertex on n = -nf ... nf-1, |m| < nb.
inline opendf::df_input empty_input(double beta, int nf, int nb)
{
    opendf::df_input in;
    in.fgrid = opendf::matsubara_grid(true, beta, -nf, 2 * nf);
    in.bgrid = opendf::matsubara_grid(false, beta, -nb + 1, 2 * nb - 1);
    in.gw = opendf::gw_type::Zero(2 * nf);
    in.delta = opendf::gw_type::Zero(2 * nf);
    in.density_vertex.assign(in.bgrid.size, opendf::matrix_type::Zero(2 * nf, 2 * nf));
    in.magnetic_vertex = in.density_vertex;
    return in;
}

} // namespace opendf_test
