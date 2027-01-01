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

#pragma once

#include "opendf/ladder_df.hpp"

#include <alps/hdf5/archive.hpp>

#include <string>
#include <vector>

/// HDF5 input and output. Every object is a group with
///   <path>/data            the values, a complex array in row-major order
///   <path>/grids/<i>/values  the grid of dimension i
/// which is the layout of the original OpenDF (written there by gftools).
namespace opendf {
namespace io {

/// Opens a file for reading. Throws with a short message if it is missing or not an HDF5 file.
alps::hdf5::archive open_input(std::string const& file);

/// Reads the impurity solution: <section>/gw0, gw1, delta0, delta1 as functions of the
/// fermionic frequency and the vertices <section>/F00 (up-up) and F01 (up-down) as functions
/// of (W, nu1, nu2). Throws if the two spin components differ or the grids do not match.
df_input read_input(std::string const& file, std::string const& section);

void write_input(alps::hdf5::archive& ar, std::string const& section, df_input const& in);

/// A function of the fermionic frequency.
void write(alps::hdf5::archive& ar, std::string const& path, matsubara_grid const& fgrid, gw_type const& g);
/// A function of (w, k).
void write(alps::hdf5::archive& ar, std::string const& path, matsubara_grid const& fgrid, kmesh const& mesh,
           gk_type const& g);
/// A function of k, or of the lattice vector r with real_space = true.
void write(alps::hdf5::archive& ar, std::string const& path, kmesh const& mesh, Eigen::ArrayXcd const& f,
           bool real_space = false);
/// A function of (W, w, k); empty entries are written as zeros.
void write(alps::hdf5::archive& ar, std::string const& path, matsubara_grid const& bgrid,
           matsubara_grid const& fgrid, kmesh const& mesh, std::vector<gk_type> const& f);

/// Reads a function of (w, k) and checks its grids.
gk_type read_gk(alps::hdf5::archive& ar, std::string const& path, matsubara_grid const& fgrid, kmesh const& mesh);

} // namespace io
} // namespace opendf
