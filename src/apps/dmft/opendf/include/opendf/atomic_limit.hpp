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

namespace opendf {

/// The exact solution of the half-filled Hubbard atom (mu = U/2) as a dual fermion input:
/// Green's function, the full vertex in the density and magnetic channels, and the
/// hybridization function Delta = 2 dim t^2 g of a hypercubic lattice in the strong-coupling
/// limit. Frequencies: fermionic n = -nfermionic ... nfermionic-1, bosonic |m| < nbosonic.
df_input atomic_limit_input(double U, double beta, int nfermionic, int nbosonic, int dim = 2, double t = 1.0);

} // namespace opendf
