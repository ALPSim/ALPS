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

#include <string>
#include <vector>

namespace opendf {

/// The impurity solution of a single-site DMFT calculation with `dca` and `ctaux`, with the
/// two-particle Green's function in the particle-hole channel.
struct ctaux_data {
    double beta = 0;
    int nfermionic = 0; ///< G4 at the fermionic frequencies -nfermionic ... nfermionic-1 (ctaux.NOMEGA4)
    int nbosonic = 0;   ///< and the bosonic frequencies -nbosonic ... nbosonic (ctaux.NOMEGA4_BOSE)
    gw_type g;          ///< impurity Green's function at n = 0, 1, ..., at least nfermionic + nbosonic values
    gw_type g0;         ///< bath Green's function at the same frequencies
    double g0_tail2 = 0; ///< coefficient of 1/(i w)^2 of g0
    /// G4 as ctaux defines it, [m + nbosonic](n, n'): (1/beta) times the Fourier transform of
    /// <T c_up(w) c^+_up(w+W) c_s(w'+W) c^+_s(w')>, s = down (ud) or up (uu).
    std::vector<matrix_type> g4_ud, g4_uu;
};

/// The input of the dual fermion calculation: subtracts the disconnected parts of G4 and
/// amputates the four legs,
///   F_ss'(W; w, w') = [G4_ss' - beta g(w) g(w') delta_W0 + delta_ss' beta g(w) g(w+W) delta_ww']
///                     / [g(w) g(w+W) g(w'+W) g(w')],
/// and takes the hybridization function from g0. To lowest order F_ud = -U.
df_input input_from_ctaux(ctaux_data const& data);

namespace io {

/// Reads the results of one `dca` iteration with `ctaux`: the bath Green's function from
/// `greens_file` (Greens_<iteration>.h5), and G and G4 from one or several `sim.h5` (of runs
/// from the same bath with different seeds, averaged with their numbers of measurements). Throws unless it is a
/// paramagnetic single-site calculation with ctaux.FOURPOINT_MEAS_TYPE = MEAS_SPIN_CHANNEL_VERTEX.
ctaux_data read_ctaux(std::vector<std::string> const& sim_files, std::string const& greens_file);

} // namespace io
} // namespace opendf
