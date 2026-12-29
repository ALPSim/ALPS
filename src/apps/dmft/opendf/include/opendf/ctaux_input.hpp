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
    double g0_tail3 = 0; ///< and of 1/(i w)^3
    double u = 0;        ///< interaction U of the run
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

/// The one-particle result of another run, usually the converged one-particle calculation that
/// the two-particle run started from: g, g0 and Sigma = 1/g0 - 1/g at n = 0, 1, ...
struct ctaux_one_particle {
    double beta = 0;
    gw_type g, g0, sigma;
    double g0_tail2 = 0, g0_tail3 = 0;
    double u = 0; ///< |U|, from the high-frequency tail of Sigma
};

/// Largest relative difference of the bath Green's functions of the two runs on the frequencies
/// of the vertex.
double bath_difference(ctaux_data const& data, ctaux_one_particle const& reference);

/// The staged input: the vertex F exactly as input_from_ctaux(data) gives it, with the
/// disconnected parts and legs from the g of the two-particle run, and g and the hybridization
/// function from `reference`. Throws if beta, U, the chemical potential or the second moment of
/// the lattice dispersion of the two runs differ, if their baths differ by more than
/// `bath_tolerance`, or if g, g0 and Sigma of `reference` do not satisfy the Dyson equation.
df_input input_from_ctaux(ctaux_data const& data, ctaux_one_particle const& reference, double bath_tolerance);

namespace io {

/// Reads the results of one `dca` iteration with `ctaux`: the bath Green's function from
/// `greens_file` (Greens_<iteration>.h5), and G and G4 from one or several `sim.h5` (of runs
/// from the same bath with different seeds, averaged with their numbers of measurements). Throws unless it is a
/// paramagnetic single-site calculation with ctaux.FOURPOINT_MEAS_TYPE = MEAS_SPIN_CHANNEL_VERTEX.
ctaux_data read_ctaux(std::vector<std::string> const& sim_files, std::string const& greens_file);

/// Reads G, G0 and Sigma from the Greens_<iteration>.h5 of a `dca` iteration.
ctaux_one_particle read_ctaux_one_particle(std::string const& greens_file);

} // namespace io
} // namespace opendf
