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
    double t = 0, tprime = 0; ///< hopping of the run
    double mu_parameter = 0;  ///< MU of the run. ctaux does not use it; the chemical potential is that of g0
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

/// Throws unless the run was for this lattice: hopping parameters, and the second moment of the
/// dispersion in the tail of g0, which also depends on the dimension.
void check_lattice(ctaux_data const& data, lattice const& lat);

/// The one-particle functions of one `dca` iteration: g, g0 and Sigma = 1/g0 - 1/g at
/// n = 0, 1, ..., averaged over the spins.
struct ctaux_one_particle {
    double beta = 0;
    gw_type g, g0, sigma;
    double g0_tail2 = 0, g0_tail3 = 0;
    double u2 = 0; ///< U^2, from the high-frequency tail of Sigma
    bool spin_symmetric = true; ///< g and Sigma do not depend on the spin (g0 never does)
};

/// Largest difference of 1/g0, that is, of the hybridization function Delta, between the two runs on
/// the frequencies of the vertex, relative to the smaller of max |Im Sigma| (of `reference`) and
/// max |Delta| (of either run) there. Either can be the small one: Sigma at weak coupling, Delta in
/// an insulator, where the bath matters although it is tiny compared with Sigma. Zero if the baths
/// agree to rounding errors; infinite if they differ and Sigma or Delta vanishes.
double bath_difference(ctaux_data const& data, ctaux_one_particle const& reference);

/// The staged input: the vertex F exactly as input_from_ctaux(data) gives it, with the
/// disconnected parts and legs from the g of the two-particle run, and g and the hybridization
/// function from `reference`, the converged one-particle run. Throws if beta, U^2, the chemical
/// potential or the second moment of the dispersion of the two runs differ, or if bath_difference
/// exceeds `bath_tolerance`.
df_input input_from_ctaux(ctaux_data const& data, ctaux_one_particle const& reference, double bath_tolerance);

namespace io {

/// The Greens_<iteration>.h5 of the last iteration in the directory of a sim.h5. Throws if there is none.
std::string last_greens_file(std::string const& sim_file);

/// Reads the results of `dca` iterations with `ctaux` and the two-particle measurement: G and G4
/// from sim_files[i], a sim.h5, and the bath from greens_files[i], the Greens_<iteration>.h5 of the
/// same iteration. Several pairs are runs from the same bath with different seeds; they are
/// averaged with their numbers of measurements. Throws
///  - unless each is a paramagnetic single-site Hubbard model calculation with
///    ctaux.FOURPOINT_MEAS_TYPE = MEAS_SPIN_CHANNEL_VERTEX,
///  - unless each Greens file belongs to its sim.h5: dca saves the G that ctaux measured,
///  - if the model, frequencies or baths of the pairs differ, or a seed occurs twice.
ctaux_data read_ctaux(std::vector<std::string> const& sim_files, std::vector<std::string> const& greens_files);

/// Reads G, G0 and Sigma from the Greens_<iteration>.h5 of a `dca` iteration. Throws if they do not
/// satisfy the Dyson equation.
ctaux_one_particle read_ctaux_one_particle(std::string const& greens_file);

} // namespace io
} // namespace opendf
