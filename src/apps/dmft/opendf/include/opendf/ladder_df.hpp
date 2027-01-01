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

#include "opendf/bethe_salpeter.hpp"
#include "opendf/fft.hpp"
#include "opendf/grids.hpp"
#include "opendf/lattice.hpp"
#include "opendf/process_group.hpp"

#include <Eigen/Core>

#include <functional>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace opendf {

/// A function of (k, fermionic frequency): rows are mesh points (row-major flat index),
/// columns are frequencies.
using gk_type = Eigen::ArrayXXcd;
/// A function of the fermionic frequency.
using gw_type = Eigen::ArrayXcd;

/// The solution of the impurity problem that the dual fermion calculation starts from.
struct df_input {
    matsubara_grid fgrid; ///< fermionic frequencies of g, Delta and the vertices
    matsubara_grid bgrid; ///< bosonic frequencies W of the vertices
    gw_type gw;           ///< impurity Green's function g(iw)
    gw_type delta;        ///< hybridization function Delta(iw)
    /// Full impurity vertices in the density and magnetic channels, one matrix F(nu1, nu2)
    /// per bosonic frequency: density = F_upup + F_updn, magnetic = F_upup - F_updn.
    std::vector<matrix_type> density_vertex, magnetic_vertex;

    /// Throws std::invalid_argument if the sizes do not fit together.
    void check() const;
    /// Gives the input of the root process to all.
    void broadcast(process_group const& procs);
};

struct df_parameters {
    double df_sc_mix = 1.0;       ///< mixing of the dual Green's function between iterations
    double df_sc_cutoff = 1e-7;   ///< convergence threshold for the residual of the dual Dyson equation
    int df_sc_iter = 1000;        ///< maximum number of iterations
    bool update_df_mixing = true; ///< reduce the mixing when the iterations cycle
    int nbosonic = 1;             ///< bosonic frequencies W_m with |m| < nbosonic enter the self-energy
    bool eval_bs_sc = false;      ///< solve the ladder equation by iteration instead of inversion
    int n_bs_iter = 100;          ///< maximum iterations of the ladder equation (with eval_bs_sc, or where the ladder diverges)
    double bs_mix = 1.0;          ///< mixing of the ladder-equation iterations (as n_bs_iter)
    int eigenvalue_max_iter = 0;  ///< iteration limit of the eigenvalue solver behind the ladder check (0: its default)
    std::string diff_file;        ///< convergence history file; empty for none
    bool verbose = true;
};

/// What happened in the last ladder_df::run.
struct df_status {
    bool evaluated = false;     ///< run() has completed
    int iterations = 0;
    int nbosonic = 0;           ///< bosonic frequencies |m| < nbosonic were used
    bool converged = false;     ///< the residual of the dual Dyson equation fell below df_sc_cutoff
    double diff = 0.0;          ///< the last residual: mean |G_dual from Dyson's equation - G_dual|
    double mixing = 1.0;        ///< the last mixing used
    double dmft_mismatch = 0.0; ///< max over w of |1/N sum_k G_dmft(w, k) - g(w)|
    /// Of the last iteration if converged; otherwise of the latest one that had any, since the start
    /// or the last restart, because G still contains a part of their cut-off series:
    /// number of (W, q, channel) points where the ladder series could not
    /// be summed: det(1 - V chi) was not positive, or, with eval_bs_sc, the iteration did not
    /// converge within n_bs_iter steps.
    int bs_unsummed = 0;
    /// Leading eigenvalue (largest real part) of V chi over all (W, q, channel) points used,
    /// for the final dual Green's function. NaN if it is unknown at any of them.
    double max_eigenvalue = std::numeric_limits<double>::quiet_NaN();
    /// Number of (W, q, channel) points (symmetry classes) with a leading eigenvalue >= 1: the
    /// ladder is known to diverge there.
    int divergent_points = 0;
    /// Number of (W, q, channel) points where the eigenvalue solver failed, so that it is unknown
    /// whether the ladder diverges. (The determinant does not tell: it is positive for an even
    /// number of eigenvalues above 1.)
    int unchecked_points = 0;

    /// Number of (k, w > 0) points with Im G > 0 of the lattice Green's function, which no causal
    /// solution has. It does not enter ladder_valid().
    int acausal_points = 0;

    /// False if the Green's functions or self-energies contain NaN or infinity.
    bool finite = false;

    /// True if the result is finite and was verified to be the ladder sum at every point used,
    /// that is, for |m| < nbosonic. ladder_df::check_ladder looks at other frequencies.
    bool ladder_valid() const
    {
        return evaluated && finite && bs_unsummed == 0 && divergent_points == 0 && unchecked_points == 0;
    }
};

/// The leading eigenvalues at a range of bosonic frequencies, for all q (symmetry classes) and
/// both channels. Same definitions as in df_status.
struct ladder_check {
    double max_eigenvalue = std::numeric_limits<double>::quiet_NaN();
    int divergent_points = 0;
    int unchecked_points = 0;
    bool finite = true; ///< of the susceptibilities there, where they have a value; set by the program
    bool valid() const { return finite && divergent_points == 0 && unchecked_points == 0; }
};

enum class channel { density, magnetic };
/// The ladder at one bosonic frequency W_m, for all q.
using ladder_point = std::pair<int, channel>;

/// Ladder dual fermion approximation for the paramagnetic single-band Hubbard model.
/// With several processes, run, check_ladder, leading_eigenvalues, susceptibility,
/// vertex_susceptibilities and compute_full_diag_vertex divide their work and are collective: all
/// processes call them in the same order, with the same arguments, and have the same results.
class ladder_df {
public:
    ladder_df(df_input in, lattice lat, int kpts, process_group procs = {});

    /// Sets the dual Green's function, for example to resume a calculation.
    /// cut_off_points: the bs_unsummed of the run that gd is from, which a continued run must not forget.
    void set_gd(gk_type gd, int cut_off_points = 0);

    /// Iterates the dual Green's function and self-energy to self-consistency and returns
    /// the updated hybridization function. status() tells whether the iterations converged
    /// and whether the ladder could be summed everywhere.
    gw_type run(df_parameters const& p);
    df_status const& status() const { return status_; }
    /// Throws if a vertex on bgrid does not have the frequencies |m| < nbosonic that run needs.
    static void check_nbosonic(matsubara_grid const& bgrid, int nbosonic);

    lattice const& lat() const { return lattice_; }
    kmesh const& mesh() const { return mesh_; }
    matsubara_grid const& fgrid() const { return in_.fgrid; }
    matsubara_grid const& bgrid() const { return in_.bgrid; }

    gk_type const& gd0() const { return gd0_; }         ///< bare dual Green's function
    gk_type const& gd() const { return gd_; }           ///< dual Green's function
    gk_type const& sigma_d() const { return sigma_d_; } ///< dual self-energy
    gk_type const& glat() const { return glat_; }       ///< lattice Green's function
    gk_type glat_dmft() const;                          ///< DMFT lattice Green's function
    gw_type glat_loc() const;                           ///< local part of the lattice Green's function
    /// DMFT self-energy iw + mu - Delta - 1/g. The chemical potential is not part of the
    /// input; it only shifts this output.
    gw_type sigma_dmft(double mu) const;
    /// Lattice self-energy: sigma_dmft + sigma_d / (1 + g sigma_d).
    gk_type sigma_lat(double mu) const;

    /// Dual bubble -T/N sum_k G(w, k) G(w + W_m, k + q) as a function of (q, w).
    /// Frequencies outside the grid do not contribute.
    gk_type bubbles(gk_type const& g, int m) const;

    /// Spin (magnetic) or charge (density) susceptibility at bosonic frequency W_m on the mesh.
    /// NaN where the ladder diverges or its leading eigenvalue is unknown.
    Eigen::ArrayXcd susceptibility(channel c, int m, bool add_lattice_bubble = false) const;
    /// The same at several points, without the lattice bubble. Faster if points with the same m
    /// follow each other.
    std::vector<Eigen::ArrayXcd> vertex_susceptibilities(std::vector<ladder_point> const& points) const;
    /// Adds a lattice bubble, with the weight that it has in this channel. NaN stays NaN.
    static Eigen::ArrayXcd with_bubble(channel c, Eigen::ArrayXcd vertex_part, Eigen::ArrayXcd const& bubble);
    /// The bubble of the lattice Green's function, summed over the frequencies of the grid only.
    Eigen::ArrayXcd lattice_bubble(int m) const;
    /// The bubble -T/N sum_{w, k} G(w, k) G(w + W_m, k + q) of the lattice Green's function, summed over
    /// all Matsubara frequencies, for m = 0, 1, ... up to the largest |m| of the vertex; it is the same
    /// at -m. Beyond the fermionic grid G is that of DMFT, with the high-frequency form of its
    /// self-energy from the ends of the grid. Exact at U = 0.
    std::vector<Eigen::ArrayXcd> full_lattice_bubble() const;

    /// Leading eigenvalue (largest real part) of V chi at bosonic frequency W_m for every mesh
    /// point q. An eigenvalue that reaches 1 marks an instability in that channel. NaN where
    /// the eigenvalue solver failed.
    Eigen::ArrayXcd leading_eigenvalues(channel c, int m) const;

    /// The leading eigenvalues for m_min <= m <= m_max, which must be on bgrid().
    ladder_check check_ladder(int m_min, int m_max) const;

    /// Computes the frequency-diagonal part of the ladder vertex, F(W, q; w, w), for all
    /// |m| < nbosonic (needed by fluctuation_diagnostics). Only the root process keeps it.
    void compute_full_diag_vertex(df_parameters const& p);
    /// Indexed by the position of W on bgrid(); entries of unused frequencies are empty.
    std::vector<gk_type> const& full_diag_vertex() const;

    /// Fluctuation diagnostics: the contributions of each (W, q) to the dual self-energy (first)
    /// and to the lattice self-energy (second) at the given mesh points k. Result[k][W position]
    /// is a function of (q, w). Throws if their sum over (W, q) is not the self-energy from the
    /// Fourier transform.
    std::pair<std::vector<std::vector<gk_type>>, std::vector<std::vector<gk_type>>>
    fluctuation_diagnostics(std::vector<int> const& kpoints) const;

private:
    int nw() const { return in_.fgrid.size; }
    int nk() const { return mesh_.size(); }
    matrix_type const& vertex(channel c, int m) const;
    gk_type shift(gk_type const& g, int m) const;
    gk_type real_space(gk_type const& g) const;
    /// bubbles(g, m), from real_space(g).
    gk_type real_space_bubbles(gk_type const& gr, int m) const;
    /// Puts the leading eigenvalues at these points into eigenvalue_cache_.
    void compute_eigenvalues(std::vector<ladder_point> points) const;
    /// value(p, q) at all points p and mesh points q, computed for one q of each symmetry class and
    /// divided over the processes. prepare(m) is called before the first value at W_m.
    std::vector<Eigen::ArrayXcd>
    for_all_classes(std::vector<ladder_point> const& points, std::function<void(int)> const& prepare,
                    std::function<std::complex<double>(ladder_point const&, int)> const& value) const;
    /// One evaluation of the dual self-energy from the current dual Green's function.
    gk_type dual_self_energy(df_parameters const& p, std::vector<gk_type>* store_vertex, int& unsummed,
                             double& min_det) const;
    /// The dual self-energy that belongs to the dual Green's function. Where the bare dual Green's
    /// function (nearly) vanishes, Dyson's equation does not determine it to any accuracy, and the
    /// present value is kept.
    void update_sigma_d();
    void update_lattice_gf();

    process_group procs_;
    df_input in_;
    lattice lattice_;
    kmesh mesh_;
    mesh_fft fft_;
    std::vector<std::vector<int>> classes_;
    Eigen::ArrayXd disp_;
    gk_type gd0_, gd_, sigma_d_, glat_;
    int gd_cut_off_ = 0; ///< bs_unsummed of gd_
    std::vector<gk_type> full_diag_vertex_;
    df_status status_;
    int eigenvalue_max_iter_ = 0;
    mutable std::map<ladder_point, Eigen::ArrayXcd> eigenvalue_cache_;
};

} // namespace opendf
