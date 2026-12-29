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

#include <string>
#include <vector>

namespace opendf {

/// Tight-binding lattices known to opendf. The lattice is chosen at run time.
///
///   hypercubic (dim = 1..4):  e(k) = -2t sum_i cos k_i
///   triangular (dim = 2):     e(k) = -2t (cos kx + cos ky) - 2t' cos(kx - ky)
///   square_nnn (dim = 2):     e(k) = -2t (cos kx + cos ky) - 4t' cos kx cos ky
///
/// t' has to be 0 for the hypercubic lattices, which do not have it.
class lattice {
public:
    enum class kind { hypercubic, triangular, square_nnn };

    lattice(kind k, int dim, double t, double tp = 0.0);

    /// Lattice by name: cubic1d, cubic2d (or square), cubic3d, cubic4d, triangular, square_nnn.
    static lattice from_name(std::string const& name, double t, double tp = 0.0);
    static std::vector<std::string> names();

    kind type() const { return kind_; }
    int dim() const { return dim_; }
    double t() const { return t_; }
    double tp() const { return tp_; }

    /// Dispersion at a point k (dim() components).
    double dispersion(const double* k) const;
    double dispersion(std::vector<double> const& k) const;
    /// The exact average of e(k)^2 over the Brillouin zone.
    double dispersion_square_average() const;

    /// Maps a point of an n x ... x n mesh (k_i = 2 pi idx_i / n) to a symmetry-equivalent
    /// representative. Equivalent points have the same dispersion at every momentum transfer.
    std::vector<int> symmetric_point(std::vector<int> idx, int n) const;

private:
    kind kind_;
    int dim_;
    double t_, tp_;
};

/// An n^dim mesh over the Brillouin zone, k_i = 2 pi i / n. Points are numbered in
/// row-major order: flat = ((i_0 n + i_1) n + ...) + i_{dim-1}.
struct kmesh {
    int dim = 0;
    int n = 0;

    kmesh() = default;
    kmesh(int dim_, int n_);

    int size() const { return total_; }
    double value(int i) const;
    std::vector<int> indices(int flat) const;
    int flat(std::vector<int> const& idx) const;
    /// Index of the mesh value nearest to k (modulo 2 pi).
    int nearest(double k) const;

private:
    int total_ = 0;
};

/// The groups of symmetry-equivalent mesh points. Each group lists the flat indices of its
/// members, with the representative (lattice::symmetric_point) first.
std::vector<std::vector<int>> symmetry_classes(lattice const& lat, kmesh const& mesh);

} // namespace opendf
