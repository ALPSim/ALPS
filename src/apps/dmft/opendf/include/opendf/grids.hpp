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

#include <complex>
#include <vector>

namespace opendf {

constexpr double pi = 3.14159265358979323846;

/// A contiguous range of Matsubara frequencies,
/// i(2n+1)pi/beta (fermionic) or i 2n pi/beta (bosonic), for n = n_min, ..., n_max.
struct matsubara_grid {
    bool fermionic = true;
    double beta = 1.0;
    int n_min = 0;
    int size = 0;

    matsubara_grid() = default;
    /// Frequencies n_min, ..., n_min + size - 1.
    matsubara_grid(bool fermionic_, double beta_, int n_min_, int size_)
        : fermionic(fermionic_), beta(beta_), n_min(n_min_), size(size_) {}

    /// Largest Matsubara index on the grid.
    int n_max() const { return n_min + size - 1; }
    /// Matsubara index of the grid point at position i.
    int n(int i) const { return n_min + i; }
    /// The frequency (imaginary) at position i.
    std::complex<double> value(int i) const;
    bool contains(int n_) const { return n_ >= n_min && n_ <= n_max(); }
    /// Position of Matsubara index n_; throws if it is not on the grid.
    int index(int n_) const;
    std::vector<std::complex<double>> values() const;

    /// Build the grid from stored frequency values and check that they are
    /// consecutive Matsubara frequencies. A grid with a single point carries no
    /// information on beta, so beta_hint is used (and required) then.
    static matsubara_grid from_values(std::vector<std::complex<double>> const& values, bool fermionic,
                                      double beta_hint = 0.0);

    bool operator==(matsubara_grid const& r) const;
    bool operator!=(matsubara_grid const& r) const { return !(*this == r); }
};

} // namespace opendf
