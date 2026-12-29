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

#include "opendf/grids.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace opendf {

std::complex<double> matsubara_grid::value(int i) const
{
    return std::complex<double>(0.0, (2.0 * n(i) + (fermionic ? 1.0 : 0.0)) * pi / beta);
}

int matsubara_grid::index(int n_) const
{
    if (!contains(n_))
        throw std::out_of_range("Matsubara index " + std::to_string(n_) + " is not on the grid [" + std::to_string(n_min)
                                + ", " + std::to_string(n_max()) + "]");
    return n_ - n_min;
}

std::vector<std::complex<double>> matsubara_grid::values() const
{
    std::vector<std::complex<double>> out(size);
    for (int i = 0; i < size; ++i) out[i] = value(i);
    return out;
}

matsubara_grid matsubara_grid::from_values(std::vector<std::complex<double>> const& v, bool fermionic,
                                           double beta_hint)
{
    if (v.empty()) throw std::invalid_argument("Empty Matsubara grid");
    double beta = beta_hint;
    if (v.size() > 1) {
        const double spacing = (v[1] - v[0]).imag();
        if (!(spacing > 0)) throw std::invalid_argument("Matsubara grid is not in ascending order");
        beta = 2.0 * pi / spacing;
        if (beta_hint > 0 && std::abs(beta - beta_hint) > 1e-8 * beta_hint)
            throw std::invalid_argument("Matsubara grids with different temperatures: beta = " + std::to_string(beta)
                                        + " and " + std::to_string(beta_hint));
    }
    if (!(beta > 0)) throw std::invalid_argument("Cannot determine beta from a single Matsubara frequency");
    const double shift = fermionic ? 1.0 : 0.0;
    const double n0 = (v[0].imag() * beta / pi - shift) / 2.0;
    matsubara_grid out(fermionic, beta, static_cast<int>(std::lround(n0)), static_cast<int>(v.size()));
    for (int i = 0; i < out.size; ++i) {
        if (std::abs(v[i] - out.value(i)) > 1e-8 * (1.0 + std::abs(out.value(i))))
            throw std::invalid_argument(std::string("Not a contiguous ") + (fermionic ? "fermionic" : "bosonic")
                                        + " Matsubara grid: point " + std::to_string(i) + " is off");
    }
    return out;
}

bool matsubara_grid::operator==(matsubara_grid const& r) const
{
    return fermionic == r.fermionic && n_min == r.n_min && size == r.size
           && std::abs(beta - r.beta) <= 1e-8 * std::abs(beta);
}

} // namespace opendf
