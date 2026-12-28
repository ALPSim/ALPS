// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// Exact thermal averages of an open chain of classical unit spins.
//
// For H = -J sum_i s_i.s_{i+1} on an open chain the relative orientations of
// neighbouring spins are independent, so with K = J/T every bond has the same
// <c> = <s_i.s_{i+1}> and <c^2>, and <s_i.s_j> = <c>^|i-j|:
//
//     Ising       <c> = tanh K,            <c^2> = 1
//     XY          <c> = I1(K)/I0(K),       <c^2> = (1 + I2(K)/I0(K)) / 2
//     Heisenberg  <c> = coth K - 1/K,      <c^2> = 1 - 2 <c> / K
#pragma once

#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <utility>

namespace classical_chain {

// The modified Bessel function I_n(k) from its power series.
inline double bessel_i(int n, double k) {
    double sum = 0;
    for (int m = 0; m < 60; ++m)
        sum += std::pow(k / 2, 2 * m + n) / (std::tgamma(m + 1.) * std::tgamma(m + n + 1.));
    return sum;
}

// <c> and <c^2> of one bond at K = J/T.
inline std::pair<double, double> bond(const std::string& model, double k) {
    if (model == "Ising")
        return {std::tanh(k), 1.};
    if (model == "XY") {
        const double i0 = bessel_i(0, k);
        return {bessel_i(1, k) / i0, (1 + bessel_i(2, k) / i0) / 2};
    }
    if (model == "Heisenberg") {
        const double c = 1 / std::tanh(k) - 1 / k;
        return {c, 1 - 2 * c / k};
    }
    throw std::invalid_argument("classical_chain: no model " + model);
}

// <M^2> / L^2 with M = sum_i s_i, or sum_i (-1)^i s_i if staggered.
inline double magnetization_squared(const std::string& model, double k, int length, bool staggered = false) {
    const double c = bond(model, k).first * (staggered ? -1 : 1);
    double sum = 0;
    for (int i = 0; i < length; ++i)
        for (int j = 0; j < length; ++j)
            sum += std::pow(c, std::abs(i - j));
    return sum / (double(length) * length);
}

// <H> / L.
inline double energy_density(const std::string& model, double k, double coupling, int length) {
    return -coupling * (length - 1) * bond(model, k).first / length;
}

// (<H^2> - <H>^2) / (T^2 L); the bond terms are independent.
inline double specific_heat(const std::string& model, double k, int length) {
    const auto [c, c2] = bond(model, k);
    return k * k * (length - 1) * (c2 - c * c) / length;
}

} // namespace classical_chain
