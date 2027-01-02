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

#include "opendf/atomic_limit.hpp"

#include <cmath>
#include <stdexcept>

namespace opendf {

df_input atomic_limit_input(double U, double beta, int nfermionic, int nbosonic, int dim, double t)
{
    if (!(beta > 0)) throw std::invalid_argument("beta must be positive");
    if (dim < 1) throw std::invalid_argument("dim must be at least 1");
    if (nfermionic < 1 || nbosonic < 1) throw std::invalid_argument("atomic_limit_input: empty frequency grid");
    using cd = std::complex<double>;
    df_input in;
    in.fgrid = matsubara_grid(true, beta, -nfermionic, 2 * nfermionic);
    in.bgrid = matsubara_grid(false, beta, -nbosonic + 1, 2 * nbosonic - 1);
    const int nw = in.fgrid.size;

    const double mult = beta * U * U / 4.0;
    auto lambda = [U](cd w) { return 1.0 - U * U / 4.0 / w / w; };
    const double exp_bu2 = std::exp(beta * U / 2.0);
    const double inv_exp_bu2 = std::exp(-beta * U / 2.0);

    in.density_vertex.resize(in.bgrid.size);
    in.magnetic_vertex.resize(in.bgrid.size);
    for (int ib = 0; ib < in.bgrid.size; ++ib) {
        const int m = in.bgrid.n(ib);
        const cd W = in.bgrid.value(ib);
        matrix_type f_uu(nw, nw), f_ud(nw, nw);
        for (int i1 = 0; i1 < nw; ++i1)
            for (int i2 = 0; i2 < nw; ++i2) {
                const int n1 = in.fgrid.n(i1), n2 = in.fgrid.n(i2);
                const cd w1 = in.fgrid.value(i1);
                const cd w2 = w1 + W;
                const cd w3 = in.fgrid.value(i2) + W;
                const cd w4 = in.fgrid.value(i2);
                const double delta_W_0 = (m == 0);
                const double delta_w1_w4 = (n1 == n2);
                // w1 = -w3. (The original generator tested w2 = -w3, which is the same at W = 0
                // only and breaks the crossing symmetry of the vertex at W != 0.)
                const double delta_w1_mw3 = (n1 == -(n2 + m) - 1);

                f_uu(i1, i2) = mult * (delta_W_0 - delta_w1_w4) * lambda(w1) * lambda(w3);
                f_ud(i1, i2) = -U - std::pow(U, 3) / 8.0 * (w1 * w1 + w2 * w2 + w3 * w3 + w4 * w4) / (w1 * w2 * w3 * w4)
                               + 3.0 * std::pow(U, 5) / 16.0 / (w1 * w2 * w3 * w4)
                               + mult / (1.0 + exp_bu2) * (2.0 * delta_w1_mw3 + delta_W_0) * lambda(w2) * lambda(w3)
                               - mult / (1.0 + inv_exp_bu2) * (2.0 * delta_w1_w4 + delta_W_0) * lambda(w1) * lambda(w3);
            }
        in.density_vertex[ib] = f_uu + f_ud;
        in.magnetic_vertex[ib] = f_uu - f_ud;
    }

    in.gw.resize(nw);
    in.delta.resize(nw);
    for (int i = 0; i < nw; ++i) {
        const cd w = in.fgrid.value(i);
        in.gw[i] = 0.5 / (w - U / 2.0) + 0.5 / (w + U / 2.0);
        in.delta[i] = in.gw[i] * 2.0 * double(dim) * t * t;
    }
    in.check();
    return in;
}

} // namespace opendf
