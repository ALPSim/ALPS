// SPDX-License-Identifier: MIT
//
// Tutorial IETL-02: ground state energy and spin gap of the Heisenberg chain
// with the Lanczos algorithm.

#include "heisenberg.hpp"

#include <ietl/iteration.h>
#include <ietl/lanczos.h>
#include <ietl/vectorspace.h>
#include <boost/random/lagged_fibonacci.hpp>

#include <cmath>
#include <cstdio>
#include <stdexcept>

using Space = ietl::vectorspace<Vector>;

struct Result { double energy, error; unsigned dimension, steps; };

Result lowest_level(int L, int n_up)
{
    HeisenbergChain h(L, n_up);
    Space space(h.dimension());
    ietl::lanczos<HeisenbergChain, Space> solver(h, space);
    ietl::lanczos_iteration_nlowest<double> iter(1000, 1); // steps, levels
    solver.calculate_eigenvalues(iter, boost::lagged_fibonacci607());
    if (iter.error_code() != 0)
        throw std::runtime_error("the Lanczos algorithm did not converge");
    return {solver.eigenvalues()[0], solver.errors()[0], h.dimension(), iter.iterations()};
}

int main()
{
    const double pi = std::acos(-1.);
    const double bulk = 0.25 - std::log(2.); // Hulthen, from the Bethe ansatz
    std::printf("#  L  dimension  steps  E0              error    E0/L       c        gap        L*gap\n");
    for (int L = 4; L <= 20; L += 2) {
        const Result singlet = lowest_level(L, L / 2);
        const Result triplet = lowest_level(L, L / 2 + 1);
        const double gap = triplet.energy - singlet.energy;
        const double c = (bulk - singlet.energy / L) * 6 * L * L / (pi * pi / 2);
        std::printf("%4d  %9u  %5u  %.9f  %.0e  %.6f  %.4f  %.6f  %.4f\n", L, singlet.dimension,
                    singlet.steps, singlet.energy, singlet.error, singlet.energy / L, c, gap, L * gap);
        if (L == 4 && std::abs(singlet.energy + 2) + std::abs(gap - 1) > 1e-9) // exact: -2 and 1
            throw std::runtime_error("the levels differ from the exact ones");
    }
    std::printf("# exact for an infinite chain: E0/L = %.6f, c = 1, gap = 0\n", bulk);
}
