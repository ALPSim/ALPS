// SPDX-License-Identifier: MIT
//
// Tutorial IETL-03: ghost levels of the Lanczos algorithm and degenerate levels.

#include "heisenberg.hpp"

#include <ietl/bandlanczos.h>
#include <ietl/iteration.h>
#include <ietl/lanczos.h>
#include <ietl/vectorspace.h>
#include <boost/random/lagged_fibonacci.hpp>

#include <cstdio>
#include <stdexcept>
#include <vector>

using Space = ietl::vectorspace<Vector>;

// Copies of the lowest n distinct levels in the T matrix of band Lanczos
std::vector<int> band_lanczos(HeisenbergChain const& h, unsigned n, unsigned& steps)
{
    Space space(h.dimension());
    ietl::bandlanczos<HeisenbergChain, Space> solver(h, space, 3); // three start vectors
    ietl::bandlanczos_iteration_nlowest<double> iter(
        1000,  // largest number of steps
        1e-8,  // deflation: drop a start vector below this norm
        1e-10, // convergence
        1e-10, // two levels closer than this are copies
        true,  // discard ghosts
        n);    // number of distinct levels
    solver.calculate_eigenvalues(iter, boost::lagged_fibonacci607());
    steps = iter.iterations();
    return solver.multiplicities();
}

int main()
{
    const int L = 12;
    HeisenbergChain h(L, L / 2);
    Space space(h.dimension());
    const boost::lagged_fibonacci607 gen;
    std::printf("# L = %d, dimension %u\n", L, h.dimension());

    // Run a fixed number of steps and count the copies of the lowest levels in T.
    std::printf("\n# steps   E0             copies   E1             copies   all levels  without ghosts\n");
    for (unsigned steps : {20, 40, 80, 160, 320, 640}) {
        ietl::lanczos<HeisenbergChain, Space> solver(h, space);
        ietl::fixed_lanczos_iteration<double> iter(steps);
        solver.calculate_eigenvalues(iter, gen);
        const auto& levels = solver.eigenvalues(false); // false: keep the ghosts
        const auto& copies = solver.multiplicities(false);
        std::printf("%7u  %.9f  %6d   %.9f  %6d   %10zu  %14zu\n", steps, levels[0], copies[0],
                    levels[1], copies[1], levels.size(), solver.eigenvalues(true).size());
    }

    // Degenerate levels: Lanczos finds each level once, band Lanczos with p
    // start vectors finds up to p states of it.
    const unsigned n = 10;
    ietl::lanczos<HeisenbergChain, Space> single(h, space);
    ietl::lanczos_iteration_nlowest<double> iter(1000, n);
    single.calculate_eigenvalues(iter, gen);
    if (iter.error_code() != 0)
        throw std::runtime_error("the Lanczos algorithm did not converge");

    unsigned steps5, steps10;
    const std::vector<int> states5 = band_lanczos(h, 5, steps5);
    const std::vector<int> states10 = band_lanczos(h, 10, steps10);
    std::printf("\n# copies in band Lanczos with three start vectors, after %u and %u steps\n",
                steps5, steps10);
    for (unsigned i = 0; i < n; ++i) {
        std::printf("%2u  %.9f  ", i, single.eigenvalues()[i]);
        if (i < states5.size()) std::printf("%d", states5[i]);
        else std::printf("-");
        std::printf("  %d\n", states10[i]);
    }
}
