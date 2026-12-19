// SPDX-License-Identifier: MIT
//
// Tutorial IETL-04: ground state vector and spin correlations of the Heisenberg
// chain.

#include "heisenberg.hpp"

#include <ietl/iteration.h>
#include <ietl/lanczos.h>
#include <ietl/vectorspace.h>
#include <boost/random/lagged_fibonacci.hpp>

#include <cmath>
#include <cstdio>
#include <iterator>
#include <stdexcept>
#include <vector>

using Space = ietl::vectorspace<Vector>;

int main()
{
    const int L = 20;
    HeisenbergChain h(L, L / 2);
    Space space(h.dimension());
    const boost::lagged_fibonacci607 gen; // both calls below start from the same vector

    ietl::lanczos<HeisenbergChain, Space> solver(h, space);
    ietl::lanczos_iteration_nlowest<double> iter(1000, 1);
    solver.calculate_eigenvalues(iter, gen);
    if (iter.error_code() != 0)
        throw std::runtime_error("the Lanczos algorithm did not converge");
    const std::vector<double> levels = solver.eigenvalues();

    std::vector<Vector> vectors;
    ietl::Info<double> info;
    solver.eigenvectors(levels.begin(), levels.begin() + 1, std::back_inserter(vectors), info, gen);
    if (info.error_info(0) != ietl::Info<double>::ok)
        throw std::runtime_error("no eigenvector");
    const Vector& psi = vectors[0];
    std::printf("# L = %d, E0 = %.9f, |H psi - E0 psi| = %.0e\n", L, levels[0], info.residual(0));

    // C(r) = <S^z_i S^z_(i+r)>, averaged over i
    std::vector<double> c(L);
    for (unsigned k = 0; k < h.dimension(); ++k)
        for (int r = 0; r < L; ++r) {
            const unsigned s = h.state(k);
            const unsigned shifted = s >> r | s << (L - r);
            int sum = 0;
            for (int i = 0; i < L; ++i)
                sum += ((s >> i) & 1) == ((shifted >> i) & 1) ? 1 : -1;
            c[r] += psi[k] * psi[k] * sum / (4. * L);
        }
    std::printf("# 3 C(1) = %.9f, E0/L = %.9f\n\n", 3 * c[1], levels[0] / L);
    if (std::abs(3 * c[1] - levels[0] / L) > 1e-8)
        throw std::runtime_error("the correlations do not give the energy");

    std::printf("#  r  C(r)\n");
    for (int r = 0; r <= L / 2; ++r)
        std::printf("%4d  %+.6f\n", r, c[r]);

    std::printf("\n# q/pi  S(q)\n");
    for (int m = 0; m <= L / 2; ++m) {
        double s_q = 0;
        for (int r = 0; r < L; ++r)
            s_q += std::cos(2 * std::acos(-1.) * m * r / L) * c[r];
        std::printf("%6.2f  %.6f\n", 2. * m / L, std::abs(s_q));
    }
}
