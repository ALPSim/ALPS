// SPDX-License-Identifier: MIT
//
// Tutorial IETL-08: relaxation times of exclusion processes on a ring, from the
// non-symmetric generator of the dynamics (Arnoldi algorithm).

#include <ietl/interface/eigen.h>

#include <cmath>
#include <complex>
#include <cstdio>
#include <stdexcept>
#include <vector>

using Vector = Eigen::VectorXd;

// dP/dt = M P for N particles on a ring of L sites. A particle hops to an empty
// neighbor with rate p to the right and q to the left.
class ExclusionProcess {
public:
    ExclusionProcess(int L, int N, double p, double q) : L(L), p(p), q(q), index(1u << L)
    {
        for (unsigned s = 0; s < (1u << L); ++s) {
            int n = 0;
            for (int i = 0; i < L; ++i)
                n += (s >> i) & 1;
            if (n == N) {
                index[s] = states.size();
                states.push_back(s);
            }
        }
    }
    unsigned dimension() const { return states.size(); }
    void multiply(Vector const& x, Vector& y) const
    {
        y = Vector::Zero(x.size());
        for (unsigned k = 0; k < states.size(); ++k)
            for (int i = 0; i < L; ++i) {
                const unsigned left = 1u << i, right = 1u << ((i + 1) % L);
                const unsigned pair = states[k] & (left | right);
                if (pair != left && pair != right)
                    continue; // both sites occupied or both empty
                const double flow = (pair == left ? p : q) * x[k];
                y[index[states[k] ^ (left | right)]] += flow;
                y[k] -= flow;
            }
    }
private:
    int L;
    double p, q;
    std::vector<unsigned> states, index;
};

// The product that the IETL solvers call. Declare it before including them.
namespace ietl {
inline void mult(ExclusionProcess const& m, Vector const& x, Vector& y) { m.multiply(x, y); }
}

#include <ietl/simple_arnoldi.h>
#include <ietl/vectorspace.h>
#include <boost/random/lagged_fibonacci.hpp>

using Space = ietl::vectorspace<Vector>;

// The two eigenvalues with the largest real part: 0 (steady state) and the slowest decay
std::vector<std::complex<double>> slowest_modes(int L, double p, double q, unsigned& steps)
{
    ExclusionProcess m(L, L / 2, p, q);
    Space space(m.dimension());
    boost::lagged_fibonacci607 gen;
    ietl::simple_arnoldi<ExclusionProcess, Space, boost::lagged_fibonacci607> solver(m, space, gen);
    ietl::arnoldi_iteration<double> iter(400, 2, 1e-8, 1e-8); // steps, levels, tolerances
    solver.calculate_eigenvalues(iter);
    if (iter.error_code() != 0)
        throw std::runtime_error("the Arnoldi algorithm did not converge");
    steps = iter.iterations();
    return {solver.get_eigenvalue(0), solver.get_eigenvalue(1)};
}

int main()
{
    const double pi = std::acos(-1.);
    unsigned steps;
    for (double q : {0.5, 0.}) {
        const double p = 1 - q;
        std::printf("# p = %.1f, q = %.1f, half filling\n", p, q);
        std::printf("#  L  steps  steady state  gap       exponent  %s\n", q > 0 ? "1-cos(2 pi/L)" : "gap*L^(3/2)");
        double previous = 0;
        for (int L = 6; L <= 16; L += 2) {
            const auto e = slowest_modes(L, p, q, steps);
            const double gap = -e[1].real();
            std::printf("%4d  %5u  %12.0e  %.6f  ", L, steps, std::abs(e[0]), gap);
            if (previous > 0) std::printf("%.4f", std::log(previous / gap) / std::log(L / (L - 2.)));
            else std::printf("      ");
            std::printf("    %.6f\n", q > 0 ? 1 - std::cos(2 * pi / L) : gap * std::pow(L, 1.5));
            previous = gap;
            if (std::abs(e[0]) > 1e-8 || (q > 0 && std::abs(gap - 1 + std::cos(2 * pi / L)) > 1e-6))
                throw std::runtime_error("the eigenvalues differ from the exact ones");
        }
        std::printf("\n");
    }
    std::printf("# exact for p = 1, q = 0, large L: gap*L^(3/2) = 6.509189\n");
}
