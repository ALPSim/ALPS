// SPDX-License-Identifier: MIT
//
// Tutorial IETL-01: free energy of the 2D Ising model on an infinite strip of
// width L, from the largest eigenvalue of the transfer matrix (power method).

#include <ietl/interface/eigen.h>

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

using Vector = Eigen::VectorXd;

// Symmetric transfer matrix sqrt(D) F sqrt(D). Bit i of a state is spin i.
// D holds the bonds around the strip, F the bonds along it.
class TransferMatrix {
public:
    TransferMatrix(int L, double K) : L(L), K(K), sqrt_d(1u << L)
    {
        for (unsigned s = 0; s < sqrt_d.size(); ++s) {
            int bonds = 0; // sum of s_i s_(i+1), periodic
            for (int i = 0; i < L; ++i)
                bonds += ((s >> i) & 1) == ((s >> ((i + 1) % L)) & 1) ? 1 : -1;
            sqrt_d[s] = std::exp(K * bonds / 2);
        }
    }
    void multiply(Vector const& x, Vector& y) const
    {
        y.resize(x.size());
        for (unsigned s = 0; s < x.size(); ++s)
            y[s] = sqrt_d[s] * x[s];
        // F is a product of 2x2 matrices, one for each spin
        const double same = std::exp(K), flipped = std::exp(-K);
        for (int i = 0; i < L; ++i)
            for (unsigned s = 0; s < x.size(); ++s)
                if (!((s >> i) & 1)) {
                    const double down = y[s], up = y[s | 1u << i];
                    y[s] = same * down + flipped * up;
                    y[s | 1u << i] = flipped * down + same * up;
                }
        for (unsigned s = 0; s < x.size(); ++s)
            y[s] *= sqrt_d[s];
    }
private:
    int L;
    double K;
    std::vector<double> sqrt_d;
};

// The product that the IETL solvers call. Declare it before including them.
namespace ietl {
inline void mult(TransferMatrix const& t, Vector const& x, Vector& y) { t.multiply(x, y); }
}

#include <ietl/iteration.h>
#include <ietl/power.h>
#include <ietl/vectorspace.h>
#include <boost/random/lagged_fibonacci.hpp>

struct Result { double lambda; unsigned steps; };

Result largest_eigenvalue(int L, double K)
{
    TransferMatrix t(L, K);
    ietl::vectorspace<Vector> space(1u << L);
    boost::lagged_fibonacci607 gen; // random numbers in [0,1)
    ietl::basic_iteration<double> iter(100000, 1e-10); // steps, relative tolerance
    const auto result = ietl::power(t, gen, iter, space);
    if (iter.error_code() != 0)
        throw std::runtime_error("the power method did not converge");
    return {result.first, iter.iterations()};
}

// Exact results of Kaufman, Phys. Rev. 76, 1232 (1949)
double sum_gamma(int L, double K, int first)
{
    const double pi = std::acos(-1.);
    double sum = 0;
    for (int q = first; q < 2 * L; q += 2)
        sum += q == 0 ? 2 * K + std::log(std::tanh(K)) // negative above Tc
                      : std::acosh(std::cosh(2 * K) / std::tanh(2 * K) - std::cos(pi * q / L));
    return sum;
}
double exact_free_energy(int L, double K)
{
    return std::log(2 * std::sinh(2 * K)) / 2 + sum_gamma(L, K, 1) / (2 * L);
}
double exact_correlation_length(int L, double K)
{
    return 2 / (sum_gamma(L, K, 1) - sum_gamma(L, K, 0));
}

int main()
{
    const double pi = std::acos(-1.);
    const double Kc = std::log(1 + std::sqrt(2.)) / 2;
    const double catalan = 0.915965594177219;
    const double bulk = std::log(2.) / 2 + 2 * catalan / pi; // Onsager, at Kc

    std::printf("# critical point, K = %.8f\n", Kc);
    std::printf("#  L  ln(lambda)/L    exact           steps    c\n");
    for (int L = 4; L <= 14; L += 2) {
        const Result r = largest_eigenvalue(L, Kc);
        const double f = std::log(r.lambda) / L;
        std::printf("%4d  %.10f  %.10f  %5u  %.5f\n", L, f, exact_free_energy(L, Kc), r.steps,
                    6 * L * L / pi * (f - bulk));
        if (std::abs(f - exact_free_energy(L, Kc)) > 1e-8)
            throw std::runtime_error("the free energy differs from the exact one");
    }

    std::printf("\n# L = 10, steps and correlation length\n");
    std::printf("#  T/Tc   steps        xi   steps/xi\n");
    for (double T : {2., 1.5, 1.2, 1.1, 1., 0.95, 0.9}) {
        const Result r = largest_eigenvalue(10, Kc / T);
        const double xi = exact_correlation_length(10, Kc / T);
        std::printf("%7.2f  %6u  %8.3f  %9.2f\n", T, r.steps, xi, r.steps / xi);
    }
}
