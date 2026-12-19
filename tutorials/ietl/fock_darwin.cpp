// SPDX-License-Identifier: MIT
//
// Tutorial IETL-05: an electron in a quantum dot in a magnetic field, on a grid.
// Complex Hermitian matrix; units hbar = m = omega_0 = e = 1.

#include <ietl/interface/eigen.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <stdexcept>
#include <vector>

using Scalar = std::complex<double>;
using Vector = Eigen::VectorXcd; // elements of type Scalar

// H = (p + A)^2 / 2 + r^2 / 2 on an N x N grid in a box of size R x R, with the
// wave function zero outside. A = (-B y, 0): hopping along x picks up a phase.
class QuantumDot {
public:
    QuantumDot(int N, double R, double B) : N(N), a(R / (N + 1)), phase(N), r2(N)
    {
        for (int i = 0; i < N; ++i) {
            const double y = (i + 1) * a - R / 2;
            phase[i] = std::polar(1., -B * y * a);
            r2[i] = y * y;
        }
    }
    void multiply(Vector const& x, Vector& y) const
    {
        y.resize(x.size());
        const double t = 1 / (2 * a * a);
        for (int j = 0; j < N; ++j)     // y direction
            for (int i = 0; i < N; ++i) { // x direction
                const int k = i + N * j;
                Scalar sum = (4 * t + (r2[i] + r2[j]) / 2) * x[k];
                if (i + 1 < N) sum -= t * phase[j] * x[k + 1];
                if (i > 0)     sum -= t * std::conj(phase[j]) * x[k - 1];
                if (j + 1 < N) sum -= t * x[k + N];
                if (j > 0)     sum -= t * x[k - N];
                y[k] = sum;
            }
    }
private:
    int N;
    double a;
    std::vector<Scalar> phase;
    std::vector<double> r2;
};

// The product that the IETL solvers call. Declare it before including them.
namespace ietl {
inline void mult(QuantumDot const& h, Vector const& x, Vector& y) { h.multiply(x, y); }
}

#include <ietl/iteration.h>
#include <ietl/lanczos.h>
#include <ietl/vectorspace.h>
#include <boost/random/lagged_fibonacci.hpp>

using Space = ietl::vectorspace<Vector>;

// random numbers for complex vectors
struct ComplexGenerator {
    boost::lagged_fibonacci607 gen;
    Scalar operator()()
    {
        const double re = gen() - 0.5;
        return Scalar(re, gen() - 0.5);
    }
};

std::vector<double> lowest_levels(int N, double B, unsigned n, unsigned& steps)
{
    QuantumDot h(N, 12., B);
    Space space(N * N);
    ietl::lanczos<QuantumDot, Space> solver(h, space);
    const double tolerance = 1e-12;
    const unsigned check_each = 20; // the test costs more than a step: not after every one
    ietl::lanczos_nlowest_better<double> iter(5000, n, tolerance, tolerance, check_each);
    solver.calculate_eigenvalues(iter, ComplexGenerator());
    if (iter.error_code() != 0)
        throw std::runtime_error("the Lanczos algorithm did not converge");
    steps = iter.iterations();
    return {solver.eigenvalues().begin(), solver.eigenvalues().begin() + n};
}

// Fock, Z. Phys. 47, 446 (1928); Darwin, Proc. Camb. Phil. Soc. 27, 86 (1931)
std::vector<double> exact_levels(double B, unsigned n)
{
    std::vector<double> e;
    for (int radial = 0; radial < 10; ++radial)
        for (int l = -20; l <= 20; ++l)
            e.push_back((2 * radial + std::abs(l) + 1) * std::sqrt(1 + B * B / 4) - l * B / 2);
    std::sort(e.begin(), e.end());
    e.resize(n);
    return e;
}

int main()
{
    const unsigned n = 4;
    unsigned steps;
    std::printf("# grid 63 x 63: lowest levels, exact levels in the second line\n#   B  steps  E\n");
    for (double B : {0.5, 1., 1.5, 2., 2.5, 3.}) {
        const std::vector<double> e = lowest_levels(63, B, n, steps);
        std::printf("%5.1f  %5u", B, steps);
        for (double x : e) std::printf("  %.5f", x);
        std::printf("\n%12s", "");
        const std::vector<double> exact = exact_levels(B, n);
        for (double x : exact) std::printf("  %.5f", x);
        std::printf("\n");
        for (unsigned i = 0; i < n; ++i)
            if (std::abs(e[i] - exact[i]) > 0.05) // the grid error, see below
                throw std::runtime_error("the levels differ from the exact ones");
    }

    std::printf("\n# B = 1: grid error of the ground state\n#  N  spacing  steps  error\n");
    for (int N : {15, 31, 63, 127}) {
        const double e = lowest_levels(N, 1., 1, steps)[0];
        std::printf("%4d  %.4f  %6u  %.6f\n", N, 12. / (N + 1), steps, exact_levels(1., 1)[0] - e);
    }
}
