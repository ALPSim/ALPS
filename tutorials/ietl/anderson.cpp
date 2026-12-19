// SPDX-License-Identifier: MIT
//
// Tutorial IETL-06: localized states of the 1D Anderson model at a given energy,
// with inverse iteration and Rayleigh quotient iteration.

#include <ietl/interface/eigen.h>

#include <cmath>
#include <cstdio>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

using Vector = Eigen::VectorXd;

// H = sum_i e_i |i><i| - sum_i (|i><i+1| + |i+1><i|), open ends, e_i in [-W/2, W/2]
struct AndersonChain {
    AndersonChain(int L, double W, unsigned seed) : e(L)
    {
        std::mt19937 engine(seed);
        std::uniform_real_distribution<double> uniform(-W / 2, W / 2);
        for (double& x : e)
            x = uniform(engine);
    }
    std::vector<double> e;
};
// H - sigma, for the conjugate gradient solver
struct Shifted {
    AndersonChain const& h;
    double sigma;
};

// The products that the IETL solvers call. Declare them before including them.
namespace ietl {
inline void mult(Shifted const& m, Vector const& x, Vector& y)
{
    const int L = x.size();
    y.resize(L);
    for (int i = 0; i < L; ++i)
        y[i] = (m.h.e[i] - m.sigma) * x[i] - (i > 0 ? x[i - 1] : 0) - (i + 1 < L ? x[i + 1] : 0);
}
inline void mult(AndersonChain const& h, Vector const& x, Vector& y) { mult(Shifted{h, 0}, x, y); }
}

#include <ietl/cg.h>
#include <ietl/inverse.h>
#include <ietl/iteration.h>
#include <ietl/rayleigh.h>
#include <ietl/vectorspace.h>
#include <boost/random/lagged_fibonacci.hpp>

// Solve (H - sigma) y = v. H is tridiagonal: Gaussian elimination with row swaps
// is exact and takes O(L) operations.
struct TridiagonalSolver {
    void operator()(AndersonChain const& h, double sigma, Vector const& v, Vector& y) const
    {
        const int L = v.size();
        // row i of the upper triangle: d[i], u[i], w[i] in columns i, i+1, i+2
        std::vector<double> d(L), u(L, -1.), w(L, 0.);
        u[L - 1] = 0;
        y = v;
        d[0] = h.e[0] - sigma;
        for (int i = 0; i + 1 < L; ++i) {
            double below = -1, diagonal = h.e[i + 1] - sigma, right = u[i + 1];
            if (std::abs(below) > std::abs(d[i])) {
                std::swap(below, d[i]);
                std::swap(diagonal, u[i]);
                std::swap(right, w[i]);
                std::swap(y[i], y[i + 1]);
            }
            const double f = below / d[i];
            d[i + 1] = diagonal - f * u[i];
            u[i + 1] = right - f * w[i];
            y[i + 1] -= f * y[i];
        }
        if (d[L - 1] == 0)
            throw std::runtime_error("sigma is an eigenvalue");
        for (int i = L - 1; i >= 0; --i) {
            if (i + 1 < L) y[i] -= u[i] * y[i + 1];
            if (i + 2 < L) y[i] -= w[i] * y[i + 2];
            y[i] /= d[i];
        }
    }
};

// The same with conjugate gradients, for sigma below the spectrum
struct CgSolver {
    void operator()(AndersonChain const& h, double sigma, Vector const& v, Vector& y) const
    {
        const Shifted m{h, sigma};
        y = ietl::ietl_cg(10000)(m, v, v, 1e-12);
        Vector r;
        ietl::mult(m, y, r);
        if ((r - v).norm() > 1e-10)
            throw std::runtime_error("the conjugate gradient solver did not converge");
    }
};

double residual(AndersonChain const& h, double energy, Vector const& psi)
{
    Vector y;
    ietl::mult(h, psi, y);
    return (y - energy * psi).norm();
}

// A generator that returns the elements of a vector: starts a solver from it
struct StartFrom {
    Vector const& v;
    int i;
    double operator()() { return v[i++]; }
};

// An eigenstate close to the energy E: a few steps of inverse iteration to get into
// its neighborhood, then Rayleigh quotient iteration to converge fast.
Vector state_near(AndersonChain const& h, double E, ietl::vectorspace<Vector> const& space)
{
    boost::lagged_fibonacci607 gen;
    ietl::basic_iteration<double> few(5);
    const Vector v = ietl::inverse(h, gen, TridiagonalSolver(), few, E, space).second;

    StartFrom start{v, 0};
    TridiagonalSolver solver;
    ietl::basic_iteration<double> iter(100, 0., 1e-20);
    const Vector psi = ietl::rayleigh(h, start, solver, iter, space).second;
    if (iter.error_code() != 0)
        throw std::runtime_error("Rayleigh iteration did not converge");
    return psi;
}

int main()
{
    const int L = 1000;
    ietl::vectorspace<Vector> space(L);
    boost::lagged_fibonacci607 gen;

    std::printf("# L = %d, W = 2\n# method               target    energy          residual  steps\n", L);
    const AndersonChain h(L, 2., 1);
    {
        ietl::basic_iteration<double> iter(1000, 1e-10);
        const auto r = ietl::inverse(h, gen, TridiagonalSolver(), iter, 1., space);
        if (iter.error_code() != 0) throw std::runtime_error("inverse iteration did not converge");
        std::printf("inverse, elimination   1.0000  %+.10f  %.0e  %5u\n", r.first,
                    residual(h, r.first, r.second), iter.iterations());
    }
    {
        ietl::basic_iteration<double> iter(1000, 1e-10);
        const auto r = ietl::inverse(h, gen, CgSolver(), iter, -3.1, space);
        if (iter.error_code() != 0) throw std::runtime_error("inverse iteration did not converge");
        std::printf("inverse, CG           -3.1000  %+.10f  %.0e  %5u\n", r.first,
                    residual(h, r.first, r.second), iter.iterations());
    }
    {
        ietl::basic_iteration<double> iter(1000, 0., 1e-16); // tolerance for residual^2
        TridiagonalSolver solver;
        const auto r = ietl::rayleigh(h, gen, solver, iter, space);
        if (iter.error_code() != 0) throw std::runtime_error("Rayleigh iteration did not converge");
        std::printf("Rayleigh quotient        none  %+.10f  %.0e  %5u\n", r.first,
                    residual(h, r.first, r.second), iter.iterations());
    }

    // Number of sites that a state near E = 1 occupies, P = 1 / sum_i psi_i^4, against
    // the localization length for weak disorder, xi = 24 (4 - E^2) / W^2
    const int length = 4000, samples = 500;
    std::printf("\n# E = 1, L = %d, average over %d chains\n#  W      P    error     xi   P/xi\n",
                length, samples);
    const ietl::vectorspace<Vector> large(length);
    for (double W : {0.5, 0.7, 1., 1.4, 2.}) {
        double sum = 0, sum2 = 0;
        for (int seed = 1; seed <= samples; ++seed) {
            const Vector psi = state_near(AndersonChain(length, W, seed), 1., large);
            const double fourth = psi.array().pow(4).sum();
            sum += 1 / fourth;
            sum2 += 1 / (fourth * fourth);
        }
        const double mean = sum / samples, xi = 24 * 3 / (W * W);
        std::printf("%4.1f  %6.1f  %5.1f  %6.1f  %.2f\n", W, mean,
                    std::sqrt((sum2 / samples - mean * mean) / (samples - 1)), xi, mean / xi);
    }
}
