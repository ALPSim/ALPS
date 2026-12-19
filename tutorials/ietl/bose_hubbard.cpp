// SPDX-License-Identifier: MIT
//
// Tutorial IETL-07: Mott gap and Hubbard bands of the Bose-Hubbard chain with the
// Jacobi-Davidson algorithm.

#include <ietl/interface/eigen.h>

#include <boost/random/lagged_fibonacci.hpp>

#include <cmath>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <vector>

using Vector = Eigen::VectorXd;

// H = -t sum_i (b+_i b_(i+1) + h.c.) + U/2 sum_i n_i (n_i - 1), open chain with
// L sites and L bosons, stored as a list of matrix elements.
class BoseHubbard {
public:
    BoseHubbard(int L, double t, double U)
    {
        std::vector<int> n(L, 0);
        fill(n, 0, L);
        diagonal = Vector::Zero(states.size());
        for (unsigned k = 0; k < states.size(); ++k) {
            n = states[k];
            for (int i = 0; i < L; ++i)
                diagonal[k] += U / 2 * n[i] * (n[i] - 1);
            for (int i = 0; i + 1 < L; ++i)
                if (n[i + 1] > 0) { // move a boson from i+1 to i; multiply() adds the reverse
                    const double value = -t * std::sqrt((n[i] + 1.) * n[i + 1]);
                    ++n[i]; --n[i + 1];
                    hops.push_back({index.at(n), k, value});
                    --n[i]; ++n[i + 1];
                }
        }
    }
    unsigned dimension() const { return states.size(); }
    void multiply(Vector const& x, Vector& y) const
    {
        y = diagonal.cwiseProduct(x);
        for (Hop const& h : hops) {
            y[h.to] += h.value * x[h.from];
            y[h.from] += h.value * x[h.to];
        }
        ++products;
    }
    Vector diagonal;
    mutable unsigned products = 0; // number of matrix-vector products
private:
    void fill(std::vector<int>& n, unsigned site, int bosons)
    {
        if (site + 1 == n.size()) {
            n[site] = bosons;
            index[n] = states.size();
            states.push_back(n);
            return;
        }
        for (n[site] = 0; n[site] <= bosons; ++n[site])
            fill(n, site + 1, bosons - n[site]);
    }
    struct Hop { unsigned to, from; double value; };
    std::vector<Hop> hops;
    std::vector<std::vector<int>> states;
    std::map<std::vector<int>, unsigned> index;
};

// Start vector: one boson on each site, plus a little of all other states. IETL
// asks a generator for the elements one after the other.
class MottState {
public:
    explicit MottState(BoseHubbard const& h) : site(0), k(0)
    {
        for (unsigned i = 1; i < h.dimension(); ++i)
            if (h.diagonal[i] < h.diagonal[site])
                site = i;
    }
    double operator()() { const double r = 0.01 * random(); return k++ == site ? 1 : r; }
private:
    unsigned site, k;
    boost::lagged_fibonacci607 random;
};

// Approximate inverse of H - theta: that of its diagonal
struct DiagonalPreconditioner {
    DiagonalPreconditioner(BoseHubbard const& h, double theta) : inverse(h.dimension())
    {
        for (unsigned k = 0; k < inverse.size(); ++k)
            inverse[k] = 1 / (h.diagonal[k] - theta);
    }
    Vector inverse;
};

// The products that the IETL solvers call. Declare them before including them.
namespace ietl {
inline void mult(BoseHubbard const& h, Vector const& x, Vector& y) { h.multiply(x, y); }
inline void mult(DiagonalPreconditioner const& k, Vector const& x, Vector& y)
{
    y = k.inverse.cwiseProduct(x);
}
}

#include <ietl/gmres.h>
#include <ietl/iteration.h>
#include <ietl/jd.h>
#include <ietl/lanczos.h>
#include <ietl/vectorspace.h>

using Space = ietl::vectorspace<Vector>;

int main()
{
    const int L = 7;
    boost::lagged_fibonacci607 gen; // random start vector

    std::printf("# ground state and gap: matrix-vector products\n");
    std::printf("#  U/t  E0             gap         Lanczos  JD  JD+preconditioner\n");
    for (double U : {10., 20., 40., 80.}) {
        const BoseHubbard h(L, 1., U);
        Space space(h.dimension());

        ietl::lanczos<BoseHubbard, Space> lanczos(h, space);
        ietl::lanczos_iteration_nlowest<double> lanczos_iter(2000, 2);
        lanczos.calculate_eigenvalues(lanczos_iter, gen);
        if (lanczos_iter.error_code() != 0)
            throw std::runtime_error("the Lanczos algorithm did not converge");
        const unsigned lanczos_products = h.products;

        h.products = 0;
        ietl::jd<BoseHubbard, Space> plain(h, space);
        ietl::jd_iteration<double> plain_iter(500); // throws if it needs more steps
        MottState start(h);
        plain.eigensystem(plain_iter, start, 2, ietl::ietl_gmres(5));
        const unsigned plain_products = h.products;

        h.products = 0;
        ietl::jd<BoseHubbard, Space> jd(h, space);
        ietl::jd_iteration<double> jd_iter(500);
        DiagonalPreconditioner preconditioner(h, -1.);
        jd.eigensystem(jd_iter, start, 2, preconditioner, ietl::ietl_gmres(5));

        std::printf("%6.0f  %.9f  %.6f  %7u  %4u  %4u\n", U, jd.eigenvalue(0),
                    jd.eigenvalue(1) - jd.eigenvalue(0), lanczos_products, plain_products, h.products);
        for (int i = 0; i < 2; ++i)
            if (std::abs(jd.eigenvalue(i) - lanczos.eigenvalues()[i]) > 1e-6
                || std::abs(plain.eigenvalue(i) - lanczos.eigenvalues()[i]) > 1e-6)
                throw std::runtime_error("Lanczos and Jacobi-Davidson disagree");
    }

    // Interior levels: the lower edges of the Hubbard bands at U, 2U, 3U
    const double U = 40;
    const BoseHubbard h(L, 1., U);
    Space space(h.dimension());
    std::printf("\n# U/t = %.0f: first levels above a target in the gaps\n# target  levels\n", U);
    for (double target : {U / 2, 3 * U / 2}) {
        ietl::jd<BoseHubbard, Space> jd(h, space);
        ietl::jd_iteration<double> iter(1000, 20, 40); // steps, smallest and largest search space
        ietl::ietl_gmres gmres(30);
        jd.eigensystem_harmonic(iter, gen, 3, target, gmres);
        std::printf("%7.0f", target);
        for (int i = 0; i < 3; ++i) std::printf("  %.7f", jd.eigenvalue(i));
        std::printf("\n");
    }
}
