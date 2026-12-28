// SPDX-License-Identifier: MIT
//
// The spin-1/2 Heisenberg chain H = sum_i S_i S_(i+1), periodic, in a sector of
// fixed S^z. Shared by the tutorials IETL-02, IETL-03 and IETL-04.
#ifndef ALPS_TUTORIALS_IETL_HEISENBERG_HPP
#define ALPS_TUTORIALS_IETL_HEISENBERG_HPP

#include <ietl/interface/eigen.h>

#include <vector>

using Vector = Eigen::VectorXd;

class HeisenbergChain {
public:
    // bit i of a state is set if spin i points up
    HeisenbergChain(int L, int n_up) : L(L), index(1u << L)
    {
        for (unsigned s = 0; s < (1u << L); ++s) {
            int up = 0;
            for (int i = 0; i < L; ++i)
                up += (s >> i) & 1;
            if (up == n_up) {
                index[s] = states.size();
                states.push_back(s);
            }
        }
    }
    unsigned dimension() const { return states.size(); }
    unsigned state(unsigned k) const { return states[k]; }

    void multiply(Vector const& x, Vector& y) const
    {
        y.resize(x.size());
        for (unsigned k = 0; k < states.size(); ++k) {
            const unsigned s = states[k];
            double sum = 0;
            for (int i = 0; i < L; ++i) {
                const unsigned bond = 1u << i | 1u << ((i + 1) % L);
                const unsigned spins = s & bond;
                if (spins == 0 || spins == bond)
                    sum += x[k] / 4;                              // parallel
                else
                    sum += x[index[s ^ bond]] / 2 - x[k] / 4;     // antiparallel: flip both
            }
            y[k] = sum;
        }
    }
private:
    int L;
    std::vector<unsigned> states, index;
};

// The product that the IETL solvers call. Declare it before including them.
namespace ietl {
inline void mult(HeisenbergChain const& h, Vector const& x, Vector& y) { h.multiply(x, y); }
}

#endif
