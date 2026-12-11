/*****************************************************************************
 *
 * ALPS DMFT Project
 *
 * Copyright (C) 2026 by Emanuel Gull
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

// The two-particle Green's function of a small fermion system by exact
// diagonalization, for the tests of the CT-AUX two-particle measurement.
//
// For operators O_j, each an annihilator c_m or a creator c_m^+, and fermionic
// Matsubara frequencies nu_j = pi n_j / beta (n_j odd) with sum_j nu_j = 0,
//   X = int_0^beta dtau_1 ... dtau_4 exp(i sum_j nu_j tau_j) <T O_1(tau_1) ... O_4(tau_4)>
//     = beta int dtau_1 dtau_2 dtau_3 exp(i sum_{j<4} nu_j tau_j) <T O_1(tau_1) O_2(tau_2) O_3(tau_3) O_4(0)>.
// For each order tau_p1 > tau_p2 > tau_p3 of the first three times, in the
// eigenbasis of H, the term of the states a, b, c, d,
//   <a|O_p1|b><b|O_p2|c><c|O_p3|d><d|O_4|a> e^{-(beta-s1) E_a} e^{-(s1-s2) E_b} e^{-(s2-s3) E_c} e^{-s3 E_d},
// with the phases exp(i (nu_p1 s1 + nu_p2 s2 + nu_p3 s3)), integrated over
// beta > s1 > s2 > s3 > 0, is the divided difference of f(z) = exp(beta z) at
//   z = (-E_a, -E_b + i W1, -E_c + i W2, -E_d + i W3),  W1 = nu_p1, W2 = W1 + nu_p2, W3 = W2 + nu_p3
// (Hermite-Genocchi formula), times the sign of the permutation. Equal points
// (degenerate levels at equal frequencies) are handled exactly, close ones
// with the matrix exponential of the bidiagonal matrix of the points (Opitz).

#ifndef ALPS_CTAUX_EXACT_TWO_PARTICLE_HPP
#define ALPS_CTAUX_EXACT_TWO_PARTICLE_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <map>
#include <stdexcept>
#include <vector>

#include <Eigen/Dense>

namespace exact_two_particle {
typedef std::complex<double> cplx;

/// annihilation operators of M fermion modes on the 2^M Fock states, Jordan-Wigner order
inline std::vector<Eigen::MatrixXcd> annihilators(int M) {
  const int dim = 1 << M;
  std::vector<Eigen::MatrixXcd> c(M, Eigen::MatrixXcd::Zero(dim, dim));
  for (int m = 0; m < M; ++m)
    for (int s = 0; s < dim; ++s)
      if (s >> m & 1) {
        int below = 0;
        for (int b = 0; b < m; ++b) below += s >> b & 1;
        c[m](s ^ (1 << m), s) = below % 2 ? -1. : 1.;
      }
  return c;
}

/// f[z_0, ..., z_3] of f(z) = exp(beta z), from exp(beta A) of the bidiagonal A
/// with diagonal z and ones above it, by scaling and squaring
inline cplx divided_difference_opitz(const std::array<cplx, 4>& z, double beta) {
  typedef Eigen::Matrix<cplx, 4, 4> mat;
  mat A = mat::Zero();
  for (int i = 0; i < 4; ++i) {
    A(i, i) = beta * z[i];
    if (i < 3) A(i, i + 1) = beta;
  }
  int s = 0;
  const double norm = A.cwiseAbs().rowwise().sum().maxCoeff();
  while (norm / std::ldexp(1., s) > 0.25) ++s;
  A /= std::ldexp(1., s);
  mat E = mat::Identity(), term = mat::Identity();
  for (int k = 1; k <= 20; ++k) {
    term = term * A / double(k);
    E += term;
  }
  for (int i = 0; i < s; ++i) E = E * E;
  return E(0, 3);
}

/// 1/z with real arithmetic
inline cplx inverse(const cplx& z) { return std::conj(z) / std::norm(z); }

/// f[z_0, ..., z_3] of f(z) = exp(beta z), given ez_i = exp(beta z_i): for distinct
/// points sum_i ez_i / prod_{j != i} (z_i - z_j); with equal points, the sum over
/// the distinct points y_g, of multiplicity m_g, of the coefficient of t^(m_g - 1)
/// in exp(beta (y_g + t)) prod_h (y_g + t - y_h)^(-m_h)
inline cplx divided_difference(const std::array<cplx, 4>& z, const std::array<cplx, 4>& ez, double beta) {
  const double equal = 1e-10, close = 1e-3 / beta;
  std::array<cplx, 4> y, ey;
  std::array<int, 4> m;
  int n = 0;
  bool distinct = true;
  for (int i = 0; i < 4; ++i) {
    int g = 0;
    while (g < n && std::norm(z[i] - y[g]) >= equal * equal) ++g;
    if (g == n) {
      for (int h = 0; h < n; ++h)
        if (std::norm(z[i] - y[h]) < close * close) return divided_difference_opitz(z, beta);
      y[n] = z[i];
      ey[n] = ez[i];
      m[n++] = 1;
    } else {
      ++m[g];
      distinct = false;
    }
  }
  if (distinct) {
    const cplx d01 = z[0] - z[1], d02 = z[0] - z[2], d03 = z[0] - z[3], d12 = z[1] - z[2], d13 = z[1] - z[3],
               d23 = z[2] - z[3];
    return ez[0] * inverse(d01 * d02 * d03) - ez[1] * inverse(d01 * d12 * d13) + ez[2] * inverse(d02 * d12 * d23) -
           ez[3] * inverse(d03 * d13 * d23);
  }
  cplx result = 0.;
  for (int g = 0; g < n; ++g) {
    const int order = m[g] - 1;  // coefficient of t^order
    std::array<cplx, 4> series{};
    double factorial = 1.;
    for (int k = 0; k <= order; ++k) {
      if (k > 0) factorial *= beta / double(k);
      series[k] = factorial;  // beta^k/k!
    }
    for (int h = 0; h < n; ++h) {
      if (h == g) continue;
      const cplx inv_d = inverse(y[g] - y[h]);
      // (d + t)^(-m) = d^(-m) sum_k binom(m+k-1, k) (-t/d)^k
      std::array<cplx, 4> factor{};
      cplx coefficient = 1.;
      for (int k = 0; k < m[h]; ++k) coefficient *= inv_d;
      for (int k = 0; k <= order; ++k) {
        factor[k] = coefficient;
        coefficient *= -double(m[h] + k) / double(k + 1) * inv_d;
      }
      std::array<cplx, 4> product{};
      for (int i = 0; i <= order; ++i)
        for (int j = 0; i + j <= order; ++j) product[i + j] += series[i] * factor[j];
      series = product;
    }
    result += ey[g] * series[order];
  }
  return result;
}

/// the same, computing exp(beta z_i)
inline cplx divided_difference(const std::array<cplx, 4>& z, double beta) {
  std::array<cplx, 4> ez;
  for (int i = 0; i < 4; ++i) ez[i] = std::exp(beta * z[i]);
  return divided_difference(z, ez, beta);
}

/// H on the 2^M Fock states, block diagonal in the given block of each state,
/// and the annihilators of its modes
class exact_system {
public:
  exact_system(const Eigen::MatrixXcd& H, const std::vector<int>& block_of_state, const std::vector<Eigen::MatrixXcd>& c,
         double beta)
      : beta_(beta) {
    const int dim = H.rows();
    std::map<int, int> index;
    for (int s = 0; s < dim; ++s)
      if (!index.count(block_of_state[s])) {
        const int b = index.size();
        index[block_of_state[s]] = b;
      }
    states_.resize(index.size());
    for (int s = 0; s < dim; ++s) states_[index[block_of_state[s]]].push_back(s);
    for (int s = 0; s < dim; ++s)
      for (int t = 0; t < dim; ++t)
        if (block_of_state[s] != block_of_state[t] && std::abs(H(s, t)) > 1e-12)
          throw std::logic_error("H is not block diagonal in the given blocks");

    // eigenstates of each block: energies E_ and vectors (as columns over the block's states)
    double E0 = 1e300;
    for (const std::vector<int>& states : states_) {
      const int n = states.size();
      Eigen::MatrixXcd h(n, n);
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) h(i, j) = H(states[i], states[j]);
      Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> solver(h);
      first_.push_back(E_.size());
      for (int i = 0; i < n; ++i) E_.push_back(solver.eigenvalues()(i));
      vectors_.push_back(solver.eigenvectors());
      E0 = std::min(E0, solver.eigenvalues().minCoeff());
    }
    Z_ = 0.;
    for (double& E : E_) {
      E -= E0;
      boltzmann_.push_back(std::exp(-beta_ * E));
      Z_ += boltzmann_.back();
    }
    for (const Eigen::MatrixXcd& cm : c) {
      c_.push_back(in_eigenbasis(cm));
      cdag_.push_back(in_eigenbasis(cm.adjoint()));
    }
  }

  /// X of the operators O_j = c_{mode[j]} (dagger[j] false) or c_{mode[j]}^+ at the
  /// frequencies pi n_j / beta, for each n in frequencies
  std::vector<cplx> X(const std::array<int, 4>& mode, const std::array<bool, 4>& dagger,
                      const std::vector<std::array<int, 4> >& frequencies) const {
    std::array<const std::vector<block_operator>*, 4> O;
    for (int j = 0; j < 4; ++j) O[j] = dagger[j] ? &cdag_[mode[j]] : &c_[mode[j]];
    for (const std::array<int, 4>& n : frequencies)
      if (n[0] + n[1] + n[2] + n[3] != 0) throw std::logic_error("the frequencies do not add up to zero");
    std::vector<cplx> result(frequencies.size(), 0.);
    const int permutations[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    const double signs[6] = {1., -1., -1., 1., 1., -1.};
    for (int p = 0; p < 6; ++p) {
      const std::array<const std::vector<block_operator>*, 3> P = {O[permutations[p][0]], O[permutations[p][1]],
                                                                    O[permutations[p][2]]};
      // the trace runs a <- O_p1 <- b <- O_p2 <- c <- O_p3 <- d <- O_4 <- a
      for (std::size_t Ba = 0; Ba < states_.size(); ++Ba) {
        const block_operator& o4 = (*O[3])[Ba];
        if (o4.target < 0) continue;
        const block_operator& o3 = (*P[2])[o4.target];
        if (o3.target < 0) continue;
        const block_operator& o2 = (*P[1])[o3.target];
        if (o2.target < 0) continue;
        const block_operator& o1 = (*P[0])[o2.target];
        if (o1.target != (int)Ba) continue;
        const int Bd = o4.target, Bc = o3.target, Bb = o2.target;
        const int na = states_[Ba].size(), nb = states_[Bb].size(), nc = states_[Bc].size(), nd = states_[Bd].size();
        for (int a = 0; a < na; ++a)
          for (int b = 0; b < nb; ++b) {
            const cplx m1 = o1.matrix(a, b);
            if (std::abs(m1) < 1e-13) continue;
            for (int c = 0; c < nc; ++c) {
              const cplx m12 = m1 * o2.matrix(b, c);
              if (std::abs(m12) < 1e-13) continue;
              for (int d = 0; d < nd; ++d) {
                const cplx m = m12 * o3.matrix(c, d) * o4.matrix(d, a);
                if (std::abs(m) < 1e-13) continue;
                const int ia = first_[Ba] + a, ib = first_[Bb] + b, ic = first_[Bc] + c, id = first_[Bd] + d;
                for (std::size_t f = 0; f < frequencies.size(); ++f) {
                  // W_k = pi N_k/beta, so exp(i beta W_k) = (-1)^N_k
                  const std::array<int, 4>& n = frequencies[f];
                  const int N1 = n[permutations[p][0]], N2 = N1 + n[permutations[p][1]], N3 = N2 + n[permutations[p][2]];
                  const double w = M_PI / beta_;
                  const std::array<cplx, 4> z = {cplx(-E_[ia], 0.), cplx(-E_[ib], w * N1), cplx(-E_[ic], w * N2),
                                                 cplx(-E_[id], w * N3)};
                  const std::array<cplx, 4> ez = {boltzmann_[ia], (N1 % 2 ? -1. : 1.) * boltzmann_[ib],
                                                  (N2 % 2 ? -1. : 1.) * boltzmann_[ic],
                                                  (N3 % 2 ? -1. : 1.) * boltzmann_[id]};
                  result[f] += signs[p] * m * divided_difference(z, ez, beta_);
                }
              }
            }
          }
      }
    }
    for (cplx& x : result) x *= beta_ / Z_;
    return result;
  }

  /// G(iw_n) = -int_0^beta dtau exp(i w_n tau) <T c_m(tau) c_m^+>, w_n = pi (2n+1)/beta
  cplx G(int mode, int n) const {
    const double w = M_PI * (2 * n + 1) / beta_;
    cplx g = 0.;
    for (std::size_t Bb = 0; Bb < states_.size(); ++Bb) {
      const block_operator& o = c_[mode][Bb];
      if (o.target < 0) continue;
      for (int a = 0; a < o.matrix.rows(); ++a)
        for (int b = 0; b < o.matrix.cols(); ++b) {
          const double Ea = E_[first_[o.target] + a], Eb = E_[first_[Bb] + b];
          g += std::norm(o.matrix(a, b)) * (std::exp(-beta_ * Ea) + std::exp(-beta_ * Eb)) / Z_ /
               (cplx(0., w) - (Eb - Ea));
        }
    }
    return g;
  }

private:
  /// an operator restricted to the eigenstates of one block, which it maps into
  /// the eigenstates of the block target (-1 if it gives zero)
  struct block_operator {
    int target = -1;
    Eigen::MatrixXcd matrix;  // <a|O|b>, a in target, b in the source block
  };

  std::vector<block_operator> in_eigenbasis(const Eigen::MatrixXcd& O) const {
    std::vector<block_operator> result(states_.size());
    for (std::size_t Bs = 0; Bs < states_.size(); ++Bs) {
      for (std::size_t Bt = 0; Bt < states_.size(); ++Bt) {
        Eigen::MatrixXcd o(states_[Bt].size(), states_[Bs].size());
        for (std::size_t i = 0; i < states_[Bt].size(); ++i)
          for (std::size_t j = 0; j < states_[Bs].size(); ++j) o(i, j) = O(states_[Bt][i], states_[Bs][j]);
        if (o.norm() < 1e-12) continue;
        if (result[Bs].target >= 0) throw std::logic_error("an operator maps a block into two blocks");
        result[Bs].target = Bt;
        result[Bs].matrix = vectors_[Bt].adjoint() * o * vectors_[Bs];
      }
    }
    return result;
  }

  double beta_, Z_;
  std::vector<std::vector<int> > states_;     // Fock states of each block
  std::vector<Eigen::MatrixXcd> vectors_;     // eigenvectors of each block
  std::vector<int> first_;                    // index in E_ of the first eigenstate of each block
  std::vector<double> E_;                     // eigenvalues, minus the ground state energy
  std::vector<double> boltzmann_;             // exp(-beta E)
  std::vector<std::vector<block_operator> > c_, cdag_;
};
}  // namespace exact_two_particle

#endif
