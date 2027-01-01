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

// CT-AUX run by dca for one iteration, against exact results.
//
// CtauxExactCluster: dca starts from the isolated 2x2 cluster's G0,
// 1/(iw + mu - eps_K) with no bath (dca.INITIAL_G0 = ISOLATED). The impurity
// problem is then the cluster Hamiltonian
//   H = sum_K eps_K n_K - mu N + U sum_i (n_i,up - 1/2)(n_i,dn - 1/2),
// in the normal state and in the antiferromagnetic double unit cell, which
// reads and transforms G0 differently; at BETA = 5 the cluster does not order,
// so both have the same exact values.
//
// CtauxExactImpurity: a one-site cluster, with a G0 that the test writes to
// dca.G0_OMEGA_INPUT: an impurity level coupled to three bath levels, away
// from half filling. The impurity problem is the Anderson model of the four
// orbitals.
//
// Both diagonalize the impurity problem (256 states) and compare in units of
// the error bars (alps/testing/mc_hypothesis.hpp): the densities and double occupancy of
// each site, G(K, iw_n) at the lowest frequencies, and the tail of the G that
// dca received, c2 = <{[c,H],c^+}> and c3 = <{[[c,H],H],c^+}>, which ctaux
// computes from the tail of G0 and the measured densities.
//
// The same 2x2 cluster in the double unit cell with a staggered potential
// (CO) or a staggered field (AFM), where the off-diagonal blocks K_Q and Q_K of
// G and the staggered Hartree terms of its tail are nonzero: all four blocks of
// G and of the tail, for both spins, against exact diagonalization.
//
// CtauxNoninteracting: at U = 0 the auxiliary fields do not couple and ctaux
// returns G = G0 exactly, with the tail of G0, in every framework: the 2x2
// cluster in the normal state, in the double unit cell with a staggered field
// (AFM) and with a staggered potential (CO), where G0 is spin dependent or has
// off-diagonal blocks, and the one-site cluster, all with the lattice bath
// (dca.INITIAL_G0 = FREE). This checks, to rounding, how ctaux reads G0 and
// writes G for all momenta, flavors, spins and frequencies. On the 8-site
// cluster, the two-particle measurement at U = 0 gives the Wick products of G0,
// to rounding, for every channel, measured momentum triplet and frequency.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "gtest/gtest.h"
#include <Eigen/Dense>

#include "alps/hdf5.hpp"
#include "alps/input/dca.hpp"
#include "cluster.h"
#include "cluster_transform.h"
#include "ctauxnames.h"
#include "dca_test_run.hpp"
#include "alps/testing/mc_hypothesis.hpp"

namespace {
using namespace ctaux_test;
const int n_freq = 2;  // frequencies compared with the exact G

// Exact diagonalization of n_orbitals orbitals with the hopping matrix T
// (on-site energies on the diagonal), of which the first n_sites have the
// interaction U (n_up - 1/2)(n_dn - 1/2). G, c2 and c3 are those of the
// spin-up modes c = sum_i modes[m][i] c_i.
struct exact_impurity {
  std::vector<double> density, double_occupancy;  // of each interacting site
  std::vector<std::vector<cplx>> G;               // G_m(iw_n), n < n_freq
  std::vector<double> m1, c2, c3;                 // first moment of H0 and the tail of G_m

  exact_impurity(const Eigen::MatrixXd& T, int n_sites, double U, const std::vector<Eigen::VectorXcd>& modes) {
    const int N = T.rows(), M = 2 * N, dim = 1 << M;
    // annihilation operators of the modes m = orbital + N*spin, Jordan-Wigner order
    std::vector<Eigen::MatrixXd> c(M, Eigen::MatrixXd::Zero(dim, dim));
    for (int m = 0; m < M; ++m)
      for (int s = 0; s < dim; ++s)
        if (s >> m & 1) {
          int below = 0;
          for (int b = 0; b < m; ++b) below += s >> b & 1;
          c[m](s ^ (1 << m), s) = below % 2 ? -1. : 1.;
        }
    const Eigen::MatrixXd id = Eigen::MatrixXd::Identity(dim, dim);
    Eigen::MatrixXd H = Eigen::MatrixXd::Zero(dim, dim);
    for (int i = 0; i < N; ++i)
      for (int j = 0; j < N; ++j)
        if (T(i, j) != 0.)
          for (int s = 0; s < 2; ++s) H += T(i, j) * c[i + N * s].transpose() * c[j + N * s];
    for (int i = 0; i < n_sites; ++i)
      H += U * (c[i].transpose() * c[i] - 0.5 * id) * (c[i + N].transpose() * c[i + N] - 0.5 * id);

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(H);
    const Eigen::VectorXd& E = solver.eigenvalues();
    const Eigen::MatrixXd& V = solver.eigenvectors();
    Eigen::VectorXd w = (-beta * (E.array() - E.minCoeff())).exp();
    w /= w.sum();
    auto expect = [&](const Eigen::MatrixXcd& op) {
      return ((V.transpose() * op * V).diagonal().array() * w.array()).sum().real();
    };
    for (int i = 0; i < n_sites; ++i) {
      const Eigen::MatrixXd n_up = c[i].transpose() * c[i], n_dn = c[i + N].transpose() * c[i + N];
      density.push_back(expect(n_up.cast<cplx>()));
      double_occupancy.push_back(expect((n_up * n_dn).cast<cplx>()));
    }
    const Eigen::MatrixXcd Hc = H.cast<cplx>();
    for (const Eigen::VectorXcd& mode : modes) {
      Eigen::MatrixXcd cm = Eigen::MatrixXcd::Zero(dim, dim);
      for (int i = 0; i < N; ++i) cm += mode(i) * c[i].cast<cplx>();
      const Eigen::MatrixXcd A = V.transpose() * cm * V;  // <a|c|b>
      std::vector<cplx> g(n_freq, 0.);
      for (int n = 0; n < n_freq; ++n) {
        const cplx iw(0., M_PI * (2 * n + 1) / beta);
        for (int a = 0; a < dim; ++a)
          for (int b = 0; b < dim; ++b)
            if (std::norm(A(a, b)) > 1e-24) g[n] += std::norm(A(a, b)) * (w[a] + w[b]) / (iw - (E[b] - E[a]));
      }
      G.push_back(g);
      m1.push_back((mode.adjoint() * T.cast<cplx>() * mode)(0, 0).real());
      const Eigen::MatrixXcd cd = cm.adjoint(), c_H = cm * Hc - Hc * cm, c_HH = c_H * Hc - Hc * c_H;
      c2.push_back(expect(c_H * cd + cd * c_H));
      c3.push_back(expect(c_HH * cd + cd * c_HH));
    }
  }
};

// The G that dca received from ctaux, with its tail, and the G0 it sent.
template <class GF> GF load_G(const fs::path& dir, const std::string& name) {
  alps::hdf5::archive ar((dir / "Greens_0.h5").string(), "r");
  GF G;
  G.load(ar, name);
  return G;
}

// Compares the measurements in dir with the exact values. Mode m of exact is
// the measured G of index momenta[m]; G_name(k, part) is its observable for
// spin up and tail(order, k) the tail of the G returned for it.
template <class G_NAME, class TAIL>
void compare(const fs::path& dir, const exact_impurity& exact, double U, const std::vector<int>& momenta,
             G_NAME G_name, TAIL tail) {
  alps::hdf5::archive ar((dir / "sim.h5").string(), "r");
  double sign;
  ar["/simulation/results/Sign/mean/value"] >> sign;
  ASSERT_EQ(sign, 1.) << "a single-band Hubbard impurity has no sign problem";

  const int n_sites = exact.density.size(), n_G = 2 * n_freq * momenta.size(), n_tail = 2 * momenta.size();
  mc_hypothesis::family checks(3 * n_sites + n_G + n_tail);
  const measured n_up = result(ar, "density_up"), n_dn = result(ar, "density_down"), docc = result(ar, "doubleoc");
  double n_dn_error = 0.;
  for (int i = 0; i < n_sites; ++i) {
    const std::string at = "[" + std::to_string(i) + "]";
    checks.expect("density_up" + at, n_up.mean[i], n_up.error[i], exact.density[i]);
    checks.expect("density_down" + at, n_dn.mean[i], n_dn.error[i], exact.density[i]);
    checks.expect("doubleoc" + at, docc.mean[i], docc.error[i], exact.double_occupancy[i]);
    n_dn_error = std::max(n_dn_error, n_dn.error[i]);
  }
  for (std::size_t m = 0; m < momenta.size(); ++m) {
    const int k = momenta[m];
    const measured re = result(ar, G_name(k, "re")), im = result(ar, G_name(k, "im"));
    for (int n = 0; n < n_freq; ++n) {
      const std::string at = "G_K" + std::to_string(k) + "(iw_" + std::to_string(n) + ")";
      checks.expect("Re " + at, re.mean[n], re.error[n], exact.G[m][n].real());
      checks.expect("Im " + at, im.mean[n], im.error[n], exact.G[m][n].imag());
    }
    // The tail of spin up follows from the down densities: c2 = m1 + U (n_dn - 1/2)
    // changes by U dn, c3 by about (2 |m1| + U) U dn near half filling.
    const double dn = n_dn_error;
    checks.expect("c2 of G_K" + std::to_string(k), tail(2, k), U * dn, exact.c2[m]);
    checks.expect("c3 of G_K" + std::to_string(k), tail(3, k), (2. * std::abs(exact.m1[m]) + U) * U * dn, exact.c3[m]);
  }
}

// The 2x2 cluster: the hopping matrix of the cluster in real space from
// eps_K, and the modes of the cluster momenta K, in the order of the cluster
// library.
const double U_cluster = 4., mu_cluster = 0.;
exact_impurity exact_2x2_cluster(const dca_case& c, const std::vector<int>& momenta) {
  const ClusterHelper cluster(cluster_parameters(c));
  const int N = c.sites, d = cluster.dimension();
  auto phase = [&](int k, int i) {
    double p = 0.;
    for (int x = 0; x < d; ++x) p += cluster.cluster_momentum(k, x) * cluster.cluster_coordinate(i, x);
    return p;
  };
  std::vector<double> eps(N, 0.);
  for (int k = 0; k < N; ++k)
    for (int x = 0; x < d; ++x) eps[k] += -2. * t * std::cos(cluster.cluster_momentum(k, x));
  Eigen::MatrixXd T = Eigen::MatrixXd::Zero(N, N);
  for (int i = 0; i < N; ++i)
    for (int j = 0; j < N; ++j) {
      for (int k = 0; k < N; ++k) T(i, j) += eps[k] * std::cos(phase(k, i) - phase(k, j)) / N;
      if (i == j) T(i, j) -= c.mu;
    }
  std::vector<Eigen::VectorXcd> modes;
  for (int k : momenta) {
    Eigen::VectorXcd mode(N);
    for (int i = 0; i < N; ++i) mode(i) = std::exp(cplx(0., -phase(k, i))) / std::sqrt(double(N));
    modes.push_back(mode);
  }
  return exact_impurity(T, N, c.U, modes);
}

const char* const isolated = "dca.INITIAL_G0 = ISOLATED\ndca.G0_OMEGA_INPUT = no_G0.h5\n";

TEST(CtauxExactCluster, NormalState) {
  const dca_case c{"ctaux_exact_cluster_normal", "Betts2D-4A", 4, U_cluster, mu_cluster, isolated, CTAUX_TEST_SWEEPS};
  const fs::path dir = case_directory(c);
  ASSERT_NO_FATAL_FAILURE(run_dca(dir, c));
  const cluster_matsubara_kspace_gf G = load_G<cluster_matsubara_kspace_gf>(dir, "/G_komega");
  compare(dir, exact_2x2_cluster(c, {0, 1, 2, 3}), c.U, {0, 1, 2, 3},
          [](int k, const std::string& part) { return "G_omega_up_" + part + std::to_string(k); },
          [&](int order, int k) { return G.tail(order)(alps::gf::momentum_index(k), alps::gf::index(0)); });
}

// The double unit cell measures the blocks of (K, K+Q) for even K; the
// diagonal element of K is at (K, K) of the block of K.
TEST(CtauxExactCluster, AntiferromagneticDoubleCell) {
  const dca_case c{"ctaux_exact_cluster_afm", "Betts2D-4A", 4, U_cluster, mu_cluster,
                   std::string(isolated) + "dca.AFM_SELFCONSISTENCY = true\n", CTAUX_TEST_SWEEPS};
  const fs::path dir = case_directory(c);
  ASSERT_NO_FATAL_FAILURE(run_dca(dir, c));
  const double_cell_matsubara_kspace_gf G = load_G<double_cell_matsubara_kspace_gf>(dir, "/G_komega");
  compare(dir, exact_2x2_cluster(c, {0, 2}), c.U, {0, 2},
          [](int k, const std::string& part) { return "G_omega_up_" + part + "_K_K" + std::to_string(k); },
          [&](int order, int k) {
            return G.tail(order)(alps::gf::momentum_index(k), alps::gf::index(0), alps::gf::index(0));
          });
}

// The interacting double unit cell with a staggered potential (CO) or a
// staggered field (AFM), dca.MU_STAG_INIT or dca.H_INIT: the on-site energy of
// spin s on site i is -(s h/2 + mu_stag) cos(Q r_i). Unlike the cases above,
// the off-diagonal blocks K_Q and Q_K of G and the staggered Hartree terms of
// its tail are nonzero here, so this compares all four blocks of G and of the
// tails c2 and c3, for both spins, with exact diagonalization.
struct exact_double_cell {
  std::vector<double> n_up, n_dn, double_occupancy;  // of each site
  // G[s][a][b][n] = G_ab(iw_n) of spin s between the cluster momenta a and b; c2, c3 its tail
  std::vector<std::vector<std::vector<std::vector<cplx>>>> G;
  std::vector<std::vector<std::vector<double>>> m1, c2, c3;

  exact_double_cell(const Eigen::MatrixXd T[2], double U, const std::vector<Eigen::VectorXcd>& modes) {
    const int N = T[0].rows(), M = 2 * N, dim = 1 << M, n_modes = modes.size();
    std::vector<Eigen::MatrixXd> c(M, Eigen::MatrixXd::Zero(dim, dim));
    for (int m = 0; m < M; ++m)
      for (int s = 0; s < dim; ++s)
        if (s >> m & 1) {
          int below = 0;
          for (int b = 0; b < m; ++b) below += s >> b & 1;
          c[m](s ^ (1 << m), s) = below % 2 ? -1. : 1.;
        }
    const Eigen::MatrixXd id = Eigen::MatrixXd::Identity(dim, dim);
    Eigen::MatrixXd H = Eigen::MatrixXd::Zero(dim, dim);
    for (int s = 0; s < 2; ++s)
      for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
          if (T[s](i, j) != 0.) H += T[s](i, j) * c[i + N * s].transpose() * c[j + N * s];
    for (int i = 0; i < N; ++i)
      H += U * (c[i].transpose() * c[i] - 0.5 * id) * (c[i + N].transpose() * c[i + N] - 0.5 * id);

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(H);
    const Eigen::VectorXd& E = solver.eigenvalues();
    const Eigen::MatrixXd& V = solver.eigenvectors();
    Eigen::VectorXd w = (-beta * (E.array() - E.minCoeff())).exp();
    w /= w.sum();
    auto expect = [&](const Eigen::MatrixXcd& op) {
      return ((V.transpose() * op * V).diagonal().array() * w.array()).sum().real();
    };
    for (int i = 0; i < N; ++i) {
      const Eigen::MatrixXd up = c[i].transpose() * c[i], dn = c[i + N].transpose() * c[i + N];
      n_up.push_back(expect(up.cast<cplx>()));
      n_dn.push_back(expect(dn.cast<cplx>()));
      double_occupancy.push_back(expect((up * dn).cast<cplx>()));
    }
    const Eigen::MatrixXcd Hc = H.cast<cplx>();
    auto table = [&](auto value) { return std::vector<std::vector<decltype(value)>>(n_modes, std::vector<decltype(value)>(n_modes, value)); };
    for (int s = 0; s < 2; ++s) {
      std::vector<Eigen::MatrixXcd> cm(n_modes), A(n_modes);  // c_a and <x|c_a|y>
      for (int a = 0; a < n_modes; ++a) {
        cm[a] = Eigen::MatrixXcd::Zero(dim, dim);
        for (int i = 0; i < N; ++i) cm[a] += modes[a](i) * c[i + N * s].cast<cplx>();
        A[a] = V.transpose() * cm[a] * V;
      }
      G.push_back(table(std::vector<cplx>(n_freq, 0.)));
      m1.push_back(table(0.));
      c2.push_back(table(0.));
      c3.push_back(table(0.));
      for (int a = 0; a < n_modes; ++a)
        for (int b = 0; b < n_modes; ++b) {
          const Eigen::MatrixXcd Bd = A[b].adjoint();  // <y|c_b^+|x>
          for (int n = 0; n < n_freq; ++n) {
            const cplx iw(0., M_PI * (2 * n + 1) / beta);
            for (int x = 0; x < dim; ++x)
              for (int y = 0; y < dim; ++y) {
                const cplx amplitude = A[a](x, y) * Bd(y, x);
                if (std::norm(amplitude) > 1e-24) G[s][a][b][n] += amplitude * (w[x] + w[y]) / (iw - (E[y] - E[x]));
              }
          }
          m1[s][a][b] = (modes[a].adjoint() * T[s].cast<cplx>() * modes[b])(0, 0).real();
          const Eigen::MatrixXcd cd = cm[b].adjoint(), c_H = cm[a] * Hc - Hc * cm[a], c_HH = c_H * Hc - Hc * c_H;
          c2[s][a][b] = expect(c_H * cd + cd * c_H);
          c3[s][a][b] = expect(c_HH * cd + cd * c_HH);
        }
    }
  }
};

void expect_staggered_double_cell(const std::string& name, const std::string& framework, double h, double mu_stag) {
  std::ostringstream extra;
  extra << isolated << framework << " = true\ndca.H_INIT = " << h << "\ndca.H = " << h << "\ndca.MU_STAG_INIT = " << mu_stag
        << "\ndca.MU_STAG = " << mu_stag << "\n";
  const dca_case c{name, "Betts2D-4A", 4, U_cluster, mu_cluster, extra.str(), CTAUX_TEST_SWEEPS};
  const fs::path dir = case_directory(c);
  ASSERT_NO_FATAL_FAILURE(run_dca(dir, c));

  // the cluster Hamiltonian of each spin in real space, and the modes of the cluster momenta
  alps::input::dca_cluster_parameters p = cluster_parameters(c);
  p.afm_selfconsistency = true;
  const ClusterHelper cluster(p);
  const int N = c.sites, d = cluster.dimension();
  auto phase = [&](int k, int i) {
    double q = 0.;
    for (int x = 0; x < d; ++x) q += cluster.cluster_momentum(k, x) * cluster.cluster_coordinate(i, x);
    return q;
  };
  std::vector<double> eps(N, 0.);
  for (int k = 0; k < N; ++k)
    for (int x = 0; x < d; ++x) eps[k] += -2. * t * std::cos(cluster.cluster_momentum(k, x));
  Eigen::MatrixXd T[2];
  for (int s = 0; s < 2; ++s) {
    const double field = (s == 0 ? 1. : -1.) * h / 2. + mu_stag;
    T[s] = Eigen::MatrixXd::Zero(N, N);
    for (int i = 0; i < N; ++i) {
      for (int j = 0; j < N; ++j)
        for (int k = 0; k < N; ++k) T[s](i, j) += eps[k] * std::cos(phase(k, i) - phase(k, j)) / N;
      T[s](i, i) -= c.mu + field * std::cos(phase(1, i) - phase(0, i));  // K+1 is K+Q
    }
  }
  std::vector<Eigen::VectorXcd> modes;
  for (int k = 0; k < N; ++k) {
    Eigen::VectorXcd mode(N);
    for (int i = 0; i < N; ++i) mode(i) = std::exp(cplx(0., -phase(k, i))) / std::sqrt(double(N));
    modes.push_back(mode);
  }
  const exact_double_cell exact(T, c.U, modes);

  alps::hdf5::archive ar((dir / "sim.h5").string(), "r");
  // The staggered potential breaks particle-hole symmetry, and the CO case has a
  // small sign problem (average sign about 0.99). The measurements are <x s>;
  // dividing by <s> without propagating its error is good to a few percent of the
  // error bars here.
  double sign;
  ar["/simulation/results/Sign/mean/value"] >> sign;
  ASSERT_GT(sign, 0.95);
  auto signed_result = [&](const std::string& name) {
    measured m = result(ar, name);
    for (double& x : m.mean) x /= sign;
    for (double& x : m.error) x /= sign;
    return m;
  };
  const double_cell_matsubara_kspace_gf G = load_G<double_cell_matsubara_kspace_gf>(dir, "/G_komega");
  const char* const blocks[4] = {"K_K", "K_Q", "Q_K", "Q_Q"};
  mc_hypothesis::family checks(3 * N + 2 * (N / 2) * 4 * (2 * n_freq + 2));
  const measured n_up = signed_result("density_up"), n_dn = signed_result("density_down"),
                 docc = signed_result("doubleoc");
  double n_error = 0.;
  for (int i = 0; i < N; ++i) {
    const std::string at = "[" + std::to_string(i) + "]";
    checks.expect("density_up" + at, n_up.mean[i], n_up.error[i], exact.n_up[i]);
    checks.expect("density_down" + at, n_dn.mean[i], n_dn.error[i], exact.n_dn[i]);
    checks.expect("doubleoc" + at, docc.mean[i], docc.error[i], exact.double_occupancy[i]);
    n_error = std::max({n_error, n_up.error[i], n_dn.error[i]});
  }
  for (int s = 0; s < 2; ++s) {
    const std::string spin = s == 0 ? "up" : "dn";
    for (int k = 0; k < N; k += 2) {
      double m1_max = 0.;
      for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b) m1_max = std::max(m1_max, std::abs(exact.m1[s][k + a][k + b]));
      for (int block = 0; block < 4; ++block) {
        const int a = k + block / 2, b = k + block % 2;
        const std::string at = spin + "_" + blocks[block] + std::to_string(k);
        const measured re = signed_result("G_omega_" + spin + "_re_" + blocks[block] + std::to_string(k));
        const measured im = signed_result("G_omega_" + spin + "_im_" + blocks[block] + std::to_string(k));
        for (int n = 0; n < n_freq; ++n) {
          checks.expect("Re G_" + at + "(iw_" + std::to_string(n) + ")", re.mean[n], re.error[n], exact.G[s][a][b][n].real());
          checks.expect("Im G_" + at + "(iw_" + std::to_string(n) + ")", im.mean[n], im.error[n], exact.G[s][a][b][n].imag());
        }
        // c2 and c3 follow from the measured densities, as in compare()
        auto tail = [&](int order) { return G.tail(order)(alps::gf::momentum_index(a), alps::gf::index(b - k), alps::gf::index(s)); };
        checks.expect("c2 of G_" + at, tail(2), c.U * n_error, exact.c2[s][a][b]);
        checks.expect("c3 of G_" + at, tail(3), (2. * m1_max + c.U) * c.U * n_error, exact.c3[s][a][b]);
      }
    }
  }
}

TEST(CtauxExactCluster, ChargeOrderedDoubleCellWithStaggeredPotential) {
  expect_staggered_double_cell("ctaux_exact_cluster_co_field", "dca.CO_SELFCONSISTENCY", 0., 0.4);
}

TEST(CtauxExactCluster, AntiferromagneticDoubleCellInAStaggeredField) {
  expect_staggered_double_cell("ctaux_exact_cluster_afm_field", "dca.AFM_SELFCONSISTENCY", 0.6, 0.);
}

// Parameters with which the solver would do no valid simulation stop it. U < 0,
// ctaux.K <= 0 and ctaux.KMAX = 0 used to return the U = 0 result with exit status 0.
TEST(CtauxParameters, InvalidValuesStopTheSolver) {
  const std::vector<std::pair<double, std::string>> cases = {
      {-2., ""}, {U_cluster, "ctaux.K = 0\n"}, {U_cluster, "ctaux.KMAX = 0\n"}, {U_cluster, "ctaux.N_MEAS = 0\n"}};
  for (std::size_t i = 0; i < cases.size(); ++i) {
    const dca_case c{"ctaux_invalid_parameters_" + std::to_string(i), "Betts2D-4A", 4, cases[i].first, mu_cluster,
                     std::string(isolated) + cases[i].second, 1000};
    const fs::path dir = case_directory(c);
    EXPECT_NE(dca_status(dir, c), 0) << "U = " << c.U << ", " << cases[i].second << "see " << (dir / "dca.log");
    std::ifstream log(dir / "dca.log");
    const std::string text((std::istreambuf_iterator<char>(log)), std::istreambuf_iterator<char>());
    EXPECT_NE(text.find("ctaux: error"), std::string::npos) << "see " << (dir / "dca.log");
  }
}

// An impurity level eps_d coupled with V_l to the bath levels eps_l (write_bath_G0).
TEST(CtauxExactImpurity, OneSiteClusterWithBath) {
  const double U = 4., eps_d = -0.3;
  const std::vector<double> eps_l = {-1.2, 0.1, 0.9}, V_l = {0.6, 0.8, 0.5};
  const dca_case c{"ctaux_exact_impurity", "Betts2D-1A", 1, U, 0., "dca.G0_OMEGA_INPUT = G0_in.h5\n",
                   CTAUX_TEST_SWEEPS};
  const fs::path dir = case_directory(c);
  write_bath_G0(dir / "G0_in.h5", c, eps_d, eps_l, V_l);
  ASSERT_NO_FATAL_FAILURE(run_dca(dir, c));

  Eigen::MatrixXd T = Eigen::MatrixXd::Zero(4, 4);
  T(0, 0) = eps_d;
  for (int l = 0; l < 3; ++l) {
    T(l + 1, l + 1) = eps_l[l];
    T(0, l + 1) = T(l + 1, 0) = V_l[l];
  }
  Eigen::VectorXcd impurity = Eigen::VectorXcd::Zero(4);
  impurity(0) = 1.;
  const cluster_matsubara_kspace_gf G = load_G<cluster_matsubara_kspace_gf>(dir, "/G_komega");
  compare(dir, exact_impurity(T, 1, U, {impurity}), U, {0},
          [](int k, const std::string& part) { return "G_omega_up_" + part + std::to_string(k); },
          [&](int order, int k) { return G.tail(order)(alps::gf::momentum_index(k), alps::gf::index(0)); });
}

// G = G0 and its tail, to rounding, at U = 0.
template <class GF> void expect_G_is_G0(const dca_case& c) {
  const fs::path dir = case_directory(c);
  ASSERT_NO_FATAL_FAILURE(run_dca(dir, c));
  const GF G = load_G<GF>(dir, "/G_komega"), G0 = load_G<GF>(dir, "/G0_komega");
  ASSERT_GT(G0.norm(), 0.1);
  EXPECT_LT((G - G0).norm(), 1e-12) << "max |G - G0| over all frequencies, momenta, flavors and spins";
  for (int order = 1; order <= 3; ++order)
    EXPECT_LT((G.tail(order) - G0.tail(order)).norm(), 1e-12) << "tail order " << order;
}

const char* const free_G0 = "dca.INITIAL_G0 = FREE\ndca.G0_OMEGA_INPUT = no_G0.h5\n";
const long u0_sweeps = 1000;  // G = G0 in every measurement

TEST(CtauxNoninteracting, NormalState) {
  expect_G_is_G0<cluster_matsubara_kspace_gf>({"ctaux_u0_normal", "Betts2D-4A", 4, 0., 0.3, free_G0, u0_sweeps});
}

TEST(CtauxNoninteracting, OneSiteCluster) {
  expect_G_is_G0<cluster_matsubara_kspace_gf>({"ctaux_u0_one_site", "Betts2D-1A", 1, 0., 0.3, free_G0, u0_sweeps});
}

TEST(CtauxNoninteracting, AntiferromagneticDoubleCellInAField) {
  expect_G_is_G0<double_cell_matsubara_kspace_gf>(
      {"ctaux_u0_afm", "Betts2D-4A", 4, 0., 0.3,
       std::string(free_G0) + "dca.AFM_SELFCONSISTENCY = true\ndca.H_INIT = 0.3\ndca.H = 0.3\n", u0_sweeps});
}

// The two-particle measurement at U = 0, where every configuration gives the
// Wick products of G0 (dca's /G0_komega), to rounding. In the channels and
// units of fourpoint_test.cpp (an annihilator c_K at w, a creator c^+_K at w),
// with a factor N beta for N cluster sites:
//   ph_ud(Q, K, K') = N beta G0(K, w) G0(K', w')                if Q = 0, nu = 0,
//   pp_ud(Q, K, K') = N beta G0(K, w) G0(Q-K, nu-w)             if K + K' = Q, w + w' = nu,
// and the equal-spin channels subtract the exchange term, if K = K' and w = w',
//   ph_uu: N beta G0(K, w) G0(K+Q, w+nu),   pp_uu: N beta G0(K, w) G0(Q-K, nu-w).
// On the 8-site cluster, unlike the 2x2 one, K+Q, K-Q and Q-K differ, so this
// checks the momenta of every contraction; there, Q = 0 is not the first
// cluster momentum.
void expect_G4_is_wick_product(const dca_case& c) {
  const int n_omega4 = 2, n_omega4_bose = 1;
  dca_case run = c;
  run.extra += "ctaux.FOURPOINT_MEAS_TYPE = MEAS_SPIN_CHANNEL_VERTEX\nctaux.NOMEGA4 = " + std::to_string(n_omega4) +
               "\nctaux.NOMEGA4_BOSE = " + std::to_string(n_omega4_bose) + "\n";
  const fs::path dir = case_directory(run);
  ASSERT_NO_FATAL_FAILURE(run_dca(dir, run));
  const cluster_matsubara_kspace_gf G0 = load_G<cluster_matsubara_kspace_gf>(dir, "/G0_komega");
  const cluster_momenta momenta(c);
  const double norm = c.sites * beta;
  auto g0 = [&](int K, int n, int s) {  // G0(K, w_n), w_n = (2n+1) pi/beta, also for n < 0
    const cplx v = G0(alps::gf::matsubara_index(n < 0 ? -n - 1 : n), alps::gf::momentum_index(K), alps::gf::index(s));
    return n < 0 ? std::conj(v) : v;
  };

  alps::hdf5::archive ar((dir / "sim.h5").string(), "r");
  int triplets = 0, nonzero = 0;
  for (int Q = 0; Q < c.sites; ++Q)
    for (int K = 0; K < c.sites; ++K)
      for (int Kp = 0; Kp < c.sites; ++Kp) {
        if (!ar.is_data("/simulation/results/" + ctaux_names::G4("ph_ud", "re", Q, K, Kp) + "/mean/value")) continue;
        ++triplets;
        for (const std::string channel : ctaux_names::G4_channels) {
          const bool ph = channel.compare(0, 2, "ph") == 0, equal_spins = channel[4] == 'u';
          const measured re = result(ar, ctaux_names::G4(channel.c_str(), "re", Q, K, Kp)),
                         im = result(ar, ctaux_names::G4(channel.c_str(), "im", Q, K, Kp));
          const int Q_minus_K = momenta.sum[Q][momenta.minus[K]];
          int i = 0;  // frequencies in the order of the measured vector
          for (int nu = -n_omega4_bose; nu <= n_omega4_bose; ++nu)
            for (int w = -n_omega4; w < n_omega4; ++w)
              for (int wp = -n_omega4; wp < n_omega4; ++wp, ++i) {
                cplx expected = 0.;
                if (ph) {
                  if (Q == momenta.zero && nu == 0) expected += norm * g0(K, w, 0) * g0(Kp, wp, equal_spins ? 0 : 1);
                  if (equal_spins && K == Kp && w == wp) expected -= norm * g0(K, w, 0) * g0(momenta.sum[K][Q], w + nu, 0);
                } else {  // nu - w is the fermionic index nu - w - 1
                  if (momenta.sum[K][Kp] == Q && w + wp + 1 == nu)
                    expected += norm * g0(K, w, 0) * g0(Q_minus_K, nu - w - 1, equal_spins ? 0 : 1);
                  if (equal_spins && K == Kp && w == wp) expected -= norm * g0(K, w, 0) * g0(Q_minus_K, nu - w - 1, 0);
                }
                if (std::abs(expected) > 1e-9) ++nonzero;
                const std::string at = channel + "(Q=" + std::to_string(Q) + ",K=" + std::to_string(K) + ",K'=" +
                                       std::to_string(Kp) + ")[" + std::to_string(i) + "]";
                const double tolerance = 1e-10 * std::max(1., std::abs(expected));
                EXPECT_NEAR(re.mean[i], expected.real(), tolerance) << "Re " << at;
                EXPECT_NEAR(im.mean[i], expected.imag(), tolerance) << "Im " << at;
              }
        }
      }
  ASSERT_GT(triplets, 0) << "no G4 observables in " << (dir / "sim.h5");
  EXPECT_GT(nonzero, 0);
}

TEST(CtauxNoninteracting, TwoParticleOnTheEightSiteCluster) {
  expect_G4_is_wick_product({"ctaux_u0_g4_8a", "Betts2D-8A", 8, 0., 0.3, free_G0, u0_sweeps});
}

// ctaux.FOURPOINT_BINNING = false changes how the error of G4 is computed and nothing else. The
// reference is the run with the binning analysis, which has the same Markov chain: its error at
// bin length 1 (error_bins[0]) is the error of independent samples. U > 0, so that G4 fluctuates.
TEST(CtauxTwoParticleError, WithoutBinningAnalysis) {
  const int sweeps = 2000;
  const fs::path runs[] = {"ctaux_g4_binning", "ctaux_g4_no_binning"};
  for (int i = 0; i < 2; ++i) {
    const dca_case c{runs[i].string(), "Betts2D-1A", 1, 4., 0.,
                     "dca.G0_OMEGA_INPUT = G0_in.h5\nctaux.FOURPOINT_MEAS_TYPE = MEAS_SPIN_CHANNEL_VERTEX\n"
                     "ctaux.NOMEGA4 = 2\nctaux.NOMEGA4_BOSE = 1\n" +
                         std::string(i ? "ctaux.FOURPOINT_BINNING = false\n" : ""),
                     sweeps};
    const fs::path dir = case_directory(c);
    write_bath_G0(dir / "G0_in.h5", c, -0.3, {-1.2, 0.1, 0.9}, {0.6, 0.8, 0.5});
    ASSERT_NO_FATAL_FAILURE(run_dca(dir, c));
  }
  alps::hdf5::archive with((runs[0] / "sim.h5").string(), "r"), without((runs[1] / "sim.h5").string(), "r");
  const std::string results = "/simulation/results/";
  for (const char* channel : ctaux_names::G4_channels)
    for (const char* part : {"re", "im"}) {
      const std::string name = ctaux_names::G4(channel, part, 0, 0, 0);
      const measured a = result(with, name), b = result(without, name);
      std::vector<std::vector<double> > bins;
      with[results + name + "/error_bins"] >> bins;
      EXPECT_FALSE(without.is_data(results + name + "/error_bins")) << name;
      ASSERT_EQ(a.mean.size(), 48u);
      ASSERT_EQ(b.mean.size(), 48u);
      // Largest over the frequencies: some elements of G4 vanish by symmetry. 1e-12 is rounding.
      EXPECT_GT(*std::max_element(b.error.begin(), b.error.end()), 1e-4) << name;
      for (std::size_t w = 0; w < 48; ++w) {
        EXPECT_NEAR(b.mean[w], a.mean[w], 1e-12) << name << "[" << w << "]";
        EXPECT_NEAR(b.error[w], bins[0][w], 1e-8) << name << "[" << w << "]";
      }
    }
  // G keeps its binning analysis.
  EXPECT_TRUE(without.is_data(results + "G_omega_up_re0/error_bins"));
  EXPECT_EQ(result(without, "G_omega_up_re0").error, result(with, "G_omega_up_re0").error);
}

TEST(CtauxNoninteracting, ChargeOrderedDoubleCell) {
  expect_G_is_G0<double_cell_matsubara_kspace_gf>(
      {"ctaux_u0_co", "Betts2D-4A", 4, 0., 0.3,
       std::string(free_G0) + "dca.CO_SELFCONSISTENCY = true\ndca.MU_STAG_INIT = 0.3\ndca.MU_STAG = 0.3\n",
       u0_sweeps});
}
}  // namespace
