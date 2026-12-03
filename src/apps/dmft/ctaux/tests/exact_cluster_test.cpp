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

// CT-AUX on the isolated 2x2 Hubbard cluster, against exact diagonalization.
//
// dca starts from the isolated cluster's G0, 1/(iw + mu - eps_K) with no bath
// (dca.INITIAL_G0 = ISOLATED), and runs ctaux on it for one iteration. The
// impurity problem is then the cluster Hamiltonian
//   H = sum_K eps_K n_K - mu N + U sum_i (n_i,up - 1/2)(n_i,dn - 1/2),
// 256 states, which the test diagonalizes. It compares in units of the error
// bars (dmft_hypothesis.hpp): the densities and double occupancy of each site
// and G(K, iw_n) at the lowest frequencies that ctaux measured, and the tail of
// the G it returned, c2 = <{[c,H],c^+}> and c3 = <{[[c,H],H],c^+}>, which
// ctaux computes from the tail of G0 and the measured densities. The normal
// state and the antiferromagnetic double unit cell, which reads and transforms
// G0 differently, are both run; at BETA = 5 the cluster does not order, so
// both have the same exact values.

#include <cmath>
#include <complex>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "gtest/gtest.h"
#include <Eigen/Dense>

#include "alps/hdf5.hpp"
#include "alps/params.hpp"
#include "cluster_helper.h"
#include "cluster.h"
#include "dmft_hypothesis.hpp"

namespace {
namespace fs = std::filesystem;
typedef std::complex<double> cplx;

const double t = 1., U = 4., mu = 0., beta = 5.;
const int n_sites = 4, n_freq = 2;

// Exact diagonalization of the cluster, with the momenta and site
// coordinates of the cluster library in the order dca uses.
struct exact_cluster {
  std::vector<double> eps;          // eps_K
  std::vector<std::vector<cplx>> G; // G_K(iw_n), n < n_freq
  std::vector<double> c2, c3;       // tail of G_K
  double density, double_occupancy;

  explicit exact_cluster(const ClusterHelper& cluster) {
    const int N = n_sites, M = 2 * N, dim = 1 << M, d = cluster.dimension();
    eps.resize(N);
    for (int k = 0; k < N; ++k) {
      eps[k] = 0.;
      for (int x = 0; x < d; ++x) eps[k] += -2. * t * std::cos(cluster.cluster_momentum(k, x));
    }
    auto phase = [&](int k, int i) {
      double p = 0.;
      for (int x = 0; x < d; ++x) p += cluster.cluster_momentum(k, x) * cluster.cluster_coordinate(i, x);
      return p;
    };
    // annihilation operators of the modes m = site + N*spin, Jordan-Wigner order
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
      for (int j = 0; j < N; ++j) {
        double T = 0.;
        for (int k = 0; k < N; ++k) T += eps[k] * std::cos(phase(k, i) - phase(k, j)) / N;
        for (int s = 0; s < 2; ++s) H += T * c[i + N * s].transpose() * c[j + N * s];
      }
    for (int m = 0; m < M; ++m) H -= mu * c[m].transpose() * c[m];
    for (int i = 0; i < N; ++i)
      H += U * (c[i].transpose() * c[i] - 0.5 * id) * (c[i + N].transpose() * c[i + N] - 0.5 * id);

    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(H);
    const Eigen::VectorXd& E = solver.eigenvalues();
    const Eigen::MatrixXd& V = solver.eigenvectors();
    Eigen::VectorXd w = (-beta * (E.array() - E.minCoeff())).exp();
    const double Z = w.sum();
    w /= Z;
    auto expect = [&](const Eigen::MatrixXcd& op) {
      return ((V.transpose() * op * V).diagonal().array() * w.array()).sum().real();
    };
    density = double_occupancy = 0.;
    for (int i = 0; i < N; ++i) {
      const Eigen::MatrixXd n_up = c[i].transpose() * c[i], n_dn = c[i + N].transpose() * c[i + N];
      density += expect((n_up + n_dn).cast<cplx>()) / (2. * N);
      double_occupancy += expect((n_up * n_dn).cast<cplx>()) / N;
    }
    G.assign(N, std::vector<cplx>(n_freq));
    c2.resize(N);
    c3.resize(N);
    const Eigen::MatrixXcd Hc = H.cast<cplx>();
    for (int k = 0; k < N; ++k) {
      Eigen::MatrixXcd cK = Eigen::MatrixXcd::Zero(dim, dim);  // spin up
      for (int i = 0; i < N; ++i) cK += std::exp(cplx(0., -phase(k, i))) * c[i].cast<cplx>() / std::sqrt(double(N));
      const Eigen::MatrixXcd A = V.transpose() * cK * V;  // <a|c_K|b>
      for (int n = 0; n < n_freq; ++n) {
        const cplx iw(0., M_PI * (2 * n + 1) / beta);
        cplx g = 0.;
        for (int a = 0; a < dim; ++a)
          for (int b = 0; b < dim; ++b)
            if (std::norm(A(a, b)) > 1e-24) g += std::norm(A(a, b)) * (w[a] + w[b]) / (iw - (E[b] - E[a]));
        G[k][n] = g;
      }
      const Eigen::MatrixXcd cd = cK.adjoint(), c_H = cK * Hc - Hc * cK, c_HH = c_H * Hc - Hc * c_H;
      c2[k] = expect(c_H * cd + cd * c_H);
      c3[k] = expect(c_HH * cd + cd * c_HH);
    }
  }
};

alps::params cluster_parameters() {
  alps::params p;
  p["dca.L"] = 8;
  p["dca.LATTICE"] = "Betts2D-4A";
  p["dca.SITES"] = n_sites;
  p["dca.LATTICE_LIBRARY"] = DCA_CLUSTER_LIBRARY;
  p["MU"] = mu;
  p["t"] = t;
  p["U"] = U;
  p["tprime"] = 0.;
  p["BETA"] = beta;
  p["FLAVORS"] = 2;
  p["NMATSUBARA"] = 64;
  p["N"] = 128;
  p["dca.AFM_SELFCONSISTENCY"] = false;
  p["dca.G0_OMEGA_INPUT"] = "none";
  p["dca.G0_OMEGA_OUTPUT"] = "none";
  p["dca.INITIAL_G0"] = "ISOLATED";
  return p;
}

fs::path run_dca(const std::string& name, const std::string& framework) {
  const fs::path dir = fs::absolute(name);
  fs::remove_all(dir);
  fs::create_directories(dir);
  std::ofstream parms(dir / "params.ini");
  parms << "BETA = " << beta << "\nMU = " << mu << "\nU = " << U << "\nt = " << t << "\ntprime = 0"
        << "\nN = 128\nNMATSUBARA = 64\nFLAVORS = 2\n"
        << "dca.LATTICE = Betts2D-4A\ndca.LATTICE_LIBRARY = " << DCA_CLUSTER_LIBRARY << "\n"
        << "dca.SITES = " << n_sites << "\ndca.L = 8\n" << framework
        << "dca.INITIAL_G0 = ISOLATED\ndca.G0_OMEGA_INPUT = G0_omega.h5\ndca.G0_OMEGA_OUTPUT = G0_omega.h5\n"
        << "sc.MAX_IT = 1\nsolver.SOLVER = " << CTAUX_EXECUTABLE
        << "\nsolver.INFILE_H5GF = solver_in.h5\nsolver.OUTFILE_H5GF = solver_out.h5\n"
        << "ctaux.SWEEPS = " << CTAUX_TEST_SWEEPS << "\nctaux.THERMALIZATION = 2000\nMAX_TIME = 600\nSEED = 7\n";
  parms.close();
  const fs::path cwd = fs::current_path();
  fs::current_path(dir);
  const int status = std::system("\"" DCA_EXECUTABLE "\" params.ini > dca.log 2>&1");
  fs::current_path(cwd);
  EXPECT_EQ(status, 0) << "dca failed, see " << (dir / "dca.log");
  return dir;
}

struct measured {
  std::vector<double> mean, error;
};
measured result(alps::hdf5::archive& ar, const std::string& name) {
  measured m;
  ar["/simulation/results/" + name + "/mean/value"] >> m.mean;
  ar["/simulation/results/" + name + "/mean/error"] >> m.error;
  return m;
}

// The checks of one framework; G_name(k, part) is the observable of the
// diagonal G_K for spin up, tail(order, k) the tail of the returned G_K.
template <class G_NAME, class TAIL>
void compare(const fs::path& dir, const std::vector<int>& momenta, G_NAME G_name, TAIL tail) {
  const ClusterHelper cluster(cluster_parameters());
  const exact_cluster exact(cluster);
  alps::hdf5::archive ar((dir / "sim.h5").string(), "r");
  double sign;
  ar["/simulation/results/Sign/mean/value"] >> sign;
  ASSERT_EQ(sign, 1.) << "the half-filled cluster has no sign problem";

  const int n_G = 2 * n_freq * momenta.size(), n_tail = 2 * momenta.size();
  mc_hypothesis::family checks(3 * n_sites + n_G + n_tail);
  const measured n_up = result(ar, "density_up"), n_dn = result(ar, "density_down"), docc = result(ar, "doubleoc");
  double n_dn_error = 0.;
  for (int i = 0; i < n_sites; ++i) {
    checks.expect("density_up[" + std::to_string(i) + "]", n_up.mean[i], n_up.error[i], exact.density);
    checks.expect("density_down[" + std::to_string(i) + "]", n_dn.mean[i], n_dn.error[i], exact.density);
    checks.expect("doubleoc[" + std::to_string(i) + "]", docc.mean[i], docc.error[i], exact.double_occupancy);
    n_dn_error = std::max(n_dn_error, n_dn.error[i]);
  }
  for (int k : momenta) {
    const measured re = result(ar, G_name(k, "re")), im = result(ar, G_name(k, "im"));
    for (int n = 0; n < n_freq; ++n) {
      const std::string at = "G_K" + std::to_string(k) + "(iw_" + std::to_string(n) + ")";
      checks.expect("Re " + at, re.mean[n], re.error[n], exact.G[k][n].real());
      checks.expect("Im " + at, im.mean[n], im.error[n], exact.G[k][n].imag());
    }
    // The tail of spin up follows from the down densities: c2 = eps_K - mu +
    // U (n_dn - 1/2) changes by U dn, c3 by at most (2 |eps_K - mu| U + U^2) dn.
    const double dn = n_dn_error;
    checks.expect("c2 of G_K" + std::to_string(k), tail(2, k), U * dn, exact.c2[k]);
    checks.expect("c3 of G_K" + std::to_string(k), tail(3, k), (2. * std::abs(exact.eps[k] - mu) * U + U * U) * dn, exact.c3[k]);
  }
}

// The G that dca received from ctaux, with its tail.
template <class GF> GF returned_G(const fs::path& dir) {
  alps::hdf5::archive ar((dir / "Greens_0.h5").string(), "r");
  GF G;
  G.load(ar, "/G_komega");
  return G;
}

TEST(CtauxExactCluster, NormalState) {
  const fs::path dir = run_dca("ctaux_exact_cluster_normal", "");
  const cluster_matsubara_kspace_gf G = returned_G<cluster_matsubara_kspace_gf>(dir);
  compare(dir, {0, 1, 2, 3},
          [](int k, const std::string& part) { return "G_omega_up_" + part + std::to_string(k); },
          [&](int order, int k) { return G.tail(order)(alps::gf::momentum_index(k), alps::gf::index(0)); });
}

// The double unit cell measures the blocks of (K, K+Q) for even K; the
// diagonal element of K is at (K, K) of the block of K.
TEST(CtauxExactCluster, AntiferromagneticDoubleCell) {
  const fs::path dir = run_dca("ctaux_exact_cluster_afm", "dca.AFM_SELFCONSISTENCY = true\n");
  const double_cell_matsubara_kspace_gf G = returned_G<double_cell_matsubara_kspace_gf>(dir);
  compare(dir, {0, 2},
          [](int k, const std::string& part) { return "G_omega_up_" + part + "_K_K" + std::to_string(k); },
          [&](int order, int k) {
            return G.tail(order)(alps::gf::momentum_index(k), alps::gf::index(0), alps::gf::index(0));
          });
}
}  // namespace
