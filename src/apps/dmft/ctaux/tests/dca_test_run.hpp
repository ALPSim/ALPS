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

// The tests' runs of dca with ctaux as the solver, for one iteration, and the
// measurements they read back. The test targets define DCA_EXECUTABLE,
// CTAUX_EXECUTABLE and DCA_CLUSTER_LIBRARY.

#ifndef ALPS_CTAUX_DCA_TEST_RUN_HPP
#define ALPS_CTAUX_DCA_TEST_RUN_HPP

#include <complex>
#include <cstdlib>
#include <deque>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "gtest/gtest.h"

#include "alps/hdf5.hpp"
#include "alps/params.hpp"
#include "cluster.h"
#include "cluster_transform.h"

namespace ctaux_test {
namespace fs = std::filesystem;
typedef std::complex<double> cplx;

const double t = 1., beta = 5.;
const int n_matsubara = 64;

// A dca run: the cluster, U, MU and the framework's parameters.
struct dca_case {
  std::string name, lattice;
  int sites;
  double U, mu;
  std::string extra;  // framework and G0 parameters
  long sweeps;
};

// The cluster library of the case's lattice: DCA_CLUSTER_LIBRARY (cluster.xml),
// or cluster1d.xml next to it for the chains.
inline std::string cluster_library(const dca_case& c) {
  const fs::path library(DCA_CLUSTER_LIBRARY);
  return c.lattice.rfind("Chain1D", 0) == 0 ? (library.parent_path() / "cluster1d.xml").string() : library.string();
}

inline alps::params cluster_parameters(const dca_case& c) {
  alps::params p;
  p["dca.L"] = 8;
  p["dca.LATTICE"] = c.lattice;
  p["dca.SITES"] = c.sites;
  p["dca.LATTICE_LIBRARY"] = cluster_library(c);
  p["MU"] = c.mu;
  p["t"] = t;
  p["U"] = c.U;
  p["tprime"] = 0.;
  p["V"] = 0.;
  p["BETA"] = beta;
  p["FLAVORS"] = 2;
  p["NMATSUBARA"] = n_matsubara;
  p["N"] = 128;
  p["dca.AFM_SELFCONSISTENCY"] = false;
  p["dca.G0_OMEGA_INPUT"] = "none";
  p["dca.G0_OMEGA_OUTPUT"] = "none";
  p["dca.INITIAL_G0"] = "ISOLATED";
  return p;
}

inline fs::path case_directory(const dca_case& c) {
  const fs::path dir = fs::absolute(c.name);
  fs::remove_all(dir);
  fs::create_directories(dir);
  return dir;
}

// Runs dca on the case and returns its exit status.
inline int dca_status(const fs::path& dir, const dca_case& c) {
  std::ofstream parms(dir / "params.ini");
  parms << "BETA = " << beta << "\nMU = " << c.mu << "\nU = " << c.U << "\nt = " << t << "\ntprime = 0"
        << "\nN = 128\nNMATSUBARA = " << n_matsubara << "\nFLAVORS = 2\n"
        << "dca.LATTICE = " << c.lattice << "\ndca.LATTICE_LIBRARY = " << cluster_library(c) << "\n"
        << "dca.SITES = " << c.sites << "\ndca.L = 8\n" << c.extra
        << "dca.G0_OMEGA_OUTPUT = G0_out.h5\nsc.MAX_IT = 1\nsolver.SOLVER = " << CTAUX_EXECUTABLE
        << "\nsolver.INFILE_H5GF = solver_in.h5\nsolver.OUTFILE_H5GF = solver_out.h5\n"
        << "ctaux.SWEEPS = " << c.sweeps << "\nctaux.THERMALIZATION = 2000\nMAX_TIME = 600\nSEED = 7\n";
  parms.close();
  const fs::path cwd = fs::current_path();
  fs::current_path(dir);
  const int status = std::system("\"" DCA_EXECUTABLE "\" params.ini > dca.log 2>&1");
  fs::current_path(cwd);
  return status;
}

// The last lines of a log, for failure messages: CI keeps the test output but
// not the run directories.
inline std::string log_tail(const fs::path& file, std::size_t lines = 40) {
  std::ifstream in(file);
  std::deque<std::string> tail;
  for (std::string line; std::getline(in, line);) {
    tail.push_back(line);
    if (tail.size() > lines) tail.pop_front();
  }
  std::string text;
  for (const std::string& line : tail) text += line + "\n";
  return text;
}

inline void run_dca(const fs::path& dir, const dca_case& c) {
  ASSERT_EQ(dca_status(dir, c), 0) << "dca failed; the end of " << (dir / "dca.log") << ":\n"
                                   << log_tail(dir / "dca.log");
}

// The cluster momenta of the case: sum[K][K'] is the index of K + K', minus[K]
// that of -K and zero that of K = 0, which need not be the first. Two momenta
// are the same if their phases agree on every site.
struct cluster_momenta {
  std::vector<std::vector<int> > sum;
  std::vector<int> minus;
  int zero;

  explicit cluster_momenta(const dca_case& c) {
    const ClusterHelper cluster(cluster_parameters(c));
    const int N = c.sites, d = cluster.dimension();
    auto phase = [&](int k, int r) {
      double p = 0.;
      for (int x = 0; x < d; ++x) p += cluster.cluster_momentum(k, x) * cluster.cluster_coordinate(r, x);
      return p;
    };
    auto index_of = [&](auto phase_of_r) {
      for (int k = 0; k < N; ++k) {
        bool same = true;
        for (int r = 0; r < N; ++r) same = same && std::abs(std::exp(cplx(0., phase(k, r) - phase_of_r(r))) - 1.) < 1e-9;
        if (same) return k;
      }
      throw std::logic_error("not a cluster momentum");
    };
    zero = index_of([](int) { return 0.; });
    sum.assign(N, std::vector<int>(N));
    minus.resize(N);
    for (int k = 0; k < N; ++k) {
      minus[k] = index_of([&](int r) { return -phase(k, r); });
      for (int kp = 0; kp < N; ++kp) sum[k][kp] = index_of([&](int r) { return phase(k, r) + phase(kp, r); });
    }
  }
};

struct measured {
  std::vector<double> mean, error;
};
inline measured result(alps::hdf5::archive& ar, const std::string& name) {
  measured m;
  ar["/simulation/results/" + name + "/mean/value"] >> m.mean;
  ar["/simulation/results/" + name + "/mean/error"] >> m.error;
  return m;
}


// A one-site cluster's G0, written to file for dca.G0_OMEGA_INPUT: an impurity
// level eps_d coupled with V_l to the bath levels eps_l,
// G0(iw) = 1/(iw - eps_d - sum_l V_l^2/(iw - eps_l)), with the tail
// 1/(iw) + eps_d/(iw)^2 + (eps_d^2 + sum_l V_l^2)/(iw)^3.
inline void write_bath_G0(const fs::path& file, const dca_case& c, double eps_d, const std::vector<double>& eps_l,
                          const std::vector<double>& V_l) {
  alps::params p = cluster_parameters(c);
  const NormalStateClusterTransformer CT(p);
  cluster_matsubara_kspace_gf G0(alps::gf::omega_k_sigma_gf(alps::gf::matsubara_positive_mesh(beta, n_matsubara),
                                                            CT.momentum_mesh(), alps::gf::index_mesh(2)));
  double m2 = eps_d * eps_d;
  for (double v : V_l) m2 += v * v;
  for (alps::gf::matsubara_index n(0); n < n_matsubara; ++n) {
    const cplx iw(0., G0.mesh1().points()[n()]);
    cplx delta = 0.;
    for (std::size_t l = 0; l < eps_l.size(); ++l) delta += V_l[l] * V_l[l] / (iw - eps_l[l]);
    for (alps::gf::index s(0); s < 2; ++s) G0(n, alps::gf::momentum_index(0), s) = 1. / (iw - eps_d - delta);
  }
  alps::gf::k_sigma_gf c1(G0.mesh2(), G0.mesh3()), c2(G0.mesh2(), G0.mesh3()), c3(G0.mesh2(), G0.mesh3());
  for (alps::gf::index s(0); s < 2; ++s) {
    c1(alps::gf::momentum_index(0), s) = 1.;
    c2(alps::gf::momentum_index(0), s) = eps_d;
    c3(alps::gf::momentum_index(0), s) = m2;
  }
  G0.set_tail(1, c1);
  G0.set_tail(2, c2);
  G0.set_tail(3, c3);
  alps::hdf5::archive ar(file.string(), "w");
  G0.save(ar, "/G0");
}
}  // namespace ctaux_test

#endif
