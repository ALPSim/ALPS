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

// The two-particle measurement of CT-AUX (ctaux.FOURPOINT_MEAS_TYPE =
// MEAS_SPIN_CHANNEL_VERTEX), run by dca for one iteration.
//
// CtauxTwoParticle.IsolatedClusterAgainstExactDiagonalization and
// IsolatedChainAgainstExactDiagonalization: the isolated 2x2 Hubbard cluster
// and the isolated 4-site chain (dca.INITIAL_G0 = ISOLATED, no bath) at weak
// coupling, U = 1, where the connected part is up to a fifth of G4. On the 2x2
// cluster every momentum is its own negative, so K+Q, K-Q and Q-K coincide; the
// chain, with momenta 0, +-pi/2 and pi, tells them apart. G4 of all channels
// (particle-hole and particle-particle, equal and opposite spins), at every
// measured triplet (Q, K, K') and frequency, against the exact two-particle
// Green's function of the cluster Hamiltonian (exact_two_particle.hpp), in
// units of the error bars (dmft_hypothesis.hpp).
//
// CtauxTwoParticle.OneSiteClusterAgainstCthybSegment: a one-site cluster with
// an impurity level coupled to three bath levels (write_bath_G0), at U = 2.
// The particle-hole G4 at Q = K = K' = 0, for opposite and equal spins,
// against g2w of CT-HYB-SEGMENT (cthyb.MEASURE_g2w) for the same impurity,
// a code independent of this one. CT-HYB records g2w without error bars, so
// the test runs it several times with different seeds and takes the error of
// the mean of the runs. CT-HYB's g2w(W, w2, w3) is
// <c(w2+W) c^+(w2) c(w3) c^+(w3+W)>/beta, which is ph(nu = -W, w = w2+W, w' = w3+W).
//
// CtauxTwoParticle.ChannelSwitchAndCitations: ctaux.FOURPOINT_CHANNELS = PH or
// PP measures only those channels, with the same values as BOTH (the
// measurement does not change the Markov chain, so with one seed the runs are
// identical), and ctaux asks for the citations of the channels it measures:
// none without the measurement.
//
// The measured G4 is (n_sites/beta) X, with X the Fourier transform of
// <T c(tau_1) c^+(tau_2) c(tau_3) c^+(tau_4)> over all four times
// (exact_two_particle.hpp) for the modes c_K = sum_r e^{-i K r} c_r/sqrt(n_sites):
//   ph_ud(Q, K, K'; nu, w, w') ~ <T c_{K up}(w) c^+_{K+Q up}(w+nu) c_{K'+Q dn}(w'+nu) c^+_{K' dn}(w')>,
//   pp_ud(Q, K, K'; nu, w, w') ~ <T c_{K up}(w) c^+_{Q-K' up}(nu-w') c_{Q-K dn}(nu-w) c^+_{K' dn}(w')>,
// and the same for ph_uu and pp_uu with all spins up; an annihilator at w
// carries e^{i w tau}, a creator at w carries e^{-i w tau}. The fermionic
// frequency index n is w_n = (2n+1) pi/beta, the bosonic index nu is 2 nu pi/beta.

#include <array>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "gtest/gtest.h"
#include <Eigen/Dense>

#include "alps/hdf5.hpp"
#include "cluster.h"
#include "ctauxnames.h"
#include "dca_test_run.hpp"
#include "dmft_hypothesis.hpp"
#include "exact_two_particle.hpp"

namespace {
using namespace ctaux_test;

const int n_omega4 = 2, n_omega4_bose = 1;
const std::string fourpoint_parameters = "ctaux.FOURPOINT_MEAS_TYPE = MEAS_SPIN_CHANNEL_VERTEX\nctaux.NOMEGA4 = " +
                                         std::to_string(n_omega4) + "\nctaux.NOMEGA4_BOSE = " +
                                         std::to_string(n_omega4_bose) + "\n";

int freqindex3(int nu, int w, int wp) {
  return (nu + n_omega4_bose) * 4 * n_omega4 * n_omega4 + (w + n_omega4) * 2 * n_omega4 + (wp + n_omega4);
}

// A cluster in momentum modes a_{K s}, mode K + n_sites s, its Hamiltonian
//   H = sum_{K s} (eps_K - mu) n_{K s} + U sum_r (n_{r up} - 1/2)(n_{r dn} - 1/2)
// with c_r = sum_K e^{i K r} a_K/sqrt(n_sites), block diagonal in the particle
// numbers of each spin and the total momentum.
struct exact_cluster {
  int n_sites;
  std::vector<std::vector<int> > sum;  // index of K + K'
  std::vector<int> minus;              // index of -K
  std::unique_ptr<exact_two_particle::exact_system> system;

  exact_cluster(const dca_case& c) {
    const ClusterHelper cluster(cluster_parameters(c));
    n_sites = c.sites;
    const int d = cluster.dimension(), N = n_sites;
    auto phase = [&](int k, int r) {
      double p = 0.;
      for (int x = 0; x < d; ++x) p += cluster.cluster_momentum(k, x) * cluster.cluster_coordinate(r, x);
      return p;
    };
    // K'' = K + K' if their phases agree on every site of the cluster
    auto index_of = [&](auto phase_of_r) {
      for (int k = 0; k < N; ++k) {
        bool same = true;
        for (int r = 0; r < N; ++r) same = same && std::abs(std::exp(cplx(0., phase(k, r) - phase_of_r(r))) - 1.) < 1e-9;
        if (same) return k;
      }
      throw std::logic_error("not a cluster momentum");
    };
    sum.assign(N, std::vector<int>(N));
    minus.resize(N);
    for (int k = 0; k < N; ++k) {
      minus[k] = index_of([&](int r) { return -phase(k, r); });
      for (int kp = 0; kp < N; ++kp) sum[k][kp] = index_of([&](int r) { return phase(k, r) + phase(kp, r); });
    }

    const int M = 2 * N, dim = 1 << M;
    const std::vector<Eigen::MatrixXcd> a = exact_two_particle::annihilators(M);
    const Eigen::MatrixXcd id = Eigen::MatrixXcd::Identity(dim, dim);
    Eigen::MatrixXcd H = Eigen::MatrixXcd::Zero(dim, dim);
    for (int k = 0; k < N; ++k) {
      double eps = 0.;
      for (int x = 0; x < d; ++x) eps += -2. * t * std::cos(cluster.cluster_momentum(k, x));
      for (int s = 0; s < 2; ++s) H += (eps - c.mu) * a[k + N * s].adjoint() * a[k + N * s];
    }
    for (int r = 0; r < N; ++r) {
      Eigen::MatrixXcd n[2];
      for (int s = 0; s < 2; ++s) {
        Eigen::MatrixXcd cr = Eigen::MatrixXcd::Zero(dim, dim);
        for (int k = 0; k < N; ++k) cr += std::exp(cplx(0., phase(k, r))) / std::sqrt(double(N)) * a[k + N * s];
        n[s] = cr.adjoint() * cr;
      }
      H += c.U * (n[0] - 0.5 * id) * (n[1] - 0.5 * id);
    }
    std::vector<int> block(dim);
    for (int state = 0; state < dim; ++state) {
      int n_up = 0, n_dn = 0, K = 0;
      for (int k = 0; k < N; ++k) {
        if (state >> k & 1) ++n_up, K = sum[K][k];
        if (state >> (k + N) & 1) ++n_dn, K = sum[K][k];
      }
      block[state] = n_up + (N + 1) * (n_dn + (N + 1) * K);
    }
    system.reset(new exact_two_particle::exact_system(H, block, a, beta));
  }

  // the exact value of the measured G4 of a channel at (Q, K, K') for each frequency
  // (nu, w, w') in the order of the measured vector
  std::vector<cplx> G4(const std::string& channel, int Q, int K, int Kp) const {
    const bool ph = channel.compare(0, 2, "ph") == 0;
    const int s2 = channel[4] == 'd' ? 1 : 0;  // spin of the second pair
    const int N = n_sites;
    std::array<int, 4> mode;
    if (ph)
      mode = {K, sum[K][Q], sum[Kp][Q] + N * s2, Kp + N * s2};
    else
      mode = {K, sum[Q][minus[Kp]], sum[Q][minus[K]] + N * s2, Kp + N * s2};
    std::vector<std::array<int, 4> > n(2 * (2 * n_omega4_bose + 1) * n_omega4 * 2 * n_omega4);
    for (int nu = -n_omega4_bose; nu <= n_omega4_bose; ++nu)
      for (int w = -n_omega4; w < n_omega4; ++w)
        for (int wp = -n_omega4; wp < n_omega4; ++wp) {
          const int odd_w = 2 * w + 1, odd_wp = 2 * wp + 1;
          if (ph)
            n[freqindex3(nu, w, wp)] = {odd_w, -(odd_w + 2 * nu), odd_wp + 2 * nu, -odd_wp};
          else
            n[freqindex3(nu, w, wp)] = {odd_w, -(2 * nu - odd_wp), 2 * nu - odd_w, -odd_wp};
        }
    std::vector<cplx> X = system->X(mode, {false, true, false, true}, n);
    for (cplx& x : X) x *= N / beta;
    return X;
  }
};

const char* const isolated = "dca.INITIAL_G0 = ISOLATED\ndca.G0_OMEGA_INPUT = no_G0.h5\n";

// G4 of the isolated cluster of the case against exact diagonalization.
void expect_exact_G4(const dca_case& c) {
  const fs::path dir = case_directory(c);
  ASSERT_NO_FATAL_FAILURE(run_dca(dir, c));
  const exact_cluster exact(c);

  alps::hdf5::archive ar((dir / "sim.h5").string(), "r");
  double sign;
  ar["/simulation/results/Sign/mean/value"] >> sign;
  ASSERT_EQ(sign, 1.);

  struct comparison {
    std::string name;
    double mean, error, exact;
  };
  std::vector<comparison> comparisons;
  int triplets = 0;
  for (int Q = 0; Q < c.sites; ++Q)
    for (int K = 0; K < c.sites; ++K)
      for (int Kp = 0; Kp < c.sites; ++Kp) {
        if (!ar.is_data("/simulation/results/" + ctaux_names::G4("ph_ud", "re", Q, K, Kp) + "/mean/value")) continue;
        ++triplets;
        for (const char* channel : ctaux_names::G4_channels) {
          const std::vector<cplx> X = exact.G4(channel, Q, K, Kp);
          const measured re = result(ar, ctaux_names::G4(channel, "re", Q, K, Kp)),
                         im = result(ar, ctaux_names::G4(channel, "im", Q, K, Kp));
          for (std::size_t i = 0; i < X.size(); ++i) {
            const std::string at = std::string(channel) + "(Q=" + std::to_string(Q) + ",K=" + std::to_string(K) +
                                   ",K'=" + std::to_string(Kp) + ")[" + std::to_string(i) + "]";
            comparisons.push_back({"Re " + at, re.mean[i], re.error[i], X[i].real()});
            comparisons.push_back({"Im " + at, im.mean[i], im.error[i], X[i].imag()});
          }
        }
      }
  ASSERT_GT(triplets, 0) << "no G4 observables in " << (dir / "sim.h5");
  // Entries that vanish in every configuration by the symmetry of the cluster
  // have error bars of the size of the rounding; they have to vanish, exactly
  // as well.
  const double rounding = 1e-12;
  int statistical = 0;
  for (const comparison& m : comparisons)
    if (m.error > rounding) ++statistical;
    else {
      EXPECT_LT(std::abs(m.mean), rounding) << m.name << " vanishes in every configuration";
      EXPECT_LT(std::abs(m.exact), rounding) << m.name << " vanishes in every configuration";
    }
  mc_hypothesis::family checks(statistical);
  for (const comparison& m : comparisons)
    if (m.error > rounding) checks.expect(m.name, m.mean, m.error, m.exact);
}

TEST(CtauxTwoParticle, IsolatedClusterAgainstExactDiagonalization) {
  expect_exact_G4({"ctaux_g4_cluster", "Betts2D-4A", 4, 1., 0., std::string(isolated) + fourpoint_parameters,
                   CTAUX_TEST_SWEEPS});
}

TEST(CtauxTwoParticle, IsolatedChainAgainstExactDiagonalization) {
  expect_exact_G4({"ctaux_g4_chain", "Chain1D_4", 4, 1., 0., std::string(isolated) + fourpoint_parameters,
                   CTAUX_TEST_SWEEPS});
}

TEST(CtauxTwoParticle, ChannelSwitchAndCitations) {
  struct run {
    std::string channels;  // empty: no two-particle measurement
    bool ph, pp;
    const char* citation;  // title of ctaux's citation box
  };
  const run runs[] = {{"", false, false, "ALPS CT-AUX cluster impurity solver:"},
                      {"BOTH", true, true, "ALPS CT-AUX solver with ph and pp G4 measurement:"},
                      {"PH", true, false, "ALPS CT-AUX solver with ph G4 measurement:"},
                      {"PP", false, true, "ALPS CT-AUX solver with pp G4 measurement:"}};
  std::map<std::string, std::vector<double> > both;  // G4 of the BOTH run
  for (const run& r : runs) {
    const std::string extra = r.channels.empty()
                                  ? std::string()
                                  : fourpoint_parameters + "ctaux.FOURPOINT_CHANNELS = " + r.channels + "\n";
    const dca_case c{"ctaux_g4_channels_" + (r.channels.empty() ? std::string("none") : r.channels), "Betts2D-4A", 4,
                     1., 0., std::string(isolated) + extra, 2000};
    const fs::path dir = case_directory(c);
    ASSERT_NO_FATAL_FAILURE(run_dca(dir, c));
    SCOPED_TRACE(c.name);

    // ctaux's citation box (in dca.log, after dca's own): the references of the
    // channels it measures
    std::ifstream log(dir / "dca.log");
    const std::string text((std::istreambuf_iterator<char>(log)), std::istreambuf_iterator<char>());
    EXPECT_NE(text.find(std::string("Recommended citations for ") + r.citation), std::string::npos);
    EXPECT_EQ(text.find("Physical Review B 100, 235107 (2019)") != std::string::npos, r.ph);
    EXPECT_EQ(text.find("Physical Review Letters 115, 116402") != std::string::npos, r.pp);

    alps::hdf5::archive ar((dir / "sim.h5").string(), "r");
    int compared = 0;
    for (int Q = 0; Q < 4; ++Q)
      for (int K = 0; K < 4; ++K)
        for (int Kp = 0; Kp < 4; ++Kp)
          for (const char* channel : ctaux_names::G4_channels)
            for (const char* part : {"re", "im"}) {
              const std::string name = ctaux_names::G4(channel, part, Q, K, Kp);
              const std::string path = "/simulation/results/" + name + "/mean/value";
              const bool ph_channel = std::string(channel).compare(0, 2, "ph") == 0;
              const bool expected = ph_channel ? r.ph : r.pp;
              if (!ar.is_data(path)) {
                if (r.channels == "BOTH") continue;  // not a representative triplet
                EXPECT_FALSE(expected && both.count(name)) << name << " is missing";
                continue;
              }
              EXPECT_TRUE(expected) << name << " is measured but its channel is not";
              std::vector<double> value;
              ar[path] >> value;
              if (r.channels == "BOTH")
                both[name] = value;
              else {
                ASSERT_TRUE(both.count(name)) << name;
                EXPECT_EQ(value, both[name]) << name << " differs from the BOTH run";
                ++compared;
              }
            }
    if (r.channels == "BOTH") EXPECT_FALSE(both.empty());
    if (r.channels == "PH" || r.channels == "PP") EXPECT_EQ(compared, int(both.size()) / 2);
  }
}

TEST(CtauxTwoParticle, OneSiteClusterAgainstCthybSegment) {
#ifndef CTHYB_SEGMENT_EXECUTABLE
  GTEST_SKIP() << "ct-hyb-segment is not built";
#else
  const double U = 2., eps_d = -0.3;
  const std::vector<double> eps_l = {-1.2, 0.1, 0.9}, V_l = {0.6, 0.8, 0.5};
  const dca_case c{"ctaux_g4_bath", "Betts2D-1A", 1, U, 0., "dca.G0_OMEGA_INPUT = G0_in.h5\n" + fourpoint_parameters,
                   CTAUX_TEST_SWEEPS};
  const fs::path dir = case_directory(c);
  write_bath_G0(dir / "G0_in.h5", c, eps_d, eps_l, V_l);
  ASSERT_NO_FATAL_FAILURE(run_dca(dir, c));

  // CT-HYB: Delta(tau) = -sum_l V_l^2 e^{-tau eps_l}/(1 + e^{-beta eps_l}) on n_tau+1
  // points; the solver adds U/2 to MU, so MU = -eps_d gives the level eps_d of
  // U (n_up - 1/2)(n_dn - 1/2).
  const int n_tau = 2000, runs = CTHYB_TEST_RUNS, n_w2 = 2 * n_omega4, n_W = n_omega4_bose + 1;
  {
    std::ofstream delta(dir / "delta.dat");
    delta.precision(17);
    for (int i = 0; i <= n_tau; ++i) {
      const double tau = beta * i / n_tau;
      double d = 0.;
      for (std::size_t l = 0; l < eps_l.size(); ++l)
        d -= V_l[l] * V_l[l] * std::exp(-tau * eps_l[l]) / (1. + std::exp(-beta * eps_l[l]));
      delta << i << ' ' << d << ' ' << d << '\n';
    }
  }
  const int size = n_W * n_w2 * n_w2;
  std::vector<std::vector<double> > ud_re(runs), ud_im(runs), uu_re(runs), uu_im(runs);
  for (int r = 0; r < runs; ++r) {
    const fs::path run = dir / ("cthyb_" + std::to_string(r));
    fs::create_directories(run);
    std::ofstream parms(run / "params.ini");
    parms << "BETA = " << beta << "\nU = " << U << "\nMU = " << -eps_d << "\nFLAVORS = 2\nN = " << n_tau
          << "\nNMATSUBARA = " << n_w2 + n_W << "\nMAX_TIME = 600\nSEED = " << 100 + r
          << "\ncthyb.DELTA = " << (dir / "delta.dat").string() << "\ncthyb.SWEEPS = " << CTHYB_TEST_SWEEPS
          << "\ncthyb.THERMALIZATION = 10000\ncthyb.N_MEAS = 10\ncthyb.MEASURE_g2w = 1\ncthyb.N_w2 = " << n_omega4
          << "\ncthyb.N_W = " << n_W << "\n";
    parms.close();
    const fs::path cwd = fs::current_path();
    fs::current_path(run);
    const int status = std::system("\"" CTHYB_SEGMENT_EXECUTABLE "\" params.ini > cthyb.log 2>&1");
    fs::current_path(cwd);
    ASSERT_EQ(status, 0) << "ct-hyb-segment failed, see " << (run / "cthyb.log");
    alps::hdf5::archive ar((run / "sim.h5").string(), "r");
    auto read = [&](const std::string& name) {
      std::vector<double> v;
      ar["/simulation/results/" + name + "/mean/value"] >> v;
      return v;
    };
    ud_re[r] = read("g2w_re_1_0");
    ud_im[r] = read("g2w_im_1_0");
    const std::vector<double> uu_re_0 = read("g2w_re_0_0"), uu_im_0 = read("g2w_im_0_0"),
                              uu_re_1 = read("g2w_re_1_1"), uu_im_1 = read("g2w_im_1_1");
    ASSERT_EQ(ud_re[r].size(), std::size_t(size));
    uu_re[r].resize(size);
    uu_im[r].resize(size);
    for (int i = 0; i < size; ++i) {
      uu_re[r][i] = (uu_re_0[i] + uu_re_1[i]) / 2.;
      uu_im[r][i] = (uu_im_0[i] + uu_im_1[i]) / 2.;
    }
  }
  // the mean of the runs and its error
  auto mean_error = [&](const std::vector<std::vector<double> >& v, int i) {
    double m = 0., m2 = 0.;
    for (int r = 0; r < runs; ++r) m += v[r][i] / runs;
    for (int r = 0; r < runs; ++r) m2 += (v[r][i] - m) * (v[r][i] - m);
    return std::make_pair(m, std::sqrt(m2 / (runs - 1) / runs));
  };

  alps::hdf5::archive ar((dir / "sim.h5").string(), "r");
  const measured aux_ud_re = result(ar, ctaux_names::G4("ph_ud", "re", 0, 0, 0)),
                 aux_ud_im = result(ar, ctaux_names::G4("ph_ud", "im", 0, 0, 0)),
                 aux_uu_re = result(ar, ctaux_names::G4("ph_uu", "re", 0, 0, 0)),
                 aux_uu_im = result(ar, ctaux_names::G4("ph_uu", "im", 0, 0, 0));
  struct comparison {
    std::string name;
    double difference, error;
  };
  // Entries that vanish in every configuration of both codes (ph_uu at nu = 0
  // and w = w') have error bars of the size of the rounding; they vanish in both.
  // Some vanish in every configuration of ctaux only (Im ph_ud at nu = 0 and
  // w' = -w); there the error of cthyb decides.
  const double rounding = 1e-12;
  std::vector<comparison> comparisons;
  for (int W = 0; W < n_W; ++W)
    for (int w2 = -n_omega4; w2 < n_omega4; ++w2)
      for (int w3 = -n_omega4; w3 < n_omega4; ++w3) {
        const int nu = -W, w = w2 + W, wp = w3 + W;
        if (w >= n_omega4 || wp >= n_omega4) continue;
        const int i_hyb = W * n_w2 * n_w2 + (w2 + n_omega4) * n_w2 + (w3 + n_omega4), i_aux = freqindex3(nu, w, wp);
        const std::string at = "(nu=" + std::to_string(nu) + ",w=" + std::to_string(w) + ",w'=" + std::to_string(wp) + ")";
        auto add = [&](const std::string& name, const measured& aux, const std::vector<std::vector<double> >& hyb) {
          const std::pair<double, double> h = mean_error(hyb, i_hyb);
          std::cout << name << at << ": ctaux " << aux.mean[i_aux] << " +- " << aux.error[i_aux] << ", cthyb "
                    << h.first << " +- " << h.second << '\n';
          if (aux.error[i_aux] < rounding && h.second < rounding) {
            EXPECT_LT(std::abs(aux.mean[i_aux]), rounding) << name << at << " of ctaux vanishes in every configuration";
            EXPECT_LT(std::abs(h.first), rounding) << name << at << " of cthyb vanishes in every configuration";
            return;
          }
          comparisons.push_back({name + at + " ctaux - cthyb", aux.mean[i_aux] - h.first,
                                 std::sqrt(aux.error[i_aux] * aux.error[i_aux] + h.second * h.second)});
        };
        add("Re ph_ud", aux_ud_re, ud_re);
        add("Im ph_ud", aux_ud_im, ud_im);
        add("Re ph_uu", aux_uu_re, uu_re);
        add("Im ph_uu", aux_uu_im, uu_im);
      }
  mc_hypothesis::family checks(comparisons.size());
  for (const comparison& m : comparisons) checks.expect(m.name, m.difference, m.error, 0.);
#endif
}
}  // namespace
