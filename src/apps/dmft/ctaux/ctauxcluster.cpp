/*****************************************************************************
 *
 * ALPS DMFT Project
 *
 * Copyright (C) 2009-2026 by Emanuel Gull
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

/// @file ctauxcluster.cpp
/// @brief cluster operations of the solver that the dca framework does not provide:
/// the double unit cell G(K, tau) in real space, and the high-frequency tail of G.

#include <cmath>
#include <stdexcept>
#include <Eigen/Dense>
#include "ctauxsim.h"

// Adapted from DoubleCellClusterTransformer::transform_into_real_space in
// libcluster/cluster_transform.cpp of CQMP/DMFT, which the ALPS dca framework
// no longer has because the loop does not use it.
cluster_itime_realspace_gf double_cell_into_real_space(const ClusterTransformer &CT, const double_cell_itime_kspace_gf &G){
  cluster_itime_realspace_gf G_rs(alps::gf::itime_r1_r2_sigma_gf(G.mesh1(), CT.real_space_mesh(), CT.real_space_mesh(), G.mesh4()));
  G_rs.initialize();
  const double n_sites=G_rs.mesh2().extent();
  for (alps::gf::momentum_index k(0); k<G.mesh2().extent(); k+=2) {
    for (int q1=0; q1<2; ++q1) {
      for (int q2=0; q2<2; ++q2) {
        for (alps::gf::real_space_index i(0); i<G_rs.mesh2().extent(); ++i) {
          for (alps::gf::real_space_index j(0); j<G_rs.mesh3().extent(); ++j) {
            double phase = 0.;
            for (int d=0; d<CT.dimension(); ++d)
              phase += CT.cluster_momentum(k()+q1,d)*CT.cluster_coordinate(i(),d)-CT.cluster_momentum(k()+q2,d)*CT.cluster_coordinate(j(),d);
            for (alps::gf::itime_index t(0); t<G.mesh1().extent(); ++t)
              for (alps::gf::index spin(0); spin<G.mesh4().extent(); ++spin)
                G_rs(t,i,j,spin)+=G(t, k+q1, alps::gf::index(q2), spin)*(std::cos(phase)/n_sites);
          }
        }
      }
    }
  }
  return G_rs;
}

namespace {
template<class GF> void require_bare_tail(const GF &G0){
  if(G0.min_tail_order()==alps::gf::TAIL_NOT_SET || G0.min_tail_order()>1 || G0.max_tail_order()<3)
    throw std::runtime_error("ctaux: G0 has no high-frequency tail of the orders 1 to 3; the solver needs it for the tail of G");
}

// The high-frequency terms of the self-energy of the interaction
// U (n_up n_dn - (n_up+n_dn)/2) on each site i, for spin s:
// Sigma_i = U (n_i,-s - 1/2) + U^2 n_i,-s (1 - n_i,-s)/(iw) + ...
// returned as the site average (s0, s1) and the staggered average (s0q, s1q)
// with the factor stagger[i] (+1 or -1 on the two sublattices).
struct hartree_terms { double s0, s1, s0q, s1q; };
hartree_terms hartree(double U, const std::vector<double> &n_other, const std::vector<double> &stagger){
  hartree_terms h={0.,0.,0.,0.};
  const double n_sites=n_other.size();
  for(std::size_t i=0;i<n_other.size();++i){
    const double s0=U*(n_other[i]-0.5), s1=U*U*n_other[i]*(1.-n_other[i]);
    h.s0+=s0/n_sites;           h.s1+=s1/n_sites;
    h.s0q+=stagger[i]*s0/n_sites; h.s1q+=stagger[i]*s1/n_sites;
  }
  return h;
}
}

// G = (G0^-1 - Sigma)^-1 with G0 = 1/(iw) + m1/(iw)^2 + m2/(iw)^3 and
// Sigma = s0 + s1/(iw) has the tail 1/(iw) + c2/(iw)^2 + c3/(iw)^3 with
// c2 = m1 + s0 and c3 = m2 + m1 s0 + s0 m1 + s0^2 + s1.
void attach_hartree_tail(cluster_matsubara_kspace_gf &G, const cluster_matsubara_kspace_gf &G0, double U,
                         const std::vector<double> &n_up, const std::vector<double> &n_dn){
  require_bare_tail(G0);
  const std::vector<double> uniform(n_up.size(), 1.);
  alps::gf::k_sigma_gf c1(G.mesh2(), G.mesh3()), c2(G.mesh2(), G.mesh3()), c3(G.mesh2(), G.mesh3());
  for(alps::gf::index f(0); f<G.mesh3().extent(); ++f) {
    const hartree_terms h=hartree(U, f()==0?n_dn:n_up, uniform);
    for(alps::gf::momentum_index k(0); k<G.mesh2().extent(); ++k) {
      const double m1=G0.tail(2)(k,f), m2=G0.tail(3)(k,f);
      c1(k,f)=1.;
      c2(k,f)=m1+h.s0;
      c3(k,f)=m2+2.*m1*h.s0+h.s0*h.s0+h.s1;
    }
  }
  G.set_tail(1,c1);
  G.set_tail(2,c2);
  G.set_tail(3,c3);
}

// The same in the double unit cell, where the 2x2 block of the momenta (K, K+Q)
// has the element (i,j) at momentum index k+i and flavor j. The Hartree terms
// are diagonal in real space; in the block, their site average is on the
// diagonal and their staggered average off the diagonal.
void attach_hartree_tail(double_cell_matsubara_kspace_gf &G, const double_cell_matsubara_kspace_gf &G0, double U,
                         const std::vector<double> &n_up, const std::vector<double> &n_dn, const ClusterTransformer &CT){
  require_bare_tail(G0);
  std::vector<double> stagger(n_up.size());
  for(std::size_t i=0;i<stagger.size();++i){
    double phase=0.;
    for(int d=0; d<CT.dimension(); ++d)
      phase+=(CT.cluster_momentum(1,d)-CT.cluster_momentum(0,d))*CT.cluster_coordinate(i,d);
    stagger[i]=std::cos(phase);
    if(std::abs(std::abs(stagger[i])-1.)>1.e-8)
      throw std::logic_error("ctaux: the double unit cell momenta K and K+Q do not give a staggered factor +-1");
  }
  typedef Eigen::Matrix2d M;
  alps::gf::k_sigma1_sigma2_gf c1(G.mesh2(), G.mesh3(), G.mesh4()), c2(G.mesh2(), G.mesh3(), G.mesh4()), c3(G.mesh2(), G.mesh3(), G.mesh4());
  for(alps::gf::index spin(0); spin<G.mesh4().extent(); ++spin) {
    const hartree_terms h=hartree(U, spin()==0?n_dn:n_up, stagger);
    M s0, s1;
    s0 << h.s0, h.s0q, h.s0q, h.s0;
    s1 << h.s1, h.s1q, h.s1q, h.s1;
    for(alps::gf::momentum_index k(0); k<G.mesh2().extent(); k+=2) {
      M m1, m2;
      for(int i=0;i<2;++i) for(int j=0;j<2;++j){
        m1(i,j)=G0.tail(2)(k+i, alps::gf::index(j), spin);
        m2(i,j)=G0.tail(3)(k+i, alps::gf::index(j), spin);
      }
      const M t2=m1+s0, t3=m2+m1*s0+s0*m1+s0*s0+s1;
      for(int i=0;i<2;++i) for(int j=0;j<2;++j){
        c1(k+i, alps::gf::index(j), spin)=(i==j?1.:0.);
        c2(k+i, alps::gf::index(j), spin)=t2(i,j);
        c3(k+i, alps::gf::index(j), spin)=t3(i,j);
      }
    }
  }
  G.set_tail(1,c1);
  G.set_tail(2,c2);
  G.set_tail(3,c3);
}
