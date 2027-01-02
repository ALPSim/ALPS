/*****************************************************************************
 *
 * ALPS DMFT Project
 *
 * Copyright (C) 2012-2026 by Emanuel Gull
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

/// @file ctauxfourpoint.cpp
/// @brief the two-particle Green's function G4(Q, K, K'; nu, w, w')
///
/// For each configuration, the two-frequency Green's function
/// g(K1 w1, K2 w2) = sum_pq e^{i w1 tau_p} e^{i K1 r_p} M_pq e^{-i w2 tau_q} e^{-i K2 r_q}
/// is computed with two passes of one-dimensional nonequispaced FFTs (NFFT3),
/// then dressed with G0 and the disconnected term. G4 follows from Wick's
/// theorem for the configuration, in the particle-hole and particle-particle
/// channels and for equal and opposite spins, and is averaged over the
/// momentum triplets that the cluster symmetries map onto each other.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

#include "ctauxsim.h"
#include "ctauxnames.h"
#include "ctauxnfft.h"

namespace {
/// the index of the frequencies nu (bosonic), w1, w2 (fermionic) in the G4 vectors
inline int freqindex3(int nu, int omega1, int omega2, int n_omega4_bose, int n_omega4){
  return (nu+n_omega4_bose)*n_omega4*n_omega4*4+(omega1+n_omega4)*n_omega4*2+(omega2+n_omega4);
}
/// the index of the fermionic frequencies f1, f2 in the two-frequency Green's function
inline int freqindex2(int f1, int f2, int w4_range){
  return (f1+w4_range)*w4_range*2+(f2+w4_range);
}
}

/// The momentum pairs of the two-frequency Green's function, the momentum sums
/// and differences, and the symmetry classes of the triplets (K, K', Q).
void CTAUX::set_k_vectors_to_sample(){
  for(int i=0;i<n_sites;++i){
    for(int j=0;j<n_sites;++j){
      k_vectors_to_sample.push_back(std::make_pair(i,j));
    }
  }

  // momentum sums and differences (modulo 2 pi)
  momenta_diff.assign(n_sites, std::vector<int>(n_sites, -1));
  momenta_sum.assign(n_sites, std::vector<int>(n_sites, -1));
  double tol=1.e-14;
  for(int K=0;K<n_sites;++K){
    for(int Kprime=0;Kprime<n_sites;++Kprime){
      double sum_x=momenta[K][0]+momenta[Kprime][0]; if(sum_x>M_PI+tol) sum_x-=2*M_PI; if(sum_x<-M_PI+tol) sum_x+=2*M_PI;
      double diff_x=momenta[K][0]-momenta[Kprime][0]; if(diff_x<-M_PI+tol) diff_x+=2*M_PI; if(diff_x>M_PI+tol) diff_x-=2*M_PI;
      double sum_y=0;
      double diff_y=0;
      if(dimensionality>1){
        sum_y=momenta[K][1]+momenta[Kprime][1]; if(sum_y>M_PI+tol) sum_y-=2*M_PI; if(sum_y<-M_PI+tol) sum_y+=2*M_PI;
        diff_y=momenta[K][1]-momenta[Kprime][1]; if(diff_y<-M_PI+tol) diff_y+=2*M_PI; if(diff_y>M_PI+tol) diff_y-=2*M_PI;
      }
      for(int Q=0;Q<n_sites;++Q){
        if(std::abs(sum_x-momenta[Q][0])<tol && (dimensionality==2?std::abs(sum_y-momenta[Q][1])<tol:true)){
          momenta_sum[K][Kprime]=Q;
        }
        if(std::abs(diff_x-momenta[Q][0])<tol && (dimensionality==2?std::abs(diff_y-momenta[Q][1])<tol:true)){
          momenta_diff[K][Kprime]=Q;
        }
      }
      if(momenta_sum[K][Kprime]==-1 || momenta_diff[K][Kprime]==-1)
        throw std::logic_error("ctaux two-particle measurement: the sum or difference of cluster momenta "
                               +std::to_string(K)+" and "+std::to_string(Kprime)+" is not a cluster momentum");
    }
  }

  // the symmetries map (K, K', Q) to (table(s,K), table(s,K'), table(s,Q)); each
  // triplet is measured at the smallest index of its class
  const auto &table=CT->symmetry_table_k_space();
  vertex_symmetry_map.assign(n_sites*n_sites*n_sites,n_sites*n_sites*n_sites);
  vertex_multiplicity_map.assign(n_sites*n_sites*n_sites,0);
  for(int K=0;K<n_sites;++K){
    for(int Kprime=0;Kprime<n_sites;++Kprime){
      for(int Q=0;Q<n_sites;++Q){
        for(int s=0;s<(int)table.rows();++s){
          vertex_symmetry_map[K*n_sites*n_sites+Kprime*n_sites+Q]=std::min(vertex_symmetry_map[K*n_sites*n_sites+Kprime*n_sites+Q], table(s, K)*n_sites*n_sites+table(s,Kprime)*n_sites+table(s,Q));
        }
        vertex_multiplicity_map[vertex_symmetry_map[K*n_sites*n_sites+Kprime*n_sites+Q]]++;
      }
    }
  }
}

/// the observables of the two-particle measurement; binning: binning analysis for the errors of G4
void CTAUX::define_fourpoint_observables(bool binning){
  for(std::size_t momenta_pair=0;momenta_pair<k_vectors_to_sample.size();++momenta_pair){
    const int k1=k_vectors_to_sample[momenta_pair].first;
    const int k2=k_vectors_to_sample[momenta_pair].second;
    for(int spin=0;spin<2;++spin)
      for(const char *part : {"re", "im"})
        measurements<<vec_obs_t(ctaux_names::G_omega_omega(spin, part, k1, k2));
  }
  for(int Q=0;Q<n_sites;++Q)
    for(int K=0;K<n_sites;++K)
      for(int Kprime=0;Kprime<n_sites;++Kprime)
        if(vertex_multiplicity_map[K*n_sites*n_sites+Kprime*n_sites+Q]!=0)
          for(int c=0;c<4;++c)
            if(c<2 ? measure_ph : measure_pp)
              for(const char *part : {"re", "im"}){
                const std::string name=ctaux_names::G4(ctaux_names::G4_channels[c], part, Q, K, Kprime);
                if(binning) measurements<<vec_obs_t(name);
                else        measurements<<alps::accumulators::NoBinningAccumulator<std::vector<double> >(name);
              }
}

/// the two-frequency Green's functions g(K1 w1, K2 w2) of both spins for the
/// momentum pairs in k_vectors_to_sample, at the fermionic frequencies
/// -w4_range, ..., w4_range-1, and from them G4
void CTAUX::recompute_green_matsubara_kspace_4point(){
  int size=M_up.size1();

  nfft_plan nfft1d;
  nfft_init_1d(&nfft1d,2*w4_range, size);
  for(int i=0; i<size;++i){
    nfft1d.x[i]=times[i]/beta-0.5;
  }
  ctaux_nfft::precompute(nfft1d);

  if(coeff_up.size()!=(std::size_t)(2*w4_range)){
    coeff_up.assign(2*w4_range,std::vector<std::complex<double> >());
    coeff_dn.assign(2*w4_range,std::vector<std::complex<double> >());
  }
  if(coeff_up[0].size()<(std::size_t)size){
    for(int i=0;i<2*w4_range;++i)
    {
      coeff_up[i].resize(size,0.);
      coeff_dn[i].resize(size,0.);
    }
  }
  if(g_twofreq_up.size()!=(std::size_t)n_sites){
    g_twofreq_up.assign(n_sites, std::vector<std::vector<std::complex<double> > >(n_sites));
    g_twofreq_dn.assign(n_sites, std::vector<std::vector<std::complex<double> > >(n_sites));
  }

  for(std::size_t momenta_pair=0;momenta_pair<k_vectors_to_sample.size();++momenta_pair){
    alps::gf::momentum_index k1(k_vectors_to_sample[momenta_pair].first);
    alps::gf::momentum_index k2(k_vectors_to_sample[momenta_pair].second);
    g_twofreq_up[k1()][k2()].assign(4*w4_range*w4_range, 0.);
    g_twofreq_dn[k1()][k2()].assign(4*w4_range*w4_range, 0.);
    // first pass: the transform over p for each q
    for(int q=0;q<size;++q){
      std::complex<double> sitesq_exp=exp_miksite[k2()+n_sites*sites[q] ];
      std::complex<double> timesq_exp=std::exp(std::complex<double>(0., times[q]*M_PI/beta));

      // spin up
      for(int p=0;p<size;++p){
        std::complex<double> sitesp_exp=exp_iksite[k1()+n_sites*sites[p] ];
        std::complex<double> timesp_exp=std::exp(std::complex<double>(0., times[p]*M_PI/beta));
        std::complex<double> coeffp=M_up(p,q)*timesp_exp*sitesp_exp;
        nfft1d.f[p][0]=coeffp.real();
        nfft1d.f[p][1]=coeffp.imag();
      }
      ctaux_nfft::adjoint(nfft1d);
      for(int i=0;i<2*w4_range;i++){
        coeff_up[i][q]=std::complex<double>(nfft1d.f_hat[i][0],nfft1d.f_hat[i][1]);
        coeff_up[i][q]*=timesq_exp*sitesq_exp;
      }

      // spin down
      for(int p=0;p<size;++p){
        std::complex<double> sitesp_exp=exp_iksite[k1()+n_sites*sites[p] ];
        std::complex<double> timesp_exp=std::exp(std::complex<double>(0., times[p]*M_PI/beta));
        std::complex<double> coeffp=M_dn(p,q)*timesp_exp*sitesp_exp;
        nfft1d.f[p][0]=coeffp.real();
        nfft1d.f[p][1]=coeffp.imag();
      }
      ctaux_nfft::adjoint(nfft1d);
      for(int i=0;i<2*w4_range;i++){
        coeff_dn[i][q]=std::complex<double>(nfft1d.f_hat[i][0],nfft1d.f_hat[i][1]);
        coeff_dn[i][q]*=timesq_exp*sitesq_exp;
      }
    }

    // second pass: the transform over q for each first frequency n
    for(alps::gf::matsubara_index n(0);n<2*w4_range;++n){
      // spin up
      for(int q=0;q<size;++q)
      {
        nfft1d.f[q][0]=coeff_up[n()][q].real();
        nfft1d.f[q][1]=coeff_up[n()][q].imag();
      }
      ctaux_nfft::adjoint(nfft1d);
      for(int m=0;m<2*w4_range;++m){
        g_twofreq_up[k1()][k2()][n()*2*w4_range+m] = std::complex<double>(nfft1d.f_hat[2*w4_range-1-m][0],nfft1d.f_hat[2*w4_range-1-m][1]);
      }

      // spin down
      for(int q=0;q<size;++q)
      {
        nfft1d.f[q][0]=coeff_dn[n()][q].real();
        nfft1d.f[q][1]=coeff_dn[n()][q].imag();
      }
      ctaux_nfft::adjoint(nfft1d);
      for(int m=0;m<2*w4_range;++m){
        g_twofreq_dn[k1()][k2()][n()*2*w4_range+m] = std::complex<double>(nfft1d.f_hat[2*w4_range-1-m][0],nfft1d.f_hat[2*w4_range-1-m][1]);
      }

      // dress with G0(K1, w1) G0(K2, w2); negative frequencies from G0(-w) = G0(w)^*
      for(alps::gf::matsubara_index m(0);m<2*w4_range;++m)
      {
        double coeffs;
        if((n()-m())%2==0)
          coeffs=-1.;
        else
          coeffs=1.;
        std::complex<double> prefactor0;
        std::complex<double> prefactor1;
        if(n()>=w4_range){
          prefactor0=green0_matsubara_kspace(n-w4_range,k1,alps::gf::index(0));
          prefactor1=green0_matsubara_kspace(n-w4_range,k1,alps::gf::index(1));
        }
        else{
          prefactor0=std::conj(green0_matsubara_kspace(alps::gf::matsubara_index(w4_range-n()-1),k1,alps::gf::index(0)));
          prefactor1=std::conj(green0_matsubara_kspace(alps::gf::matsubara_index(w4_range-n()-1),k1,alps::gf::index(1)));
        }
        if(m>=w4_range){
          prefactor0*=green0_matsubara_kspace(m-w4_range,k2,alps::gf::index(0));
          prefactor1*=green0_matsubara_kspace(m-w4_range,k2,alps::gf::index(1));
        }
        else{
          prefactor0*=std::conj(green0_matsubara_kspace(alps::gf::matsubara_index(w4_range-m()-1),k2,alps::gf::index(0)));
          prefactor1*=std::conj(green0_matsubara_kspace(alps::gf::matsubara_index(w4_range-m()-1),k2,alps::gf::index(1)));
        }
        g_twofreq_up[k1()][k2()][n()*2*w4_range+m()] *= -coeffs*prefactor0;
        g_twofreq_dn[k1()][k2()][n()*2*w4_range+m()] *= -coeffs*prefactor1;
      }
      // the disconnected term beta n_sites G0(K1, w1), for K1 = K2 and w1 = w2
      std::complex<double> delta0=(k1() != k2())?0.:(n>=w4_range)?(green0_matsubara_kspace(n-w4_range,k1,alps::gf::index(0))):(std::conj(green0_matsubara_kspace(alps::gf::matsubara_index(w4_range-n()-1),k1,alps::gf::index(0))));
      std::complex<double> delta1=(k1() != k2())?0.:(n>=w4_range)?(green0_matsubara_kspace(n-w4_range,k1,alps::gf::index(1))):(std::conj(green0_matsubara_kspace(alps::gf::matsubara_index(w4_range-n()-1),k1,alps::gf::index(1))));
      g_twofreq_up[k1()][k2()][n()*2*w4_range+n()]+=delta0*beta*double(n_sites);
      g_twofreq_dn[k1()][k2()][n()*2*w4_range+n()]+=delta1*beta*double(n_sites);
    }
  }
  nfft_finalize(&nfft1d);

  compute_spin_channel_vertex(g_twofreq_up, g_twofreq_dn);

  // the two-frequency Green's functions themselves
  std::vector<double> buffer(4*w4_range*w4_range,0.);
  for(std::size_t momenta_pair=0;momenta_pair<k_vectors_to_sample.size();++momenta_pair){
    int k1=k_vectors_to_sample[momenta_pair].first;
    int k2=k_vectors_to_sample[momenta_pair].second;
    for(int i=0;i<4*w4_range*w4_range;++i) buffer[i]=g_twofreq_up[k1][k2][i].real()*sign;
    measurements[ctaux_names::G_omega_omega(0, "re", k1, k2)]<<buffer;
    for(int i=0;i<4*w4_range*w4_range;++i) buffer[i]=g_twofreq_up[k1][k2][i].imag()*sign;
    measurements[ctaux_names::G_omega_omega(0, "im", k1, k2)]<<buffer;
    for(int i=0;i<4*w4_range*w4_range;++i) buffer[i]=g_twofreq_dn[k1][k2][i].real()*sign;
    measurements[ctaux_names::G_omega_omega(1, "re", k1, k2)]<<buffer;
    for(int i=0;i<4*w4_range*w4_range;++i) buffer[i]=g_twofreq_dn[k1][k2][i].imag()*sign;
    measurements[ctaux_names::G_omega_omega(1, "im", k1, k2)]<<buffer;
  }
}

/// G4 from the two-frequency Green's functions of the configuration by Wick's
/// theorem, following David Luitz' thesis (Eq. 4.42), symmetrized over the
/// cluster symmetries and both spins. Q is the momentum transfer, nu the bosonic
/// frequency (-n_omega4_bose, ..., n_omega4_bose); K, K' the external momenta and
/// w, w' the fermionic frequencies (-n_omega4, ..., n_omega4-1).
void CTAUX::compute_spin_channel_vertex(const twofreq_gf_type & g_twofreq_up, const twofreq_gf_type &g_twofreq_dn){
  int tot_freq_size=(2*n_omega4_bose+1)*(2*n_omega4)*(2*n_omega4);
  if(G4_ph_ud.size()!=(std::size_t)n_sites){
    typedef std::vector<std::vector<std::vector<std::complex<double> > > > table_t;
    G4_ph_ud.assign(n_sites, table_t(n_sites, std::vector<std::vector<std::complex<double> > >(n_sites)));
    G4_ph_uu=G4_ph_ud; G4_pp_ud=G4_ph_ud; G4_pp_uu=G4_ph_ud;
  }
  for(int Q=0;Q<n_sites;++Q){
    for(int K=0;K<n_sites;++K){
      for(int Kprime=0;Kprime<n_sites;++Kprime){
        int symmetrized_Kprime_index=(vertex_symmetry_map[K*n_sites*n_sites+Kprime*n_sites+Q]/n_sites)%n_sites;
        int symmetrized_K_index=vertex_symmetry_map[K*n_sites*n_sites+Kprime*n_sites+Q]/(n_sites*n_sites);
        int symmetrized_Q_index=vertex_symmetry_map[K*n_sites*n_sites+Kprime*n_sites+Q]%n_sites;
        if(measure_ph){
          G4_ph_ud[symmetrized_Q_index][symmetrized_K_index][symmetrized_Kprime_index].assign(tot_freq_size, 0.);
          G4_ph_uu[symmetrized_Q_index][symmetrized_K_index][symmetrized_Kprime_index].assign(tot_freq_size, 0.);
        }
        if(measure_pp){
          G4_pp_ud[symmetrized_Q_index][symmetrized_K_index][symmetrized_Kprime_index].assign(tot_freq_size, 0.);
          G4_pp_uu[symmetrized_Q_index][symmetrized_K_index][symmetrized_Kprime_index].assign(tot_freq_size, 0.);
        }
      }
    }
  }

  for(int Q=0;Q<n_sites;++Q){
    for(int K=0;K<n_sites;++K){
      for(int Kprime=0;Kprime<n_sites;++Kprime){
        int symmetrized_K_index=vertex_symmetry_map[K*n_sites*n_sites+Kprime*n_sites+Q]/(n_sites*n_sites);
        int symmetrized_Kprime_index=(vertex_symmetry_map[K*n_sites*n_sites+Kprime*n_sites+Q]/n_sites)%n_sites;
        int symmetrized_Q_index=vertex_symmetry_map[K*n_sites*n_sites+Kprime*n_sites+Q]%n_sites;
        const double norm=2.*vertex_multiplicity_map[symmetrized_K_index*n_sites*n_sites+symmetrized_Kprime_index*n_sites+symmetrized_Q_index]*beta*n_sites;
        std::vector<std::complex<double> > &ph_ud=G4_ph_ud[symmetrized_Q_index][symmetrized_K_index][symmetrized_Kprime_index];
        std::vector<std::complex<double> > &ph_uu=G4_ph_uu[symmetrized_Q_index][symmetrized_K_index][symmetrized_Kprime_index];
        std::vector<std::complex<double> > &pp_ud=G4_pp_ud[symmetrized_Q_index][symmetrized_K_index][symmetrized_Kprime_index];
        std::vector<std::complex<double> > &pp_uu=G4_pp_uu[symmetrized_Q_index][symmetrized_K_index][symmetrized_Kprime_index];
        for(int nu=-n_omega4_bose;nu<=n_omega4_bose;++nu){
          for(int omega=-n_omega4;omega<n_omega4;++omega){
            for(int omegaprime=-n_omega4;omegaprime<n_omega4;++omegaprime){
              const int index=freqindex3(nu, omega, omegaprime, n_omega4_bose, n_omega4);
              // Following Ale's convention: chi( (nu Q); (omega K), (omega' K') ) = < G((omega K), (omega K)+(nu Q)) G((omega' K')+(nu Q),(omega' K')) >
              // This is the three-frequency function, of dimension beta^3, not beta^4.
              // Note the bug in the spins of Eq. 7a; it should read ((nu sigma), (nu'+omega) sigma'; (nu' sigma'), (nu+omega) sigma).
              if(measure_ph){
                ph_ud[index]
                +=( g_twofreq_up[K                     ][momenta_sum[K][Q]][freqindex2(omega        ,(omega     +nu), w4_range)] // Wick up dn
                   *g_twofreq_dn[momenta_sum[Kprime][Q]][Kprime           ][freqindex2(omegaprime+nu,(omegaprime   ), w4_range)]
                   +g_twofreq_dn[K                     ][momenta_sum[K][Q]][freqindex2(omega        ,(omega     +nu), w4_range)] // Wick dn up
                   *g_twofreq_up[momenta_sum[Kprime][Q]][Kprime           ][freqindex2(omegaprime+nu,(omegaprime   ), w4_range)]
                   )/norm*sign;

                ph_uu[index]
                +=( g_twofreq_up[K                     ][momenta_sum[K][Q]][freqindex2(omega        ,omega     +nu, w4_range)] // Wick up up
                   *g_twofreq_up[momenta_sum[Kprime][Q]][Kprime           ][freqindex2(omegaprime+nu,omegaprime   , w4_range)]
                   -g_twofreq_up[K                     ][Kprime           ][freqindex2(omega        ,omegaprime   , w4_range)]
                   *g_twofreq_up[momenta_sum[Kprime][Q]][momenta_sum[K][Q]][freqindex2(omegaprime+nu,omega     +nu, w4_range)]

                   +g_twofreq_dn[K                     ][momenta_sum[K][Q]][freqindex2(omega        ,omega     +nu, w4_range)] // Wick dn dn
                   *g_twofreq_dn[momenta_sum[Kprime][Q]][Kprime           ][freqindex2(omegaprime+nu,omegaprime   , w4_range)]
                   -g_twofreq_dn[K                     ][Kprime           ][freqindex2(omega        ,omegaprime   , w4_range)]
                   *g_twofreq_dn[momenta_sum[Kprime][Q]][momenta_sum[K][Q]][freqindex2(omegaprime+nu,omega     +nu, w4_range)]
                   )/norm*sign;
              }

              if(measure_pp){
                // G4 pp (omega, nu-omega, nu-omegaprime, omegaprime) = 1/beta [ G2(omega, nu-omegaprime)G2(nu-omega,omegaprime)
                //                                                              -G2(omega, omegaprime)G2(nu-omega,nu-omegaprime) ]
                pp_ud[index]
                +=( g_twofreq_up[K                 ][momenta_diff[Q][Kprime]][freqindex2(omega     ,nu-omegaprime-1, w4_range)] // Wick up dn
                   *g_twofreq_dn[momenta_diff[Q][K]][Kprime                 ][freqindex2(nu-omega-1,omegaprime,      w4_range)]
                   +g_twofreq_dn[K                 ][momenta_diff[Q][Kprime]][freqindex2(omega     ,nu-omegaprime-1, w4_range)] // spin symmetrized
                   *g_twofreq_up[momenta_diff[Q][K]][Kprime                 ][freqindex2(nu-omega-1,omegaprime,      w4_range)]
                   )/norm*sign;

                pp_uu[index]
                +=( g_twofreq_up[K                 ][momenta_diff[Q][Kprime]][freqindex2(omega     ,nu-omegaprime-1, w4_range)] // Wick up up
                   *g_twofreq_up[momenta_diff[Q][K]][Kprime                 ][freqindex2(nu-omega-1,omegaprime     , w4_range)]
                   -g_twofreq_up[K                 ][Kprime                 ][freqindex2(omega     ,omegaprime     , w4_range)]
                   *g_twofreq_up[momenta_diff[Q][K]][momenta_diff[Q][Kprime]][freqindex2(nu-omega-1,nu-omegaprime-1, w4_range)]

                   +g_twofreq_dn[K                 ][momenta_diff[Q][Kprime]][freqindex2(omega     ,nu-omegaprime-1, w4_range)] // Wick dn dn
                   *g_twofreq_dn[momenta_diff[Q][K]][Kprime                 ][freqindex2(nu-omega-1,omegaprime     , w4_range)]
                   -g_twofreq_dn[K                 ][Kprime                 ][freqindex2(omega     ,omegaprime     , w4_range)]
                   *g_twofreq_dn[momenta_diff[Q][K]][momenta_diff[Q][Kprime]][freqindex2(nu-omega-1,nu-omegaprime-1, w4_range)]
                   )/norm*sign;
              }
            }
          }
        }
      }
    }
  }

  std::vector<double> buffer_re(tot_freq_size), buffer_im(tot_freq_size);
  for(int Q=0;Q<n_sites;++Q){
    for(int K=0;K<n_sites;++K){
      for(int Kprime=0;Kprime<n_sites;++Kprime){
        if(vertex_multiplicity_map[K*n_sites*n_sites+Kprime*n_sites+Q]!=0){
          const std::vector<std::complex<double> > *channels[4]={&G4_ph_ud[Q][K][Kprime], &G4_ph_uu[Q][K][Kprime],
                                                                  &G4_pp_ud[Q][K][Kprime], &G4_pp_uu[Q][K][Kprime]};
          for(int c=0;c<4;++c){
            if(!(c<2 ? measure_ph : measure_pp)) continue;
            for(int i=0;i<tot_freq_size;++i){
              buffer_re[i]=(*channels[c])[i].real();
              buffer_im[i]=(*channels[c])[i].imag();
            }
            measurements[ctaux_names::G4(ctaux_names::G4_channels[c], "re", Q, K, Kprime)]<<buffer_re;
            measurements[ctaux_names::G4(ctaux_names::G4_channels[c], "im", Q, K, Kprime)]<<buffer_im;
          }
        }
      }
    }
  }
}
