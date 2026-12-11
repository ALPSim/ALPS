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

/// @file ctauxnames.h
/// @brief names of the observables, shared by the measurement, the evaluation and the tests

#ifndef ALPS_DMFT_CTAUXNAMES_H
#define ALPS_DMFT_CTAUXNAMES_H

#include <string>

namespace ctaux_names {
/// normal state: G_omega_up_re<k>, G_omega_down_im<k>, ...
inline std::string G_omega(int spin, const char *part, int k){
  return std::string("G_omega_") + (spin==0?"up":"down") + "_" + part + std::to_string(k);
}

/// the blocks of (K, Q=K+(pi,pi)) in the double unit cell
const char *const blocks[4] = {"K_K", "K_Q", "Q_K", "Q_Q"};

/// double unit cell: G_omega_up_re_K_K<k>, G_omega_dn_im_Q_K<k>, ... for even k
inline std::string G_omega_block(int spin, const char *part, const char *block, int k){
  return std::string("G_omega_") + (spin==0?"up":"dn") + "_" + part + "_" + block + std::to_string(k);
}

/// two-frequency Green's function g(K1 w1, K2 w2): G_omega_omega_up_re<k1>_<k2>_times_sign, ...
inline std::string G_omega_omega(int spin, const char *part, int k1, int k2){
  return std::string("G_omega_omega_") + (spin==0?"up":"down") + "_" + part + std::to_string(k1) + "_" + std::to_string(k2) + "_times_sign";
}

/// the channels of G4: particle-hole and particle-particle, opposite and equal spins
const char *const G4_channels[4] = {"ph_ud", "ph_uu", "pp_ud", "pp_uu"};

/// G4(Q, K, K'; nu, w, w'): G4_Q_K_Kprime_nu_omega_omegaprime_ph_ud_re_<Q>_<K>_<K'>_times_sign, ...
inline std::string G4(const char *channel, const char *part, int Q, int K, int Kprime){
  return std::string("G4_Q_K_Kprime_nu_omega_omegaprime_") + channel + "_" + part + "_" + std::to_string(Q) + "_"
         + std::to_string(K) + "_" + std::to_string(Kprime) + "_times_sign";
}
}

#endif
