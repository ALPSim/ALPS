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
/// @brief names of the G(K, iw_n) observables, shared by the measurement and the evaluation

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
}

#endif
