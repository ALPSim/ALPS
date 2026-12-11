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

/// @file ctauxnfft.h
/// @brief adjoint NFFTs that are safe for few Fourier modes on all NFFT3 versions
///
/// The fast adjoint NFFT spreads each node over 2m+2 points of an oversampled
/// grid of n = 2 next_power_of_2(N) points, with the cutoff m = 8 by default.
/// For N <= m or n <= 2m+2, as for N = 6, the window does not fit: NFFT 3.4 and
/// later then switch to the direct adjoint themselves, but NFFT 3.3 and earlier
/// run the fast one, which writes out of bounds. These helpers make the same
/// switch on every version. They are for one-dimensional plans.

#pragma once

#include "nfft3.h"

namespace ctaux_nfft {

/// whether the plan has too few Fourier modes for the fast transform
inline bool use_direct(const nfft_plan &plan) {
  return plan.N[0] <= plan.m || plan.n[0] <= 2 * plan.m + 2;
}

/// precompute the window at the nodes, which the fast transform needs
inline void precompute(nfft_plan &plan) {
  if (!use_direct(plan) && (plan.flags & PRE_ONE_PSI)) nfft_precompute_one_psi(&plan);
}

/// the adjoint NFFT of plan.f into plan.f_hat
inline void adjoint(nfft_plan &plan) {
  if (use_direct(plan))
    nfft_adjoint_direct(&plan);
  else
    nfft_adjoint(&plan);
}

}  // namespace ctaux_nfft
