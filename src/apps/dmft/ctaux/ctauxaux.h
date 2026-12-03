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


#ifndef ALPS_DMFT_CTAUXAUX_H
#define ALPS_DMFT_CTAUXAUX_H

#include "cluster.h"

#include "alps/mc/api.hpp"
#include "alps/mc/mcbase.hpp"
#include "alps/params.hpp"
#include "alps/gf/fourier.hpp"
#include <stack>
#include <queue>
#include <vector>
#include <iostream>
#include <algorithm>
#include <cmath>

#include <blasheader.h>
#include <matrix.h>
#include <general_matrix.h>
#include <chrono>


#ifdef FLOAT
typedef blas::smatrix float_t_matrix;
typedef float float_type;
#else
typedef blas::matrix float_t_matrix;
typedef double float_type;
#endif

/// compute Green's function matrix for a given spin configuration, from Greens function for spins set to zero
void update_from_zero(const float_t_matrix& Green0, float_t_matrix&N, const std::vector<int> & spins, const double gammasigma);
std::string print_hr_time(const std::chrono::system_clock::time_point &t);

template<class X, class Y> inline Y linear_interpolate(const X x0, const X x1, const Y y0, const Y y1, const X x){
  return y0 + (x-x0)/(x1-x0)*(y1-y0);                       
}       
void triginvert_upper(const blas::matrix &A, blas::matrix &Ainv, int size);
void trigsolve_upper(const blas::matrix &A, const blas::vector&b, blas::vector &s, const int size);
void trigsolve_lower(const blas::matrix &A, const blas::vector&b, blas::vector &s, const int size);
void triginvert_lower(const blas::matrix &A, blas::matrix &Ainv, int size);
#endif
