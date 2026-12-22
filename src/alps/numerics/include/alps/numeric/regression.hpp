/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* Copyright (C) 2011-2012 by Lukas Gamper <gamperl@gmail.com>,
*                            Matthias Troyer <troyer@itp.phys.ethz.ch>,
*                            Maximilian Poprawe <poprawem@ethz.ch>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#ifndef ALPS_NUMERIC_REGRESSION_HPP
#define ALPS_NUMERIC_REGRESSION_HPP

#include <alps/numeric/vector_functions.hpp>

#include <complex>
#include <exception>
#include <utility>

namespace alps {
namespace numeric {


template <class Iterator>
std::pair<double,double> linear_timeseries_fit (Iterator y_begin, Iterator y_end) {

  // LHS = trans(X) * X (symmetric)
  // rhs = trans(X) * y

  size_t count = 1;
  
  double LHS11(0.);
  double LHS12(0.);
  double LHS22(0.);

  double rhs1(0.);
  double rhs2(0.);

  double beta1(0.);
  double beta2(0.);

  double det(0.);

  while (y_begin != y_end) {

    LHS12 += count;
    LHS22 += count * count;

    rhs1 += *y_begin;
    rhs2 += (*y_begin) * count;
//    std::cout << "\n rhs1  " << rhs1 << "\n rhs2  " << rhs2 << "\n iter" << *y_begin; // DEBUG

    ++y_begin; ++count;
  }

  LHS11 = count;

  if ( (det = (LHS11 * LHS22 - LHS12 * LHS12) ) == 0.) throw std::runtime_error("Regression Error: System is not determined!");

  beta1 = (LHS22 * rhs1 - LHS12 * rhs2) / det;
  beta2 = (LHS11 * rhs2 - LHS12 * rhs1) / det;

//  std::cout << " LHS22  " << LHS22 << " rhs2  " << rhs2; // DEBUG

  return std::make_pair(beta1, beta2);

}

template <class Iterator>
std::pair<double,double> exponential_timeseries_fit (Iterator y_begin, Iterator y_end) {
  std::vector<double> log_values;

  for(Iterator iter = y_begin; iter != y_end; ++iter) {
    if (*iter <= 0.) {std::cout << "Warning: cannot fit negative values!\n"; break;}
    log_values.push_back(std::log(*iter));
  }

  std::pair<double, double> OUT = linear_timeseries_fit(log_values.begin(), log_values.end());
  OUT.first = std::exp(OUT.first);

  return OUT;
}




} // ending namespace numeric
} // ending namespace alps

#endif
