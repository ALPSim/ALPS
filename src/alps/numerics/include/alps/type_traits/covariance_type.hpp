/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 2010 by Matthias Troyer <troyer@comp-phys.org>,
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id: obsvalue.h 3435 2009-11-28 14:45:38Z troyer $ */

#ifndef ALPS_TYPE_TRAITS_COVARIANCE_TYPE_H
#define ALPS_TYPE_TRAITS_COVARIANCE_TYPE_H

#include <type_traits>
#include <alps/type_traits/average_type.hpp>
#include <alps/type_traits/element_type.hpp>
#include <alps/type_traits/is_sequence.hpp>
#include <Eigen/Core>


namespace alps {

// The covariance of two observables: a number for scalar observables and a
// matrix for vector-valued ones.
template <class T>
struct covariance_type
{
 typedef typename std::conditional<is_sequence<T>::value,
     Eigen::Matrix<
       typename average_type<typename element_type<T>::type>::type,
       Eigen::Dynamic, Eigen::Dynamic
     >,
     typename average_type<T>::type
   >::type type;
};


} // end namespace alps

#endif // ALPS_TYPE_TRAITS_COVARIANCE_TYPE_H
