/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 1997-2006 by Synge Todo <wistaria@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#ifndef LOOPER_DIVIDE_IF_POSITIVE_H
#define LOOPER_DIVIDE_IF_POSITIVE_H

#include <type_traits>

namespace looper {

//
// dip (divide_if_positive)
//

template<typename T, typename U>
T dip(T x, U y,
      typename std::enable_if<std::is_arithmetic<T>::value >::type* = 0,
      typename std::enable_if<std::is_arithmetic<U>::value >::type* = 0)
{ return (y > U(0)) ? (x / y) : T(0); }

template<typename T, typename U>
T dip(T x, U const& y,
      typename std::enable_if<std::is_arithmetic<T>::value >::type* = 0,
      typename std::enable_if<!std::is_arithmetic<U>::value >::type* = 0)
{ return (y > U(0)) ? (x / y) : T(0); }

template<typename T, typename U>
T dip(T const& x, U y,
      typename std::enable_if<!std::is_arithmetic<T>::value >::type* = 0,
      typename std::enable_if<std::is_arithmetic<U>::value >::type* = 0)
{ return (y > U(0)) ? (x / y) : T(0); }

template<typename T, typename U>
T dip(T const& x, U const& y,
      typename std::enable_if<!std::is_arithmetic<T>::value >::type* = 0,
      typename std::enable_if<!std::is_arithmetic<U>::value >::type* = 0)
{ return (y > U(0)) ? (x / y) : T(0); }

template<typename T, typename U>
T divide_if_positive(T x, U y,
      typename std::enable_if<std::is_arithmetic<T>::value >::type* = 0,
      typename std::enable_if<std::is_arithmetic<U>::value >::type* = 0)
{ return dip(x, y); }

template<typename T, typename U>
T divide_if_positive(T x, U const& y,
      typename std::enable_if<std::is_arithmetic<T>::value >::type* = 0,
      typename std::enable_if<!std::is_arithmetic<U>::value >::type* = 0)
{ return dip(x, y); }

template<typename T, typename U>
T divide_if_positive(T const& x, U y,
      typename std::enable_if<!std::is_arithmetic<T>::value >::type* = 0,
      typename std::enable_if<std::is_arithmetic<U>::value >::type* = 0)
{ return dip(x, y); }

template<typename T, typename U>
T divide_if_positive(T const& x, U const& y,
      typename std::enable_if<!std::is_arithmetic<T>::value >::type* = 0,
      typename std::enable_if<!std::is_arithmetic<U>::value >::type* = 0)
{ return dip(x, y); }

} // end namespace looper

#endif // LOOPER_DIVIDE_IF_POSITIVE_H
