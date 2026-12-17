/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 1999-2010 by Matthias Troyer <troyer@itp.phys.ethz.ch>,
*                            Synge Todo <wistaria@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id$ */

#ifndef ALPS_NUMERIC_IS_EQUAL_HPP
#define ALPS_NUMERIC_IS_EQUAL_HPP

#include <alps/config.h>
#include <type_traits>
#include <algorithm>
#include <complex>
#include <vector>
#include <cmath>
#include <cstddef>

namespace alps { namespace numeric {

//
// is_equal
//

template<unsigned int N, class T, class U>
inline bool is_equal(T x, U y,
  typename std::enable_if<std::is_integral<T>::value >::type* = 0,
  typename std::enable_if<std::is_integral<U>::value >::type* = 0)
{ return x == y; }
template<unsigned int N, class T, class U>
inline bool is_equal(T x, U y,
  typename std::enable_if<std::is_floating_point<T>::value >::type* = 0,
  typename std::enable_if<std::is_floating_point<U>::value >::type* = 0)
{ return is_zero<N>(x) ? is_zero<N>(y) : is_zero<N>((x-y)/x); }
template<unsigned int N, class T, class U>
inline bool is_equal(T x, U y,
  typename std::enable_if<std::is_floating_point<T>::value >::type* = 0,
  typename std::enable_if<std::is_integral<U>::value >::type* = 0)
{ return is_equal<N>(x, T(y)); }
template<unsigned int N, class T, class U>
inline bool is_equal(T x, U y,
  typename std::enable_if<std::is_integral<T>::value >::type* = 0,
  typename std::enable_if<std::is_floating_point<U>::value >::type* = 0)
{ return is_equal<N>(y, x); }

namespace detail {

template<unsigned int N, class T, class U>
struct is_equal_helper
{
  static bool result(const T& x, const U& y,
    typename std::enable_if<!std::is_arithmetic<U>::value >::type* = 0)
  { return x == y; }
  static bool result(const T& x, U y,
    typename std::enable_if<std::is_arithmetic<U>::value >::type* = 0)
  { return x == y; }
};
template<unsigned int N, class T, class U>
struct is_equal_helper<N, std::complex<T>, std::complex<U> >
{
  static bool result(const std::complex<T>& x, const std::complex<U>& y)
  { return is_equal<N>(x.real(), y.real()) && is_equal<N>(x.imag(), y.imag()); }
};
template<unsigned int N, class T, class U>
struct is_equal_helper<N, std::complex<T>, U>
{
  static bool result(const std::complex<T>& x, const U& y,
    typename std::enable_if<!std::is_arithmetic<U>::value >::type* = 0)
  { return x == y; }
  static bool result(const std::complex<T>& x, U y,
    typename std::enable_if<std::is_arithmetic<U>::value >::type* = 0)
  { return is_equal<N>(x.real(), y) && is_zero<N>(x.imag()); }
};

} // end namespace detail

template<unsigned int N, class T, class U>
inline bool is_equal(const T& x, const U& y,
  typename std::enable_if<!std::is_arithmetic<T>::value >::type* = 0,
  typename std::enable_if<!std::is_arithmetic<U>::value >::type* = 0)
{ return detail::is_equal_helper<N, T, U>::result(x, y); }
template<unsigned int N, class T, class U>
inline bool is_equal(const T& x, U y,
  typename std::enable_if<!std::is_arithmetic<T>::value >::type* = 0,
  typename std::enable_if<std::is_arithmetic<U>::value >::type* = 0)
{ return detail::is_equal_helper<N, T, U>::result(x, y); }
template<unsigned int N, class T, class U>
inline bool is_equal(T x, const U& y,
  typename std::enable_if<std::is_arithmetic<T>::value >::type* = 0,
  typename std::enable_if<!std::is_arithmetic<U>::value >::type* = 0)
{ return detail::is_equal_helper<N, U, T>::result(y, x); }

template<class T, class U>
inline bool is_equal(T x, U y,
  typename std::enable_if<std::is_integral<T>::value >::type* = 0,
  typename std::enable_if<std::is_integral<U>::value >::type* = 0)
{ return x == y; }
template<class T, class U>
inline bool is_equal(T x, U y,
  typename std::enable_if<std::is_floating_point<T>::value >::type* = 0,
  typename std::enable_if<std::is_floating_point<U>::value >::type* = 0)
{ return is_zero(x) ? is_zero(y) : is_zero((x-y)/x); }
template<class T, class U>
inline bool is_equal(T x, U y,
  typename std::enable_if<std::is_floating_point<T>::value >::type* = 0,
  typename std::enable_if<std::is_integral<U>::value >::type* = 0)
{ return is_equal(x, T(y)); }
template<class T, class U>
inline bool is_equal(T x, U y,
  typename std::enable_if<std::is_integral<T>::value >::type* = 0,
  typename std::enable_if<std::is_floating_point<U>::value >::type* = 0)
{ return is_equal(U(x), y); }
template<class T, class U>
inline bool is_equal(const T& x, const U& y,
  typename std::enable_if<!std::is_arithmetic<T>::value >::type* = 0,
  typename std::enable_if<!std::is_arithmetic<U>::value >::type* = 0)
{ return x == y; }
template<class T, class U>
inline bool is_equal(const T& x, U y,
  typename std::enable_if<!std::is_arithmetic<T>::value >::type* = 0,
  typename std::enable_if<std::is_arithmetic<U>::value >::type* = 0)
{ return x == y; }
template<class T, class U>
inline bool is_equal(T x, const U& y,
  typename std::enable_if<std::is_arithmetic<T>::value >::type* = 0,
  typename std::enable_if<!std::is_arithmetic<U>::value >::type* = 0)
{ return x == y; }
template<class T, class U>
inline bool is_equal(const std::complex<T>& x, const std::complex<U>& y)
{ return is_equal(x.real(), y.real()) && is_equal(x.imag(), y.imag()); }
template<class T, class U>
inline bool is_equal(const std::complex<T>& x, U y,
  typename std::enable_if<std::is_arithmetic<U>::value >::type* = 0)
{ return is_equal(x.real(), y) && is_zero(x.imag()); }
template<class T, class U>
inline bool is_equal(T x, const std::complex<U>& y,
  typename std::enable_if<std::is_arithmetic<T>::value >::type* = 0)
{ return is_equal(y, x); }

} } // end namespace alps::numeric

#endif // ALPS_MATH_HPP
