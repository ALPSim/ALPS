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

#ifndef ALPS_NUMERIC_SCALAR_PRODUCT_HPP
#define ALPS_NUMERIC_SCALAR_PRODUCT_HPP

#include <alps/functional.h>
#include <alps/type_traits/element_type.hpp>

#include <algorithm>
#include <cassert>
#include <functional>
#include <numeric>
#include <valarray>

namespace alps { namespace numeric {

template <typename T1, typename T2>
struct scalar_product_return_type : detail::auto_deduce_multiply_return_type<typename element_type<T1>::type,typename element_type<T2>::type>
{
};

/// the scalar product of two sequences, with the elements of the first one conjugated
template <typename T1, typename T2>
typename scalar_product_return_type<T1,T2>::type scalar_product(T1 const& t1, T2 const& t2)
{
    assert(t1.size() == t2.size());
    return std::inner_product(t1.begin(), t1.end(), t2.begin()
        , typename scalar_product_return_type<T1,T2>::type()
        , std::plus<typename scalar_product_return_type<T1,T2>::type>()
        , conj_mult<typename T1::value_type, typename T2::value_type>()
    );
}

/// \overload
template <class T>
inline T scalar_product(const std::valarray<T>& c1, const std::valarray<T>& c2) 
{
  return std::inner_product(data(c1),data(c1)+c1.size(),data(c2),T(), std::plus<T>(),conj_mult<T,T>());
}

} } // namespace alps::numeric

#endif // ALPS_NUMERIC_SCALAR_PRODUCT_HPP
