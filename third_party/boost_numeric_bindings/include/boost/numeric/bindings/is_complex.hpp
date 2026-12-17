//
// Copyright (c) 2009 by Rutger ter Borg
//
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE_1_0.txt or copy at
// http://www.boost.org/LICENSE_1_0.txt)
//

#ifndef BOOST_NUMERIC_BINDINGS_IS_COMPLEX_HPP
#define BOOST_NUMERIC_BINDINGS_IS_COMPLEX_HPP

#include <complex>
#include <type_traits>

namespace boost {
namespace numeric {
namespace bindings {

namespace detail {
template< typename T > struct is_complex_impl: std::false_type {};
template< typename T > struct is_complex_impl< std::complex<T> >: std::true_type {};
}

// ALPS: as boost::is_complex, true for cv-qualified std::complex too.
template< typename T >
struct is_complex: detail::is_complex_impl< typename std::remove_cv<T>::type > {};

} // namespace bindings
} // namespace numeric
} // namespace boost

#endif
