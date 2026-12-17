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

#ifndef LOOPER_TYPE_H
#define LOOPER_TYPE_H

#include <type_traits>

namespace looper {

//
// QMC types
//

struct classical {};
struct path_integral {};
struct sse {};

//
// meta functions
//

template<typename QMC>
struct is_path_integral
{ typedef std::false_type type; };

template<>
struct is_path_integral<path_integral>
{ typedef std::true_type type; };

template<typename QMC>
struct is_sse
{ typedef std::false_type type; };

template<>
struct is_sse<sse>
{ typedef std::true_type type; };

} // end namepspace looper

#endif // LOOPER_TYPE_H
