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

#ifndef ALPS_UTILITY_SEQUENCE_COMPARISONS_HPP
#define ALPS_UTILITY_SEQUENCE_COMPARISONS_HPP

#include <alps/type_traits/is_sequence.hpp>
#include <alps/type_traits/element_type.hpp>

#include <type_traits>

#include <algorithm>

namespace alps {
namespace numeric {

  template <class X, class BinaryPredicate>                                                                                                                     
  inline typename std::enable_if< !is_sequence<X>::value, bool>::type                                                                         
        at_least_one (const X& value1, const X& value2, const BinaryPredicate& pred) {                                                                               
    return pred(value1, value2);                                                                                                  
  }                                                                                                                                      
                                                                                                                                         
  template <class X, class BinaryPredicate>                                                                                                                   
  inline typename std::enable_if< is_sequence<X>::value, bool>::type                                                                          
        at_least_one (const X& sequence, const typename element_type<X>::type & value, const BinaryPredicate& pred) {                                                
    return sequence.end() != std::find_if(sequence.begin(), sequence.end(), [&pred, &value](auto const & x) -> bool { return pred(x, value); } );                      
  }                                                                                                                                      
                                                                                                                                         
  template <class X, class BinaryPredicate>                                                                                                                   
  inline typename std::enable_if< is_sequence<X>::value, bool>::type                                                                          
        at_least_one (const typename element_type<X>::type & value, const X& sequence, const BinaryPredicate& pred) {                                                
    return sequence.end() != std::find_if(sequence.begin(), sequence.end(), [&pred, &value](auto const & x) -> bool { return pred(value, x); } );                      
  }                                                                                                                                      
                                                                                                                                         
  template <class X, class BinaryPredicate>                                                                                                                    
  inline typename std::enable_if< is_sequence<X>::value, bool>::type                                                                          
        at_least_one (const X& sequence1, const X& sequence2, const BinaryPredicate& pred) {                                                                         
    return !(std::equal(sequence1.begin(), sequence1.end(), sequence2.begin(), [&pred](auto const & a, auto const & b) { return !pred(a, b); }));     
  }


} // ending namespace numeric
} // ending namespace alps

#endif

