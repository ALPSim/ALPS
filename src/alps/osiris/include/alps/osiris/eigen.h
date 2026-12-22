/***************************************************************************
 * $Id$
 *
 * Copyright (C) 2026 ALPS Collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 **************************************************************************/

#ifndef OSIRIS_EIGEN_H
#define OSIRIS_EIGEN_H

// Reading and writing Eigen column vectors in dumps: the number of elements
// followed by the elements.

#include <alps/osiris/dump.h>
#include <Eigen/Core>
#include <cstdint>

namespace alps {

template <class T>
inline alps::IDump& operator>>(alps::IDump& dump, Eigen::Matrix<T, Eigen::Dynamic, 1>& x)
{
  x.resize(uint32_t(dump));
  if (x.size())
    dump.read_array(x.size(), x.data());
  return dump;
}

template <class T>
inline alps::ODump& operator<<(alps::ODump& dump, const Eigen::Matrix<T, Eigen::Dynamic, 1>& x)
{
  dump << uint32_t(x.size());
  if (x.size())
    dump.write_array(x.size(), x.data());
  return dump;
}

} // end namespace alps

#endif // OSIRIS_EIGEN_H
