// Copyright (C) 2026 ALPS collaboration. SPDX-License-Identifier: MIT
//
// A multi_array is saved to HDF5 as one dataset of scalars. One of vectors
// used to go through an element-wise path that skipped element 0 and gave the
// chunk one entry per element, so the write overran a buffer (ASan reports it);
// for an empty array it read past the end. Both now throw.
#include <gtest/gtest.h>

#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/multi_array.hpp>
#include <alps/hdf5/vector.hpp>
#include <alps/testing/temporary_directory.hpp>

#include <boost/multi_array.hpp>

#include <string>
#include <vector>

TEST(Hdf5MultiArrayElements, VectorsAreRefused) {
  alps::testing::TemporaryDirectory temporary;
  typedef boost::multi_array<std::vector<double>, 1> array_type;
  array_type filled(boost::extents[2]);
  filled[0] = std::vector<double>{1., 2.};
  filled[1] = std::vector<double>{3., 4.};
  alps::hdf5::archive ar((temporary.path() / "elements.h5").string(), "w");
  EXPECT_THROW(ar["/filled"] << filled, alps::hdf5::wrong_type);
  EXPECT_THROW(ar["/empty"] << array_type(boost::extents[0]), alps::hdf5::wrong_type);
  ar["/vectors"] << std::vector<std::vector<double>>(2, std::vector<double>(2, 1.));
  EXPECT_THROW(ar["/vectors"] >> filled, alps::hdf5::wrong_type);
}
