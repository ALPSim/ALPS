/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                                 *
 * ALPS Project: Algorithms and Libraries for Physics Simulations                  *
 *                                                                                 *
 * ALPS Libraries                                                                  *
 *                                                                                 *
 * Copyright (C) 2010 - 2012 by Lukas Gamper <gamperl@gmail.com>                   *
 *                                                                                 *
 * ALPS Project: https://alps.comp-phys.org/                                       *
 * SPDX-License-Identifier: MIT                                                    *
 *                                                                                 *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include <gtest/gtest.h>
#include <alps/testing/temporary_directory.hpp>

#include <alps/hdf5/archive.hpp>
#include <iostream>
#include <alps/hdf5/vector.hpp>
#include <alps/hdf5/multi_array.hpp>

#include <boost/multi_array.hpp>
#include <filesystem>

#include <vector>

using namespace std;
using boost::multi_array;

TEST(Hdf5, MultiArray)
{
    alps::testing::TemporaryDirectory temporary;
    if (std::filesystem::exists(std::filesystem::path((temporary.path() / "test_hdf5_multi_array.h5").string())))
        std::filesystem::remove(std::filesystem::path((temporary.path() / "test_hdf5_multi_array.h5").string()));

    multi_array<double,2> a( boost::extents[3][3] );
    multi_array<double,2> b( boost::extents[4][4] );

    std::fill(a.data(), a.data() + a.num_elements(), 1.25);
    std::fill(b.data(), b.data() + b.num_elements(), -2.5);
    // Write
    {
        alps::hdf5::archive ar((temporary.path() / "test_hdf5_multi_array.h5").string(),"a");
        vector< multi_array<double,2> > v(2,a);
        ar << alps::make_pvp("uniform",v);
        v.push_back(b);
        ar << alps::make_pvp("nonuniform",v);
    }

    // Read
    {
        alps::hdf5::archive ar((temporary.path() / "test_hdf5_multi_array.h5").string(),"r");
        vector< multi_array<double,2> > w;
        ar >> alps::make_pvp("nonuniform",w);
        ASSERT_EQ(w.size(), 3u);
        EXPECT_EQ(w[0], a);
        EXPECT_EQ(w[1], a);
        EXPECT_EQ(w[2], b);
        ar >> alps::make_pvp("uniform",w);
        ASSERT_EQ(w.size(), 2u);
        EXPECT_EQ(w[0], a);
        EXPECT_EQ(w[1], a);
    }

    if (std::filesystem::exists(std::filesystem::path((temporary.path() / "test_hdf5_multi_array.h5").string())))
        std::filesystem::remove(std::filesystem::path((temporary.path() / "test_hdf5_multi_array.h5").string()));

}

#include <alps/hdf5/complex.hpp>
#include <complex>

// Loading checks the stored rank against the array's rank.
template <typename T> class MultiArrayRank : public ::testing::Test {};
using element_types = ::testing::Types<double, std::complex<double>>;
TYPED_TEST_SUITE(MultiArrayRank, element_types);

TYPED_TEST(MultiArrayRank, LoadChecksRank) {
  alps::testing::TemporaryDirectory temporary;
  std::string const name = (temporary.path() / "rank.h5").string();
  multi_array<TypeParam, 2> stored(boost::extents[3][4]);
  for (std::size_t i = 0; i < stored.num_elements(); ++i) stored.data()[i] = TypeParam(i);
  multi_array<TypeParam, 1> line(boost::extents[3]);
  for (std::size_t i = 0; i < line.num_elements(); ++i) line.data()[i] = TypeParam(i);
  {
    alps::hdf5::archive ar(name, "w");
    ar["/matrix"] << stored;
    ar["/line"] << line;
    ar["/empty"] << multi_array<TypeParam, 2>(boost::extents[0][0]);
  }
  alps::hdf5::archive ar(name, "r");

  multi_array<TypeParam, 2> same(boost::extents[1][1]);
  ar["/matrix"] >> same;
  EXPECT_EQ(same, stored);

  // A rank-2 dataset has one dimension too many for a rank-1 array.
  multi_array<TypeParam, 1> lower(boost::extents[1]);
  EXPECT_THROW(ar["/matrix"] >> lower, alps::hdf5::archive_error);

  // A rank-1 dataset has one dimension too few for a rank-2 array. Complex
  // data is stored as (3, 2), which has two entries.
  multi_array<TypeParam, 2> higher(boost::extents[1][1]);
  EXPECT_THROW(ar["/line"] >> higher, alps::hdf5::archive_error);

  // An empty array is stored with a single zero extent and loads as empty.
  multi_array<TypeParam, 2> emptied(boost::extents[2][2]);
  ar["/empty"] >> emptied;
  EXPECT_EQ(emptied.num_elements(), 0u);
}
