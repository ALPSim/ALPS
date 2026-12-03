// Copyright (C) 2026 ALPS collaboration. SPDX-License-Identifier: MIT
//
// Loading a container of contiguous elements checks the stored rank against
// the container's rank plus the element extent ({2} for complex), so data of
// the wrong rank throws instead of being read past the end of the buffer.
#include <gtest/gtest.h>

#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/array.hpp>
#include <alps/hdf5/complex.hpp>
#include <alps/hdf5/multi_array.hpp>
#include <alps/hdf5/stdarray.hpp>
#include <alps/hdf5/ublas/matrix.hpp>
#include <alps/hdf5/ublas/vector.hpp>
#include <alps/hdf5/valarray.hpp>
#include <alps/hdf5/vector.hpp>
#include <alps/hdf5/matrix.hpp>
#include <alps/testing/temporary_directory.hpp>

#include <boost/array.hpp>
#include <boost/multi_array.hpp>
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>

#include <array>
#include <complex>
#include <string>
#include <type_traits>
#include <valarray>
#include <vector>

namespace ublas = boost::numeric::ublas;

template <typename T> class LoadRank : public ::testing::Test {
protected:
  void SetUp() override {
    name_ = (temporary_.path() / "rank.h5").string();
    boost::multi_array<T, 1> line(boost::extents[3]);
    boost::multi_array<T, 2> matrix(boost::extents[3][4]);
    boost::multi_array<T, 3> cube(boost::extents[2][3][4]);
    for (std::size_t i = 0; i < line.num_elements(); ++i) line.data()[i] = T(i);
    for (std::size_t i = 0; i < matrix.num_elements(); ++i) matrix.data()[i] = T(i);
    for (std::size_t i = 0; i < cube.num_elements(); ++i) cube.data()[i] = T(i);
    alps::hdf5::archive ar(name_, "w");
    ar["/line"] << line;
    ar["/matrix"] << matrix;
    ar["/cube"] << cube;
    ar["/empty"] << boost::multi_array<T, 2>(boost::extents[0][0]);
    // Empty, but not all zeros: saved as (0, 3) without the element extent.
    ar["/empty_rows"] << boost::multi_array<T, 2>(boost::extents[0][3]);
  }

  // Loads path into a copy of value; returns the loaded copy.
  template <typename C> C load(std::string const &path, C value) {
    alps::hdf5::archive ar(name_, "r");
    ar[path] >> value;
    return value;
  }

  alps::testing::TemporaryDirectory temporary_;
  std::string name_;
};

using element_types = ::testing::Types<double, std::complex<double>>;
TYPED_TEST_SUITE(LoadRank, element_types);

// One-dimensional containers load rank-1 data and reject rank-2 data. Complex
// set_extent ignores trailing extents, so for complex elements the extra
// dimension used to be read into the buffer; real elements were already
// rejected by the scalar set_extent.
TYPED_TEST(LoadRank, OneDimensionalContainers) {
  using T = TypeParam;
  EXPECT_EQ(this->load("/line", std::vector<T>(1)).size(), 3u);
  EXPECT_EQ(this->load("/line", std::valarray<T>(1)).size(), 3u);
  EXPECT_EQ(this->load("/line", ublas::vector<T>(1)).size(), 3u);
  EXPECT_EQ((this->load("/line", std::array<T, 3>())[2]), T(2));
  EXPECT_EQ((this->load("/line", boost::array<T, 3>())[2]), T(2));
  EXPECT_EQ(this->load("/line", boost::multi_array<T, 1>(boost::extents[1])).num_elements(), 3u);

  EXPECT_THROW(this->load("/matrix", boost::multi_array<T, 1>(boost::extents[1])), alps::hdf5::archive_error);
  if (std::is_same<T, double>::value)
    return;
  EXPECT_THROW(this->load("/matrix", std::vector<T>(1)), alps::hdf5::archive_error);
  EXPECT_THROW(this->load("/matrix", std::valarray<T>(1)), alps::hdf5::archive_error);
  EXPECT_THROW(this->load("/matrix", ublas::vector<T>(1)), alps::hdf5::archive_error);
  EXPECT_THROW((this->load("/matrix", std::array<T, 3>())), alps::hdf5::archive_error);
  EXPECT_THROW((this->load("/matrix", boost::array<T, 3>())), alps::hdf5::archive_error);
}

// Two-dimensional containers load rank-2 data and reject rank-1 and rank-3
// data. Complex rank-1 data is stored as (3, 2), which has two entries.
TYPED_TEST(LoadRank, TwoDimensionalContainers) {
  using T = TypeParam;
  ublas::matrix<T> matrix = this->load("/matrix", ublas::matrix<T>(1, 1));
  EXPECT_EQ(matrix.size1(), 3u);
  EXPECT_EQ(matrix.size2(), 4u);
  EXPECT_EQ(matrix(2, 3), T(11));
  boost::multi_array<T, 2> array = this->load("/matrix", boost::multi_array<T, 2>(boost::extents[1][1]));
  EXPECT_EQ(array.shape()[0], 3u);
  EXPECT_EQ(array.shape()[1], 4u);
  EXPECT_EQ(array[2][3], T(11));

  EXPECT_THROW(this->load("/line", ublas::matrix<T>(1, 1)), alps::hdf5::archive_error);
  EXPECT_THROW(this->load("/cube", ublas::matrix<T>(1, 1)), alps::hdf5::archive_error);
  EXPECT_THROW(this->load("/line", boost::multi_array<T, 2>(boost::extents[1][1])), alps::hdf5::archive_error);
  EXPECT_THROW(this->load("/cube", boost::multi_array<T, 2>(boost::extents[1][1])), alps::hdf5::archive_error);
  EXPECT_THROW(this->load("/cube", alps::numeric::matrix<T>(1, 1)), alps::hdf5::archive_error);
}

// Empty arrays load as empty, whatever the target held before. An all-zero
// shape is stored as {0}; a shape such as (0, 3) is stored without the
// element extent, since there is no element to take it from.
TYPED_TEST(LoadRank, EmptyData) {
  using T = TypeParam;
  EXPECT_EQ(this->load("/empty", ublas::matrix<T>(2, 2)).size1(), 0u);
  EXPECT_EQ(this->load("/empty", boost::multi_array<T, 2>(boost::extents[2][2])).num_elements(), 0u);
  boost::multi_array<T, 2> rows = this->load("/empty_rows", boost::multi_array<T, 2>(boost::extents[2][2]));
  EXPECT_EQ(rows.shape()[0], 0u);
  EXPECT_EQ(rows.shape()[1], 3u);
  EXPECT_EQ(this->load("/empty_rows", ublas::matrix<T>(2, 2)).size2(), 3u);
}

// ublas containers did not compare the stored data's complexness with
// theirs, so real (n, 2) data loaded as n complex numbers.
TEST(LoadRankUblas, RejectsRealDataForComplexElements) {
  alps::testing::TemporaryDirectory temporary;
  std::string const name = (temporary.path() / "real.h5").string();
  {
    alps::hdf5::archive ar(name, "w");
    ar["/pairs"] << boost::multi_array<double, 2>(boost::extents[3][2]);
    ar["/cube"] << boost::multi_array<double, 3>(boost::extents[3][4][2]);
  }
  alps::hdf5::archive ar(name, "r");
  ublas::vector<std::complex<double>> vector(1);
  EXPECT_THROW(ar["/pairs"] >> vector, alps::hdf5::archive_error);
  ublas::matrix<std::complex<double>> matrix(1, 1);
  EXPECT_THROW(ar["/cube"] >> matrix, alps::hdf5::archive_error);
}
