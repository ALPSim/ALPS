// Copyright (C) 2026 ALPS collaboration. SPDX-License-Identifier: MIT
// Loading a tensor from HDF5: into an empty tensor, as alps::gf loads the tail
// of a Green's function, and from a dataset of the wrong rank.

#include <gtest/gtest.h>

#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/complex.hpp>
#include <alps/hdf5/tensor.hpp>
#include <alps/numeric/tensors.hpp>
#include <alps/testing/unique_file.hpp>

#include <complex>

namespace {
typedef std::complex<double> cplx;

// set_extent asked the first element of the tensor for its extent, and an empty
// tensor has none: data() is null. UBSan reported it; the values were right.
TEST(TensorHdf5, LoadIntoEmptyComplexTensor) {
  alps::testing::unique_file ufile("tensor.h5.", alps::testing::unique_file::REMOVE_NOW);
  alps::numerics::tensor<cplx, 2> saved(3, 4);
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t j = 0; j < 4; ++j) saved(i, j) = cplx(i + 0.5, j - 1.);
  {
    alps::hdf5::archive ar(ufile.name(), "w");
    ar["t"] << saved;
  }
  alps::numerics::tensor<cplx, 2> loaded;
  {
    alps::hdf5::archive ar(ufile.name(), "r");
    ar["t"] >> loaded;
  }
  ASSERT_EQ(loaded.shape(), saved.shape());
  EXPECT_TRUE(loaded == saved);
}

// A dataset of rank 3 loaded into a tensor of rank 2 copied three sizes into
// an array of two. The tensor is not empty, so the test does not depend on the
// case above.
TEST(TensorHdf5, LoadOfAnotherRankIsRefused) {
  alps::testing::unique_file ufile("tensor.h5.", alps::testing::unique_file::REMOVE_NOW);
  {
    alps::hdf5::archive ar(ufile.name(), "w");
    ar["t"] << alps::numerics::tensor<double, 3>(2, 3, 4);
  }
  alps::hdf5::archive ar(ufile.name(), "r");
  alps::numerics::tensor<double, 2> loaded(1, 1);
  EXPECT_THROW(ar["t"] >> loaded, alps::hdf5::wrong_dimensions);
}
}  // namespace
