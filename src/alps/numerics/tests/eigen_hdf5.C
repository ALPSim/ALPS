/*****************************************************************************
 *
 * Copyright (C) 2026 ALPS Collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

// Eigen matrices in HDF5 archives. The layout on disk is the one
// alps::numeric::matrix wrote, so files of earlier releases stay readable.

#include <alps/hdf5/eigen.hpp>
#include <alps/hdf5.hpp>
#include <alps/testing/temporary_directory.hpp>
#include <gtest/gtest.h>
#include <cmath>
#include <complex>
#include <filesystem>
#include <vector>

// A file written by ALPS 2: a group with size1, size2, reserved_size1 and
// values, here a 20 x 3 matrix in storage reserved for 30 rows.
TEST(EigenHdf5, ReadsHistoricalGroupLayout)
{
    const auto filename = std::filesystem::path(ALPS_TEST_DATA_DIR) / "eigen_hdf5_historical_layout.h5";
    ASSERT_TRUE(std::filesystem::exists(filename)) << filename;
    Eigen::MatrixXd matrix;
    alps::hdf5::archive archive(filename.string(), "r");
    archive["/matrix_old_hdf5_format"] >> matrix;
    ASSERT_EQ(matrix.rows(), 20);
    ASSERT_EQ(matrix.cols(), 3);
    // The reference values were recorded with six significant digits.
    const double expected[20][3] = {
        {-0.548267, -0.5067, 0.0886095},
        {-0.353845, 0.0520657, -0.66079},
        {0.0132811, 0.108343, -0.22786},
        {0.114659, -0.347019, 0.264671},
        {0.0795533, -0.0638698, -0.26175},
        {0.00714078, -0.0156018, -0.057123},
        {0.00274422, -0.0883628, -0.0458315},
        {-0.00984287, -0.028685, 0.0536734},
        {0.000211855, 0.0562105, 0.0482957},
        {-0.00180964, -0.00111478, -0.0424608},
        {-0.000332624, -0.00743965, 0.00493614},
        {0.662257, 0.0202139, -0.131487},
        {-0.193568, 0.608751, -0.0471581},
        {0.070073, -0.165623, -0.457068},
        {0.0038202, 0.132761, -0.0140661},
        {-0.00172488, -0.0172448, -0.147131},
        {0.000666784, 0.0220719, -0.0260034},
        {0.000111599, -0.0207896, -0.072886},
        {0.270933, -0.370897, -0.298945},
        {-0.000490229, -0.193364, -0.0836068},
    };
    for (int row = 0; row < 20; ++row)
        for (int column = 0; column < 3; ++column) {
            const double reference = expected[row][column];
            const double tolerance = 0.500001 * std::pow(10., std::floor(std::log10(std::abs(reference))) - 5);
            EXPECT_NEAR(matrix(row, column), reference, tolerance)
                << "row " << row << ", column " << column;
        }
}

TEST(EigenHdf5, StorageLayout)
{
    alps::testing::TemporaryDirectory temporary;
    const auto filename = (temporary.path() / "eigen.h5").string();
    Eigen::MatrixXd dense(2, 3);
    dense << 0.5,  1.5,  2.5,
             10.5, 11.5, 12.5;
    Eigen::VectorXcd vector(2);
    vector << std::complex<double>(1., 2.), std::complex<double>(-3., 4.);
    Eigen::MatrixXcd complex_matrix = dense.cast<std::complex<double> >() * std::complex<double>(0., 1.);
    std::vector<Eigen::MatrixXd> list{dense, 2. * dense};
    {
        alps::hdf5::archive archive(filename, "w");
        archive["/dense"] << dense;
        archive["/vector"] << vector;
        archive["/complex"] << complex_matrix;
        archive["/list"] << list;
        archive["/empty"] << Eigen::MatrixXd();
    }
    alps::hdf5::archive archive(filename, "r");
    // A matrix is stored column by column: the axes on disk are (columns, rows).
    EXPECT_EQ(archive.extent("/dense"), std::vector<std::size_t>({3, 2}));
    std::vector<double> raw(6);
    archive.read("/dense", raw.data(), {3, 2});
    EXPECT_EQ(raw, std::vector<double>({0.5, 10.5, 1.5, 11.5, 2.5, 12.5}));
    Eigen::MatrixXd restored;
    archive["/dense"] >> restored;
    EXPECT_EQ(restored, dense);

    EXPECT_TRUE(archive.is_complex("/vector"));
    EXPECT_EQ(archive.extent("/vector"), std::vector<std::size_t>({2, 2}));
    Eigen::VectorXcd restored_vector;
    archive["/vector"] >> restored_vector;
    EXPECT_EQ(restored_vector, vector);

    EXPECT_TRUE(archive.is_complex("/complex"));
    EXPECT_EQ(archive.extent("/complex"), std::vector<std::size_t>({3, 2, 2}));
    Eigen::MatrixXcd restored_complex;
    archive["/complex"] >> restored_complex;
    EXPECT_EQ(restored_complex, complex_matrix);
    // Real numbers are not read into a complex matrix, nor the reverse.
    EXPECT_THROW(archive["/dense"] >> restored_complex, alps::hdf5::archive_error);
    EXPECT_THROW(archive["/complex"] >> restored, alps::hdf5::archive_error);

    // Matrices of one size in a std::vector share one dataset.
    EXPECT_EQ(archive.extent("/list"), std::vector<std::size_t>({2, 3, 2}));
    std::vector<Eigen::MatrixXd> restored_list;
    archive["/list"] >> restored_list;
    ASSERT_EQ(restored_list.size(), 2u);
    EXPECT_EQ(restored_list[0], dense);
    EXPECT_EQ(restored_list[1], 2. * dense);

    Eigen::MatrixXd empty(2, 3);
    archive["/empty"] >> empty;
    EXPECT_EQ(empty.rows(), 0);
    EXPECT_EQ(empty.cols(), 0);

    // A fixed-size matrix takes only data of its own size.
    Eigen::Matrix<double, 2, 3> fixed;
    archive["/dense"] >> fixed;
    EXPECT_EQ(fixed, dense);
    Eigen::Matrix3d wrong_size;
    EXPECT_THROW(archive["/dense"] >> wrong_size, alps::hdf5::archive_error);
}
