// SPDX-License-Identifier: MIT
#include <alps/hdf5/eigen.hpp>
#include <complex>
#include <cstdio>
#include <stdexcept>
#include <vector>

int main() {
    Eigen::MatrixXcd source(2, 3);
    for (int row = 0; row != 2; ++row)
        for (int col = 0; col != 3; ++col)
            source(row, col) = std::complex<double>(10 * row + col, row + col + 0.5);
    Eigen::VectorXcd vector(2);
    vector << std::complex<double>(1., -2.), std::complex<double>(3., 4.);
    char const* filename = "numeric_io_contract.h5";
    {
        alps::hdf5::archive archive(filename, "w");
        archive["matrix"] << source;
        archive["vector"] << vector;
    }
    {
        alps::hdf5::archive archive(filename, "r");
        Eigen::MatrixXcd result;
        Eigen::VectorXcd restored;
        archive["matrix"] >> result;
        archive["vector"] >> restored;
        // A matrix is stored column by column; complex numbers add a last axis of two.
        if (archive.extent("matrix") != std::vector<std::size_t>{3, 2, 2}
            || archive.extent("vector") != std::vector<std::size_t>{2, 2}
            || !archive.is_complex("matrix") || !archive.is_complex("vector"))
            throw std::runtime_error("Numeric archive shape/type changed");
        if (result != source)
            throw std::runtime_error("Numeric archive matrix value changed");
        if (restored != vector)
            throw std::runtime_error("Numeric archive vector value changed");
    }
    std::remove(filename);
}
