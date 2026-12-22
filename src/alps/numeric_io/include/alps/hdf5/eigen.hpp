/*****************************************************************************
 *
 * Copyright (C) 2026 ALPS Collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

#ifndef ALPS_HDF5_EIGEN_HPP
#define ALPS_HDF5_EIGEN_HPP

// Eigen matrices and vectors of numbers in HDF5 archives.
//
// A matrix is a two-dimensional dataset of extent (columns, rows), which holds
// the matrix column by column: dataset[j][i] is the element (i,j). Programs
// that read datasets row by row, like h5py, see the transposed matrix. This
// is the layout alps::numeric::matrix wrote, so its files load into Eigen
// matrices, including the older layout with the datasets size1, size2,
// reserved_size1 and values. A type that is a vector at compile time, such
// as Eigen::VectorXd, is a one-dimensional dataset, as a std::vector is.
// An empty matrix is stored without its shape and loads as a 0 x 0 matrix.
// Matrices must be stored column by column, which is Eigen's default.

#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/complex.hpp>
#include <alps/hdf5/vector.hpp>

#include <Eigen/Core>

#include <algorithm>
#include <iterator>
#include <string>
#include <vector>

namespace alps {
namespace hdf5 {

    template <typename T, int R, int C, int O, int MR, int MC>
    struct scalar_type<Eigen::Matrix<T,R,C,O,MR,MC> > {
        typedef typename scalar_type<T>::type type;
    };

    template <typename T, int R, int C, int O, int MR, int MC>
    struct has_complex_elements<Eigen::Matrix<T,R,C,O,MR,MC> >
        : public has_complex_elements<T>
    {};

    namespace detail {

        template <typename M>
        struct eigen_layout {
            static_assert(is_continuous<typename M::Scalar>::value,
                          "only Eigen matrices of numbers can be stored in an HDF5 archive");
            static_assert(M::IsVectorAtCompileTime || !M::IsRowMajor,
                          "only Eigen matrices stored column by column can be stored in an HDF5 archive");
            static const bool is_vector = M::IsVectorAtCompileTime;
        };

        // Sets the size, refusing one that a fixed-size type cannot take.
        template <typename M>
        void eigen_resize(M & m, std::size_t rows, std::size_t cols) {
            if (   (M::RowsAtCompileTime != Eigen::Dynamic && std::size_t(M::RowsAtCompileTime) != rows)
                || (M::ColsAtCompileTime != Eigen::Dynamic && std::size_t(M::ColsAtCompileTime) != cols))
                throw archive_error("the stored matrix does not have the size of the fixed-size matrix" + ALPS_STACKTRACE);
            m.resize(rows, cols);
        }

        template <typename T, int R, int C, int O, int MR, int MC>
        struct get_extent<Eigen::Matrix<T,R,C,O,MR,MC> > {
            static std::vector<std::size_t> apply(Eigen::Matrix<T,R,C,O,MR,MC> const & m) {
                typedef eigen_layout<Eigen::Matrix<T,R,C,O,MR,MC> > layout;
                using alps::hdf5::get_extent;
                std::vector<std::size_t> extent;
                if (layout::is_vector)
                    extent.push_back(m.size());
                else {
                    extent.push_back(m.cols());
                    extent.push_back(m.rows());
                }
                // a complex number adds an axis of two
                std::vector<std::size_t> const element(get_extent(T()));
                extent.insert(extent.end(), element.begin(), element.end());
                return extent;
            }
        };

        template <typename T, int R, int C, int O, int MR, int MC>
        struct set_extent<Eigen::Matrix<T,R,C,O,MR,MC> > {
            static void apply(Eigen::Matrix<T,R,C,O,MR,MC> & m, std::vector<std::size_t> const & size) {
                typedef eigen_layout<Eigen::Matrix<T,R,C,O,MR,MC> > layout;
                // throws unless the stored data has the dimensions of this type
                check_contiguous_rank<T>(size, layout::is_vector ? 1 : 2);
                if (layout::is_vector) {
                    if (C == 1)
                        eigen_resize(m, size[0], 1);
                    else
                        eigen_resize(m, 1, size[0]);
                } else if (size.size() == 1)
                    // an empty matrix is stored as a single extent of zero
                    eigen_resize(m, 0, 0);
                else
                    eigen_resize(m, size[1], size[0]);
            }
        };

        template <typename T, int R, int C, int O, int MR, int MC>
        struct is_vectorizable<Eigen::Matrix<T,R,C,O,MR,MC> > {
            static bool apply(Eigen::Matrix<T,R,C,O,MR,MC> const &) { return true; }
        };

        template <typename T, int R, int C, int O, int MR, int MC>
        struct get_pointer<Eigen::Matrix<T,R,C,O,MR,MC> > {
            static typename alps::hdf5::scalar_type<T>::type * apply(Eigen::Matrix<T,R,C,O,MR,MC> & m) {
                using alps::hdf5::get_pointer;
                return get_pointer(*m.data());
            }
        };

        template <typename T, int R, int C, int O, int MR, int MC>
        struct get_pointer<Eigen::Matrix<T,R,C,O,MR,MC> const> {
            static typename alps::hdf5::scalar_type<T>::type const * apply(Eigen::Matrix<T,R,C,O,MR,MC> const & m) {
                using alps::hdf5::get_pointer;
                return get_pointer(*m.data());
            }
        };

    } // end namespace detail

    template <typename T, int R, int C, int O, int MR, int MC> void save(
          archive & ar
        , std::string const & path
        , Eigen::Matrix<T,R,C,O,MR,MC> const & m
        , std::vector<std::size_t> size   = std::vector<std::size_t>()
        , std::vector<std::size_t> chunk  = std::vector<std::size_t>()
        , std::vector<std::size_t> offset = std::vector<std::size_t>()
    ) {
        if (ar.is_group(path))
            ar.delete_group(path);
        if (m.size() == 0)
            ar.write(path, static_cast<typename scalar_type<T>::type const *>(NULL), std::vector<std::size_t>());
        else {
            std::vector<std::size_t> extent(get_extent(m));
            std::copy(extent.begin(), extent.end(), std::back_inserter(size));
            std::copy(extent.begin(), extent.end(), std::back_inserter(chunk));
            std::fill_n(std::back_inserter(offset), extent.size(), 0);
            ar.write(path, get_pointer(m), size, chunk, offset);
        }
    }

    template <typename T, int R, int C, int O, int MR, int MC> void load(
          archive & ar
        , std::string const & path
        , Eigen::Matrix<T,R,C,O,MR,MC> & m
        , std::vector<std::size_t> chunk  = std::vector<std::size_t>()
        , std::vector<std::size_t> offset = std::vector<std::size_t>()
    ) {
        typedef detail::eigen_layout<Eigen::Matrix<T,R,C,O,MR,MC> > layout;
        // read into a matrix of its own, so that a failed load leaves m as it was
        Eigen::Matrix<T,R,C,O,MR,MC> result;
        if (!layout::is_vector && ar.is_data(path + "/size1") && ar.is_scalar(path + "/size1")) {
            // the older layout of alps::numeric::matrix: the columns one after
            // the other in "values", each with reserved_size1 elements
            std::size_t size1(0), size2(0), reserved_size1(0);
            ar[path + "/size1"] >> size1;
            ar[path + "/size2"] >> size2;
            ar[path + "/reserved_size1"] >> reserved_size1;
            std::vector<T> data;
            ar[path + "/values"] >> data;
            if (reserved_size1 < size1 || data.size() < reserved_size1 * size2)
                throw archive_error("inconsistent matrix sizes" + ALPS_STACKTRACE);
            detail::eigen_resize(result, size1, size2);
            for (std::size_t j = 0; j < size2; ++j)
                for (std::size_t i = 0; i < size1; ++i)
                    result(i, j) = data[j * reserved_size1 + i];
            m.swap(result);
            return;
        }
        if (ar.is_group(path))
            throw invalid_path("invalid path" + ALPS_STACKTRACE);
        if (ar.is_complex(path) != has_complex_elements<T>::value)
            throw archive_error("no complex value in archive" + ALPS_STACKTRACE);
        std::vector<std::size_t> size(ar.extent(path));
        if (size.size() < chunk.size())
            throw archive_error("invalid dimensions" + ALPS_STACKTRACE);
        set_extent(result, std::vector<std::size_t>(size.begin() + chunk.size(), size.end()));
        std::copy(size.begin() + chunk.size(), size.end(), std::back_inserter(chunk));
        std::fill_n(std::back_inserter(offset), size.size() - offset.size(), 0);
        if (result.size())
            ar.read(path, get_pointer(result), chunk, offset);
        m.swap(result);
    }

} // end namespace hdf5
} // end namespace alps

#endif // ALPS_HDF5_EIGEN_HPP
