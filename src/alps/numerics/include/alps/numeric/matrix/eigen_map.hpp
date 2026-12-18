/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#ifndef ALPS_NUMERIC_MATRIX_EIGEN_MAP_HPP
#define ALPS_NUMERIC_MATRIX_EIGEN_MAP_HPP

// eigen_map(x) is an Eigen view of the storage of an alps::numeric::matrix,
// vector, transpose_view or column_view. Nothing is copied: Eigen expressions
// read and write the elements of x. The view is invalidated when x is resized.
//
//   alps::numeric::matrix<double> m(n, n);
//   Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(eigen_map(m));
//   eigen_map(m) = solver.eigenvectors();

#include <Eigen/Core>
#include <algorithm>
#include <cstddef>

namespace alps {
namespace numeric {

template <typename T, typename MemoryBlock> class matrix;
template <typename T, typename MemoryBlock> class vector;
template <typename Matrix> class transpose_view;
template <typename Matrix> class column_view;

namespace detail {
    template <typename T>
    using eigen_matrix = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;
    template <typename T>
    using eigen_row_major_matrix = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    template <typename T>
    using eigen_vector = Eigen::Matrix<T, Eigen::Dynamic, 1>;

    inline Eigen::OuterStride<> eigen_outer_stride(std::ptrdiff_t stride)
    {
        return Eigen::OuterStride<>(std::max<std::ptrdiff_t>(stride, 1));
    }
} // namespace detail

template <typename T, typename MemoryBlock>
Eigen::Map<detail::eigen_matrix<T>, 0, Eigen::OuterStride<> > eigen_map(matrix<T, MemoryBlock>& m)
{
    const bool empty = m.num_rows() == 0 || m.num_cols() == 0;
    return Eigen::Map<detail::eigen_matrix<T>, 0, Eigen::OuterStride<> >(
        empty ? nullptr : &m(0, 0), m.num_rows(), m.num_cols(),
        detail::eigen_outer_stride(m.stride2()));
}

template <typename T, typename MemoryBlock>
Eigen::Map<const detail::eigen_matrix<T>, 0, Eigen::OuterStride<> >
eigen_map(matrix<T, MemoryBlock> const& m)
{
    const bool empty = m.num_rows() == 0 || m.num_cols() == 0;
    return Eigen::Map<const detail::eigen_matrix<T>, 0, Eigen::OuterStride<> >(
        empty ? nullptr : &m(0, 0), m.num_rows(), m.num_cols(),
        detail::eigen_outer_stride(m.stride2()));
}

/// The transposed matrix (without complex conjugation), as the view defines it.
template <typename T, typename MemoryBlock>
Eigen::Map<const detail::eigen_row_major_matrix<T>, 0, Eigen::OuterStride<> >
eigen_map(transpose_view<matrix<T, MemoryBlock> > const& m)
{
    const bool empty = m.num_rows() == 0 || m.num_cols() == 0;
    return Eigen::Map<const detail::eigen_row_major_matrix<T>, 0, Eigen::OuterStride<> >(
        empty ? nullptr : &m(0, 0), m.num_rows(), m.num_cols(),
        detail::eigen_outer_stride(m.stride1()));
}

template <typename T, typename MemoryBlock>
Eigen::Map<detail::eigen_vector<T> > eigen_map(vector<T, MemoryBlock>& v)
{
    return Eigen::Map<detail::eigen_vector<T> >(v.empty() ? nullptr : &v[0], v.size());
}

template <typename T, typename MemoryBlock>
Eigen::Map<const detail::eigen_vector<T> > eigen_map(vector<T, MemoryBlock> const& v)
{
    return Eigen::Map<const detail::eigen_vector<T> >(v.empty() ? nullptr : &v[0], v.size());
}

template <typename T, typename MemoryBlock>
Eigen::Map<detail::eigen_vector<T> > eigen_map(column_view<matrix<T, MemoryBlock> >& v)
{
    return Eigen::Map<detail::eigen_vector<T> >(v.size() == 0 ? nullptr : &*v.begin(), v.size());
}

template <typename T, typename MemoryBlock>
Eigen::Map<const detail::eigen_vector<T> > eigen_map(column_view<matrix<T, MemoryBlock> > const& v)
{
    return Eigen::Map<const detail::eigen_vector<T> >(v.size() == 0 ? nullptr : &*v.begin(),
                                                      v.size());
}

} // namespace numeric
} // namespace alps

#endif // ALPS_NUMERIC_MATRIX_EIGEN_MAP_HPP
