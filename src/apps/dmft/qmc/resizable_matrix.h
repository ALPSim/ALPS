/*****************************************************************************
 *
 * ALPS DMFT Project
 *
 * Copyright (C) 2026 ALPS Collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

#ifndef DMFT_QMC_RESIZABLE_MATRIX_H
#define DMFT_QMC_RESIZABLE_MATRIX_H

#include <Eigen/Core>
#include <algorithm>

/// A real matrix that grows and shrinks by a few rows and columns at a time
/// and keeps its elements when it does, as the inverse matrix of the
/// interaction expansion does with every vertex. Its storage is larger than
/// the matrix, so that growing rarely copies it.
class resizable_matrix
{
public:
  typedef Eigen::Map<Eigen::MatrixXd, 0, Eigen::OuterStride<> > map_type;
  typedef Eigen::Map<const Eigen::MatrixXd, 0, Eigen::OuterStride<> > const_map_type;

  resizable_matrix() : rows_(0), cols_(0) {}

  unsigned int rows() const { return rows_; }
  unsigned int cols() const { return cols_; }

  double& operator()(unsigned int i, unsigned int j) { return storage_(i, j); }
  double operator()(unsigned int i, unsigned int j) const { return storage_(i, j); }

  /// the matrix for use in Eigen expressions
  map_type map() { return map_type(storage_.data(), rows_, cols_, Eigen::OuterStride<>(storage_.rows())); }
  const_map_type map() const { return const_map_type(storage_.data(), rows_, cols_, Eigen::OuterStride<>(storage_.rows())); }

  /// the storage, column by column, and the distance between two columns in it
  const double* data() const { return storage_.data(); }
  unsigned int leading_dimension() const { return storage_.rows(); }

  /// Changes the size. Elements with indices inside the old and the new size
  /// keep their values; new elements have unspecified values.
  void resize(unsigned int rows, unsigned int cols)
  {
    if (rows > storage_.rows() || cols > storage_.cols()) {
      Eigen::MatrixXd grown((std::max<Eigen::Index>)(rows, 2 * storage_.rows()),
                            (std::max<Eigen::Index>)(cols, 2 * storage_.cols()));
      grown.topLeftCorner(rows_, cols_) = storage_.topLeftCorner(rows_, cols_);
      storage_.swap(grown);
    }
    rows_ = rows;
    cols_ = cols;
  }

private:
  Eigen::MatrixXd storage_;
  unsigned int rows_, cols_;
};

#endif // DMFT_QMC_RESIZABLE_MATRIX_H
