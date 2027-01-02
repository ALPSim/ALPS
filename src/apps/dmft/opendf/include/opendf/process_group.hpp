/*****************************************************************************
 *
 * ALPS DMFT Project: OpenDF
 *
 * Copyright (C) 2026 by the ALPS collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

#pragma once

#include <alps/params.hpp>

#include <Eigen/Core>

#include <complex>
#include <utility>

namespace opendf {

/// The processes that share a calculation: this one alone, or all of an MPI run. Everything opendf
/// needs of MPI is here; without MPI, or with one process, the functions change nothing. All but
/// rank, size, root and block are collective: every process has to call them in the same order.
class process_group {
public:
    /// This process alone.
    process_group() = default;
    /// All processes of the run. MPI must be initialized, if ALPS was built with it.
    static process_group world();

    int rank() const { return rank_; }
    int size() const { return size_; }
    /// The one process that reads, prints and writes.
    bool root() const { return rank_ == 0; }

    /// The tasks first <= i < last of 0 ... n-1 that belong to this process: consecutive, and at most
    /// one more than any other process has. Empty if there are more processes than tasks.
    std::pair<int, int> block(int n) const;

    /// Each process has filled the columns block(a.cols()); afterwards all have all columns.
    void share_columns(Eigen::ArrayXXcd& a) const;
    int sum(int value) const;
    double min(double value) const;

    /// Gives the value of the root process to all. Arrays are resized.
    void broadcast(int& value) const;
    void broadcast(double& value) const;
    void broadcast(Eigen::ArrayXcd& a) const;
    void broadcast(Eigen::ArrayXXcd& a) const;
    void broadcast(Eigen::MatrixXcd& a) const;
    void broadcast(alps::params& p) const;

private:
    template <class T>
    void broadcast_array(T& a) const;

    int rank_ = 0, size_ = 1;
};

} // namespace opendf
