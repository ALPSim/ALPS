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

#include "opendf/process_group.hpp"

#include <alps/config.hpp>
#ifdef ALPS_HAVE_MPI
#include <alps/utilities/mpi.hpp>
#endif

#include <algorithm>
#include <vector>

namespace opendf {

std::pair<int, int> process_group::block(int n) const
{
    const int each = n / size_, larger = n % size_; // the first `larger` processes have one more
    const int first = rank_ * each + std::min(rank_, larger);
    return {first, first + each + (rank_ < larger ? 1 : 0)};
}

#ifdef ALPS_HAVE_MPI

process_group process_group::world()
{
    const alps::mpi::communicator comm;
    process_group out;
    out.rank_ = comm.rank();
    out.size_ = comm.size();
    return out;
}

void process_group::share_columns(Eigen::ArrayXXcd& a) const
{
    if (size_ == 1 || a.size() == 0) return;
    std::vector<int> counts(size_), first(size_);
    process_group other = *this;
    for (other.rank_ = 0; other.rank_ < size_; ++other.rank_) {
        const std::pair<int, int> b = other.block(static_cast<int>(a.cols()));
        first[other.rank_] = b.first;
        counts[other.rank_] = b.second - b.first;
    }
    MPI_Datatype column; // counted in columns, large arrays stay within the range of int
    MPI_Type_contiguous(2 * static_cast<int>(a.rows()), MPI_DOUBLE, &column);
    MPI_Type_commit(&column);
    MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, a.data(), counts.data(), first.data(), column, MPI_COMM_WORLD);
    MPI_Type_free(&column);
}

int process_group::sum(int value) const
{
    if (size_ > 1) MPI_Allreduce(MPI_IN_PLACE, &value, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    return value;
}

double process_group::min(double value) const
{
    if (size_ > 1) MPI_Allreduce(MPI_IN_PLACE, &value, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    return value;
}

void process_group::broadcast(int& value) const
{
    if (size_ > 1) MPI_Bcast(&value, 1, MPI_INT, 0, MPI_COMM_WORLD);
}

void process_group::broadcast(double& value) const
{
    if (size_ > 1) MPI_Bcast(&value, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
}

template <class T>
void process_group::broadcast_array(T& a) const
{
    if (size_ == 1) return;
    long long shape[2] = {a.rows(), a.cols()};
    MPI_Bcast(shape, 2, MPI_LONG_LONG, 0, MPI_COMM_WORLD);
    a.resize(shape[0], shape[1]);
    for (Eigen::Index j = 0; j < a.cols(); ++j)
        MPI_Bcast(a.data() + j * a.rows(), 2 * static_cast<int>(a.rows()), MPI_DOUBLE, 0, MPI_COMM_WORLD);
}

void process_group::broadcast(alps::params& p) const
{
    if (size_ > 1) p.broadcast(alps::mpi::communicator(), 0);
}

#else

process_group process_group::world() { return process_group(); }
void process_group::share_columns(Eigen::ArrayXXcd&) const {}
int process_group::sum(int value) const { return value; }
double process_group::min(double value) const { return value; }
void process_group::broadcast(int&) const {}
void process_group::broadcast(double&) const {}
template <class T>
void process_group::broadcast_array(T&) const {}
void process_group::broadcast(alps::params&) const {}

#endif

void process_group::broadcast(Eigen::ArrayXcd& a) const { broadcast_array(a); }
void process_group::broadcast(Eigen::ArrayXXcd& a) const { broadcast_array(a); }
void process_group::broadcast(Eigen::MatrixXcd& a) const { broadcast_array(a); }

} // namespace opendf
