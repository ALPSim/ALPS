/*****************************************************************************
 *
 * ALPS DMFT Project: OpenDF
 *
 * Copyright (C) 2015-2017 by Andrey E. Antipov
 * Copyright (C) 2026 by the ALPS collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

#pragma once

#include <Eigen/Core>

#include <complex>

namespace opendf {

/// Discrete Fourier transforms of functions on an n^dim mesh (row-major storage).
/// forward:  out(r) = sum_k in(k) exp(-i k r);  backward: out(k) = 1/n^dim sum_r in(r) exp(+i k r).
class mesh_fft {
public:
    mesh_fft(int dim, int n);
    ~mesh_fft();
    mesh_fft(mesh_fft const&) = delete;
    mesh_fft& operator=(mesh_fft const&) = delete;

    int size() const { return size_; }
    Eigen::ArrayXcd forward(Eigen::Ref<const Eigen::ArrayXcd> const& in) const;
    Eigen::ArrayXcd backward(Eigen::Ref<const Eigen::ArrayXcd> const& in) const;

private:
    Eigen::ArrayXcd run(Eigen::Ref<const Eigen::ArrayXcd> const& in, bool fwd) const;
    int size_;
    void* forward_plan_;
    void* backward_plan_;
};

} // namespace opendf
