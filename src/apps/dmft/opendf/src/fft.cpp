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

#include "opendf/fft.hpp"

#include <fftw3.h>

#include <stdexcept>
#include <vector>

namespace opendf {

mesh_fft::mesh_fft(int dim, int n) : size_(1), forward_plan_(nullptr), backward_plan_(nullptr)
{
    if (dim < 1 || n < 1) throw std::invalid_argument("mesh_fft needs at least one point per dimension");
    std::vector<int> shape(dim, n);
    for (int i = 0; i < dim; ++i) size_ *= n;
    // Plans are made on scratch arrays and executed on other arrays (new-array execute).
    Eigen::ArrayXcd a(size_), b(size_);
    auto* pa = reinterpret_cast<fftw_complex*>(a.data());
    auto* pb = reinterpret_cast<fftw_complex*>(b.data());
    forward_plan_ = fftw_plan_dft(dim, shape.data(), pa, pb, FFTW_FORWARD, FFTW_ESTIMATE | FFTW_UNALIGNED);
    backward_plan_ = fftw_plan_dft(dim, shape.data(), pa, pb, FFTW_BACKWARD, FFTW_ESTIMATE | FFTW_UNALIGNED);
    if (!forward_plan_ || !backward_plan_) throw std::runtime_error("FFTW could not create a plan");
}

mesh_fft::~mesh_fft()
{
    if (forward_plan_) fftw_destroy_plan(static_cast<fftw_plan>(forward_plan_));
    if (backward_plan_) fftw_destroy_plan(static_cast<fftw_plan>(backward_plan_));
}

Eigen::ArrayXcd mesh_fft::run(Eigen::Ref<const Eigen::ArrayXcd> const& in, bool fwd) const
{
    if (in.size() != size_) throw std::invalid_argument("mesh_fft: wrong array size");
    Eigen::ArrayXcd src = in; // contiguous copy; FFTW does not promise to keep the input
    Eigen::ArrayXcd out(size_);
    fftw_execute_dft(static_cast<fftw_plan>(fwd ? forward_plan_ : backward_plan_),
                     reinterpret_cast<fftw_complex*>(src.data()), reinterpret_cast<fftw_complex*>(out.data()));
    return out;
}

Eigen::ArrayXcd mesh_fft::forward(Eigen::Ref<const Eigen::ArrayXcd> const& in) const { return run(in, true); }

Eigen::ArrayXcd mesh_fft::backward(Eigen::Ref<const Eigen::ArrayXcd> const& in) const
{
    return run(in, false) / static_cast<double>(size_);
}

} // namespace opendf
