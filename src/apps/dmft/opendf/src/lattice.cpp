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

#include "opendf/lattice.hpp"

#include "opendf/grids.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace opendf {

lattice::lattice(kind k, int dim, double t, double tp) : kind_(k), dim_(dim), t_(t), tp_(tp)
{
    if (kind_ == kind::hypercubic) {
        if (dim_ < 1 || dim_ > 4) throw std::invalid_argument("Hypercubic lattices are available in 1 to 4 dimensions");
        if (tp_ != 0)
            throw std::invalid_argument("tp is not 0, but the hypercubic lattices (cubic1d, cubic2d = square, cubic3d, "
                                        "cubic4d) have no such hopping. Use tp with square_nnn or triangular");
    } else if (dim_ != 2) {
        throw std::invalid_argument("The triangular and square_nnn lattices are two-dimensional");
    }
}

std::vector<std::string> lattice::names()
{
    return {"cubic1d", "cubic2d", "square", "cubic3d", "cubic4d", "triangular", "square_nnn"};
}

lattice lattice::from_name(std::string const& name, double t, double tp)
{
    if (name == "cubic1d") return lattice(kind::hypercubic, 1, t, tp);
    if (name == "cubic2d" || name == "square") return lattice(kind::hypercubic, 2, t, tp);
    if (name == "cubic3d") return lattice(kind::hypercubic, 3, t, tp);
    if (name == "cubic4d") return lattice(kind::hypercubic, 4, t, tp);
    if (name == "triangular") return lattice(kind::triangular, 2, t, tp);
    if (name == "square_nnn") return lattice(kind::square_nnn, 2, t, tp);
    std::string known;
    for (auto const& n : names()) known += (known.empty() ? "" : ", ") + n;
    throw std::invalid_argument("Unknown lattice '" + name + "'. Known lattices: " + known);
}

double lattice::dispersion(const double* k) const
{
    switch (kind_) {
    case kind::hypercubic: {
        double e = 0;
        for (int i = 0; i < dim_; ++i) e += -2.0 * t_ * std::cos(k[i]);
        return e;
    }
    case kind::triangular:
        return -2.0 * t_ * (std::cos(k[0]) + std::cos(k[1])) - 2.0 * tp_ * std::cos(k[0] - k[1]);
    case kind::square_nnn:
        return -2.0 * t_ * (std::cos(k[0]) + std::cos(k[1])) - 4.0 * tp_ * std::cos(k[0]) * std::cos(k[1]);
    }
    return 0.0;
}

double lattice::dispersion(std::vector<double> const& k) const
{
    if (static_cast<int>(k.size()) != dim_) throw std::invalid_argument("Wrong number of momentum components");
    return dispersion(k.data());
}

double lattice::dispersion_square_average() const
{
    switch (kind_) {
    case kind::hypercubic: return 2.0 * t_ * t_ * dim_;
    case kind::triangular: return 4.0 * t_ * t_ + 2.0 * tp_ * tp_;
    case kind::square_nnn: return 4.0 * t_ * t_ + 4.0 * tp_ * tp_;
    }
    return 0.0;
}

std::vector<int> lattice::symmetric_point(std::vector<int> idx, int n) const
{
    if (static_cast<int>(idx.size()) != dim_) throw std::invalid_argument("Wrong number of momentum components");
    // k > pi  <=>  2 idx > n
    auto above_pi = [n](int i) { return 2 * i > n; };
    switch (kind_) {
    case kind::hypercubic:
    case kind::square_nnn:
        // k_i -> -k_i for each i, and permutations of the axes
        for (auto& i : idx)
            if (above_pi(i)) i = n - i;
        break;
    case kind::triangular:
        // (kx, ky) -> (-kx, -ky), and kx <-> ky
        if (above_pi(idx[0]) && above_pi(idx[1])) {
            idx[0] = n - idx[0];
            idx[1] = n - idx[1];
        }
        break;
    }
    std::sort(idx.begin(), idx.end());
    return idx;
}

kmesh::kmesh(int dim_, int n_) : dim(dim_), n(n_)
{
    if (dim < 1 || n < 1) throw std::invalid_argument("A k-mesh needs at least one point per dimension");
    total_ = 1;
    for (int i = 0; i < dim; ++i) total_ *= n;
}

double kmesh::value(int i) const { return 2.0 * pi / n * i; }

std::vector<int> kmesh::indices(int flat_index) const
{
    std::vector<int> idx(dim);
    for (int d = dim - 1; d >= 0; --d) {
        idx[d] = flat_index % n;
        flat_index /= n;
    }
    return idx;
}

int kmesh::flat(std::vector<int> const& idx) const
{
    int f = 0;
    for (int d = 0; d < dim; ++d) f = f * n + idx[d];
    return f;
}

int kmesh::nearest(double k) const
{
    const double x = k / (2.0 * pi) * n;
    long i = std::lround(x) % n;
    if (i < 0) i += n;
    return static_cast<int>(i);
}

std::vector<std::vector<int>> symmetry_classes(lattice const& lat, kmesh const& mesh)
{
    std::map<int, std::vector<int>> classes;
    for (int q = 0; q < mesh.size(); ++q) {
        const int rep = mesh.flat(lat.symmetric_point(mesh.indices(q), mesh.n));
        auto& members = classes[rep];
        if (members.empty()) members.push_back(rep); // the representative comes first
        if (q != rep) members.push_back(q);
    }
    std::vector<std::vector<int>> out;
    out.reserve(classes.size());
    for (auto& c : classes) out.push_back(std::move(c.second));
    return out;
}

} // namespace opendf
