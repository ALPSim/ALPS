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

#include "opendf/io.hpp"

#include <alps/hdf5/vector.hpp>

#include <cmath>
#include <filesystem>
#include <stdexcept>

namespace opendf {
namespace io {

namespace {

using cvector = std::vector<std::complex<double>>;

void write_complex(alps::hdf5::archive& ar, std::string const& path, const std::complex<double>* data,
                   std::vector<std::size_t> shape)
{
    shape.push_back(2);
    ar.write(path, reinterpret_cast<const double*>(data), shape, shape, std::vector<std::size_t>(shape.size(), 0));
    ar.set_complex(path);
}

cvector read_complex(alps::hdf5::archive& ar, std::string const& path, std::vector<std::size_t>& shape)
{
    if (!ar.is_data(path)) throw std::runtime_error("No dataset " + path + " in " + ar.get_filename());
    if (!ar.is_complex(path)) throw std::runtime_error("Dataset " + path + " is not complex");
    std::vector<std::size_t> extent = ar.extent(path);
    if (extent.size() < 2 || extent.back() != 2) throw std::runtime_error("Dataset " + path + ": unexpected shape");
    std::size_t total = 1;
    for (std::size_t i = 0; i + 1 < extent.size(); ++i) total *= extent[i];
    cvector out(total);
    ar.read(path, reinterpret_cast<double*>(out.data()), extent, std::vector<std::size_t>(extent.size(), 0));
    shape.assign(extent.begin(), extent.end() - 1);
    return out;
}

void write_grid(alps::hdf5::archive& ar, std::string const& path, matsubara_grid const& g)
{
    const cvector v = g.values();
    write_complex(ar, path + "/values", v.data(), {v.size()});
}

void write_grid(alps::hdf5::archive& ar, std::string const& path, kmesh const& mesh, bool real_space)
{
    if (real_space) {
        std::vector<int> v(mesh.n);
        for (int i = 0; i < mesh.n; ++i) v[i] = i;
        ar[path + "/values"] << v;
    } else {
        std::vector<double> v(mesh.n);
        for (int i = 0; i < mesh.n; ++i) v[i] = mesh.value(i);
        ar[path + "/values"] << v;
    }
}

matsubara_grid read_matsubara_grid(alps::hdf5::archive& ar, std::string const& path, bool fermionic, double beta_hint)
{
    std::vector<std::size_t> shape;
    const cvector v = read_complex(ar, path + "/values", shape);
    try {
        return matsubara_grid::from_values(v, fermionic, beta_hint);
    } catch (std::invalid_argument const& e) {
        throw std::runtime_error(path + ": " + e.what());
    }
}

gw_type read_gw(alps::hdf5::archive& ar, std::string const& path, matsubara_grid& fgrid)
{
    fgrid = read_matsubara_grid(ar, path + "/grids/0", true, 0.0);
    std::vector<std::size_t> shape;
    const cvector d = read_complex(ar, path + "/data", shape);
    if (shape.size() != 1 || static_cast<int>(shape[0]) != fgrid.size)
        throw std::runtime_error(path + ": data and grid do not match");
    return Eigen::Map<const gw_type>(d.data(), d.size());
}

std::vector<matrix_type> read_vertex(alps::hdf5::archive& ar, std::string const& path, matsubara_grid& bgrid,
                                     matsubara_grid const& fgrid)
{
    bgrid = read_matsubara_grid(ar, path + "/grids/0", false, fgrid.beta);
    for (int i : {1, 2}) {
        const matsubara_grid f = read_matsubara_grid(ar, path + "/grids/" + std::to_string(i), true, fgrid.beta);
        if (f != fgrid)
            throw std::runtime_error(path + ": the vertex and the Green's function are on different fermionic grids");
    }
    std::vector<std::size_t> shape;
    const cvector d = read_complex(ar, path + "/data", shape);
    const std::size_t nw = fgrid.size;
    if (shape.size() != 3 || static_cast<int>(shape[0]) != bgrid.size || shape[1] != nw || shape[2] != nw)
        throw std::runtime_error(path + ": data and grids do not match");
    using row_major = Eigen::Matrix<std::complex<double>, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    std::vector<matrix_type> out(bgrid.size);
    for (int ib = 0; ib < bgrid.size; ++ib) out[ib] = Eigen::Map<const row_major>(d.data() + ib * nw * nw, nw, nw);
    return out;
}

double relative_difference(gw_type const& a, gw_type const& b)
{
    return (a - b).abs().maxCoeff() / std::max(1e-300, a.abs().maxCoeff());
}

} // namespace

alps::hdf5::archive open_input(std::string const& file)
{
    if (!std::filesystem::exists(file)) throw std::runtime_error("No file " + file);
    try {
        return alps::hdf5::archive(file, "r");
    } catch (std::exception const&) { // its message is a stack trace
        throw std::runtime_error("Cannot read " + file + ": not an HDF5 file, no permission, or still being written");
    }
}

df_input read_input(std::string const& file, std::string const& section)
{
    alps::hdf5::archive ar = open_input(file);
    const std::string top = "/" + section;
    if (!ar.is_group(top)) {
        std::string groups;
        for (std::string const& name : ar.list_children("/"))
            if (ar.is_group("/" + name + "/gw0")) groups += " inp_section=" + name;
        throw std::runtime_error("No group " + top + " in " + file +
                                 (groups.empty() ? ", and no other opendf input. Of a ctaux run, give the sim.h5" : ". The file has input for" + groups));
    }
    df_input in;
    matsubara_grid f1, f2, f3;
    in.gw = read_gw(ar, top + "/gw0", in.fgrid);
    const gw_type gw1 = read_gw(ar, top + "/gw1", f1);
    in.delta = read_gw(ar, top + "/delta0", f2);
    const gw_type delta1 = read_gw(ar, top + "/delta1", f3);
    if (f1 != in.fgrid || f2 != in.fgrid || f3 != in.fgrid)
        throw std::runtime_error(file + ": the Green's functions and hybridization functions are on different grids");
    // Only the paramagnetic case is implemented.
    if (relative_difference(in.gw, gw1) > 1e-8 || relative_difference(in.delta, delta1) > 1e-8)
        throw std::runtime_error(file + ": gw0/gw1 or delta0/delta1 differ. Spin-polarized input is not supported.");

    matsubara_grid b1;
    const std::vector<matrix_type> f00 = read_vertex(ar, top + "/F00", in.bgrid, in.fgrid);
    const std::vector<matrix_type> f01 = read_vertex(ar, top + "/F01", b1, in.fgrid);
    if (b1 != in.bgrid) throw std::runtime_error(file + ": F00 and F01 are on different bosonic grids");
    in.density_vertex.resize(in.bgrid.size);
    in.magnetic_vertex.resize(in.bgrid.size);
    for (int ib = 0; ib < in.bgrid.size; ++ib) {
        in.density_vertex[ib] = f00[ib] + f01[ib];
        in.magnetic_vertex[ib] = f00[ib] - f01[ib];
    }
    in.check();
    return in;
}

void write_input(alps::hdf5::archive& ar, std::string const& section, df_input const& in)
{
    in.check();
    const std::string top = "/" + section;
    for (const char* name : {"gw0", "gw1"}) write(ar, top + "/" + name, in.fgrid, in.gw);
    for (const char* name : {"delta0", "delta1"}) write(ar, top + "/" + name, in.fgrid, in.delta);
    using row_major = Eigen::Matrix<std::complex<double>, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    const std::size_t nw = in.fgrid.size, nb = in.bgrid.size;
    for (int s = 0; s < 2; ++s) {
        cvector d(nb * nw * nw);
        for (std::size_t ib = 0; ib < nb; ++ib) {
            // F00 = (density + magnetic) / 2, F01 = (density - magnetic) / 2
            Eigen::Map<row_major>(d.data() + ib * nw * nw, nw, nw) =
                0.5 * (in.density_vertex[ib] + (s == 0 ? 1.0 : -1.0) * in.magnetic_vertex[ib]);
        }
        const std::string path = top + (s == 0 ? "/F00" : "/F01");
        write_grid(ar, path + "/grids/0", in.bgrid);
        write_grid(ar, path + "/grids/1", in.fgrid);
        write_grid(ar, path + "/grids/2", in.fgrid);
        write_complex(ar, path + "/data", d.data(), {nb, nw, nw});
    }
}

void write(alps::hdf5::archive& ar, std::string const& path, matsubara_grid const& fgrid, gw_type const& g)
{
    if (g.size() != fgrid.size) throw std::invalid_argument(path + ": data and grid do not match");
    write_grid(ar, path + "/grids/0", fgrid);
    write_complex(ar, path + "/data", g.data(), {static_cast<std::size_t>(g.size())});
}

void write(alps::hdf5::archive& ar, std::string const& path, matsubara_grid const& fgrid, kmesh const& mesh,
           gk_type const& g)
{
    if (g.cols() != fgrid.size || g.rows() != mesh.size()) throw std::invalid_argument(path + ": data and grids do not match");
    write_grid(ar, path + "/grids/0", fgrid);
    std::vector<std::size_t> shape{static_cast<std::size_t>(fgrid.size)};
    for (int d = 0; d < mesh.dim; ++d) {
        write_grid(ar, path + "/grids/" + std::to_string(d + 1), mesh, false);
        shape.push_back(mesh.n);
    }
    // column-major (k, w) storage is row-major (w, k)
    write_complex(ar, path + "/data", g.data(), shape);
}

void write(alps::hdf5::archive& ar, std::string const& path, kmesh const& mesh, Eigen::ArrayXcd const& f,
           bool real_space)
{
    if (f.size() != mesh.size()) throw std::invalid_argument(path + ": data and grid do not match");
    std::vector<std::size_t> shape;
    for (int d = 0; d < mesh.dim; ++d) {
        write_grid(ar, path + "/grids/" + std::to_string(d), mesh, real_space);
        shape.push_back(mesh.n);
    }
    write_complex(ar, path + "/data", f.data(), shape);
}

void write(alps::hdf5::archive& ar, std::string const& path, matsubara_grid const& bgrid,
           matsubara_grid const& fgrid, kmesh const& mesh, std::vector<gk_type> const& f)
{
    if (static_cast<int>(f.size()) != bgrid.size) throw std::invalid_argument(path + ": data and grids do not match");
    const std::size_t block = static_cast<std::size_t>(fgrid.size) * mesh.size();
    cvector d(bgrid.size * block, 0.0);
    for (int ib = 0; ib < bgrid.size; ++ib) {
        if (f[ib].size() == 0) continue;
        if (f[ib].cols() != fgrid.size || f[ib].rows() != mesh.size())
            throw std::invalid_argument(path + ": data and grids do not match");
        std::copy(f[ib].data(), f[ib].data() + block, d.begin() + ib * block);
    }
    write_grid(ar, path + "/grids/0", bgrid);
    write_grid(ar, path + "/grids/1", fgrid);
    std::vector<std::size_t> shape{static_cast<std::size_t>(bgrid.size), static_cast<std::size_t>(fgrid.size)};
    for (int dd = 0; dd < mesh.dim; ++dd) {
        write_grid(ar, path + "/grids/" + std::to_string(dd + 2), mesh, false);
        shape.push_back(mesh.n);
    }
    write_complex(ar, path + "/data", d.data(), shape);
}

gk_type read_gk(alps::hdf5::archive& ar, std::string const& path, matsubara_grid const& fgrid, kmesh const& mesh)
{
    const matsubara_grid f = read_matsubara_grid(ar, path + "/grids/0", true, fgrid.beta);
    if (f != fgrid) throw std::runtime_error(path + ": stored on a different fermionic grid");
    std::vector<std::size_t> shape;
    const cvector d = read_complex(ar, path + "/data", shape);
    bool ok = static_cast<int>(shape.size()) == mesh.dim + 1 && static_cast<int>(shape[0]) == fgrid.size;
    for (std::size_t i = 1; ok && i < shape.size(); ++i) ok = static_cast<int>(shape[i]) == mesh.n;
    if (!ok) throw std::runtime_error(path + ": stored on a different k-mesh");
    return Eigen::Map<const gk_type>(d.data(), mesh.size(), fgrid.size);
}

} // namespace io
} // namespace opendf
