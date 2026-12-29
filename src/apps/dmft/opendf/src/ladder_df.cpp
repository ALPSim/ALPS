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

#include "opendf/ladder_df.hpp"

#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace opendf {

namespace {
const std::complex<double> I(0.0, 1.0);

/// Mean absolute value: the measure of change used for convergence.
double mean_abs(gk_type const& a) { return a.abs().sum() / double(a.size()); }
} // namespace

void df_input::check() const
{
    if (!fgrid.fermionic || fgrid.size < 1) throw std::invalid_argument("df_input: fgrid must be a fermionic grid");
    // The frequency sums run over the grid: it must hold w and -w together.
    if (fgrid.n_min != -(fgrid.n_max() + 1))
        throw std::invalid_argument("df_input: the fermionic grid must be symmetric, n = -N ... N-1, but is n = "
                                    + std::to_string(fgrid.n_min) + " ... " + std::to_string(fgrid.n_max()));
    if (bgrid.fermionic || bgrid.size < 1) throw std::invalid_argument("df_input: bgrid must be a bosonic grid");
    if (std::abs(fgrid.beta - bgrid.beta) > 1e-8 * fgrid.beta)
        throw std::invalid_argument("df_input: the fermionic and bosonic grids have different temperatures");
    if (gw.size() != fgrid.size || delta.size() != fgrid.size)
        throw std::invalid_argument("df_input: g and Delta must be given on the fermionic grid");
    if (static_cast<int>(density_vertex.size()) != bgrid.size || static_cast<int>(magnetic_vertex.size()) != bgrid.size)
        throw std::invalid_argument("df_input: one vertex matrix per bosonic frequency is needed");
    for (int i = 0; i < bgrid.size; ++i) {
        for (auto const* v : {&density_vertex[i], &magnetic_vertex[i]})
            if (v->rows() != fgrid.size || v->cols() != fgrid.size)
                throw std::invalid_argument("df_input: the vertices and g must be on the same fermionic grid");
    }
    if (!gw.allFinite() || !delta.allFinite()) throw std::invalid_argument("df_input: g or Delta is not finite");
    for (int i = 0; i < bgrid.size; ++i)
        if (!density_vertex[i].allFinite() || !magnetic_vertex[i].allFinite())
            throw std::invalid_argument("df_input: the vertex is not finite");
}

ladder_df::ladder_df(df_input in, lattice lat, int kpts)
    : in_(std::move(in)), lattice_(std::move(lat)), mesh_(lattice_.dim(), kpts), fft_(lattice_.dim(), kpts)
{
    in_.check();
    classes_ = symmetry_classes(lattice_, mesh_);
    disp_.resize(nk());
    std::vector<double> k(mesh_.dim);
    for (int q = 0; q < nk(); ++q) {
        const std::vector<int> idx = mesh_.indices(q);
        for (int d = 0; d < mesh_.dim; ++d) k[d] = mesh_.value(idx[d]);
        disp_[q] = lattice_.dispersion(k.data());
    }
    glat_ = glat_dmft();
    gd0_.resize(nk(), nw());
    double mismatch = 0;
    for (int w = 0; w < nw(); ++w) {
        gd0_.col(w) = glat_.col(w) - in_.gw[w];
        mismatch = std::max(mismatch, std::abs(glat_.col(w).sum() / double(nk()) - in_.gw[w]));
    }
    status_.dmft_mismatch = mismatch;
    gd_ = gd0_;
    sigma_d_ = gk_type::Zero(nk(), nw());
}

void ladder_df::set_gd(gk_type gd)
{
    if (gd.rows() != nk() || gd.cols() != nw())
        throw std::invalid_argument("set_gd: the dual Green's function does not fit the k-mesh and frequency grid");
    gd_ = std::move(gd);
    eigenvalue_cache_.clear();
    full_diag_vertex_.clear();
}

gk_type ladder_df::glat_dmft() const
{
    gk_type out(nk(), nw());
    for (int w = 0; w < nw(); ++w) out.col(w) = 1.0 / (1.0 / in_.gw[w] + in_.delta[w] - disp_.cast<std::complex<double>>());
    return out;
}

gw_type ladder_df::glat_loc() const
{
    gw_type out(nw());
    for (int w = 0; w < nw(); ++w) out[w] = glat_.col(w).sum() / double(nk());
    return out;
}

gw_type ladder_df::sigma_dmft(double mu) const
{
    gw_type out(nw());
    for (int w = 0; w < nw(); ++w) out[w] = in_.fgrid.value(w) + mu - in_.delta[w] - 1.0 / in_.gw[w];
    return out;
}

gk_type ladder_df::sigma_lat(double mu) const
{
    const gw_type s_dmft = sigma_dmft(mu);
    gk_type out(nk(), nw());
    const bool non_zero = !(mean_abs(sigma_d_) <= 1e-12); // also true for NaN, which must not be hidden
    for (int w = 0; w < nw(); ++w) {
        out.col(w).setConstant(s_dmft[w]);
        if (non_zero) out.col(w) += sigma_d_.col(w) / (sigma_d_.col(w) * in_.gw[w] + 1.0);
    }
    return out;
}

gk_type ladder_df::shift(gk_type const& g, int m) const
{
    gk_type out = gk_type::Zero(nk(), nw());
    for (int w = 0; w < nw(); ++w)
        if (w + m >= 0 && w + m < nw()) out.col(w) = g.col(w + m);
    return out;
}

gk_type ladder_df::bubbles(gk_type const& g, int m) const
{
    gk_type out(nk(), nw());
    const double norm = -in_.fgrid.beta * nk();
    for (int w = 0; w < nw(); ++w) {
        const Eigen::ArrayXcd g1 = fft_.forward(g.col(w));
        if (m == 0) {
            out.col(w) = fft_.backward(g1 * g1) / norm;
        } else if (w + m >= 0 && w + m < nw()) {
            const Eigen::ArrayXcd g2 = fft_.forward(g.col(w + m));
            out.col(w) = fft_.backward(g1 * g2) / norm;
        } else {
            out.col(w).setZero();
        }
    }
    return out;
}

matrix_type const& ladder_df::vertex(channel c, int m) const
{
    const int ib = in_.bgrid.index(m);
    return c == channel::density ? in_.density_vertex[ib] : in_.magnetic_vertex[ib];
}

int ladder_df::nbosonic_used(df_parameters const& p) const
{
    if (p.nbosonic < 1) throw std::invalid_argument("nbosonic must be at least 1");
    const int nb = std::min(p.nbosonic, in_.bgrid.n_max() + 1);
    if (nb < 1 || !in_.bgrid.contains(-(nb - 1)) || !in_.bgrid.contains(nb - 1))
        throw std::invalid_argument("The vertex is needed at the bosonic frequencies W_m, |m| < " + std::to_string(nb)
                                    + ", but is given for m = " + std::to_string(in_.bgrid.n_min) + " ... "
                                    + std::to_string(in_.bgrid.n_max()));
    return nb;
}

gk_type ladder_df::dual_self_energy(df_parameters const& p, std::vector<gk_type>* store_vertex, int& unsummed,
                                    double& min_det) const
{
    const int nb = nbosonic_used(p);
    const double T = 1.0 / in_.fgrid.beta;
    const double knorm = nk();
    gk_type sigma = gk_type::Zero(nk(), nw());
    gk_type full_vertex(nk(), nw());
    unsummed = 0;
    min_det = 1.0;
    if (store_vertex) store_vertex->assign(in_.bgrid.size, gk_type());

    for (int m = -nb + 1; m < nb; ++m) {
        if (p.verbose) std::cout << "W (bosonic) = " << in_.bgrid.value(in_.bgrid.index(m)) << std::endl;
        const gk_type dual_bubbles = bubbles(gd_, m);
        const gk_type gd_shift = shift(gd_, m);
        const matrix_type& density_v = vertex(channel::density, m);
        const matrix_type& magnetic_v = vertex(channel::magnetic, m);

        // Loop over the irreducible part of the Brillouin zone.
        for (auto const& members : classes_) {
            const int q = members.front();
            const Eigen::VectorXcd chi = dual_bubbles.row(q).transpose().matrix();
            Eigen::ArrayXcd diag[2];
            int ic = 0;
            for (matrix_type const* v : {&magnetic_v, &density_v}) {
                bethe_salpeter bs(chi, *v);
                matrix_type full;
                if (p.eval_bs_sc) {
                    full = bs.solve_iterations(p.n_bs_iter, p.bs_mix);
                    if (!bs.converged()) ++unsummed;
                } else {
                    std::complex<double> det;
                    full = bs.solve_inversion(&det);
                    min_det = std::min(min_det, det.real());
                    // A non-positive determinant means an eigenvalue of V chi beyond 1: the
                    // ladder series diverges. The inverse is kept (it is the only finite
                    // candidate, and later iterations may return below the instability),
                    // but the point is counted.
                    if (!(det.real() >= std::numeric_limits<double>::epsilon())) ++unsummed;
                }
                // The second-order diagram is contained in both channels: subtract half of it.
                diag[ic++] = (full.diagonal() - 0.5 * bs.second_order().diagonal()).array();
            }
            const Eigen::ArrayXcd value = 0.5 * (3.0 * diag[0] + diag[1]);
            for (int q1 : members) full_vertex.row(q1) = value.transpose();
        }
        if (store_vertex) (*store_vertex)[in_.bgrid.index(m)] = full_vertex;

        for (int w = 0; w < nw(); ++w) {
            const Eigen::ArrayXcd v4r = fft_.forward(full_vertex.col(w)) / knorm;
            const Eigen::ArrayXcd gdr = fft_.backward(gd_shift.col(w));
            // In the chosen notation (the interaction is -1/4 gamma f^+ f f^+ f) the sign is +.
            sigma.col(w) += T * fft_.forward(v4r * gdr);
        }
    }
    return sigma;
}

gw_type ladder_df::run(df_parameters const& p)
{
    eigenvalue_max_iter_ = p.eigenvalue_max_iter;
    const int nb = nbosonic_used(p);
    if (p.verbose) {
        std::cout << "Starting ladder dual fermion calculations" << std::endl;
        std::cout << "Bosonic frequencies used: |m| < " << nb << "; " << classes_.size() << " of " << nk()
                  << " k-points are inequivalent" << std::endl;
    }
    if (status_.dmft_mismatch > 1e-3)
        std::cerr << "Warning: the local part of the DMFT lattice Green's function differs from the impurity "
                     "Green's function by up to "
                  << status_.dmft_mismatch << ". Is the input a converged DMFT solution for this lattice?"
                  << std::endl;

    eigenvalue_cache_.clear();
    full_diag_vertex_.clear();
    status_.evaluated = false;
    const gk_type gd_initial = gd_;
    double mix = p.df_sc_mix;
    double diff = 1.0, diff_min = diff, min_det = 1.0;
    int diff_min_count = 0, unsummed = 0, iter = 0;

    if (!p.diff_stream.empty()) std::ofstream(p.diff_stream, std::ios::out).close();

    for (; iter < p.df_sc_iter && diff > p.df_sc_cutoff; ++iter) {
        if (p.verbose) std::cout << "\nDF iteration " << iter << std::endl;
        sigma_d_ = dual_self_energy(p, nullptr, unsummed, min_det);

        // Dyson equation, in a form that is safe where the bare dual Green's function vanishes
        const gk_type gd_dyson = gd0_ / (1.0 - gd0_ * sigma_d_);
        // The residual of the self-consistency equation. (The original code measured the change
        // of the mixed Green's function, which shrinks with the mixing.)
        diff = mean_abs(gd_dyson - gd_);
        gk_type gd_new = mix * gd_dyson + gd_ * (1.0 - mix);
        if (diff < diff_min - p.df_sc_cutoff / 10.) {
            diff_min = diff;
            diff_min_count = 0;
        } else {
            diff_min_count++;
        }
        if (p.verbose) std::cout << "Dual gd diff = " << diff << std::endl;
        if (diff_min_count > 12 && std::abs(mix - 0.05) > 1e-3 && p.update_df_mixing) {
            mix = std::max(mix / 1.5, 0.05);
            std::cerr << "\n\tThe iterations cycle. Reducing the DF mixing to " << mix << " and restarting.\n"
                      << std::endl;
            gd_new = gd_initial;
            diff_min = diff;
            diff_min_count = 0;
        }
        if (!p.diff_stream.empty()) {
            std::ofstream s(p.diff_stream, std::ios::app);
            s << diff << "  " << mix << " " << min_det << std::endl;
        }
        gd_ = gd_new;
    }
    if (p.verbose) std::cout << "Finished DF iterations" << std::endl;

    status_.iterations = iter;
    status_.diff = diff;
    status_.mixing = mix;
    status_.converged = diff <= p.df_sc_cutoff;
    status_.bs_unsummed = unsummed;

    // The dual self-energy that belongs to the final dual Green's function. Where the bare
    // dual Green's function (nearly) vanishes, Dyson's equation does not determine it to any
    // accuracy, and the value of the last evaluation is kept.
    {
        const gk_type last = sigma_d_;
        const double tiny = 1e-10 * mean_abs(gd0_);
        sigma_d_ = 1.0 / gd0_ - 1.0 / gd_;
        for (Eigen::Index i = 0; i < sigma_d_.size(); ++i)
            if (!(std::abs(gd0_.data()[i]) > tiny) || gd_.data()[i] == 0.0)
                sigma_d_.data()[i] = iter > 0 ? last.data()[i] : 0.0;
    }
    update_lattice_gf();

    // Updated hybridization function
    gw_type delta_out(nw());
    for (int w = 0; w < nw(); ++w) {
        const std::complex<double> gdloc = gd_.col(w).sum() / double(nk());
        const std::complex<double> glatloc = glat_.col(w).sum() / double(nk());
        delta_out[w] = in_.delta[w] + 1.0 / in_.gw[w] * gdloc / glatloc;
    }

    // Is the result the ladder sum? Check the leading eigenvalues for the final dual G.
    {
        double max_ev = -std::numeric_limits<double>::infinity();
        int divergent = 0, unchecked = 0;
        for (int m = -nb + 1; m < nb; ++m) {
            const gk_type dual_bubbles = bubbles(gd_, m);
            for (channel c : {channel::magnetic, channel::density}) {
                const Eigen::ArrayXcd ev = leading_eigenvalues(c, m);
                for (auto const& members : classes_) {
                    const int q = members.front();
                    if (!std::isnan(ev[q].real())) max_ev = std::max(max_ev, ev[q].real());
                    if (diverges(ev[q], dual_bubbles.row(q).transpose().matrix(), vertex(c, m)))
                        ++divergent;
                    else if (std::isnan(ev[q].real()))
                        ++unchecked;
                }
            }
        }
        status_.max_eigenvalue = std::isfinite(max_ev) ? max_ev : std::numeric_limits<double>::quiet_NaN();
        status_.divergent_points = divergent;
        status_.unchecked_points = unchecked;
    }
    status_.nbosonic = nb;
    status_.finite = gd_.allFinite() && sigma_d_.allFinite() && glat_.allFinite() && delta_out.allFinite();
    status_.evaluated = true;
    return delta_out;
}

void ladder_df::update_lattice_gf()
{
    // G = [ (g + g sigma_d g)^-1 + delta - e(k) ]^-1, written such that it stays regular
    // where delta = e(k).
    for (int w = 0; w < nw(); ++w) {
        const Eigen::ArrayXcd x = in_.gw[w] + in_.gw[w] * sigma_d_.col(w) * in_.gw[w];
        glat_.col(w) = x / (1.0 + x * (in_.delta[w] - disp_.cast<std::complex<double>>()));
    }
}

bool ladder_df::diverges(std::complex<double> eigenvalue, Eigen::VectorXcd const& bubble, matrix_type const& v)
{
    if (!std::isnan(eigenvalue.real())) return !(eigenvalue.real() < 1.0);
    std::complex<double> det;
    bethe_salpeter(bubble, v).solve_inversion(&det);
    return !(det.real() >= std::numeric_limits<double>::epsilon()); // also for NaN
}

Eigen::ArrayXcd ladder_df::leading_eigenvalues(channel c, int m) const
{
    const auto key = std::make_pair(c == channel::density ? 0 : 1, m);
    auto it = eigenvalue_cache_.find(key);
    if (it != eigenvalue_cache_.end()) return it->second;
    const gk_type dual_bubbles = bubbles(gd_, m);
    const matrix_type& v = vertex(c, m);
    Eigen::ArrayXcd out(nk());
    for (auto const& members : classes_) {
        const Eigen::VectorXcd chi = dual_bubbles.row(members.front()).transpose().matrix();
        const std::complex<double> ev = bethe_salpeter(chi, v).leading_eigenvalue(eigenvalue_max_iter_);
        for (int q1 : members) out[q1] = ev;
    }
    eigenvalue_cache_[key] = out;
    return out;
}

Eigen::ArrayXcd ladder_df::susceptibility(channel c, int m, bool add_lattice_bubble) const
{
    const double norm = c == channel::magnetic ? 0.5 : 1.0;
    const matrix_type& v = vertex(c, m);

    gk_type gdl(nk(), nw()); // G_dual * L, with L = -G_dmft / G_dual0
    {
        const gk_type g_dmft = glat_dmft();
        gdl = gd_ * (-g_dmft / gd0_);
    }
    const gk_type dual_bubbles = bubbles(gd_, m);
    const gk_type gdl_bubbles = bubbles(gdl, m);
    gk_type lattice_bubbles;
    if (add_lattice_bubble) lattice_bubbles = bubbles(glat_, m);
    const Eigen::ArrayXcd eigenvalues = leading_eigenvalues(c, m);

    Eigen::ArrayXcd out(nk());
    for (auto const& members : classes_) {
        const int q = members.front();
        const Eigen::VectorXcd chi = dual_bubbles.row(q).transpose().matrix();
        const Eigen::VectorXcd gdl_bubble = gdl_bubbles.row(q).transpose().matrix();
        // No number where the ladder diverges.
        std::complex<double> susc = std::numeric_limits<double>::quiet_NaN();
        if (!diverges(eigenvalues[q], chi, v)) {
            const matrix_type full = bethe_salpeter(chi, v).solve_inversion();
            susc = (gdl_bubble.transpose() * full * gdl_bubble)(0, 0) * norm;
            if (add_lattice_bubble) susc += lattice_bubbles.row(q).sum() * norm;
        }
        for (int q1 : members) out[q1] = susc;
    }
    return out;
}

void ladder_df::compute_full_diag_vertex(df_parameters const& p)
{
    int unsummed;
    double min_det;
    dual_self_energy(p, &full_diag_vertex_, unsummed, min_det);
}

std::vector<gk_type> const& ladder_df::full_diag_vertex() const
{
    if (full_diag_vertex_.empty())
        throw std::logic_error("No full vertex stored: call compute_full_diag_vertex first");
    return full_diag_vertex_;
}

std::pair<std::vector<std::vector<gk_type>>, std::vector<std::vector<gk_type>>>
ladder_df::fluctuation_diagnostics(std::vector<int> const& kpoints, bool self_check) const
{
    std::vector<gk_type> const& fv = full_diag_vertex();
    const gk_type zero = gk_type::Zero(nk(), nw());
    std::vector<std::vector<gk_type>> out_sigma_d(kpoints.size(), std::vector<gk_type>(in_.bgrid.size, zero));
    std::vector<std::vector<gk_type>> out_sigma_lat(out_sigma_d);
    if (kpoints.empty()) return {out_sigma_d, out_sigma_lat};
    for (int k : kpoints)
        if (k < 0 || k >= nk()) throw std::invalid_argument("fluctuation_diagnostics: k-point is not on the mesh");

    const double knorm = nk();
    const double T = 1.0 / in_.fgrid.beta;
    gk_type sigma_check = zero, sigma_fft = zero;

    for (int ib = 0; ib < in_.bgrid.size; ++ib) {
        if (fv[ib].size() == 0) continue; // frequency not used in the ladder
        const int m = in_.bgrid.n(ib);
        const gk_type gd_w = shift(gd_, m);
        for (int q = 0; q < nk(); ++q) {
            const std::vector<int> qi = mesh_.indices(q);
            // T/N * V(W, q; w, w) * G(w + W, k + q), as a function of k
            for (int w = 0; w < nw(); ++w) {
                const std::complex<double> vert_val = fv[ib](q, w);
                for (size_t ik = 0; ik < kpoints.size(); ++ik) {
                    std::vector<int> kq = mesh_.indices(kpoints[ik]);
                    for (int d = 0; d < mesh_.dim; ++d) kq[d] = (kq[d] + qi[d]) % mesh_.n;
                    const std::complex<double> contrib = T * vert_val * gd_w(mesh_.flat(kq), w) / knorm;
                    out_sigma_d[ik][ib](q, w) = contrib;
                    // The lattice self-energy is not linear in the dual one,
                    //   Sigma_lat - Sigma_dmft = Sigma_d / (1 + g Sigma_d),
                    // so the contribution of one q is assigned as Sigma_q / (1 + g Sigma_d).
                    out_sigma_lat[ik][ib](q, w) = contrib / (sigma_d_(kpoints[ik], w) * in_.gw[w] + 1.0);
                }
                if (self_check) {
                    for (int k = 0; k < nk(); ++k) {
                        std::vector<int> kq = mesh_.indices(k);
                        for (int d = 0; d < mesh_.dim; ++d) kq[d] = (kq[d] + qi[d]) % mesh_.n;
                        sigma_check(k, w) += T * vert_val * gd_w(mesh_.flat(kq), w) / knorm;
                    }
                }
            }
        }
        if (self_check) {
            for (int w = 0; w < nw(); ++w) {
                const Eigen::ArrayXcd v4r = fft_.forward(fv[ib].col(w)) / knorm;
                const Eigen::ArrayXcd gdr = fft_.backward(gd_w.col(w));
                sigma_fft.col(w) += T * fft_.forward(v4r * gdr);
            }
        }
    }
    if (self_check) {
        const double check_diff = mean_abs(sigma_check - sigma_fft);
        if (!(check_diff < 1e-8 * (1.0 + mean_abs(sigma_fft))))
            throw std::logic_error("Fluctuation diagnostics: the summed contributions do not match the self-energy "
                                   "(difference " + std::to_string(check_diff) + ")");
    }
    return {out_sigma_d, out_sigma_lat};
}

} // namespace opendf
