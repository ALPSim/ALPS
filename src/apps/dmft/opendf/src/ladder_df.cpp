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

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace opendf {

namespace {
const std::complex<double> I(0.0, 1.0);

/// Mean absolute value: the measure of change used for convergence.
double mean_abs(gk_type const& a) { return a.abs().sum() / double(a.size()); }

/// Of a susceptibility: with S_z = (n_up - n_dn) / 2 for spin, and half that of n_up + n_dn for charge.
double channel_norm(channel c) { return c == channel::magnetic ? 0.5 : 1.0; }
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

void df_input::broadcast(process_group const& procs)
{
    for (matsubara_grid* grid : {&fgrid, &bgrid}) {
        int fermionic = grid->fermionic;
        procs.broadcast(fermionic);
        grid->fermionic = fermionic != 0;
        procs.broadcast(grid->beta);
        procs.broadcast(grid->n_min);
        procs.broadcast(grid->size);
    }
    procs.broadcast(gw);
    procs.broadcast(delta);
    for (auto* vertex : {&density_vertex, &magnetic_vertex}) {
        vertex->resize(bgrid.size);
        for (matrix_type& v : *vertex) procs.broadcast(v);
    }
}

ladder_df::ladder_df(df_input in, lattice lat, int kpts, process_group procs)
    : procs_(procs), in_(std::move(in)), lattice_(std::move(lat)), mesh_(lattice_.dim(), kpts),
      fft_(lattice_.dim(), kpts)
{
    in_.check();
    classes_ = symmetry_classes(lattice_, mesh_);
    disp_.resize(nk());
    std::vector<double> k(mesh_.dim);
    for (int q = 0; q < nk(); ++q) {
        const std::vector<int> idx = mesh_.indices(q);
        for (int d = 0; d < mesh_.dim; ++d) k[d] = mesh_.value(idx[d]);
        disp_[q] = lattice_.dispersion(k);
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

void ladder_df::set_gd(gk_type gd, int cut_off_points)
{
    if (gd.rows() != nk() || gd.cols() != nw())
        throw std::invalid_argument("set_gd: the dual Green's function does not fit the k-mesh and frequency grid");
    gd_ = std::move(gd);
    gd_cut_off_ = cut_off_points;
    update_sigma_d();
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

gk_type ladder_df::real_space(gk_type const& g) const
{
    gk_type out(g.rows(), g.cols());
    for (Eigen::Index w = 0; w < g.cols(); ++w) out.col(w) = fft_.forward(g.col(w));
    return out;
}

gk_type ladder_df::bubbles(gk_type const& g, int m) const { return real_space_bubbles(real_space(g), m); }

gk_type ladder_df::real_space_bubbles(gk_type const& gr, int m) const
{
    gk_type out = gk_type::Zero(nk(), nw());
    const double norm = -in_.fgrid.beta * nk();
    for (int w = std::max(0, -m); w < std::min(nw(), nw() - m); ++w)
        out.col(w) = fft_.backward(gr.col(w) * gr.col(w + m)) / norm;
    return out;
}

matrix_type const& ladder_df::vertex(channel c, int m) const
{
    const int ib = in_.bgrid.index(m);
    return c == channel::density ? in_.density_vertex[ib] : in_.magnetic_vertex[ib];
}

void ladder_df::check_nbosonic(matsubara_grid const& bgrid, int nbosonic)
{
    if (nbosonic < 1) throw std::invalid_argument("nbosonic must be at least 1");
    const int m = nbosonic - 1;
    if (!bgrid.contains(-m) || !bgrid.contains(m))
        throw std::invalid_argument("nbosonic = " + std::to_string(nbosonic) + " needs the vertex at the bosonic "
                                    "frequencies m = " + std::to_string(-m) + " ... " + std::to_string(m)
                                    + ", but it is given for m = " + std::to_string(bgrid.n_min) + " ... "
                                    + std::to_string(bgrid.n_max()));
}

gk_type ladder_df::dual_self_energy(df_parameters const& p, std::vector<gk_type>* store_vertex, int& unsummed,
                                    double& min_det) const
{
    const int nb = p.nbosonic, nm = 2 * nb - 1, nclasses = static_cast<int>(classes_.size());
    const double T = 1.0 / in_.fgrid.beta;
    const double knorm = nk();
    unsummed = 0;
    min_det = 1.0;

    // The ladder vertex F(W, q; w, w) at the columns (W, symmetry class of q). They are independent
    // and take the same time, so each process computes a part of them.
    gk_type ladder(nw(), nm * nclasses);
    {
        const gk_type gd_r = real_space(gd_);
        gk_type dual_bubbles;
        const std::pair<int, int> mine = procs_.block(nm * nclasses);
        for (int i = mine.first; i < mine.second; ++i) {
            const int m = i / nclasses - nb + 1;
            if (i == mine.first || i % nclasses == 0) dual_bubbles = real_space_bubbles(gd_r, m);
            const Eigen::VectorXcd chi = dual_bubbles.row(classes_[i % nclasses].front()).transpose().matrix();
            Eigen::ArrayXcd diag[2];
            int ic = 0;
            for (channel c : {channel::magnetic, channel::density}) {
                bethe_salpeter bs(chi, vertex(c, m));
                matrix_type full;
                if (p.eval_bs_sc) {
                    full = bs.solve_iterations(p.n_bs_iter, p.bs_mix);
                    if (!bs.converged()) ++unsummed;
                } else {
                    std::complex<double> det;
                    full = bs.solve_inversion(&det);
                    min_det = std::min(min_det, det.real());
                    // A non-positive determinant means an eigenvalue of V chi beyond 1: the
                    // ladder series diverges. (It is positive for an even number of them: then the
                    // inverse is used, and only check_ladder sees the divergence of the result.)
                    // The series cut off after n_bs_iter steps is used instead: it is large, and
                    // leads the iterations back below the instability, while with the inverse they
                    // can converge to a solution beyond it. The point is counted, see bs_unsummed.
                    if (!(det.real() >= std::numeric_limits<double>::epsilon())) {
                        ++unsummed;
                        full = bs.solve_iterations(p.n_bs_iter, p.bs_mix);
                    }
                }
                // The second-order diagram is contained in both channels: subtract half of it.
                diag[ic++] = (full.diagonal() - 0.5 * bs.second_order().diagonal()).array();
            }
            ladder.col(i) = 0.5 * (3.0 * diag[0] + diag[1]);
        }
    }
    procs_.share_columns(ladder);
    unsummed = procs_.sum(unsummed);
    min_det = procs_.min(min_det);

    // Its value at w and all q
    const auto full_vertex = [&](int m, int w) {
        Eigen::ArrayXcd out(nk());
        for (int ic = 0; ic < nclasses; ++ic)
            for (int q : classes_[ic]) out[q] = ladder(w, (m + nb - 1) * nclasses + ic);
        return out;
    };
    // The sum over W at each w, in the same order for any number of processes: these divide w.
    gk_type sigma = gk_type::Zero(nk(), nw());
    const std::pair<int, int> mine = procs_.block(nw());
    for (int w = mine.first; w < mine.second; ++w)
        for (int m = -nb + 1; m < nb; ++m) {
            const bool on_grid = w + m >= 0 && w + m < nw(); // otherwise G is taken as 0
            const Eigen::ArrayXcd gd_shift = on_grid ? gd_.col(w + m).eval() : Eigen::ArrayXcd::Zero(nk()).eval();
            const Eigen::ArrayXcd v4r = fft_.forward(full_vertex(m, w)) / knorm;
            const Eigen::ArrayXcd gdr = fft_.backward(gd_shift);
            // In the chosen notation (the interaction is -1/4 gamma f^+ f f^+ f) the sign is +.
            sigma.col(w) += T * fft_.forward(v4r * gdr);
        }
    procs_.share_columns(sigma);

    if (store_vertex) {
        store_vertex->assign(in_.bgrid.size, gk_type());
        for (int m = -nb + 1; m < nb && procs_.root(); ++m) {
            gk_type& v = (*store_vertex)[in_.bgrid.index(m)];
            v.resize(nk(), nw());
            for (int w = 0; w < nw(); ++w) v.col(w) = full_vertex(m, w);
        }
    }
    return sigma;
}

gw_type ladder_df::run(df_parameters const& p)
{
    eigenvalue_max_iter_ = p.eigenvalue_max_iter;
    const int nb = p.nbosonic;
    check_nbosonic(in_.bgrid, nb);
    const bool verbose = p.verbose && procs_.root();
    if (verbose) {
        std::cout << "Bosonic frequencies used: |m| < " << nb << "; " << classes_.size() << " of " << nk()
                  << " k-points are inequivalent" << std::endl;
    }
    if (status_.dmft_mismatch > 1e-3 && procs_.root())
        std::cerr << "Warning: the local part of the DMFT lattice Green's function differs from the impurity "
                     "Green's function by up to "
                  << status_.dmft_mismatch << ". Is the input a converged DMFT solution for this lattice, and is kpts = " << mesh_.n
                  << " the k-mesh of the DMFT calculation (dca.L in dca)? If not, the susceptibilities can even be "
                     "negative."
                  << std::endl;

    eigenvalue_cache_.clear();
    full_diag_vertex_.clear();
    status_.evaluated = false;
    const gk_type gd_initial = gd_;
    double mix = p.df_sc_mix;
    const double mix_floor = 0.05; // the automatic reduction stops here
    double diff = 1.0, diff_min = std::numeric_limits<double>::infinity(), min_det = 1.0;
    int diff_min_count = 0, unsummed = 0, iter = 0;
    // Points not summed in the latest iteration that had any, since the start or the last restart:
    // gd_ still contains a part of their cut-off series until the iterations converge.
    const int cut_off_initial = gd_cut_off_;
    int cut_off = cut_off_initial;
    bool warned = false;

    const bool history = !p.diff_file.empty() && procs_.root();
    if (history) std::ofstream(p.diff_file, std::ios::out).close();

    for (; iter < p.df_sc_iter && diff > p.df_sc_cutoff; ++iter) {
        sigma_d_ = dual_self_energy(p, nullptr, unsummed, min_det);
        if (unsummed > 0 && !warned && procs_.root()) {
            warned = true;
            std::cerr << "Warning: in DF iteration " << iter << " the ladder series diverges or was not summed at " << unsummed
                      << " (W, q, channel) point(s). The iterations continue with a series cut off after " << p.n_bs_iter
                      << " steps there, but the result is not valid unless they return below the instability."
                      << std::endl;
        }

        if (unsummed > 0) cut_off = unsummed;

        // Dyson equation, in a form that is safe where the bare dual Green's function vanishes
        const gk_type gd_dyson = gd0_ / (1.0 - gd0_ * sigma_d_);
        // The residual of the self-consistency equation. (The original code measured the change
        // of the mixed Green's function, which shrinks with the mixing.)
        diff = mean_abs(gd_dyson - gd_);
        procs_.broadcast(diff); // on processors of different types it can differ by rounding; all must stop together
        gk_type gd_new = mix * gd_dyson + gd_ * (1.0 - mix);
        if (diff < diff_min - p.df_sc_cutoff / 10.) {
            diff_min = diff;
            diff_min_count = 0;
        } else {
            diff_min_count++;
        }
        if (verbose) std::cout << "DF iteration " << iter << ": Dual gd diff = " << diff << std::endl;
        // Not in the iteration that converges, nor in the last one: the restart would replace the
        // result by the initial G.
        if (diff_min_count > 12 && diff > p.df_sc_cutoff && iter + 1 < p.df_sc_iter && mix > mix_floor && p.update_df_mixing) {
            mix = std::max(mix / 1.5, mix_floor);
            if (procs_.root())
                std::cerr << "The iterations cycle. Reducing the DF mixing to " << mix << " and restarting." << std::endl;
            gd_new = gd_initial;
            cut_off = cut_off_initial;
            // The residuals start again, from a larger value than those of the abandoned iterations.
            // Compared with these, the mixing would be reduced again although nothing cycles.
            diff_min = std::numeric_limits<double>::infinity();
            diff_min_count = 0;
        }
        if (history) {
            std::ofstream s(p.diff_file, std::ios::app);
            s << diff << "  " << mix << " " << min_det << std::endl;
        }
        gd_ = gd_new;
    }

    status_.iterations = iter;
    status_.diff = diff;
    status_.mixing = mix;
    status_.converged = diff <= p.df_sc_cutoff;
    // At convergence G solves the equation of the last iteration, however it was reached.
    status_.bs_unsummed = status_.converged ? unsummed : cut_off;
    gd_cut_off_ = status_.bs_unsummed;
    status_.acausal_points = 0;

    update_sigma_d();
    update_lattice_gf();
    for (int w = 0; w < nw(); ++w)
        if (in_.fgrid.value(w).imag() > 0) status_.acausal_points += (glat_.col(w).imag() > 0).count();

    // Updated hybridization function
    gw_type delta_out(nw());
    for (int w = 0; w < nw(); ++w) {
        const std::complex<double> gdloc = gd_.col(w).sum() / double(nk());
        const std::complex<double> glatloc = glat_.col(w).sum() / double(nk());
        delta_out[w] = in_.delta[w] + 1.0 / in_.gw[w] * gdloc / glatloc;
    }

    // Is the result the ladder sum? Check the leading eigenvalues for the final dual G.
    const ladder_check check = check_ladder(-nb + 1, nb - 1);
    status_.max_eigenvalue = check.max_eigenvalue;
    status_.divergent_points = check.divergent_points;
    status_.unchecked_points = check.unchecked_points;
    status_.nbosonic = nb;
    status_.finite = gd_.allFinite() && sigma_d_.allFinite() && glat_.allFinite() && delta_out.allFinite();
    status_.evaluated = true;
    return delta_out;
}

void ladder_df::update_sigma_d()
{
    const gk_type last = sigma_d_;
    const double tiny = 1e-10 * mean_abs(gd0_);
    sigma_d_ = 1.0 / gd0_ - 1.0 / gd_;
    for (Eigen::Index i = 0; i < sigma_d_.size(); ++i)
        if (!(std::abs(gd0_.data()[i]) > tiny) || gd_.data()[i] == 0.0) sigma_d_.data()[i] = last.data()[i];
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

ladder_check ladder_df::check_ladder(int m_min, int m_max) const
{
    std::vector<ladder_point> points;
    for (int m = m_min; m <= m_max; ++m)
        for (channel c : {channel::magnetic, channel::density}) points.emplace_back(m, c);
    compute_eigenvalues(points);

    ladder_check out;
    double max_ev = -std::numeric_limits<double>::infinity();
    for (ladder_point const& p : points) {
        const Eigen::ArrayXcd& ev = eigenvalue_cache_.at(p);
        for (auto const& members : classes_) {
            const double e = ev[members.front()].real();
            max_ev = std::max(max_ev, e);
            if (std::isnan(e))
                ++out.unchecked_points;
            else if (!(e < 1.0))
                ++out.divergent_points;
        }
    }
    if (out.unchecked_points == 0 && std::isfinite(max_ev)) out.max_eigenvalue = max_ev;
    return out;
}

Eigen::ArrayXcd ladder_df::leading_eigenvalues(channel c, int m) const
{
    compute_eigenvalues({{m, c}});
    return eigenvalue_cache_.at({m, c});
}

void ladder_df::compute_eigenvalues(std::vector<ladder_point> points) const
{
    points.erase(std::remove_if(points.begin(), points.end(),
                                [&](ladder_point const& p) { return eigenvalue_cache_.count(p) > 0; }),
                 points.end());
    if (points.empty()) return;
    const gk_type gd_r = real_space(gd_);
    gk_type dual_bubbles;
    const std::vector<Eigen::ArrayXcd> values = for_all_classes(
        points, [&](int m) { dual_bubbles = real_space_bubbles(gd_r, m); },
        [&](ladder_point const& p, int q) {
            const Eigen::VectorXcd chi = dual_bubbles.row(q).transpose().matrix();
            return bethe_salpeter(chi, vertex(p.second, p.first)).leading_eigenvalue(eigenvalue_max_iter_);
        });
    for (std::size_t i = 0; i < points.size(); ++i) eigenvalue_cache_[points[i]] = values[i];
}

std::vector<Eigen::ArrayXcd>
ladder_df::for_all_classes(std::vector<ladder_point> const& points, std::function<void(int)> const& prepare,
                           std::function<std::complex<double>(ladder_point const&, int)> const& value) const
{
    const int nclasses = static_cast<int>(classes_.size());
    gk_type columns(1, points.size() * nclasses); // (point, class)
    const std::pair<int, int> mine = procs_.block(static_cast<int>(columns.cols()));
    for (int i = mine.first; i < mine.second; ++i) {
        ladder_point const& p = points[i / nclasses];
        if (i == mine.first || (i % nclasses == 0 && p.first != points[i / nclasses - 1].first)) prepare(p.first);
        columns(0, i) = value(p, classes_[i % nclasses].front());
    }
    procs_.share_columns(columns);

    std::vector<Eigen::ArrayXcd> out(points.size(), Eigen::ArrayXcd(nk()));
    for (std::size_t i = 0; i < points.size(); ++i)
        for (int ic = 0; ic < nclasses; ++ic)
            for (int q : classes_[ic]) out[i][q] = columns(0, i * nclasses + ic);
    return out;
}

Eigen::ArrayXcd ladder_df::susceptibility(channel c, int m, bool add_lattice_bubble) const
{
    const Eigen::ArrayXcd vertex_part = vertex_susceptibilities({{m, c}}).front();
    return add_lattice_bubble ? with_bubble(c, vertex_part, lattice_bubble(m)) : vertex_part;
}

std::vector<Eigen::ArrayXcd> ladder_df::vertex_susceptibilities(std::vector<ladder_point> const& points) const
{
    compute_eigenvalues(points);
    const gk_type gd_r = real_space(gd_);
    // G_dual * L, with L = -G_dmft / G_dual0, in a form that is safe where G_dual0 vanishes
    const gk_type gdl_r = real_space(-glat_dmft() / (1.0 - gd0_ * sigma_d_));
    gk_type dual_bubbles, gdl_bubbles;
    return for_all_classes(
        points,
        [&](int m) {
            dual_bubbles = real_space_bubbles(gd_r, m);
            gdl_bubbles = real_space_bubbles(gdl_r, m);
        },
        [&](ladder_point const& p, int q) -> std::complex<double> {
            // No number where the ladder diverges or where that is unknown (NaN).
            if (!(eigenvalue_cache_.at(p)[q].real() < 1.0)) return std::numeric_limits<double>::quiet_NaN();
            const Eigen::VectorXcd chi = dual_bubbles.row(q).transpose().matrix();
            const Eigen::VectorXcd gdl_bubble = gdl_bubbles.row(q).transpose().matrix();
            const matrix_type full = bethe_salpeter(chi, vertex(p.second, p.first)).solve_inversion();
            return (gdl_bubble.transpose() * full * gdl_bubble)(0, 0) * channel_norm(p.second);
        });
}

Eigen::ArrayXcd ladder_df::with_bubble(channel c, Eigen::ArrayXcd vertex_part, Eigen::ArrayXcd const& bubble)
{
    for (Eigen::Index q = 0; q < vertex_part.size(); ++q)
        if (!std::isnan(vertex_part[q].real())) vertex_part[q] += bubble[q] * channel_norm(c);
    return vertex_part;
}

Eigen::ArrayXcd ladder_df::lattice_bubble(int m) const
{
    const gk_type b = bubbles(glat_, m);
    Eigen::ArrayXcd out(nk());
    for (auto const& members : classes_) {
        const std::complex<double> sum = b.row(members.front()).sum();
        for (int q : members) out[q] = sum;
    }
    return out;
}

std::vector<Eigen::ArrayXcd> ladder_df::full_lattice_bubble() const
{
    const double beta = in_.fgrid.beta;
    const int box = nw() / 2; // n = -box ... box - 1

    // Beyond the box the lattice Green's function is that of DMFT, 1 / (iw + mu - Sigma(iw) - e(k)), where
    // iw + mu - Sigma = 1/g + Delta. Its high-frequency form iw + a + i b / w, the constant and the 1/(iw)
    // term of Sigma, is taken from the ends of the box.
    double a = 0, b = 0;
    for (int w : {0, nw() - 1}) {
        const double freq = in_.fgrid.value(w).imag();
        const std::complex<double> rest = 1.0 / in_.gw[w] + in_.delta[w] - I * freq;
        a += 0.5 * rest.real();
        b += 0.5 * rest.imag() * freq;
    }
    b = std::max(b, 0.0); // a negative value is noise
    const auto green = [&](int n) { // in real space
        if (in_.fgrid.contains(n)) return fft_.forward(glat_.col(in_.fgrid.index(n)));
        const double freq = (2 * n + 1) * pi / beta;
        return fft_.forward(1.0 / (std::complex<double>(a, freq + b / freq) - disp_.cast<std::complex<double>>()));
    };

    // Explicit sum for n = -L - m ... L - 1. With v = w + W_m / 2 the terms at v and -v together are an even
    // function, 2 / (beta v^2) + c(q) / v^4 + ...; c(q) is taken from the last pair, and the rest summed
    // with these two terms (midpoint rule). L is chosen such that v is 20 times any other energy.
    const int mmax = std::max(std::abs(in_.bgrid.n_min), std::abs(in_.bgrid.n_max()));
    const double h = 2 * pi / beta;
    const double energy = (disp_ - a).abs().maxCoeff() + std::sqrt(b) + mmax * h;
    const int L = std::max(box + mmax, static_cast<int>(std::ceil(20 * energy / h))) + 1;
    std::vector<Eigen::ArrayXcd> sum(mmax + 1, Eigen::ArrayXcd::Zero(nk())), last(sum), g(mmax + 1);
    for (int n = -L - mmax; n < L + mmax; ++n) {
        g[(n + L + mmax) % (mmax + 1)] = green(n);
        for (int m = 0; m <= mmax; ++m) {
            const int lower = n - m; // the product of G at `lower` and lower + m = n
            if (lower < -L - m || lower >= L) continue;
            const Eigen::ArrayXcd term = g[(lower + L + mmax) % (mmax + 1)] * g[(n + L + mmax) % (mmax + 1)];
            sum[m] += term;
            if (lower == -L - m || lower == L - 1) last[m] += term;
        }
    }
    for (int m = 0; m <= mmax; ++m) {
        const double norm = -beta * nk(), v = (L - 0.5 + 0.5 * m) * h, v1 = v + 0.5 * h;
        const Eigen::ArrayXcd c = (fft_.backward(last[m]) / norm - 2 / (beta * v * v)) * std::pow(v, 4);
        sum[m] = fft_.backward(sum[m]) / norm + 2 / beta * (1 / (h * v1) - h / (12 * std::pow(v1, 3)))
                 + c / (3 * h * std::pow(v1, 3));
    }
    return sum;
}

void ladder_df::compute_full_diag_vertex(df_parameters const& p)
{
    check_nbosonic(in_.bgrid, p.nbosonic);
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
ladder_df::fluctuation_diagnostics(std::vector<int> const& kpoints) const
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
    gk_type sigma_sum = gk_type::Zero(kpoints.size(), nw()), sigma_fft = zero;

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
            }
        }
        for (size_t ik = 0; ik < kpoints.size(); ++ik) sigma_sum.row(ik) += out_sigma_d[ik][ib].colwise().sum();
        for (int w = 0; w < nw(); ++w) {
            const Eigen::ArrayXcd v4r = fft_.forward(fv[ib].col(w)) / knorm;
            sigma_fft.col(w) += T * fft_.forward(v4r * fft_.backward(gd_w.col(w)));
        }
    }
    for (size_t ik = 0; ik < kpoints.size(); ++ik) sigma_sum.row(ik) -= sigma_fft.row(kpoints[ik]);
    const double check_diff = mean_abs(sigma_sum);
    if (!(check_diff < 1e-8 * (1.0 + mean_abs(sigma_fft))))
        throw std::logic_error("Fluctuation diagnostics: the summed contributions do not match the self-energy "
                               "(difference " + std::to_string(check_diff) + ")");
    return {out_sigma_d, out_sigma_lat};
}

} // namespace opendf
