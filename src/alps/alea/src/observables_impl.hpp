/*
 * Copyright (C) 2026 ALPS Collaboration. See COPYRIGHT.TXT
 * All rights reserved. Use is subject to license terms. See LICENSE.TXT
 */

/**
 * What is behind the classes of <alps/alea/observables.hpp>. Not installed.
 */
#pragma once

#include <alps/alea/observables.hpp>

#include <alps/alea/autocorr.hpp>
#include <alps/alea/batch.hpp>
#include <alps/alea/variance.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>

namespace alps { namespace alea {

namespace observables_detail {

typedef std::function<std::vector<double>(const std::vector<double> &)> vector_function;

inline std::vector<double> to_vector(const column<double> &in)
{
    return std::vector<double>(in.data(), in.data() + in.size());
}

inline std::string quoted(const std::string &name)
{
    return name.empty() ? std::string("a function of results") : "'" + name + "'";
}

/**
 * What a jackknife needs to know of a result: its value from all bins, and its
 * value without each of the bins. A function of results only combines these
 * numbers of its operands, however they came about.
 */
struct jackknife_values
{
    column<double> full;
    eigen<double>::matrix left_out;         // one column per bin
    eigen<uint64_t>::row count;             // samples in each bin
    uint64_t batch_size;
};

typedef std::shared_ptr<const jackknife_values> jackknife_pointer;

/** The jackknife values of a measured mean */
inline jackknife_pointer leave_one_out(const batch_data<double> &bins)
{
    std::shared_ptr<jackknife_values> out(new jackknife_values);
    const column<double> sum = bins.batch().rowwise().sum();
    const uint64_t count = bins.count().sum();
    out->full = sum / double(count);
    out->left_out.resize(bins.size(), bins.num_batches());
    for (size_t i = 0; i != bins.num_batches(); ++i)
        out->left_out.col(i) = (sum - bins.batch().col(i)) / double(count - bins.count()(i));
    out->count = bins.count();
    out->batch_size = bins.batch_size();
    return out;
}

/**
 * Whether the error of a jackknife can be trusted, for each component. A
 * function of results has no shorter bins to compare with, so this looks at
 * the correlation r of neighbouring bins: the squared error is too small by a
 * factor of about 1 + 2 r. With n bins r scatters by 1 / sqrt(n), so larger
 * values are needed if there are few bins. `alps::accumulators` has the same
 * rule.
 */
inline std::vector<error_convergence> jackknife_convergence(const jackknife_values &values)
{
    std::vector<ptrdiff_t> bins;    // those with samples, in the order of time
    for (ptrdiff_t i = 0; i != values.count.size(); ++i)
        if (values.count(i) != 0)
            bins.push_back(i);
    const size_t n = bins.size();
    std::vector<error_convergence> out(values.left_out.rows(), MAYBE_CONVERGED);
    if (n < 32)     // too few bins to tell
        return out;
    const long double scatter = 1 / std::sqrt((long double)n);
    for (size_t k = 0; k != out.size(); ++k) {
        long double mean = 0, square = 0, neighbours = 0, before = 0;
        for (ptrdiff_t bin : bins)
            mean += values.left_out(k, bin) / n;
        for (size_t i = 0; i != n; ++i) {
            const long double x = values.left_out(k, bins[i]) - mean;
            square += x * x;
            neighbours += x * before;
            before = x;
        }
        // only rounding errors, as for the square of a constant
        const long double rounding = n * std::numeric_limits<double>::epsilon() * mean;
        if (!std::isfinite(square)) {
            out[k] = NOT_CONVERGED;
        } else if (square <= rounding * rounding) {
            out[k] = CONVERGED;
        } else {
            const long double r = neighbours / square + 1.0L / n;
            out[k] = r > std::max(0.2L, 2.5L * scatter) ? NOT_CONVERGED
                   : r > std::max(0.1L, 1.65L * scatter) ? MAYBE_CONVERGED : CONVERGED;
        }
    }
    return out;
}

/** The jackknife values of `f` of the operands, whose bins must line up */
inline jackknife_pointer jackknife_function(const vector_function &f, const std::vector<jackknife_pointer> &operands,
                                            const std::string &name)
{
    const jackknife_values &first = *operands.front();
    size_t size = 0;
    for (const jackknife_pointer &operand : operands) {
        if (operand->count.size() != first.count.size() || operand->count != first.count) {
            throw std::invalid_argument(
                "The bins needed for " + quoted(name) + " do not line up: its operands"
                " were not measured the same number of times, or with different numbers of bins");
        }
        size += operand->full.size();
    }

    std::vector<double> arguments(size);
    // Column `bin` of the values without a bin, or the values from all bins for -1
    const auto evaluate = [&](ptrdiff_t bin) {
        double *next = arguments.data();
        for (const jackknife_pointer &operand : operands) {
            const double *begin = bin < 0 ? operand->full.data() : operand->left_out.col(bin).data();
            next = std::copy(begin, begin + operand->full.size(), next);
        }
        return f(arguments);
    };

    std::shared_ptr<jackknife_values> out(new jackknife_values);
    const std::vector<double> full = evaluate(-1);
    out->full.resize(full.size());
    std::copy(full.begin(), full.end(), out->full.data());
    out->left_out.resize(full.size(), first.count.size());
    for (ptrdiff_t bin = 0; bin != first.count.size(); ++bin) {
        const std::vector<double> value = evaluate(bin);
        if (value.size() != full.size())
            throw std::logic_error("A function of results changed its number of components");
        std::copy(value.begin(), value.end(), out->left_out.col(bin).data());
    }
    out->count = first.count;
    out->batch_size = first.batch_size;
    return out;
}

}

using namespace observables_detail;

struct observable_result::impl
{
    typedef std::shared_ptr<const batch_result<double> > batch_pointer;

    explicit impl(const observable &declaration_)
        : declaration(declaration_)
        , size(0)
        , count(0)
        , derived(false)
        , pseudo(false)
        , convergence(CONVERGED)
    { }

    observable declaration;
    size_t size;
    uint64_t count;

    // What was measured. A histogram has `counts`, an observable without bins
    // `simple`, any other `autocorr` and `batch`.
    std::vector<uint64_t> counts;
    std::shared_ptr<const var_result<double> > simple;
    std::shared_ptr<const autocorr_result<double> > autocorr;
    batch_pointer batch;

    // How mean and error follow from bins: `function` of the means of `parts`.
    // An observable with bins is its only part and has no function. A signed
    // observable is the ratio of two parts. A function of results has no parts
    // but its jackknife values, made from those of its operands: it is always
    // evaluated from measured bins and never from the bins of another function.
    std::vector<batch_pointer> parts;
    vector_function function;
    bool derived;                       // made from other results, not measured
    // `batch` holds the pseudo-values of the jackknife of a function of
    // results, as read from a file, and not the means of its bins.
    bool pseudo;
    error_convergence convergence;      // worst of the parts, without the own
    mutable jackknife_pointer jackknife;    // of a function, on demand for a ratio
    mutable batch_pointer evaluated;        // its pseudo-values, on demand

    // The binning analysis of `autocorr`: one row per bin length with at
    // least two bins, one column per component. Evaluated once, on demand.
    mutable std::shared_ptr<const std::vector<std::vector<double> > > binning;

    // A result read from a file has the numbers that were stored, and bins if
    // the file has them. It has none of the accumulated data above.
    struct stored_values
    {
        std::vector<double> mean, error, variance, tau;
        std::vector<error_convergence> convergence;
        std::vector<std::vector<double> > binning_errors;    // per bin length
    };
    std::shared_ptr<const stored_values> stored;

    // The samples of a signed observable as measured, sign times quantity,
    // when read from a file. Otherwise they are in `autocorr` and `batch`.
    std::shared_ptr<const impl> raw;

    // Why a group of a file could not be read, to be said when it is used.
    std::string unreadable;

    bool measured() const { return autocorr || simple; }

    /** Do mean and error come from a jackknife? */
    bool by_jackknife() const { return function || jackknife; }

    bool has_bins() const { return !parts.empty() || jackknife; }

    void need_samples() const
    {
        if (!unreadable.empty())
            throw std::runtime_error(unreadable);
        if (count == 0)
            throw std::runtime_error("No measurements for " + quoted(declaration.name()));
    }

    void need_values() const
    {
        need_samples();
        if (declaration.histogram_)
            throw std::logic_error(quoted(declaration.name()) + " is a histogram; use histogram()");
    }

    void need_bins() const
    {
        need_values();
        if (!has_bins()) {
            throw std::invalid_argument(
                quoted(declaration.name()) + " has no bins and cannot enter a function of results");
        }
    }

    /** The values to use in a function; throws if the bins of a ratio do not line up */
    jackknife_pointer jackknife_operand() const
    {
        if (jackknife)
            return jackknife;
        if (!function)
            return leave_one_out(parts.front()->store());
        std::vector<jackknife_pointer> operands;
        for (const batch_pointer &part : parts)
            operands.push_back(leave_one_out(part->store()));
        jackknife = jackknife_function(function, operands, declaration.name());
        return jackknife;
    }

    /**
     * Give an observable its bins. Single samples of a long series are not
     * bins: functions of results would take correlated samples for
     * independent ones, so they get such a series in at most 128 bins.
     */
    void set_bins(const batch_pointer &bins)
    {
        batch = bins;
        parts.assign(1, bins);
        const batch_data<double> &store = bins->store();
        if (store.batch_size() == 1 && store.num_batches() >= 256 && store.count()(255) == 1) {
            batch_acc<double> longer(bins->size(), 128);
            longer << *bins;
            parts[0].reset(new batch_result<double>(longer.finalize()));
        }
    }

    /** The pseudo-values of the jackknife, whose mean and scatter are the result */
    const batch_result<double> &evaluate() const
    {
        if (evaluated)
            return *evaluated;
        const jackknife_pointer values = jackknife_operand();
        const double total = double(values->count.sum());
        batch_data<double> pseudo(values->full.size(), values->count.size());
        pseudo.count() = values->count;
        pseudo.set_batch_size(values->batch_size);
        for (size_t i = 0; i != pseudo.num_batches(); ++i) {
            // A single bin leaves nothing when it is left out: the result is
            // then the value from all samples, without an error.
            const double others = total - double(values->count(i));
            pseudo.batch().col(i) = values->full * total;
            if (others != 0)
                pseudo.batch().col(i) -= values->left_out.col(i) * others;
        }
        evaluated.reset(new batch_result<double>(pseudo));
        return *evaluated;
    }
};

struct accumulator::impl
{
    explicit impl(const observable &declaration_) : declaration(declaration_), size(0) { reset(); }

    impl(const impl &other)
        : declaration(other.declaration)
        , size(other.size)
        , counts(other.counts)
        , simple(other.simple ? new var_acc<double>(*other.simple) : nullptr)
        , autocorr(other.autocorr ? new autocorr_acc<double>(*other.autocorr) : nullptr)
        , batch(other.batch ? new batch_acc<double>(*other.batch) : nullptr)
    { }

    observable declaration;
    size_t size;                    // 0 until the first sample
    std::vector<uint64_t> counts;
    std::unique_ptr<var_acc<double> > simple;
    std::unique_ptr<autocorr_acc<double> > autocorr;
    std::unique_ptr<batch_acc<double> > batch;

    void swap(impl &other)
    {
        std::swap(declaration, other.declaration);
        std::swap(size, other.size);
        counts.swap(other.counts);
        simple.swap(other.simple);
        autocorr.swap(other.autocorr);
        batch.swap(other.batch);
    }

    void reset()
    {
        size = 0;
        simple.reset();
        autocorr.reset();
        batch.reset();
        counts.clear();
        if (declaration.histogram_)
            counts.assign(declaration.max_ - declaration.min_ + 1, 0);
    }

    /** Refuse samples of another number of components than declared or measured */
    void check_size(size_t new_size) const
    {
        const size_t expected = size != 0 ? size : declaration.components_;
        if (new_size == 0 || (expected != 0 && expected != new_size)) {
            throw std::invalid_argument(
                quoted(declaration.name()) + " takes samples of " + std::to_string(expected)
                + (expected == 1 ? " component, not " : " components, not ") + std::to_string(new_size));
        }
    }

    /** Fix the number of components, at the first sample or the first merge */
    void set_size(size_t new_size)
    {
        if (size == new_size && size != 0)
            return;
        check_size(new_size);
        size = new_size;
        if (declaration.with_bins_) {
            autocorr.reset(new autocorr_acc<double>(size));
            batch.reset(new batch_acc<double>(size, declaration.num_bins_));
        } else {
            simple.reset(new var_acc<double>(size));
        }
    }

    uint64_t count() const
    {
        if (declaration.histogram_)
            return std::accumulate(counts.begin(), counts.end(), uint64_t(0));
        return autocorr ? autocorr->count() : simple ? simple->count() : 0;
    }

    std::shared_ptr<observable_result::impl> make_result() const
    {
        std::shared_ptr<observable_result::impl> out(new observable_result::impl(declaration));
        out->size = declaration.histogram_ ? counts.size() : size;
        out->count = count();
        out->counts = counts;
        if (simple)
            out->simple.reset(new var_result<double>(simple->result()));
        if (autocorr) {
            out->autocorr.reset(new autocorr_result<double>(autocorr->result()));
            out->set_bins(std::make_shared<batch_result<double> >(batch->result()));
        }
        return out;
    }
};

struct observable_set::impl
{
    std::map<std::string, accumulator> observables;
};

struct result_set::impl
{
    std::map<std::string, observable_result> results;

    /**
     * Collective: check that all instances can be reduced and hold the same
     * observables, and throw on every instance if not. Returns, for each
     * observable that is not a histogram, twice the number of components,
     * plus one for a vector.
     */
    std::vector<int64_t> agree(const reducer &r) const;

    /** Give signed observables the bins of their sign */
    void link(std::map<std::string, std::shared_ptr<observable_result::impl> > &parts)
    {
        results.clear();
        for (auto &named : parts) {
            observable_result::impl &self = *named.second;
            const std::string &sign = self.declaration.sign_;
            if (!sign.empty() && self.batch) {
                if (!parts.count(sign) || !parts[sign]->batch) {
                    throw std::runtime_error(
                        quoted(named.first) + " is signed by " + quoted(sign) + ", which "
                        + (parts.count(sign) ? "has no bins or no measurements" : "is not an observable of the set"));
                }
                const observable_result::impl &sign_part = *parts[sign];
                if (sign_part.size != 1)
                    throw std::runtime_error("The sign " + quoted(sign) + " must have one component");
                self.set_bins(self.batch);
                self.parts.push_back(sign_part.parts.front());
                const size_t size = self.size;
                self.function = [size](const std::vector<double> &means) {
                    std::vector<double> ratio(means.begin(), means.begin() + size);
                    for (double &value : ratio)
                        value /= means[size];
                    return ratio;
                };
                self.convergence = sign_part.autocorr->converged()[0];
            }
        }
        for (auto &named : parts)
            results[named.first].impl_ = named.second;
    }
};

/** Lets the functions that read and write sets reach behind the classes */
struct observables_access
{
    static std::map<std::string, accumulator> &observables(observable_set &set) { return set.impl_->observables; }
    static const std::map<std::string, accumulator> &observables(const observable_set &set) { return set.impl_->observables; }
    static accumulator::impl &get(accumulator &acc) { return *acc.impl_; }
    static const accumulator::impl &get(const accumulator &acc) { return *acc.impl_; }
    static accumulator make_accumulator(const observable &declaration) { return accumulator(declaration); }
    static const observable_result::impl &get(const observable_result &result) { return *result.impl_; }
    static const std::map<std::string, observable_result> &results(const result_set &set) { return set.impl_->results; }
    static void link(result_set &set, std::map<std::string, std::shared_ptr<observable_result::impl> > &parts)
    {
        set.impl_->link(parts);
    }
    static std::map<std::string, observable_result> &results(result_set &set) { return set.impl_->results; }
    static observable_result make_result(const std::shared_ptr<const observable_result::impl> &impl)
    {
        observable_result result;
        result.impl_ = impl;
        return result;
    }
    static std::string &name(observable &declaration) { return declaration.name_; }
    static std::string &sign(observable &declaration) { return declaration.sign_; }
    static const std::string &sign(const observable &declaration) { return declaration.sign_; }
    static std::vector<std::string> &labels(observable &declaration) { return declaration.labels_; }
    static const std::vector<std::string> &labels(const observable &declaration) { return declaration.labels_; }
    static std::size_t &components(observable &declaration) { return declaration.components_; }
    static bool &is_vector(observable &declaration) { return declaration.vector_; }
    /** For a result that was just made and is not shared yet */
    static void set_vector(observable_result &result)
    {
        const_cast<observable_result::impl &>(*result.impl_).declaration.vector_ = true;
    }
    static const bool &is_vector(const observable &declaration) { return declaration.vector_; }
    static std::size_t &num_bins(observable &declaration) { return declaration.num_bins_; }
    static const std::size_t &num_bins(const observable &declaration) { return declaration.num_bins_; }
    static bool &with_bins(observable &declaration) { return declaration.with_bins_; }
    static const bool &with_bins(const observable &declaration) { return declaration.with_bins_; }
    static bool &is_histogram(observable &declaration) { return declaration.histogram_; }
    static const bool &is_histogram(const observable &declaration) { return declaration.histogram_; }
    static std::int64_t &min(observable &declaration) { return declaration.min_; }
    static const std::int64_t &min(const observable &declaration) { return declaration.min_; }
    static std::int64_t &max(observable &declaration) { return declaration.max_; }
    static const std::int64_t &max(const observable &declaration) { return declaration.max_; }
};

}} /* namespace alps::alea */
