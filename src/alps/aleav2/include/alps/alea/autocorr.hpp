/*
 * Copyright (C) 1998-2018 ALPS Collaboration. See COPYRIGHT.TXT
 * All rights reserved. Use is subject to license terms. See LICENSE.TXT
 */
#pragma once

#include <alps/alea/core.hpp>
#include <alps/alea/util.hpp>
#include <alps/alea/variance.hpp>

#include <vector>

// Forward declarations

namespace alps { namespace alea {
    template <typename T> class autocorr_acc;
    template <typename T> class autocorr_result;

    template <typename T> class batch_result;

    template <typename T>
    void serialize(serializer &, const std::string &, const autocorr_result<T> &);

    template <typename T>
    void deserialize(deserializer &, const std::string &, autocorr_result<T> &);

    template <typename T>
    std::ostream &operator<<(std::ostream &, const autocorr_result<T> &);
}}

// Actual declarations

namespace alps { namespace alea {

/**
 * Accumulator for the integrated autocorrelation time.
 *
 * The integrated autocorrelation time `tau_int` of a time series can be
 * defined as the large-n limit of:
 *
 *                   1 + 2 * tau_int = var(n) / var(1),                    (A)
 *
 * where `var(n)` is the sample variance obtained when averaging over batches,
 * each batch being the sum of `n` consecutive elements of the series. Given a
 * simulation of `N` steps, its corresponding squared error of the mean
 * `sq_error` must thus be corrected as:
 *
 *                sq_error = (1 + 2 * tau_int) * var(1) / N                (B)
 *
 * which can be seen as replacing `N` with the number of uncorrelated samples.
 * For a finite simulation, a tradeoff must be made between
 *
 *   (1) formal validity of above equations, which improves with `n`,
 *   (2) statistical uncertainty in `tau_int`, which improves with `N/n`.
 *
 * This can be seen by plugging (A) into (B), which just yields the normal
 * error estimate when sampling over bins of size `n`.
 *
 * The class builds up a hierarchy of variance estimates for different batch
 * sizes, starting with `n=batch_size` at level 0, and increasing by a factor
 * `granularity` at each level. Assuming `k`-sized vectors, the estimator
 * scales as `O(k * log N)` in memory and `O(k * N * log log N)` in runtime.
 */
template <typename T>
class autocorr_acc
{
public:
    using value_type = T;
    using var_type = typename bind<circular_var, T>::var_type;
    using level_acc_type = var_acc<T, circular_var>;

public:
    autocorr_acc(size_t size=1, uint64_t batch_size=1, size_t granularity=2);

    /** Re-allocate and thus clear all accumulated data */
    void reset();

    /** Update the size and discard all measurements */
    void set_size(size_t size);

    /** Update the batch size and discard all measurements */
    void set_batch_size(uint64_t batch_size);

    /** Update the increment between levels and discard all measurements*/
    void set_granularity(size_t granularity);

    /** Returns `false` if `finalize()` has been called, `true` otherwise */
    bool valid() const { return !level_.empty(); }

    /** Number of components of the random vector (e.g., size of mean) */
    size_t size() const { return size_; }

    /** Add computed vector to the accumulator */
    autocorr_acc& operator<<(const computed<T>& src){ add(src, 1); return *this; }

    /**
     * Merge partial result into accumulator
     *
     * Both must have been measured with the same batch size and granularity.
     * The result may itself be the outcome of merges or of an MPI reduction.
     * A result read from a file of ALPS 3.1 does not say how it was measured;
     * there the caller has to know.
     */
    autocorr_acc &operator<<(const autocorr_result<T> &result);

    /** Returns sample size, i.e., number of accumulated data points */
    uint64_t count() const { return count_; }

    /** Returns result corresponding to current state of accumulator */
    autocorr_result<T> result() const;

    /** Frees data associated with accumulator and return result */
    autocorr_result<T> finalize();

    size_t nlevel() const { return level_.size(); }

    const level_acc_type &level(size_t i) const { return level_[i]; }

    /** Write the state of the running accumulator, to continue it later */
    void save_state(serializer &s, const std::string &key) const;

    /** Replace the accumulator by one written with `save_state` */
    void load_state(deserializer &s, const std::string &key);

protected:
    void add(const computed<T> &source, uint64_t count);

    void add_level();

    void finalize_to(autocorr_result<T> &result);

private:
    size_t size_, batch_size_, count_, nextlevel_, granularity_;
    std::vector<level_acc_type> level_;

    friend class batch_result<T>;
};

template <typename T>
struct traits< autocorr_acc<T> >
{
    typedef T value_type;
    typedef circular_var strategy_type;
    typedef typename bind<circular_var, T>::var_type var_type;
    typedef typename bind<circular_var, T>::cov_type cov_type;
    typedef autocorr_result<T> result_type;
};

extern template class autocorr_acc<double>;
extern template class autocorr_acc<std::complex<double> >;


/** Outcome of the check whether an error estimate has converged */
enum error_convergence { CONVERGED = 0, MAYBE_CONVERGED = 1, NOT_CONVERGED = 2 };

/**
 * Result for the integrated autocorrelation time.
 *
 * @see alps::alea::autocorr_acc
 */
template <typename T>
class autocorr_result
{
public:
    typedef T value_type;
    typedef typename bind<circular_var, T>::var_type var_type;
    typedef var_result<T, circular_var> level_result_type;

public:
    autocorr_result(size_t nlevel=0, uint64_t batch_size=0, size_t granularity=0)
        : level_(nlevel)
        , batch_size_(batch_size)
        , granularity_(granularity)
    { }

    /** Returns `false` if `finalize()` has been called, `true` otherwise */
    bool valid() const { return !level_.empty(); }

    /** Number of components of the random vector (e.g., size of mean) */
    size_t size() const { return level_[0].size(); }

    /** Returns sample size, i.e., number of accumulated data points */
    uint64_t count() const { return level_[0].count(); }

    /** Returns sum of squared samples sizes */
    double count2(uint64_t min_batches=DEFAULT_MIN_BATCHES) const;

    /** Returns sample mean */
    const column<T> &mean() const { return level_[0].mean(); }

    /**
     * Returns bias-corrected variance of the batch means, not of a single
     * sample, which is `level(0).var()` for a batch size of 1.
     *
     * This and the following estimates are taken from the highest level that
     * holds at least `min_batches` batches.
     */
    column<var_type> var(uint64_t min_batches=DEFAULT_MIN_BATCHES) const;

    /** Returns bias-corrected standard error of the mean */
    column<var_type> stderror(uint64_t min_batches=DEFAULT_MIN_BATCHES) const;

    /**
     * Returns integrated auto-correlation time.
     *
     * If no level above the lowest holds `min_batches` batches, the run is too
     * short to say anything about correlations and the result is NaN.
     */
    column<var_type> tau(uint64_t min_batches=DEFAULT_MIN_BATCHES) const;

    /** Returns number of observations consistent with var/stderror */
    double observations(uint64_t min_batches=DEFAULT_MIN_BATCHES) const;

    /** Is sample size sufficient to estimate integrated auto-correlation time? */
    bool tau_available(uint64_t min_batches=DEFAULT_MIN_BATCHES) const
    {
        return find_level(min_batches) > 0;
    }

    /**
     * Has the standard error stopped growing with the batch size?
     *
     * Compares the error at the chosen level with the errors at the three
     * levels below it, lowest first: one that is at least as large gives
     * `CONVERGED`, one below 0.824 of it `NOT_CONVERGED`, one below 0.9 of it
     * `MAYBE_CONVERGED` unless already `NOT_CONVERGED`. With fewer than four
     * levels to look at the answer is `MAYBE_CONVERGED`. These are the rules of
     * the ALPS 2 binning analysis. An error that is not finite is
     * `NOT_CONVERGED`.
     */
    std::vector<error_convergence> converged(uint64_t min_batches=DEFAULT_MIN_BATCHES) const;

    /** Collect measurements from different instances using sum-reducer */
    void reduce(const reducer &r) { reduce(r, true, true); }

    /** Convert result to a permanent format (write to disk etc.) */
    friend void serialize<>(serializer &, const std::string &, const autocorr_result &);

    /** Convert result to a permanent format (write to disk etc.) */
    friend void deserialize<>(deserializer &, const std::string &, autocorr_result &);

    /** Write some info about the result to a stream */
    friend std::ostream &operator<< <>(std::ostream &, const autocorr_result &);

    /** Highest level with at least `min_batches` batches, or 0 */
    size_t find_level(uint64_t min_batches) const;

    /** Standard error of the mean as the batches of a level give it */
    column<var_type> level_error(size_t level) const;

    /** Mean number of samples in the batches of a level */
    uint64_t batch_size(size_t level) const;

    /** Batch size the accumulator was set up with, or 0 if not recorded */
    uint64_t nominal_batch_size() const { return batch_size_; }

    /** Increment between levels of the accumulator, or 0 if not recorded */
    size_t granularity() const { return granularity_; }

    size_t nlevel() const { return level_.size(); }

    /**
     * The batches of one level. The lowest level holds every sample, the others
     * only their full batches: `count()`, `mean()` and `stderror()` of such a
     * level are those of its batches, see `level_error` for that of the mean.
     */
    const level_result_type &level(size_t i) const { return level_[i]; }

    level_result_type &level(size_t i) { return level_[i]; }

protected:
    void reduce(const reducer &r, bool do_pre_commit, bool do_post_commit);

    /**
     * Minimum number of batches behind an error estimate.
     *
     * The relative uncertainty of an error from M batches is 1/sqrt(2(M-1)),
     * about 6% here. A larger minimum makes that smaller, but uses shorter
     * batches, which under-estimate the error of a correlated series.
     */
    const static uint64_t DEFAULT_MIN_BATCHES = 128;

private:
    std::vector<level_result_type> level_;
    uint64_t batch_size_;
    size_t granularity_;

    friend class autocorr_acc<T>;
};

/** Check if two results are identical */
template <typename T>
bool operator==(const autocorr_result<T> &r1, const autocorr_result<T> &r2);
template <typename T>
bool operator!=(const autocorr_result<T> &r1, const autocorr_result<T> &r2)
{
    return !operator==(r1, r2);
}

template<typename T> struct is_alea_acc<autocorr_acc<T>> : std::true_type {};
template<typename T> struct is_alea_result<autocorr_result<T>> : std::true_type {};

template <typename T>
struct traits< autocorr_result<T> >
{
    typedef T value_type;
    typedef circular_var strategy_type;
    typedef typename bind<circular_var, T>::var_type var_type;
    typedef typename bind<circular_var, T>::cov_type cov_type;

    const static bool HAVE_MEAN  = true;
    const static bool HAVE_VAR   = true;
    const static bool HAVE_COV   = false;
    const static bool HAVE_TAU   = true;
    const static bool HAVE_BATCH = false;
};

extern template class autocorr_result<double>;
extern template class autocorr_result<std::complex<double> >;

}}
