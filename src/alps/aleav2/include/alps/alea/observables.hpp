/*
 * Copyright (C) 2026 ALPS Collaboration. See COPYRIGHT.TXT
 * All rights reserved. Use is subject to license terms. See LICENSE.TXT
 */

/**
 * Named observables of a Monte Carlo simulation.
 *
 * This is what a simulation and a program that evaluates one work with:
 *
 *     alps::alea::observable_set measurements;
 *     measurements << observable("Energy")
 *                  << observable("Sign")
 *                  << observable("Density").signed_by("Sign")
 *                  << observable("Counter").without_bins();
 *
 *     measurements["Energy"] << energy;               // once per sweep
 *     measurements["Sign"] << sign;
 *     measurements["Density"] << sign * density;      // a vector
 *
 *     alps::alea::result_set results = measurements.results();
 *     double e = results["Energy"].mean(), de = results["Energy"].error();
 *     alps::alea::observable_result e2 = results["Energy"] * results["Energy"];
 *
 * An observable keeps a binning analysis, for its error and autocorrelation
 * time, and a fixed number of bins of equal length in time order, for
 * functions of several observables. Such functions are evaluated by jackknife
 * over the bins and need bins on every operand that line up; there is no
 * fallback that treats operands as independent.
 *
 * The accumulators of `<alps/alea.hpp>` do the work. This header does not
 * expose them, or Eigen.
 */
#pragma once

#include <alps/alea/error_convergence.hpp>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <iosfwd>
#include <memory>
#include <string>
#include <valarray>
#include <vector>

namespace alps { namespace hdf5 { class archive; } }

namespace alps { namespace alea {

struct reducer;

class observable_result;
class result_set;
class observable_set;
struct observables_access;

/**
 * Declaration of an observable, for `observable_set << observable(name)`.
 *
 * The number of components is that of the first sample, unless it is fixed.
 */
class observable
{
public:
    explicit observable(const std::string &name);

    /**
     * Keep mean and naive error only, for samples known to be uncorrelated.
     * Such an observable cannot enter a function of observables.
     */
    observable &without_bins();

    /** Number of bins kept for jackknife; even, 128 unless set */
    observable &bins(std::size_t num_bins);

    /**
     * The samples are the quantity times the sign named here; the result is
     * the ratio of the two averages, evaluated by jackknife. The sign must be
     * an observable of the same set, measured in the same sweeps.
     */
    observable &signed_by(const std::string &sign);

    /**
     * Fix the number of components: 1 for an observable that takes numbers
     * only. Without this it is that of the first sample.
     */
    observable &components(std::size_t size);

    /** Names of the components */
    observable &labels(const std::vector<std::string> &labels);

    const std::string &name() const { return name_; }

private:
    friend struct observables_access;
    friend class accumulator;
    friend class observable_set;
    friend class observable_result;
    friend class result_set;
    std::string name_, sign_;
    std::vector<std::string> labels_;
    std::size_t num_bins_, components_;
    bool with_bins_, histogram_, vector_;
    std::int64_t min_, max_;
    friend observable histogram(const std::string &, std::int64_t, std::int64_t);
};

/** Declaration of a histogram of the integers `min` to `max`, inclusive */
observable histogram(const std::string &name, std::int64_t min, std::int64_t max);

/**
 * One observable while it is being measured, usually as `set[name]`.
 *
 * This is a handle: a copy refers to the same observable.
 */
class accumulator
{
public:
    /** An observable outside a set */
    explicit accumulator(const observable &declaration);

    const std::string &name() const;

    /** Add a sample. A histogram counts the integer value given. */
    accumulator &operator<<(double value) { add(&value, 1); return *this; }

    /** Add a sample of several components. The observable is then a vector, also if it has one component. */
    accumulator &operator<<(const std::vector<double> &value) { add_vector(value.data(), value.size()); return *this; }

    accumulator &operator<<(const std::valarray<double> &value)
    {
        add_vector(value.size() ? &value[0] : nullptr, value.size());
        return *this;
    }

    void add(const double *value, std::size_t size);
    void add_vector(const double *value, std::size_t size);

    /** Number of samples */
    std::uint64_t count() const;

    /** Discard all samples */
    void reset();

    /**
     * What has been measured so far. A signed observable has a result only
     * as part of its set, which knows the sign.
     */
    observable_result result() const;

    struct impl;    // not part of the interface

private:
    friend struct observables_access;
    friend class observable_set;
    std::shared_ptr<impl> impl_;
};

/**
 * The observables of a simulation, by name.
 */
class observable_set
{
public:
    observable_set();
    observable_set(const observable_set &other);
    observable_set &operator=(const observable_set &other);
    ~observable_set();

    /** Declare an observable. Declaring a name twice is an error. */
    observable_set &operator<<(const observable &declaration);

    /**
     * Put an observable into the set under `name`, in place of any other of
     * that name. The set and `observable` then refer to the same observable.
     */
    void insert(const std::string &name, const accumulator &observable);

    /** Take an observable out of the set; an unknown name is an error */
    void erase(const std::string &name);

    bool has(const std::string &name) const;

    /** The observable of that name; an unknown name is an error */
    accumulator &operator[](const std::string &name);
    const accumulator &operator[](const std::string &name) const;

    /** Names in alphabetical order */
    std::vector<std::string> names() const;

    /** Discard all samples and keep the declarations, as after thermalization */
    void reset();

    /** What has been measured so far; the set can go on measuring */
    result_set results() const;

    /**
     * Append the measurements of an independent run to these: counts add up,
     * bins are appended. Observables this set does not have are added.
     */
    void merge(const result_set &other);

    /**
     * For `archive[path] << set` and `archive[path] >> set`: the checkpoint of
     * `save_checkpoint` and `load_checkpoint` in <alps/alea/observables_io.hpp>.
     */
    void save(hdf5::archive &ar) const;
    void load(hdf5::archive &ar);

private:
    friend struct observables_access;
    struct impl;
    std::unique_ptr<impl> impl_;
};

/**
 * An observable after measuring, or a function of such.
 *
 * `mean()`, `error()` and `tau()` are for observables with one component and
 * refuse others; the `_vector` forms work for any.
 */
class observable_result
{
public:
    observable_result();
    observable_result(const observable_result &other);
    observable_result &operator=(const observable_result &other);
    ~observable_result();

    /** Number of components; 0 before the first sample */
    std::size_t size() const;

    /**
     * Is this a single number? An observable that took its samples as vectors
     * is a vector, also with one component, and is written as one.
     */
    bool is_scalar() const;

    /** Number of samples */
    std::uint64_t count() const;

    double mean() const;
    double error() const;
    double tau() const;
    error_convergence converged() const;

    std::vector<double> mean_vector() const;
    std::vector<double> error_vector() const;

    /** Variance of a single sample */
    std::vector<double> variance_vector() const;

    /** Integrated autocorrelation time; NaN where it is not known */
    std::vector<double> tau_vector() const;

    std::vector<error_convergence> converged_vector() const;

    const std::vector<std::string> &labels() const;

    /** Can this result enter a function of results? */
    bool has_bins() const;

    /** Number of samples in a full bin; the smallest one if runs of different lengths were reduced */
    std::uint64_t bin_size() const;

    /**
     * Means of the full bins in time order, one vector per bin. For a measured
     * observable; one that is signed, or a function of results, throws.
     */
    std::vector<std::vector<double> > bin_means() const;

    /**
     * Covariance of the means of components `i` and `j`, at `[i][j]`, from the
     * bins, for a signed observable or a function of results by jackknife.
     */
    std::vector<std::vector<double> > covariance() const;

    /**
     * The binning analysis: the error of the mean of component `i` estimated
     * from bins of 1, 2, 4, ... samples. Empty without a binning analysis.
     */
    std::vector<double> binning_errors(std::size_t i=0) const;

    bool is_histogram() const;

    /** Counts of a histogram, from its minimum to its maximum */
    const std::vector<std::uint64_t> &histogram() const;
    std::int64_t histogram_min() const;

    /** Name of the sign of a signed observable, or empty */
    const std::string &sign() const;

    struct impl;    // not part of the interface

private:
    friend class observable_set;
    friend class result_set;
    friend class accumulator;
    friend observable_result transform(const std::function<std::vector<double>(const std::vector<double> &)> &,
                            const std::vector<observable_result> &);
    friend struct observables_access;
    std::shared_ptr<const impl> impl_;
};

/**
 * A function of results by jackknife: `f` maps the means of all operands, one
 * after the other, to the means of the result. The mean is corrected for the
 * bias of a nonlinear `f`, so it is not exactly `f` of the means: the square
 * of a result that is zero within its error can be negative. `f` is called at
 * the means of all bins, first, and of all bins but one, and at no other point;
 * later functions of the result do not call it again. Every operand needs bins,
 * and the bins must hold the same numbers of samples; otherwise this throws
 * `std::invalid_argument`. A result of one component is a number.
 */
observable_result transform(const std::function<std::vector<double>(const std::vector<double> &)> &f,
                 const std::vector<observable_result> &operands);

/**
 * Component by component; a result with one component combines with any.
 * Adding, subtracting, multiplying or dividing by a number also works for
 * results without bins, exactly; other functions need bins.
 */
observable_result operator+(const observable_result &a, const observable_result &b);
observable_result operator-(const observable_result &a, const observable_result &b);
observable_result operator*(const observable_result &a, const observable_result &b);
observable_result operator/(const observable_result &a, const observable_result &b);
observable_result operator+(const observable_result &a, double b);
observable_result operator-(const observable_result &a, double b);
observable_result operator*(const observable_result &a, double b);
observable_result operator/(const observable_result &a, double b);
observable_result operator+(double a, const observable_result &b);
observable_result operator-(double a, const observable_result &b);
observable_result operator*(double a, const observable_result &b);
observable_result operator/(double a, const observable_result &b);
observable_result operator-(const observable_result &a);

/**
 * Component `components[i]` of `a`, times `scale[i]` plus `shift[i]`, as
 * component `i`: a number if `scalar`, else a vector. This is exact: the
 * result keeps the numbers of `a`, scaled, and its bins if it has any.
 * Adding or multiplying by a number is this too.
 */
observable_result linear(const observable_result &a, const std::vector<std::size_t> &components,
                         const std::vector<double> &scale, const std::vector<double> &shift, bool scalar);

/** `f` applied to every component */
observable_result apply(const std::function<double(double)> &f, const observable_result &a);

/**
 * The results of a simulation, by name.
 */
class result_set
{
public:
    result_set();
    result_set(const result_set &other);
    result_set &operator=(const result_set &other);
    ~result_set();

    bool has(const std::string &name) const;

    /** The result of that name; an unknown name is an error */
    const observable_result &operator[](const std::string &name) const;

    std::vector<std::string> names() const;

    /** Add a result, such as a function of others, or replace the one of that name */
    void insert(const std::string &name, const observable_result &result);

    /** Remove a result; an unknown name is an error */
    void erase(const std::string &name);

    /** The results of the given names only */
    result_set select(const std::vector<std::string> &names) const;

    /**
     * For `archive[path] << results` and `archive[path] >> results`: the files
     * of `save_results` and `load_results` in <alps/alea/observables_io.hpp>.
     */
    void save(hdf5::archive &ar) const;
    void load(hdf5::archive &ar);

    /**
     * Collect the results of all instances of a parallel run, as `merge` does
     * for one run after the other. All instances must have declared the same
     * observables; otherwise, and for functions of results or results read
     * from a file, this throws on every instance. Instances without the result are left with an empty set.
     * Results that no other set shares are reduced in place, without a copy;
     * if the reduction fails, the set is then left empty.
     */
    void reduce(const reducer &r);

private:
    friend struct observables_access;
    friend class observable_set;
    struct impl;
    std::unique_ptr<impl> impl_;
};

/** "mean +/- error", with the autocorrelation time and a warning if the error has not converged */
std::ostream &operator<<(std::ostream &out, const observable_result &result);

/** One line per result: "name: mean +/- error" */
std::ostream &operator<<(std::ostream &out, const result_set &results);

}} /* namespace alps::alea */
