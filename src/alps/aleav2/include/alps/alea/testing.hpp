/*
 * Copyright (C) 1998-2018 ALPS Collaboration. See COPYRIGHT.TXT
 * All rights reserved. Use is subject to license terms. See LICENSE.TXT
 */

#pragma once

#include <alps/alea/core.hpp>
#include <alps/alea/util.hpp>
#include <alps/alea/variance.hpp>
#include <alps/alea/covariance.hpp>
#include <alps/alea/fisher_f.hpp>

#include <alps/alea/internal/joined.hpp>
#include <alps/alea/internal/pooling.hpp>

#include <algorithm>
#include <cmath>

namespace alps { namespace alea {
    class t2_result;
    template <typename T> struct diag_diffs;

    template <typename R1, typename R2, typename T>
    var_result<T> pooled_var(const R1 &, const R2 &);

    template <typename R1, typename R2, typename T>
    cov_result<T> pooled_cov(const R1 &, const R2 &);
}}

namespace alps { namespace alea {

/**
 * Result of Hotelling's T^2 test
 *
 * The score is referred to an F distribution. With too few observations for
 * T^2, test_mean() tests each component separately instead (bonferroni() is
 * true; see internal::component_test()).
 *
 * reliable_to() is the smallest p-value that can be taken at face value: 0
 * if the test is exact (or conservative) for Gaussian data, otherwise the
 * smallest level at which simulations kept the rate of correct results
 * rejected within twice the level. A p-value below it is not evidence of
 * that strength, so a test at a level below reliable_to() can reject correct
 * results more often than the level says.
 *
 * @see test_mean(), t2_test()
 */
class t2_result
{
public:
    typedef fisher_f_distribution dist_type;

public:
    /** Initializes t2 test */
    t2_result(double score, double f_size, double f_dof, double reliable_to=0)
        : score_(score), dist_(f_size, f_dof), bonferroni_(false),
          reliable_to_(reliable_to)
    { }

    /**
     * Result of the per-component test of `size` components with the
     * smallest per-component p-value `pmin` (see internal::component_test())
     */
    static t2_result bonferroni(double pmin, double size, double reliable_to)
    {
        t2_result r(pmin, size, INFINITY, reliable_to);
        r.bonferroni_ = true;
        return r;
    }

    /** Whether each component was tested separately, not with Hotelling's T^2 */
    bool bonferroni() const { return bonferroni_; }

    /**
     * Smallest p-value that can be taken at face value (see the class);
     * 1 if the p-value is NaN
     */
    double reliable_to() const { return std::isnan(pvalue()) ? 1 : reliable_to_; }

    /** Returns whether the lower alternate hypothesis can be tested.
     *
     * For low values of size, the F distribution does not have a mode,
     * because there is no way to distinguish the lower alternate hypothesis
     * (too large error bars) from an accidental "hit".
     */
    bool has_plower() const { return !bonferroni_ && dist_.degrees_of_freedom1() > 3; }

    /** p-value in favour of the lower alternate Hypothesis */
    double pvalue_lower() const { return has_plower() ? dist_.cdf(score_) : 1; }

    /** p-value in favour of the upper alternate Hypothesis */
    double pvalue_upper() const
    {
        if (!tested())
            return 1;
        if (bonferroni_)
            return std::min(1.0, dist_.degrees_of_freedom1() * score_);
        return dist_.ccdf(score_);
    }

    /**
     * Two-sided p-value, i.e., p-value in favour of all possible alternate hypotheses.
     */
    double pvalue() const
    {
        // std::min below would turn a NaN into 1
        if (std::isnan(score_))
            return NAN;
        if (!has_plower())
            return pvalue_upper();
        return std::min(1.0, 2 * std::min(pvalue_lower(), pvalue_upper()));
    }

    /** Whether any component was tested */
    bool tested() const { return dist_.degrees_of_freedom1() != 0; }

    /**
     * t2 statistic and argument to `dist()`; for bonferroni(), the smallest
     * per-component p-value
     */
    double score() const { return score_; }

    /** distribution; for bonferroni(), only its first degrees of freedom, the size */
    const dist_type &dist() const { return dist_; }

private:
    double score_;
    dist_type dist_;
    bool bonferroni_;
    double reliable_to_;
};

/**
 * Perform Hotelling's T^2 test given a set of uncorrelated differences.
 *
 * Takes the difference `diff` between the two results under test, which must
 * be independently Gaussian distributed with variances `var`, and the number
 * of uncorrelated observations `nmeas`, and performs Hotelling's T^2 test on
 * it. `pools` is the number of means estimated from the data (1 for one
 * sample, and for the Welch difference of two samples, which carries its
 * degrees of freedom in `nmeas`; 2 for two samples with one pooled
 * variance), and `atol` is an upper tolerance for exact (zero variance)
 * results, compared with `var` and the squared `diff`. If no component is
 * left, the result has score 0 and pvalue() 1. test_mean() handles exact
 * components itself (see its `rtol` and `atol`) and calls this with 0.
 *
 * @see test_mean()
 */
template <typename T>
t2_result t2_test(const column<T> &diff,
                  const column<typename make_real<T>::type> &var,
                  double nmeas, size_t pools=1, double atol=1e-14
                  );

namespace internal {

/**
 * Per-component test for a difference with too few observations for
 * Hotelling's T^2.
 *
 * Each component is tested on its own: its squared difference in units of
 * its standard error is referred to F(1, nu_i), which is the two-sided t-test
 * with nu_i degrees of freedom (N - 1 for one sample, the Welch degrees of
 * freedom for two), or to chi^2 with one degree of freedom for a variance
 * that is known (an exact component that disagrees). The p-value is
 * Bonferroni's, min(1, p * min_i p_i) for p components: whatever the
 * correlation of the components, it rejects a correct result with at most
 * the probability the level says, for one sample of Gaussian data exactly.
 * The covariance is not used, so it needs no more observations than two.
 *
 * It finds a few components that are off much better than a test of all
 * components together, and small shifts of all components much worse: in
 * simulations with 40 components and 20 observations, at a level of 1e-3, one
 * component off by 5 standard errors was found 37% of the time, against 0% to
 * 23% with the test of Srivastava and Du (2008), the sum of the squared
 * components; all components off by 0.5 standard errors, 0.2% to 0.5% of the
 * time, against 3% to 5% for independent components (and 0% to 1% for
 * correlated ones, where that test has little power at all).
 *
 * `min_obs` is the number of observations of the smaller sample, infinite
 * for one sample; it sets reliable_to() of the result (see
 * welch_reliable_to()): p times that of one Welch test, since each component
 * is tested at level alpha/p. Complex data give NaN.
 */
t2_result component_test(const component_stats &c, double min_obs);

/**
 * reliable_to() of a two-sample test whose smaller sample has `min_obs`
 * observations (one Welch t-test, or Hotelling's T^2 with the
 * Krishnamoorthy-Yu degrees of freedom); 0 for one sample (infinite
 * `min_obs`), whose tests are exact.
 *
 * The Welch degrees of freedom are approximate, worst when the smaller
 * sample has the larger variance, where they are close to min_obs - 1. In
 * simulations of that case (variance ratio 9, 200 observations in the other
 * sample, 800000 tests), the rate of correct results rejected stayed within
 * twice the level down to 1e-2 for 3 observations (4.7 times the level at
 * 1e-3), down to 1e-3 for 4 to 6 (2.4 to 6.8 times at 1e-4), and down to
 * 1e-4, the smallest level checked, from 7 on. Two observations, with about
 * one degree of freedom, were not checked and give 1. For balanced samples
 * the degrees of freedom are larger, and these values are conservative.
 */
double welch_reliable_to(double min_obs);

/**
 * Hotelling's T^2 for the difference, or component_test() if there are too
 * few observations for T^2 (in either sample).
 *
 * T^2 does not exist if `nmeas` is not more than the tested directions plus
 * one. For two samples it is also not used if the smaller one has fewer than
 * 1.5 observations per tested direction, unless the samples are balanced
 * (see pool_var()).
 */
template <typename T>
t2_result test_diff(const diff_stats<T> &diff)
{
    size_t nsize = 0;
    for (int i = 0; i != diff.mean.rows(); ++i)
        if (!(diff.var[i] == 0 && diff.mean[i] == T(0)))
            ++nsize;
    if (nsize != 0 && (diff.nmeas - nsize <= 1
                       || (diff.min_obs < 1.5 * nsize && !diff.balanced)))
        return component_test(diff.components, diff.min_obs);
    t2_result r = t2_test(diff.mean, diff.var, diff.nmeas, 1, 0);
    if (!std::isfinite(diff.min_obs))
        return r;
    return t2_result(r.score(), r.dist().degrees_of_freedom1(),
                     r.dist().degrees_of_freedom2(), welch_reliable_to(diff.min_obs));
}

} // namespace internal

/**
 * Test mean of stochastic result `result` against known result `expected`.
 *
 * Exact components are those that the measurement computes exactly, such as
 * constants and components related by a symmetry or a sum rule. They have
 * no (or no independent) variance, so the test leaves them out where they
 * agree with `expected`, and rejects where they do not. Exact means within
 * `atol + rtol |x|`, in the units of the data, with |x| = sqrt(var + mean^2)
 * of the component: `rtol` is the relative accuracy of the measurement routine
 * (a few eps if it is careful, larger if, e.g., symmetric components are
 * computed along different paths), and `atol` a floor for components that
 * are zero, such as an expected value of zero computed with rounding. The
 * rounding of the accumulation is added, and the variance is resolved only to
 * its rounding.
 *
 * With fewer observations than tested components, Hotelling's T^2 does not
 * exist; each component is tested separately then, with Bonferroni's
 * correction (see internal::component_test()). result.bonferroni() tells
 * which test was used, and result.reliable_to() down to which p-value the
 * result can be taken at face value.
 */
template <typename Result, typename Derived>
t2_result test_mean(const Result &result,
                    const Eigen::MatrixBase<Derived> &expected,
                    double rtol=internal::default_rtol, double atol=0)
{
    static_assert(is_alea_result<Result>::value, "Result is not alea result");
    static_assert(traits<Result>::HAVE_VAR, "Result1 must have variance");

    return internal::test_diff(internal::make_diff(result, expected, rtol, atol));
}

/**
 * Test mean of stochastic result `result` against known result `expected`.
 */
template <typename Result, typename Derived>
t2_result test_mean(const Eigen::MatrixBase<Derived> &expected,
                    const Result &result,
                    double rtol=internal::default_rtol, double atol=0)
{
    return test_mean(result, expected, rtol, atol);
}

/**
 * Test mean of two independent stochastic results against each other.
 *
 * The results may have different variances and numbers of observations
 * (Welch test, see internal::pool_var()). `rtol` and `atol` apply to each
 * result, as in test_mean() against a known result.
 *
 * If the smaller result has fewer than 1.5 observations per tested
 * component, T^2 is kept only for results with equal numbers of
 * observations and comparable variances; otherwise each component is
 * tested separately (see internal::test_diff()). The Welch degrees of
 * freedom are approximate, so the result has a reliable_to() above 0.
 */
template <typename Result1, typename Result2>
typename std::enable_if<
    is_alea_result<Result1>::value && is_alea_result<Result2>::value,
    t2_result>::type
test_mean(const Result1 &result1, const Result2 &result2,
          double rtol=internal::default_rtol, double atol=0)
{
    static_assert(traits<Result1>::HAVE_VAR, "Result1 must have variance");
    static_assert(traits<Result2>::HAVE_VAR, "Result2 must have variance");

    // pool_var folds the two samples into one difference with Welch degrees
    // of freedom, so it is tested as one sample.
    return internal::test_diff(internal::pool_var(result1, result2, rtol, atol));
}


}} /* namespace alps::alea */
