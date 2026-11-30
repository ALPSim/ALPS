/*
 * Copyright (C) 1998-2018 ALPS Collaboration. See COPYRIGHT.TXT
 * All rights reserved. Use is subject to license terms. See LICENSE.TXT
 */
#pragma once

#include <alps/alea/core.hpp>
#include <alps/alea/util.hpp>

#include <alps/alea/variance.hpp>
#include <alps/alea/covariance.hpp>
#include <alps/alea/autocorr.hpp>

#include <alps/alea/internal/joined.hpp>

#include <cmath>
#include <limits>
#include <vector>

namespace alps { namespace alea { namespace internal {

/** Returns covariance, or construct from variances if not available */
template <typename Result>
typename eigen<typename traits<Result>::cov_type>::matrix
get_cov(const Result &result)
{
    return result.cov();
}

/** Returns covariance, or construct from variances if not available */
template <typename T, typename Str>
typename eigen<typename traits<cov_result<T,Str>>::cov_type>::matrix
get_cov(const var_result<T,Str> &result)
{
    return result.var().asDiagonal();
}

/** Returns covariance, or construct from variances if not available */
template <typename T>
typename eigen<typename traits<cov_result<T>>::cov_type>::matrix
get_cov(const autocorr_result<T> &result)
{
    return result.var().asDiagonal();
}

template <typename Result, typename Derived>
using diff_scalar_type = add_scalar_type<
                            typename traits<Result>::value_type,
                            typename Eigen::internal::traits<Derived>::Scalar>;

/**
 * Default relative accuracy to which exact components (symmetries, sum
 * rules, constants) are assumed to be computed by the measurement, see
 * test_mean().
 */
constexpr double default_rtol = 64 * std::numeric_limits<double>::epsilon();

/**
 * Difference of a result from a reference, in coordinates where its
 * components are uncorrelated: `mean` and `var` are the difference and the
 * per-observation variance along each principal axis of the covariance
 * scaled per component (see whiten()), `nmeas` the number of observations
 * that enter the F distribution of Hotelling's T^2 (one sample). T^2 does not
 * depend on the scaling.
 */
template <typename T>
struct diff_stats
{
    column<T> mean;
    column<make_real_type<T>> var;
    double nmeas;
};

/**
 * Bound on the relative rounding error of a mean, variance or covariance
 * accumulated over `count` samples, relative to s = sqrt(var + mean^2) of
 * each component. The sums are accumulated one sample (or batch) after the
 * other, so the error of a mean is bounded by count * eps/2 * mean(|x|) and
 * that of a (co)variance by about 3 count * eps/2 * s^2. The bound is reached
 * in practice: a constant such as 0.1 is rounded the same way at every
 * addition, and its mean and variance are off by about 0.1 count eps. This
 * returns 2 (count + 4) eps; the 4 covers the few roundings of finalize()
 * (division by the count, subtraction of the squared mean), which do not grow
 * with the count.
 */
inline double accumulation_error(double count)
{
    return 2 * (count + 4) * std::numeric_limits<double>::epsilon();
}

/**
 * Tolerances of whiten(), per component in the units of the data: `var` for
 * the fluctuation (the square root of a diagonal entry of the covariance),
 * `diff` for the difference. `var_floor` is the rounding of the covariance,
 * relative to scale^2.
 */
template <typename Real>
struct tolerances
{
    column<Real> var;
    column<Real> diff;
    double var_floor;
};

/**
 * Result of whiten(): the principal axes (columns of `eigenvectors`), the
 * difference and the variance along each, and the axes tested with their own
 * variance (`tested`).
 */
template <typename T>
struct principal_axes
{
    typename eigen<T>::matrix eigenvectors;
    column<T> diff;
    column<make_real_type<T>> var;
    std::vector<int> tested;
};

/**
 * Difference `diff` with covariance `cov` in the principal axes of the
 * covariance scaled per component by `scale` (a zero scale is taken as 1).
 * If `diagonal`, only the diagonal of `cov` is used and the axes are the
 * components. The tolerances `tol` decide which axes are exact.
 *
 * Components can be exact: constant, or related by a symmetry or sum rule
 * (duplicates, sums), which makes the covariance singular. How exact they are
 * is set by the measurement, not by the sampling, so the caller gives the
 * tolerances. The covariance is first scaled to
 *
 *     R = D^-1 C D^-1,    D = diag(scale),
 *
 * so that tolerances and rounding are relative and do not depend on the units
 * of each component: a cut relative to the largest eigenvalue of C would take
 * a component with a small but real variance next to a large one for exact.
 * T^2 does not change, since
 *
 *     d^T C^-1 d = (D^-1 d)^T R^-1 (D^-1 d).
 *
 * R is then diagonalized,
 *
 *     R = sum_k lambda_k u_k u_k^dagger,    delta_k = u_k^dagger D^-1 d.
 *
 * The cut on lambda_k is the squared tolerance of the fluctuation rotated
 * onto u_k, plus the rounding of an eigenvalue (`tol.var_floor`, plus that of
 * the eigensolver). Axes with lambda_k below the cut are exact; their number
 * is the numerical rank deficiency of R for these tolerances (Golub and Van
 * Loan, Matrix Computations, Sec. 5.4). The output along axis k is:
 *
 *  - lambda_k above the cut: var = lambda_k, diff = delta_k, and k is listed
 *    in `tested`. This includes NaN, which makes the test NaN.
 *  - lambda_k below the cut, delta_k within the tolerance of the difference
 *    rotated onto u_k: var = diff = 0. The difference vanishes along this
 *    axis, and t2_test() leaves it out.
 *  - lambda_k below the cut, delta_k beyond that tolerance: var = cut,
 *    diff = delta_k. The cut is the largest variance the data cannot tell
 *    from zero, so a broken symmetry gives a large T^2, and noise below the
 *    resolution of the variance does not.
 */
template <typename T>
principal_axes<T> whiten(const typename eigen<T>::matrix &cov, bool diagonal,
                         const column<T> &diff,
                         const column<make_real_type<T>> &scale,
                         const tolerances<make_real_type<T>> &tol)
{
    typedef make_real_type<T> real;
    const int n = diff.rows();
    const double eps = std::numeric_limits<double>::epsilon();
    principal_axes<T> out;
    if (n == 0)
        return out;

    column<real> d = scale;
    for (int i = 0; i != n; ++i) {
        if (d[i] == 0)
            d[i] = 1;           // component identically zero
    }
    const column<T> scaled = diff.cwiseQuotient(d.template cast<T>());
    const typename eigen<T>::matrix r =
        d.cwiseInverse().asDiagonal() * cov * d.cwiseInverse().asDiagonal();

    double var_floor = tol.var_floor;
    if (diagonal) {
        out.eigenvectors = eigen<T>::matrix::Identity(n, n);
        out.var = r.diagonal().real();
    } else {
        Eigen::SelfAdjointEigenSolver<typename eigen<T>::matrix> es(r);
        out.eigenvectors = es.eigenvectors();
        out.var = es.eigenvalues();
        var_floor = n * (var_floor + 8 * n * eps);
    }

    out.diff = out.eigenvectors.adjoint() * scaled;
    for (int k = 0; k != n; ++k) {
        // tolerances along the axis; that of the difference includes the
        // rounding of the rotation
        double bound_var = 0, bound_diff = 0;
        for (int i = 0; i != n; ++i) {
            const double v = std::abs(out.eigenvectors(i, k));
            bound_var += v * tol.var[i] / d[i];
            bound_diff += v * (tol.diff[i] / d[i] + n * eps * std::abs(scaled[i]));
        }
        const double cut = bound_var * bound_var + var_floor;

        if (!(out.var[k] <= cut)) {
            out.tested.push_back(k);
        } else if (std::abs(out.diff[k]) <= bound_diff) {
            out.var[k] = 0;
            out.diff[k] = 0;
        } else {
            out.var[k] = cut;
        }
    }
    return out;
}

/**
 * Get difference of `result` from the exact `expected`.
 *
 * Tolerances (see whiten()): a component fluctuates within atol + rtol s, and
 * its mean agrees within atol + max(rtol, accumulation_error()) s, with
 * s = sqrt(var + mean^2), in the units of the data; the variance is also
 * resolved only to its rounding, accumulation_error() s^2.
 */
template <typename Result, typename Derived,
          typename T=diff_scalar_type<Result, Derived>>
diff_stats<T> make_diff(const Result &result,
                        const Eigen::MatrixBase<Derived> &expected,
                        double rtol=default_rtol, double atol=0)
{
    if ((int)result.size() != expected.size())
        throw size_mismatch();

    typedef make_real_type<T> real;
    typedef typename eigen<T>::matrix matrix;
    const double eps = std::numeric_limits<double>::epsilon();

    diff_stats<T> diff;
    // observations() is the count consistent with var() (for autocorr_result
    // the number of bins at the binning level used), not count().
    const double nmeas = result.observations();
    diff.nmeas = nmeas;
    diff.mean = result.mean() - expected;

    // Scale per component; a component that is identically zero is scaled
    // by the expected value, so that a nonzero one rejects.
    const column<real> var = result.var();
    const column<real> exp_abs = expected.cwiseAbs().template cast<real>();
    column<real> scale = (var + result.mean().cwiseAbs2()).cwiseSqrt();
    for (int i = 0; i != scale.rows(); ++i)
        if (scale[i] == 0)
            scale[i] = exp_abs[i];

    // Tolerances of the measurement, and the rounding of the accumulation,
    // of the expected value and of the subtraction.
    const double rounding = accumulation_error(result.count());
    tolerances<real> tol;
    tol.var = (atol + rtol * scale.array()).matrix();
    tol.diff = (atol + std::max(rtol, rounding) * scale.array()
                + 8 * eps * exp_abs.array()).matrix();
    tol.var_floor = rounding;

    const bool diagonal = !traits<Result>::HAVE_COV;
    const principal_axes<T> axes =
            whiten<T>(get_cov(result), diagonal, diff.mean, scale, tol);
    diff.mean = axes.diff;
    diff.var = axes.var;
    return diff;
}

/**
 * Difference of two independent results, for a test of equal means.
 *
 * The covariance of the difference of the means is S = C1/N1 + C2/N2 (Welch),
 * which does not assume equal variances: two runs usually differ in length,
 * update scheme and autocorrelation. The degrees of freedom are those of
 * Krishnamoorthy and Yu (2004), the affine-invariant form of Nel and van der
 * Merwe, which for one component is Welch-Satterthwaite:
 *
 *     nu = (r + r^2) / sum_k [tr(W_k^2) + tr(W_k)^2] / (N_k - 1),
 *     W_k = S^{-1/2} (C_k / N_k) S^{-1/2},
 *
 * with r the number of directions of S tested with their variance (see
 * whiten(), here with the scale sqrt((var_1 + mean_1^2)/N_1 + (var_2 +
 * mean_2^2)/N_2)). The result is returned as a one-sample difference with
 * nu + 1 observations, so that Hotelling's T^2 is referred to F(r, nu + 1 - r).
 * Each result has the tolerances of make_diff().
 */
template <typename Result1, typename Result2,
          typename T=joined_value_type<Result1, Result2>>
diff_stats<T> pool_var(const Result1 &r1, const Result2 &r2,
                       double rtol=default_rtol, double atol=0)
{
    if (r1.size() != r2.size())
        throw size_mismatch();

    typedef make_real_type<T> real;
    typedef typename eigen<T>::matrix matrix;
    const double obs1 = r1.observations();
    const double obs2 = r2.observations();

    const column<real> var1 = r1.var(), var2 = r2.var();
    const column<real> s1 = (var1 + r1.mean().cwiseAbs2()).cwiseSqrt();
    const column<real> s2 = (var2 + r2.mean().cwiseAbs2()).cwiseSqrt();
    const column<real> scale = (s1.cwiseAbs2() / obs1 + s2.cwiseAbs2() / obs2).cwiseSqrt();

    // Tolerances as in make_diff(), combined for the difference of the means
    // and for the entries of S (Cauchy-Schwarz bounds the rounding of the sum
    // by the larger one).
    const double err1 = accumulation_error(r1.count());
    const double err2 = accumulation_error(r2.count());
    const column<real> t1 = (atol + rtol * s1.array()).matrix();
    const column<real> t2 = (atol + rtol * s2.array()).matrix();
    tolerances<real> tol;
    tol.var = (t1.cwiseAbs2() / obs1 + t2.cwiseAbs2() / obs2).cwiseSqrt();
    tol.diff = (2 * atol + std::max(rtol, err1) * s1.array()
                + std::max(rtol, err2) * s2.array()).matrix();
    tol.var_floor = std::max(err1, err2);

    const matrix c1 = get_cov(r1) / obs1;
    const matrix c2 = get_cov(r2) / obs2;
    const matrix s = c1 + c2;
    const bool diagonal = !traits<Result1>::HAVE_COV && !traits<Result2>::HAVE_COV;
    const principal_axes<T> axes =
            whiten<T>(s, diagonal, column<T>(r1.mean() - r2.mean()), scale, tol);
    const matrix &v = axes.eigenvectors;
    const std::vector<int> &tested = axes.tested;
    diff_stats<T> diff;
    diff.mean = axes.diff;
    diff.var = axes.var;

    // Whitened covariances of the two means along the axes tested with their
    // variance
    const column<real> sinv = scale.unaryExpr(
                    [](real x) { return x == 0 ? real(1) : 1 / x; });
    double denom = 0;
    for (int k = 0; k != 2; ++k) {
        const matrix &ck = k == 0 ? c1 : c2;
        const matrix wk = v.adjoint() * sinv.asDiagonal() * ck * sinv.asDiagonal() * v;
        const double nk = k == 0 ? obs1 : obs2;
        double tr = 0, tr2 = 0;
        for (int i : tested) {
            tr += std::real(wk(i, i)) / diff.var[i];
            for (int j : tested)
                tr2 += std::norm(wk(i, j)) / (diff.var[i] * diff.var[j]);
        }
        denom += (tr2 + tr * tr) / (nk - 1);
    }
    const double r = tested.size();
    // Both results exact: no variance to estimate, the difference is
    // compared with the tolerance only.
    const double nu_ky = tested.empty() ? obs1 + obs2 - 2 : (r + r * r) / denom;

    diff.nmeas = nu_ky + 1;
    // t2_test expects per-observation variances, stderror^2 * nmeas
    diff.var *= diff.nmeas;
    return diff;
}

}}} /* namespace alps::alea::internal */
