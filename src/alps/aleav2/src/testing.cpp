/*
 * Copyright (C) 1998-2018 ALPS Collaboration. See COPYRIGHT.TXT
 * All rights reserved. Use is subject to license terms. See LICENSE.TXT
 */

#include <alps/alea/testing.hpp>

namespace alps { namespace alea {

template <typename T>
t2_result t2_test(const column<T> &diff,
                  const column<typename make_real<T>::type> &var,
                  double nmeas, size_t pools, double atol)
{
    if (diff.rows() != var.rows())
        throw std::invalid_argument("Size mismatch between diff and var");
    if (pools != 1 && pools != 2)
        throw std::invalid_argument("Pools must be 1 or 2");
    if (nmeas <= 0)
        throw std::invalid_argument("Must have at least 1 measurement");

    if ((var.array() < -atol).any())
        throw std::invalid_argument("Variances must be positive");

    // remove data points where both the variance and difference are zero
    // within atol while propagating intrinsic NaNs. Exact components are
    // handled before, where their scale is known (internal::whiten()).
    double t2 = 0;
    size_t nsize = 0;
    for (int i = 0; i != diff.rows(); ++i) {
        if (std::abs(var[i]) <= atol && std::norm(diff[i]) <= atol)
            continue;

        t2 += std::norm(diff[i]) / var[i];
        ++nsize;
    }
    t2 *= nmeas;

    // nothing left to test: the results agree
    if (nsize == 0)
        return t2_result(0, 0, nmeas);

    // compute degrees of freedom.
    double dof = nmeas - nsize;
    if (dof <= pools)
        return t2_result(NAN, nsize, dof);

    // normalize T2 score to match F distribution
    double score = dof/(nsize * (nmeas - pools)) * t2;

    return t2_result(score, nsize, dof);
}

namespace internal {

double welch_reliable_to(double min_obs)
{
    // from simulations; see testing.hpp
    if (!std::isfinite(min_obs)) return 0;
    if (min_obs >= 7) return 1e-4;
    if (min_obs >= 4) return 1e-3;
    if (min_obs >= 3) return 1e-2;
    return 1;
}

t2_result component_test(const component_stats &c, double min_obs)
{
    const int p = c.z2.rows();
    const double reliable_to = std::min(1.0, p * welch_reliable_to(min_obs));
    if (p == 0)
        return t2_result(0, 0, 1);              // nothing to test
    if (c.complex_data)
        return t2_result::bonferroni(NAN, p, reliable_to);

    double pmin = 1;
    for (int i = 0; i != p; ++i) {
        // two-sided t-test (F(1, nu)); chi^2 with one dof for a known variance
        const double pi = std::isinf(c.nu[i])
                ? std::erfc(std::sqrt(c.z2[i] / 2))
                : fisher_f_distribution(1, c.nu[i]).ccdf(c.z2[i]);
        if (std::isnan(pi))
            return t2_result::bonferroni(NAN, p, reliable_to);
        pmin = std::min(pmin, pi);
    }
    return t2_result::bonferroni(pmin, p, reliable_to);
}

} // namespace internal

template t2_result t2_test(const column<double> &diff, const column<double> &var,
                           double nmeas, size_t pools, double atol);
template t2_result t2_test(const column<std::complex<double>> &diff,
                           const column<double> &var, double nmeas, size_t pools,
                           double atol);

}} /* namespace alps::alea */

