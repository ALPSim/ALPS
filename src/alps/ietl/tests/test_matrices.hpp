// SPDX-License-Identifier: MIT

// Matrices with a known spectrum, and the checks the solver tests share.
#ifndef ALPS_IETL_TESTS_TEST_MATRICES_HPP
#define ALPS_IETL_TESTS_TEST_MATRICES_HPP

#include <gtest/gtest.h>

#include <ietl/interface/eigen.h>
#include <ietl/vectorspace.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <random>
#include <type_traits>
#include <vector>

namespace ietl_test {

template <class T> using matrix = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;
template <class T> using vector = Eigen::Matrix<T, Eigen::Dynamic, 1>;
template <class T> using space = ietl::vectorspace<vector<T>>;

template <class T> struct is_complex : std::false_type {};
template <class T> struct is_complex<std::complex<T>> : std::true_type {};

// Copyable generator: IETL passes generators by value and replays them.
template <class T>
class generator {
public:
    explicit generator(unsigned seed = 1) : engine_(seed) {}
    T operator()()
    {
        std::uniform_real_distribution<double> uniform(-1., 1.);
        if constexpr (is_complex<T>::value) {
            const double re = uniform(engine_);
            return T(re, uniform(engine_));
        } else
            return uniform(engine_);
    }
private:
    std::mt19937 engine_;
};

template <class T>
vector<T> random_vector(std::size_t n, unsigned seed)
{
    vector<T> v(n);
    generator<T> gen(seed);
    for (std::size_t i = 0; i < n; ++i)
        v(i) = gen();
    return v;
}

// Q diag(spectrum) Q^H with a dense unitary Q, a product of Householder
// reflections: Hermitian, with exactly the given eigenvalues.
template <class T>
matrix<T> with_spectrum(std::vector<double> const& spectrum, unsigned seed = 11)
{
    const std::size_t n = spectrum.size();
    matrix<T> a = matrix<T>::Zero(n, n);
    for (std::size_t i = 0; i < n; ++i)
        a(i, i) = spectrum[i];
    for (unsigned k = 0; k < 4; ++k) {
        vector<T> w = random_vector<T>(n, seed + k);
        w /= w.norm();
        const matrix<T> h = matrix<T>::Identity(n, n) - 2. * w * w.adjoint();
        const matrix<T> ha = h * a;
        a = ha * h;
    }
    const matrix<T> adjoint = a.adjoint();
    return 0.5 * (a + adjoint);
}

// `low` levels below a band of `bulk` evenly spaced levels in [0,1].
inline std::vector<double> levels_below_band(std::vector<double> low, int bulk)
{
    for (int i = 0; i < bulk; ++i)
        low.push_back(double(i) / (bulk - 1));
    return low;
}

template <class T>
double residual(matrix<T> const& a, double lambda, vector<T> const& x)
{
    return (a * x - lambda * x).norm();
}

} // namespace ietl_test

#endif
