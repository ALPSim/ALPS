// SPDX-License-Identifier: MIT
#include <gtest/gtest.h>
#include <alps/config.h>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <stdexcept>

extern "C" {
void ilaver_(void*, void*, void*);
void dgesv_(const int*, const int*, double*,
                      const int*, int*, double*,
                      const int*, int*);
void dgemm_(const char*, const char*, const int*,
                      const int*, const int*, const double*,
                      const double*, const int*, const double*,
                      const int*, const double*, double*, const int*);
void spotrf_(const char*, const int*, float*,
                       const int*, int*);
}

TEST(NumericalProvider, IntegerABIAndKnownSolutions) {
    // ILAVER only writes integers. Oversized, aligned buffers safely detect both
    // 32- and 64-bit providers before any routine can misread a dimension.
    alignas(std::int64_t) std::array<unsigned char, 8> major, minor, patch;
    major.fill(0xff); minor.fill(0xff); patch.fill(0xff);
    ilaver_(major.data(), minor.data(), patch.data());
    for (const auto& bytes : {major, minor, patch}) {
        int value;
        std::memcpy(&value, bytes.data(), sizeof(value));
        ASSERT_GE(value, 0);
        ASSERT_LE(value, 1000) << "LAPACK integer ABI differs from ALPS";
        for (std::size_t i = sizeof(value); i < bytes.size(); ++i)
            ASSERT_EQ(bytes[i], 0xff) << "LAPACK integer writes exceed the ALPS integer ABI";
    }

    const int n = 2, nrhs = 1;
    double a[] = {3., 1., 1., 2.}; // column-major, symmetric positive definite
    double b[] = {9., 8.};
    int pivot[2] = {}, info = -1;
    dgesv_(&n, &nrhs, a, &n, pivot, b, &n, &info);
    ASSERT_EQ(info, 0);
    EXPECT_NEAR(b[0], 2., 1e-12);
    EXPECT_NEAR(b[1], 3., 1e-12);

    const double matrix[] = {3., 1., 1., 2.}, one = 1., zero = 0.;
    double result[2] = {};
    const char normal = 'N';
    dgemm_(&normal, &normal, &n, &nrhs, &n, &one,
                     matrix, &n, b, &n, &zero, result, &n);
    EXPECT_NEAR(result[0], 9., 1e-12);
    EXPECT_NEAR(result[1], 8., 1e-12);

    // A mixed f2c/native BLAS ABI can return success but the wrong factor:
    // CLAPACK expects SDOT to return double; native BLAS returns float.
    // For A = [[4,2],[2,3]], L must be [[2,0],[1,sqrt(2)]].
    float cholesky[] = {4.f, 2.f, 2.f, 3.f};
    const char lower = 'L';
    spotrf_(&lower, &n, cholesky, &n, &info);
    ASSERT_EQ(info, 0);
    EXPECT_NEAR(cholesky[0], 2.f, 1e-6f);
    EXPECT_NEAR(cholesky[1], 1.f, 1e-6f);
    EXPECT_NEAR(cholesky[3], std::sqrt(2.f), 1e-6f);
}
