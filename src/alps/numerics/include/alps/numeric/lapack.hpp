/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#ifndef ALPS_NUMERIC_LAPACK_HPP
#define ALPS_NUMERIC_LAPACK_HPP

// The BLAS and LAPACK routines that ALPS calls directly. Everything else in
// ALPS uses Eigen. These stay because they cost n^3 operations on matrices
// that can get large, where an optimized BLAS/LAPACK is several times faster
// than Eigen built without CPU-specific compiler flags:
//   gemm          matrix-matrix product
//   syevd, heevd  all eigenvalues, optionally eigenvectors, of a real symmetric
//                 or complex Hermitian matrix (divide and conquer)
//   syev, heev    the same with the QR algorithm: slower, but nearly without
//                 workspace, for matrices that leave no room for syevd's
//   eigh          syevd or heevd, falling back to syev or heev
//
// The Fortran routines themselves are declared in lapack_declarations.hpp.

#include <complex>
#include <cstddef>
#include <iostream>
#include <limits>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>

#include <alps/numeric/lapack_declarations.hpp>

namespace alps {
namespace numeric {
namespace lapack {

/// A size as a BLAS/LAPACK integer. Throws if it does not fit.
inline int to_int(std::size_t n)
{
    if (n > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::overflow_error("matrix dimension " + std::to_string(n)
                                  + " exceeds the 32-bit integers of BLAS/LAPACK");
    return static_cast<int>(n);
}

/// C = alpha * op(A) * op(B) + beta * C, where op(X) is X ('N') or its
/// transpose ('T'). C is m x n, op(A) is m x k and op(B) is k x n; all are
/// stored column by column with the given leading dimensions.
#define ALPS_NUMERIC_LAPACK_GEMM(T, NAME)                                                         \
    inline void gemm(char transa, char transb, int m, int n, int k, T alpha, const T* a, int lda, \
                     const T* b, int ldb, T beta, T* c, int ldc)                                  \
    {                                                                                             \
        NAME(&transa, &transb, &m, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c, &ldc);             \
    }
ALPS_NUMERIC_LAPACK_GEMM(float, sgemm_)
ALPS_NUMERIC_LAPACK_GEMM(double, dgemm_)
ALPS_NUMERIC_LAPACK_GEMM(std::complex<float>, cgemm_)
ALPS_NUMERIC_LAPACK_GEMM(std::complex<double>, zgemm_)
#undef ALPS_NUMERIC_LAPACK_GEMM

namespace detail {
    // A workspace size reported by a LAPACK query. Sizes beyond the range of
    // the LP64 interface throw std::length_error, as an oversized std::vector does.
    inline int workspace_size(const char* routine, double size)
    {
        if (!(size <= static_cast<double>(std::numeric_limits<int>::max())))
            throw std::length_error(std::string("LAPACK ") + routine
                + ": the workspace exceeds the 32-bit integer range");
        return size < 1 ? 1 : static_cast<int>(size);
    }

    inline void check_info(const char* routine, int info)
    {
        if (info < 0)
            throw std::invalid_argument(std::string("LAPACK ") + routine + ": argument "
                                        + std::to_string(-info) + " is invalid");
        if (info > 0)
            throw std::runtime_error(std::string("LAPACK ") + routine
                                     + " did not converge (info = " + std::to_string(info) + ")");
    }
} // namespace detail

/// Eigenvalues of the real symmetric n x n matrix a, in ascending order in w
/// (n numbers). uplo ('U' or 'L') names the triangle of a that is read. With
/// jobz = 'V' the columns of a are the orthonormal eigenvectors on return; with
/// 'N' the contents of a are destroyed. Throws if LAPACK reports a failure.
/// With eigenvectors the workspace is about 2 n^2 numbers besides the matrix.
inline void syevd(char jobz, char uplo, int n, double* a, int lda, double* w)
{
    int info = 0, lwork = -1, liwork = -1, iwork_size = 0;
    double work_size = 0;
    if (jobz != 'N')  // 1 + 6n + 2n^2 numbers; LAPACK itself computes this in 32 bits
        detail::workspace_size("dsyevd", 1. + 6. * n + 2. * n * n);
    dsyevd_(&jobz, &uplo, &n, a, &lda, w, &work_size, &lwork, &iwork_size, &liwork, &info);
    detail::check_info("dsyevd", info);
    lwork = detail::workspace_size("dsyevd", work_size);
    liwork = iwork_size;
    std::vector<double> work(lwork > 1 ? lwork : 1);
    std::vector<int> iwork(liwork > 1 ? liwork : 1);
    dsyevd_(&jobz, &uplo, &n, a, &lda, w, work.data(), &lwork, iwork.data(), &liwork, &info);
    detail::check_info("dsyevd", info);
}

/// As syevd, for a complex Hermitian matrix.
inline void heevd(char jobz, char uplo, int n, std::complex<double>* a, int lda, double* w)
{
    int info = 0, lwork = -1, lrwork = -1, liwork = -1, iwork_size = 0;
    std::complex<double> work_size = 0;
    double rwork_size = 0;
    if (jobz != 'N')  // 1 + 5n + 2n^2 real numbers; LAPACK itself computes this in 32 bits
        detail::workspace_size("zheevd", 1. + 5. * n + 2. * n * n);
    zheevd_(&jobz, &uplo, &n, a, &lda, w, &work_size, &lwork, &rwork_size, &lrwork, &iwork_size,
            &liwork, &info);
    detail::check_info("zheevd", info);
    lwork = detail::workspace_size("zheevd", work_size.real());
    lrwork = detail::workspace_size("zheevd", rwork_size);
    liwork = iwork_size;
    std::vector<std::complex<double>> work(lwork > 1 ? lwork : 1);
    std::vector<double> rwork(lrwork > 1 ? lrwork : 1);
    std::vector<int> iwork(liwork > 1 ? liwork : 1);
    zheevd_(&jobz, &uplo, &n, a, &lda, w, work.data(), &lwork, rwork.data(), &lrwork,
            iwork.data(), &liwork, &info);
    detail::check_info("zheevd", info);
}

/// As syevd, with the QR algorithm. The workspace is a few times n numbers.
inline void syev(char jobz, char uplo, int n, double* a, int lda, double* w)
{
    int info = 0, lwork = -1;
    double work_size = 0;
    dsyev_(&jobz, &uplo, &n, a, &lda, w, &work_size, &lwork, &info);
    detail::check_info("dsyev", info);
    lwork = detail::workspace_size("dsyev", work_size);
    std::vector<double> work(lwork > 1 ? lwork : 1);
    dsyev_(&jobz, &uplo, &n, a, &lda, w, work.data(), &lwork, &info);
    detail::check_info("dsyev", info);
}

/// As heevd, with the QR algorithm. The workspace is a few times n numbers.
inline void heev(char jobz, char uplo, int n, std::complex<double>* a, int lda, double* w)
{
    int info = 0, lwork = -1;
    std::complex<double> work_size = 0;
    std::vector<double> rwork(n > 1 ? 3 * static_cast<std::size_t>(n) - 2 : 1);
    zheev_(&jobz, &uplo, &n, a, &lda, w, &work_size, &lwork, rwork.data(), &info);
    detail::check_info("zheev", info);
    lwork = detail::workspace_size("zheev", work_size.real());
    std::vector<std::complex<double>> work(lwork > 1 ? lwork : 1);
    zheev_(&jobz, &uplo, &n, a, &lda, w, work.data(), &lwork, rwork.data(), &info);
    detail::check_info("zheev", info);
}

namespace detail {
inline void note_fallback(int n)
{
    std::cerr << "Note: no workspace for the divide-and-conquer eigensolver for " << n
              << " states; using the slower QR routine (syev/heev) instead.\n";
}
} // namespace detail

// All eigenvalues, and with jobz = 'V' all eigenvectors, of a real symmetric
// or complex Hermitian matrix, with the arguments of syevd and heevd. The
// divide-and-conquer solver is several times faster than the QR solver, but
// with eigenvectors it needs about twice the memory of the matrix as
// workspace. If that cannot be allocated, or exceeds LAPACK's 32-bit sizes
// (beyond about 32000 rows), the QR solver does the job, with a note on
// stderr. The matrix is untouched until the workspace exists.
inline void eigh(char jobz, char uplo, int n, double* a, int lda, double* w)
{
    try {
        syevd(jobz, uplo, n, a, lda, w);
        return;
    } catch (std::bad_alloc const&) {
    } catch (std::length_error const&) {
    }
    detail::note_fallback(n);
    syev(jobz, uplo, n, a, lda, w);
}

inline void eigh(char jobz, char uplo, int n, std::complex<double>* a, int lda, double* w)
{
    try {
        heevd(jobz, uplo, n, a, lda, w);
        return;
    } catch (std::bad_alloc const&) {
    } catch (std::length_error const&) {
    }
    detail::note_fallback(n);
    heev(jobz, uplo, n, a, lda, w);
}

} // namespace lapack
} // namespace numeric
} // namespace alps

#endif // ALPS_NUMERIC_LAPACK_HPP
