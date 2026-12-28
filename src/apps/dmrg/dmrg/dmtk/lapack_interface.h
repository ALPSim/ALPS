/*****************************************************************************
*
* ALPS Project Applications
*
* Copyright (C) 2006 -2010 by Adrian Feiguin <afeiguin@uwyo.edu>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#ifndef __DMTK_LAPACK_INTERFACE_H__
#define __DMTK_LAPACK_INTERFACE_H__

#include <complex>

#include <alps/numeric/lapack_declarations.hpp>

// dmtk calls BLAS and LAPACK with Fortran-style reference arguments. These
// overloads forward to the routines as ALPS declares them, by address.

inline void zheev_(const char &jobz, const char &uplo, const int &n,
                   std::complex<double> *a, const int &lda, double *w,
                   std::complex<double> *work, const int &lwork, double *rwork, int &info)
{ zheev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, rwork, &info); }

inline void ssyev_(const char &jobz, const char &uplo, const int &n, float *a, const int &lda,
                   float *w, float *work, const int &lwork, int &info)
{ ssyev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info); }

inline void dsyev_(const char &jobz, const char &uplo, const int &n, double *a, const int &lda,
                   double *w, double *work, const int &lwork, int &info)
{ dsyev_(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info); }

inline void dstevd_(const char &jobz, const int &n, double *d, double *e, double *z,
                    const int &ldz, double *work, const int &lwork, int *iwork,
                    const int &liwork, int &info)
{ dstevd_(&jobz, &n, d, e, z, &ldz, work, &lwork, iwork, &liwork, &info); }

inline double ddot_(const int &n, const double *x, const int &incx,
                    const double *y, const int &incy)
{ return ddot_(&n, x, &incx, y, &incy); }

inline void dcopy_(const int &n, const double *x, const int &incx, double *y, const int &incy)
{ dcopy_(&n, x, &incx, y, &incy); }

inline void zcopy_(const int &n, const std::complex<double> *x, const int &incx,
                   std::complex<double> *y, const int &incy)
{ zcopy_(&n, x, &incx, y, &incy); }

inline void dgemv_(const char &trans, const int &m, const int &n, const double &alpha,
                   const double *a, const int &lda, const double *x, const int &incx,
                   const double &beta, double *y, const int &incy)
{ dgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy); }

inline void zgemv_(const char &trans, const int &m, const int &n,
                   const std::complex<double> &alpha, const std::complex<double> *a,
                   const int &lda, const std::complex<double> *x, const int &incx,
                   const std::complex<double> &beta, std::complex<double> *y, const int &incy)
{ zgemv_(&trans, &m, &n, &alpha, a, &lda, x, &incx, &beta, y, &incy); }

inline void dgemm_(const char &transa, const char &transb, const int &m, const int &n,
                   const int &k, const double &alpha, const double *a, const int &lda,
                   const double *b, const int &ldb, const double &beta, double *c,
                   const int &ldc)
{ dgemm_(&transa, &transb, &m, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c, &ldc); }

inline void zgemm_(const char &transa, const char &transb, const int &m, const int &n,
                   const int &k, const std::complex<double> &alpha,
                   const std::complex<double> *a, const int &lda,
                   const std::complex<double> *b, const int &ldb,
                   const std::complex<double> &beta, std::complex<double> *c, const int &ldc)
{ zgemm_(&transa, &transb, &m, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c, &ldc); }

inline void daxpy_(const int &n, const double &alpha, const double *x, const int &incx,
                   double *y, const int &incy)
{ daxpy_(&n, &alpha, x, &incx, y, &incy); }

#endif // __DMTK_LAPACK_INTERFACE_H__
