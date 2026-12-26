/*****************************************************************************
 *
 * ALPS DMFT Project: BLAS compatibility headers
 *
 * Copyright (C) 2006-2026 by Emanuel Gull
 *
 * BLAS and LAPACK function declarations.
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/
#ifndef CTAUX_BLASHEADER_H
#define CTAUX_BLASHEADER_H
#include<complex>
#include <alps/numeric/lapack_declarations.hpp>
//function declaration for BLAS functions
// BLAS and LAPACK are declared once for all of ALPS; the solver refers to them
// through its namespaces.
namespace ctaux_blas{
using ::idamax_;
using ::izamax_;
using ::ddot_;
using ::dcopy_;
using ::dswap_;
using ::dscal_;
using ::daxpy_;
using ::dgemv_;
using ::dger_;
using ::dgemm_;
using ::zgemm_;
}

namespace ctaux_lapack{
using ::dgesv_;
using ::zgesv_;
using ::dsyev_;
}
namespace vecLib{
extern "C" void vvexp(double * /* y */,const double * /* x */,const int * /* n */);
}
namespace acml{
extern "C" void vrda_exp(const int, double *, const double *);
}
namespace mkl{
extern "C" void vdExp(const int, const double *, double *);
extern "C" void vfExp(const int, const float *, float *);
extern "C" void vzmul_(const int*, const std::complex<double>*, const std::complex<double> *, std::complex<double> *);
}
#endif // CTAUX_BLASHEADER_H
