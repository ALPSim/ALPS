//BLAS headers for accessing BLAS from C++.
//Emanuel Gull, 2006 - 2007.
//gull@itp.phys.ethz.ch
// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

#pragma once
#include<complex>
#include <alps/numeric/lapack_declarations.hpp>
//function declaration for BLAS functions
// BLAS and LAPACK are declared once for all of ALPS; the solver refers to them
// through its namespaces.
namespace blas{
using ::ddot_;
using ::dcopy_;
using ::dswap_;
using ::dgemv_;
using ::dger_;
}

namespace lapack{
using ::dgesv_;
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
