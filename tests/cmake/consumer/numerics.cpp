// SPDX-License-Identifier: MIT
#include <alps/numeric/diagonal_matrix.hpp>
#include <alps/numeric/matrix.hpp>
#include <alps/numeric/lapack.hpp>
#include <alps/numeric/matrix/gemm.hpp>
#include <cmath>
#include <stdexcept>

int main() {
    // Exercise the installed adapters and BLAS/LAPACK linkage through ALPS APIs.
    alps::numeric::matrix<double> a(2, 2), square(2, 2);
    a(0, 0) = 3.; a(0, 1) = 1.;
    a(1, 0) = 1.; a(1, 1) = 2.;
    alps::numeric::gemm(a, a, square);
    if (!(std::abs(square(0, 0) - 10.) < 1e-12)
        || !(std::abs(square(0, 1) - 5.) < 1e-12)
        || !(std::abs(square(1, 0) - 5.) < 1e-12)
        || !(std::abs(square(1, 1) - 5.) < 1e-12))
        throw std::runtime_error("Installed SDK matrix multiplication failed");
    // eigenvalues of [[3,1],[1,2]]: (5 -+ sqrt(5)) / 2
    double eigenvalues[2];
    alps::numeric::lapack::eigh('N', 'U', 2, &a(0, 0), int(a.stride2()), eigenvalues);
    if (!(std::abs(eigenvalues[0] - (5. - std::sqrt(5.)) / 2.) < 1e-12)
        || !(std::abs(eigenvalues[1] - (5. + std::sqrt(5.)) / 2.) < 1e-12))
        throw std::runtime_error("Installed SDK eigenvalue solver failed");
}
