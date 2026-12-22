// SPDX-License-Identifier: MIT
#include <alps/numeric/lapack.hpp>
#include <Eigen/Dense>
#include <cmath>
#include <stdexcept>

int main() {
    // Exercise the BLAS/LAPACK linkage of the installed SDK through the ALPS wrappers.
    Eigen::MatrixXd a(2, 2), square(2, 2);
    a << 3., 1.,
         1., 2.;
    alps::numeric::lapack::gemm('N', 'N', 2, 2, 2, 1., a.data(), 2, a.data(), 2, 0., square.data(), 2);
    if (!(std::abs(square(0, 0) - 10.) < 1e-12)
        || !(std::abs(square(0, 1) - 5.) < 1e-12)
        || !(std::abs(square(1, 0) - 5.) < 1e-12)
        || !(std::abs(square(1, 1) - 5.) < 1e-12))
        throw std::runtime_error("Installed SDK matrix multiplication failed");
    // eigenvalues of [[3,1],[1,2]]: (5 -+ sqrt(5)) / 2
    double eigenvalues[2];
    alps::numeric::lapack::eigh('N', 'U', 2, a.data(), 2, eigenvalues);
    if (!(std::abs(eigenvalues[0] - (5. - std::sqrt(5.)) / 2.) < 1e-12)
        || !(std::abs(eigenvalues[1] - (5. + std::sqrt(5.)) / 2.) < 1e-12))
        throw std::runtime_error("Installed SDK eigenvalue solver failed");
}
