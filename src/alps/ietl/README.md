# IETL: Iterative Eigensolver Template Library

Header-only solvers for a few eigenvalues and eigenvectors of large matrices. They
need only a product of the matrix with a vector, `ietl::mult(matrix, x, y)`,
declared before the solver header is included. The
[tutorials](../../../tutorials/ietl/README.md) show how to use them.

| Header | Solver | Matrix |
| --- | --- | --- |
| `ietl/power.h` | power method | any with one dominant eigenvalue |
| `ietl/inverse.h`, `ietl/rayleigh.h` | inverse and Rayleigh quotient iteration | Hermitian |
| `ietl/lanczos.h` | Lanczos without reorthogonalization | Hermitian |
| `ietl/bandlanczos.h` | band Lanczos, for degenerate levels | Hermitian |
| `ietl/jd.h` | Jacobi-Davidson, also for interior levels | Hermitian |
| `ietl/simple_arnoldi.h` | Arnoldi, largest real part | any |
| `ietl/cg.h`, `ietl/gmres.h`, `ietl/bicgstabl.h` | linear solvers | positive definite, any, any |

Include `ietl/interface/eigen.h` first: it supplies the vector operations for
Eigen vectors.

IETL was written by Prakash Dayal, Matthias Troyer and others at ETH Zurich and
released separately until version 2.2; the file headers name the authors of each
part. The method of `lanczos.h` is described in J. Cullum and R. A. Willoughby,
*Lanczos Algorithms for Large Symmetric Eigenvalue Computations* (Birkhäuser, 1985).
