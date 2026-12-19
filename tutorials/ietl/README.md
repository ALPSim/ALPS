# IETL tutorials

Eight programs that compute eigenvalues with the Iterative Eigensolver Template
Library (IETL). The text is on the
[website](https://alps.comp-phys.org/tutorials/ietl/).

| Tutorial | Program | Physics | Method |
| --- | --- | --- | --- |
| IETL-01 | `ising_strip` | 2D Ising model, transfer matrix | power method |
| IETL-02 | `heisenberg_levels` | Heisenberg chain, spin gap | Lanczos |
| IETL-03 | `ghosts` | ghosts and degenerate levels | Lanczos, band Lanczos |
| IETL-04 | `correlations` | spin correlations | Lanczos eigenvectors |
| IETL-05 | `fock_darwin` | quantum dot in a magnetic field | Lanczos, complex matrix |
| IETL-06 | `anderson` | localized states | inverse and Rayleigh iteration |
| IETL-07 | `bose_hubbard` | Mott gap, Hubbard bands | Jacobi-Davidson |
| IETL-08 | `tasep` | exclusion processes | Arnoldi |

With an installed ALPS SDK:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=/path/to/alps
cmake --build build
export OPENBLAS_NUM_THREADS=1   # the LAPACK problems are small: threads slow them down
build/ising_strip
python plot.py build            # figures of IETL-01, 04, 05 and 08
```
