# Tests of opendf

All tests are deterministic and take about 30 s together (`ctest -R opendf_tests`, one process per test). There are
no Monte Carlo runs among them: the `ctaux` files are written by the tests, from the exact
two-particle Green's function of the Hubbard atom.

In builds with MPI, `opendf_mpi_tests` runs `opendf` with 2, 3 and 5 processes. Its results must be those of the
serial program bit for bit, so there is no tolerance.

`test_opendf_run.py` tests the script `opendf_run` with stand-ins for the programs (`python -m pytest
src/apps/dmft/opendf/tests`, 10 s, no build needed).

## Why the tolerances are what they are

"Deviation" is the largest one found with GCC 11 on x86-64, Release. It shows how much room a
tolerance leaves for other compilers, and below what size an error would go unnoticed.

| Compared with | Tolerance | Deviation | What sets it |
|---|---|---|---|
| U = 0: exact G(k, iω) on all lattices | 1e-12 | 7e-14 | Rounding. The quantities are of order 1. |
| U = 0: exact lattice bubble, summed over all frequencies | 1e-9 | 1.3e-10 | The sum is explicit up to 20 times the largest energy; the rest is a high-frequency expansion, whose first missing term is of this size. |
| First and second order in U: explicit sums | relative 1e-3 | 3e-7 and 1e-6 | The next order of the same parity, U² = 1e-4 relative. A missing factor ½ or a missing frequency is 50 % or several percent. |
| Hartree term of the lattice, without Matsubara sums | relative 1e-3 | 4e-4 | The finite frequency box. It is the only error here; the weight ½ of the original program gives 0.5. |
| Ladder of a constant vertex, closed form | relative 1e-10 | 2e-11 | Rounding, enlarged because Σ_d is computed as 1/G_d0 − 1/G_d, the difference of nearly equal numbers. |
| Bethe–Salpeter equation by iteration | 1e-7, 1e-6 | 4e-9, 3e-9 | The iteration stops at a change of 1e-8. |
| Crossing symmetry of the atomic vertex | relative 1e-12 | 1e-15 | Rounding. |
| Vertex from the exact G4 of the atom | relative 1e-8 | 1e-14 | Rounding of the subtraction of the disconnected parts, divided by four small legs. |
| Saved susceptibilities, interacting: explicit sums and the ladder equation | 1e-9 | 5e-16 | Rounding, for the vertex parts and the bubble on the grid. |
| The same close to the instability (eigenvalue above 0.95) | relative 1e-9 | 5e-15 | Rounding. The series cut off after 100 steps is wrong by several percent. |
| The same with the bubble over all frequencies | 1e-6 | 4e-8 | The program extrapolates the self-energy beyond the grid; the reference has the exact one of the atom. The wrong extrapolation (no U² term) gives 1e-5. |
| Saved Σ: G = 1/(iω + μ − ε − Σ), Δ of the next step | 1e-11, 1e-12 | 7e-16, 9e-17 | Rounding. |
| Saved Σ: sum of the fluctuation diagnostics | 1e-9 | 2e-11 | The residual of the dual fermion iterations, here 1e-12. |
| Susceptibilities where the bare dual Green's function vanishes | relative 1e-5 | 6e-15 | They are compared with those for Δ = 1e-7 i, which differ from them in second order. |
| Automatic against fixed mixing, and different starts: dual Green's function | relative 1e-6 | 3e-8 | The residual at which the iterations stop, 1e-10, enlarged by the slow convergence. |
| Files written and read back | 1e-12 to 1e-14 | 2e-14 | Rounding. |

The acceptance limits of the program itself, such as 1e-10 between the G of a `sim.h5` and its
Greens file, are explained where they are used in `src/ctaux_input.cpp`.
