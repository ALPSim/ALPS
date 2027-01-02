# opendf

**opendf** solves the single-band Hubbard model on a lattice in the ladder dual fermion approximation
([Rubtsov et al.](https://doi.org/10.1103/PhysRevB.77.033101),
[Hafermann et al.](https://doi.org/10.1103/PhysRevLett.102.206401)), in the paramagnetic phase. It starts from the solution of
an impurity problem, usually a converged DMFT solution, and returns momentum-dependent self-energies, Green's functions and
susceptibilities.

Read the [reference page](https://alps.comp-phys.org/documentation/methods/dmft/opendf/) and the tutorial
[DMFT-10](https://alps.comp-phys.org/tutorials/dmft/dmft10/), which also give the normalization of the susceptibilities.
This file is for developers, and for running `opendf` on its own.

Please cite A. E. Antipov, J. P. F. LeBlanc and E. Gull, Physics Procedia **68**, 43 (2015),
[doi:10.1016/j.phpro.2015.07.107](https://doi.org/10.1016/j.phpro.2015.07.107).

## Building

`opendf` and `opendf_atomic` are built with the ALPS applications when CMake finds Eigen 3 and FFTW 3; without one of them they
are skipped. `opendf` uses MPI in builds with `ALPS_ENABLE_MPI=ON`. The impurity solver [`ctaux`](../ctaux/README.md) is built
only with `ALPS_ENABLE_NFFT=ON`. Tests: [tests/README.md](tests/README.md).

## `opendf_run`

`opendf_run` ([source](scripts/opendf_run)) runs the whole calculation from one parameter file:

```sh
opendf_run params.ini
```

It is a script without physics of its own: it runs `dca` with `ctaux` to converge DMFT (`dmft/`), then one longer iteration that
measures the two-particle Green's function (`vertex/`), and then the ALPS `opendf` code on that result (`df/`). `opendf_run --help`
lists the parameters. Each directory keeps its parameter file, log and command (`command.sh`). Not installed on Windows.

The parameters of the dual fermion iterations can stand in the same file, or on the command line, for the whole calculation or with
`--stage=df` for the last step alone. `opendf_run` passes them on to `opendf`, which has the same names and defaults:

| Parameter | Default | Meaning |
|---|---|---|
| `df_sc_mix` | 0.5 | mixing at the start: the share of the new dual Green's function in each iteration, above 0 and at most 1 |
| `update_df_mixing` | true | reduce the mixing automatically when the iterations cycle, and start them again; `false` keeps `df_sc_mix` |

Several `opendf_run` with `processes` above 1 side by side on one computer can slow each other down, because each `mpirun` may
bind its processes to the same cores; with Open MPI, `launcher = mpirun --bind-to none` avoids that.

## `opendf` on its own

To try it without a DMFT calculation, use the Hubbard atom. Its warning is expected:

```sh
opendf_atomic --U=4 --beta=1 --nbosonic=3 --output=atomic.h5
opendf --lattice=square --input=atomic.h5 --inp_section=atomic --output=df.h5
```

For another lattice, give `opendf_atomic` its dimension and hopping (`--dim`, `--t`), or the susceptibilities can even be negative.

`opendf --help` lists all options. They are written `--name=value`, or `name = value` in a parameter file (`opendf params.ini`).

- `lattice` is the only option without a default: `cubic1d`, `cubic2d` (= `square`), `cubic3d`, `cubic4d`, `square_nnn` (`tp` on
  both diagonals) or `triangular` (`tp` on one diagonal). The dispersion is e(k) = -2t Σ cos(k_i), plus the `tp` terms.
- `kpts` must be the k-mesh of the DMFT calculation. Its default is 16, not the 32 of `opendf_run`.
- `df_sc_iter=0` makes no dual fermion iteration: Σ and the susceptibilities are those of DMFT, for comparison. It is reported
  as not converged.
- `df_sc_iter=1` makes one full step only with `df_sc_mix=1`; with the default 0.5 it is half a step.
- `resume` continues a run that ended without convergence, not one that was killed. If the ladder diverged on the way, such a run
  is refused (exit code 2, see below); `allow_bs_divergence=1` is needed to save and resume it.
- At low temperature the iterations may cycle, or pass through a diverging ladder, before they converge. The default
  `df_sc_mix=0.5` then usually needs fewer iterations than 1. If it still takes long, try 0.2. At high temperature 1 is
  faster, with the same result: 4 iterations instead of 14 in the tutorial. At low temperature, also repeat the
  calculation with a finer `kpts`: at U/t = 2, BETA = 14 and half filling, Im Σ(iω₀) at (π/2, π/2) is -0.061 with 32 and -0.052 with 80.

`mpirun -n 8 opendf params.ini` gives the results of the serial run bit for bit, and pays when that takes more than about ten
seconds. The work is divided over pairs of a bosonic frequency and a symmetry class of q (153 classes for 32×32 on the square
lattice), so the processes can outnumber the bosonic frequencies. Start-up and file access are not divided. 64×64 k-points with 32
positive fermionic and 5 bosonic frequencies took 63 s on one core and 9.2 s on eight (AMD Ryzen 7 5800X, `df_sc_mix=1`), with 71 MB
per process.
Without `ALPS_ENABLE_MPI`, `mpirun` starts independent copies that all write the same file.

## Input from another solver

One HDF5 group (`inp_section`, default `dmft`) with, for the paramagnetic solution:

| Dataset | Content |
|---|---|
| `gw0`, `gw1` | impurity Green's function g(iω) for spin up and down (must be equal) |
| `delta0`, `delta1` | hybridization function Δ(iω) |
| `F00`, `F01` | full (reducible) impurity vertex F(Ω, ν, ν′) for ↑↑↑↑ and ↑↑↓↓, with amputated legs |

Each object is stored as `<name>/data` (complex numbers as a trailing dimension of 2 with the attribute `__complex__`) and
`<name>/grids/<i>/values` (the Matsubara frequencies). The fermionic grid has to be symmetric (n = -N … N-1), and the bosonic grid
has to contain all |m| < `nbosonic`; by default `nbosonic` is the largest number for which it does. To lowest order F↑↓ = -U; the
legs carry (ν, ν+Ω, ν′+Ω, ν′). The file written by `opendf_atomic` is an example.

The file does not contain the chemical potential: **give `--mu` if it is not 0**, or the saved self-energies are shifted by a
constant.

## Input from `ctaux`

`input` is the `sim.h5` of a single-site `dca` iteration with the particle-hole four-point measurement; `opendf` recognizes it.
t, t′ and μ are taken from the run.

| Quantity | by default | with `ctaux_one_particle` |
|---|---|---|
| g and Σ of the impurity | `input` | `ctaux_one_particle` |
| Δ and μ, from G0 | `ctaux_greens`: the last `Greens_<iteration>.h5` next to `input` | `ctaux_one_particle` |
| vertex: G4, with the g of its disconnected parts and legs | `input` | `input` |

- **Several runs** from the same bath are averaged if given as a list, `--input=a/sim.h5,b/sim.h5`. They need different `SEED`s.
- **G and Σ from a separate run** without the four-point measurement: `--ctaux_one_particle=g/Greens_0.h5`. One run is better
  for the susceptibilities, because its errors of G and G4 largely cancel: with two runs of the
  same total time, the error of the vertex part at (π, π) was 2.4 (U/t = 2) to 6 (U/t = 6) times larger. Two runs are as good or
  better for Σ of the impurity, and for the dual fermion Σ above the lowest frequency.
- **Start all runs from the same bath.** `opendf` refuses baths that differ by more than `ctaux_bath_tolerance`. If
  `dca.G0_OMEGA_INPUT` does not exist, `dca` only warns, starts from the noninteracting bath and writes it to that path.
  `opendf_run` checks this.

`opendf` stops if the files do not belong together. It cannot see whether DMFT was converged.

## Output

Group `/df` of the output file, which may be the input file; an existing `/df` is replaced.

| Dataset | Content |
|---|---|
| `glat`, `sigma_lat`; `sigma_w0` | lattice G and Σ on the (ω, k) grid; Σ at the lowest frequency |
| `gloc`, `sigma_local`, `sigma_dmft` | their k-averages, and Σ of the impurity |
| `spin_susc_full_W…_k`, `charge_susc_full_W…_k` | susceptibilities, with the bubble summed over all frequencies |
| `spin_susc_W…_k/_r`, `charge_susc_W…_k/_r` | their vertex parts only, which can be negative |
| `spin_eigenvalue_W…_k`, `charge_eigenvalue_W…_k` | leading eigenvalues of the ladder |
| `gd`, `gd0`, `sigma_d` | dual quantities |
| `delta_update` | hybridization function for a further DMFT step |
| `parameters`, `input_sources`, `status` | all options, the files that were read, and what is valid |

Objects are stored as in the input, with the dimensions in the order of the names: `glat/data` is (ω, k₁, k₂, real or imaginary
part). k runs from 0 to 2π without the end point, and ω₀ is at half the length of its grid.
[`scripts/parse_df.py`](scripts/parse_df.py) is an example of reading it.

**Always look at `/df/status`.**

| Entry | Meaning |
|---|---|
| `converged`, `iterations`, `diff` | whether the iterations reached `df_sc_cutoff`. If not, a result with `ladder_valid` = 1 is saved all the same, with a warning and exit code 0. |
| `ladder_valid` | 1 if the result is finite and the leading eigenvalue is below 1 at every q, in both channels, for the frequencies in the self-energy. |
| `max_eigenvalue` | the largest of these eigenvalues; NaN if one is unknown. |
| `divergent_points`, `unchecked_points`, `bs_unsummed` | number of points where the ladder diverges, where the eigenvalue solver failed, and where the series was not summed: in the last iteration if converged, otherwise in any since the start or the last restart, because the unfinished result still depends on them. |
| `susc_valid`, `susc_max_eigenvalue`, `susc_divergent_points`, `susc_unchecked_points` | the same for all bosonic frequencies of the vertex, which the susceptibilities cover. |
| `dmft_mismatch` | largest difference between the k-averaged DMFT lattice Green's function and the impurity's. Above 1e-3 `opendf` warns. |
| `nbosonic` | number of bosonic frequencies used. |

Exit codes: 0, results saved; 1, wrong options or input; 2, `ladder_valid` or `susc_valid` is 0, and only `/df/status` is saved.
`--save_susc=0` saves the rest if only the susceptibilities are affected. `--allow_bs_divergence=1` saves everything, flagged, with
NaN for the susceptibilities where the ladder diverges or was not checked.

`ladder_valid` checks neither causality nor uniqueness. `opendf` warns if Im G(k, iω) > 0 at some ω > 0, and saves the result all
the same. After a warning about a diverging ladder, repeat the calculation with another `df_sc_mix`: it should give the same solution.

## Comparison with other methods

Only one point was compared: the square lattice at U/t = 2, T/t = 1/3 and half filling.

- **Self-energy:** Σ at (π, π) agrees with DCA on 50 sites within about 3 %.
- **Static susceptibilities:** spin and charge at (0, 0) and (π, π), extrapolated in 1/`NOMEGA4`, agree within 1 % with exact values from
  [determinant quantum Monte Carlo](https://github.com/jpfleblanc/ALPS/issues/4#issuecomment-8272094462).
- **Without the extrapolation**, at `NOMEGA4` = 10, the spin susceptibility at (π, π) is 6 % too small and the charge susceptibility 6 % too large.

The comparison of the susceptibilities tests the approximation together with the code, not the code alone.

## Provenance

This code was developed by Andrey E. Antipov, with contributions from James P. F. LeBlanc, Yang Yu and others. It comes from
[CQMP/opendf](https://github.com/CQMP/opendf), imported with its history at commit `df9499e`. It was built
on ALPSCore, Boost and [gftools](https://github.com/aeantipov/gftools). Tobias Wolf ported it to ALPS: the rewrite on Eigen and FFTW,
the reader for `dca` and `ctaux` output, and the corrections below. The code was relicensed under MIT.

Differences from the original program:

- One program for all lattices (`--lattice=...`) instead of one per lattice. File formats and parameter names are unchanged.
- The first-order dual diagram enters with its full weight (it had weight ½).
- `nbosonic` is by default all that the vertex has (it was 1).
- The bubble at Ω ≠ 0 includes the last frequency of the grid.
- Where the determinant shows that the ladder diverges during the iterations, its series cut off after `n_bs_iter` steps is used,
  as in the original. But such points are reported, and a result whose ladder diverges, or that still depends on a cut-off series,
  is refused. Convergence and validity are written to `/df/status`.
- The mixing `df_sc_mix` starts at 0.5 by default (it was 1). `df_sc_mix=1` gives the old start.
- After the mixing was reduced, the iterations are judged by their own residuals, not by those before the restart. The original
  sometimes reduced the mixing further than needed.
- The residual that is compared with `df_sc_cutoff` does not depend on the mixing; the original multiplied it by the mixing.
- The atomic-limit vertex (`opendf_atomic`, formerly `generate_atomic`) is corrected at Ω ≠ 0.
- Susceptibilities are NaN instead of -1 where the ladder diverges. `spin_susc_full` and `charge_susc_full` are new. As upstream
  since 2016, `spin_susc` and `charge_susc` do not include the lattice bubble unless `add_lattice_bubble` is set, and then only on
  the frequencies of the grid.
- The convergence history file is written only on request (`diff_file`).
- `opendf` reads the output of `dca` and `ctaux`.
