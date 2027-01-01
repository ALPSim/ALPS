# opendf

**opendf** solves the single-band Hubbard model on a lattice in the ladder dual fermion
approximation ([Rubtsov et al.](https://doi.org/10.1103/PhysRevB.77.033101),
[Hafermann et al.](https://doi.org/10.1103/PhysRevLett.102.206401)), in the paramagnetic phase.
It starts from the solution of an impurity problem (usually a converged DMFT solution): the
impurity Green's function, the hybridization function and the two-particle vertex. It returns
momentum-dependent self-energies, Green's functions and susceptibilities.

Please cite A. E. Antipov, J. P. F. LeBlanc and E. Gull, Physics Procedia **68**, 43 (2015),
[doi:10.1016/j.phpro.2015.07.107](https://doi.org/10.1016/j.phpro.2015.07.107).

## Building

`opendf` and `opendf_atomic` are built with the ALPS applications when CMake finds Eigen 3
and FFTW 3; without one of them they are skipped. `opendf` can use [MPI](#running-with-mpi) in
builds with `ALPS_ENABLE_MPI`; `opendf_atomic` runs on one core.

## Usage

To try it out, without a DMFT calculation, for the Hubbard atom:

```sh
opendf_atomic --U=4 --beta=1 --nbosonic=3 --output=atomic.h5
opendf --lattice=square --nbosonic=3 --input=atomic.h5 --inp_section=atomic --output=df.h5
```

With the results of `dca` and `ctaux` ([how to get them](#input-from-dca-and-ctaux)):

```sh
opendf --lattice=square --kpts=32 --nbosonic=5 --input=vertex/sim.h5 --output=df.h5
```

Both end with a summary: convergence, the self-energy at two k-points and the largest static susceptibilities.
[Output](#output) describes the file, and [`scripts/parse_df.py`](scripts/parse_df.py) is an example of reading it.

| Parameter | Set it to |
|---|---|
| `lattice` | the lattice of the DMFT calculation; the only parameter without a default |
| `input` | the `sim.h5` of `ctaux`, or a file in the [opendf layout](#input) |
| `output` | the result file |
| `kpts` | the k-mesh of the DMFT calculation (`dca.L`), default 16 |
| `nbosonic` | all non-negative bosonic frequencies of the vertex, `NOMEGA4_BOSE` + 1 with `ctaux`. The default of 1 keeps only Ω = 0 |

`opendf --help` lists all parameters. `--help`, `--license`, `--citations` and `--bibtex` also work in `opendf_atomic`.

Parameters are given as `--name=value` or in a parameter file (`opendf params.ini`), not as `--name value`. A parameter that the
program does not have, such as a misspelled one, is an error.
Lattices: `cubic1d`, `cubic2d` (= `square`), `cubic3d`, `cubic4d`, `triangular` (with `tp` on
one diagonal), `square_nnn` (with next-nearest-neighbor hopping `tp`). The dispersion is
e(k) = -2t Σ cos(k_i) (+ the `tp` terms). `triangular` and `square_nnn` need `tp`; for the other
lattices it is an error.

### Input

One HDF5 group (`inp_section`) with, for the paramagnetic solution at inverse temperature β:

| Dataset | Content |
|---|---|
| `gw0`, `gw1` | impurity Green's function g(iω) for spin up and down (must be equal) |
| `delta0`, `delta1` | hybridization function Δ(iω) |
| `F00`, `F01` | full (reducible) impurity vertex F(Ω, ν, ν′) for ↑↑↑↑ and ↑↑↓↓, with amputated legs |

Each object is stored as `<name>/data` (complex numbers as a trailing dimension of 2 with
the attribute `__complex__`) and `<name>/grids/<i>/values` (the Matsubara frequencies).
The fermionic grid has to be symmetric (n = -N … N-1); the bosonic grid of the vertex has to
contain all |m| < `nbosonic`. The sign convention is such that to lowest order F↑↓ = -U; the
legs carry (ν, ν+Ω, ν′+Ω, ν′).

### Input from `dca` and `ctaux`

`opendf` reads the result of a single-site DMFT calculation with `dca` and `ctaux` directly. The recommended order:
converge DMFT **without** the four-point measurement, which makes every sample 1.7 to 5.5 times slower; then run **one
iteration** from a frozen copy of the converged bath G0 with the measurement on, and take everything from that run.

**1. Converge DMFT** in its own directory. `common.ini` holds the physics and the solver settings,
here for U/t = 2, T/t = 1/3 at half filling, and `dmft/job.ini` the rest:

```ini
# common.ini
BETA = 3
MU = 0
U = 2
t = 1
tprime = 0
N = 256
NMATSUBARA = 128
dca.LATTICE = Betts2D-1A
dca.LATTICE_LIBRARY = /path/to/share/alps/dca/cluster.xml
dca.SITES = 1
dca.L = 32
solver.SOLVER = ctaux
solver.INFILE_H5GF = solver_in.h5
solver.OUTFILE_H5GF = solver_out.h5
ctaux.THERMALIZATION = 1000
ctaux.N_MEAS = 4
```

```ini
# dmft/job.ini
dca.G0_OMEGA_INPUT = G0_start.h5
dca.G0_OMEGA_OUTPUT = G0_out.h5
sc.MAX_IT = 10
MAX_TIME = 60
SEED = 11
```

```sh
(cd dmft && cat ../common.ini job.ini > p.ini && dca p.ini > log 2>&1)
grep "change of G" dmft/log
```

`MAX_TIME` is in seconds per iteration. For `ctaux` on several ranks set `solver.SOLVER = mpirun -n 8 ctaux`;
`dca` itself runs on one core. Only in this step may `G0_start.h5` be missing: `dca` then warns, starts from
the noninteracting bath and writes it to that file.

*Judge convergence from these iterations.* The change of G must have fallen to a plateau, the noise
of an iteration, and Σ(iω₀) and G0 in the `Greens_<iteration>.h5` must scatter without a drift. A second
loop with another seed or `dca.INITIAL_G0 = ISOLATED` must agree. More `MAX_TIME` lowers the noise,
more iterations remove a drift. All iterations of one `dca` call use the same `SEED`, so near convergence they can differ by much
less than the statistical error: only the loop with another seed shows its size.

**2. Freeze the bath** together with the parameters it belongs to. If a run in a used directory is stopped early,
`dmft/G0_out.h5` can still be the bath of the run before it; the first line refuses this.
It then creates no `bath`. Rename or remove the `bath` of an earlier calculation first:

```sh
grep -q "^dca stopped" dmft/log &&                                   # step 1 ran to its end
  head -n "$(wc -l < common.ini)" dmft/p.ini | cmp - common.ini &&   # and common.ini is unchanged since
  mkdir bath && cp dmft/G0_out.h5 bath/G0.h5 && cp common.ini bath/ &&
  (cd bath && sha256sum G0.h5 common.ini > SHA256SUMS) && chmod -R a-w bath
```

**3. Run one iteration from the frozen bath** with the four-point measurement, in its own directory:

```ini
# vertex/job.ini
SEED = 201
MAX_TIME = 3600
ctaux.FOURPOINT_MEAS_TYPE = MEAS_SPIN_CHANNEL_VERTEX
ctaux.FOURPOINT_CHANNELS = PH
ctaux.NOMEGA4 = 10
ctaux.NOMEGA4_BOSE = 4
```

Copy [`scripts/frozen_run.sh`](scripts/frozen_run.sh) to your working directory and start the run with it. It must run inside
the job, on the node that computes, because the bath can be missing there although it was visible when the job was
submitted. Steps 2 and 3 need GNU coreutils (`sha256sum --quiet`):

```sh
sh frozen_run.sh bath vertex
```

`dca` does not stop at a missing `dca.G0_OMEGA_INPUT`. It computes the noninteracting bath, **writes it to
that path**, and the next job reads it without a warning. The script therefore takes the path once, checks the file
before and after, and looks for the traces of the fallback. It cannot tell whether the frozen file is the right one: a bath that is
not converged, or that belongs to another U and was frozen by hand with this `common.ini`, passes. The
single change of G that such a run prints is not a measure of convergence.

**4. Run `opendf`:**

```sh
opendf --lattice=square --kpts=32 --nbosonic=5 --input=vertex/sim.h5 --output=df.h5
```

`opendf` recognizes the `sim.h5`, takes t and t′ from it, and reads the bath from the last `Greens_<iteration>.h5` in the
same directory. `ctaux_greens` names another file.

Then look at `/df/status` ([below](#output)), first at `dmft_mismatch`.

*Several runs* of step 3 with different `SEED` are averaged if given as a list: `--input=a/sim.h5,b/sim.h5`. Without
`SEED` all runs use 42, and `opendf` refuses them.

Set `nbosonic` (up to `NOMEGA4_BOSE` + 1): the default of 1 keeps only Ω = 0 (at U = 2, T = 1/3 that changed
Im Σ at the antinode by 1 %). `opendf` warns if it uses this default although the vertex has more frequencies.

#### Second option: G and Σ from another run

`ctaux_one_particle` takes G, G0 and Σ of the impurity from a run without the four-point measurement:

```ini
# g/job.ini
SEED = 101
MAX_TIME = 10800
```

```sh
sh frozen_run.sh bath g         # independent of the run `vertex`
opendf --lattice=square --kpts=32 --nbosonic=5 --input=vertex/sim.h5 \
  --ctaux_one_particle=g/Greens_0.h5 --output=df.h5 | tee df.log
grep "same bath" df.log         # both runs used the same bath
```

Give the two runs different seeds; `opendf` does not compare these.

- **For the susceptibilities one run is better.** Its errors of G and G4 come from the same samples and largely cancel.
- **For the impurity G and Σ, and for the DF self-energy above ω₀**, G and Σ from a long separate run are as good or better.
- Both routes converge to the same values. Two runs only need more time for the same error of the susceptibilities.

Statistical error with two runs relative to one run of the same total time, at half filling and T/t = 1/3:

| | U/t = 2, `NOMEGA4` = 10 | U/t = 6, `NOMEGA4` = 32 |
|---|---|---|
| `ctaux.N_MEAS` | 4 | 50 (the default) |
| Share of the time for the run with G4 | ¼ | ¼ and ½ |
| Spin susceptibility at (π, π), vertex part | 2.4 times larger | 5 to 6 times larger |
| Im Σ(k, iω₀) of `opendf` | 1.4 times smaller, at the edge of significance | 1.2 to 1.8 times larger |
| Im Σ(iω₀) of the impurity | 1.4 times smaller, at the edge of significance | the same |

At U/t = 6, even a nearly exact G from a separate run leaves the error of that susceptibility 3.6 times larger, while that of
Im Σ(k, iω₁) at (π, 0) is 2.4 times smaller. A smaller `N_MEAS` makes the four-point measurement relatively more expensive,
which favors two runs.

*Shortcut:* the last `Greens_<iteration>.h5` of step 1 can serve as `ctaux_one_particle`, without the run `g`. Its bath
differs from the frozen one by the noise of an iteration, so `opendf` may refuse it (below).

#### What is read from where, and what is checked

| Quantity | one run | with `ctaux_one_particle` |
|---|---|---|
| g and Σ of the impurity | `input` | `ctaux_one_particle` |
| Δ and μ, from G0 | `ctaux_greens` | `ctaux_one_particle` |
| vertex: G4, with the g of its disconnected parts and legs | `input` | `input` |

`/df/input_sources` records the files used. `opendf` stops if the files do not belong together:

- *Each `sim.h5` and its Greens file:* the G in both must be the same to 1e-10. `dca` saves the G
  that `ctaux` measured, also of a run on several MPI ranks, while another iteration or seed differs
  by the statistical error. U must agree with the tail of Σ, and the Dyson equation must hold.
- *Several runs:* β, U, `MU`, t, t′, the frequencies and G0 must be equal, and the seeds different.
- *The lattice:* `t` and `tp` (for `square_nnn`; 0 otherwise), if given, must be `t` and `tprime` of the run,
  and the second moment of the dispersion in the tail of G0 that of the lattice. This excludes the
  first iteration from `dca.INITIAL_G0 = ISOLATED`.
- *The one-particle run:* β, U², μ and the second moment must agree, and the baths within
  `ctaux_bath_tolerance` (default 0.01): the largest difference of 1/G0, that is, of Δ, divided by
  the smaller of max \|Im Σ\| and max \|Δ\| on the frequencies of the vertex. Its t and t′ are only
  seen through the second moment and the bath, because the Greens file does not contain them.

These checks tell whether the files are compatible, not whether they are good:

- The bath difference is one number for all frequencies of the vertex. It does not bound the error at each
  frequency: where Δ(iω₀) is small compared with max \|Δ\|, its relative difference can be much larger.
- A difference of 0 only says that both runs used the same bath, not that the bath is converged.
- A refused pair is incompatible at the chosen tolerance, because of noise or of an unconverged bath. The
  way out is the frozen bath of step 2. Consecutive iterations always differ by their noise: with U = 2,
  T = 1/3 and iterations of 30 s by 0.003 to 0.005, with U = 16, T = 0.2 and 40 s by 0.008 to 0.015. Raise the
  tolerance only after checking that the result does not depend on the bath.
- `opendf` does not see how long the runs were. Repeat them with other seeds.

The chemical potential is that of G0. `MU` of the run may differ from it, since `ctaux` does not use
it. With `sc.ADJUST_MU` each iteration changes μ, so the bath that `dca` writes last does not have
the μ of the last Greens file: the shortcut above does not work there. `MU` in `common.ini` of the frozen
bath need not be that μ.

`opendf` subtracts the disconnected parts of the two-particle Green's function and amputates
its legs. The statistical error is not propagated: repeat step 3 with other
seeds to see its effect.

At U = 2, T = 1/3 and half filling, with 10 positive fermionic frequencies and `nbosonic = 5`, Im Σ(k, iω₀)
is larger in magnitude than the dual fermion (DF) values in the data archive of Schäfer et al.,
[Phys. Rev. X 11, 011058](https://doi.org/10.1103/PhysRevX.11.011058), by 0.6 % at the antinode and 0.5 % at the
node, with a statistical error of 0.1 %. The numerical corrections with respect to the original code, listed
[below](#provenance), account for 0.4 %. Other parameters were not compared.

At the same point, the static susceptibility of n↑ − n↓ at (π, π) is:

| | `opendf`, extrapolated | independent | archive |
|---|---|---|---|
| DMFT | 1.869 to 1.874 | 1.871 | 1.853 |
| DF | 1.833 to 1.839 | 1.846(3) | 1.821 |

The independent value for DMFT is the response to a small staggered field, from exact diagonalization; `opendf` agrees with it
within about 0.2 %. The one for DF is the exact result for the lattice, from
[determinant quantum Monte Carlo](https://github.com/jpfleblanc/ALPS/issues/4#issuecomment-8272094462). DF is 0.4 to 0.7 % below
it. This is a difference between the approximation and the exact result, not a test of the code at that level. The archive
values are about 1 % below those of `opendf`, and the cause is not known.

These numbers are 4 times `spin_susc_full` ([below](#output)), extrapolated in the number of fermionic frequencies of the
vertex, which `opendf` does not do. With 10 positive frequencies and no extrapolation, the DMFT value is 6 % too small. The
range comes from linear and quadratic extrapolations; the statistical error is 0.001.

### Output

Group `/df` of the output file (which may be the input file; an existing `/df` is replaced):
`glat`, `sigma_lat` (lattice Green's function and self-energy on the (ω, k) grid), `gd`, `gd0`,
`sigma_d` (dual quantities), `gloc`, `sigma_local`, `delta_update` (hybridization function for
the next DMFT step), `spin_susc_full_W…_k`, `charge_susc_full_W…_k` (susceptibilities), `spin_susc_W…_k/_r`,
`charge_susc_W…_k/_r` (their vertex parts), the leading eigenvalues of the ladder
`spin_eigenvalue_W…_k`, `charge_eigenvalue_W…_k`, the `parameters`, and `status`.

Each object is stored as in the [input](#input). The dimensions are in the order of the names: `glat/data` is (ω, k₁, k₂, real or
imaginary part) in two dimensions, `spin_susc_full_W0.000000_k/data` is (q₁, q₂, real or imaginary part). `grids/<i>/values` are the
points: k runs from 0 to 2π without the end point, and ω is negative in the first half of its grid, so ω₀ is at half its length.

**Always look at `/df/status`.**

| Entry | Meaning |
|---|---|
| `converged`, `iterations`, `diff` | whether the dual fermion iterations reached `df_sc_cutoff`. A run that did not converge prints a warning, is saved and exits with 0. |
| `ladder_valid` | 1 if the result was verified to be the ladder sum: it is finite and the leading eigenvalue of the Bethe–Salpeter kernel is below 1 at every q, in both channels, for the frequencies \|m\| < `nbosonic` that enter the self-energy. |
| `max_eigenvalue` | the largest leading eigenvalue at these frequencies; NaN if it is unknown at any point. |
| `divergent_points`, `unchecked_points`, `bs_unsummed` | the number of points where the ladder is known to diverge (eigenvalue ≥ 1); where the eigenvalue solver failed, so that this is unknown; and where the series was not summed in the last iteration. |
| `susc_valid`, `susc_max_eigenvalue`, `susc_divergent_points`, `susc_unchecked_points` | the same for **all** bosonic frequencies of the vertex, which the saved susceptibilities cover (with `save_susc`). |
| `dmft_mismatch` | max over ω of the difference between the k-averaged DMFT lattice Green's function and `gw`: zero for a converged DMFT solution on this lattice and k-mesh, apart from the noise of g. Above 1e-3 `opendf` warns. A large value shows a wrong or unconverged bath or lattice; a small one does not prove convergence. |
| `nbosonic` | number of bosonic frequencies actually used. |

If `ladder_valid` or, with `save_susc`, `susc_valid` is 0, the program exits with code 2 and
writes only `/df/status`. `--save_susc=0` saves the other results if only the susceptibilities are
affected. `--allow_bs_divergence=1` saves everything, flagged; susceptibilities are NaN where the
ladder diverges or was not checked.

### Running with MPI

```sh
mpirun -n 8 opendf params.ini
```

The results are those of the serial run, bit for bit. MPI needs a build with `ALPS_ENABLE_MPI`; without it, `mpirun` starts
independent copies that all write the same file.

Wall time in s on an 8-core AMD Ryzen 7 5800X, for a vertex with five bosonic frequencies (`nbosonic` = 5):

| k-mesh, positive fermionic frequencies | serial | 2 processes | 4 | 8 | memory per process |
|---|---|---|---|---|---|
| 32×32, 10 | 0.84 | 0.79 | 0.63 | 0.55 | 36 MB |
| 128×128, 10 | 11 | 6.2 | 3.6 | 2.4 | 87 MB |
| 64×64, 32 | 62 | 32 | 17 | 9.2 | 71 MB |

- **Worth it** when the serial run takes more than about ten seconds: fine k-meshes, many fermionic frequencies, large `nbosonic`.
- **Not worth it** for small runs. Starting MPI takes about 0.3 s, and reading and writing the files is not divided.
- **For many parameter sets** start separate serial runs side by side: that uses the cores fully.
- Every process holds all data, so the memory grows with the number of processes. Use at most one process per physical core.

### Things to know

- The frequency sums run over the given grids only, without tail corrections. Converge the
  results in the number of fermionic frequencies and in `nbosonic`. In particular the
  first-order (Hartree-like) dual diagram is only complete when `nbosonic` covers the
  fermionic box; the default `nbosonic=1` keeps the Ω = 0 term only.
- `df_sc_iter=0` makes no dual fermion iteration: Σ and the susceptibilities are then those of DMFT, for comparison.
  `opendf` reports such a run as not converged.
- `resume` continues a run that ended without convergence. A run that was killed has saved nothing to continue from.
- **Susceptibilities:** use `spin_susc_full` and `charge_susc_full`. They are the vertex part plus the bubble of the lattice
  Green's function, summed over all Matsubara frequencies. Beyond the grid, G is that of DMFT, with the
  high-frequency form of its self-energy taken from the ends of the grid. Only the vertex part still has to be converged
  in the number of fermionic frequencies. At U = 0 they are exact.
- `spin_susc_full` is ∫dτ ⟨S_z S_z⟩ = ¼ ∫dτ ⟨m m⟩ with m = n↑ − n↓, and `charge_susc_full`
  is ½ ∫dτ ⟨δn δn⟩ with n = n↑ + n↓. Schäfer et al. (above) plot the susceptibility of m, that is,
  4 `spin_susc_full`.
- `spin_susc` and `charge_susc` are the vertex parts only, in the same units, and can be negative. `add_lattice_bubble`
  adds the bubble to them, but summed over the frequencies of the grid only, which converges slowly.
- Convergence is measured by the mean absolute residual of the dual Dyson equation.

## Provenance

This code was developed by Andrey E. Antipov, with contributions from James P. F. LeBlanc,
Yang Yu and others. It comes from [CQMP/opendf](https://github.com/CQMP/opendf), imported with
its history at commit `df9499e`. The upstream code built against ALPSCore, Boost and
[gftools](https://github.com/aeantipov/gftools); within ALPS it builds against the ALPS
libraries, Eigen and FFTW. The following changes were made:

- The code was rewritten on Eigen arrays and FFTW, without Boost and gftools. There is one
  program for all lattices (`--lattice=...`) instead of one per lattice. The file formats and
  the parameter names are unchanged.
- The first-order dual diagram enters with its full weight (it had weight ½).
- The bubble at Ω ≠ 0 includes the last frequency of the grid.
- A divergent ladder is reported and refused (exit code 2) instead of being replaced by a
  truncated series; convergence and validity are written to `/df/status`.
- The atomic-limit vertex (`opendf_atomic`, formerly `generate_atomic`) is corrected at Ω ≠ 0.
- Susceptibilities are NaN instead of -1 where the ladder diverges. As upstream since 2016,
  they do not include the lattice bubble unless `add_lattice_bubble` is set; `spin_susc_full` and
  `charge_susc_full` are new and do.
- The convergence history file is written only on request (`diff_file`).
- `opendf` reads the output of `dca` and `ctaux` (`input_format=ctaux`), optionally with the
  one-particle functions of a separate run; upstream needed separate scripts for the vertex.
- The code was relicensed under MIT.
