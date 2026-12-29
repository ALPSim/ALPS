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
and FFTW 3; without one of them they are skipped. They run on one core.

## Usage

```
opendf --lattice=square --kpts=32 --input=dmft.h5 --inp_section=dmft --output=df.h5 --nbosonic=10
opendf --help
```

Parameters are given as `--name=value` or in a parameter file (`opendf params.ini`).
Lattices: `cubic1d`, `cubic2d` (= `square`), `cubic3d`, `cubic4d`, `triangular` (with `tp` on
one diagonal), `square_nnn` (with next-nearest-neighbor hopping `tp`). The dispersion is
e(k) = -2t Σ cos(k_i) (+ the `tp` terms).

`opendf_atomic --U=4 --beta=1 --output=atomic.h5` writes the input for the Hubbard atom
(group `atomic`), which is handy for trying things out.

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

`opendf` reads the result of a single-site DMFT calculation with `dca` and `ctaux` directly:

1. Converge the DMFT solution: `dca` with `dca.LATTICE = Betts2D-1A`, `dca.SITES = 1` and
   `solver.SOLVER = ctaux`, writing the bath with `dca.G0_OMEGA_OUTPUT`.
2. Run one more iteration (`sc.MAX_IT = 1`) from that bath (`dca.G0_OMEGA_INPUT`) with the
   two-particle measurement: `ctaux.FOURPOINT_MEAS_TYPE = MEAS_SPIN_CHANNEL_VERTEX`,
   `ctaux.FOURPOINT_CHANNELS = PH`, and the frequency box `ctaux.NOMEGA4`,
   `ctaux.NOMEGA4_BOSE`. Several such runs with different `SEED` can be combined.
3. `opendf --lattice=square --input_format=ctaux --input=sim.h5 --ctaux_greens=Greens_0.h5
   --nbosonic=<up to NOMEGA4_BOSE + 1> --output=df.h5`, with the `sim.h5` and the `Greens_0.h5`
   of step 2. For several runs give both as lists, in the same order:
   `--input=a/sim.h5,b/sim.h5 --ctaux_greens=a/Greens_0.h5,b/Greens_0.h5`.

Set `nbosonic`: the default of 1 keeps only Ω = 0 (at U = 2, T = 1/3 that changed Im Σ at the
antinode by 1 %).

The two-particle measurement slows the sampling of G, so the G of step 2 is noisier than the one
of a one-particle run of the same length. A one-particle run can supply the one-particle functions
instead: run another iteration from the same bath without the two-particle measurement and add
`--ctaux_one_particle=<its Greens_0.h5>`, or take the last `Greens_<iteration>.h5` of step 1. The
runs stay separate jobs that share only these files:

| Quantity | without `ctaux_one_particle` | with it |
|---|---|---|
| g and Σ of the impurity | `input` | `ctaux_one_particle` |
| Δ and μ, from G0 | `ctaux_greens` | `ctaux_one_particle` |
| vertex, with the g of its disconnected parts and legs | `input` | `input` |

`/df/input_sources` records the files used. `opendf` stops if the files do not belong together:

- *Each `sim.h5` and its Greens file:* the G in both must be the same to 1e-10. `dca` saves the G
  that `ctaux` measured, also of a run on several MPI ranks, while another iteration or seed differs
  by the statistical error. U must agree with the tail of Σ, and the Dyson equation must hold.
- *Several runs:* β, U, `MU`, t, t′, the frequencies and G0 must be equal, and the seeds different.
- *The lattice:* `t` and `tp` (for `square_nnn`; 0 otherwise) must be `t` and `tprime` of the run,
  and the second moment of the dispersion in the tail of G0 that of the lattice. This excludes the
  first iteration from `dca.INITIAL_G0 = ISOLATED`.
- *The one-particle run:* β, U², μ and the second moment must agree, and the baths within
  `ctaux_bath_tolerance` (default 0.01): the largest difference of 1/G0, that is, of Δ, divided by
  the smaller of max \|Im Σ\| and max \|Δ\| on the frequencies of the vertex. Its t and t′ are only
  seen through the second moment and the bath, because the Greens file does not contain them.

If the one-particle run is refused because of its bath, start it from the same bath file as the
two-particle run (`dca.G0_OMEGA_INPUT`, `sc.MAX_IT = 1`): the difference is then 0. Consecutive
iterations always differ by their noise. In tests with U = 2, T = 1/3 and iterations of 30 s it was
0.003 to 0.005; with U = 16, T = 0.2 and 40 s it was 0.008 to 0.015, so the last file of step 1 is
often refused there. A larger difference means that the bath is not converged: iterate further, with
more statistics. Raise the tolerance only after checking that the result does not depend on the bath.

These checks tell whether the files are compatible, not whether they are good. The one-particle run
has to be converged and to have better statistics than the two-particle run; `opendf` cannot see
either, and a short run from an acceptable bath passes. Compare runs with different seeds.

The chemical potential is that of G0. `MU` of the run may differ from it, since `ctaux` does not use
it. With `sc.ADJUST_MU` each iteration changes μ, so the bath that `dca` writes last does not have
the μ of the last Greens file: use two runs from that same bath, with `sc.MAX_IT = 1`, for
`ctaux_one_particle` and for the vertex.

`opendf` subtracts the disconnected parts of the two-particle Green's function and amputates
its legs. The statistical error of the vertex is not propagated: repeat step 2 with other
seeds to see its effect. At U = 2, T = 1/3 and half filling, with 10 positive fermionic frequencies
and `nbosonic = 5`, this reproduced the dual fermion self-energy of Schäfer et al.,
[Phys. Rev. X 11, 011058](https://doi.org/10.1103/PhysRevX.11.011058), which was computed with the
original opendf, at the node and the antinode within the statistical error of 0.2 %.

### Output

Group `/df` of the output file (which may be the input file; an existing `/df` is replaced):
`glat`, `sigma_lat` (lattice Green's function and self-energy on the (ω, k) grid), `gd`, `gd0`,
`sigma_d` (dual quantities), `gloc`, `sigma_local`, `delta_update` (hybridization function for
the next DMFT step), `spin_susc_W…_k/_r`, `charge_susc_W…_k/_r`, the leading eigenvalues of the
ladder `spin_eigenvalue_W…_k`, `charge_eigenvalue_W…_k`, the `parameters`, and `status`.

**Always look at `/df/status`.**

| Entry | Meaning |
|---|---|
| `converged`, `iterations`, `diff` | whether the dual fermion iterations reached `df_sc_cutoff`. A run that did not converge prints a warning, is saved and exits with 0. |
| `ladder_valid` | 1 if the result was verified to be the ladder sum: it is finite and the leading eigenvalue of the Bethe–Salpeter kernel is below 1 at every q, in both channels, for the frequencies \|m\| < `nbosonic` that enter the self-energy. |
| `max_eigenvalue` | the largest leading eigenvalue at these frequencies; NaN if it is unknown at any point. |
| `divergent_points`, `unchecked_points`, `bs_unsummed` | the number of points where the ladder is known to diverge (eigenvalue ≥ 1); where the eigenvalue solver failed, so that this is unknown; and where the series was not summed in the last iteration. |
| `susc_valid`, `susc_max_eigenvalue`, `susc_divergent_points`, `susc_unchecked_points` | the same for **all** bosonic frequencies of the vertex, which the saved susceptibilities cover (with `save_susc`). |
| `dmft_mismatch` | max over ω of the difference between the k-averaged DMFT lattice Green's function and `gw`: zero for a converged DMFT solution on this lattice and k-mesh. |
| `nbosonic` | number of bosonic frequencies actually used. |

If `ladder_valid` or, with `save_susc`, `susc_valid` is 0, the program exits with code 2 and
writes only `/df/status`. `--save_susc=0` saves the other results if only the susceptibilities are
affected. `--allow_bs_divergence=1` saves everything, flagged; susceptibilities are NaN where the
ladder diverges or was not checked.

### Things to know

- The frequency sums run over the given grids only, without tail corrections. Converge the
  results in the number of fermionic frequencies and in `nbosonic`. In particular the
  first-order (Hartree-like) dual diagram is only complete when `nbosonic` covers the
  fermionic box; the default `nbosonic=1` keeps the Ω = 0 term only.
- `add_lattice_bubble` adds the bare lattice bubble to the susceptibility; its frequency sum
  converges slowly. Without it, `spin_susc` and `charge_susc` are the vertex part only.
- With the bubble, `spin_susc` is ∫dτ ⟨S_z S_z⟩ = ¼ ∫dτ ⟨m m⟩ with m = n↑ − n↓, and `charge_susc`
  is ½ ∫dτ ⟨δn δn⟩ with n = n↑ + n↓. Schäfer et al. (above) plot the susceptibility of m, that is,
  4 `spin_susc`.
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
  they do not include the lattice bubble unless `add_lattice_bubble` is set.
- The convergence history file is written only on request (`diff_file`).
- `opendf` reads the output of `dca` and `ctaux` (`input_format=ctaux`), optionally with the
  one-particle functions of a separate run; upstream needed separate scripts for the vertex.
- The code was relicensed under MIT.
