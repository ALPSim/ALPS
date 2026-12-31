# CT-AUX

`ctaux` is the continuous-time auxiliary-field quantum Monte Carlo impurity
solver for cluster problems, with submatrix updates. It solves the cluster
impurity problem of the dynamical cluster approximation (DCA) for the `dca`
program, in the normal state and in the antiferromagnetic and charge-ordered
double unit cell frameworks. A one-site cluster gives single-site DMFT on the
lattice dispersion. It has no Nambu (superconducting) solver and refuses
`sc.NAMBU`.

## Provenance

This code was developed by Emanuel Gull, with contributions from Xinyang Dong,
James LeBlanc, Sergei Iskakov and Philipp Werner.

It comes from the CQMP research code
[CQMP/CTAUX_SUB_NGS](https://github.com/CQMP/CTAUX_SUB_NGS) (private), branch
`Disorder` at commit `7d91a9b`, and was imported as a copy of its release
branch `public-release` at commit `3421111`. The BLAS classes
(`blasheader.h`, `vector.h`, `resizeable_vector.h`, `general_matrix.h`,
`matrix.h`) come from `blas_classes/` of
[CQMP/DMFT](https://github.com/CQMP/DMFT) at commit `c47ac7d`. The upstream
code built against ALPSCore and the cluster library of CQMP/DMFT; within ALPS
it builds against the ALPSCore libraries in ALPS and the cluster library of
`dca`. The following changes were made:

- The two-particle measurement (`ctauxfourpoint.cpp`) keeps its algorithm and
  observable names. Its optical-conductivity and Raman variants, which
  upstream refused to run, were removed; its buffers became members of the
  solver instead of static variables; its observables have error bars
  (logarithmic binning) and exist only for the measured representative of
  each class of momentum triplets.
- Optical conductivity and Raman, chi(tau) and static
  susceptibility, and Gaussian measurements, Wang–Landau sampling, disorder,
  and the separate single-site loop (`SC_LOOP`) were removed, as was code
  that could not run (the self-energy (W) measurement and the real-space
  measurement of G(iω)).
- `dgemc`, a routine from Kazushige Goto's optimized BLAS (Copyright The
  University of Texas, 2005), was replaced by an independent implementation.
- Each MPI rank stops after exactly `ctaux.SWEEPS` sweeps (or `MAX_TIME`).
  The run loop of `alps::mcmpiadapter` checked completion only on a
  wall-clock schedule and ran many more sweeps than requested.
- Adjoint NFFTs with too few Fourier modes for the NFFT window (for example
  six, with `NMATSUBARA` = 3 or the two-particle window `NOMEGA4` = 2,
  `NOMEGA4_BOSE` = 1) use the direct transform (`ctauxnfft.h`). NFFT 3.4 and
  later switch to it themselves; NFFT 3.3 ran the fast transform out of bounds.
- MPI is optional and follows `ALPS_ENABLE_MPI` (`ALPS_HAVE_MPI`) instead of
  `USE_MPI`.
- The high-frequency tail of G, from which `dca` computes the tail of the
  self-energy, is computed from the tail of G0 and the Hartree terms of the
  measured densities (see below). Before, the normal state used a c3 that did
  not follow from its c2, and the double unit cell set c2 = c3 = 0.
- The real-space transform of the double unit cell G0(K, τ), which the cluster
  library of `dca` no longer has, moved into the solver (`ctauxcluster.cpp`).
- The BLAS classes lost their unused uBLAS, Boost.Numeric.Bindings and
  single-precision branches. They moved from the namespaces `blas` and
  `lapack` to `ctaux_blas` and `ctaux_lapack`, with their own include guards,
  so that they cannot be mixed up with the different deprecated classes of the
  same names that ALPS shipped in `alps/numeric/detail/deprecated/` up to 3.1. `matrix::resize_nocopy` and
  `rsvector::resize` no longer leak the old buffer after a resize to size 0.
- A failed matrix inversion (`dgesv`) and parameters outside their range
  (U < 0, `ctaux.K` ≤ 0, `ctaux.KMAX` < 2, `ctaux.RECOMPUTE_INTERVAL` < 1,
  `ctaux.N_MEAS` < 1, `ctaux.NFLIP` < 0, `ctaux.START_SLICES` < 0) stop the
  solver with an error. The unused `matrix::determinant`, which printed LAPACK
  errors and continued, was removed.
- The code was relicensed under MIT.

## Building

`ctaux` is built with the ALPS applications when `ALPS_ENABLE_NFFT` is on and
CMake finds NFFT3 (it measures G(K, iωn) with nonequispaced FFTs), and when
`dca` is built (which needs Eigen). With `ALPS_ENABLE_NFFT` off, it is not
built. It needs BLAS and LAPACK and runs with or without MPI.

## Running

`ctaux` is not run by hand: `dca` starts it in every iteration (see the `dca`
README for the solver interface). Set

```ini
solver.SOLVER = ctaux
```

or, with MPI, `solver.SOLVER = mpirun -np 16 ctaux`, in the `dca` parameter
file, which `ctaux` also reads. `ctaux --help` lists all parameters,
`ctaux --citations` the papers to cite and `ctaux --license` the license.
Besides the `dca` parameters, the main parameters are:

| Parameter | Meaning |
|---|---|
| `ctaux.SWEEPS` | Measurement sweeps of each MPI rank |
| `ctaux.THERMALIZATION` | Thermalization sweeps |
| `MAX_TIME` | Seconds after which each rank stops, whether or not it finished its sweeps |
| `ctaux.K` | Auxiliary-field decoupling constant (default 1) |
| `ctaux.KMAX` | Submatrix size; each submatrix step makes `KMAX`/2 insertion or removal attempts (default 64) |
| `ctaux.N_MEAS` | Sweeps (submatrix steps) between measurements (default 50) |
| `ctaux.NFLIP` | Spin-flip submatrix steps per sweep, each with up to `KMAX` flip attempts (default 5) |
| `ctaux.RECOMPUTE_INTERVAL` | Initial number of sweeps between recomputations of N from scratch; adapted to the roundoff between 10 and 5000 (default 5000) |
| `SEED` | Random number seed |
| `ctaux.FOURPOINT_MEAS_TYPE` | `MEAS_SPIN_CHANNEL_VERTEX` measures the two-particle Green's function G4 (normal state only); `NONE` (default) does not |
| `ctaux.FOURPOINT_CHANNELS` | Channels of G4: `PH` (particle-hole), `PP` (particle-particle) or `BOTH` (default) |
| `ctaux.FOURPOINT_BINNING` | Binning analysis for the errors of G4 (default true). Without it G4 is faster to measure and its values are the same, but its errors ignore the autocorrelation and are too small if successive samples are correlated |
| `ctaux.NOMEGA4` | G4 at the fermionic frequencies −`NOMEGA4`, …, `NOMEGA4`−1 |
| `ctaux.NOMEGA4_BOSE` | G4 at the bosonic frequencies −`NOMEGA4_BOSE`, …, `NOMEGA4_BOSE` |

`ctaux` writes its measurements to `sim.h5` and returns G(K, iωn) and G(K, τ)
to `dca`. G(K, iωn) carries the high-frequency tail of the orders 1 to 3: with
the tail G0 = 1/(iω) + m1/(iω)² + m2/(iω)³ that `dca` sends and the
self-energy tail Σ = s0 + s1/(iω), with s0 = U (n − 1/2) and
s1 = U² n (1 − n) for the density n of the other spin on each site, it is
c2 = m1 + s0 and c3 = m2 + m1 s0 + s0 m1 + s0² + s1 (2 × 2 matrices in the
double unit cell).

## Two-particle measurement

With `ctaux.FOURPOINT_MEAS_TYPE = MEAS_SPIN_CHANNEL_VERTEX`, `ctaux` measures
the two-particle Green's function. For each configuration it computes the
two-frequency Green's function g(K1 ω1, K2 ω2) from M with two passes of
nonequispaced FFTs and obtains G4 from Wick's theorem for the configuration,
in four channels: particle-hole and particle-particle, opposite (`ud`) and
equal (`uu`) spins, averaged over both spins and over the momentum triplets
that the cluster symmetries map onto each other. `ctaux.FOURPOINT_CHANNELS`
selects the particle-hole (`PH`) or the particle-particle (`PP`) channels or
`BOTH`; measuring one of them halves the output and saves the time of the
other's contractions, but not that of g(K1 ω1, K2 ω2). It needs
`NMATSUBARA` ≥ `NOMEGA4` + `NOMEGA4_BOSE`. The observables in `sim.h5`, all
multiplied by the sign, are

- `G4_Q_K_Kprime_nu_omega_omegaprime_<channel>_<re|im>_<Q>_<K>_<K'>_times_sign`,
  `<channel>` one of `ph_ud`, `ph_uu`, `pp_ud`, `pp_uu` (those measured), for one triplet
  (Q, K, K') of each symmetry class, as vectors over
  (ν + `NOMEGA4_BOSE`) (2 `NOMEGA4`)² + (ω + `NOMEGA4`) 2 `NOMEGA4` + (ω′ + `NOMEGA4`);
- `G_omega_omega_<up|down>_<re|im><K1>_<K2>_times_sign`, g(K1 ω1, K2 ω2) at
  the fermionic frequencies −w, …, w−1, w = `NOMEGA4` + `NOMEGA4_BOSE`, as
  vectors over (ω1 + w) 2w + (ω2 + w).

The fermionic index n stands for ωn = (2n+1)π/β and the bosonic index ν for
2νπ/β. With the modes c_K = Σ_r e^{−iKr} c_r/√N of the N-site cluster, an
annihilator at ω carrying e^{iωτ} and a creator at ω carrying e^{−iωτ}, G4 is
N/β times the Fourier transform over all four times of

- `ph`: ⟨T c_{K↑}(ω) c†_{K+Q↑}(ω+ν) c_{K′+Q σ}(ω′+ν) c†_{K′ σ}(ω′)⟩,
- `pp`: ⟨T c_{K↑}(ω) c†_{Q−K′↑}(ν−ω′) c_{Q−K σ}(ν−ω) c†_{K′ σ}(ω′)⟩,

with σ = ↓ for `ud` and ↑ for `uu`. Its disconnected part in the particle-hole
channel is βN G(K, ω) G(K′, ω′) at Q = 0, ν = 0.

## Citations

`ctaux` asks users to cite the CT-AUX algorithm, Gull, Werner, Parcollet and
Troyer, EPL 82, 57003 (2008), and the review Gull et al., Rev. Mod. Phys. 83,
349 (2011), and for this implementation the submatrix updates, Gull et al.,
Phys. Rev. B 83, 075122 (2011). Users of the DCA loop should also cite `dca`.

With the two-particle measurement, `ctaux` adds the papers for the channels
it measures to the citations it prints at startup: for the particle-hole
channel Dong, Chen and Gull, Phys. Rev. B 100, 235107 (2019), and for the
particle-particle channel Chen, LeBlanc and Gull, Phys. Rev. Lett. 115, 116402
(2015) (the components `ctaux_ph`, `ctaux_pp` and `ctaux_ph_pp` of
`CITATIONS.yaml`). Without it, it asks for neither. `ctaux --citations` lists
the references without the two-particle measurement.

## Tests

`ctaux_exact_test` (in the `dmft` test component) runs `dca` for one iteration
with `ctaux` and compares with exact results:

- The isolated 2×2 Hubbard cluster (U = 4, MU = 0, BETA = 5, from the
  `ISOLATED` G0), in the normal state and the antiferromagnetic double unit
  cell, against exact diagonalization.
- The same cluster in the double unit cell with a staggered potential (CO,
  `dca.MU_STAG_INIT = 0.4`) and with a staggered field (AFM, `dca.H_INIT = 0.6`),
  where the off-diagonal blocks of G and of its tail are nonzero.
- A one-site cluster whose G0, written to `dca.G0_OMEGA_INPUT`, is that of an
  impurity level coupled to three bath levels away from half filling, against
  exact diagonalization of the four orbitals.
- At U = 0, G = G0 and its tail to rounding, for all frequencies, momenta,
  flavors and spins: the 2×2 cluster in the normal state, in the double unit
  cell with a staggered field (AFM) and with a staggered potential (CO), and
  the one-site cluster, all from the `FREE` G0.

The statistical comparisons are in units of the error bars: the densities and
double occupancy of each site, G(K, iωn) at the two lowest frequencies, and the
tail c2 and c3 of the returned G.

`ctaux_fourpoint_test` checks the two-particle measurement. It is an extensive
test, built only with `ALPS_BUILD_EXTENSIVE_TESTS=ON`; CI runs it weekly in the
Compatibility workflow.

- The isolated 2×2 Hubbard cluster at weak coupling (U = 1, MU = 0, BETA = 5),
  G4 of all four channels at every measured triplet and frequency against the
  exact two-particle Green's function of the cluster, from exact
  diagonalization.
- A one-site cluster with an impurity level coupled to three bath levels
  (U = 2), the particle-hole G4 against `g2w` of `ct-hyb-segment` for the same
  impurity. CT-HYB records `g2w` without error bars; the test runs it 16 times
  with different seeds and uses the error of the mean.
- `ctaux.FOURPOINT_CHANNELS`: with one seed, `PH` and `PP` measure only their
  channels, with values identical to those of `BOTH`, and each run prints the
  citations of the channels it measures, none without the measurement.
