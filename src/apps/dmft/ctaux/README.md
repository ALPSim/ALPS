# CT-AUX

`ctaux` is the continuous-time auxiliary-field quantum Monte Carlo impurity
solver for cluster problems, with submatrix updates. It solves the cluster
impurity problem of the dynamical cluster approximation (DCA) in the normal
state and in the antiferromagnetic and charge-ordered double unit cell
frameworks. A one-site cluster gives single-site DMFT on the lattice
dispersion.

## Provenance

This code was developed by Emanuel Gull, with contributions from Xinyang Dong,
James LeBlanc, Sergei Iskakov and Philipp Werner.

It comes from the CQMP research code
[CQMP/CTAUX_SUB_NGS](https://github.com/CQMP/CTAUX_SUB_NGS) (private), branch
`Disorder` at commit `7d91a9b`. The following changes were made for the release:

- Optical conductivity and Raman, four-point vertex, chi(tau) and static
  susceptibility, and Gaussian measurements, Wang–Landau sampling, disorder,
  and the separate single-site loop (`SC_LOOP`) were removed, as was code
  that could not run (the self-energy (W) measurement and the real-space
  measurement of G(iω)).
- `dgemc`, a routine from Kazushige Goto's optimized BLAS (Copyright The
  University of Texas, 2005), was replaced by an independent implementation.
- The code was relicensed under MIT.
