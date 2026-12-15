# Eigenvector output of `fulldiag` and `sparsediag`

With `SAVE_EIGENVECTORS=1`, `fulldiag` and `sparsediag` write the eigenvectors
of every quantum number sector, and the basis they are expressed in, to the
task's result file (`<name>.task<n>.out.h5`). This page describes that layout
so that other programs can read it without ALPS. From Python,
`pyalps.loadEigenvectors` reads it.

Momentum sectors are not supported: with eigenvectors, use an open lattice or
set `TRANSLATION_SYMMETRY=false`.

## Layout, version 1.1

| Path | Type | Content |
| --- | --- | --- |
| `/spectrum/version/major`, `/spectrum/version/minor` | int | Layout version, 1 and 1. Version 1.1 adds `file` for per-sector files; a reader of 1.0 reads 1.1 files unchanged. Files with the earlier layout of ALPS 3.1.0 have no version group. A reader refuses a larger major version. |
| `/spectrum/site_type` | int [sites] | Site type of each site. |
| `/spectrum/site_basis/<type>/<QN>` | double [local states] | Value of quantum number `<QN>` in each local state of site type `<type>`. |
| `/spectrum/fermion_order/<type>` | string [ ] | The fermionic quantum numbers of site type `<type>`, in the order of their modes within a site (see Fermions below). Absent for a site type without fermions. |
| `/spectrum/sectors/<n>/sector/<QN>` | double | Value of each quantum number fixed in sector `<n>`. The group is present, possibly empty, in version 1.0 and later. |
| `/spectrum/sectors/<n>/quantumnumbers/<QN>` | string | The looped quantum numbers as text, for example `-7/2`. Absent when the run fixes the sector through a parameter. |
| `/spectrum/sectors/<n>/energies` | double [eigenvalues] | Energies in increasing order. |
| `/spectrum/sectors/<n>/basis/values`, `.../basis/shape` | int, uint64 [2] | Basis states, `shape` = [states, sites]. |
| `/spectrum/sectors/<n>/eigenvectors/values`, `.../eigenvectors/shape` | double, uint64 [2] | Eigenvectors, `shape` = [vectors, states]. |
| `/spectrum/sectors/<n>/file` | string | Only with `EIGENVECTOR_FILES=sector`: the file holding this sector's `basis` and `eigenvectors`, relative to the result file. |
| `/parameters/<name>` | | The run's parameters as given by the user, and the `SEED` the run used. |

Sector numbers `<n>` carry no meaning: identify a sector by its `sector`
group. Runs over momentum sectors, which cannot save eigenvectors, have
the same `sector` labels for every momentum; there only
`quantumnumbers/TOTAL_MOMENTUM` tells them apart. Names of quantum numbers in paths are encoded as in all ALPS HDF5 files
(`&#47;` for `/` and `&#38;` for `&`).

`values` holds the array flat in row-major order; reshape it with `shape`.
This is the convention of all ALPS array output, also of the `dmrg` MPS.
Complex eigenvectors (runs with `COMPLEX=1`, or the default
`TRANSLATION_SYMMETRY=true`) are stored as pairs of doubles, real part
first: `values` then has a trailing axis of length 2 and the attribute
`__complex__`.

## One file per sector

With `EIGENVECTOR_FILES=sector`, each sector's basis and eigenvectors go to a
file of their own, `<name>.task<n>.sector<k>.h5` next to the task's input
file, as soon as the sector is diagonalized, and are dropped from memory.
Use it when the vectors of all sectors together do not fit in memory; the
default, `single`, keeps everything in the result file.
Until the result file is written, the sector files carry the suffix `.part`,
so a rerun that is interrupted leaves the earlier result and its sector
files as they were.

In the result file, `basis` and `eigenvectors` of the sector are then HDF5
external links to `/basis` and `/eigenvectors` in that file, so every reader
above, h5py and `pyalps.loadEigenvectors` included, reads the layout
unchanged. Keep the files together: moving the folder is fine, but a result
file copied alone has energies and no vectors: `fulldiag_evaluate` still
computes the thermodynamics from it, with a warning, while
`pyalps.loadEigenvectors` stops with an error naming the missing file.

## Conventions

- **Local states.** Entry `i` of a basis row is the index of the local state of
  that site, in the order of `site_basis`: local states ascend in quantum
  numbers, the first declared quantum number varying slowest.
- **Basis states.** Row `r` of `basis` is one basis state; the rows are sorted
  with site 0 as the most significant digit.
- **Eigenvectors.** `eigenvectors[k, r]` is the amplitude of basis state `r` in
  the eigenstate of energy `energies[k]`. `NUMBER_EIGENVALUES=n` keeps the n
  lowest; there can be fewer vectors than energies.
- **Fermions.** A basis state with fermions is the product of creation
  operators in mode order applied to the empty state. Modes are ordered by
  site, and within a site as in `fermion_order` (`Nup` before `Ndown` in the
  `fermion` site basis). Within a sector of fixed particle number, a reversed
  operator order changes only the overall sign.
- **Lattice.** The file stores the lattice parameters (`LATTICE`, `L`, ...),
  not the graph. `printgraph` prints the sites and bonds for them.

## Reading the file without ALPS

```python
import h5py, numpy as np

with h5py.File("parm.task1.out.h5", "r") as f:
    for n, sector in f["spectrum/sectors"].items():
        labels = {q: v[()] for q, v in sector["sector"].items()}   # {'Sz': 0.0}
        basis = sector["basis/values"][()].reshape(sector["basis/shape"][()])
        vectors = sector["eigenvectors/values"][()]
        if "__complex__" in sector["eigenvectors/values"].attrs:
            vectors = vectors[..., 0] + 1j * vectors[..., 1]
        vectors = vectors.reshape(sector["eigenvectors/shape"][()])
        energies = sector["energies"][: len(vectors)]
```
