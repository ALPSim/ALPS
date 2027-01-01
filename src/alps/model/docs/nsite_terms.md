# n-site terms

Terms acting on more than two sites. Supported by exact diagonalization
(`fulldiag`, `sparsediag`) and by `dmrg`. Other applications refuse a model
that has n-site terms, and every application refuses one on a lattice that
defines no n-site groups, or whose groups' types match none of the terms.

## Lattice

An `<NSITE>` is an ordered group of distinct sites. It is stored next to the
graph; it does not add bonds.

In a unit cell, each `<SITE>` is a vertex plus a cell offset, as for the
`SOURCE`/`TARGET` of an `<EDGE>`. N-site groups with a site off an open boundary
are dropped.

```xml
<UNITCELL name="ladder cell" dimension="1" vertices="2">
  ...
  <NSITE type="0">
    <SITE vertex="1" offset="0"/>   <!-- role i -->
    <SITE vertex="2" offset="0"/>   <!-- role j -->
    <SITE vertex="2" offset="1"/>   <!-- role k -->
    <SITE vertex="1" offset="1"/>   <!-- role l -->
  </NSITE>
</UNITCELL>
```

In a `<GRAPH>`, sites are vertex ids (1-based):

```xml
<NSITE type="3"><SITE id="1"/><SITE id="4"/><SITE id="2"/></NSITE>
```

## Model

The `sites` attribute names the roles. They are bound to the n-site group's sites
in order.

```xml
<NSITETERM type="0" sites="i j k l">
  K*(cdag_up(l)*cdag_down(k)*c_down(j)*c_up(i) + cdag_up(i)*cdag_down(j)*c_down(k)*c_up(l))
</NSITETERM>
```

- The term is any operator expression over the site basis operators and the
  bond/site operators of the library, like a `BONDTERM`. The number of roles
  must match the n-site group size. N-site groups may have 2, 3, 4 or more sites.
- A power of site operators with a nonnegative integer exponent, a number
  or a parameter, is the repeated product in the written order:
  `(A+B)^2` is `A*A + A*B + B*A + B*B` and `n(i)^0` is 1. Other exponents are
  refused with an error, as are site operators used as the argument of a
  function, such as `sqrt(n(i))`.
- Dividing by a site operator, as in `1/n(i)` or `n(j)/n(i)`, is refused with
  an error, also in site and bond terms. Dividing by numbers and parameters
  works.
- Without a `type` attribute the term applies to every n-site group type, and `#`
  is replaced by the type, as for site and bond terms. An n-site group type with no
  matching term contributes nothing.
- Fermion signs follow the operator order in the term string and the ALPS
  site order (Jordan-Wigner over sites in index order, up before down on a
  site), the same convention as bond terms.
- N-site terms cannot carry disorder: `random()`, `gaussian_random()`,
  `normal_random()` and `integer_random()` are refused with an error, also
  when they enter through a parameter.
- Terms need not conserve particle number. If a term maps a basis state out of
  the sector set by `CONSERVED_QUANTUMNUMBERS`, the run stops with an error
  instead of dropping the matrix element.

## Bosons and cutoffs

Boson site bases work as well; there is no sign. The local range is the site
basis's own `0 <= N <= Nmax`. `Nmax` must be set: with its default of
`infinity` the basis cannot be built and the run stops.

Each operator is truncated: `bdag` on `N = Nmax` gives zero, so a matrix
element that would take a site above `Nmax`, even in an intermediate step, is
dropped. For example `b(i)*bdag(i)` on `N = Nmax` gives 0, not `Nmax+1`.

If an n-site term changes a quantum number whose range is set by such a
cutoff parameter (e.g. `K*(bdag(i)*bdag(k) + b(k)*b(i))` changes `N`), the
results depend on the cutoff, and ALPS prints a warning once:

```
Warning: an <NSITETERM> changes the total N, whose local range is cut off at
N <= Nmax = 2. ... check convergence in Nmax.
```

Leave `N` out of `CONSERVED_QUANTUMNUMBERS` for such terms. Fixed ranges
(fermions, hard-core bosons) and ranges set by another quantum number (`Sz` in
`-S..S`) are not cutoffs and give no warning.

## DMRG

`dmrg` takes the same input. Each product in the term becomes one DMRG term
with one operator per site; operators that fall into the same block are
combined and carried along as block operators, as for bond terms between
distant sites. `dmrg` refuses a term that changes the total of any quantum
number, whether or not it is in `CONSERVED_QUANTUMNUMBERS`.

- The DMRG site order is the ALPS site order. n-site groups may span any
  sites, but terms between distant sites need more states for the same
  accuracy.
- Every distinct product is a separate term with its own block operators, so
  the cost grows with the number of products (for a molecular Hamiltonian,
  O(N^4) in the number of orbitals).
- `dmrg` needs at least 4 sites, for any model.

## Export to FCIDUMP

`alps2fcidump` writes a fermion model (one spin-1/2 orbital per site, e.g.
`BASIS "fermion"`) with its site, bond and n-site terms as an FCIDUMP file,
the integral format read by quantum chemistry ED, CI and DMRG codes (PySCF,
Molpro, Block2, Dice, NECI, ...):

```
alps2fcidump parm FCIDUMP
```

`parm` is an ordinary ALPS parameter file (`LATTICE`/`GRAPH`, `MODEL`,
couplings, libraries). `Nup_total` and `Ndown_total` give `NELEC` and `MS2`,
or `N_total` and `Sz_total` with a basis such as `"alternative fermion"`;
without them, half filling is written. With `TOTAL_MOMENTUM` the file is still
the real-space Hamiltonian. The export sets `Nup_total`, `Ndown_total`,
`N_total` and `Sz_total` for each sector it builds, so couplings must not
refer to them: `mu="(Nup_total+Ndown_total)/4"` would be exported as
-N^2/4, which equals the model only at that filling.

The same export is a parameter of `fulldiag` and `sparsediag`:
`FCIDUMP="file"` writes the model to `file` before it is diagonalized, with
the same checks. A model that FCIDUMP cannot hold stops the run with the
reason. Each task of a job needs its own `FCIDUMP`; a job in which two tasks
name the same file fails before any task runs. A task that sets only one of
`Nup_total` and `Ndown_total`, to scan the other's sectors, gets a note and
the `NELEC` and `MS2` of the other parameters or of half filling; `alps2fcidump`
refuses it.

The integrals are read off the matrix ALPS builds, in the sectors with at most
one up and one down electron, so they follow ALPS's operator definitions and
fermion signs. Orbital `p` is site `p` (ALPS order, 1-based). A constant term
of the model becomes `E_core`. ORBSYM is all 1.

FCIDUMP holds only a spin-independent two-body Hamiltonian whose (pq|rs) has
the 8-fold symmetry of real orbitals. The tool rebuilds every sector with up
to four electrons (`--check N`) from the integrals and compares it with
ALPS's matrix; if they differ, or a symmetry fails, it writes nothing and
says why. Refused, for example: spin models, a Zeeman field, terms such as the
walkthrough's `K` term that act on up and down electrons differently,
three-body terms, and singlet pair hopping between bonds, which is
spin-independent but has (pq|rs) != (qp|rs).

The check builds ALPS's matrix in the sectors with four electrons, about n^4/4
states for n orbitals, which dominates the export beyond about 30 orbitals.
`--check 3` still catches three-body terms; `--check 2` checks only the
sectors the integrals are read from. Below 4, a site or bond term on more than
N electrons, such as `n_up*n_down` on one site times `n` on the other with
`--check 2`, is left out of the file without an error. An `<NSITETERM>` with a
product that acts on more than N electrons at once, such as `n_up*n_down` on
two sites times `n_up` on a third with the default N = 4, is refused as well.

A worked example (one 2x2 plaquette followed through the local table and the
matrix fill), the benchmarks against QDK CASCI and exact results, and the
scripts that produced them are in [`n_body_terms/`](n_body_terms/README.md).

### Spin-orbital FCIDUMP

`alps2fcidump --general` writes models that the restricted file refuses
because they mix or split the two spins (spin-orbit coupling, Zeeman and
transverse fields, spin-dependent hopping or `U`), with real or complex
couplings (`I` is the imaginary unit in model expressions):

```
H = E_core + sum_PQ h_PQ a+_P a_Q + 1/2 sum_PQRS g_PQRS a+_P a+_R a_S a_Q
```

over the 2n spin orbitals `P = 2*(site-1) + spin + 1` (up before down, 1-based).
The file uses block2's general-spin layout: `IGENERAL=1` and `ITGENERAL=1`,
`NORB` = 2n, the nonzero `g_PQRS` and `h_PQ`, then `E_core` if it is nonzero.
A complex value is written `re im p q r s` and a real one `value p q r s`, in
the same file; a real or imaginary part at or below `--cutoff` counts as 0.
block2 reads it in its `SGF` (real) and `SGFCPX` (complex) modes.

A model that mixes the spins needs a `BASIS` that fixes `N` alone, e.g.
`<CONSTRAINT quantumnumber="N" value="N_total"/>` on the `"alternative
fermion"` site basis; `N_total` gives `NELEC`. A basis that fixes `Nup` and
`Ndown` (`"fermion"`) is also accepted, for models that keep each spin
(ALPS refuses to build a term that leaves those sectors).

The integrals are read off ALPS's complex matrix with N = 0, 1 and 2
electrons. Two electrons fix only `g_PQRS - g_PSRQ`, and `g_PQRS`, `g_RSPQ`,
`-g_PSRQ` and `-g_RQPS` are the same operator, so the file holds each term
once, with `P < R` and `Q < S`. A spin-independent interaction therefore does
not appear as `(pq|rs)` repeated over the spins. A non-Hermitian one- or two-body part is refused.
The check is the same as above, over N-electron sectors, but here the sector
with four electrons has all C(2n,4) states. For a chain of 30 sites (60 spin
orbitals) the export takes about 13 s and 1.5 GB, almost all of it that
sector; with `--check 3` it takes about 4 s and 0.3 GB.

`alps2fcidump --unrestricted` writes a model that conserves `Nup` and `Ndown`
separately but need not treat the two spins alike (spin-dependent hopping
phases, fields along z), real or complex, in block2's unrestricted layout:
`IUHF=1`, `IGENERAL=1`, `ITGENERAL=1`, `NORB` = n sites, and the sections
`v^aa`, `v^bb`, `v^ab`, `h^a`, `h^b`, each ended by `0 0 0 0 0`, then `E_core`.
The `v^ab` line `i j k l` stands for `v a+_{i up} a+_{k dn} a_{l dn} a_{j up}`.
block2 reads it in its `SZ` mode (with `CPX` for a complex file), which keeps
`Nup` and `Ndown` fixed. A term that flips a spin is refused. Either `BASIS`
above works.
