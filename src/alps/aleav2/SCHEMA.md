# Result schema for Monte Carlo observables

`alps::alea::save_results` writes this layout and `load_results` reads it. The
simulations of ALPS still write the layout of the legacy classes. The
conformance tests in `tests/statistics` are written against this file.

ALPS has three implementations of Monte Carlo statistics today: the legacy
classes behind `<alps/alea.h>`, `alps::accumulators`, and this directory. They
store results in three different HDF5 layouts. The plan is to keep one
implementation (this one, with an ALPS observable layer on top) and one layout.
This file defines that layout and the rules the implementation follows.

## Design rules

1. **Safe defaults.** The default error of an autocorrelated observable is
   taken from the longest bin length that still has at least 128 bins. This is
   the rule the legacy classes and `alps::accumulators` use. If no bin length
   above 1 qualifies, the autocorrelation time is NaN and the result is marked
   as maybe converged. A naive error is never reported with tau = 0.
2. **Equal-length, time-ordered bins.** An observable keeps up to B bins of
   equal length plus one partial bin. When the bins are full, neighbours are
   merged and the bin length doubles. Merging runs concatenates their bins.
3. **One default per observable:** count, mean, error, tau and convergence flag
   from a binning analysis, plus 128 bins for jackknife. An observable can be
   declared without bins.
4. **Textbook estimators.** The standard error from M bin means is
   sqrt(sum of squared deviations / (M (M - 1))). The legacy classes multiply
   this by sqrt(N / (N - 1)) for N samples; that factor is not kept.
5. **Functions of results are jackknife over aligned bins, or an error.**
   `a * b`, `a / b` and `f(a)` need bins on every operand, with equal counts and
   lengths. There is no fallback that
   treats operands as uncorrelated.
6. **Results and checkpoints are different things on disk.** Results follow this
   schema. Checkpoints hold the state needed to continue a run and carry no
   compatibility promise between releases.
7. **One vocabulary.** The legacy class names are not kept as aliases.
8. **Sizes are learned at the first sample,** as with legacy vector
   observables.

## Results

One group per observable, in the places results are stored today, for example
`/simulation/results/<name>` and
`/simulation/realizations/0/clones/<n>/results/<name>`.

| Path | Compared with 3.1 | Content |
| --- | --- | --- |
| `@alea_schema` | new | integer, `1` |
| `@kind` | new | `scalar`, `vector` or `histogram` |
| `@value_type` | new | `real` |
| `count` | unchanged | number of samples |
| `mean/value`, `mean/error` | unchanged | scalar, or 1-d array for a vector |
| `mean/error_convergence` | unchanged | 0 converged, 1 maybe converged, 2 not converged |
| `variance/value` | unchanged | variance of a single sample |
| `tau/value` | unchanged | integrated autocorrelation time; NaN if not available |
| `labels` | unchanged | labels of vector components |
| `timeseries/data`, `@binsize`, `@binningtype` | see below | time-ordered bin means |
| `timeseries/count` | new | samples in each bin; only if the bins differ in length, as after a reduction of runs of different lengths |
| `@cannotrebin` | see below | `0`, if there are bins |
| `jacknife/data`, `@binsize`, `@binningtype` | see below | the jackknife of a function of results |
| `jacknife/count` | new | as `timeseries/count` |
| `@nonlinearoperations` | unchanged | `1`, with `jacknife/data` |
| `@sign`, and the sibling `"<sign> * <name>"` | unchanged | signed observables |
| `histogram`, `@min`, `@max`, `@stepsize` | unchanged | integer histograms |
| `binning/binsize`, `binning/error` | new | error of the mean at each bin length |

`timeseries/data` holds bin means. In 3.1 files it has two meanings: evaluated
results that pyalps wrote (also those of ALPSCore) hold bin means there and mark
the group with `@cannotrebin`, while observables as measured, and results that
an evaluator of the scheduler wrote, hold bin sums. The reader tells the cases
apart by `@alea_schema` and `@cannotrebin`, as ALEA's `mcdata` did. An evaluator
does not record the bin length either; it is then `count` over the number of
bins. ALPS 3.1 takes the bins of a group without `@cannotrebin` for sums, so
schema 1 writes that attribute too.

A time series observable of pyalps stores every sample, as bins of length 1.
Functions of results take such a series in at most 128 longer bins, since
consecutive samples are not independent.

A function of results has `@nonlinearoperations` (or, in 3.1 files,
`@cannotrebin`) set to 1 and its jackknife in `jacknife/data`: the estimate J0
from all k bins, then the estimates Ji without bin i. The reader takes the values
k J0 - (k - 1) Ji for its bins, so that it can enter further functions; without
`jacknife/data` it has none. Functions in 3.1 files also have the function of
each bin in `timeseries/data`, which is not used: the mean of these is not the
function of the means.

No longer written, because they are internals of one implementation: `sum`,
`sum2`, `timeseries/logbinning`, `timeseries/logbinning2`,
`timeseries/logbinning_lastbin`, `timeseries/logbinning_counts`,
`timeseries/partialbin`, `timeseries/partialbin2`, `timeseries/data2`.
`binning/*` carries what `pyalps.loadBinningAnalysis` computes from them.

The convergence flag follows the legacy classes (`SimpleBinning::converged_errors`).
Let e be the error at the chosen bin length. The errors at the three next
shorter bin lengths are looked at in turn, shortest first: one that is at least
e sets the flag to converged, one below 0.824 e sets it to not converged, and
one below 0.9 e sets it to maybe converged unless it is already not converged.
With fewer than four bin lengths the flag is maybe converged.

A function of results is not better converged than any of its operands. Its
error comes from a jackknife over bins, which has no shorter bins to compare
with, so its flag also depends on the correlation r of neighbouring bins: with
n bins it is not converged for r above 0.2 and above 2.5 / sqrt(n), and maybe
converged for r above 0.1 and above 1.65 / sqrt(n), or with fewer than 32 bins.

## Checkpoints

Restart state is stored beside the results, not inside them: scheduler and
parapack clones keep it in
`/simulation/realizations/0/clones/<n>/measurements/<name>`.

`measurements` carries `@alea_state` (an integer version), and each observable
in it its `@kind`.
A checkpoint with another version is refused with a message that says so. The
version is raised whenever the state changes.

## Readers

- Schema 1 files.
- Files written by ALPS 2.x to 3.1: the kind is inferred from the datasets that
  are present, as the legacy reader does, and `mean/value`, `mean/error`,
  `tau/value` and the convergence flag are returned as stored.
  `tests/statistics/fixtures/legacy_observables.h5` is such a file, with the
  numbers a reader must return in `legacy_observables.expected`.
- `pyalps.loadMeasurements` needs `count`, `mean/*` and `timeseries/data`, which
  do not change. `pyalps.loadBinningAnalysis` reads `binning/*` from schema 1
  files and keeps its existing code for older files.

## Changes a user can see

- Error bars change by a few parts in a thousand (rule 4, and samples after the
  last full bin are not dropped). The bins in a file are the full ones only, so
  a function of results that were read from it differs slightly from the same
  function in the simulation.
- A short run reports NaN for tau and "maybe converged" where the unrepaired code
  in this directory reports the naive error (rule 1).
- Scripts that read `sum`, `sum2` or `timeseries/logbinning*` directly from a
  result file need to use `binning/*` or the pyalps loaders.
