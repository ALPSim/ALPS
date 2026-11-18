# ALEA v2

`ALPS::aleav2`, ALEA v2, is the ALEA library of the
[ALPS Core Libraries](https://github.com/ALPSCore/ALPSCore): accumulators for
mean, variance, covariance, autocorrelation and batch statistics, error
propagation, and result serialization. It is copied from ALPSCore at commit
`7146b9e1f017938a94e5dae35d88467cc5ba7969` (2026-09-25). Its include spellings
are ALPSCore's: `<alps/alea.hpp>` and `<alps/alea/*.hpp>`, in namespace
`alps::alea`.

ALPS's own ALEA, in [alea/](../alea/) with `<alps/alea.h>` and
`<alps/alea/*.h>`, remains the default. It is unchanged and not deprecated.
Nothing in ALPS uses ALEA v2 yet, and the two will be swapped only after a
conformance suite passes on both. Only the names ALPS owns say v2: this
directory, the target `ALPS::aleav2`, the SDK component `aleav2` and the test
names. The two libraries share the include prefix and namespace without
sharing a file name, and one program can use both; `aleav2_coexistence`
checks this, including both kinds of result in one archive.

## Building and linking

ALEA v2 needs [Eigen](https://eigen.tuxfamily.org) 3.3 or newer; it was tested with
Eigen 5.0.1. ALPS itself requires Eigen, so `ALPS::aleav2` is always built. An
installed SDK provides it as a separate component:

```cmake
find_package(ALPS CONFIG REQUIRED COMPONENTS aleav2)
target_link_libraries(app PRIVATE ALPS::aleav2)
```

ALEA v2 stores results through ALPS's `alps::hdf5::archive`
([`hdf5_serializer`](include/alps/alea/hdf5.hpp)).

In an MPI build, `<alps/alea.hpp>` also includes ALPSCore's
[`mpi_reducer`](include/alps/alea/mpi.hpp), which combines accumulators across
ranks through `<alps/alea/mpi.hpp>` and ALPSCore's `<alps/utilities/mpi.hpp>`
from `ALPS::utilities`; `ALPS::aleav2` then links MPI. Serial builds install
neither header.

## Observables of a simulation

[`<alps/alea/observables.hpp>`](include/alps/alea/observables.hpp) is ALPS code
on top of the imported accumulators and is what a simulation is meant to use:
sets of named observables (scalars and vectors, with a binning analysis and 128
bins in time order unless declared without), signed observables, integer
histograms, results with mean, error, autocorrelation time and convergence
flag, functions of results by jackknife, merging of runs and reduction over MPI
ranks. A function of results is always one jackknife over measured bins, also
when it is built step by step, and is an error when an operand has no bins or
the bins do not line up. The header does not include Eigen. It is declared in
`<alps/alea/observables.hpp>` only, not through `<alps/alea.hpp>`. Nothing in
ALPS uses it yet; `tests/statistics/observables.cpp` holds it to the answers of
the conformance tests. Observables are real-valued for now.

[`<alps/alea/observables_io.hpp>`](include/alps/alea/observables_io.hpp) stores
them: `save_results` writes the layout of [SCHEMA.md](SCHEMA.md), `load_results`
reads it and the result files of ALPS 2 to 3.1, `save_checkpoint` and
`load_checkpoint` let a simulation continue bit for bit, and `pack` and `unpack`
carry results between processes. Results read from a file return the stored
numbers and can enter functions of results when the file has bins; they cannot
be merged or continued. `tests/statistics/observables_files.cpp` and
`frozen_files.cpp` check this, the latter against a file written by ALEA.

## Provenance

The imported revision is under the MIT license in [LICENSE.TXT](LICENSE.TXT).
The imported copyright and license notices are retained in [COPYRIGHT.TXT](COPYRIGHT.TXT) and [LICENSE.TXT](LICENSE.TXT). The SDK installs both under `share/alps/licenses/aleav2/`. Publication pointers in imported comments have been removed; the source relationships below refer to the remaining code.

| ALPSCore path | Here | Relationship |
| --- | --- | --- |
| `alea/include/alps/alea.hpp` | `include/alps/alea.hpp` | Copied |
| `alea/include/alps/alea/**` | `include/alps/alea/**` | Copied with the local changes listed below; `mpi.hpp` is installed only by MPI builds |
| `alea/src/*.cpp` (13 files) | `src/` | Copied with the local changes listed below; the hypothesis-test fixes in `testing.cpp`; `galois.cpp` removed |
| `utilities/include/alps/common/view.hpp` | `include/alps/common/view.hpp` | Copied |
| `utilities/include/alps/serialization/{core,eigen,util}.hpp` | `include/alps/serialization/` | Copied, except that `core.hpp` gains an include (see below) |
| `alea/test/*.cpp` (10 files), `alea/test/dataset.hpp` | `tests/` | Copied with local regression cases in `transform.cpp` and `compare_test.cpp`; `model.cpp` follows the new return type of `internal::pool_var` |
| `utilities/include/alps/testing/near.hpp` | `tests/support/alps/testing/near.hpp` in the repository root | Adapted to enforce absolute matrix tolerances; shared test support |
| `COPYRIGHT.TXT`, `LICENSE.TXT` | here | Copied |

ALPSCore keeps `view.hpp` and the serialization headers in its utilities
module. In ALPS only ALEA v2 uses them, so they live here, at ALPSCore's include
spellings.

The CMake files, `tests/coexistence.cpp`, `tests/testing.cpp` and this README are ALPS's own.

### Local changes

`transformer.hpp` corrects an inherited dimension reversal: a rectangular matrix
maps its column count to its row count. The added `jacobian.rectangular` test
checks both expanding and contracting transformations, their Jacobians and
transformed means.

`propagation.cpp` supplies a positive, coordinate-scaled finite-difference step
when `jacobian` receives zero, as automatic propagation does for constant
observables. Nonzero steps retain their existing behavior. `propagation.hpp`
documents this extension. Regression tests check the Jacobian at zero and large
coordinates and preserve zero variance through identity transformations for
variance, covariance, autocorrelation and batch results.

The hypothesis tests (`testing.hpp`, `src/testing.cpp`, `internal/pooling.hpp`)
are corrected; `tests/testing.cpp` checks them against hand-computed statistics
and their false-alarm rate:

- A result with a covariance is rotated into its principal axes with the
  adjoint of the eigenvectors. The imported code multiplied a column by a
  matrix, which is undefined for more than one component, and returned a
  dangling reference to a `cov_result`'s covariance.
- `test_mean(result1, result2)` uses the covariance of the difference of the
  means, C1/N1 + C2/N2, with the Krishnamoorthy-Yu degrees of freedom (Welch's
  test for one component). The imported pooled form assumed equal variances,
  divided only one of the two covariances by the degrees of freedom, and
  took N1 N2/(N1 + N2) observations.
- `t2_result::pvalue()` is two-sided for more than three components: twice
  the smaller tail. It returned the smaller tail, which rejects twice as often
  as the level says, and 1 instead of NaN when there were too few
  observations. For three or fewer components it is the upper tail, as
  before. It is 1 when nothing is left to test (exact results that agree).
- Exact components (constants, and components related by a symmetry or sum
  rule, which make the covariance singular) are those the measurement
  computes to within `atol + rtol |x|`, in the units of the data, with
  |x| = sqrt(var + mean^2) per component; `test_mean` takes `rtol` (default
  64 eps) and `atol` (default 0), and adds the rounding of the accumulation
  (2 count eps). The covariance is scaled per component by |x| before the
  exact directions are found as its numerical null space for these
  tolerances, so the test does not depend on the units of any component.
  An exact direction is dropped if the difference along it is within the
  tolerance, and otherwise tested with the largest variance the data cannot
  tell from zero.
- With too few observations for Hotelling's T^2 (no more than the tested
  directions plus one, or, for two samples, fewer than 1.5 per direction in
  the smaller one), `test_mean` tests each component separately, with a
  t-test (Welch's for two samples), and takes Bonferroni's p-value, p times
  the smallest one for p components (`t2_result::bonferroni()`). It needs no
  covariance and only two observations, and whatever the correlation of the
  components it rejects a correct result at most as often as the level says,
  for one sample of Gaussian data exactly. T^2 returned NaN for one sample,
  and for two samples with the larger variance in a sample with fewer
  observations than components it rejected far more often than the level
  (47% at 5% for 40 components, 20 and 30 observations, variances 9 and 1).
  The test finds a few components that are off much better than a test of
  all components together, and small shifts of all components much worse:
  in simulations with 40 components and 20 observations, at a level of
  1e-3, one component off by 5 standard errors was found 37% of the time,
  against 0% to 23% with the test of Srivastava and Du (2008), the sum of
  the squared components that an earlier version of this change used; all
  components off by 0.5 standard errors 0.2% to 0.5% of the time, against
  3% to 5% for independent components and 0% to 1% for correlated ones.
  That test also rejected up to 6 times too many correct results at 1e-3.
- Two samples with fewer than 1.5 observations per direction keep T^2 if
  they have equal numbers of observations and neither has more than 0.9 of
  the variance of the difference (averaged over the components): 3.9% to
  5.5% are then rejected at 5% in simulations. T^2 rejected up to 14% with
  unequal numbers (4 components, 5 and 100 observations) and 99% (20
  components, 14 and 200, variance ratio 9).
- `t2_result::reliable_to()` is the smallest p-value that can be taken at
  face value: 0 for one sample, whose tests are exact; for two samples it
  depends on the smaller sample, whose Welch degrees of freedom are
  approximate, worst when it has the larger variance. In simulations of
  that case one Welch test rejected correct results within twice the level
  down to 1e-2 with 3 observations, 1e-3 with 4 to 6, and 1e-4, the
  smallest level checked, from 7 on; the per-component test multiplies this
  by the number of components. A test suite can compare its level with
  `reliable_to()` and treat a smaller p-value with care, or require more
  observations.

The shared `near.hpp` helper now enforces an absolute error bound for each matrix
entry instead of a relative matrix norm. `compare_test.cpp` adds regression
coverage; the [test-support README](../../../tests/support/README.md) records
the adaptation.

`autocorr_result` takes its error, variance and autocorrelation time from the
highest level with at least 128 batches instead of 1024, and the minimum is an
argument (`stderror(min_batches)` and so on). With 1024, the batches were short
enough to under-report the error of a strongly correlated series by 20% in the
conformance tests. `tau()` is NaN, not zero, when no level above the lowest
qualifies, and is measured in batches of the lowest level. `converged()` reports
whether the error has stopped growing with the batch size, by the rules of the
ALPS 2 binning analysis. `tests/statistics/ar1_known_answers.cpp` checks all
three.

`batch_acc` keeps its batches in the order of the series and of equal size:
samples fill one batch after the other, and when all are full, neighbours are
added and the batch size doubles. The imported code reused the freed batches in
an order given by a Galois sequence (`internal/galois.hpp`, removed with
`src/galois.cpp` and `tests/galois.cpp`), which left batches of two sizes out of
time order. Merging a result into an accumulator appends the
batches instead of adding them batch by batch, so the batches grow with the
pooled statistics; the imported code mixed unrelated stretches of the series and
kept the batch size of a single run. Reducing results over MPI ranks gives each
rank its share of the batches, so that ranks that disagree show in the error;
the memory does not grow with the number of ranks. With more ranks than batches,
neighbouring ranks add up their whole runs. The imported code added the i-th
batches of all ranks, which hides a difference between them. `batch_data`
records the batch size, and the serialized result stores it as `@batch_size`.
`tests/statistics/same_stream.cpp` and `merge.cpp` check this.

Merging an `autocorr_result` into an `autocorr_acc` works for runs of different
lengths. The imported code gave added levels the batch size of the lowest level
and did not update the sample count, which left the accumulator unusable when
the result had more levels, and left the samples of a shorter result out of the
higher levels. Added levels now continue the hierarchy. The lowest level holds
every sample; the levels above it hold only full batches, in a single run as
well as after merging or `autocorr_result::reduce`. The imported code entered
the unfinished batch of every run into the variance with the same weight as a
full one, which made the error of 32 to 127 merged runs up to 40% too large.
`tests/statistics/merge.cpp` and `mpi_reduce.cpp` check this.

The five accumulators can be saved while running and continued later:
`save_state` and `load_state` write and read everything, including unfinished
batches, through the same serializers as results. A state carries a version
(`@alea_state`) and the accumulator type, is refused by any other version, and
is not a result format. `tests/statistics/hdf5_roundtrip.cpp` checks that a
resumed run ends bit for bit where an uninterrupted one does.

`propagation.hpp` no longer declares `sampling_prop` and `bootstrap_prop`. The
imported code declared them without an implementation.

Three imported headers relied on their includers for some declarations. Each
now includes what it needs, so it compiles on its own, and a comment marks the
addition:

- `alps/alea/convert.hpp` includes `mean.hpp`, `variance.hpp`, `covariance.hpp`
  and `batch.hpp`. They define the results it joins and give `var_result` and
  `cov_result` their default strategy arguments.
- `alps/alea/internal/outer.hpp` includes `<cassert>`; GCC rejects it otherwise.
- `alps/serialization/core.hpp` includes `<cstdint>`. On Linux, nothing else it
  includes declares `uint32_t` and `uint64_t`.

The test registration also differs:

- ALPS runs each GoogleTest case as its own CTest test, so the `twogauss` cases,
  which all write `twogauss.hdf5`, share a CTest resource lock.
- `mpi_twogauss` keeps its own `main()` and runs on 2 and 3 ranks. ALPSCore ran
  it on `ALPS_TEST_MPI_NPROC` ranks, 1 by default.
- The tests' `TYPED_TEST_CASE` deprecation warnings are silenced.
