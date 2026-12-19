# CI change detection

The CI workflow checks the areas defined in `areas.json`. `fingerprint.py`
compares the complete PR diff against its base (master pushes pass no base, so
every area runs unless its exact fingerprint already passed), then hashes each
area's inputs, configuration, and runner image.
Successful jobs save an exact-key pass marker; compiler caches are separate
and never establish that tests passed.

Comment-only changes can reuse native or packaging evidence. Static checks
compare raw bytes. Unsupported or ambiguous syntax falls back to raw bytes;
unknown paths, file additions/deletions, missing history, and Git errors cause
checks to run. Citation authorities and generated snapshots are raw global
inputs. The manual `force` input bypasses pass markers and area selection.

Run the detector's tests without external dependencies:

```sh
python3 -m unittest discover -s tests/ci -p 'test_fingerprint.py'
python3 .github/scripts/ci/fingerprint.py --check-workflow .github/workflows/ci.yml
```

The `mpi` preset registers GoogleTest executables through
`alps_add_mpi_gtest` in `cmake/ALPSTesting.cmake`. Each executable runs at two
and three ranks, with isolated working directories and per-rank reports.
Communicator and process-group tests additionally run at four ranks.
See [the MPI testing guide](../../../tests/mpi.md) for the tested contracts and limits.

This pipeline is adapted from [skilledwolf's PR #166 branch](https://github.com/skilledwolf/ALPS/tree/b5e6f650408bafd8fba77a3dfcc04426f009f4fa).
Compatibility runs weekly, manually and before release publication; see
[Workflows](#workflows).

## Workflows

Pull requests and master pushes report an aggregate `CI` check; a master run superseded by a newer push is cancelled and reports none. The [PR workflow](../../workflows/ci.yml) selects affected areas: static/helper checks, Linux native and editable Python tests, MPI integration, macOS native tests and SDK consumers, a Debug build of library and applications with assertions enabled, native sanitizers, and Linux wheel packaging. It uses binary dependency packages where available and compiler caches to reduce repeated builds.

Each area fingerprints its source, tests, build configuration and runner image. A successful matching fingerprint can skip a repeated check; missing history, unknown paths or uncertain parsing cause checks to run. Citation metadata and generated snapshots invalidate all areas. Use the workflow's manual `force` input to run every area regardless of recorded passes.

The [Compatibility workflow](../../workflows/compatibility.yml) runs weekly and on demand. It checks minimum supported dependencies, extensive C++20/OpenMP tests, C++23, MPI-enabled Python, additional macOS platforms, installed tutorials, and the full manylinux/musllinux/macOS wheel matrix on CPython 3.10–3.15. PR packaging builds manylinux wheels and tests Python 3.10, 3.11, 3.12, 3.14 and 3.15; SDK consumers compile once per wheel platform, while newer interpreters check the reused abi3 artifact. Fresh-runner wheel imports and two-rank MPI adapter tests remain separate checks.

Release tags run Compatibility before publication through the [release workflow](../../workflows/build_wheels.yml). Its existing filename is retained for the PyPI trusted publisher. Manual release validation does not publish. Local editable tests do not replace repaired-wheel or platform validation.
