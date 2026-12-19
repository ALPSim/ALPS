# CI workflows and change detection

## Workflows

Pull requests and master pushes report an aggregate `CI` check; a master run superseded by a newer push is cancelled and reports none. The [PR workflow](../../workflows/ci.yml) selects affected areas: static/helper checks, Linux native and editable Python tests, MPI integration, macOS native tests and SDK consumers, a Debug build of library and applications with assertions enabled, native sanitizers, and Linux wheel packaging. Use its manual `force` input to run every area regardless of recorded passes.

The [Compatibility workflow](../../workflows/compatibility.yml) runs weekly and on demand. It checks minimum supported dependencies, extensive C++20/OpenMP tests, C++23, MPI-enabled Python, additional macOS platforms, installed tutorials, and the full manylinux/musllinux/macOS wheel matrix. PR packaging builds manylinux wheels.

Release tags run Compatibility before publication through the [release workflow](../../workflows/build_wheels.yml), whose filename is kept for the PyPI trusted publisher. The release steps are in [RELEASING.md](../../../RELEASING.md). Local editable tests do not replace repaired-wheel or platform validation.

MPI tests run each executable as complete rank topologies; see [the MPI testing guide](../../../tests/mpi.md).

## Change detection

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
inputs, so a change to them reruns every area.

Run the detector's tests without external dependencies:

```sh
python3 -m unittest discover -s tests/ci -p 'test_fingerprint.py'
python3 .github/scripts/ci/fingerprint.py --check-workflow .github/workflows/ci.yml
```

This pipeline is adapted from [skilledwolf's PR #166 branch](https://github.com/skilledwolf/ALPS/tree/b5e6f650408bafd8fba77a3dfcc04426f009f4fa).
