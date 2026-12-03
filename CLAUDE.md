# CLAUDE.md

Guidance for Claude Code in this repository. The rules that apply to every
contributor are in AGENTS.md, imported here:

@AGENTS.md

[CONTRIBUTING.md](CONTRIBUTING.md) (build, process, provenance),
[tests/README.md](tests/README.md) (testing) and [REVIEW.md](REVIEW.md) (what
reviewers check) are the maintained guides. When this file and they disagree,
they win; fix this file.

## Layout

- `src/alps/<component>/` — the C++ libraries. Each component has `include/`,
  `src/`, `tests/` and often a README with its provenance.
- `src/apps/` — simulation programs: `diag`, `dmft`, `dmrg`, `maxent`, `mc`,
  `qmc`. `src/tools/` — command-line tools.
- `python/pyalps/` — the Python package and its nanobind bindings.
- `legacy/` — deprecated include spellings kept for old user code.
- `third_party/` — vendored code. Record local changes in its README.
- `tests/` — integration, installed-SDK, packaging and CI tests.
- `tutorials/` — tutorial inputs.

## Build and test

CMake ≥ 3.27, C++17, presets in `CMakePresets.json`:

```sh
cmake --preset default            # library and applications; dev = library only
cmake --build --preset default --parallel 2
ctest --preset default            # -L <label> or -R <regex> to narrow
```

Other presets: `mpi`, `debug` (assertions), `sanitizers`, `extensive`. Python
tests run with `python -m pytest python/pyalps/tests` after the editable
install described in CONTRIBUTING.md.

C++ tests use GoogleTest through CTest. Register a test with
`alps_add_gtest()` or `alps_add_mpi_gtest()` from `cmake/ALPSTesting.cmake`,
and add one only when a real bug would make it fail
([when to add a test](tests/README.md#when-to-add-a-test)).
