# Contributing to ALPS

This file covers working on the ALPS code. Ways to contribute, recognition and whom to contact for a new code are on the [Contributing page](https://alps.comp-phys.org/govern/contribute/) of the ALPS website. Contributions are released under the [MIT License](LICENSE.txt); for third-party material, see [provenance](#provenance-and-scientific-credit).

## Getting started with the code

Fork [ALPSim/ALPS](https://github.com/ALPSim/ALPS), clone your fork and run all commands from the repository root.

### Prerequisites

Install the dependencies, CMake and Ninja as in the first step of [Build from source](https://alps.comp-phys.org/start/source/#install-the-dependencies) on the ALPS website. On Windows, use a Linux distribution inside WSL.

Requirements that `master` adds beyond the last release go here until that release; there are none at the moment. For the tests, also install pytest, NumPy and h5py into your Python environment:

```sh
python -m pip install pytest numpy h5py
```

### Build

Build and install the SDK and applications:

```sh
cmake --preset default
cmake --build --preset default --parallel 2
cmake --install _build/default
export ALPS_DIR="$PWD/_build/default/install/share/alps"
export PATH="$PWD/_build/default/install/bin:$PATH"
```

The preset selects Release and installs into `_build/default/install`, without administrator privileges. `ALPS_DIR` selects that SDK for Python and downstream CMake builds; it does not replace `CMAKE_PREFIX_PATH` for dependencies in non-system locations. Keep these exports in each development shell. Two parallel compile jobs are a conservative starting point; adjust to your available memory.

For Python development, continue in your active Python environment:

```sh
python -m pip install "scikit-build-core>=1.0" "nanobind==3.1.0" \
  "patchelf==0.19.3.0; sys_platform == 'linux'"
CMAKE_BUILD_PARALLEL_LEVEL=2 python -m pip install --no-build-isolation -e python/pyalps \
  --config-setting "build-dir=$PWD/_build/python"
python -c "import pyalps; print(pyalps.__file__)"
```

This editable installation reuses `_build/python` for binding builds. `--no-build-isolation` needs the build dependencies installed first; they must match `[build-system] requires` in [pyproject.toml](python/pyalps/pyproject.toml). The default bindings include solver modules and bundled programs, so they require a shared SDK with applications enabled, as built here. The [Python package guide](python/pyalps/README.md) covers wheels and core-only builds.

### Edit, rebuild and rerun

- **Python source:** edits take effect in a new interpreter without reinstalling.
- **SDK or application C++:** rerun the SDK build and install commands, then the editable pip command if using Python. The Python installation contains copies of native runtime files.
- **Binding C++, package resources or build configuration:** rerun the editable pip command.
- **Compiler, SDK or dependency-provider change:** reconfigure the SDK deliberately and add `--config-setting cmake.args=--fresh` to the next editable install to clear stale binding discovery. Do not reuse objects from an incompatible toolchain.

Reuse build directories for ordinary edits. Machine-specific CMake settings belong in an untracked `CMakeUserPresets.json`. For a focused native rebuild, use `cmake --build --preset default --target <target> --parallel 2`.

### Run the tests

```sh
ctest --preset default                       # native suite
python -m pytest python/pyalps/tests -q -rs  # Python suite
```

[tests/README.md](tests/README.md) is the testing guide: presets and labels, the other suites, and how to write a test.

### Build options

The presets (MPI, OpenMP, debug, sanitizers, ...) are in [CMakePresets.json](CMakePresets.json) and the options are the `option()` lines in [CMakeLists.txt](CMakeLists.txt). Each preset has its own build and install directory under `_build/`. BLAS and LAPACK must use LP64 (32-bit) integers and lowercase symbols with a trailing underscore; `BLA_VENDOR` selects a provider. When ALPS is embedded with `add_subdirectory`, applications and tests default to `OFF`.

## Making a change

Branch from `master`. Keep commits focused, with messages in the imperative mood (`fix: prevent overflow in alea accumulator`). Add the test the change needs, following [when to add a test](tests/README.md#when-to-add-a-test). Add exported headers to the owning target's CMake `HEADERS` file set, and keep subsystem tests beside their owner and cross-module tests under `tests/`.

For new simulation applications, new libraries or significant API changes, open an issue first to get early feedback.

## Provenance and scientific credit

These expectations apply to human and AI-assisted contributions alike. Record
provenance while making the change, when the sources are known.

- When copying, translating, or substantially adapting external code, add a
  comment near the affected code identifying the upstream project, source file,
  and version or commit where available. Describe the relationship accurately
  (for example, copied, translated, or adapted).
- Preserve existing copyright and license notices, and include any required
  upstream license text with third-party material. Identify that material and
  its terms in the pull request for maintainer review. Flag uncertain provenance
  or licensing before merge; do not assume that ALPS's MIT license replaces
  upstream terms.
- Credit the original method papers and upstream implementations that a new or
  changed component builds on. Update bibliographic records in
  [CITATION.cff](CITATION.cff) and the relevant component mappings in
  [CITATIONS.yaml](CITATIONS.yaml) in the same pull request, following the
  [citation maintenance instructions](.github/scripts/citations/README.md). Scientific
  credit is separate from license compliance; references should be relevant to
  the affected component.
- Do not invent attribution or claim independent implementation without
  evidence. State what is known and flag gaps for review.

## Submitting a pull request

Open the pull request against `master` of `ALPSim/ALPS` and fill in the template. CI reports one aggregate `CI` check and runs only the affected areas; see [change detection](.github/scripts/ci/README.md).

## Review process

[REVIEW.md](REVIEW.md) lists what reviewers look for in this repository and how
findings are reported. The [maintainers table](https://alps.comp-phys.org/govern/maintainers/)
on the ALPS website says who maintains each part of the code and who the core
maintainers are. How much review a change needs depends on what it touches:

- **Changes that cannot alter results** (documentation, tutorials, `CHANGELOG.md`, CI helper scripts, test-only changes, packaging metadata) need green CI and one approval from anyone with write access.
- **Everything else** needs green CI and two approvals, at least one from a core maintainer. The maintainer of the affected code is requested as a reviewer and their comments are addressed; if they have not responded within two weeks, their silence does not block the merge.
- A pull request with no reviewer activity for **six weeks** may be merged by a core maintainer if CI is green and no objections were raised.
- Controversial changes can be escalated to the [Governing Council](https://alps.comp-phys.org/govern/).

PRs with no author activity for eight weeks may be closed.

## Code style

- **C++:** match the surrounding code; there is no single formatter. New code should compile cleanly with `-Wall -Wextra` on GCC and Clang; CI does not enforce this yet, so check locally. Prefer the standard library; use Boost only where C++17 has no equivalent.
- **Python:** [PEP 8](https://peps.python.org/pep-0008/); type annotations are welcome on new public functions.
- **CMake:** target-based commands (`target_link_libraries`, `target_include_directories`). Examples and tests must not set their own optimization flags.

Questions: [Discord](https://discord.gg/JRNWnnva9g) or [GitHub Issues](https://github.com/ALPSim/ALPS/issues).
