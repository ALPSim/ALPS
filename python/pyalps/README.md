# pyalps

Python applications and libraries for the [ALPS project](https://alps.comp-phys.org/). Install from PyPI in a virtual environment:

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install pyalps
```

Use a separate environment to avoid overwriting commands from a source-installed ALPS SDK, or use the bindings-only installation described below.

Install `pyalps[mpi]` for the mpi4py-backed `pyalps.mpi` interface. Bundled applications are serial even with this extra installed.

## Command-line tools

Wheels include commands for the bundled applications, including `spinmc`, `loop`, `worm`, `dmrg`, and `sparsediag`, plus the tutorial tools `parameter2xml`, `printgraph`, `convert2xml`, `alps-xml`, `snap2vtk`, and `maxent`. For example:

```sh
parameter2xml simulation.in
spinmc --write-xml simulation.in.in.xml
alps-xml convert text simulation.in.task1.out.xml > results.txt
```

The wheel's `alps-xml` accepts the same commands as the SDK's (see [XML tools](../../CONTRIBUTING.md#xml-resources-and-tools)), but uses lxml instead of an external `xsltproc`. The older names `convert2text`, `plot2text`, `plot2gp`, and `plot2xmgr` remain as aliases of `alps-xml convert text`, `alps-xml plot text`, `alps-xml plot gnuplot`, and `alps-xml plot grace`.

Download inputs from the [ALPS tutorials](https://alps.comp-phys.org/tutorials/); they are not included in wheels. Set `ALPS_XML_PATH` only to override the bundled XML resources.

For older tutorials, use `python` instead of the removed `alpspython` wrapper, and `pyalps.plot` or `alps-xml plot matplotlib` instead of `plot2mpl` or `extractmpl`.

## AI assistants

`alps-mcp` is an [MCP](https://modelcontextprotocol.io) server that lets an AI assistant (Claude Code, Claude Desktop, Cursor, VS Code Copilot, and others) look up and check ALPS on your computer. Install the `mcp` extra and register the command with the assistant, for example in Claude Code:

```sh
python -m pip install 'pyalps[mcp]'
claude mcp add alps -- alps-mcp
```

Other assistants take the same command, `alps-mcp`, in their MCP settings. The server gives the assistant these tools:

- `list_models`, `describe_model`, `list_lattices`, `describe_lattice`: the models and lattices of the installed `models.xml` and `lattices.xml`, or of a custom library file.
- `check_input`: runs `parameter2xml` and `printgraph` on a parameter file and any custom XML, and lists the model parameters left at their defaults.
- `run_ed`: exact diagonalization of a small system with `sparsediag` or `fulldiag`.
- `search_docs`, `read_doc`: the [website](https://alps.comp-phys.org/) documentation.
- `list_papers`, `search_papers`: the ALPS release papers and the papers each application asks you to cite (`CITATIONS.yaml`).
- `search_source`, `read_source`: the source of the ALPS release that matches the installed pyalps.

The server runs on your computer and sends your questions nowhere. On first use of the documentation, paper and source tools it downloads the website's Markdown pages, the release source and the citation files from GitHub, about 20 MB, into `~/.cache/alps-mcp` (`ALPS_MCP_CACHE` or `XDG_CACHE_HOME` to change it); the documentation is refreshed weekly.

## Building from source

Requires GIL-enabled CPython 3.10+, CMake 3.27+, Ninja, a C++17 compiler, external Boost 1.76+, LP64 BLAS/LAPACK, and HDF5 1.10.5+. Building the SDK with applications also requires Eigen >= 3.3 for MaxEnt; Eigen is not needed to link bindings against an installed SDK. Reuse an installed ALPS C++ SDK, or build one with the `distribution` preset. From the repository root, build the SDK and Python wheel with:

```sh
cmake --preset distribution
cmake --build --preset distribution

python -m pip install build
ALPS_DIR="$PWD/_build/distribution/install/share/alps" \
  python -m build --wheel python/pyalps
```

Install the wheel from `python/pyalps/dist` with `python -m pip install`. It bundles the SDK's applications and libraries; shell launchers and Python helpers use those executables regardless of `PATH` or `ALPS_BIN_PATH`.

For bindings only, set `ALPS_DIR` to the existing SDK's `share/alps` directory and set the environment variable `PYALPS_BUNDLE_APPLICATIONS=OFF`:

```sh
ALPS_DIR="/path/to/sdk/share/alps" PYALPS_BUNDLE_APPLICATIONS=OFF \
  python -m pip install ./python/pyalps
```

This installs no command launchers and can safely share the SDK's prefix. Keep the SDK installed and add its `bin` to `PATH` for shell use. Python helpers use `ALPS_BIN_PATH` or the SDK recorded in the installed runtime manifest; they do not search `PATH`.

In either mode, pass a full executable path to a Python helper to select a different application, including a source-built MPI application.

## Compatibility

- Python 3.10 and 3.11 have separate `cp310` and `cp311` wheels; Python 3.12+ shares a `cp312-abi3` wheel. Free-threaded Python is unsupported.
- Rebuild downstream C++ extensions against the same SDK revision, nanobind internals ABI, and C++ standard library as the wheel. Nanobind is pinned to 2.15.0; its version and internals ABI are recorded in the installed `pyalps/runtime.json`.
- Legacy HDF5 signed-byte datasets without type metadata are read as booleans. Use a typed reader such as h5py when such a dataset contains integers.
- `pyalps.mpi` uses mpi4py's protocol, which is incompatible with Boost.MPI serialization. Communicators cannot be used as dictionary keys.

## Versioning

The package version comes from `cmake/ALPS_VERSION.txt`. For local prereleases, set `ALPS_VERSION_PRERELEASE` (for example, `beta.1`); release builds derive it from the Git tag.

## Editable development

After installing the matching SDK and build dependencies, use `python -m pip install --no-build-isolation -e python/pyalps`. Python edits take effect in a new interpreter; rebuild after native changes. Installed runtime resources are located through `runtime.json`, separately from editable Python sources. See [contributor setup](../../CONTRIBUTING.md#build).

`PYALPS_BUILD_SOLVERS=OFF` disables MaxEnt, CT-HYB and CT-INT bindings independently of bundling executables. Pass it as `--config-setting cmake.define.PYALPS_BUILD_SOLVERS=OFF`; use the `PYALPS_BUNDLE_APPLICATIONS=OFF` environment setting when building against an SDK without applications. Solver bindings otherwise link the installed SDK libraries without recompiling their implementations.

## Downstream native extensions

The C++ SDK supplies `ALPS::alps` for standalone programs. The installed Python package separately supplies `pyalps::runtime` for extensions that share ALPS objects or HDF5 handles with pyalps. A matching C++ SDK is still required for headers and compile settings.

```cmake
find_package(Python 3.10 REQUIRED COMPONENTS Interpreter Development.Module
  OPTIONAL_COMPONENTS Development.SABIModule)
execute_process(
  COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
  OUTPUT_VARIABLE nanobind_ROOT
  OUTPUT_STRIP_TRAILING_WHITESPACE COMMAND_ERROR_IS_FATAL ANY)
find_package(nanobind 2.15.0 EXACT CONFIG REQUIRED)
execute_process(
  COMMAND "${Python_EXECUTABLE}" -m pyalps --cmake-dir
  OUTPUT_VARIABLE pyalps_DIR
  OUTPUT_STRIP_TRAILING_WHITESPACE COMMAND_ERROR_IS_FATAL ANY)
find_package(pyalps CONFIG REQUIRED)
nanobind_add_module(my_module STABLE_ABI NB_STATIC my_module.cpp)
target_link_libraries(my_module PRIVATE pyalps::runtime)
```

`pyalps.get_cmake_dir()` exposes the same directory to Python tools. The C++ SDK neither installs this package nor discovers Python. The former SDK function `alps_target_link_pyalps` remains available, deprecated, from `include(${ALPS_PYTHON_USE_FILE})`; it requires `find_package(nanobind)` first and links `pyalps::runtime`.

The same target supplies `<pyalps/export_simulation.hpp>` for exporting a derived simulation through nanobind. The historical SDK include `<alps/ngs/detail/export_sim_to_python.hpp>` forwards to this Python-owned header and remains available.

## Native runtime layout

Wheel installation writes `pyalps/runtime.json`. After auditwheel or delocate repair, regenerate it with `python python/pyalps/_build_support/runtime_manifest.py --wheel path/to/pyalps.whl`. Cibuildwheel runs this automatically. The manifest records the final relative library paths; pyalps exposes these as imported CMake targets. On macOS, wheel finalization sets linkable `@rpath` library IDs and refreshes their signatures, so downstream builds need no binary-patching commands.

CMake derives build-time search paths from the imported targets. If you install or redistribute your extension, set its `INSTALL_RPATH` for the destination layout using normal CMake installation rules. The target does not hard-code the build environment's Python installation into installed extensions. For an extension installed for the same environment, CMake's `INSTALL_RPATH_USE_LINK_PATH` target property can retain the runtime search paths.

The historical Boost.Python comparison harness has been retired. See [the coverage assessment](../../tests/python-migration.md) for its replacement regressions and the remaining limits of historical compatibility.
