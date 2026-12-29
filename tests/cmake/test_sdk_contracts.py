"""Integration checks against the installed SDK selected by ALPS_DIR."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import warnings

import pytest

SOURCE = Path(__file__).resolve().parents[2]
CONSUMER = Path(__file__).with_name("consumer")
pytestmark = pytest.mark.skipif(not os.environ.get("ALPS_DIR"), reason="requires an installed SDK")


def configure(build, *options, success=True):
    result = subprocess.run([
        "cmake", "-S", str(CONSUMER), "-B", str(build),
        "-DCMAKE_BUILD_TYPE=Release", "-DALPS_DIR=" + os.environ["ALPS_DIR"],
        *json.loads(os.environ.get("ALPS_TEST_CMAKE_ARGS", "[]")), *options,
    ], text=True, capture_output=True)
    if success:
        assert result.returncode == 0, result.stdout + result.stderr
    else:
        assert result.returncode != 0, result.stdout + result.stderr
    return result.stdout + result.stderr


def build_and_run(build, *, environment=None, targets=(), tests=None):
    # Build and run only the named contracts, or all of them.
    subprocess.run(["cmake", "--build", str(build), "--config", "Release", "--parallel", "2",
                    *(("--target", *targets) if targets else ())], check=True)
    subprocess.run([shutil.which("ctest"), "--test-dir", str(build), "-C", "Release", "--output-on-failure",
                    *(("-R", tests, "--no-tests=error") if tests else ())],
                   check=True, env=environment)


@pytest.mark.parametrize("standard", (17, 20))
def test_installed_sdk_preserves_parent_settings(tmp_path, standard):
    # The installed headers compile on their own at the minimum standard.
    configure(tmp_path, f"-DCMAKE_CXX_STANDARD={standard}",
              "-DCMAKE_FIND_PACKAGE_PREFER_CONFIG=ON", f"-DCHECK_HEADERS={standard == 17}")
    build_and_run(tmp_path)


def test_embedded_defaults_and_mpi_isolation(tmp_path):
    # Configure only: no duplicate ALPS object files are needed for this contract.
    configure(tmp_path, f"-DALPS_SOURCE={SOURCE}",
              "-DBUILD_SHARED_LIBS=OFF",
              "-DCMAKE_POSITION_INDEPENDENT_CODE=OFF",
              *(f"-DCMAKE_{kind}_OUTPUT_DIRECTORY={tmp_path.as_posix()}/{kind.lower()}"
                for kind in ("RUNTIME", "LIBRARY", "ARCHIVE")))

def test_components_link_without_building_the_core_runtime(tmp_path):
    # Compile only the extracted components, including the static export modes.
    configure(tmp_path, f"-DALPS_SOURCE={SOURCE}", "-DBUILD_SHARED_LIBS=OFF",
              "-DALPS_BUILD_APPLICATIONS=ON", "-DEXPECT_SOLVERS=ON",
              "-DCMAKE_POSITION_INDEPENDENT_CODE=OFF",
              *(f"-DCMAKE_{kind}_OUTPUT_DIRECTORY={tmp_path.as_posix()}/{kind.lower()}"
                for kind in ("RUNTIME", "LIBRARY", "ARCHIVE")))
    subprocess.run([
        "cmake", "--build", str(tmp_path), "--config", "Release",
        "--target", "utilities_contract", "hdf5_contract", "params_contract", "osiris_contract",
        "xml_contract", "cli_contract", "accumulators_contract", "mc_contract", "numeric_contract", "numeric_io_contract",
        "maxent_independent_contract", "maxent", "--parallel", "2",
    ], check=True)
    core_runtime = Path((tmp_path / "core-runtime-Release.txt").read_text().strip())
    assert not core_runtime.exists(), f"Extracted components built the core runtime: {core_runtime}"
    subprocess.run([
        "ctest", "--test-dir", str(tmp_path), "-C", "Release", "--output-on-failure",
        "-R", "^(utilities|hdf5|params|osiris|xml|cli|accumulators|numeric|numeric_io|maxent_independent)_contract$", "--no-tests=error",
    ], check=True)


@pytest.mark.parametrize("unavailable,shared", [("header", "OFF"), ("symbols", "ON")])
def test_utilities_without_platform_stacktrace(tmp_path, monkeypatch, unavailable, shared):
    # Reproduce missing execinfo headers and headers whose symbols need an
    # unavailable library, without relying on CI's wheel-only compiler flags.
    monkeypatch.delenv("CXXFLAGS", raising=False)
    header = "#error execinfo is unavailable\n"
    if unavailable == "symbols":
        header = ('extern "C" int alps_missing_backtrace(void **, int);\n'
                  'extern "C" char **alps_missing_backtrace_symbols(void *const *, int);\n'
                  '#define backtrace alps_missing_backtrace\n'
                  '#define backtrace_symbols alps_missing_backtrace_symbols\n')
    (tmp_path / "execinfo.h").write_text(header)
    (tmp_path / "main.cpp").write_text(
        '#include <alps/utilities/stacktrace.hpp>\n'
        'int main() { return !alps::stacktrace().empty(); }\n')
    (tmp_path / "CMakeLists.txt").write_text(
        'cmake_minimum_required(VERSION 3.27...4.3)\n'
        'project(stacktrace_contract LANGUAGES C CXX)\n'
        'set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")\n'
        # A parent using compile-only probes must not hide missing link symbols.
        'set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)\n'
        f'add_subdirectory("{SOURCE.as_posix()}" alps EXCLUDE_FROM_ALL)\n'
        'add_executable(stacktrace_contract main.cpp)\n'
        'target_link_libraries(stacktrace_contract PRIVATE ALPS::utilities)\n'
        'enable_testing()\n'
        'add_test(NAME stacktrace_contract COMMAND stacktrace_contract)\n')
    build = tmp_path / "build"
    result = subprocess.run([
        "cmake", "-S", str(tmp_path), "-B", str(build),
        *json.loads(os.environ.get("ALPS_TEST_CMAKE_ARGS", "[]")),
        "-DCMAKE_BUILD_TYPE=Release", f"-DBUILD_SHARED_LIBS={shared}",
        f'-DCMAKE_CXX_FLAGS=-I"{tmp_path.as_posix()}"',
    ], text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    build_and_run(build)


@pytest.mark.parametrize("source", [
    "tutorials/examples",
])
@pytest.mark.parametrize("testing", ["ON", "OFF"])
def test_standalone_examples_respect_build_testing(tmp_path, source, testing):
    result = subprocess.run([
        "cmake", "-S", str(SOURCE / source), "-B", str(tmp_path),
        "-DALPS_DIR=" + os.environ["ALPS_DIR"],
        *json.loads(os.environ.get("ALPS_TEST_CMAKE_ARGS", "[]")),
        f"-DALPS_BUILD_TESTING={testing}",
    ], capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    result = subprocess.run([
        "ctest", "--test-dir", str(tmp_path), "--show-only=json-v1",
    ], check=True, capture_output=True, text=True)
    assert bool(json.loads(result.stdout)["tests"]) == (testing == "ON")


def test_sdk_rejects_integer_abi_mismatch(tmp_path):
    output = configure(tmp_path, "-DBLA_SIZEOF_INTEGER=8", "-DEXPECT_ABI=ON", success=False)
    assert "requires BLA_SIZEOF_INTEGER=4" in output


def test_sdk_preserves_missing_dependency_diagnostic(tmp_path):
    configure(tmp_path, "-DEXPECT_MISSING_DEPENDENCY=ON", "-DCMAKE_DISABLE_FIND_PACKAGE_Boost=ON")


def test_sdk_exports_installed_applications(tmp_path):
    if not (Path(os.environ["ALPS_DIR"]) / "ALPSApplicationTargets.cmake").is_file():
        pytest.skip("requires an SDK with applications")
    configure(tmp_path, "-DEXPECT_APPLICATIONS=ON")
    # Generator expressions resolve the selected configuration and suffix.
    paths = (tmp_path / "applications-Release.txt").read_text().splitlines()
    # ctaux is built only with ALPS_ENABLE_NFFT, which the SDK does not record,
    # so the job that enables it says so. A new application also needs an entry
    # point in pyalps_cli.NATIVE_PROGRAMS, or to be left out of the bundle in
    # python/pyalps/CMakeLists.txt.
    expect_ctaux = os.environ.get("ALPS_TEST_EXPECT_CTAUX") == "1"
    assert any(Path(path).stem == "ctaux" for path in paths) == expect_ctaux, \
        "set ALPS_TEST_EXPECT_CTAUX=1 exactly when the SDK was built with ALPS_ENABLE_NFFT=ON"
    # opendf and opendf_atomic are built when FFTW is found, which NFFT needs too.
    opendf = {Path(path).stem for path in paths} & {"opendf", "opendf_atomic"}
    assert len(opendf) == 2 or not (opendf or expect_ctaux), opendf
    expected = 26 + expect_ctaux + len(opendf)
    assert len(paths) == expected
    assert len(set(paths)) == expected
    assert all(Path(path).is_file() for path in paths)
    # Every library the applications load is a runtime target, so that
    # consumers bundling the programs (pyalps) install it with them.
    runtime = (tmp_path / "runtime-Release.txt").read_text().splitlines()
    assert runtime
    assert all(Path(path).is_file() for path in runtime)
    # dca and ct-hyb-segment load ALPS::gf, built when the SDK found Eigen.
    if (Path(os.environ["ALPS_DIR"]) / "ALPSGfTargets.cmake").is_file():
        assert any("alps_gf" in Path(path).name for path in runtime), runtime


def test_sdk_exports_solver_libraries(tmp_path):
    if not (Path(os.environ["ALPS_DIR"]) / "ALPSApplicationTargets.cmake").is_file():
        pytest.skip("requires an SDK with solvers")
    configure(tmp_path, "-DEXPECT_SOLVERS=ON")
    build_and_run(tmp_path, targets=("solver_contract", "maxent_independent_contract"),
                  tests="^(solver|maxent_independent)_contract$")


def test_relocated_sdk(tmp_path):
    # Unix SDKs intentionally use externally installed dependencies; deployment
    # without those dependencies is tested against the repaired wheels in CI.
    prefix = Path(os.environ["ALPS_DIR"]).resolve().parents[1]
    relocated = tmp_path / "relocated"
    # Preserve the installed layout, including platforms that use lib64.
    # Application programs are unnecessary for this library-consumer check.
    bindir = os.environ.get("ALPS_TEST_INSTALL_BINDIR", "bin")
    shutil.copytree(prefix, relocated, symlinks=True,
                    ignore=lambda directory, names: [bindir] if Path(directory) == prefix else [])
    if os.name == "nt":
        (relocated / bindir).mkdir(parents=True)
        for library in (prefix / bindir).glob("*.dll"):
            shutil.copy2(library, relocated / bindir / library.name)
    build = tmp_path / "consumer"
    configure(build, f"-DALPS_DIR={relocated / 'share/alps'}")
    environment = os.environ.copy()
    for name in ("LD_LIBRARY_PATH", "DYLD_LIBRARY_PATH", "DYLD_FALLBACK_LIBRARY_PATH",
                 "ALPS_ROOT", "ALPS_XML_PATH"):
        environment.pop(name, None)
    environment["PATH"] = (str(Path(os.environ["SystemRoot"]) / "System32")
                           if os.name == "nt" else "/usr/bin:/bin")
    # Relocation affects how each exported library and the resources are found.
    # The runtime links the other components, except these.
    components = ["numeric", "numeric_io"]
    components += [name.lower() for name in ("Aleav2", "Gf")
                   if (relocated / f"share/alps/ALPS{name}Targets.cmake").is_file()]
    build_and_run(build, environment=environment,
                  targets=("sdk_contract", *(f"{name}_contract" for name in components)),
                  tests=f"^(sdk_(contract|resources)|({'|'.join(components)})_contract)$")


def test_installed_sdk_includes_source_headers():
    include = Path(os.environ["ALPS_DIR"]).resolve().parents[1] / "include"
    tops = ("src", "third_party")
    roots = [root for top in tops for root in SOURCE.glob(f"{top}/**/include")]
    headers = {path.relative_to(root).as_posix() for root in roots for path in root.rglob("*") if path.is_file()}
    missing = sorted(name for name in headers if not (include / name).is_file())
    # A serial SDK omits the MPI-only headers, which cannot be told apart from
    # headers missing from an install list, so only an MPI SDK is strict.
    if not re.search(r"^#define ALPS_HAVE_MPI\b", (include / "alps/config.h").read_text(), re.MULTILINE):
        if missing:
            warnings.warn(f"Source headers not installed (expected only for MPI-only headers): {missing}")
        return
    assert not missing, f"Source headers not installed: {missing}"


@pytest.mark.parametrize("tutorial,target", [
    ("alpsize-01-cmake", "hello"),
    ("code-02-c++", "ising"),
])
def test_tutorials_build_against_exported_sdk(tmp_path, tutorial, target):
    """Build the actual tutorial consumers through their documented CMake path."""
    build = tmp_path / "build"
    subprocess.run([
        "cmake", "-S", str(SOURCE / "tutorials" / tutorial), "-B", str(build),
        "-DCMAKE_BUILD_TYPE=Release", "-DALPS_DIR=" + os.environ["ALPS_DIR"],
        *json.loads(os.environ.get("ALPS_TEST_CMAKE_ARGS", "[]")),
    ], check=True)
    subprocess.run(["cmake", "--build", str(build), "--config", "Release",
                    "--target", target, "--parallel", "2"], check=True)
    executable = build / (f"Release/{target}.exe" if os.name == "nt" else target)
    assert executable.is_file()
    if target == "hello":
        result = subprocess.run([str(executable)], check=True, capture_output=True, text=True)
        assert result.stdout.strip() == "hello, world"


def test_ietl_tutorials_against_exported_sdk(tmp_path):
    """Each IETL tutorial stops with an error if a solver does not converge or
    misses a known result."""
    subprocess.run([
        "cmake", "-S", str(SOURCE / "tutorials/ietl"), "-B", str(tmp_path),
        "-DCMAKE_BUILD_TYPE=Release", "-DALPS_DIR=" + os.environ["ALPS_DIR"],
        *json.loads(os.environ.get("ALPS_TEST_CMAKE_ARGS", "[]")),
    ], check=True)
    build_and_run(tmp_path)


def test_legacy_use_file(tmp_path):
    # ALPS 2.x projects: find_package by prefix, include(${ALPS_USE_FILE}), ${ALPS_LIBRARIES}.
    prefix = Path(os.environ["ALPS_DIR"]).resolve().parents[1]
    build = tmp_path / "build"
    subprocess.run([
        "cmake", "-S", str(Path(__file__).with_name("legacy")), "-B", str(build),
        "-DCMAKE_BUILD_TYPE=Release", f"-DCMAKE_PREFIX_PATH={prefix}",
        *json.loads(os.environ.get("ALPS_TEST_CMAKE_ARGS", "[]")),
    ], check=True)
    result = subprocess.run([
        "ctest", "--test-dir", str(build), "-C", "Release", "--show-only=json-v1",
    ], check=True, capture_output=True, text=True)
    assert [test["name"] for test in json.loads(result.stdout)["tests"]] == ["legacy"]
    build_and_run(build)


@pytest.mark.skipif(os.name == "nt" or not shutil.which("make"), reason="requires Unix make")
def test_legacy_include_mk(tmp_path):
    prefix = Path(os.environ["ALPS_DIR"]).resolve().parents[1]
    for name in ("legacy.cpp", "Makefile"):
        shutil.copy2(Path(__file__).with_name("legacy") / name, tmp_path / name)
    environment = os.environ.copy()
    environment["ALPS_ROOT"] = str(prefix)
    for name in ("CPPFLAGS", "CXXFLAGS", "LDFLAGS", "LIBS", "LDLIBS"):
        environment.pop(name, None)
    subprocess.run(["make", "-C", str(tmp_path)], check=True, env=environment)
    result = subprocess.run([str(tmp_path / "legacy")], cwd=tmp_path,
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert result.stdout.strip() == "L = 4"


@pytest.mark.skipif(os.name == "nt" or not shutil.which("make"), reason="requires Unix make")
def test_make_intro_builds_without_sdk(tmp_path):
    # This lesson is ordinary hello-world C++, preceding ALPS integration.
    source = SOURCE / "tutorials/alpsize-00-make"
    for name in ("hello.C", "Makefile"):
        shutil.copy2(source / name, tmp_path / name)
    environment = os.environ.copy()
    for name in ("ALPS_HOME", "ALPS_ROOT", "ALPS_DIR", "CMAKE_PREFIX_PATH",
                 "CPPFLAGS", "LDFLAGS", "LDLIBS"):
        environment.pop(name, None)
    subprocess.run(["make", "-C", str(tmp_path)], check=True, env=environment)
    result = subprocess.run([str(tmp_path / "hello")], check=True,
                            capture_output=True, text=True, env=environment)
    assert result.stdout.strip() == "hello, world"
