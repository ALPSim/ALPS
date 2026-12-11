"""The wheel's CMake interface follows its metadata through relocation."""
import json
from pathlib import Path
import shutil
import subprocess

import pytest


CONFIG = (Path(__file__).resolve().parents[2] /
          "python/pyalps/_build_support/pyalpsConfig.cmake")


@pytest.fixture
def consumer(tmp_path):
    source = tmp_path / "consumer"
    source.mkdir()
    sdk = tmp_path / "sdk"
    sdk.mkdir()
    (sdk / "ALPSConfig.cmake").write_text(
        'set(ALPS_VERSION "3.0.0")\n'
        'set(ALPS_RUNTIME_TARGETS ALPS::alps ALPS::utilities)\n'
        'foreach(target ALPS::alps ALPS::utilities ALPS::headers Threads::Threads Boost::headers)\n'
        '  if(NOT TARGET ${target})\n'
        '    add_library(${target} INTERFACE IMPORTED)\n'
        '  endif()\n'
        'endforeach()\n'
        'set_property(TARGET ALPS::alps PROPERTY INTERFACE_LINK_LIBRARIES "ALPS::utilities;ALPS::headers")\n'
        'set_property(TARGET ALPS::utilities PROPERTY INTERFACE_LINK_LIBRARIES "Boost::headers")\n')
    (sdk / "src").mkdir()
    package = tmp_path / "original" / "pyalps"
    (package / "cmake").mkdir(parents=True)
    shutil.copy2(CONFIG, package / "cmake")
    (package / "lib").mkdir()
    (package / "include").mkdir()
    components = ("alps", "alps_utilities")
    packaged_libraries = [{"path": f"lib/lib{component}-hashed.so.3"} for component in components]
    for library in packaged_libraries:
        (package / library["path"]).touch()
    (source / "CMakeLists.txt").write_text('''
cmake_minimum_required(VERSION 3.27)
project(wheel_runtime_contract LANGUAGES NONE)
find_package(pyalps CONFIG QUIET)
if(EXPECT_FAILURE)
  if(pyalps_FOUND OR TARGET pyalps::runtime OR TARGET pyalps::library0)
    message(FATAL_ERROR "Rejected package left a usable runtime target")
  endif()
  if(NOT pyalps_NOT_FOUND_MESSAGE MATCHES "${EXPECT_FAILURE}")
    message(FATAL_ERROR "Missing diagnostic: ${pyalps_NOT_FOUND_MESSAGE}")
  endif()
else()
  if(NOT pyalps_FOUND OR NOT TARGET pyalps::runtime)
    message(FATAL_ERROR "Runtime package was not found: ${pyalps_NOT_FOUND_MESSAGE}")
  endif()
  find_package(pyalps CONFIG REQUIRED) # Repeated discovery is harmless.
  get_target_property(headers pyalps::runtime INTERFACE_INCLUDE_DIRECTORIES)
  file(REAL_PATH "${pyalps_DIR}/../include" expected_headers)
  if(NOT headers STREQUAL expected_headers)
    message(FATAL_ERROR "Binding headers did not follow the relocated package")
  endif()
  get_target_property(links pyalps::runtime INTERFACE_LINK_LIBRARIES)
  set(components alps alps_utilities)
  set(index 0)
  foreach(component IN LISTS components)
    get_target_property(location pyalps::library${index} IMPORTED_LOCATION)
    file(REAL_PATH "${pyalps_DIR}/../lib/lib${component}-hashed.so.3" expected)
    if(NOT location STREQUAL expected OR NOT "pyalps::library${index}" IN_LIST links)
      message(FATAL_ERROR "Runtime component did not follow the relocated package: ${component}")
    endif()
    math(EXPR index "${index} + 1")
  endforeach()
  if(NOT EXPECT_REPAIRED)
    if("ALPS::utilities" IN_LIST links OR "ALPS::alps" IN_LIST links
       OR NOT "Boost::headers" IN_LIST links)
      message(FATAL_ERROR "Developer extensions must use packaged components and SDK external dependencies")
    endif()
  endif()
endif()
''')

    def configure(*, repaired=True, version="3.0.0", libraries=None, failure="", abi="22",
                  nanobind_header="nb_internals.h", nanobind_abi="22"):
        (sdk / "src" / nanobind_header).write_text(f"#  define NB_INTERNALS_VERSION {nanobind_abi}\n")
        metadata = {
            "nanobind": {"version": "3.1.0", "internals_abi": abi},
            "schema": 1, "alps_version": version, "repaired": repaired,
            "libraries": libraries if libraries is not None else packaged_libraries,
        }
        (package / "runtime.json").write_text(json.dumps(metadata))
        relocated = tmp_path / "relocated environment" / "pyalps"
        shutil.move(package, relocated)
        result = subprocess.run([
            "cmake", "-S", str(source), "-B", str(tmp_path / "build"), "-G", "Ninja",
            "-DCMAKE_SYSTEM_NAME=Linux", f"-DALPS_DIR={sdk}", f"-DNB_DIR={sdk}",
            f"-Dpyalps_DIR={relocated / 'cmake'}", f"-DEXPECT_REPAIRED={int(repaired)}",
            f"-DEXPECT_FAILURE={failure}",
        ], text=True, capture_output=True)
        assert result.returncode == 0, result.stdout + result.stderr

    return configure


def test_repaired_runtime_follows_wheel_relocation(consumer):
    consumer()


def test_developer_runtime_uses_sdk_targets(consumer):
    consumer(repaired=False)


def test_runtime_rejects_wrong_sdk_version(consumer):
    consumer(version="9.0.0", failure="ALPS SDK 9.0.0")


@pytest.mark.parametrize("libraries", [[], [{"path": "lib/missing.so"}], [{"path": "../../sdk/ALPSConfig.cmake"}]])
def test_runtime_rejects_missing_or_escaping_libraries(consumer, libraries):
    consumer(libraries=libraries, failure="no runtime libraries|Missing or invalid")


def test_runtime_rejects_incompatible_nanobind(consumer):
    consumer(abi="20", failure="does not match pyalps nanobind")


def test_runtime_rejects_nanobind_2_consumer(consumer):
    # nanobind 2 defines its internals ABI in src/nb_abi.h, nanobind 3 in src/nb_internals.h.
    consumer(nanobind_header="nb_abi.h", nanobind_abi="21", failure="does not match pyalps nanobind")
