# OpenDF: ladder dual fermion approximation for the single-band Hubbard model,
# formerly CQMP/opendf. It starts from the impurity Green's function and vertex
# of a DMFT solution and computes momentum-dependent self-energies and
# susceptibilities.
# Copyright (C) 2015-2026 by Andrey E. Antipov and the ALPS collaboration
# SPDX-License-Identifier: MIT

# The Green's functions are Eigen arrays; the output of dca is read with ALPS::gf,
# which also needs Eigen.
find_package(Eigen3 CONFIG QUIET)
if(NOT TARGET Eigen3::Eigen OR NOT TARGET ALPS::gf)
  message(STATUS "Eigen not found: opendf is not built")
  return()
endif()
# The momentum convolutions are done with FFTW. Its find module (shared with
# ct-hyb-segment) sets variables; they are wrapped in a target here.
list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/src/apps/dmft/qmc/ct-hyb-segment/cmake")
find_package(FFTW3 QUIET)
if(NOT FFTW3_FOUND)
  message(STATUS "FFTW3 not found: opendf is not built")
  return()
endif()
add_library(alps_opendf_fftw3 INTERFACE)
target_include_directories(alps_opendf_fftw3 SYSTEM INTERFACE ${FFTW3_INCLUDE_DIRS})
target_link_libraries(alps_opendf_fftw3 INTERFACE ${FFTW3_LIBRARIES})

# The method without its main(), shared by the programs and the tests.
add_library(alps_opendf STATIC
    src/grids.cpp
    src/lattice.cpp
    src/fft.cpp
    src/process_group.cpp
    src/bethe_salpeter.cpp
    src/ladder_df.cpp
    src/io.cpp
    src/atomic_limit.cpp
    src/ctaux_input.cpp
    src/parameters.cpp)
target_include_directories(alps_opendf PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
# FFTW is used in src/fft.cpp only; the headers expose Eigen.
target_link_libraries(alps_opendf PUBLIC ALPS::alps Eigen3::Eigen PRIVATE ALPS::gf alps_opendf_fftw3)
# alps/gf/flagcheck.hpp asks consumers to choose its debug checks, as ALPS::gf does.
target_compile_definitions(alps_opendf PRIVATE
  "$<IF:$<CONFIG:Debug>,ALPS_GF_DEBUG,BOOST_DISABLE_ASSERTS>")
target_compile_features(alps_opendf PUBLIC cxx_std_17)

add_executable(opendf prog/opendf.cpp)
target_link_libraries(opendf PRIVATE alps_opendf)
# The input for the Hubbard atom, from its analytic Green's function and vertex.
add_executable(opendf_atomic prog/opendf_atomic.cpp)
target_link_libraries(opendf_atomic PRIVATE alps_opendf)
alps_install_applications(opendf opendf_atomic)
# Runs dca, ctaux and opendf one after the other. It uses POSIX process groups and file locks.
if(UNIX)
  install(PROGRAMS scripts/opendf_run DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT applications)
endif()

if(ALPS_BUILD_TESTING)
  # Exact limits: U = 0 on all lattices, first and second order in U against
  # explicit sums, the Hubbard atom as impurity (crossing symmetry of its
  # vertex), the saved susceptibilities and self-energy against
  # explicit sums, a divergent ladder, the programs' exit codes and
  # status output, and the vertex from the exact two-particle Green's function
  # of the atom in the convention of ctaux, also with the one-particle functions
  # of a separate run.
  add_executable(opendf_tests
      tests/lattice_test.cpp
      tests/bethe_salpeter_test.cpp
      tests/noninteracting_test.cpp
      tests/weak_coupling_test.cpp
      tests/atomic_limit_test.cpp
      tests/divergence_test.cpp
      tests/saved_results_test.cpp
      tests/io_test.cpp
      tests/ctaux_input_test.cpp
      tests/cli_test.cpp)
  target_link_libraries(opendf_tests PRIVATE alps_opendf ALPS::gf)
  # exact_two_particle.hpp: the two-particle Green's function by exact diagonalization
  target_include_directories(opendf_tests PRIVATE "${PROJECT_SOURCE_DIR}/src/apps/dmft/ctaux/tests")
  target_compile_definitions(opendf_tests PRIVATE
    "$<IF:$<CONFIG:Debug>,ALPS_GF_DEBUG,BOOST_DISABLE_ASSERTS>"
    OPENDF_EXECUTABLE="$<TARGET_FILE:opendf>"
    OPENDF_ATOMIC_EXECUTABLE="$<TARGET_FILE:opendf_atomic>")
  add_dependencies(opendf_tests opendf opendf_atomic)
  alps_add_gtest(opendf_tests COMPONENT dmft)
  # opendf under mpirun: the same results as alone, and one exit code
  if(ALPS_ENABLE_MPI AND MPIEXEC_EXECUTABLE)
    string(JOIN "|" launcher "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${MPIEXEC_PREFLAGS})
    add_executable(opendf_mpi_tests tests/mpi_test.cpp)
    target_link_libraries(opendf_mpi_tests PRIVATE alps_opendf)
    target_compile_definitions(opendf_mpi_tests PRIVATE
      OPENDF_EXECUTABLE="$<TARGET_FILE:opendf>"
      OPENDF_ATOMIC_EXECUTABLE="$<TARGET_FILE:opendf_atomic>"
      OPENDF_MPIEXEC="${launcher}")
    add_dependencies(opendf_mpi_tests opendf opendf_atomic)
    alps_add_gtest(opendf_mpi_tests COMPONENT dmft LABELS mpi TIMEOUT 120 THREADS 3)
  endif()
endif()
