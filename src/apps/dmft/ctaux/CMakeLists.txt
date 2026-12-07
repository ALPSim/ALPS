# CT-AUX: continuous-time auxiliary-field cluster impurity solver with
# submatrix updates, the impurity solver of the dca program.
# Copyright (C) 2009-2026 by Emanuel Gull
# SPDX-License-Identifier: MIT

# The solver measures G(K, iw) with NFFT3 and is built only with it.
if(NOT ALPS_ENABLE_NFFT)
  message(STATUS "ALPS_ENABLE_NFFT is OFF: ctaux is not built")
  return()
endif()
# It reads G0 and the cluster from the dca framework (alps_dca, which needs Eigen).
if(NOT TARGET alps_dca)
  message(STATUS "dca is not built: ctaux is not built")
  return()
endif()

list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/src/apps/dmft/qmc/ct-hyb-segment/cmake")
find_package(NFFT3 REQUIRED)

# The solver without its main(), shared by the ctaux program and the tests.
add_library(alps_ctaux STATIC
    ctauxaux.cpp
    ctauxcluster.cpp
    ctauxfreqmeas.cpp
    ctauxmeasurements.cpp
    ctauxrecompute.cpp
    ctauxsim.cpp
    ctauxspinflips.cpp
    ctauxupdates.cpp)
target_include_directories(alps_ctaux PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}" ${NFFT3_INCLUDE_DIRS})
target_link_libraries(alps_ctaux PUBLIC alps_dca ALPS::alps ${NFFT3_LIBRARIES})

add_executable(ctaux ctauxmain.cpp)
target_link_libraries(ctaux PRIVATE alps_ctaux)
alps_install_applications(ctaux)

if(ALPS_BUILD_TESTING)
  # dca runs ctaux for one iteration and the test compares with exact results:
  # exact diagonalization of the isolated 2x2 Hubbard cluster (normal state and
  # antiferromagnetic double unit cell) and of a one-site cluster with a
  # discrete bath, in units of the error bars, and G = G0 at U = 0 in all
  # frameworks. Debug builds run fewer sweeps.
  add_executable(ctaux_exact_test tests/exact_test.cpp)
  target_link_libraries(ctaux_exact_test PRIVATE alps_dca)
  target_include_directories(ctaux_exact_test PRIVATE "${PROJECT_SOURCE_DIR}/src/apps/dmft/qmc/tests")
  target_compile_definitions(ctaux_exact_test PRIVATE
    DCA_EXECUTABLE="$<TARGET_FILE:dca>"
    CTAUX_EXECUTABLE="$<TARGET_FILE:ctaux>"
    DCA_CLUSTER_LIBRARY="${PROJECT_SOURCE_DIR}/src/apps/dmft/dca/libcluster/cluster.xml"
    CTAUX_TEST_SWEEPS=$<IF:$<CONFIG:Debug>,30000,100000>)
  add_dependencies(ctaux_exact_test dca ctaux)
  # Under ASan and UBSan (Debug) a 2x2 case takes about two minutes.
  alps_add_gtest(ctaux_exact_test COMPONENT dmft LABELS regression TIMEOUT 900)
endif()
