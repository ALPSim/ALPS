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
    ctauxfourpoint.cpp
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
  # frameworks, and the two-particle Green's function at U = 0 on the 8-site
  # cluster, the Wick products of G0. Debug builds run fewer sweeps.
  add_executable(ctaux_exact_test tests/exact_test.cpp)
  target_link_libraries(ctaux_exact_test PRIVATE alps_dca)
  target_include_directories(ctaux_exact_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}"
                             "${PROJECT_SOURCE_DIR}/src/apps/dmft/qmc/tests")
  target_compile_definitions(ctaux_exact_test PRIVATE
    DCA_EXECUTABLE="$<TARGET_FILE:dca>"
    CTAUX_EXECUTABLE="$<TARGET_FILE:ctaux>"
    DCA_CLUSTER_LIBRARY="${PROJECT_SOURCE_DIR}/src/apps/dmft/dca/libcluster/cluster.xml"
    CTAUX_TEST_SWEEPS=$<IF:$<CONFIG:Debug>,30000,100000>)
  add_dependencies(ctaux_exact_test dca ctaux)
  # Under ASan and UBSan (Debug) a 2x2 case takes about two minutes.
  alps_add_gtest(ctaux_exact_test COMPONENT dmft LABELS regression TIMEOUT 900)

  # The two-particle measurement against the exact G4 of the isolated 2x2
  # cluster and 4-site chain at weak coupling, and against CT-HYB-SEGMENT for
  # a one-site cluster with a bath (tests/fourpoint_test.cpp). Too slow to run
  # on every pull request, so it is an extensive test.
  if(ALPS_BUILD_EXTENSIVE_TESTS)
    add_executable(ctaux_fourpoint_test tests/fourpoint_test.cpp)
    target_link_libraries(ctaux_fourpoint_test PRIVATE alps_dca)
    target_include_directories(ctaux_fourpoint_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}"
                               "${PROJECT_SOURCE_DIR}/src/apps/dmft/qmc/tests")
    target_compile_definitions(ctaux_fourpoint_test PRIVATE
      DCA_EXECUTABLE="$<TARGET_FILE:dca>"
      CTAUX_EXECUTABLE="$<TARGET_FILE:ctaux>"
      DCA_CLUSTER_LIBRARY="${PROJECT_SOURCE_DIR}/src/apps/dmft/dca/libcluster/cluster.xml"
      CTAUX_TEST_SWEEPS=$<IF:$<CONFIG:Debug>,30000,100000>)
    add_dependencies(ctaux_fourpoint_test dca ctaux)
    if(TARGET ct-hyb-segment)
      target_compile_definitions(ctaux_fourpoint_test PRIVATE
        CTHYB_SEGMENT_EXECUTABLE="$<TARGET_FILE:ct-hyb-segment>"
        CTHYB_TEST_RUNS=16
        CTHYB_TEST_SWEEPS=$<IF:$<CONFIG:Debug>,100000,400000>)
      add_dependencies(ctaux_fourpoint_test ct-hyb-segment)
    endif()
    alps_add_gtest(ctaux_fourpoint_test COMPONENT dmft LABELS extensive regression TIMEOUT 1200)
  endif()
endif()
