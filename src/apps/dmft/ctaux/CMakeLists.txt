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
