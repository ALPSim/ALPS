# Copyright Matthias Troyer and Synge Todo 2009-2013.
# SPDX-License-Identifier: MIT

add_executable(maxent_linear_grid_numeric linear_grid.cpp)
target_include_directories(maxent_linear_grid_numeric PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(maxent_linear_grid_numeric PRIVATE ALPS::maxent Eigen3::Eigen)
alps_add_gtest(maxent_linear_grid_numeric COMPONENT maxent LABELS scientific TIMEOUT 120)

add_executable(maxent_grid_kernel grid_kernel.cpp)
target_include_directories(maxent_grid_kernel PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
# The SVD check calls the header's inline LAPACK wrapper directly.
target_compile_definitions(maxent_grid_kernel PRIVATE HAVE_LAPACK)
target_link_libraries(maxent_grid_kernel PRIVATE ALPS::maxent Eigen3::Eigen ${ALPS_LAPACK_TARGET})
alps_add_gtest(maxent_grid_kernel COMPONENT maxent LABELS scientific TIMEOUT 30)

# Keep a native public-API/linkage probe alongside the shared scientific oracle.
add_executable(maxent_api_contract "${PROJECT_SOURCE_DIR}/tests/cmake/consumer/maxent_independent.cpp")
target_link_libraries(maxent_api_contract PRIVATE ALPS::maxent)
alps_add_test(maxent_api_contract)
set_property(TEST maxent_api_contract PROPERTY LABELS "maxent;integration")

# The maxent program: command line, refused input, text and HDF5 output.
add_executable(maxent_cli maxent_cli.cpp)
target_compile_definitions(maxent_cli PRIVATE MAXENT_EXECUTABLE="$<TARGET_FILE:maxent>")
target_link_libraries(maxent_cli PRIVATE ALPS::hdf5)
add_dependencies(maxent_cli maxent)
alps_add_gtest(maxent_cli COMPONENT maxent LABELS cli TIMEOUT 120)

# The physical reference cases (reference.py) are shared with the Python
# binding's test, python/pyalps/tests/test_maxent_reference.py.
find_package(Python 3.10 QUIET COMPONENTS Interpreter)
if(Python_Interpreter_FOUND)
  execute_process(COMMAND "${Python_EXECUTABLE}" -c "import numpy, h5py"
    RESULT_VARIABLE missing_reference_dependencies ERROR_QUIET)
  if(NOT missing_reference_dependencies)
    add_test(NAME maxent_reference
      COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/reference.py" "$<TARGET_FILE:maxent>")
    set_tests_properties(maxent_reference PROPERTIES TIMEOUT 120 LABELS "maxent;scientific"
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    if(WIN32)
      foreach(directory IN LISTS ALPS_RUNTIME_LIBRARY_DIRS)
        set_property(TEST maxent_reference APPEND PROPERTY ENVIRONMENT_MODIFICATION
          "PATH=path_list_prepend:${directory}")
      endforeach()
    endif()
  else()
    message(STATUS "Skipping MaxEnt reference test: NumPy and h5py are unavailable for ${Python_EXECUTABLE}")
  endif()
else()
  message(STATUS "Skipping MaxEnt reference test: Python 3.10 or newer is unavailable")
endif()
