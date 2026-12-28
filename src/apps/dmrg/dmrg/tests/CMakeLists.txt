# DMRG scratch-file and parameter tests, owned by the solver.

add_executable(dmrg_temporary_files dmrg_temporary_files.cpp)
target_include_directories(dmrg_temporary_files PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/..")
target_link_libraries(dmrg_temporary_files PRIVATE ALPS::utilities)
alps_add_gtest(dmrg_temporary_files COMPONENT dmrg LABELS utilities compatibility)

add_executable(dmrg_checkpoint_files dmrg_checkpoint_files.cpp)
target_include_directories(dmrg_checkpoint_files PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/..")
target_link_libraries(dmrg_checkpoint_files PRIVATE ALPS::alps)
alps_add_gtest(dmrg_checkpoint_files COMPONENT dmrg)

add_executable(dmrg_signals dmrg_signals.cpp)
target_include_directories(dmrg_signals PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/..")
target_link_libraries(dmrg_signals PRIVATE ALPS::alps)
alps_add_gtest(dmrg_signals COMPONENT dmrg)

if(TARGET dmrg)
  # A run of the dmrg program: the form and storage order of the SAVE_MPS output.
  add_executable(dmrg_mps_metadata dmrg_mps_metadata.cpp)
  target_link_libraries(dmrg_mps_metadata PRIVATE ALPS::alps)
  target_compile_definitions(dmrg_mps_metadata PRIVATE
    DMRG_EXECUTABLE="$<TARGET_FILE:dmrg>")
  add_dependencies(dmrg_mps_metadata dmrg)
  alps_add_gtest(dmrg_mps_metadata COMPONENT dmrg LABELS integration TIMEOUT 120)
endif()

if(TARGET dmrg AND TARGET parameter2xml)
  add_test(NAME dmrg_scratch_cleanup
    COMMAND ${CMAKE_COMMAND}
      "-Ddmrg=$<TARGET_FILE:dmrg>"
      "-Dparameter2xml=$<TARGET_FILE:parameter2xml>"
      "-Dxml_dir=${PROJECT_SOURCE_DIR}/src/alps/resources"
      "-Dtest_dir=${CMAKE_CURRENT_BINARY_DIR}/dmrg-scratch"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/dmrg_scratch_cleanup.cmake")
  set_tests_properties(dmrg_scratch_cleanup PROPERTIES LABELS "dmrg" TIMEOUT 120)

  add_test(NAME dmrg_checkpoint_cache
    COMMAND ${CMAKE_COMMAND}
      "-Ddmrg=$<TARGET_FILE:dmrg>"
      "-Dparameter2xml=$<TARGET_FILE:parameter2xml>"
      "-Dxml_dir=${PROJECT_SOURCE_DIR}/src/alps/resources"
      "-Dtest_dir=${CMAKE_CURRENT_BINARY_DIR}/dmrg-checkpoint"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/dmrg_checkpoint_cache.cmake")
  set_tests_properties(dmrg_checkpoint_cache PROPERTIES LABELS "dmrg" TIMEOUT 300)

  add_test(NAME dmrg_nsite_terms
    COMMAND ${CMAKE_COMMAND}
      "-Ddmrg=$<TARGET_FILE:dmrg>"
      "-Dparameter2xml=$<TARGET_FILE:parameter2xml>"
      "-Dxml_dir=${PROJECT_SOURCE_DIR}/src/alps/resources"
      "-Dtest_dir=${CMAKE_CURRENT_BINARY_DIR}/dmrg-nsite"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/dmrg_nsite_terms.cmake")
  set_tests_properties(dmrg_nsite_terms PROPERTIES LABELS "dmrg" TIMEOUT 120)

  add_test(NAME dmrg_measure_local
    COMMAND ${CMAKE_COMMAND}
      "-Ddmrg=$<TARGET_FILE:dmrg>"
      "-Dparameter2xml=$<TARGET_FILE:parameter2xml>"
      "-Dxml_dir=${PROJECT_SOURCE_DIR}/src/alps/resources"
      "-Dtest_dir=${CMAKE_CURRENT_BINARY_DIR}/dmrg-measure-local"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/dmrg_measure_local.cmake")
  set_tests_properties(dmrg_measure_local PROPERTIES LABELS "dmrg" TIMEOUT 120)

  add_test(NAME dmrg_quantum_number_changes
    COMMAND ${CMAKE_COMMAND}
      "-Ddmrg=$<TARGET_FILE:dmrg>"
      "-Dparameter2xml=$<TARGET_FILE:parameter2xml>"
      "-Dxml_dir=${PROJECT_SOURCE_DIR}/src/alps/resources"
      "-Dtest_dir=${CMAKE_CURRENT_BINARY_DIR}/dmrg-quantum-number-changes"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/dmrg_quantum_number_changes.cmake")
  set_tests_properties(dmrg_quantum_number_changes PROPERTIES LABELS "dmrg" TIMEOUT 120)
endif()

add_executable(dmrg_parameters dmrg_parameters.cpp)
target_include_directories(dmrg_parameters PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/..")
target_link_libraries(dmrg_parameters PRIVATE ALPS::alps)
alps_add_gtest(dmrg_parameters COMPONENT dmrg)

add_executable(dmrg_measure_local_site_i dmrg_measure_local_site_i.cpp)
target_compile_definitions(dmrg_measure_local_site_i PRIVATE
  DMRG_EXECUTABLE="$<TARGET_FILE:dmrg>"
  PARAMETER2XML_EXECUTABLE="$<TARGET_FILE:parameter2xml>")
add_dependencies(dmrg_measure_local_site_i dmrg parameter2xml)
alps_add_gtest(dmrg_measure_local_site_i COMPONENT dmrg)

if(TARGET dmrg)
  add_test(NAME dmrg.invalid_parameter
    COMMAND "${CMAKE_COMMAND}" "-DAPP=$<TARGET_FILE:dmrg>"
      "-DXML_PATH=${PROJECT_SOURCE_DIR}/src/alps/resources"
      "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/invalid_parameter"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/invalid_parameter.cmake")
  set_tests_properties(dmrg.invalid_parameter PROPERTIES LABELS "dmrg;cli"
    TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")

  add_test(NAME dmrg.same_seed
    COMMAND "${CMAKE_COMMAND}" "-DAPP=$<TARGET_FILE:dmrg>"
      "-DXML_PATH=${PROJECT_SOURCE_DIR}/src/alps/resources"
      "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/same_seed"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/same_seed.cmake")
  set_tests_properties(dmrg.same_seed PROPERTIES LABELS "dmrg"
    TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")

  if(ALPS_ENABLE_OPENMP)
    add_test(NAME dmrg.openmp_threads
      COMMAND "${CMAKE_COMMAND}" "-DAPP=$<TARGET_FILE:dmrg>"
        "-DXML_PATH=${PROJECT_SOURCE_DIR}/src/alps/resources"
        "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/openmp_threads"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/openmp_threads.cmake")
    set_tests_properties(dmrg.openmp_threads PROPERTIES LABELS "dmrg"
      TIMEOUT 120 PROCESSORS 4)
  endif()
endif()
