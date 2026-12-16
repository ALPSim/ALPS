# Copyright Matthias Troyer and Synge Todo 2009-2013.
# SPDX-License-Identifier: MIT

alps_add_test(lattice2xml)
set_property(TEST lattice2xml PROPERTY LABELS "cli;compatibility")

# Jobs run by the scheduler of the applications (scheduler_runs.cpp).
set(scheduler_definitions)
set(scheduler_programs)
foreach(program sparsediag worm spinmc qwl qwl_evaluate)
  if(TARGET ${program})
    string(TOUPPER ${program} name)
    list(APPEND scheduler_definitions ${name}_EXECUTABLE="$<TARGET_FILE:${program}>")
    list(APPEND scheduler_programs ${program})
  endif()
endforeach()
if(scheduler_programs)
  add_executable(scheduler_runs scheduler_runs.cpp)
  target_compile_definitions(scheduler_runs PRIVATE ${scheduler_definitions})
  add_dependencies(scheduler_runs ${scheduler_programs})
  alps_add_gtest(scheduler_runs COMPONENT scheduler LABELS cli TIMEOUT 120)
  if(ALPS_ENABLE_MPI AND MPIEXEC_EXECUTABLE AND (TARGET spinmc OR TARGET qwl))
    string(JOIN "|" launcher "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${MPIEXEC_PREFLAGS})
    add_executable(scheduler_runs_mpi scheduler_runs.cpp)
    target_compile_definitions(scheduler_runs_mpi PRIVATE ${scheduler_definitions}
      SCHEDULER_MPIEXEC="${launcher}")
    # only the programs of the MPI cases, which the MPI job builds
    set(scheduler_mpi_programs)
    foreach(program spinmc qwl qwl_evaluate)
      if(TARGET ${program})
        list(APPEND scheduler_mpi_programs ${program})
      endif()
    endforeach()
    add_dependencies(scheduler_runs_mpi ${scheduler_mpi_programs})
    alps_add_gtest(scheduler_runs_mpi COMPONENT scheduler LABELS cli mpi TIMEOUT 300 THREADS 3)
  endif()
endif()

find_package(Python 3.10 QUIET COMPONENTS Interpreter)
if(Python_Interpreter_FOUND)
  if(TARGET dmft)
    add_test(NAME dmft_parm_rewrite
      COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_dmft_parm_rewrite.py" "$<TARGET_FILE:dmft>")
    set_tests_properties(dmft_parm_rewrite PROPERTIES TIMEOUT 240 LABELS "cli")
    add_test(NAME dmft_itime_loop_refusals
      COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_dmft_itime_loop.py" "$<TARGET_FILE:dmft>")
    set_tests_properties(dmft_itime_loop_refusals PROPERTIES TIMEOUT 120 LABELS "cli")
    add_test(NAME dmft_ctint_max_order
      COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_dmft_ctint_max_order.py" "$<TARGET_FILE:dmft>")
    set_tests_properties(dmft_ctint_max_order PROPERTIES TIMEOUT 240 LABELS "cli")
  endif()
  if(TARGET spinmc)
    add_test(NAME spinmc_exact
      COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_spinmc_exact.py"
        "$<TARGET_FILE:spinmc>" "${PROJECT_SOURCE_DIR}/src/alps/resources")
    set_tests_properties(spinmc_exact PROPERTIES TIMEOUT 120 LABELS "cli;compatibility")
    add_test(NAME spinmc_cluster_magnetization
      COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_spinmc_cluster.py"
        "$<TARGET_FILE:spinmc>" "${PROJECT_SOURCE_DIR}/src/alps/resources")
    set_tests_properties(spinmc_cluster_magnetization PROPERTIES TIMEOUT 120 LABELS "cli;compatibility")
  endif()
  if(TARGET simplemc AND TARGET parameter2xml)
    add_test(NAME simplemc_exact
      COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_simplemc_exact.py"
        "$<TARGET_FILE:simplemc>" "$<TARGET_FILE:parameter2xml>" "${PROJECT_SOURCE_DIR}/src/alps/resources")
    set_tests_properties(simplemc_exact PROPERTIES TIMEOUT 120 LABELS "cli")
  endif()
  foreach(application loop dirloop_sse worm)
    if(TARGET ${application} AND TARGET parameter2xml)
      add_test(NAME qmc_exact_${application}
        COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_qmc_exact.py" ${application}
          "$<TARGET_FILE:${application}>" "$<TARGET_FILE:parameter2xml>" "${PROJECT_SOURCE_DIR}/src/alps/resources"
          # Unoptimized builds are about ten times slower: shorter runs
          "$<$<CONFIG:Debug>:--short>")
      set_tests_properties(qmc_exact_${application} PROPERTIES TIMEOUT 120 LABELS "cli;qmc")
    endif()
  endforeach()
  foreach(application dirloop_sse worm)
    if(TARGET ${application} AND TARGET parameter2xml)
      add_test(NAME qmc_estimators_${application}
        COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_qmc_estimators.py" ${application}
          "$<TARGET_FILE:${application}>" "$<TARGET_FILE:parameter2xml>" "${PROJECT_SOURCE_DIR}/src/alps/resources")
      set_tests_properties(qmc_estimators_${application} PROPERTIES TIMEOUT 120 LABELS "cli;qmc")
    endif()
  endforeach()
  if(TARGET dirloop_sse)
    add_test(NAME dirloop_sse_cutoff_growth
      COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_dirloop_sse_cutoff.py"
        "$<TARGET_FILE:dirloop_sse>" "${PROJECT_SOURCE_DIR}/src/alps/resources")
    set_tests_properties(dirloop_sse_cutoff_growth PROPERTIES TIMEOUT 120 LABELS "cli")
  endif()
  if(TARGET qwl AND TARGET qwl_evaluate AND TARGET parameter2xml)
    add_test(NAME qwl_supported_models
      COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_qwl_supported_models.py"
        "$<TARGET_FILE:qwl>" "$<TARGET_FILE:qwl_evaluate>" "$<TARGET_FILE:parameter2xml>"
        "${PROJECT_SOURCE_DIR}/src/alps/resources")
    set_tests_properties(qwl_supported_models PROPERTIES TIMEOUT 120 LABELS "cli")
  endif()
endif()
