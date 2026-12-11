# Copyright Matthias Troyer and Synge Todo 2009-2013.
# SPDX-License-Identifier: MIT

alps_add_test(lattice2xml)
set_property(TEST lattice2xml PROPERTY LABELS "cli;compatibility")

foreach(app sparsediag worm)
  if(NOT TARGET ${app})
    continue()
  endif()
  add_test(NAME scheduler_task_failure_${app}
    COMMAND "${CMAKE_COMMAND}" "-DAPP=$<TARGET_FILE:${app}>"
      "-DXML_PATH=${PROJECT_SOURCE_DIR}/src/alps/resources"
      "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/scheduler_task_failure_${app}"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/scheduler_task_failure.cmake")
  set_tests_properties(scheduler_task_failure_${app} PROPERTIES LABELS "cli;scheduler"
    TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
endforeach()

find_package(Python 3.10 QUIET COMPONENTS Interpreter)
if(Python_Interpreter_FOUND)
  set(archive_arguments "$<TARGET_FILE:txt2archive>" "$<TARGET_FILE:xml2archive>")
  if(TARGET archive)
    list(APPEND archive_arguments "$<TARGET_FILE:archive>")
  endif()
  add_test(NAME archive_cli_contract
    COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/archive_contract.py"
      ${archive_arguments})
  set_tests_properties(archive_cli_contract PROPERTIES TIMEOUT 60 LABELS "cli;compatibility")
  if(TARGET p2h5)
    add_test(NAME p2h5_cli
      COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_p2h5.py" "$<TARGET_FILE:p2h5>")
    set_tests_properties(p2h5_cli PROPERTIES TIMEOUT 60 LABELS "cli")
  endif()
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
    add_test(NAME scheduler_sweeps_spinmc
      COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_scheduler_sweeps.py"
        "$<TARGET_FILE:spinmc>" "${PROJECT_SOURCE_DIR}/src/alps/resources")
    set_tests_properties(scheduler_sweeps_spinmc PROPERTIES TIMEOUT 120 LABELS "cli;scheduler")
    if(ALPS_ENABLE_MPI AND MPIEXEC_EXECUTABLE)
      add_test(NAME scheduler_sweeps_spinmc_mpi
        COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_scheduler_sweeps.py"
          "$<TARGET_FILE:spinmc>" "${PROJECT_SOURCE_DIR}/src/alps/resources"
          "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "2" ${MPIEXEC_PREFLAGS})
      set_tests_properties(scheduler_sweeps_spinmc_mpi PROPERTIES TIMEOUT 120 PROCESSORS 2 LABELS "cli;scheduler;mpi")
    endif()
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
  if(TARGET qwl AND TARGET qwl_evaluate AND ALPS_ENABLE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(NAME scheduler_qwl_runs_mpi
      COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/check_scheduler_qwl_runs.py"
        "$<TARGET_FILE:qwl>" "$<TARGET_FILE:qwl_evaluate>" "${PROJECT_SOURCE_DIR}/src/alps/resources"
        "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "3" ${MPIEXEC_PREFLAGS})
    set_tests_properties(scheduler_qwl_runs_mpi PROPERTIES TIMEOUT 300 PROCESSORS 3 LABELS "cli;scheduler;mpi")
  endif()
endif()
