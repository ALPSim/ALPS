# SPDX-License-Identifier: MIT
# Runs of the quantum Monte Carlo programs, compared with exact results and
# with other estimators of the same run.

if(NOT TARGET parameter2xml)
  return()
endif()

# The programs that are built, as compile definitions <NAME>_EXECUTABLE.
set(qmc_programs)
set(qmc_definitions PARAMETER2XML_EXECUTABLE="$<TARGET_FILE:parameter2xml>")
foreach(program loop dirloop_sse worm qwl qwl_evaluate convert2xml)
  if(TARGET ${program})
    list(APPEND qmc_programs ${program})
    string(TOUPPER ${program} name)
    list(APPEND qmc_definitions ${name}_EXECUTABLE="$<TARGET_FILE:${program}>")
  endif()
endforeach()

add_executable(qmc_exact qmc_exact.cpp)
# Unoptimized builds are about ten times slower: shorter runs
target_compile_definitions(qmc_exact PRIVATE ${qmc_definitions} $<$<CONFIG:Debug>:QMC_EXACT_SHORT>)
add_dependencies(qmc_exact parameter2xml ${qmc_programs})
alps_add_gtest(qmc_exact COMPONENT qmc LABELS cli TIMEOUT 120)

if(TARGET dirloop_sse AND TARGET worm)
  add_executable(qmc_estimators qmc_estimators.cpp)
  target_compile_definitions(qmc_estimators PRIVATE ${qmc_definitions})
  add_dependencies(qmc_estimators parameter2xml ${qmc_programs})
  alps_add_gtest(qmc_estimators COMPONENT qmc LABELS cli TIMEOUT 120)
endif()

if(TARGET convert2xml)
  add_executable(qmc_runs qmc_runs.cpp)
  target_compile_definitions(qmc_runs PRIVATE ${qmc_definitions})
  add_dependencies(qmc_runs parameter2xml ${qmc_programs})
  alps_add_gtest(qmc_runs COMPONENT qmc LABELS cli TIMEOUT 120)
endif()
