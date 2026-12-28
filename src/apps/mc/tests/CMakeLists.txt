# SPDX-License-Identifier: MIT
# Runs of spinmc and simplemc compared with exact results of small systems
# (classical_chain.hpp and alps/testing/mc_hypothesis.hpp).

add_executable(spinmc_runs spinmc_runs.cpp)
target_compile_definitions(spinmc_runs PRIVATE SPINMC_EXECUTABLE="$<TARGET_FILE:spinmc>")
add_dependencies(spinmc_runs spinmc)
alps_add_gtest(spinmc_runs COMPONENT mc LABELS cli compatibility TIMEOUT 120)

if(TARGET parameter2xml)
  add_executable(simplemc_runs simplemc_runs.cpp)
  target_compile_definitions(simplemc_runs PRIVATE
    SIMPLEMC_EXECUTABLE="$<TARGET_FILE:simplemc>"
    PARAMETER2XML_EXECUTABLE="$<TARGET_FILE:parameter2xml>")
  add_dependencies(simplemc_runs simplemc parameter2xml)
  alps_add_gtest(simplemc_runs COMPONENT mc LABELS cli TIMEOUT 120)
endif()
