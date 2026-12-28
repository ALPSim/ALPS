# SPDX-License-Identifier: MIT
add_executable(sparsediag_parameters sparsediag_parameters.cpp)
target_link_libraries(sparsediag_parameters PRIVATE ALPS::alps)
alps_add_gtest(sparsediag_parameters COMPONENT diag)

add_executable(fulldiag_parameters fulldiag_parameters.cpp)
target_link_libraries(fulldiag_parameters PRIVATE fulldiag_impl)
alps_add_gtest(fulldiag_parameters COMPONENT diag)

# Runs of the programs: refused parameters, a field given as an expression,
# and the measurements of the ground state.
add_executable(diag_runs diag_runs.cpp)
target_compile_definitions(diag_runs PRIVATE
  SPARSEDIAG_EXECUTABLE="$<TARGET_FILE:sparsediag>"
  FULLDIAG_EXECUTABLE="$<TARGET_FILE:fulldiag>"
  FULLDIAG_EVALUATE_EXECUTABLE="$<TARGET_FILE:fulldiag_evaluate>")
add_dependencies(diag_runs sparsediag fulldiag fulldiag_evaluate)
alps_add_gtest(diag_runs COMPONENT diag LABELS cli)
