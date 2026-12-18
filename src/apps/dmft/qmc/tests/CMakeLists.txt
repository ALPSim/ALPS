# Copyright (C) 2026 ALPS collaboration. SPDX-License-Identifier: MIT
# Regression tests for the shared DMFT QMC infrastructure.

# The tests include the headers of the solvers in the parent directory,
# as "green_function.h" or "interaction_expansion2/sz_results.hpp".
include_directories("${CMAKE_CURRENT_SOURCE_DIR}/..")

# The exact diagonalization in dmft_exact_impurity.hpp uses Eigen.
find_package(Eigen3 CONFIG QUIET)

add_executable(dmft_fouriertransform_offdiag_numeric dmft_fouriertransform_offdiag_numeric.C)
target_link_libraries(dmft_fouriertransform_offdiag_numeric PRIVATE dmft_qmc_impl)
alps_add_gtest(dmft_fouriertransform_offdiag_numeric COMPONENT dmft LABELS regression)

add_executable(dmft_hilberttransformer_itime_throw dmft_hilberttransformer_itime_throw.C)
target_link_libraries(dmft_hilberttransformer_itime_throw PRIVATE dmft_qmc_impl)
alps_add_gtest(dmft_hilberttransformer_itime_throw COMPONENT dmft LABELS regression)

add_executable(dmft_externalsolver_outfile_param dmft_externalsolver_outfile_param.C)
target_link_libraries(dmft_externalsolver_outfile_param PRIVATE dmft_qmc_impl)
alps_add_gtest(dmft_externalsolver_outfile_param COMPONENT dmft LABELS regression)

add_executable(dmft_reports_replaced_solver_keys dmft_reports_replaced_solver_keys.C)
target_link_libraries(dmft_reports_replaced_solver_keys PRIVATE dmft_qmc_impl)
alps_add_gtest(dmft_reports_replaced_solver_keys COMPONENT dmft LABELS regression)

add_executable(dmft_hilberttransformer_afm_multiband_numeric
               dmft_hilberttransformer_afm_multiband_numeric.C)
target_link_libraries(dmft_hilberttransformer_afm_multiband_numeric PRIVATE dmft_qmc_impl)
alps_add_gtest(dmft_hilberttransformer_afm_multiband_numeric COMPONENT dmft LABELS regression)

add_executable(dmft_hilberttransformer_insulating dmft_hilberttransformer_insulating.C)
target_link_libraries(dmft_hilberttransformer_insulating PRIVATE dmft_qmc_impl)
alps_add_gtest(dmft_hilberttransformer_insulating COMPONENT dmft LABELS regression)

add_executable(dmft_input_files dmft_input_files.C)
target_link_libraries(dmft_input_files PRIVATE ALPS::cthyb)
alps_add_gtest(dmft_input_files COMPONENT dmft LABELS regression)

add_executable(dmft_selfconsistency_convergence dmft_selfconsistency_convergence.C
               ${CMAKE_CURRENT_SOURCE_DIR}/../selfconsistency.C)
target_link_libraries(dmft_selfconsistency_convergence PRIVATE dmft_qmc_impl)
alps_add_gtest(dmft_selfconsistency_convergence COMPONENT dmft LABELS regression)
add_executable(dmft_retarded_interaction dmft_retarded_interaction.C)
target_link_libraries(dmft_retarded_interaction PRIVATE ALPS::cthyb)
alps_add_gtest(dmft_retarded_interaction COMPONENT dmft LABELS regression)
add_executable(dmft_u_matrix dmft_u_matrix.C)
target_link_libraries(dmft_u_matrix PRIVATE dmft_qmc_impl)
alps_add_gtest(dmft_u_matrix COMPONENT dmft LABELS regression)

add_executable(dmft_hilberttransformer_uniform_field dmft_hilberttransformer_uniform_field.C)
target_link_libraries(dmft_hilberttransformer_uniform_field PRIVATE dmft_qmc_impl)
alps_add_gtest(dmft_hilberttransformer_uniform_field COMPONENT dmft LABELS regression)

# dmft stops when SYMMETRIZATION is on together with a field.
foreach(field H H_INIT)
  file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/dmft_symmetrized_${field}/parm"
    "SOLVER = \"Hirsch-Fye\"\nOMEGA_LOOP = 1\nSYMMETRIZATION = true\nMAX_IT = 1\nCONVERGED = 0.001\n"
    "BETA = 4\nU = 2\nt = 0.5\nMU = 0\nN = 16\nNMATSUBARA = 40\nSWEEPS = 100\nTHERMALIZATION = 10\n"
    "${field} = 0.05\n")
  add_test(NAME dmft_rejects_symmetrized_${field}
           COMMAND dmft "${CMAKE_CURRENT_BINARY_DIR}/dmft_symmetrized_${field}/parm")
  set_tests_properties(dmft_rejects_symmetrized_${field} PROPERTIES LABELS "dmft;regression" TIMEOUT 60
    PASS_REGULAR_EXPRESSION "SYMMETRIZATION = true requires H = 0 and H_INIT = 0")
endforeach()

add_executable(dmft_interaction_expansion_choice dmft_interaction_expansion_choice.C)
alps_add_gtest(dmft_interaction_expansion_choice COMPONENT dmft LABELS regression)

add_executable(dmft_ctint_sz_results dmft_ctint_sz_results.C)
target_link_libraries(dmft_ctint_sz_results PRIVATE ALPS::ctint)
alps_add_gtest(dmft_ctint_sz_results COMPONENT dmft LABELS regression)

add_executable(dmft_ctint_max_order dmft_ctint_max_order.C)
target_link_libraries(dmft_ctint_max_order PRIVATE ALPS::ctint)
if(NOT ALPS_ENABLE_MPI)
  alps_add_gtest(dmft_ctint_max_order COMPONENT dmft LABELS regression)
else()
  alps_add_mpi_gtest(dmft_ctint_max_order COMPONENT dmft RANKS 2 LABELS regression)
endif()

# Statistical: checks against the exact atom in units of the error bars, so
# it does not need the serial solver's exact stop after SWEEPS. It runs for
# SWEEPS, not MAX_TIME, so slow builds take longer instead of failing.
add_executable(dmft_ctint_sign dmft_ctint_sign.C)
target_link_libraries(dmft_ctint_sign PRIVATE ALPS::ctint)
if(NOT ALPS_ENABLE_MPI)
  alps_add_gtest(dmft_ctint_sign COMPONENT dmft LABELS regression TIMEOUT 900)
else()
  alps_add_mpi_gtest(dmft_ctint_sign COMPONENT dmft RANKS 2 LABELS regression TIMEOUT 900)
endif()

# The serial solver stops after SWEEPS; under MPI it stops at the adapter's
# scheduled checks, where a rank can still be thermalizing.
if(NOT ALPS_ENABLE_MPI)
  add_executable(dmft_ctint_atomic dmft_ctint_atomic.C)
  target_link_libraries(dmft_ctint_atomic PRIVATE ALPS::ctint)
  alps_add_gtest(dmft_ctint_atomic COMPONENT dmft LABELS regression)

  add_executable(dmft_ctint_thermalization dmft_ctint_thermalization.C)
  target_link_libraries(dmft_ctint_thermalization PRIVATE ALPS::ctint)
  alps_add_gtest(dmft_ctint_thermalization COMPONENT dmft LABELS regression)

  if(TARGET Eigen3::Eigen)
    add_executable(dmft_ctint_exact dmft_ctint_exact.C)
    target_link_libraries(dmft_ctint_exact PRIVATE ALPS::ctint Eigen3::Eigen)
    alps_add_gtest(dmft_ctint_exact COMPONENT dmft LABELS regression TIMEOUT 300)
  endif()
else()
  add_executable(dmft_ctint_thermalization_mpi dmft_ctint_thermalization_mpi.C)
  target_link_libraries(dmft_ctint_thermalization_mpi PRIVATE ALPS::ctint)
  alps_add_mpi_gtest(dmft_ctint_thermalization_mpi COMPONENT dmft RANKS 2 LABELS regression)
endif()

if(TARGET Eigen3::Eigen)
  add_executable(dmft_cthyb_exact dmft_cthyb_exact.C)
  target_link_libraries(dmft_cthyb_exact PRIVATE ALPS::cthyb Eigen3::Eigen)
  if(NOT ALPS_ENABLE_MPI)
    alps_add_gtest(dmft_cthyb_exact COMPONENT dmft LABELS regression TIMEOUT 300)
  else()
    alps_add_mpi_gtest(dmft_cthyb_exact COMPONENT dmft RANKS 2 LABELS regression TIMEOUT 300)
  endif()
endif()

if(TARGET ALPS::cthyb_segment)
  add_executable(dmft_cthyb_segment_exact dmft_cthyb_segment_exact.C)
  target_link_libraries(dmft_cthyb_segment_exact PRIVATE ALPS::cthyb_segment Eigen3::Eigen)
  if(NOT ALPS_ENABLE_MPI)
    alps_add_gtest(dmft_cthyb_segment_exact COMPONENT dmft LABELS regression TIMEOUT 300)
  else()
    alps_add_mpi_gtest(dmft_cthyb_segment_exact COMPONENT dmft RANKS 2 LABELS regression TIMEOUT 300)
  endif()
endif()

# Runs of the dmft program: a parameter file it cannot rewrite, the cases the
# imaginary-time loop refuses, and the MAX_ORDER warning.
add_executable(dmft_runs dmft_runs.C)
target_compile_definitions(dmft_runs PRIVATE DMFT_EXECUTABLE="$<TARGET_FILE:dmft>")
add_dependencies(dmft_runs dmft)
alps_add_gtest(dmft_runs COMPONENT dmft LABELS cli TIMEOUT 240)
