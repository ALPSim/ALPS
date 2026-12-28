# Export of ALPS fermion models to the FCIDUMP integral format.
add_executable(alps2fcidump alps2fcidump.C)
target_link_libraries(alps2fcidump PRIVATE ALPS::alps)
install(TARGETS alps2fcidump
  EXPORT ALPSApplicationTargets
  RUNTIME_DEPENDENCY_SET alps_runtime
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT tools)
set_property(TARGET alps APPEND PROPERTY ALPS_APPLICATION_TARGETS ALPS::alps2fcidump)

if(ALPS_BUILD_TESTING)
  add_test(NAME alps2fcidump_help COMMAND alps2fcidump --help)
  set_tests_properties(alps2fcidump_help PROPERTIES PASS_REGULAR_EXPRESSION "Usage:"
    LABELS "cli" TIMEOUT 60)

  set(fcidump_tests "${CMAKE_CURRENT_SOURCE_DIR}/tests")
  set(fcidump_work "${CMAKE_CURRENT_BINARY_DIR}/test-work")
  file(MAKE_DIRECTORY "${fcidump_work}")
  set(fcidump_xml "ALPS_XML_PATH=set:${PROJECT_SOURCE_DIR}/src/alps/resources")

  # A periodic Hubbard chain with hopping, U, V and mu against a checked-in FCIDUMP.
  add_test(NAME alps2fcidump_hubbard
    COMMAND "${CMAKE_COMMAND}" -DTOOL=$<TARGET_FILE:alps2fcidump>
      -DINPUT=${fcidump_tests}/hubbard.par -DREFERENCE=${fcidump_tests}/hubbard.fcidump
      -P "${fcidump_tests}/compare.cmake"
    WORKING_DIRECTORY "${fcidump_work}")
  set_tests_properties(alps2fcidump_hubbard PROPERTIES
    ENVIRONMENT_MODIFICATION "${fcidump_xml}" LABELS "cli" TIMEOUT 60)

  # Spin-orbital export (--general). spin_orbit: a Hubbard chain with complex
  # spin-orbit hopping and transverse fields, in a BASIS that fixes N alone.
  # spin_y_field: the field By S^y alone, whose h(1up,1dn) = -i By/2 pins the
  # sign of complex couplings. hubbard_general: the restricted test's model
  # over spin orbitals, built from its (Nup,Ndown) blocks. spin_phase
  # (--unrestricted): a ring with spin-dependent complex hopping, a field
  # along z, U, same-spin V and complex pair hopping, which fills every block
  # of the unrestricted layout. They run in the source directory for the test
  # model library.
  foreach(case IN ITEMS
      "general|spin_orbit|spin_orbit"
      "general|spin_y_field|spin_y_field"
      "general|hubbard|hubbard_general"
      "unrestricted|spin_phase|spin_phase_unrestricted")
    string(REPLACE "|" ";" case "${case}")
    list(GET case 0 layout)
    list(GET case 1 name)
    list(GET case 2 reference)
    add_test(NAME alps2fcidump_${layout}_${name}
      COMMAND "${CMAKE_COMMAND}" -DTOOL=$<TARGET_FILE:alps2fcidump> -DARGS=--${layout}
        -DINPUT=${name}.par -DREFERENCE=${fcidump_tests}/${reference}.fcidump
        -DOUTPUT=${fcidump_work}/${layout}_${name}.fcidump -P "${fcidump_tests}/compare.cmake"
      WORKING_DIRECTORY "${fcidump_tests}")
    set_tests_properties(alps2fcidump_${layout}_${name} PROPERTIES
      ENVIRONMENT_MODIFICATION "${fcidump_xml}" LABELS "cli" TIMEOUT 60)
  endforeach()
  # A model that flips spins has no unrestricted FCIDUMP.
  add_test(NAME alps2fcidump_unrestricted_refuses_spin_orbit
    COMMAND alps2fcidump --unrestricted spin_orbit.par
      "${fcidump_work}/refused_unrestricted_spin_orbit.fcidump"
    WORKING_DIRECTORY "${fcidump_tests}")
  set_tests_properties(alps2fcidump_unrestricted_refuses_spin_orbit PROPERTIES
    ENVIRONMENT_MODIFICATION "${fcidump_xml}" PASS_REGULAR_EXPRESSION "flips a spin"
    LABELS "cli" TIMEOUT 60)
  # Refusals of the spin-orbital export.
  foreach(case IN ITEMS
      "open_spin_orbit|fixes neither N"
      "one_sided_pair_hopping|is not the conjugate of[^\n]*not Hermitian"
      "lone_nup|Nup_total is set without Ndown_total"
      "conflicting_n|Nup_total = 2 and Ndown_total = 2 disagree with N_total = 3"
      "conflicting_sz|Nup_total = 2 and Ndown_total = 2 disagree with Sz_total = 1"
      "overfilled|6 up and 0 down electrons do not fit on 4 sites")
    string(REPLACE "|" ";" case "${case}")
    list(GET case 0 name)
    list(GET case 1 expected)
    add_test(NAME alps2fcidump_general_refuses_${name}
      COMMAND alps2fcidump --general ${name}.par "${fcidump_work}/refused_general_${name}.fcidump"
      WORKING_DIRECTORY "${fcidump_tests}")
    set_tests_properties(alps2fcidump_general_refuses_${name} PROPERTIES
      ENVIRONMENT_MODIFICATION "${fcidump_xml}" PASS_REGULAR_EXPRESSION "${expected}"
      LABELS "cli" TIMEOUT 60)
  endforeach()

  # Sector parameters: N_total and Sz_total of "alternative fermion" give NELEC
  # and MS2, and TOTAL_MOMENTUM is ignored.
  foreach(case IN ITEMS
      "constrained_n|NELEC=4, MS2=0"
      "constrained_sz|NELEC=4, MS2=0"
      "momentum|NELEC=4, MS2=0")
    string(REPLACE "|" ";" case "${case}")
    list(GET case 0 name)
    list(GET case 1 expected)
    add_test(NAME alps2fcidump_${name}
      COMMAND alps2fcidump ${name}.par "${fcidump_work}/${name}.fcidump"
      WORKING_DIRECTORY "${fcidump_tests}")
    set_tests_properties(alps2fcidump_${name} PROPERTIES
      ENVIRONMENT_MODIFICATION "${fcidump_xml}" PASS_REGULAR_EXPRESSION "Wrote [^\n]*${expected}"
      LABELS "cli" TIMEOUT 60)
  endforeach()

  # Models an FCIDUMP cannot hold, and electron counts that do not fit, are
  # refused with a message, without a file. They run in the source directory
  # for the test model library; the refused FCIDUMP would go to the build tree.
  foreach(case IN ITEMS
      "fixed_n|BASIS also constrains N "
      "unconstrained|does not fix Nup and Ndown"
      "spin_orbit|does not fix Nup and Ndown[^\n]*--general"
      "lone_nup|Nup_total is set without Ndown_total"
      "conflicting_n|Nup_total = 2 and Ndown_total = 2 disagree with N_total = 3"
      "overfilled|6 up and 0 down electrons do not fit in 4 orbitals")
    string(REPLACE "|" ";" case "${case}")
    list(GET case 0 name)
    list(GET case 1 expected)
    add_test(NAME alps2fcidump_refuses_${name}
      COMMAND alps2fcidump ${name}.par "${fcidump_work}/refused_${name}.fcidump"
      WORKING_DIRECTORY "${fcidump_tests}")
    set_tests_properties(alps2fcidump_refuses_${name} PROPERTIES
      ENVIRONMENT_MODIFICATION "${fcidump_xml}" PASS_REGULAR_EXPRESSION "${expected}"
      LABELS "cli" TIMEOUT 60)
  endforeach()

  add_executable(alps2fcidump_runs tests/alps2fcidump_runs.cpp)
  target_compile_definitions(alps2fcidump_runs PRIVATE
    ALPS2FCIDUMP_EXECUTABLE="$<TARGET_FILE:alps2fcidump>"
    FCIDUMP_TESTS="${fcidump_tests}")
  add_dependencies(alps2fcidump_runs alps2fcidump)
  alps_add_gtest(alps2fcidump_runs COMPONENT fcidump LABELS cli)
endif()
