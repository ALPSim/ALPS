# Run alps2fcidump on INPUT, with the options in ARGS, and compare its FCIDUMP
# with REFERENCE byte for byte. OUTPUT (default out.fcidump) is where it goes.
# The test couplings are dyadic, so every integral is exact in binary.
if(NOT OUTPUT)
  set(OUTPUT out.fcidump)
endif()
separate_arguments(ARGS)
execute_process(COMMAND "${TOOL}" ${ARGS} "${INPUT}" "${OUTPUT}" RESULT_VARIABLE status)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "alps2fcidump failed: ${status}")
endif()
execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files "${OUTPUT}" "${REFERENCE}"
  RESULT_VARIABLE differs)
if(differs)
  file(READ "${OUTPUT}" written)
  message(FATAL_ERROR "${OUTPUT} differs from ${REFERENCE}:\n${written}")
endif()
