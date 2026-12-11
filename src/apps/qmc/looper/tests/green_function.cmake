# loop has no estimator for the Green's function. A task that asks for it
# must stop with an error that names the parameter, before the run (#420).
file(REMOVE_RECURSE "${test_dir}")
file(MAKE_DIRECTORY "${test_dir}")
set(ENV{ALPS_XML_PATH} "${xml_dir}")
file(WRITE "${test_dir}/chain" [=[
ALGORITHM="loop"
LATTICE="chain lattice"
L=4
MODEL="spin"
local_S=1/2
J=1
T=1
THERMALIZATION=100
SWEEPS=500
MEASURE[Green Function]=true
]=])

execute_process(COMMAND "${parameter2xml}" chain
  WORKING_DIRECTORY "${test_dir}" OUTPUT_QUIET RESULT_VARIABLE status)
if(NOT status EQUAL 0)
  message(FATAL_ERROR "parameter2xml failed (${status})")
endif()
execute_process(COMMAND "${loop}" chain.in.xml
  WORKING_DIRECTORY "${test_dir}" OUTPUT_VARIABLE out ERROR_VARIABLE err
  RESULT_VARIABLE status)
if(status EQUAL 0)
  message(FATAL_ERROR "loop accepted MEASURE[Green Function]:\n${out}${err}")
endif()
if(NOT "${out}${err}" MATCHES "MEASURE\\[Green Function\\] is not available in the loop application")
  message(FATAL_ERROR "loop did not say why it stopped:\n${out}${err}")
endif()
