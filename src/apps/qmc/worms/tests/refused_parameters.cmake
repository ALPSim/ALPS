# Parameters the worm cannot honour stop the task with an error that names
# them, instead of a result that silently ignores them:
# - MEASURE[Green Function]: the worm has no estimator for it (it reported zeros).
# - MIN_NUMBER, MAX_NUMBER: read but never used (#386).
file(REMOVE_RECURSE "${test_dir}")
file(MAKE_DIRECTORY "${test_dir}")
set(ENV{ALPS_XML_PATH} "${xml_dir}")

function(expect_refused name line message)
  file(WRITE "${test_dir}/${name}" "LATTICE=\"chain lattice\"
L=4
MODEL=\"hardcore boson\"
t=1
mu=0.2
T=1
THERMALIZATION=100
SWEEPS=500
${line}
")
  execute_process(COMMAND "${parameter2xml}" ${name}
    WORKING_DIRECTORY "${test_dir}" OUTPUT_QUIET RESULT_VARIABLE status)
  if(NOT status EQUAL 0)
    message(FATAL_ERROR "parameter2xml failed for ${name} (${status})")
  endif()
  execute_process(COMMAND "${worm}" --Tmin 1 ${name}.in.xml
    WORKING_DIRECTORY "${test_dir}" OUTPUT_VARIABLE out ERROR_VARIABLE err
    RESULT_VARIABLE status)
  if(status EQUAL 0)
    message(FATAL_ERROR "worm accepted ${line}:\n${out}${err}")
  endif()
  if(NOT "${out}${err}" MATCHES "${message}")
    message(FATAL_ERROR "worm did not say why it stopped for ${line}:\n${out}${err}")
  endif()
endfunction()

expect_refused(green "MEASURE[Green Function]=true"
  "MEASURE\\[Green Function\\] is not available in the worm application")
expect_refused(min_number "MIN_NUMBER=1" "MIN_NUMBER and MAX_NUMBER have no effect")
expect_refused(max_number "MAX_NUMBER=2" "MIN_NUMBER and MAX_NUMBER have no effect")
