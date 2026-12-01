# fulldiag_evaluate with MEASURE_CORRELATIONS, MEASURE_STRUCTURE_FACTOR and
# MEASURE_LOCAL: it crashed reading the vector measurements back (#422), and
# convert2xml left them out. Checked with and without translation symmetry;
# local measurements are only taken without it.
# Heisenberg ring of 6 sites: <Sz_i Sz_i> = 1/4, and <Sz_i Sz_i+1> from a
# dense diagonalization, -0.116761102 at T = 0.5 and -0.068460587 at T = 1.
file(REMOVE_RECURSE "${test_dir}")
file(MAKE_DIRECTORY "${test_dir}")
set(ENV{ALPS_XML_PATH} "${xml_dir}")
set(model [=[
LATTICE="chain lattice"
L=6
MODEL="spin"
local_S=1/2
J=1
CONSERVED_QUANTUMNUMBERS="Sz"
MEASURE_CORRELATIONS[zz]="Sz"
MEASURE_STRUCTURE_FACTOR[Sq]="Sz"
]=])
file(WRITE "${test_dir}/ts" "${model}")
file(WRITE "${test_dir}/nots" "${model}TRANSLATION_SYMMETRY=false\nMEASURE_LOCAL[loc]=\"Sz\"\n")

function(run name)
  execute_process(COMMAND ${ARGN}
    WORKING_DIRECTORY "${test_dir}" OUTPUT_VARIABLE out ERROR_VARIABLE err
    RESULT_VARIABLE status)
  if(NOT status EQUAL 0)
    message(FATAL_ERROR "${name} failed (${status}):\n${out}${err}")
  endif()
endfunction()

# the y values of one set (0 = first) of a plot must lie in the given ranges
function(check file set)
  file(READ "${test_dir}/${file}" plot)
  string(REGEX MATCHALL "<set[^>]*>([^<]|<[^/]|</[^s])*</set>" sets "${plot}")
  list(GET sets ${set} values)
  string(REGEX MATCHALL "<y>[^<]*</y>" ys "${values}")
  list(LENGTH ys n)
  list(LENGTH ARGN m)
  if(NOT n EQUAL m)
    message(FATAL_ERROR "${file}, set ${set}: expected ${m} values:\n${plot}")
  endif()
  math(EXPR last "${n} - 1")
  foreach(i RANGE ${last})
    list(GET ys ${i} y)
    list(GET ARGN ${i} range)
    string(REPLACE ":" ";" range "${range}")
    list(GET range 0 low)
    list(GET range 1 high)
    string(REGEX REPLACE "</?y>" "" y "${y}")
    if(NOT y GREATER_EQUAL low OR NOT y LESS_EQUAL high)
      message(FATAL_ERROR "${file}, set ${set}: value ${i} is ${y}, expected ${low} to ${high}:\n${plot}")
    endif()
  endforeach()
endfunction()

foreach(task ts nots)
  run(parameter2xml "${parameter2xml}" ${task})
  run(fulldiag "${fulldiag}" ${task}.in.xml)
  run(fulldiag_evaluate "${fulldiag_evaluate}" --T_MIN 0.5 --T_MAX 1 --DELTA_T 0.5 ${task}.task1.out.xml)
  check(${task}.task1.measurements.zz.plot.xml 0 0.2499999999:0.2500000001 0.2499999999:0.2500000001)
  check(${task}.task1.measurements.zz.plot.xml 1
        -0.1167611025:-0.1167611024 -0.0684605871:-0.0684605869)
  if(NOT EXISTS "${test_dir}/${task}.task1.measurements.Sq.plot.xml")
    message(FATAL_ERROR "fulldiag_evaluate wrote no plot for Sq")
  endif()
  run(convert2xml "${convert2xml}" ${task}.task1.out.xml)
  file(READ "${test_dir}/${task}.task1.out.xml" xml)
  if(NOT xml MATCHES "<VECTOR_AVERAGE name=\"zz\">")
    message(FATAL_ERROR "convert2xml wrote no zz values for ${task}")
  endif()
endforeach()
if(NOT EXISTS "${test_dir}/nots.task1.measurements.loc.plot.xml")
  message(FATAL_ERROR "fulldiag_evaluate wrote no plot for loc")
endif()
