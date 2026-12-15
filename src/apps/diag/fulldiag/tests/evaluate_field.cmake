# fulldiag_evaluate --H (or --h) evaluates a versus-T run at another field by
# shifting each level by -m (h - h_run) (#305). A run at h=0.3 evaluated at
# 0.8 must give the energy (also the Energy measurement) and magnetization at
# h=0.8, here from a dense diagonalization. Without Sz labelling the sectors,
# the shift is impossible and must be refused, while evaluating at the run's
# own field still works.
file(REMOVE_RECURSE "${test_dir}")
file(MAKE_DIRECTORY "${test_dir}")
set(ENV{ALPS_XML_PATH} "${xml_dir}")
set(model [=[
LATTICE="open chain lattice"
MODEL="spin"
local_S=1/2
L=6
Jz=0.7
Jxy=1
h=0.3
]=])
file(WRITE "${test_dir}/run" "${model}CONSERVED_QUANTUMNUMBERS=\"Sz\"\n")
file(WRITE "${test_dir}/noqn" "${model}")

function(run name)
  execute_process(COMMAND ${ARGN}
    WORKING_DIRECTORY "${test_dir}" OUTPUT_VARIABLE out ERROR_VARIABLE err
    RESULT_VARIABLE status)
  if(NOT status EQUAL 0)
    message(FATAL_ERROR "${name} failed (${status}):\n${out}${err}")
  endif()
endfunction()

# the y values of a plot, T = 0.5, 1, 1.5, must lie in the given ranges
# (the expected values to 6 digits, +- 1e-6)
function(check file)
  file(READ "${test_dir}/${file}" plot)
  string(REGEX MATCHALL "<y>[^<]*</y>" ys "${plot}")
  list(LENGTH ys n)
  list(LENGTH ARGN m)
  if(NOT n EQUAL m)
    message(FATAL_ERROR "${file}: expected ${m} values:\n${plot}")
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
      message(FATAL_ERROR "${file}: value ${i} is ${y}, expected ${low} to ${high}:\n${plot}")
    endif()
  endforeach()
endfunction()

foreach(task run noqn)
  run(parameter2xml "${parameter2xml}" ${task})
  run(fulldiag "${fulldiag}" ${task}.in.xml)
endforeach()

set(range --T_MIN 0.5 --T_MAX 1.5 --DELTA_T 0.5)
foreach(option --H --h)
  file(REMOVE "${test_dir}/run.task1.plot.energy.xml" "${test_dir}/run.task1.plot.magnetization.xml"
    "${test_dir}/run.task1.measurements.Energy.plot.xml")
  run(evaluate "${fulldiag_evaluate}" ${range} ${option} 0.8 run.task1.out.xml)
  check(run.task1.plot.energy.xml
        -0.332714:-0.332712 -0.226330:-0.226328 -0.166432:-0.166430)
  check(run.task1.plot.magnetization.xml
        0.172182:0.172184 0.134226:0.134228 0.103863:0.103865)
  # the total energy from the stored levels, shifted to h=0.8 like the others
  check(run.task1.measurements.Energy.plot.xml
        -1.996277:-1.996275 -1.357977:-1.357975 -0.998589:-0.998587)
endforeach()

run(evaluate "${fulldiag_evaluate}" ${range} noqn.task1.out.xml)
execute_process(COMMAND "${fulldiag_evaluate}" ${range} --H 0.8 noqn.task1.out.xml
  WORKING_DIRECTORY "${test_dir}" OUTPUT_VARIABLE out ERROR_VARIABLE err
  RESULT_VARIABLE status)
if(status EQUAL 0 OR NOT "${out}${err}" MATCHES "Add Sz to CONSERVED_QUANTUMNUMBERS")
  message(FATAL_ERROR "--H on a run without Sz sectors was not refused (${status}):\n${out}${err}")
endif()
