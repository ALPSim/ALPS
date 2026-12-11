#  Copyright Matthias Troyer 2009 - 2010.
#   Permission is hereby granted, free of charge, to any person obtaining
#   a copy of this software and associated documentation files (the “Software”),
#   to deal in the Software without restriction, including without limitation
#   the rights to use, copy, modify, merge, publish, distribute, sublicense,
#   and/or sell copies of the Software, and to permit persons to whom the
#   Software is furnished to do so, subject to the following conditions:
#
#   The above copyright notice and this permission notice shall be included
#   in all copies or substantial portions of the Software.
#
#   THE SOFTWARE IS PROVIDED “AS IS”, WITHOUT WARRANTY OF ANY KIND, EXPRESS
#   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
#   FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
#   AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
#   LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
#   FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
#   DEALINGS IN THE SOFTWARE.

add_library(fulldiag_impl STATIC factory.C)
target_link_libraries(fulldiag_impl PUBLIC ALPS::alps)

add_executable(fulldiag fulldiag.C)
add_executable(fulldiag_evaluate fulldiag_evaluate.C)
target_link_libraries(fulldiag PRIVATE fulldiag_impl)
target_link_libraries(fulldiag_evaluate PRIVATE fulldiag_impl)

if(ALPS_BUILD_TESTING)
  add_test(NAME fulldiag_evaluate_help COMMAND fulldiag_evaluate --help)
  set_tests_properties(fulldiag_evaluate_help PROPERTIES PASS_REGULAR_EXPRESSION "Usage:.*\\.out\\.xml")
  add_test(NAME fulldiag_evaluate_license COMMAND fulldiag_evaluate --license)
  set_tests_properties(fulldiag_evaluate_license PROPERTIES PASS_REGULAR_EXPRESSION
                                                            "Licensed under the MIT License")
  add_test(NAME fulldiag_evaluate_no_arguments COMMAND fulldiag_evaluate)
  set_tests_properties(fulldiag_evaluate_no_arguments PROPERTIES WILL_FAIL TRUE)
  add_test(NAME fulldiag_evaluate_refuses_out_h5 COMMAND fulldiag_evaluate x.task1.out.h5)
  set_tests_properties(fulldiag_evaluate_refuses_out_h5 PROPERTIES PASS_REGULAR_EXPRESSION
    "Expected the \\.out\\.xml file of a task, got: x\\.task1\\.out\\.h5")
  set_tests_properties(fulldiag_evaluate_help fulldiag_evaluate_license
    fulldiag_evaluate_no_arguments fulldiag_evaluate_refuses_out_h5 PROPERTIES LABELS "fulldiag;cli" TIMEOUT 60
    ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  if(TARGET parameter2xml AND TARGET convert2xml)
    foreach(test evaluate_measurements evaluate_field)
      add_test(NAME fulldiag_${test}
        COMMAND ${CMAKE_COMMAND}
          "-Dfulldiag=$<TARGET_FILE:fulldiag>"
          "-Dfulldiag_evaluate=$<TARGET_FILE:fulldiag_evaluate>"
          "-Dparameter2xml=$<TARGET_FILE:parameter2xml>"
          "-Dconvert2xml=$<TARGET_FILE:convert2xml>"
          "-Dxml_dir=${PROJECT_SOURCE_DIR}/src/alps/resources"
          "-Dtest_dir=${CMAKE_CURRENT_BINARY_DIR}/${test}"
          -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/${test}.cmake")
      set_tests_properties(fulldiag_${test} PROPERTIES LABELS "fulldiag" TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
    endforeach()
  endif()
  if(TARGET parameter2xml)
    add_test(NAME fulldiag_fcidump_tasks
      COMMAND ${CMAKE_COMMAND}
        "-Dfulldiag=$<TARGET_FILE:fulldiag>"
        "-Dparameter2xml=$<TARGET_FILE:parameter2xml>"
        "-Dxml_dir=${PROJECT_SOURCE_DIR}/src/alps/resources"
        "-Dtest_dir=${CMAKE_CURRENT_BINARY_DIR}/fcidump-tasks"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/fcidump_tasks.cmake")
    set_tests_properties(fulldiag_fcidump_tasks PROPERTIES LABELS "fulldiag" TIMEOUT 120
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  endif()
  if(TARGET parameter2xml AND TARGET convert2xml)
    add_test(NAME fulldiag_measure_energy_false
      COMMAND ${CMAKE_COMMAND}
        "-Dfulldiag=$<TARGET_FILE:fulldiag>"
        "-Dfulldiag_evaluate=$<TARGET_FILE:fulldiag_evaluate>"
        "-Dparameter2xml=$<TARGET_FILE:parameter2xml>"
        "-Dconvert2xml=$<TARGET_FILE:convert2xml>"
        "-Dxml_dir=${PROJECT_SOURCE_DIR}/src/alps/resources"
        "-Dtest_dir=${CMAKE_CURRENT_BINARY_DIR}/measure-energy-false"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/measure_energy_false.cmake")
    set_tests_properties(fulldiag_measure_energy_false PROPERTIES LABELS "fulldiag" TIMEOUT 120
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  endif()
endif()

alps_install_applications(fulldiag fulldiag_evaluate)
