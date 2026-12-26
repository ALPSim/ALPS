#  Copyright Matthias Troyer and Synge Todo 2009 - 2010.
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

foreach(
  name
  eigen_hdf5
  accumulate_if
  vector_functions
  vector_valarray_conversion
  real_tests
  lapack)
  add_executable(${name} ${name}.C)

  target_link_libraries(${name} PRIVATE ALPS::numerics)
  if(name STREQUAL "eigen_hdf5")
    alps_add_gtest(${name} COMPONENT numeric LABELS compatibility hdf5)
  else()
    alps_add_gtest(${name} COMPONENT numeric)
  endif()
endforeach()

# This test reads a reference .h5 file from the source tree. That path is a
# property of this build, not of the installed library, so it is a private
# definition on the one target that needs it rather than a macro in the
# installed alps/version.h.
target_compile_definitions(eigen_hdf5
                           PRIVATE ALPS_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

foreach(target IN ITEMS eigen_hdf5)
  target_link_libraries(${target} PRIVATE ALPS::numeric_io)
endforeach()
