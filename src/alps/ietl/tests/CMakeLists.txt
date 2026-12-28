# SPDX-License-Identifier: MIT

add_executable(ietl_solvers ietl_solvers.cpp)
target_link_libraries(ietl_solvers PRIVATE ALPS::headers ALPS::numerics)
alps_add_gtest(ietl_solvers COMPONENT ietl)

foreach(name lanczos band_lanczos linear_solvers eigensolvers jacobi_davidson arnoldi)
  add_executable(ietl_${name} ${name}.cpp)
  target_link_libraries(ietl_${name} PRIVATE ALPS::headers ALPS::numerics)
  alps_add_gtest(ietl_${name} COMPONENT ietl LABELS scientific)
endforeach()

# Every header must compile on its own, and in more than one source file of a
# program. interface/blitz.h needs Blitz++, which ALPS does not use.
get_target_property(headers alps_headers HEADER_SET_ietl_headers)
set(sources "")
foreach(header IN LISTS headers)
  string(REGEX REPLACE ".*/include/(ietl/.*)" "\\1" header "${header}")
  if(header STREQUAL "ietl/interface/blitz.h")
    continue()
  endif()
  string(MAKE_C_IDENTIFIER "${header}" name)
  set(source "${CMAKE_CURRENT_BINARY_DIR}/include_${name}.cpp")
  file(CONFIGURE OUTPUT "${source}" CONTENT "#include <${header}>\n")
  list(APPEND sources "${source}")
endforeach()
target_sources(ietl_band_lanczos PRIVATE ${sources})
