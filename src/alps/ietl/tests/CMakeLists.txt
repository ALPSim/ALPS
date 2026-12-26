# SPDX-License-Identifier: MIT

add_executable(ietl_solvers ietl_solvers.cpp)
target_link_libraries(ietl_solvers PRIVATE ALPS::headers ALPS::numerics)
alps_add_gtest(ietl_solvers COMPONENT ietl)

foreach(name lanczos)
  add_executable(ietl_${name} ${name}.cpp)
  target_link_libraries(ietl_${name} PRIVATE ALPS::headers ALPS::numerics)
  alps_add_gtest(ietl_${name} COMPONENT ietl LABELS scientific)
endforeach()
