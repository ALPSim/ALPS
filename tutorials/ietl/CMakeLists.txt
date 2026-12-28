cmake_minimum_required(VERSION 3.27...4.3)
project(ietl_tutorials LANGUAGES C CXX)

find_package(ALPS CONFIG REQUIRED)
enable_testing()

foreach(name ising_strip heisenberg_levels ghosts correlations fock_darwin anderson
        bose_hubbard tasep)
  add_executable(${name} ${name}.cpp)
  target_link_libraries(${name} PRIVATE ALPS::alps)
  # each program stops with an error if a solver does not converge or, where an
  # exact result is known, if it is not reproduced
  add_test(NAME ${name} COMMAND ${name})
endforeach()
