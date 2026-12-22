add_executable(ietl_solvers ietl_solvers.cpp)
target_link_libraries(ietl_solvers PRIVATE ALPS::headers ALPS::numerics)
alps_add_gtest(ietl_solvers COMPONENT ietl)
