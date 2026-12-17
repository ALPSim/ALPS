add_executable(application_input application_input.cpp)
target_link_libraries(application_input PRIVATE ALPS::alps)
alps_add_gtest(application_input COMPONENT params)

add_executable(mc_input mc_input.cpp)
target_link_libraries(mc_input PRIVATE ALPS::alps)
alps_add_gtest(mc_input COMPONENT params)

add_executable(toml_input toml_input.cpp)
target_link_libraries(toml_input PRIVATE ALPS::alps)
alps_add_gtest(toml_input COMPONENT params)
