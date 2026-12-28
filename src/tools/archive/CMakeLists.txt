# Historical archive workflows remain available independently of alps-xml.
foreach(program IN ITEMS txt2archive xml2archive)
  add_executable(${program} ${program}.C)
  target_link_libraries(${program} PRIVATE ALPS::alps)
endforeach()
set(archive_tools txt2archive xml2archive)

# Preserve the previous optional dependency; the SDK does not require SQLite.
find_package(SQLite3 QUIET)
if(SQLite3_FOUND)
  add_executable(archive archive.cpp archive_index.cpp archive_node.cpp
    archive_plot.cpp archive_sqlite.cpp archive_xml.cpp)
  target_link_libraries(archive PRIVATE ALPS::alps SQLite::SQLite3)
  list(APPEND archive_tools archive)
endif()
install(TARGETS ${archive_tools}
  RUNTIME_DEPENDENCY_SET alps_runtime
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT tools)

if(ALPS_BUILD_TESTING)
  add_executable(archive_cli tests/archive_cli.cpp)
  target_compile_definitions(archive_cli PRIVATE
    TXT2ARCHIVE_EXECUTABLE="$<TARGET_FILE:txt2archive>"
    XML2ARCHIVE_EXECUTABLE="$<TARGET_FILE:xml2archive>")
  add_dependencies(archive_cli txt2archive xml2archive)
  if(TARGET archive)
    target_compile_definitions(archive_cli PRIVATE ARCHIVE_EXECUTABLE="$<TARGET_FILE:archive>")
    target_link_libraries(archive_cli PRIVATE SQLite::SQLite3)
    add_dependencies(archive_cli archive)
  endif()
  alps_add_gtest(archive_cli COMPONENT tools LABELS cli compatibility)
endif()
