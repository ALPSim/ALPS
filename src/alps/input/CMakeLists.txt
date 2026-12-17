# Application parameter parsers. Applications read their own parameters
# through these functions instead of from their task's Parameters directly.
target_sources(alps PRIVATE
  ct_hyb_segment.cpp
  ctaux.cpp
  ctint.cpp
  dca.cpp
  dmft.cpp
  dmft_ctint.cpp
  hirschfye.cpp
  hybridization.cpp
  impurity.cpp
  looper.cpp
  parapack.cpp
  qwl.cpp
  simplemc.cpp
  spinmc.cpp
  toml.cpp)

target_sources(alps_headers INTERFACE
  FILE_SET input_headers TYPE HEADERS
  BASE_DIRS "${CMAKE_CURRENT_SOURCE_DIR}/include"
  FILES include/alps/input/ct_hyb_segment.hpp
        include/alps/input/ctaux.hpp
        include/alps/input/ctint.hpp
        include/alps/input/dca.hpp
        include/alps/input/dmft.hpp
        include/alps/input/dmft_ctint.hpp
        include/alps/input/hirschfye.hpp
        include/alps/input/hybridization.hpp
        include/alps/input/impurity.hpp
        include/alps/input/looper.hpp
        include/alps/input/parapack.hpp
        include/alps/input/qwl.hpp
        include/alps/input/simplemc.hpp
        include/alps/input/spinmc.hpp
        include/alps/input/toml.hpp)

# TOML input (toml.cpp) is read with toml++, a header-only library used only
# inside libalps. An installed copy is used if found; otherwise the pinned
# release is downloaded. FETCHCONTENT_SOURCE_DIR_TOMLPLUSPLUS points to a local
# copy instead, for builds without network access.
find_package(tomlplusplus 3.4 CONFIG QUIET GLOBAL)
if(NOT TARGET tomlplusplus::tomlplusplus)
  include(FetchContent)
  FetchContent_Declare(tomlplusplus
    URL https://codeload.github.com/marzer/tomlplusplus/tar.gz/refs/tags/v3.4.0
    URL_HASH SHA256=8517f65938a4faae9ccf8ebb36631a38c1cadfb5efa85d9a72e15b9e97d25155
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
  FetchContent_MakeAvailable(tomlplusplus)
endif()
target_link_libraries(alps PRIVATE $<BUILD_INTERFACE:tomlplusplus::tomlplusplus>)

if(ALPS_BUILD_TESTING)
  add_subdirectory(tests)
endif()
