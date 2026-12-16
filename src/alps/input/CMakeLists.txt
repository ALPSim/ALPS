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
  spinmc_fit.cpp)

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
        include/alps/input/spinmc_fit.hpp)

if(ALPS_BUILD_TESTING)
  add_subdirectory(tests)
endif()
