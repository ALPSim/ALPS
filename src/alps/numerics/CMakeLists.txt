add_library(alps_numerics INTERFACE)
add_library(ALPS::numerics ALIAS alps_numerics)
set_target_properties(alps_numerics PROPERTIES EXPORT_NAME numerics)
target_link_libraries(alps_numerics INTERFACE ALPS::configuration ALPS::containers ALPS::utilities
  Eigen3::Eigen ${ALPS_BLAS_TARGET} ${ALPS_LAPACK_TARGET})
# Numerics source ownership.
target_sources(alps_numerics INTERFACE
  FILE_SET numerics_headers TYPE HEADERS
  BASE_DIRS "${CMAKE_CURRENT_SOURCE_DIR}/include"
  FILES
    include/alps/multi_array.hpp
    include/alps/multi_array/functions.hpp
    include/alps/multi_array/operators.hpp
    include/alps/functional.h
    include/alps/ngs/numeric.hpp
    include/alps/ngs/numeric/array.hpp
    include/alps/ngs/numeric/detail.hpp
    include/alps/ngs/numeric/inf.hpp
    include/alps/ngs/numeric/multi_array.hpp
    include/alps/ngs/numeric/vector.hpp
    include/alps/numeric/abs2.hpp
    include/alps/numeric/accumulate_if.hpp
    include/alps/numeric/binomial.hpp
    include/alps/numeric/boost_array_functions.hpp
    include/alps/numeric/check_size.hpp
    include/alps/numeric/checked_divide.hpp
    include/alps/numeric/conj.hpp
    include/alps/numeric/double2int.hpp
    include/alps/numeric/fourier.hpp
    include/alps/numeric/functional.hpp
    include/alps/numeric/imag.hpp
    include/alps/numeric/inf.hpp
    include/alps/numeric/is_equal.hpp
    include/alps/numeric/is_negative.hpp
    include/alps/numeric/is_nonzero.hpp
    include/alps/numeric/is_positive.hpp
    include/alps/numeric/is_zero.hpp
    include/alps/numeric/isinf.hpp
    include/alps/numeric/isnan.hpp
    include/alps/numeric/lapack.hpp
    include/alps/numeric/lapack_declarations.hpp
    include/alps/numeric/matrix_as_vector.hpp
    include/alps/numeric/numeric_cast.hpp
    include/alps/numeric/outer_product.hpp
    include/alps/numeric/polynomial.hpp
    include/alps/numeric/real.hpp
    include/alps/numeric/rectangularize.hpp
    include/alps/numeric/regression.hpp
    include/alps/numeric/round.hpp
    include/alps/numeric/scalar.hpp
    include/alps/numeric/scalar_product.hpp
    include/alps/numeric/sequence_comparisons.hpp
    include/alps/numeric/set_negative_0.hpp
    include/alps/numeric/special_functions.hpp
    include/alps/numeric/update_minmax.hpp
    include/alps/numeric/valarray_functions.hpp
    include/alps/numeric/vector_functions.hpp
    include/alps/numeric/vector_valarray_conversion.hpp
    include/alps/type_traits/covariance_type.hpp)

if(ALPS_BUILD_TESTING)
  add_subdirectory(tests)
endif()
