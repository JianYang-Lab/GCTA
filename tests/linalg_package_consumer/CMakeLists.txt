# A consumer of an installed gcta_linalg package, configured and built by
# tests/linalg_package_smoke.cmake.
cmake_minimum_required(VERSION 3.18)

project(gcta_linalg_consumer LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# gcta::math_abi of the package supplies the Eigen definitions, the target
# architecture flag and the math library; the consumer adds none of them.
find_package(gcta_linalg REQUIRED)
message(STATUS
    "gcta_linalg ${gcta_linalg_VERSION}: math backend ${gcta_linalg_MATH_BACKEND}, arch '${gcta_linalg_ARCH}'")

add_executable(linalg_package_consumer_test ../linalg_package_consumer_test.cpp)
target_link_libraries(linalg_package_consumer_test PRIVATE gcta::linalg)

find_package(OpenMP REQUIRED)

add_executable(linalg_folded_threads_test ../linalg_folded_threads_test.cpp)
target_link_libraries(linalg_folded_threads_test PRIVATE gcta::linalg OpenMP::OpenMP_CXX)

# The guard contract of the Eigen fallback is specific to that backend; on the
# Linux MKL variant ScopedSingleThreadBlas pins MKL rather than omp_get_max_threads().
if(gcta_linalg_MATH_BACKEND STREQUAL "eigen")
    add_executable(numeric_backend_eigen_test ../backend/eigen/numeric_backend_eigen_test.cpp)
    target_link_libraries(numeric_backend_eigen_test PRIVATE gcta::linalg OpenMP::OpenMP_CXX)

    # These two TUs include <omp.h> before or after infra/numeric_backend.h
    # without OpenMP compile options (_OPENMP stays undefined): they take only
    # OpenMP's header directory and get libomp/libgomp on the link line through
    # gcta::linalg's link-only dependencies. The tests assert _OPENMP is unset.
    foreach(omp_header_test omp_header_after_backend_test omp_header_before_backend_test)
        add_executable(${omp_header_test} ../backend/eigen/${omp_header_test}.cpp)
        target_link_libraries(${omp_header_test} PRIVATE gcta::linalg)
        target_include_directories(${omp_header_test} SYSTEM PRIVATE ${OpenMP_CXX_INCLUDE_DIRS})
    endforeach()
    unset(omp_header_test)
endif()
