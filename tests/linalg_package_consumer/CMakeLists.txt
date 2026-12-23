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
