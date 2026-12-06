# The linalg micro-benchmark runs only through tests/benchmark/linalg_micro.py;
# EXCLUDE_FROM_ALL keeps the timing-sensitive binary out of the default build
# and out of CTest.
add_executable(linalg_benchmark EXCLUDE_FROM_ALL linalg_benchmark.cpp)
gcta_enable_project_warnings(linalg_benchmark)
target_include_directories(linalg_benchmark PRIVATE "${CMAKE_SOURCE_DIR}/include")
target_link_libraries(linalg_benchmark gcta_linalg gcta_linalg_cpu)
gcta_link_math(linalg_benchmark)
