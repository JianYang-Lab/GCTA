# The linalg operator library is layered instead of folded into a module:
# gcta_linalg is backend independent, and gcta_linalg_cpu adds the CPU
# kernels (folded product, GEMM, SYRK) and their factories. Eigen sees the
# same backend selection as every other translation unit through
# gcta::math_abi, so the weakly linked Eigen kernels stay consistent; OpenMP
# belongs only to the CPU backend source.

add_library(gcta_linalg STATIC
    BatchCG.cpp
    CovariateProjector.cpp)
# The folded operator has one implementation per platform combination: the
# combination table names the variant after what provides its panel products,
# the BLAS (HostFoldedBlas.cpp) or Eigen (HostFoldedEigen.cpp), and CMake
# compiles only that file, so neither needs a platform preprocessor branch.
gcta_axis_sources(gcta_host_folded_sources "${CMAKE_CURRENT_SOURCE_DIR}" ${GCTA_FOLDED_SOURCE})
add_library(gcta_linalg_cpu STATIC
    backends/cpu/BackendCpu.cpp
    backends/cpu/GemmCpu.cpp
    ${gcta_host_folded_sources}
    backends/cpu/SyrkCpu.cpp)
foreach(linalg_target gcta_linalg gcta_linalg_cpu)
    gcta_enable_project_warnings(${linalg_target})
    target_include_directories(${linalg_target} PUBLIC ${COMMON_INCLUDES} ${GCTA_MATH_INCLUDE_DIRS})
    target_link_libraries(${linalg_target} PUBLIC Eigen3::Eigen)
    target_link_libraries(${linalg_target} PUBLIC gcta::math_abi)
endforeach()
# gcta_linalg stays PUBLIC so consumers inherit the operator layer. OpenMP
# links PRIVATE: HostFolded's translation unit compiles with -fopenmp, while
# consumers inherit only the link runtime through CMake's LINK_ONLY interface,
# never the -fopenmp compile options.
target_link_libraries(gcta_linalg_cpu PUBLIC gcta_linalg)
target_link_libraries(gcta_linalg_cpu PRIVATE OpenMP::OpenMP_CXX)
# The folded header is private to the CPU backend.
target_include_directories(gcta_linalg_cpu PRIVATE "${CMAKE_SOURCE_DIR}/src/linalg/backends/cpu")

add_library(gcta::linalg ALIAS gcta_linalg)
add_library(gcta::backend_cpu ALIAS gcta_linalg_cpu)
