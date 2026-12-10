# The linalg operator library is layered instead of folded into a module:
# gcta_linalg is backend independent and dispatches on ExecutionContext::backend
# between gcta_linalg_cpu (always linked, default) and gcta_linalg_cuda (real
# CUDA kernels when GCTA_ENABLE_CUDA=ON, or CudaStub.cpp which fails loudly
# with zero CUDA dependency when OFF). Eigen sees the same CPU math selection
# as every other translation unit through gcta::math_abi; OpenMP belongs only
# to the CPU backend source.

add_library(gcta_linalg STATIC
    BackendDispatch.cpp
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

# Placeholder CUDA backend target: in Step 1 both OFF and ON use the stub until
# Step 2 replaces the ON branch with real cuBLAS/CUDA kernels.
add_library(gcta_linalg_cuda STATIC
    backends/cuda/CudaStub.cpp)

foreach(linalg_target gcta_linalg gcta_linalg_cpu gcta_linalg_cuda)
    gcta_enable_project_warnings(${linalg_target})
    target_include_directories(${linalg_target} PUBLIC ${COMMON_INCLUDES})
    target_include_directories(${linalg_target} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
    target_link_libraries(${linalg_target} PUBLIC Eigen3::Eigen)
    target_link_libraries(${linalg_target} PUBLIC gcta::math_abi)
endforeach()

# BackendDispatch.cpp in gcta_linalg calls gcta_linalg::cpu::* and
# gcta_linalg::cuda::*. Placing both backend archives behind gcta_linalg keeps
# consumers linking only gcta_linalg (or keeping existing gcta_linalg_cpu
# references harmless) without symbol-order surprises.
target_link_libraries(gcta_linalg PRIVATE gcta_linalg_cpu gcta_linalg_cuda)
target_link_libraries(gcta_linalg_cpu PRIVATE OpenMP::OpenMP_CXX)
# The folded header is private to the CPU backend.
target_include_directories(gcta_linalg_cpu PRIVATE "${CMAKE_SOURCE_DIR}/src/linalg/backends/cpu")

add_library(gcta::linalg ALIAS gcta_linalg)
add_library(gcta::backend_cpu ALIAS gcta_linalg_cpu)
add_library(gcta::backend_cuda ALIAS gcta_linalg_cuda)
