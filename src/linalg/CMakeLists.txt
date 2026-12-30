# The linalg operator library is layered instead of folded into a module:
# gcta_linalg is backend independent and dispatches on ExecutionContext::backend
# between gcta_linalg_cpu (always linked, default), gcta_linalg_cuda (real
# CUDA kernels when GCTA_ENABLE_CUDA=ON, or CudaStub.cpp which fails loudly
# with zero CUDA dependency when OFF) and gcta_linalg_metal on macOS. Eigen sees the same CPU math selection
# as every other translation unit through gcta::math_abi; OpenMP is linked by
# the CPU backend and by the real CUDA and Metal backends' host translation
# units.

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
    backends/cpu/DenseSolversCpu.cpp
    backends/cpu/GemmCpu.cpp
    ${gcta_host_folded_sources}
    backends/cpu/LdWindowCpu.cpp
    backends/cpu/PartitionedGrmCpu.cpp
    backends/cpu/SyrkCpu.cpp)

# CUDA backend target: real cuBLAS/CUDA kernels when GCTA_ENABLE_CUDA=ON,
# or the zero-dependency loud-failure stub when OFF. LdWindowCuda.cpp keeps its
# host-side window loop under #pragma omp, so the real target links OpenMP for
# its host translation units.
if(GCTA_ENABLE_CUDA)
    add_library(gcta_linalg_cuda STATIC
        backends/cuda/CudaRuntime.cpp
        backends/cuda/DenseSolversCuda.cpp
        backends/cuda/DeviceFolded.cpp
        backends/cuda/DeviceKernels.cu
        backends/cuda/GemmCuda.cpp
        backends/cuda/LdWindowCuda.cpp
        backends/cuda/PartitionedGrmCuda.cpp
        backends/cuda/SyrkCuda.cpp)
    target_include_directories(gcta_linalg_cuda PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/backends/cuda")
    target_link_libraries(gcta_linalg_cuda PRIVATE
        CUDA::cudart CUDA::cublas CUDA::cusolver
        OpenMP::OpenMP_CXX)
else()
    add_library(gcta_linalg_cuda STATIC
        backends/cuda/CudaStub.cpp)
endif()

# Metal backend target: Apple Metal/MPS FP32 kernels when GCTA_ENABLE_METAL=ON,
# or the zero-dependency loud-failure stub when OFF.
if(GCTA_ENABLE_METAL)
    add_library(gcta_linalg_metal STATIC
        backends/metal/MetalBackend.mm)
    # The host-side cast, pack and strip loops are OpenMP parallel; Apple Clang
    # needs both the preprocessor flag and libomp's headers.
    target_compile_options(gcta_linalg_metal PRIVATE -fobjc-arc -Xpreprocessor -fopenmp)
    target_include_directories(gcta_linalg_metal PRIVATE ${GCTA_LIBOMP_INCLUDE_DIR})
    target_link_libraries(gcta_linalg_metal PRIVATE
        ${GCTA_METAL_FRAMEWORK} ${GCTA_MPS_FRAMEWORK} ${GCTA_FOUNDATION_FRAMEWORK}
        OpenMP::OpenMP_CXX)
else()
    add_library(gcta_linalg_metal STATIC
        backends/metal/MetalStub.cpp)
endif()

foreach(linalg_target gcta_linalg gcta_linalg_cpu gcta_linalg_cuda gcta_linalg_metal)
    if(NOT (GCTA_ENABLE_CUDA AND linalg_target STREQUAL "gcta_linalg_cuda"))
        gcta_enable_project_warnings(${linalg_target})
    endif()
    target_include_directories(${linalg_target} PUBLIC ${COMMON_INCLUDES})
    target_include_directories(${linalg_target} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
    target_link_libraries(${linalg_target} PUBLIC Eigen3::Eigen)
    target_link_libraries(${linalg_target} PUBLIC gcta::math_abi)
endforeach()
if(GCTA_ENABLE_CUDA)
    # Apply C++ warning flags only to C++ translation units of gcta_linalg_cuda
    # (nvcc rejects raw -Wshadow/-Wsign-compare without -Xcompiler).
    target_compile_options(gcta_linalg_cuda PRIVATE
        $<$<COMPILE_LANGUAGE:CXX>:-Wshadow -Wsign-compare>)
endif()

# BackendDispatch.cpp in gcta_linalg calls gcta_linalg::cpu::*, cuda::* and
# metal::*. Placing all backend archives behind gcta_linalg keeps consumers
# linking only gcta_linalg (or keeping existing gcta_linalg_cpu references
# harmless) without symbol-order surprises.
target_link_libraries(gcta_linalg PRIVATE gcta_linalg_cpu gcta_linalg_cuda gcta_linalg_metal)
target_link_libraries(gcta_linalg_cpu PRIVATE gcta_infra OpenMP::OpenMP_CXX)
# The folded header is private to the CPU backend.
target_include_directories(gcta_linalg_cpu PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/backends/cpu")

add_library(gcta::linalg ALIAS gcta_linalg)
add_library(gcta::backend_cpu ALIAS gcta_linalg_cpu)
add_library(gcta::backend_cuda ALIAS gcta_linalg_cuda)
add_library(gcta::backend_metal ALIAS gcta_linalg_metal)
