# The linalg operator library is layered instead of one library per source:
# gcta_linalg is backend independent, and gcta_linalg_cpu adds the CPU kernels
# (folded product, GEMM, SYRK) and their factories. Eigen sees the same backend
# selection as every other translation unit through the global definitions, so
# the weakly linked Eigen kernels stay consistent; OpenMP belongs only to the
# CPU backend source.
add_library(gcta_linalg STATIC
    src/linalg/BatchCG.cpp
    src/linalg/CovariateProjector.cpp)
add_library(gcta_linalg_cpu STATIC
    src/linalg/backends/cpu/BackendCpu.cpp
    src/linalg/backends/cpu/GemmCpu.cpp
    src/linalg/backends/cpu/HostFolded.cpp
    src/linalg/backends/cpu/SyrkCpu.cpp)
foreach(linalg_target gcta_linalg gcta_linalg_cpu)
    gcta_enable_project_warnings(${linalg_target})
    target_include_directories(${linalg_target} PUBLIC ${COMMON_INCLUDES} ${MKL_INCLUDE})
    target_link_libraries(${linalg_target} PUBLIC Eigen3::Eigen)
    if(NOT APPLE)
        target_link_libraries(${linalg_target} PUBLIC MKL::MKL)
    else()
        target_link_libraries(${linalg_target} PUBLIC ${ACCELERATE_LIBRARY})
        # GemmCpu reads the platform cblas declarations through the same
        # Accelerate/OpenBLAS headers the math-linked tests use.
        if(linalg_target STREQUAL gcta_linalg_cpu)
            target_include_directories(gcta_linalg_cpu PRIVATE ${VECLIB_INCLUDE_DIR} ${OPENBLAS_INCLUDE_DIR})
        endif()
    endif()
endforeach()
# gcta_linalg stays PUBLIC so consumers inherit the operator layer. OpenMP
# links PRIVATE: HostFolded's translation unit compiles with -fopenmp, while
# consumers inherit only the link runtime through CMake's LINK_ONLY interface,
# never the -fopenmp compile options.
target_link_libraries(gcta_linalg_cpu PUBLIC gcta_linalg)
target_link_libraries(gcta_linalg_cpu PRIVATE OpenMP::OpenMP_CXX)
# The folded header is private to the CPU backend.
target_include_directories(gcta_linalg_cpu PRIVATE "${CMAKE_SOURCE_DIR}/src/linalg/backends/cpu")
