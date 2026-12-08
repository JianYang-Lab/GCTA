# Platform math/backend selection: OpenMP, MKL, Eigen backend and the
# Apple/Windows flag overrides. Included from the root CMakeLists.txt before
# any target is created, in the statement order of the original file. The
# variables computed here (MKL_INCLUDE, VECLIB_INCLUDE_DIR,
# OPENBLAS_INCLUDE_DIR, ACCELERATE_LIBRARY) are read by src/linalg/
# CMakeLists.txt, cmake/GCTAModule.cmake consumers and tests/CMakeLists.txt,
# so they stay in the root scope.

if(APPLE)
    # Use manual flags for OpenMP with Apple Clang
    set(OpenMP_C_FLAGS "-Xpreprocessor -fopenmp")
    set(OpenMP_C_LIB_NAMES "omp")
    set(OpenMP_C_INCLUDE_DIR "/opt/homebrew/opt/libomp/include")
    set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp")
    set(OpenMP_CXX_LIB_NAMES "omp")
    set(OpenMP_CXX_INCLUDE_DIR "/opt/homebrew/opt/libomp/include")
    set(OpenMP_omp_LIBRARY "/opt/homebrew/opt/libomp/lib/libomp.dylib")
endif()

if(LINUX)
    if(NOT MKL_DIR)
        set(MKL_DIR "/opt/intel/mkl/lib/intel64/cmake/mkl")
    endif()
    set(MKL_INTERFACE "lp64")
    set(MKL_THREADING "gnu_thread")
    find_package(MKL REQUIRED)
endif()

if(WIN32)
    set(OpenMP_omp_LIBRARY "${LLVM_ROOT}/lib/libomp.lib")
    set(OpenMP_C_FLAGS "-fopenmp")
    set(OpenMP_C_LIB_NAMES "omp")
    set(OpenMP_CXX_FLAGS "-fopenmp")
    set(OpenMP_CXX_LIB_NAMES "omp")
    set(OpenMP_CXX_INCLUDE_DIR "${LLVM_ROOT}/lib/clang/20/include")

    if(NOT MKL_DIR)
        set(MKL_DIR "C:/Program Files (x86)/Intel/oneAPI/mkl/latest")
    endif()
    set(MKL_INTERFACE "lp64")
    find_package(MKL REQUIRED)
endif()

find_package(OpenMP REQUIRED)

if(APPLE)
    # For Eigen backend, OpenBLAS, LAPACK
    # Get macOS SDK path
    execute_process(
        COMMAND xcrun --sdk macosx --show-sdk-path
        OUTPUT_VARIABLE MACOSX_SDK_PATH
        OUTPUT_STRIP_TRAILING_WHITESPACE)
    set(VECLIB_INCLUDE_DIR "${MACOSX_SDK_PATH}/System/Library/Frameworks/Accelerate.framework/Frameworks/vecLib.framework/Headers")
    set(OPENBLAS_INCLUDE_DIR "/opt/homebrew/opt/openblas/include")

    find_library(ACCELERATE_LIBRARY Accelerate)
endif()

# The math backend ABI as one link-time seam. Every target that can
# instantiate an Eigen kernel links gcta::math_abi so the backend choice is
# consistent across the whole binary: weak template instantiations are shared
# across objects at link time, and a translation unit compiled without the
# backend can supply a different copy of an Eigen kernel and make the numerics
# depend on link order.
#
# Defining EIGEN_MKL_NO_DIRECT_CALL alongside EIGEN_USE_MKL_ALL prevents a
# subtle include-order ODR split: Eigen's MKL_support.h defines MKL_DIRECT_CALL
# before including <mkl.h>, whereas files that include numeric_backend.h first
# include <mkl.h> without MKL_DIRECT_CALL, producing two different
# PartialPivLU<MatrixXd>::compute definitions in the same binary. Keeping
# direct-call disabled matches the pinned reference binary (whose FastFAM.cpp
# included <mkl.h> before Eigen) uniformly across every TU.
add_library(gcta_math_abi INTERFACE)
add_library(gcta::math_abi ALIAS gcta_math_abi)
if(LINUX)
    target_compile_definitions(gcta_math_abi INTERFACE EIGEN_USE_MKL_ALL EIGEN_MKL_NO_DIRECT_CALL)
elseif(WIN32)
    target_compile_definitions(gcta_math_abi INTERFACE EIGEN_USE_MKL_ALL EIGEN_MKL_NO_DIRECT_CALL)
else()
    target_compile_definitions(gcta_math_abi INTERFACE EIGEN_USE_BLAS)
endif()
if(NOT APPLE)
    target_link_libraries(gcta_math_abi INTERFACE MKL::MKL)
else()
    target_link_libraries(gcta_math_abi INTERFACE ${ACCELERATE_LIBRARY})
endif()

# Applied from the root CMakeLists.txt once every project target exists;
# mirrors the original post-target Apple block statement for statement, with
# the direct Accelerate links routed through gcta::math_abi. Reads
# VECLIB_INCLUDE_DIR, OPENBLAS_INCLUDE_DIR and ACCELERATE_LIBRARY from the
# calling (root) scope, and ${targets} is passed by name like targets_includes.
function(gcta_platform_apple_post_targets targets)
    targets_includes(${targets} ${VECLIB_INCLUDE_DIR})
    targets_includes(${targets} ${OPENBLAS_INCLUDE_DIR})

    foreach(target IN LISTS ${targets})
        target_link_libraries(${target} OpenMP::OpenMP_CXX)
        target_link_libraries(${target} gcta::math_abi)
    endforeach()
endfunction()
