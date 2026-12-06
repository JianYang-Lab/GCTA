# Platform math/backend selection: OpenMP, MKL, Eigen backend and the
# Apple/Windows flag overrides. Included from the root CMakeLists.txt before
# any target is created, in the statement order of the original file. The
# variables computed here (MKL_INCLUDE, VECLIB_INCLUDE_DIR,
# OPENBLAS_INCLUDE_DIR, ACCELERATE_LIBRARY) are read by GCTATargets.cmake,
# GCTALinalg.cmake and tests/CMakeLists.txt, so they stay in the root scope.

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

if(LINUX)
    # Select the MKL backend for Eigen in every translation unit. Weak template
    # instantiations are shared across objects at link time, so a translation
    # unit compiled without the backend can supply a non-MKL copy of an Eigen
    # kernel to the whole binary and make the numerics depend on link order.
    add_compile_definitions(EIGEN_USE_MKL_ALL)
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

# Applied from GCTATargets.cmake once every project target exists; mirrors the
# original post-target Apple block statement for statement. Reads
# VECLIB_INCLUDE_DIR, OPENBLAS_INCLUDE_DIR and ACCELERATE_LIBRARY from the
# calling (root) scope, and ${targets} is passed by name like targets_includes.
function(gcta_platform_apple_post_targets targets)
    targets_includes(${targets} ${VECLIB_INCLUDE_DIR})
    targets_includes(${targets} ${OPENBLAS_INCLUDE_DIR})

    target_link_libraries(gcta64 OpenMP::OpenMP_CXX)
    foreach(gcta_lib ${GCTA_LIBS})
        target_link_libraries(${gcta_lib} OpenMP::OpenMP_CXX)
    endforeach()

    target_link_libraries(gcta64 ${ACCELERATE_LIBRARY})
    foreach(gcta_lib ${GCTA_LIBS})
        target_link_libraries(${gcta_lib} ${ACCELERATE_LIBRARY})
    endforeach()
endfunction()
