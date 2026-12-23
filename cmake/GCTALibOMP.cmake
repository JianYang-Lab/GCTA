# The libomp installation behind find_package(OpenMP) on macOS. Apple Clang
# needs the flags set by hand because Homebrew's libomp is keg-only: the two
# usual Homebrew prefixes are searched and GCTA_LIBOMP_ROOT names any other
# installation. cmake/GCTAPlatform.cmake, linalg/CMakeLists.txt and the
# installed gcta_linalgConfig.cmake include it, so the build, the standalone
# project and a consumer of the package find the same library. Other systems
# are left to find_package(OpenMP) itself.

include_guard()

if(APPLE)
    # Homebrew's libomp lives under the Homebrew prefix, /opt/homebrew on
    # Apple Silicon and /usr/local on Intel Macs.
    set(GCTA_LIBOMP_ROOT "" CACHE PATH
        "Prefix of the libomp installation used for OpenMP on macOS (empty: the Homebrew prefixes)")
    if(GCTA_LIBOMP_ROOT)
        set(gcta_libomp_prefixes "${GCTA_LIBOMP_ROOT}")
    else()
        set(gcta_libomp_prefixes /opt/homebrew/opt/libomp /usr/local/opt/libomp)
    endif()
    find_path(GCTA_LIBOMP_INCLUDE_DIR omp.h
        PATHS ${gcta_libomp_prefixes}
        PATH_SUFFIXES include
        NO_DEFAULT_PATH)
    find_library(GCTA_LIBOMP_LIBRARY NAMES omp
        PATHS ${gcta_libomp_prefixes}
        PATH_SUFFIXES lib
        NO_DEFAULT_PATH)
    if(NOT GCTA_LIBOMP_INCLUDE_DIR OR NOT GCTA_LIBOMP_LIBRARY)
        message(FATAL_ERROR
            "libomp was not found: install it with Homebrew (brew install libomp) "
            "or set GCTA_LIBOMP_ROOT to the prefix of another installation")
    endif()
    set(OpenMP_C_FLAGS "-Xpreprocessor -fopenmp")
    set(OpenMP_C_LIB_NAMES "omp")
    set(OpenMP_C_INCLUDE_DIR "${GCTA_LIBOMP_INCLUDE_DIR}")
    set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp")
    set(OpenMP_CXX_LIB_NAMES "omp")
    set(OpenMP_CXX_INCLUDE_DIR "${GCTA_LIBOMP_INCLUDE_DIR}")
    set(OpenMP_omp_LIBRARY "${GCTA_LIBOMP_LIBRARY}")
    unset(gcta_libomp_prefixes)
endif()
