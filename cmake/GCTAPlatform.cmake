# Platform selection, included from the root CMakeLists.txt before any target
# is created. Two independent axes are resolved here and read everywhere else
# through the variables they set (normal variables in the root scope, so every
# subdirectory sees them):
#
#   GCTA_OS             linux | windows | macos, from CMake's own variables
#   GCTA_BLAS_BACKEND   the cache entry: mkl | accelerate, or empty for the
#                       platform default (mkl on Linux and Windows,
#                       accelerate on macOS)
#   GCTA_MATH_BACKEND   the resolved backend, never empty
#
# OpenBLAS is not a backend of this table: it is the run-time override that
# GCTA_NUMERIC_BACKEND=openblas selects, and the linux+mkl row decides
# whether the build carries it.
#
# The combination table in this file is the single place that knows
# which OS x backend pairs are valid and what each one compiles, links and
# includes: the Eigen definitions, link libraries and include directories
# carried by gcta::math_abi to every target that links it, and the
# implementation files of the pieces that need both axes (the numeric-backend
# binding, the symmetric eigendecomposition, the folded-operator variant and
# the OpenBLAS runtime override).
# Shared headers reach the selected backend's private header through the
# generated infra/backend_selection.h under GCTA_GENERATED_INCLUDE_DIR.
#
# OpenMP discovery (flags, includes and runtime), zlib, GSL and the install
# rules depend on the operating system alone and stay keyed on
# APPLE/WIN32/LINUX where they live; the module helper and the linalg backend
# targets attach OpenMP::OpenMP_CXX. Nothing outside the table may derive a
# math-library decision from an OS test.

# The root of the GCTA source tree. The root project leaves it at
# PROJECT_SOURCE_DIR; linalg/CMakeLists.txt is its own project rooted one
# directory lower and sets it before including this file.
if(NOT DEFINED GCTA_SOURCE_DIR)
    set(GCTA_SOURCE_DIR "${PROJECT_SOURCE_DIR}")
endif()

if(APPLE)
    set(GCTA_OS "macos")
elseif(WIN32)
    set(GCTA_OS "windows")
elseif(LINUX)
    set(GCTA_OS "linux")
else()
    message(FATAL_ERROR "GCTA supports Linux, Windows and macOS; CMAKE_SYSTEM_NAME is '${CMAKE_SYSTEM_NAME}'")
endif()

if(APPLE)
    # Apple Clang needs manual flags for OpenMP. Homebrew's libomp is keg-only
    # and lives under the Homebrew prefix, /opt/homebrew on Apple Silicon and
    # /usr/local on Intel Macs: the two usual prefixes are searched, and
    # GCTA_LIBOMP_ROOT names any other installation.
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
endif()

if(WIN32)
    set(OpenMP_omp_LIBRARY "${LLVM_ROOT}/lib/libomp.lib")
    set(OpenMP_C_FLAGS "-fopenmp")
    set(OpenMP_C_LIB_NAMES "omp")
    set(OpenMP_CXX_FLAGS "-fopenmp")
    set(OpenMP_CXX_LIB_NAMES "omp")
    set(OpenMP_CXX_INCLUDE_DIR "${LLVM_ROOT}/lib/clang/20/include")
endif()

# The math-library backend. An empty GCTA_BLAS_BACKEND selects the platform
# default; any other value must name a known backend and pair with the OS
# through a row of the combination table below, so an unsupported pair fails
# here instead of falling back to another backend silently.
set(GCTA_BLAS_BACKEND "" CACHE STRING "Math library backend: mkl or accelerate; empty selects the platform default")
set_property(CACHE GCTA_BLAS_BACKEND PROPERTY STRINGS mkl accelerate)
if(GCTA_OS STREQUAL "macos")
    set(GCTA_DEFAULT_BACKEND "accelerate")
else()
    set(GCTA_DEFAULT_BACKEND "mkl")
endif()
if(NOT GCTA_BLAS_BACKEND)
    set(GCTA_MATH_BACKEND "${GCTA_DEFAULT_BACKEND}")
elseif(GCTA_BLAS_BACKEND MATCHES "^(mkl|accelerate)$")
    set(GCTA_MATH_BACKEND "${GCTA_BLAS_BACKEND}")
elseif(GCTA_BLAS_BACKEND STREQUAL "openblas")
    # The run-time override carries this name, so it is not read as a typo.
    message(FATAL_ERROR
        "GCTA_BLAS_BACKEND=openblas names no build-time backend: OpenBLAS is the run-time override "
        "GCTA_NUMERIC_BACKEND=openblas of the linux+mkl x86 build. "
        "Leave GCTA_BLAS_BACKEND empty for the platform default, or set it to mkl or accelerate.")
else()
    message(FATAL_ERROR "unknown GCTA_BLAS_BACKEND '${GCTA_BLAS_BACKEND}'; expected mkl or accelerate, or empty for the platform default")
endif()

set(GCTA_COMBINATIONS linux+mkl windows+mkl macos+accelerate)
set(GCTA_COMBINATION "${GCTA_OS}+${GCTA_MATH_BACKEND}")
if(NOT GCTA_COMBINATION IN_LIST GCTA_COMBINATIONS)
    string(REPLACE ";" ", " GCTA_SUPPORTED_COMBINATIONS "${GCTA_COMBINATIONS}")
    message(FATAL_ERROR
        "unsupported platform combination ${GCTA_COMBINATION}: GCTA_BLAS_BACKEND='${GCTA_BLAS_BACKEND}' on ${GCTA_OS}. "
        "Supported combinations (<os>+<backend>) are ${GCTA_SUPPORTED_COMBINATIONS}. "
        "Leave GCTA_BLAS_BACKEND empty to build the default for ${GCTA_OS}, "
        "${GCTA_OS}+${GCTA_DEFAULT_BACKEND}.")
endif()

# The lookups keep their former place in the statement order: MKL is found
# before OpenMP, Accelerate after it.
if(GCTA_MATH_BACKEND STREQUAL "mkl")
    # Every BLAS and LAPACK call passes int indexes, which is MKL's LP64 interface.
    set(MKL_INTERFACE "lp64")
    if(GCTA_OS STREQUAL "linux")
        if(NOT MKL_DIR)
            set(MKL_DIR "/opt/intel/mkl/lib/intel64/cmake/mkl")
        endif()
        # The GCC-built Linux binaries pair MKL with the GNU OpenMP threading layer.
        set(MKL_THREADING "gnu_thread")
    elseif(GCTA_OS STREQUAL "windows")
        if(NOT MKL_DIR)
            set(MKL_DIR "C:/Program Files (x86)/Intel/oneAPI/mkl/latest")
        endif()
    endif()
    find_package(MKL REQUIRED)
endif()

find_package(OpenMP REQUIRED)

if(GCTA_MATH_BACKEND STREQUAL "accelerate")
    # Get macOS SDK path: the Accelerate headers live inside it.
    execute_process(
        COMMAND xcrun --sdk macosx --show-sdk-path
        OUTPUT_VARIABLE MACOSX_SDK_PATH
        OUTPUT_STRIP_TRAILING_WHITESPACE)
    # The backend includes <cblas_new.h> and <lapack.h> from these headers
    # (include/infra/backends/accelerate/blas.h) under ACCELERATE_NEW_LAPACK
    # (LP64 int indexes, without ACCELERATE_LAPACK_ILP64). The Homebrew OpenBLAS
    # headers stay off the include path: nothing includes them, and their
    # own <cblas.h> would take vecLib's place whenever they come first.
    set(VECLIB_INCLUDE_DIR "${MACOSX_SDK_PATH}/System/Library/Frameworks/Accelerate.framework/Frameworks/vecLib.framework/Headers")
    find_library(ACCELERATE_LIBRARY Accelerate)
    if(NOT ACCELERATE_LIBRARY)
        message(FATAL_ERROR "the Accelerate framework was not found")
    endif()
endif()

# The combination table. One row per supported pair; each row states what the
# pair compiles, links and includes. The source variables name files relative
# to the directory that owns them: src/infra for the numeric-backend binding,
# the symmetric eigendecomposition and the OpenBLAS runtime override, src/linalg
# for the folded operator. A pair listed in GCTA_COMBINATIONS must have a row
# here.
include(CheckCXXSourceCompiles)
if(GCTA_COMBINATION STREQUAL "linux+mkl")
    set(GCTA_MATH_EIGEN_DEFINITIONS EIGEN_USE_MKL_ALL EIGEN_MKL_NO_DIRECT_CALL)
    set(GCTA_MATH_LINK_LIBRARIES MKL::MKL)
    set(GCTA_MATH_INCLUDE_DIRS ${MKL_INCLUDE})
    set(GCTA_NUMERIC_BACKEND_SOURCE backends/mkl/numeric_backend.cpp)
    set(GCTA_SYMMETRIC_EIGEN_SOURCE backends/mkl/symmetric_eigen.cpp)
    set(GCTA_DENSE_INVERT_SOURCE backends/mkl/dense_invert.cpp)
    set(GCTA_SPARSE_SOLVER_SOURCE backends/mkl/sparse_solver.cpp)
    set(GCTA_FOLDED_SOURCE backends/cpu/HostFoldedEigen.cpp)
    # The OpenBLAS runtime override (GCTA_NUMERIC_BACKEND=openblas) reads
    # CPUID and dlopens libopenblaso, so it exists for x86 CPUs only. The
    # architecture comes from the compiler, like the GCTA_CPU_x86 macro the
    # legacy callers test; the result is cached like any check_* result, and
    # check_* never repeats a cached test. The compiler and the target
    # processor it answered for are cached beside it, so a reused build
    # directory runs the probe again when either changes.
    set(gcta_x86_probe_key "${CMAKE_CXX_COMPILER};${CMAKE_SYSTEM_PROCESSOR}")
    if(NOT GCTA_TARGET_IS_X86_KEY STREQUAL gcta_x86_probe_key)
        unset(GCTA_TARGET_IS_X86 CACHE)
    endif()
    set(GCTA_TARGET_IS_X86_KEY "${gcta_x86_probe_key}" CACHE INTERNAL
        "Compiler and target processor the GCTA_TARGET_IS_X86 probe ran for")
    unset(gcta_x86_probe_key)
    # The probe compiles a translation unit that includes the project's
    # architecture header, so it needs the project's include directory.
    # CMAKE_REQUIRED_INCLUDES returns to its former state, undefined
    # included: an empty value is not the same as no value.
    if(DEFINED CMAKE_REQUIRED_INCLUDES)
        set(gcta_saved_required_includes "${CMAKE_REQUIRED_INCLUDES}")
    endif()
    set(CMAKE_REQUIRED_INCLUDES "${GCTA_SOURCE_DIR}/include")
    check_cxx_source_compiles([[
        #include "infra/architecture.h"
        #if GCTA_CPU_x86
        int main() { return 0; }
        #else
        #error "not an x86 target"
        #endif
    ]] GCTA_TARGET_IS_X86)
    if(DEFINED gcta_saved_required_includes)
        set(CMAKE_REQUIRED_INCLUDES "${gcta_saved_required_includes}")
    else()
        unset(CMAKE_REQUIRED_INCLUDES)
    endif()
    unset(gcta_saved_required_includes)
    if(GCTA_TARGET_IS_X86)
        message(STATUS "OpenBLAS runtime override (GCTA_NUMERIC_BACKEND=openblas): compiled for this x86 target")
        set(GCTA_RUNTIME_OVERRIDE_SOURCE backends/openblas/runtime_loader.cpp)
    else()
        message(STATUS "OpenBLAS runtime override (GCTA_NUMERIC_BACKEND=openblas): not compiled, the target is not x86")
        set(GCTA_RUNTIME_OVERRIDE_SOURCE backends/openblas/no_override.cpp)
    endif()
elseif(GCTA_COMBINATION STREQUAL "windows+mkl")
    set(GCTA_MATH_EIGEN_DEFINITIONS EIGEN_USE_MKL_ALL EIGEN_MKL_NO_DIRECT_CALL)
    set(GCTA_MATH_LINK_LIBRARIES MKL::MKL)
    set(GCTA_MATH_INCLUDE_DIRS ${MKL_INCLUDE})
    set(GCTA_NUMERIC_BACKEND_SOURCE backends/mkl/numeric_backend.cpp)
    set(GCTA_SYMMETRIC_EIGEN_SOURCE backends/mkl/symmetric_eigen.cpp)
    set(GCTA_DENSE_INVERT_SOURCE backends/mkl/dense_invert.cpp)
    set(GCTA_SPARSE_SOLVER_SOURCE backends/mkl/sparse_solver.cpp)
    set(GCTA_FOLDED_SOURCE backends/cpu/HostFoldedEigen.cpp)
    set(GCTA_RUNTIME_OVERRIDE_SOURCE backends/openblas/no_override.cpp)
elseif(GCTA_COMBINATION STREQUAL "macos+accelerate")
    # ACCELERATE_NEW_LAPACK without ACCELERATE_LAPACK_ILP64 selects Apple's
    # LAPACK 3.9+ / CBLAS $NEWLAPACK entry points while keeping LP64 int
    # indexes matching numeric_backend::BlasIndex.
    set(GCTA_MATH_EIGEN_DEFINITIONS EIGEN_USE_BLAS ACCELERATE_NEW_LAPACK)
    set(GCTA_MATH_LINK_LIBRARIES ${ACCELERATE_LIBRARY})
    set(GCTA_MATH_INCLUDE_DIRS ${VECLIB_INCLUDE_DIR})
    set(GCTA_NUMERIC_BACKEND_SOURCE backends/accelerate/numeric_backend.cpp)
    # Accelerate exports no LAPACKE entry point, so Eigen's solver cannot reach
    # a vendor divide-and-conquer routine through EIGEN_USE_LAPACKE; the
    # backend calls Accelerate's dsyevd directly instead.
    set(GCTA_SYMMETRIC_EIGEN_SOURCE backends/accelerate/symmetric_eigen.cpp)
    set(GCTA_DENSE_INVERT_SOURCE backends/accelerate/dense_invert.cpp)
    set(GCTA_SPARSE_SOLVER_SOURCE backends/accelerate/sparse_solver.cpp backends/accelerate/sparse_solver_raw.cpp)
    # K23 (docs/development/known_issues.md): the panel products go through
    # the BLAS, which is bit-stable across thread counts. Eigen's own GEMM,
    # used before this row defined EIGEN_USE_BLAS, split the k sum differently
    # in every OpenMP context.
    set(GCTA_FOLDED_SOURCE backends/cpu/HostFoldedBlas.cpp)
    set(GCTA_RUNTIME_OVERRIDE_SOURCE backends/openblas/no_override.cpp)
else()
    message(FATAL_ERROR "${GCTA_COMBINATION} has no row in the combination table (cmake/GCTAPlatform.cmake)")
endif()

# The shared headers reach the private header of the selected backend through
# a generated forwarding header, never through include-directory ordering.
if(NOT EXISTS "${GCTA_SOURCE_DIR}/include/infra/backends/${GCTA_MATH_BACKEND}/blas.h")
    message(FATAL_ERROR "${GCTA_COMBINATION}: missing backend header include/infra/backends/${GCTA_MATH_BACKEND}/blas.h")
endif()
set(GCTA_GENERATED_INCLUDE_DIR "${PROJECT_BINARY_DIR}/generated/include")
configure_file("${GCTA_SOURCE_DIR}/include/infra/backend_selection.h.in"
    "${GCTA_GENERATED_INCLUDE_DIR}/infra/backend_selection.h" @ONLY)

# Resolves implementation files selected by a platform axis, given relative to
# base_dir, and fails at configure time when one is missing, so a gap surfaces
# before link time on a platform nobody can test.
function(gcta_axis_sources out_var base_dir)
    set(sources)
    foreach(source ${ARGN})
        if(NOT EXISTS "${base_dir}/${source}")
            message(FATAL_ERROR "${GCTA_COMBINATION}: missing implementation file ${base_dir}/${source}")
        endif()
        list(APPEND sources ${source})
    endforeach()
    set(${out_var} "${sources}" PARENT_SCOPE)
endfunction()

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
#
# The backend's include directories travel the same way: a translation unit
# that calls the inline wrappers of numeric_backend.h includes the selected
# backend's private header, so the headers come with the definitions and the
# library, and no target adds GCTA_MATH_INCLUDE_DIRS itself.
add_library(gcta_math_abi INTERFACE)
add_library(gcta::math_abi ALIAS gcta_math_abi)
target_compile_definitions(gcta_math_abi INTERFACE ${GCTA_MATH_EIGEN_DEFINITIONS})
target_include_directories(gcta_math_abi SYSTEM INTERFACE ${GCTA_MATH_INCLUDE_DIRS})
target_link_libraries(gcta_math_abi INTERFACE ${GCTA_MATH_LINK_LIBRARIES})
