cmake_minimum_required(VERSION 3.16)

# gcta::linalg as a standalone CMake project and an installable package.
#
# This entry point builds the operator library and one math backend without
# the GCTA executable, CLI, data layer or third-party stack. Configured as
# its own project it installs a relocatable package for
# find_package(gcta_linalg); added with add_subdirectory() to a build that
# already provides Eigen3::Eigen it defines the targets and installs nothing.
#
# GCTA_LINALG_MATH_BACKEND selects the math library behind gcta::math_abi:
#   auto               the platform backend of cmake/GCTAPlatform.cmake on
#                      Linux, the Eigen fallback on macOS
#   mkl                MKL backend on Linux (not supported standalone on macOS)
#   eigen              the portable fallback without a math library
#   (accelerate is not a supported standalone package backend on either OS)
# GCTA_LINALG_ARCH is the -march flag compiled into the library and exported
# to its consumers: auto (default), none, or a value such as x86-64-v3.
#
# The package is validated on Linux with MKL and with the Eigen fallback and
# on macOS with the Eigen fallback. The real CUDA and Metal backends, the
# Accelerate backend and Windows stop at configure time until they have a
# package-level test.

get_filename_component(GCTA_ROOT "${CMAKE_CURRENT_LIST_DIR}/.." ABSOLUTE)
file(STRINGS "${GCTA_ROOT}/include/infra/version.h" _gcta_version_line
    REGEX "#define GCTA_VERSION")
string(REGEX MATCH "[0-9]+\\.[0-9]+\\.[0-9]+" _gcta_version "${_gcta_version_line}")
if(NOT _gcta_version)
    message(FATAL_ERROR "cannot read the GCTA version from ${GCTA_ROOT}/include/infra/version.h")
endif()
# The same default as the root project, which the platform backends rely on.
if(NOT CMAKE_OSX_DEPLOYMENT_TARGET)
    set(CMAKE_OSX_DEPLOYMENT_TARGET 15.0)
endif()
project(gcta_linalg VERSION ${_gcta_version} LANGUAGES CXX)
unset(_gcta_version_line)
unset(_gcta_version)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
# The static archives also link into shared libraries and plugins.
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

if(GCTA_ENABLE_CUDA OR WIN32)
    message(FATAL_ERROR
        "The standalone gcta::linalg project is validated for Linux and macOS; the CUDA backend and Windows "
        "need a package-level consumer test first.")
endif()

set(_gcta_linalg_standalone OFF)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    set(_gcta_linalg_standalone ON)
endif()

if(_gcta_linalg_standalone)
    include(GNUInstallDirs)
    set(_gcta_linalg_install_libdir "${CMAKE_INSTALL_LIBDIR}")
    set(_gcta_linalg_install_includedir "${CMAKE_INSTALL_INCLUDEDIR}")
    set(_gcta_linalg_install_cmakedir "${CMAKE_INSTALL_LIBDIR}/cmake/gcta_linalg")
else()
    set(_gcta_linalg_install_libdir "lib")
    set(_gcta_linalg_install_includedir "include")
    set(_gcta_linalg_install_cmakedir "lib/cmake/gcta_linalg")
endif()

# gcta::linalg instantiates Eigen kernels on both sides of the library
# boundary, so this build and its consumers have to share one Eigen version.
set(GCTA_LINALG_EIGEN_VERSION 3.4.0)
if(NOT TARGET Eigen3::Eigen)
    find_package(Eigen3 ${GCTA_LINALG_EIGEN_VERSION} EXACT QUIET NO_MODULE)
    if(NOT EIGEN3_FOUND AND _gcta_linalg_standalone)
        # Only the headers of Eigen are needed here, and the consumer provides
        # it again: the standalone build takes its sources and none of its build
        # system, whose install rules, test suite and Fortran detection would
        # otherwise become part of this build. Eigen's own configuration exports
        # Eigen3::Eigen as an interface library over its source directory and
        # nothing else, which is what this target repeats.
        include("${GCTA_ROOT}/cmake/CPM.cmake")
        CPMAddPackage(
            NAME eigen
            GITHUB_REPOSITORY eigen-mirror/eigen
            GIT_TAG ${GCTA_LINALG_EIGEN_VERSION}
            DOWNLOAD_ONLY YES)
        if(eigen_SOURCE_DIR)
            add_library(Eigen3::Eigen INTERFACE IMPORTED)
            set_target_properties(Eigen3::Eigen PROPERTIES
                INTERFACE_INCLUDE_DIRECTORIES "${eigen_SOURCE_DIR}")
            # scripts/package_linalg.sh and tests/linalg_package_smoke.cmake
            # configure these sources once for the consumer of the package.
            set(GCTA_LINALG_EIGEN_SOURCE_DIR "${eigen_SOURCE_DIR}" CACHE INTERNAL
                "Eigen ${GCTA_LINALG_EIGEN_VERSION} sources fetched through CPM for this build")
        endif()
    endif()
    if(NOT TARGET Eigen3::Eigen)
        message(FATAL_ERROR
            "gcta::linalg needs Eigen ${GCTA_LINALG_EIGEN_VERSION} as Eigen3::Eigen: install it, point Eigen3_DIR "
            "at its Eigen3Config.cmake directory, or provide the target before add_subdirectory().")
    endif()
endif()

# The -march flag is part of the library's ABI: Eigen's types and kernels
# differ between architectures, so the flag compiled into the archives is
# exported through gcta_math_abi and applied to every consumer target.
set(GCTA_LINALG_ARCH "auto" CACHE STRING
    "-march flag compiled into gcta::linalg and exported to its consumers: auto, none, or a value such as x86-64-v3")
set_property(CACHE GCTA_LINALG_ARCH PROPERTY STRINGS auto none x86-64-v2 x86-64-v3 x86-64-v4 native armv8.5-a)
set(GCTA_LINALG_ARCH_FLAG "")
set(_gcta_linalg_arch_candidate "")
if(GCTA_LINALG_ARCH STREQUAL "auto")
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64")
        set(_gcta_linalg_arch_candidate "-march=x86-64-v3")
    elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "arm64|aarch64|ARM64")
        set(_gcta_linalg_arch_candidate "-march=armv8.5-a")
    else()
        message(FATAL_ERROR
            "GCTA_LINALG_ARCH=auto has no default for ${CMAKE_SYSTEM_PROCESSOR}; set it to a -march value or to none.")
    endif()
elseif(NOT GCTA_LINALG_ARCH STREQUAL "none")
    if(GCTA_LINALG_ARCH MATCHES "^-march=")
        set(_gcta_linalg_arch_candidate "${GCTA_LINALG_ARCH}")
    else()
        set(_gcta_linalg_arch_candidate "-march=${GCTA_LINALG_ARCH}")
    endif()
endif()
if(_gcta_linalg_arch_candidate)
    include(CheckCXXCompilerFlag)
    string(MAKE_C_IDENTIFIER "GCTA_LINALG_HAS_${_gcta_linalg_arch_candidate}" _gcta_linalg_arch_test)
    check_cxx_compiler_flag("${_gcta_linalg_arch_candidate}" ${_gcta_linalg_arch_test})
    if(NOT ${_gcta_linalg_arch_test})
        message(FATAL_ERROR "the compiler does not accept GCTA_LINALG_ARCH='${GCTA_LINALG_ARCH}'")
    endif()
    set(GCTA_LINALG_ARCH_FLAG "${_gcta_linalg_arch_candidate}")
endif()
unset(_gcta_linalg_arch_candidate)
unset(_gcta_linalg_arch_test)

# Without cmake/GCTAOptions.cmake there is no gcta_config interface target.
# The warning flags stay private, so an exported target never names a target
# that exists only in the GCTA build.
if(NOT COMMAND gcta_enable_project_warnings)
    function(gcta_enable_project_warnings target)
        if(CMAKE_CXX_COMPILER_ID STREQUAL GNU OR CMAKE_CXX_COMPILER_ID MATCHES "Clang")
            target_compile_options(${target} PRIVATE -Wshadow -Wsign-compare)
        endif()
    endfunction()
endif()

set(GCTA_LINALG_MATH_BACKEND "auto" CACHE STRING
    "Math library behind gcta::math_abi: auto or eigen on macOS; auto, mkl or eigen on Linux")
if(APPLE)
    # The Accelerate backend reports its failures through GCTA's Logger, which
    # the package does not carry, and the Metal backend has no package-level
    # test yet: macOS ships the Eigen fallback.
    if(GCTA_LINALG_MATH_BACKEND STREQUAL "auto")
        set(GCTA_LINALG_MATH_BACKEND "eigen" CACHE STRING
            "Math library behind gcta::math_abi: auto or eigen on macOS; auto, mkl or eigen on Linux" FORCE)
    elseif(NOT GCTA_LINALG_MATH_BACKEND STREQUAL "eigen")
        message(FATAL_ERROR
            "The standalone gcta::linalg project builds the eigen backend on macOS; "
            "GCTA_LINALG_MATH_BACKEND is '${GCTA_LINALG_MATH_BACKEND}'.")
    endif()
endif()
set_property(CACHE GCTA_LINALG_MATH_BACKEND PROPERTY STRINGS auto mkl eigen)

# What the installed package has to tell its consumers about the math library
# it was built with; the Eigen fallback sets none of them.
set(GCTA_LINALG_MKL_INTERFACE "")
set(GCTA_LINALG_MKL_THREADING "")

if(GCTA_LINALG_MATH_BACKEND STREQUAL "eigen")
    # cmake/GCTAPlatform.cmake finds OpenMP for the platform backends; the
    # fallback finds it itself, with the libomp lookup of Apple Clang.
    include("${GCTA_ROOT}/cmake/GCTALibOMP.cmake")
    find_package(OpenMP REQUIRED)
    set(GCTA_LINALG_BACKEND_NAME eigen)
    set(GCTA_MATH_BACKEND eigen)
    set(GCTA_GENERATED_INCLUDE_DIR "${PROJECT_BINARY_DIR}/generated/include")
    configure_file("${GCTA_ROOT}/include/infra/backend_selection.h.in"
        "${GCTA_GENERATED_INCLUDE_DIR}/infra/backend_selection.h" @ONLY)
    set(GCTA_FOLDED_SOURCE backends/cpu/HostFoldedEigen.cpp)
    function(gcta_axis_sources out_var base_dir)
        set(sources)
        foreach(source ${ARGN})
            if(NOT EXISTS "${base_dir}/${source}")
                message(FATAL_ERROR "standalone Eigen backend: missing implementation file ${base_dir}/${source}")
            endif()
            list(APPEND sources ${source})
        endforeach()
        set(${out_var} "${sources}" PARENT_SCOPE)
    endfunction()
    add_library(gcta_math_abi INTERFACE)
    add_library(gcta::math_abi ALIAS gcta_math_abi)
    # The numeric backend binding belongs to the eigen axis; symmetric_eigen.cpp
    # is the shared Eigen solver the MKL pairs also compile.
    set(_gcta_linalg_runtime_sources
        "${GCTA_ROOT}/src/infra/backends/eigen/numeric_backend.cpp"
        "${GCTA_ROOT}/src/infra/symmetric_eigen.cpp")
else()
    if(NOT GCTA_LINALG_MATH_BACKEND STREQUAL "auto")
        set(GCTA_BLAS_BACKEND "${GCTA_LINALG_MATH_BACKEND}" CACHE STRING
            "Math library backend: mkl or accelerate; empty selects the platform default" FORCE)
    endif()
    # cmake/GCTAPlatform.cmake finds MKL through MKL_DIR and has no preset
    # for a standalone build, so look where oneMKL installs its config. The
    # interface and threading layer are the ones the platform file selects
    # for Linux; a first find_package(MKL) fixes them for MKL::MKL.
    if(NOT MKL_DIR AND NOT TARGET MKL::MKL)
        set(MKL_INTERFACE lp64)
        set(MKL_THREADING gnu_thread)
        find_package(MKL CONFIG QUIET HINTS
            "$ENV{MKLROOT}/lib/cmake/mkl"
            /opt/intel/oneapi/mkl/latest/lib/cmake/mkl)
    endif()
    set(GCTA_SOURCE_DIR "${GCTA_ROOT}")
    include("${GCTA_ROOT}/cmake/GCTAPlatform.cmake")
    set(GCTA_LINALG_BACKEND_NAME "${GCTA_MATH_BACKEND}")
    set(GCTA_LINALG_MKL_INTERFACE "${MKL_INTERFACE}")
    set(GCTA_LINALG_MKL_THREADING "${MKL_THREADING}")
    set(_gcta_linalg_runtime_sources
        "${GCTA_ROOT}/src/infra/${GCTA_NUMERIC_BACKEND_SOURCE}"
        "${GCTA_ROOT}/src/infra/${GCTA_SYMMETRIC_EIGEN_SOURCE}"
        "${GCTA_ROOT}/src/infra/backends/openblas/no_override.cpp")
endif()

set(COMMON_INCLUDES "${GCTA_ROOT}/include" "${GCTA_GENERATED_INCLUDE_DIR}")

# The numeric backend and the symmetric eigendecomposition that the GCTA
# build keeps in gcta_infra. src/linalg/CMakeLists.txt links the CPU backend
# against that name, which stays an alias of this archive here.
add_library(gcta_linalg_runtime STATIC ${_gcta_linalg_runtime_sources})
unset(_gcta_linalg_runtime_sources)
gcta_enable_project_warnings(gcta_linalg_runtime)
target_include_directories(gcta_linalg_runtime
    PUBLIC
        "$<BUILD_INTERFACE:${GCTA_ROOT}/include>"
        "$<BUILD_INTERFACE:${GCTA_GENERATED_INCLUDE_DIR}>"
        "$<INSTALL_INTERFACE:${_gcta_linalg_install_includedir}>"
    PRIVATE "${GCTA_ROOT}/src/infra")
target_link_libraries(gcta_linalg_runtime
    PUBLIC
        "$<BUILD_INTERFACE:Eigen3::Eigen>"
        "$<INSTALL_INTERFACE:Eigen3::Eigen>"
        gcta_math_abi
        OpenMP::OpenMP_CXX)
add_library(gcta_infra ALIAS gcta_linalg_runtime)

# The math library is a dependency the consumer provides again: the build
# tree's include directory belongs to this machine, so it stays on the build
# side of the interface.
if(GCTA_MATH_INCLUDE_DIRS)
    set(_gcta_linalg_math_includes)
    foreach(_gcta_linalg_include IN LISTS GCTA_MATH_INCLUDE_DIRS)
        list(APPEND _gcta_linalg_math_includes "$<BUILD_INTERFACE:${_gcta_linalg_include}>")
    endforeach()
    set_property(TARGET gcta_math_abi PROPERTY INTERFACE_INCLUDE_DIRECTORIES
        "${_gcta_linalg_math_includes}")
    set_property(TARGET gcta_math_abi PROPERTY INTERFACE_SYSTEM_INCLUDE_DIRECTORIES
        "${_gcta_linalg_math_includes}")
    unset(_gcta_linalg_math_includes)
    unset(_gcta_linalg_include)
endif()
if(GCTA_LINALG_ARCH_FLAG)
    target_compile_options(gcta_math_abi INTERFACE "${GCTA_LINALG_ARCH_FLAG}")
endif()

add_subdirectory("${GCTA_ROOT}/src/linalg" "${CMAKE_CURRENT_BINARY_DIR}/src_linalg")

# src/linalg/CMakeLists.txt links the operator library against the targets of
# this build. The installed package may name only what gcta_linalgConfig.cmake
# finds again (Eigen3::Eigen, OpenMP::OpenMP_CXX and MKL::MKL) and what the
# export set contains, so every interface is split into its BUILD_INTERFACE
# and INSTALL_INTERFACE forms before the targets are installed.
function(gcta_linalg_split_interface target)
    get_target_property(_gcta_linalg_libraries ${target} INTERFACE_LINK_LIBRARIES)
    get_target_property(_gcta_linalg_includes ${target} INTERFACE_INCLUDE_DIRECTORIES)
    set(_gcta_linalg_libraries_out)
    foreach(_gcta_linalg_library IN LISTS _gcta_linalg_libraries)
        string(REPLACE "gcta_infra" "gcta_linalg_runtime" _gcta_linalg_library "${_gcta_linalg_library}")
        string(REPLACE "gcta::math_abi" "gcta_math_abi" _gcta_linalg_library "${_gcta_linalg_library}")
        if(_gcta_linalg_library STREQUAL "Eigen3::Eigen")
            list(APPEND _gcta_linalg_libraries_out
                "$<BUILD_INTERFACE:Eigen3::Eigen>" "$<INSTALL_INTERFACE:Eigen3::Eigen>")
        else()
            list(APPEND _gcta_linalg_libraries_out "${_gcta_linalg_library}")
        endif()
    endforeach()
    set(_gcta_linalg_includes_out)
    foreach(_gcta_linalg_include IN LISTS _gcta_linalg_includes)
        list(APPEND _gcta_linalg_includes_out "$<BUILD_INTERFACE:${_gcta_linalg_include}>")
    endforeach()
    list(APPEND _gcta_linalg_includes_out "$<INSTALL_INTERFACE:${_gcta_linalg_install_includedir}>")
    set_property(TARGET ${target} PROPERTY INTERFACE_LINK_LIBRARIES "${_gcta_linalg_libraries_out}")
    set_property(TARGET ${target} PROPERTY INTERFACE_INCLUDE_DIRECTORIES "${_gcta_linalg_includes_out}")
endfunction()

foreach(_gcta_linalg_target gcta_linalg gcta_linalg_cpu gcta_linalg_cuda gcta_linalg_metal)
    gcta_linalg_split_interface(${_gcta_linalg_target})
endforeach()
unset(_gcta_linalg_target)

if(_gcta_linalg_standalone)
    install(TARGETS gcta_linalg gcta_linalg_cpu gcta_linalg_cuda gcta_linalg_metal gcta_linalg_runtime
                  gcta_math_abi
        EXPORT gcta_linalg_targets
        ARCHIVE DESTINATION "${_gcta_linalg_install_libdir}"
        LIBRARY DESTINATION "${_gcta_linalg_install_libdir}"
        RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
    install(EXPORT gcta_linalg_targets
        FILE gcta_linalgTargets.cmake
        DESTINATION "${_gcta_linalg_install_cmakedir}")

    # The public headers, the infra headers they include and the generated
    # backend selection header.
    install(DIRECTORY "${GCTA_ROOT}/include/linalg"
        DESTINATION "${_gcta_linalg_install_includedir}")
    install(FILES
        "${GCTA_ROOT}/include/infra/architecture.h"
        "${GCTA_ROOT}/include/infra/fortran_blas.h"
        "${GCTA_ROOT}/include/infra/numeric_backend.h"
        "${GCTA_ROOT}/include/infra/symmetric_eigen.h"
        DESTINATION "${_gcta_linalg_install_includedir}/infra")
    install(FILES "${GCTA_ROOT}/include/infra/backends/${GCTA_LINALG_BACKEND_NAME}/blas.h"
        DESTINATION "${_gcta_linalg_install_includedir}/infra/backends/${GCTA_LINALG_BACKEND_NAME}")
    install(FILES "${GCTA_GENERATED_INCLUDE_DIR}/infra/backend_selection.h"
        DESTINATION "${_gcta_linalg_install_includedir}/infra")

    include(CMakePackageConfigHelpers)
    configure_file(cmake/gcta_linalgConfig.cmake.in
        "${PROJECT_BINARY_DIR}/gcta_linalgConfig.cmake" @ONLY)
    write_basic_package_version_file("${PROJECT_BINARY_DIR}/gcta_linalgConfigVersion.cmake"
        VERSION ${PROJECT_VERSION}
        COMPATIBILITY SameMajorVersion)
    install(FILES
        "${GCTA_ROOT}/cmake/GCTALibOMP.cmake"
        "${PROJECT_BINARY_DIR}/gcta_linalgConfig.cmake"
        "${PROJECT_BINARY_DIR}/gcta_linalgConfigVersion.cmake"
        DESTINATION "${_gcta_linalg_install_cmakedir}")
endif()

message(STATUS
    "gcta::linalg ${PROJECT_VERSION}: math backend ${GCTA_LINALG_BACKEND_NAME}, "
    "arch ${GCTA_LINALG_ARCH_FLAG}, install rules ${_gcta_linalg_standalone}")
