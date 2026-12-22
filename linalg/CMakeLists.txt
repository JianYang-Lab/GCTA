cmake_minimum_required(VERSION 3.16)

# Standalone CMake entry point for consuming gcta::linalg (and gcta::math_abi)
# from external projects (such as SMR) via add_subdirectory() without building
# the full GCTA executable, CLI, data layer, or third-party stack.
#
# Math backend selection:
#   GCTA_LINALG_MATH_BACKEND = auto (default: uses GCTAPlatform.cmake MKL/Accelerate)
#                            | mkl | accelerate | eigen (portable Eigen-only)
project(gcta_linalg_standalone LANGUAGES C CXX)

set(GCTA_ROOT "${CMAKE_CURRENT_LIST_DIR}/..")
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(UNIX AND NOT APPLE)
    set(LINUX TRUE)
endif()

set(GCTA_LINALG_MATH_BACKEND "auto" CACHE STRING "Math backend for standalone gcta_linalg: auto, mkl, accelerate, eigen")
set_property(CACHE GCTA_LINALG_MATH_BACKEND PROPERTY STRINGS auto mkl accelerate eigen)

option(GCTA_ENABLE_CUDA "Build the optional CUDA backend for gcta::linalg (Linux/Windows with CUDA Toolkit)" OFF)
if(GCTA_ENABLE_CUDA)
    if(APPLE)
        message(FATAL_ERROR "GCTA_ENABLE_CUDA is not supported on macOS")
    endif()
    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
        set(CMAKE_CUDA_ARCHITECTURES native CACHE STRING "Target CUDA architectures")
    endif()
    set(CMAKE_CUDA_STANDARD 17)
    set(CMAKE_CUDA_STANDARD_REQUIRED ON)
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)
endif()

option(GCTA_ENABLE_METAL "Build the optional Apple Metal/MPS backend for gcta::linalg (macOS)" ${APPLE})
if(GCTA_ENABLE_METAL)
    if(NOT APPLE)
        message(FATAL_ERROR "GCTA_ENABLE_METAL is only supported on macOS")
    endif()
    enable_language(OBJCXX)
    set(CMAKE_OBJCXX_STANDARD 17)
    set(CMAKE_OBJCXX_STANDARD_REQUIRED ON)
    find_library(GCTA_METAL_FRAMEWORK Metal REQUIRED)
    find_library(GCTA_MPS_FRAMEWORK MetalPerformanceShaders REQUIRED)
    find_library(GCTA_FOUNDATION_FRAMEWORK Foundation REQUIRED)
endif()

if(NOT TARGET gcta_config)
    add_library(gcta_config INTERFACE)
    add_library(gcta::config ALIAS gcta_config)
    target_compile_options(gcta_config INTERFACE -Wshadow -Wsign-compare)
endif()

if(NOT COMMAND gcta_enable_project_warnings)
    function(gcta_enable_project_warnings target)
        if(CMAKE_CXX_COMPILER_ID STREQUAL GNU OR CMAKE_CXX_COMPILER_ID MATCHES "Clang")
            set_property(TARGET ${target} APPEND PROPERTY LINK_LIBRARIES gcta_config)
        endif()
    endfunction()
endif()

if(NOT TARGET Eigen3::Eigen)
    find_package(Eigen3 3.4 REQUIRED NO_MODULE)
endif()

if(GCTA_LINALG_MATH_BACKEND STREQUAL "eigen")
    find_package(OpenMP REQUIRED)
    set(GCTA_GENERATED_INCLUDE_DIR "${PROJECT_BINARY_DIR}/generated/include")
    file(MAKE_DIRECTORY "${GCTA_GENERATED_INCLUDE_DIR}/infra")
    file(WRITE "${GCTA_GENERATED_INCLUDE_DIR}/infra/backend_selection.h"
        "#pragma once\n#include \"${CMAKE_CURRENT_LIST_DIR}/eigen_blas.h\"\n")
    set(GCTA_FOLDED_SOURCE backends/cpu/HostFoldedEigen.cpp)
    function(gcta_axis_sources out_var base_dir)
        set(sources)
        foreach(source ${ARGN})
            if(NOT EXISTS "${base_dir}/${source}")
                message(FATAL_ERROR "standalone eigen backend: missing ${base_dir}/${source}")
            endif()
            list(APPEND sources ${source})
        endforeach()
        set(${out_var} "${sources}" PARENT_SCOPE)
    endfunction()
    if(NOT TARGET gcta_math_abi)
        add_library(gcta_math_abi INTERFACE)
        add_library(gcta::math_abi ALIAS gcta_math_abi)
    endif()
    set(_gcta_linalg_runtime_sources
        "${CMAKE_CURRENT_LIST_DIR}/eigen_numeric_backend.cpp"
        "${GCTA_ROOT}/src/infra/backends/mkl/symmetric_eigen.cpp")
else()
    if(NOT GCTA_LINALG_MATH_BACKEND STREQUAL "auto")
        set(GCTA_BLAS_BACKEND "${GCTA_LINALG_MATH_BACKEND}" CACHE STRING "" FORCE)
    endif()
    set(_gcta_saved_project_source_dir "${PROJECT_SOURCE_DIR}")
    set(PROJECT_SOURCE_DIR "${GCTA_ROOT}")
    include("${GCTA_ROOT}/cmake/GCTAPlatform.cmake")
    set(PROJECT_SOURCE_DIR "${_gcta_saved_project_source_dir}")
    unset(_gcta_saved_project_source_dir)
    set(_gcta_linalg_runtime_sources
        "${GCTA_ROOT}/src/infra/${GCTA_NUMERIC_BACKEND_SOURCE}"
        "${GCTA_ROOT}/src/infra/${GCTA_SYMMETRIC_EIGEN_SOURCE}"
        "${GCTA_ROOT}/src/infra/backends/openblas/no_override.cpp")
    if(APPLE)
        list(APPEND _gcta_linalg_runtime_sources "${GCTA_ROOT}/src/infra/os/macos/environment.cpp")
    endif()
endif()

set(COMMON_INCLUDES "${GCTA_ROOT}/include" "${GCTA_GENERATED_INCLUDE_DIR}")

if(NOT TARGET gcta_infra)
    add_library(gcta_linalg_runtime STATIC ${_gcta_linalg_runtime_sources})
    gcta_enable_project_warnings(gcta_linalg_runtime)
    target_include_directories(gcta_linalg_runtime
        PUBLIC ${COMMON_INCLUDES}
        PRIVATE "${GCTA_ROOT}/src/infra")
    target_link_libraries(gcta_linalg_runtime PUBLIC Eigen3::Eigen gcta::math_abi OpenMP::OpenMP_CXX)
    add_library(gcta_infra ALIAS gcta_linalg_runtime)
endif()

add_subdirectory("${GCTA_ROOT}/src/linalg" "${CMAKE_CURRENT_BINARY_DIR}/src_linalg")
