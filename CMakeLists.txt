cmake_minimum_required(VERSION 3.16)

project(GCTA2 LANGUAGES C CXX)

# Keep the root as a thin composition layer: options, dependencies, platform,
# module policy, the source tree, tests, reporting and install. Module
# targets are defined in src/**/CMakeLists.txt; this file composes gcta64
# from the application graph plus the selected backend.
include(cmake/GCTAOptions.cmake)
include(cmake/GCTADependencies.cmake)
include(cmake/GCTAPlatform.cmake)
include(cmake/GCTAModule.cmake)

add_subdirectory(third_party)
add_subdirectory(src)

add_executable(gcta64 src/main.cpp)
gcta_enable_project_warnings(gcta64)

target_include_directories(gcta64 PRIVATE
    ${COMMON_INCLUDES}
    ${MKL_INCLUDE})

# The application root plus the selected backend: gcta_cli carries the whole
# CLI/workflow/analysis graph transitively and, as its last project
# dependency, gcta_linalg_cpu — which is what places the backend archive
# after the analysis archives on the computed link line, so GRMBuilder's
# GEMM/SYRK symbols resolve while the operator layer stays the only linalg
# interface the analysis modules see. gcta_infra serves main.cpp directly.
# No blanket all-source library list.
#
# The gcta_analysis_fastgwa entry between the root and the closure is an
# ordering pin, not a new dependency surface: several members instantiate
# Eigen kernels with per-TU code (proven case: FastFAM.cpp.o and
# ECOJO.cpp.o emit different-sized PartialPivLU<MatrixXd>::compute), and
# the linker keeps the first scanned definition. CMake's computed closure
# scans gcta_analysis_eqtl before fastgwa, which selected the eqtl
# instance in sanitizer/RelWithDebInfo builds and drifted the
# ill-conditioned no_correlation_constrain REML scenario from the
# reference. Scanning fastgwa immediately after the CLI restores the
# reference selection in the verified Release and sanitizer builds. Move it
# only with a fresh differential run.
target_link_libraries(gcta64
    gcta_cli gcta_analysis_fastgwa gcta_infra
    Pgenlib sqlite3 libzstd Threads::Threads zlib ${CMAKE_DL_LIBS}
    fmt::fmt-header-only)

if(NOT APPLE)
    target_link_libraries(gcta64 gcta::math_abi)
endif()

if(NOT WIN32)
    target_link_libraries(gcta64 GSL::gsl)
endif()

# Post-target composition over every project module, mirroring the former
# per-source loop: the CPM include directories and the Apple OpenMP/math
# behavior apply to gcta64 and all module targets.
get_property(GCTA_TARGETS GLOBAL PROPERTY GCTA_MODULE_TARGETS)
list(APPEND GCTA_TARGETS gcta64)

targets_includes(GCTA_TARGETS ${zstd_SOURCE_DIR}/lib)
targets_includes(GCTA_TARGETS ${zlib_SOURCE_DIR})
targets_includes(GCTA_TARGETS ${zlib_BINARY_DIR})

if(NOT WIN32)
    targets_includes(GCTA_TARGETS ${GSL_INCLUDE_DIRS})
endif()

if(APPLE)
    gcta_platform_apple_post_targets(GCTA_TARGETS)
endif()

target_include_directories(Pgenlib PRIVATE ${zlib_SOURCE_DIR} ${zlib_BINARY_DIR})

if(GCTA_BUILD_TESTING)
    enable_testing()
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    add_subdirectory(tests)
endif()

include(cmake/GCTASummary.cmake)
include(cmake/GCTAInstall.cmake)
