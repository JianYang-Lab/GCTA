cmake_minimum_required(VERSION 3.16)

project(GCTA2 LANGUAGES C CXX)

# Keep the root as a thin composition layer. Included modules share this
# directory scope, so variables, functions and targets remain visible to consumers.
include(cmake/GCTAOptions.cmake)
include(cmake/GCTADependencies.cmake)
include(cmake/GCTAPlatform.cmake)
include(cmake/GCTATargets.cmake)
include(cmake/GCTALinalg.cmake)

if(GCTA_BUILD_TESTING)
    enable_testing()
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    add_subdirectory(tests)
endif()

include(cmake/GCTASummary.cmake)
include(cmake/GCTAInstall.cmake)
