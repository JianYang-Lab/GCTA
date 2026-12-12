# Compiler, build type, and instrumentation options. Included from the root
# CMakeLists.txt right after project(); everything here runs in the root
# directory scope so add_compile_options/add_compile_definitions reach the
# whole tree.

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_C_STANDARD 17)

set(CMAKE_INCLUDE_CURRENT_DIR ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(CMAKE_COMPILER_IS_GNUCC)
    message("Compiling by GCC ${CMAKE_CXX_COMPILER_VERSION}")
    if(NOT (CMAKE_CXX_COMPILER_VERSION VERSION_GREATER 7.0))
        message(FATAL_ERROR "GCTA can't build without GCC version >= 7.0")
    endif()
elseif("${CMAKE_CXX_COMPILER_ID}" MATCHES "Clang")
    message("Compiling by Clang ${CMAKE_CXX_COMPILER_VERSION}")
    if(NOT (CMAKE_CXX_COMPILER_VERSION VERSION_GREATER 8.0))
        message(FATAL_ERROR "GCTA can't build without Clang version >= 8.0")
    endif()
else()
    message(FATAL_ERROR "GCTA can only compile with GCC or Clang")
endif()

if(UNIX AND NOT APPLE)
    set(LINUX TRUE)
endif()

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE RELEASE)
    message("Setting to release build")
endif()

option(GCTA_BUILD_TESTING "Build GCTA regression tests" ON)
set(GCTA_SANITIZE "" CACHE STRING "Enable sanitizers, e.g. address,undefined")
if(GCTA_SANITIZE)
    add_compile_options(-fsanitize=${GCTA_SANITIZE} -fno-omit-frame-pointer)
    add_link_options(-fsanitize=${GCTA_SANITIZE})
endif()
option(GCTA_COVERAGE "Enable coverage instrumentation" OFF)
if(GCTA_COVERAGE)
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        add_compile_options(--coverage -fprofile-abs-path -O1 -g)
        add_link_options(--coverage)
    elseif(APPLE AND CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        # Apple Clang writes LLVM source-based profiles instead of gcov
        # counters, so the report side reads them with llvm-profdata and
        # llvm-cov. The Linux gate still drives gcov through gcovr.
        add_compile_options(-fprofile-instr-generate -fcoverage-mapping -O1 -g)
        add_link_options(-fprofile-instr-generate)
    else()
        message(FATAL_ERROR "GCTA_COVERAGE requires GCC, or Apple Clang on macOS")
    endif()
endif()
option(GCTA_ENABLE_LTO "Enable ThinLTO and dead-stripping on macOS Release builds" ON)
if(APPLE AND GCTA_ENABLE_LTO AND CMAKE_BUILD_TYPE MATCHES "^[Rr][Ee][Ll][Ee][Aa][Ss][Ee]$"
   AND NOT GCTA_SANITIZE AND NOT GCTA_COVERAGE)
    file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/lto-cache")
    add_compile_options(-flto=thin)
    add_link_options(-flto=thin -Wl,-dead_strip "-Wl,-cache_path_lto,${CMAKE_BINARY_DIR}/lto-cache")
endif()

# Opt-in SYRK for the typed GRM product: builds the lower triangle with
# cblas_*syrk instead of GEMM. The default GEMM path stays bit-pinned to the
# legacy artifacts; the SYRK path writes only the lower triangle and low-bit
# accumulation may differ from the GEMM result.
option(GCTA_GRM_SYRK "Use lower-triangular SYRK for the typed GRM product; low-bit accumulation may differ" OFF)

# Optional CUDA compute backend for gcta::linalg. CPU stays always linked as
# the default; when OFF, requesting BackendKind::Cuda fails loudly through
# CudaStub.cpp with zero CUDA dependency.
option(GCTA_ENABLE_CUDA "Build the optional CUDA backend for gcta::linalg (Linux/Windows with CUDA Toolkit)" OFF)
if(GCTA_ENABLE_CUDA)
    if(APPLE)
        message(FATAL_ERROR "GCTA_ENABLE_CUDA is not supported on macOS")
    endif()
    # Default to the local GPU architecture when the user did not specify one.
    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
        set(CMAKE_CUDA_ARCHITECTURES native CACHE STRING "Target CUDA architectures")
    endif()
    set(CMAKE_CUDA_STANDARD 17)
    set(CMAKE_CUDA_STANDARD_REQUIRED ON)
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)
endif()

# Optional Apple Metal / MPS GPU backend for gcta::linalg FP32 operators.
# Enabled by default on macOS using built-in system frameworks (zero external
# dependencies); when OFF, requesting BackendKind::Metal fails loudly through
# MetalStub.cpp.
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

# Shared warning policy for every project target. Defined here because it is
# applied by cmake/GCTAModule.cmake, src/linalg/CMakeLists.txt and
# tests/CMakeLists.txt.
# The compiler check above already rejects everything but GNU/Clang, so the
# flags are safe for both C and CXX in one interface target.
add_library(gcta_config INTERFACE)
add_library(gcta::config ALIAS gcta_config)
target_compile_options(gcta_config INTERFACE -Wshadow -Wsign-compare)

# PRIVATE link of gcta::config. The append goes through the LINK_LIBRARIES
# property instead of target_link_libraries because most project and test
# targets use the legacy plain signature of target_link_libraries, and CMake
# forbids mixing the two signatures on one target (CMP0023). A property entry
# carries exactly PRIVATE semantics: the options apply to this target's own
# sources and do not propagate to consumers, matching the former
# target_compile_options(... PRIVATE).
function(gcta_enable_project_warnings target)
    if(CMAKE_CXX_COMPILER_ID STREQUAL GNU OR CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        set_property(TARGET ${target} APPEND PROPERTY LINK_LIBRARIES gcta_config)
    endif()
endfunction()
