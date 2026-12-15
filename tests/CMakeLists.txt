# Test orchestration: variables, determinism shim libraries, shared helpers
# and the logical test-group includes. The helpers stay available to every
# group module; test names, commands and properties are unchanged from the
# pre-split CMakeLists.txt.

set(GCTA_TEST_DATA "${CMAKE_CURRENT_SOURCE_DIR}/data")
set(GCTA_TEST_REGRESSION "${CMAKE_CURRENT_SOURCE_DIR}/regression")
set(GCTA_LEGACY_REFERENCE "" CACHE FILEPATH "Reference gcta for differential tests")
option(GCTA_REQUIRE_REFERENCE "Fail configure when GCTA_LEGACY_REFERENCE is unset or missing" OFF)
set(GCTA_REFERENCE_SHA256 "" CACHE STRING "Expected SHA256 of GCTA_LEGACY_REFERENCE (empty disables verification)")

if(GCTA_LEGACY_REFERENCE)
    if(NOT EXISTS "${GCTA_LEGACY_REFERENCE}")
        message(FATAL_ERROR "GCTA_LEGACY_REFERENCE does not exist: ${GCTA_LEGACY_REFERENCE}")
    endif()
elseif(GCTA_REQUIRE_REFERENCE)
    message(FATAL_ERROR "GCTA_REQUIRE_REFERENCE is ON but GCTA_LEGACY_REFERENCE is unset")
endif()

if(GCTA_REFERENCE_SHA256)
    if(NOT GCTA_LEGACY_REFERENCE)
        message(FATAL_ERROR "GCTA_REFERENCE_SHA256 requires GCTA_LEGACY_REFERENCE")
    endif()
    file(SHA256 "${GCTA_LEGACY_REFERENCE}" gcta_reference_actual_sha256)
    string(TOLOWER "${GCTA_REFERENCE_SHA256}" gcta_reference_expected_sha256)
    if(NOT gcta_reference_actual_sha256 STREQUAL gcta_reference_expected_sha256)
        message(FATAL_ERROR
            "GCTA_LEGACY_REFERENCE SHA256 mismatch: expected ${gcta_reference_expected_sha256}, "
            "got ${gcta_reference_actual_sha256}")
    endif()
endif()

# The clock shim pins the wall-clock seed of MCREML on Linux and macOS. There
# is one file per OS because Linux defines system_clock::now() ahead of
# libstdc++, while macOS libc++ exports it from libc++.1.dylib, which dyld
# rebinds only through the shim's interposing entry. The other two shims
# replace libstdc++ and glibc behavior that only the Linux test drivers preload.
if(GCTA_OS STREQUAL "linux" OR GCTA_OS STREQUAL "macos")
    add_library(gcta_test_system_clock SHARED platform/${GCTA_OS}/system_clock_determinism.cpp)
    gcta_enable_project_warnings(gcta_test_system_clock)
endif()
if(LINUX)
    add_library(gcta_test_random_device SHARED platform/linux/random_device_determinism.cpp)
    gcta_enable_project_warnings(gcta_test_random_device)
    add_library(gcta_test_dlopen_openblas_unavailable SHARED platform/linux/dlopen_openblas_unavailable.cpp)
    gcta_enable_project_warnings(gcta_test_dlopen_openblas_unavailable)
endif()

add_test(
    NAME data.integrity
    COMMAND ${Python3_EXECUTABLE} "${GCTA_TEST_DATA}/download.py" --check
)
set_tests_properties(data.integrity PROPERTIES LABELS "data;platform-shared" TIMEOUT 30)

# Typed differential tests compare the typed command tree against the pinned
# legacy reference binary: the reference carries the retired raw-spelling side
# of every row. Without a configured reference the scripts skip the old-side
# comparison with an explicit SKIP notice; the project gate always configures
# one.
function(gcta_add_regression_test test_name script scenario label)
    cmake_parse_arguments(PARSE_ARGV 4 arg "REFERENCE;BASELINE" "PLATFORM" "LABELS")
    if(NOT arg_PLATFORM)
        set(arg_PLATFORM shared)
    endif()
    # Scripts resolve under tests/regression/ unless the caller passes an
    # absolute path for a platform-specific test.
    if(IS_ABSOLUTE "${script}")
        set(test_script "${script}")
    else()
        set(test_script "${GCTA_TEST_REGRESSION}/${script}")
    endif()
    set(GCTA_TEST_REFERENCE_ARGS)
    set(GCTA_TEST_ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1")
    if(GCTA_LEGACY_REFERENCE)
        # Typed differentials take the reference explicitly; the other scripts
        # read it from the environment. Exporting the configured path keeps
        # preset- and script-driven builds consistent with a developer shell
        # that exports GCTA_LEGACY_REFERENCE.
        if(test_name MATCHES "^cli\\.typed_")
            list(APPEND GCTA_TEST_REFERENCE_ARGS --reference "${GCTA_LEGACY_REFERENCE}")
        endif()
        list(APPEND GCTA_TEST_ENVIRONMENT "GCTA_LEGACY_REFERENCE=${GCTA_LEGACY_REFERENCE}")
    endif()
    add_test(
        NAME ${test_name}
        COMMAND ${Python3_EXECUTABLE} "${test_script}"
            --gcta $<TARGET_FILE:gcta>
            --data "${GCTA_TEST_DATA}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/output/${test_name}"
            --scenario ${scenario}
            ${GCTA_TEST_REFERENCE_ARGS}
    )
    set(test_labels "${label}" "platform-${arg_PLATFORM}")
    if(arg_REFERENCE)
        list(APPEND test_labels reference)
    endif()
    if(arg_BASELINE)
        list(APPEND test_labels baseline)
    endif()
    list(APPEND test_labels ${arg_LABELS})
    set_tests_properties(${test_name} PROPERTIES
        LABELS "${test_labels}"
        TIMEOUT 120
        ENVIRONMENT "${GCTA_TEST_ENVIRONMENT}"
    )
    set_property(GLOBAL APPEND PROPERTY GCTA_LEDGER_TESTS ${test_name})
endfunction()

# The math backend of the selected combination (cmake/GCTAPlatform.cmake) for
# the tests that instantiate Eigen kernels or call the inline backend
# wrappers: gcta::math_abi carries the Eigen definitions, the math-library
# headers and the library itself.
function(gcta_link_math target)
    target_link_libraries(${target} gcta::math_abi)
endfunction()

# Whether a unit test is built on the configured operating system. GCTA_OS is
# resolved in cmake/GCTAPlatform.cmake: a shared test builds everywhere, unix
# tests on Linux and macOS, and the other values on that system alone. CMake
# selects the tests per platform the way it selects the per-OS sources under
# src/infra/os/, so a test source needs no platform #if.
function(gcta_unit_test_applies out_var test_name platform)
    set(applies OFF)
    if(platform STREQUAL "shared" OR platform STREQUAL "${GCTA_OS}")
        set(applies ON)
    elseif(platform STREQUAL "unix" AND GCTA_OS MATCHES "^(linux|macos)$")
        set(applies ON)
    elseif(NOT platform MATCHES "^(unix|linux|macos|windows)$")
        message(FATAL_ERROR
            "${test_name}: unknown test PLATFORM '${platform}'; expected shared, unix, linux, macos or windows")
    endif()
    set(${out_var} "${applies}" PARENT_SCOPE)
endfunction()

# The backends compiled into this configuration; BACKEND selects a unit test
# of one of them from tests/backend/<backend>/.
set(GCTA_TEST_BACKENDS "${GCTA_MATH_BACKEND}")
if(GCTA_ENABLE_CUDA)
    list(APPEND GCTA_TEST_BACKENDS cuda)
endif()
if(GCTA_ENABLE_METAL)
    list(APPEND GCTA_TEST_BACKENDS metal)
endif()
set(GCTA_TEST_BACKEND_NAMES mkl accelerate cuda metal)

# Every unit test target builds one .cpp of the same name by default. The
# helper keeps the executable, include directory and test registration in one
# place; the keywords carry the per-test deviations, and SOURCE names the file
# of a test that lives outside tests/ itself. PLATFORM both labels the test
# and decides where CMake builds and registers it: a test that does not apply
# to the configured OS leaves no target and no CTest entry. BACKEND selects a
# test of that backend under tests/backend/<backend>/ and builds it only when
# the backend is compiled into the configuration.
function(gcta_add_unit_test test_name target)
    cmake_parse_arguments(PARSE_ARGV 2 arg "MATH" "PLATFORM;SOURCE;BACKEND" "LIBRARIES;ARGS;ENVIRONMENT;LABELS")
    if(NOT arg_PLATFORM)
        set(arg_PLATFORM shared)
    endif()
    gcta_unit_test_applies(unit_test_applies "${test_name}" "${arg_PLATFORM}")
    if(NOT unit_test_applies)
        return()
    endif()
    if(arg_BACKEND)
        if(NOT arg_BACKEND IN_LIST GCTA_TEST_BACKEND_NAMES)
            message(FATAL_ERROR
                "${test_name}: unknown test BACKEND '${arg_BACKEND}'; expected one of mkl, accelerate, cuda or metal")
        endif()
        if(NOT arg_BACKEND IN_LIST GCTA_TEST_BACKENDS)
            return()
        endif()
        list(APPEND arg_LABELS backend "backend-${arg_BACKEND}")
    endif()
    if(NOT arg_SOURCE)
        if(arg_BACKEND)
            set(arg_SOURCE "backend/${arg_BACKEND}/${target}.cpp")
        else()
            set(arg_SOURCE "${target}.cpp")
        endif()
    endif()
    add_executable(${target} ${arg_SOURCE})
    gcta_enable_project_warnings(${target})
    target_include_directories(${target} PRIVATE ${COMMON_INCLUDES})
    if(arg_LIBRARIES)
        target_link_libraries(${target} ${arg_LIBRARIES})
    endif()
    if(arg_MATH)
        gcta_link_math(${target})
    endif()
    add_test(NAME ${test_name} COMMAND ${target} ${arg_ARGS})
    set(test_labels "unit" "platform-${arg_PLATFORM}")
    list(APPEND test_labels ${arg_LABELS})
    set_tests_properties(${test_name} PROPERTIES LABELS "${test_labels}" TIMEOUT 120)
    if(arg_ENVIRONMENT)
        set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "${arg_ENVIRONMENT}")
    endif()
endfunction()

include("${CMAKE_CURRENT_LIST_DIR}/cmake/AuditTests.cmake")

# Remove the work directories of passed tests; failed tests keep theirs.
add_custom_target(test-output-clean
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/clean_test_output.py"
        --build "${CMAKE_BINARY_DIR}" --remove-unknown
    COMMENT "Removing the output directories of passed tests"
)

include("${CMAKE_CURRENT_LIST_DIR}/cmake/RegressionTests.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/cmake/UnitTests.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/cmake/BenchmarkTargets.cmake")
