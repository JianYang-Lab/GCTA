# Test orchestration: variables, determinism shim libraries, shared helpers
# and the logical test-group includes. The helpers stay available to every
# group module; test names, commands and properties are unchanged from the
# pre-split CMakeLists.txt.

set(GCTA_TEST_DATA "${CMAKE_CURRENT_SOURCE_DIR}/data")
set(GCTA_TEST_REGRESSION "${CMAKE_CURRENT_SOURCE_DIR}/regression")
set(GCTA_LEGACY_REFERENCE "" CACHE FILEPATH "Reference gcta64 for differential tests")
if(LINUX)
    add_library(gcta_test_random_device SHARED random_device_determinism.cpp)
    gcta_enable_project_warnings(gcta_test_random_device)
    add_library(gcta_test_system_clock SHARED system_clock_determinism.cpp)
    gcta_enable_project_warnings(gcta_test_system_clock)
endif()

add_test(
    NAME data.integrity
    COMMAND ${Python3_EXECUTABLE} "${GCTA_TEST_DATA}/download.py" --check
)
set_tests_properties(data.integrity PROPERTIES LABELS "data" TIMEOUT 30)

# Typed differential tests compare the typed command tree against the pinned
# legacy reference binary: the reference carries the retired raw-spelling side
# of every row. Without a configured reference the scripts skip the old-side
# comparison with an explicit SKIP notice; the project gate always configures
# one.
function(gcta_add_regression_test test_name script scenario label)
    set(GCTA_TEST_REFERENCE_ARGS)
    if(GCTA_LEGACY_REFERENCE AND test_name MATCHES "^cli\\.typed_")
        if(NOT EXISTS "${GCTA_LEGACY_REFERENCE}")
            message(FATAL_ERROR "GCTA_LEGACY_REFERENCE does not exist: ${GCTA_LEGACY_REFERENCE}")
        endif()
        list(APPEND GCTA_TEST_REFERENCE_ARGS --reference "${GCTA_LEGACY_REFERENCE}")
    endif()
    add_test(
        NAME ${test_name}
        COMMAND ${Python3_EXECUTABLE} "${GCTA_TEST_REGRESSION}/${script}"
            --gcta $<TARGET_FILE:gcta64>
            --data "${GCTA_TEST_DATA}"
            --work "${CMAKE_CURRENT_BINARY_DIR}/output/${test_name}"
            --scenario ${scenario}
            ${GCTA_TEST_REFERENCE_ARGS}
    )
    set_tests_properties(${test_name} PROPERTIES
        LABELS "${label}"
        TIMEOUT 120
        ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
    )
    set_property(GLOBAL APPEND PROPERTY GCTA_LEDGER_TESTS ${test_name})
endfunction()

function(gcta_link_math target)
    if(APPLE)
        target_include_directories(${target} PRIVATE ${VECLIB_INCLUDE_DIR} ${OPENBLAS_INCLUDE_DIR})
        target_link_libraries(${target} ${ACCELERATE_LIBRARY})
    else()
        target_link_libraries(${target} MKL::MKL)
    endif()
endfunction()

# Every unit test target is a single .cpp of the same name. The helper keeps
# the executable, include directory and test registration in one place; the
# keywords carry the per-test deviations.
function(gcta_add_unit_test test_name target)
    cmake_parse_arguments(PARSE_ARGV 2 arg "MATH" "" "LIBRARIES;ARGS;ENVIRONMENT")
    add_executable(${target} ${target}.cpp)
    gcta_enable_project_warnings(${target})
    target_include_directories(${target} PRIVATE "${CMAKE_SOURCE_DIR}/include")
    if(arg_LIBRARIES)
        target_link_libraries(${target} ${arg_LIBRARIES})
    endif()
    if(arg_MATH)
        gcta_link_math(${target})
    endif()
    add_test(NAME ${test_name} COMMAND ${target} ${arg_ARGS})
    set_tests_properties(${test_name} PROPERTIES LABELS "unit" TIMEOUT 120)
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
