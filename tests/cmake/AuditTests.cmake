# Audit tests: source-tree consistency checks that run without building
# fixtures. Included from tests/CMakeLists.txt.

option(GCTA_REQUIRE_STYLE_TOOLS "Fail configure when clang-format or ruff is missing" OFF)

add_test(
    NAME baselines.integrity
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/audit_baselines.py" --source "${CMAKE_SOURCE_DIR}"
)
set_tests_properties(baselines.integrity PROPERTIES
    LABELS "audit;platform-shared"
    TIMEOUT 30
    ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
)

add_test(
    NAME cli.ledger.audit
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/audit_cli_ledger.py"
        --source "${CMAKE_SOURCE_DIR}"
        --build "${CMAKE_BINARY_DIR}"
)
set_tests_properties(cli.ledger.audit PROPERTIES
    LABELS "audit;platform-shared"
    TIMEOUT 30
    ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
)

add_test(
    NAME cli.capability_ledger.audit
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/audit_cli_capability_ledger.py"
    --source "${CMAKE_SOURCE_DIR}"
    --build "${CMAKE_BINARY_DIR}"
)
set_tests_properties(cli.capability_ledger.audit PROPERTIES
    LABELS "audit;platform-shared"
    TIMEOUT 30
    ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
)

add_test(
    NAME build.include_dependencies.audit
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/audit_include_dependencies.py" --source "${CMAKE_SOURCE_DIR}"
)
set_tests_properties(build.include_dependencies.audit PROPERTIES
    LABELS "audit;platform-shared"
    TIMEOUT 30
    ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
)

add_test(
    NAME build.openmp.audit
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/audit_openmp.py"
        --source "${CMAKE_SOURCE_DIR}"
        --build "${CMAKE_BINARY_DIR}"
)
set_tests_properties(build.openmp.audit PROPERTIES
    LABELS "audit;platform-shared"
    TIMEOUT 30
    ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
)

find_program(CLANG_FORMAT_EXECUTABLE clang-format)
find_program(RUFF_EXECUTABLE ruff)
if(CLANG_FORMAT_EXECUTABLE AND RUFF_EXECUTABLE)
    add_test(
        NAME style.audit
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/audit_style.py"
            --source "${CMAKE_SOURCE_DIR}"
            --clang-format "${CLANG_FORMAT_EXECUTABLE}"
            --ruff "${RUFF_EXECUTABLE}"
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
    )
    set_tests_properties(style.audit PROPERTIES
        LABELS "audit;platform-shared"
        TIMEOUT 900
        ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1"
    )
elseif(GCTA_REQUIRE_STYLE_TOOLS)
    message(FATAL_ERROR "GCTA_REQUIRE_STYLE_TOOLS is ON but clang-format or ruff was not found")
else()
    message(STATUS "style.audit skipped: clang-format/ruff not found")
endif()
