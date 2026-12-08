#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD="${1:-${ROOT}/build/Coverage}"
BUILD_JOBS="${BUILD_JOBS:-8}"
# Correctness tests are independent and use one work directory per test, so they
# run in parallel; performance measurements must never run in parallel.
TEST_JOBS="${TEST_JOBS:-${JOBS:-8}}"
GCOVR="${GCOVR:-gcovr}"
GCOV="${GCOV:-gcov}"
MIN_LINE_COVERAGE="${MIN_LINE_COVERAGE:-90}"
MIN_FILE_LINE_COVERAGE="${MIN_FILE_LINE_COVERAGE:-90}"
# Branch coverage excludes compiler-generated exception-handling edges: they
# are only coverable by deliberately throwing through library code and would
# otherwise dominate the metric (about 31% of all branches in this project).
MIN_BRANCH_COVERAGE="${MIN_BRANCH_COVERAGE:-70}"

CMAKE_ARGS=()
if [[ -n "${MKL_DIR:-}" ]]; then
    CMAKE_ARGS+=("-DMKL_DIR=${MKL_DIR}")
fi
if [[ -n "${GCTA_LEGACY_REFERENCE:-}" ]]; then
    CMAKE_ARGS+=("-DGCTA_LEGACY_REFERENCE=${GCTA_LEGACY_REFERENCE}")
fi

# Coverage is only meaningful when the report tool is actually installed.
if ! command -v "${GCOVR}" >/dev/null 2>&1; then
    echo "gcovr is required; set GCOVR to its executable path" >&2
    exit 1
fi

# The build path comes from an argument or the environment, so validate it
# before removing the tree: a typo such as BUILD=/ or BUILD=${ROOT} must not
# delete the source checkout or a home directory.
validate_build_directory() {
    local build="$1"
    if [[ -z "${build}" ]]; then
        echo "Refusing to remove an empty build path" >&2
        exit 1
    fi
    local resolved resolved_root resolved_home
    resolved="$(realpath -m "${build}")"
    resolved_root="$(realpath -m "${ROOT}")"
    resolved_home="$(realpath -m "${HOME}")"
    case "${resolved}" in
        / | "${resolved_home}" | "${resolved_root}")
            echo "Refusing to remove protected path: ${resolved}" >&2
            exit 1
            ;;
        "${resolved_root}/.git" | "${resolved_root}/.git/"* | \
        "${resolved_root}/cmake" | "${resolved_root}/cmake/"* | \
        "${resolved_root}/docs" | "${resolved_root}/docs/"* | \
        "${resolved_root}/include" | "${resolved_root}/include/"* | \
        "${resolved_root}/src" | "${resolved_root}/src/"* | \
        "${resolved_root}/tests" | "${resolved_root}/tests/"* | \
        "${resolved_root}/third_party" | "${resolved_root}/third_party/"*)
            echo "Refusing to remove source path: ${resolved}" >&2
            exit 1
            ;;
    esac
}
validate_build_directory "${BUILD}"

cmake -E remove_directory "${BUILD}"
if [[ -n "${1:-}" ]]; then
    cmake -S "${ROOT}" -B "${BUILD}" -G Ninja \
        -DCMAKE_BUILD_TYPE=RelWithDebInfo \
        -DGCTA_COVERAGE=ON \
        "${CMAKE_ARGS[@]}"
else
    # Default directory: configure through the coverage preset so the script
    # cannot drift from the manual preset configuration. The script may be
    # invoked from anywhere, so run it from the source root.
    cmake -E chdir "${ROOT}" cmake --preset coverage
fi
cmake --build "${BUILD}" -j "${BUILD_JOBS}"

# Drop counters from any previous run so the report reflects this test run only.
find "${BUILD}" -name '*.gcda' -delete
ctest --test-dir "${BUILD}" --output-on-failure -j "${TEST_JOBS}"

REPORT_DIR="${BUILD}/coverage"
mkdir -p "${REPORT_DIR}"
"${GCOVR}" \
    --root "${ROOT}" \
    --gcov-executable "${GCOV}" \
    --filter "${ROOT}/src/" \
    --filter "${ROOT}/include/" \
    --txt "${REPORT_DIR}/coverage.txt" \
    --cobertura "${REPORT_DIR}/coverage.xml" \
    --json-summary-pretty \
    --json-summary "${REPORT_DIR}/coverage.json" \
    --html-details "${REPORT_DIR}/coverage.html" \
    --exclude-throw-branches \
    --print-summary \
    --fail-under-line "${MIN_LINE_COVERAGE}" \
    "${BUILD}"

# Per-file line coverage and the total branch coverage floor.
python3 "${ROOT}/tests/audit_coverage.py" \
    --summary "${REPORT_DIR}/coverage.json" \
    --source "${ROOT}" \
    --min-file-line "${MIN_FILE_LINE_COVERAGE}" \
    --min-branch "${MIN_BRANCH_COVERAGE}"

# Keep only the reports; the per-test outputs are large and reproducible.
python3 "${ROOT}/tests/clean_test_output.py" --build "${BUILD}" --remove-unknown

echo "Coverage reports saved to ${REPORT_DIR}"
