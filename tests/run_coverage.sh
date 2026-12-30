#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD="${1:-${ROOT}/build/Coverage}"
# An absolute path: on macOS the profile directory reaches every test process
# through LLVM_PROFILE_FILE, and each test runs in its own working directory,
# so a relative BUILD would scatter the profiles under the test outputs.
case "${BUILD}" in
    /*) ;;
    *) BUILD="${PWD}/${BUILD}" ;;
esac
BUILD_JOBS="${BUILD_JOBS:-8}"
# Correctness tests are independent and use one work directory per test, so they
# run in parallel; performance measurements must never run in parallel.
TEST_JOBS="${TEST_JOBS:-${JOBS:-8}}"
GCOVR="${GCOVR:-gcovr}"
GCOV="${GCOV:-gcov}"
# Apple Clang writes LLVM source-based profiles, which gcovr cannot read, so
# macOS uses the llvm-profdata and llvm-cov of the Command Line Tools instead.
PLATFORM="$(uname -s)"
LLVM_COV="${LLVM_COV:-}"
LLVM_PROFDATA="${LLVM_PROFDATA:-}"
MIN_LINE_COVERAGE="${MIN_LINE_COVERAGE:-90}"
MIN_FILE_LINE_COVERAGE="${MIN_FILE_LINE_COVERAGE:-90}"
# Branch coverage excludes compiler-generated exception-handling edges: they
# are only coverable by deliberately throwing through library code and would
# otherwise dominate the metric (about 31% of all branches in this project).
# llvm-cov, the macOS reporter, counts no exception edges to begin with.
MIN_BRANCH_COVERAGE="${MIN_BRANCH_COVERAGE:-70}"

CMAKE_ARGS=()
if [[ -n "${MKL_DIR:-}" ]]; then
    CMAKE_ARGS+=("-DMKL_DIR=${MKL_DIR}")
fi
if [[ -n "${GCTA_LEGACY_REFERENCE:-}" ]]; then
    CMAKE_ARGS+=("-DGCTA_LEGACY_REFERENCE=${GCTA_LEGACY_REFERENCE}")
fi
if [[ -n "${GCTA_REQUIRE_REFERENCE:-}" ]]; then
    CMAKE_ARGS+=("-DGCTA_REQUIRE_REFERENCE=${GCTA_REQUIRE_REFERENCE}")
fi
if [[ -n "${GCTA_LIBOMP_ROOT:-}" ]]; then
    CMAKE_ARGS+=("-DGCTA_LIBOMP_ROOT=${GCTA_LIBOMP_ROOT}")
fi
# FMV clones leave each target's default clone unexecuted, and gcov counts
# those lines as uncovered although the selected clone is fully covered.
# Build the gate with a single body: the measured logic is identical.
# Compose the caller's CXXFLAGS instead of replacing it: a command-line
# -DCMAKE_CXX_FLAGS discards CMake's initialisation from the environment.
# Appending the define last keeps it effective if the caller set it too.
CXXFLAGS_CMAKE="${CXXFLAGS:-}"
CMAKE_ARGS+=("-DCMAKE_CXX_FLAGS=${CXXFLAGS_CMAKE:+${CXXFLAGS_CMAKE} }-DGCTA_ISA_POPCNT_CLONES=0")

# Coverage is only meaningful when the report tool is actually installed.
if [[ "${PLATFORM}" == "Darwin" ]]; then
    LLVM_COV="${LLVM_COV:-$(xcrun --find llvm-cov)}"
    LLVM_PROFDATA="${LLVM_PROFDATA:-$(xcrun --find llvm-profdata)}"
    for tool in "${LLVM_COV}" "${LLVM_PROFDATA}"; do
        if ! command -v "${tool}" >/dev/null 2>&1; then
            echo "llvm-cov and llvm-profdata are required; set LLVM_COV and LLVM_PROFDATA to their paths" >&2
            exit 1
        fi
    done
elif ! command -v "${GCOVR}" >/dev/null 2>&1; then
    echo "gcovr is required; set GCOVR to its executable path" >&2
    exit 1
fi

# The build path comes from the first positional argument (or the default
# ${ROOT}/build/Coverage), so validate it before removing the tree: a typo
# such as passing / or ${ROOT} must not delete the source or home directory.

# The canonical absolute path of $1, which need not exist yet: what GNU
# realpath -m returns. macOS ships a realpath without -m, so the gate cannot
# rely on the GNU one being first on PATH.
resolve_path() {
    python3 -c 'import os, sys; print(os.path.realpath(sys.argv[1]))' "$1"
}

validate_build_directory() {
    local build="$1"
    if [[ -z "${build}" ]]; then
        echo "Refusing to remove an empty build path" >&2
        exit 1
    fi
    local resolved resolved_root resolved_home configured_home
    resolved="$(resolve_path "${build}")"
    resolved_root="$(resolve_path "${ROOT}")"
    resolved_home="$(resolve_path "${HOME}")"
    case "${resolved}" in
        / | "${resolved_home}" | "${resolved_root}")
            echo "Refusing to remove protected path: ${resolved}" >&2
            exit 1
            ;;
        "${resolved_root}/.git" | "${resolved_root}/.git/"*)
            echo "Refusing to remove source path: ${resolved}" >&2
            exit 1
            ;;
    esac
    # Inside the checkout, only the documented build root and a directory that
    # CMake configured from this checkout are build trees. Every other existing
    # directory is source, so a directory added later is protected without
    # being listed here (linalg/, scripts/ and resources/ once were not).
    case "${resolved}" in
        "${resolved_root}/build" | "${resolved_root}/build/"*) return ;;
        "${resolved_root}/"*) ;;
        *) return ;;
    esac
    if [[ -d "${resolved}" && -n "$(ls -A "${resolved}")" ]]; then
        configured_home="$(sed -n 's/^CMAKE_HOME_DIRECTORY:INTERNAL=//p' "${resolved}/CMakeCache.txt" 2>/dev/null || true)"
        if [[ -z "${configured_home}" || "$(resolve_path "${configured_home}")" != "${resolved_root}" ]]; then
            echo "Refusing to remove source path: ${resolved}" >&2
            exit 1
        fi
    fi
}
validate_build_directory "${BUILD}"

cmake -E remove_directory "${BUILD}"
# Instrumented builds emit large temporary assembly files and gcov intermediates
# that can exhaust a small or quota-limited /tmp tmpfs; keep them beside (not
# inside) the build tree so gcovr/find scans of ${BUILD} never pick up test
# temp files, unless the caller selected TMPDIR explicitly.
COVERAGE_TMPDIR=""
if [[ -z "${TMPDIR:-}" ]]; then
    mkdir -p "$(dirname "${BUILD}")"
    COVERAGE_TMPDIR="$(mktemp -d "$(dirname "${BUILD}")/.gcta-coverage-tmp.XXXXXX")"
    export TMPDIR="${COVERAGE_TMPDIR}"
    trap 'rm -rf "${COVERAGE_TMPDIR}"' EXIT
fi
if [[ -n "${1:-}" ]]; then
    # Keep the array expansion legal under set -u even if a future edit lets
    # CMAKE_ARGS be empty: Apple's bash 3.2 reports an empty array as unbound.
    cmake -S "${ROOT}" -B "${BUILD}" -G Ninja \
        -DCMAKE_BUILD_TYPE=RelWithDebInfo \
        -DGCTA_COVERAGE=ON \
        ${CMAKE_ARGS[@]+"${CMAKE_ARGS[@]}"}
else
    # Default directory: configure through the coverage preset so the script
    # cannot drift from the manual preset configuration. The script may be
    # invoked from anywhere, so run it from the source root.
    cmake -E chdir "${ROOT}" cmake --preset coverage ${CMAKE_ARGS[@]+"${CMAKE_ARGS[@]}"}
fi
cmake --build "${BUILD}" -j "${BUILD_JOBS}"

# Drop counters from any previous run so the report reflects this test run only.
find "${BUILD}" -name '*.gcda' -delete

REPORT_DIR="${BUILD}/coverage"
if [[ "${PLATFORM}" == "Darwin" ]]; then
    # One profile per process: the pid keeps the parallel tests from
    # overwriting each other's counters, and a fresh build tree cannot hold
    # profiles of an earlier run.
    PROFILE_DIR="${BUILD}/profiles"
    cmake -E remove_directory "${PROFILE_DIR}"
    mkdir -p "${PROFILE_DIR}"
    LLVM_PROFILE_FILE="${PROFILE_DIR}/%p.profraw" \
        ctest --test-dir "${BUILD}" --output-on-failure -j "${TEST_JOBS}"
    if ! compgen -G "${PROFILE_DIR}/*.profraw" >/dev/null; then
        echo "No LLVM profiles were written under ${PROFILE_DIR}" >&2
        exit 1
    fi
    "${LLVM_PROFDATA}" merge -sparse "${PROFILE_DIR}"/*.profraw -o "${BUILD}/coverage.profdata"

    # llvm-cov needs every binary whose mappings the profile covers. All
    # instrumented project executables and test shims are Mach-O files in the
    # build tree; llvm-cov ignores Mach-O inputs without coverage mapping.
    # Only the first binary is positional: any further positional argument is
    # treated as a source filter, so the others must be passed with --object.
    COVERAGE_OBJECTS=("${BUILD}/gcta")
    while IFS= read -r candidate; do
        if [[ "${candidate}" != "${BUILD}/gcta" ]] && [[ "$(file -b "${candidate}")" == Mach-O* ]]; then
            COVERAGE_OBJECTS+=("${candidate}")
        fi
    done < <(find "${BUILD}" -type f -perm -100)
    COVERAGE_EXPORT_ARGS=("${COVERAGE_OBJECTS[0]}")
    for object in "${COVERAGE_OBJECTS[@]:1}"; do
        COVERAGE_EXPORT_ARGS+=("--object=${object}")
    done
    "${LLVM_COV}" export \
        -instr-profile="${BUILD}/coverage.profdata" \
        --summary-only \
        -format=text \
        "${COVERAGE_EXPORT_ARGS[@]}" > "${BUILD}/coverage-export.json"

    mkdir -p "${REPORT_DIR}"
    python3 "${ROOT}/tests/llvm_cov_summary.py" \
        --export "${BUILD}/coverage-export.json" \
        --summary "${REPORT_DIR}/coverage.json" \
        --txt "${REPORT_DIR}/coverage.txt" \
        --source "${ROOT}" \
        --fail-under-line "${MIN_LINE_COVERAGE}"
else
    ctest --test-dir "${BUILD}" --output-on-failure -j "${TEST_JOBS}"

    mkdir -p "${REPORT_DIR}"
    # Count each template source line once across its instantiations.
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
        --merge-lines \
        --print-summary \
        --fail-under-line "${MIN_LINE_COVERAGE}" \
        "${BUILD}"
fi

# Per-file line coverage and the total branch coverage floor.
python3 "${ROOT}/tests/audit_coverage.py" \
    --summary "${REPORT_DIR}/coverage.json" \
    --source "${ROOT}" \
    --min-file-line "${MIN_FILE_LINE_COVERAGE}" \
    --min-branch "${MIN_BRANCH_COVERAGE}"

# Keep only the reports; the per-test outputs are large and reproducible.
python3 "${ROOT}/tests/clean_test_output.py" --build "${BUILD}" --remove-unknown

echo "Coverage reports saved to ${REPORT_DIR}"
