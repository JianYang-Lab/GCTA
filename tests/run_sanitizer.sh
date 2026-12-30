#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# An absolute path, made without realpath: the default names a directory that
# does not exist before the first run, and realpath fails on a missing path.
BUILD="${1:-${ROOT}/build/Sanitizer}"
case "${BUILD}" in
    /*) ;;
    *) BUILD="${PWD}/${BUILD}" ;;
esac
JOBS="${JOBS:-4}"

# A gate run that believes it is comparing against the pinned reference must
# fail loudly instead of falling back to typed-only SKIP notices.
if [[ "${GCTA_REQUIRE_REFERENCE:-OFF}" == "ON" || "${GCTA_REQUIRE_REFERENCE:-OFF}" == "1" ]]; then
    if [[ -z "${GCTA_LEGACY_REFERENCE:-}" ]]; then
        echo "GCTA_REQUIRE_REFERENCE=${GCTA_REQUIRE_REFERENCE} requires GCTA_LEGACY_REFERENCE" >&2
        exit 1
    fi
fi
if [[ -n "${GCTA_LEGACY_REFERENCE:-}" && ! -x "${GCTA_LEGACY_REFERENCE}" ]]; then
    echo "GCTA_LEGACY_REFERENCE is not an executable file: ${GCTA_LEGACY_REFERENCE}" >&2
    exit 1
fi

# async.buffer probes impossible allocation sizes and expects the constructor
# to report failure; let the allocator return null instead of having ASan abort
# before the probe can observe it.
export ASAN_OPTIONS="detect_leaks=0:abort_on_error=1:allocator_may_return_null=1"
if [[ "$(uname -s)" == "Darwin" ]]; then
    # Apple Clang links the executable against its sanitizer runtime, which
    # dyld loads by itself, so there is nothing to preload and the LD_PRELOAD
    # assignments below stay empty.
    ASAN_LIBRARY=""
    # Apple's runtime aborts on detect_leaks=1 ("detect_leaks is not supported
    # on this platform") and ships no LeakSanitizer, so the scenarios below get
    # their leak check from the macOS leaks tool instead (see the LSan step).
    DETECT_LEAKS=0
else
    # ASan aborts when its runtime is not first in the preload list. Configure
    # with it exported so tests that capture LD_PRELOAD append their own
    # libraries after it; keep it out of the build tools, whose leak reports
    # would fail the build.
    ASAN_LIBRARY="$(gcc -print-file-name=libasan.so.8)"
    if [[ ! -e "${ASAN_LIBRARY}" ]]; then
        ASAN_LIBRARY="$(gcc -print-file-name=libasan.so)"
    fi
    DETECT_LEAKS=1
fi
export LD_PRELOAD="${ASAN_LIBRARY}"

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
# ASan cannot see already-erased vector slots that remain inside capacity.
# Enable libstdc++ container assertions so the fixed-correlation reduction is
# checked at its real bounds.
# Compose the caller's CXXFLAGS instead of replacing it: a command-line
# -DCMAKE_CXX_FLAGS discards CMake's initialisation from the environment.
# Appending the define last keeps it effective if the caller set it too.
CXXFLAGS_CMAKE="${CXXFLAGS:-}"
CMAKE_ARGS+=("-DCMAKE_CXX_FLAGS=${CXXFLAGS_CMAKE:+${CXXFLAGS_CMAKE} }-D_GLIBCXX_ASSERTIONS")

# Sanitizer builds emit large temporary assembly files that can exhaust a small
# or quota-limited /tmp tmpfs; keep them beside the build tree unless the
# caller selected TMPDIR explicitly.
SANITIZER_TMPDIR=""
if [[ -z "${TMPDIR:-}" ]]; then
    mkdir -p "$(dirname "${BUILD}")"
    SANITIZER_TMPDIR="$(mktemp -d "$(dirname "${BUILD}")/.gcta-sanitizer-tmp.XXXXXX")"
    export TMPDIR="${SANITIZER_TMPDIR}"
    trap 'rm -rf "${SANITIZER_TMPDIR}"' EXIT
fi

if [[ -n "${1:-}" ]]; then
    cmake -S "${ROOT}" -B "${BUILD}" -G Ninja \
        -DCMAKE_BUILD_TYPE=RelWithDebInfo \
        -DGCTA_SANITIZE=address,undefined \
        "${CMAKE_ARGS[@]}"
else
    # Default directory: configure through the sanitizer preset so the script
    # cannot drift from the manual preset configuration. The script may be
    # invoked from anywhere, so run it from the source root.
    cmake -E chdir "${ROOT}" cmake --preset sanitizer "${CMAKE_ARGS[@]}"
fi
unset LD_PRELOAD
cmake --build "${BUILD}" -j "${JOBS}"

export LD_PRELOAD="${ASAN_LIBRARY}"
export UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1"
ctest --test-dir "${BUILD}" --output-on-failure --no-tests=error -j "${JOBS}" -L integration

# Every unit test except the documented ASan exceptions must stay
# bounds-checked; running only bgen.payload would hide regressions in the rest
# of the label. analysis.cojo is the documented sanitizer exception, and
# infra.memory_info.linux asserts positive VmSize/VmPeak counters, which ASan's
# shadow mapping pushes past the 2 TB parser limit in src/infra/memory_info.cpp.
# infra.memory_info.macos asserts a positive virtual size too, which ASan's
# shadow mapping pushes past the int KiB range of get_v_mem_kb() in
# src/infra/os/macos/memory_info.cpp, where the range guard returns -1.
ctest --test-dir "${BUILD}" --output-on-failure --no-tests=error -j "${JOBS}" \
    -L unit -E '^(analysis\.cojo|infra\.memory_info\.(linux|macos))$'

# LSan cannot run through ctest because the test environment rewrites LD_PRELOAD,
# so drive the leak-sensitive scenarios through a wrapper that sets it directly.
unset LD_PRELOAD
LSAN_WORK="${BUILD}/output/lsan"
mkdir -p "${LSAN_WORK}"

if [[ "${DETECT_LEAKS}" == "1" ]]; then
    LSAN_WRAPPER="${BUILD}/gcta-lsan"
    cat > "${LSAN_WRAPPER}" <<EOF
#!/bin/sh
LD_PRELOAD="${ASAN_LIBRARY}" ASAN_OPTIONS="detect_leaks=${DETECT_LEAKS}:abort_on_error=1:allocator_may_return_null=1" exec "${BUILD}/gcta" "\$@"
EOF
    chmod +x "${LSAN_WRAPPER}"
    echo "Running LSan on non-PGEN workflows, including BED genotype loading; the known PgenReader leak is not suppressed."
else
    # Apple Clang's runtime has no LeakSanitizer and the macOS leaks tool cannot
    # inspect an ASan process, so the same scenarios run against an unsanitized
    # build of the same sources. Its directory sits beside the sanitizer build
    # and is reused between runs; only gcta is built.
    LEAKS_BUILD="${BUILD%/}-leaks"
    cmake -S "${ROOT}" -B "${LEAKS_BUILD}" -G Ninja \
        -DCMAKE_BUILD_TYPE=RelWithDebInfo -DGCTA_SANITIZE= "${CMAKE_ARGS[@]}"
    cmake --build "${LEAKS_BUILD}" -j "${JOBS}" --target gcta
    export GCTA_LEAKS_BINARY="${LEAKS_BUILD}/gcta"
    LSAN_WRAPPER="${ROOT}/tests/leaks_wrapper.sh"
    echo "Running the macOS leaks tool on non-PGEN workflows, including BED genotype loading; the only excluded allocation is libomp's own registration retry (K48 in docs/development/known_issues.md)."
fi
# Run the drivers under the interpreter CMake selected for the tests, as ctest
# does: the system python3 on macOS is 3.9, too old for the strict= keyword
# the drivers use.
PYTHON="$(sed -n 's/^_*Python3_EXECUTABLE:[A-Z]*=//p' "${BUILD}/CMakeCache.txt" | head -n 1)"
if [[ ! -x "${PYTHON}" ]]; then
    echo "Cannot read Python3_EXECUTABLE from ${BUILD}/CMakeCache.txt" >&2
    exit 1
fi
# Leak-driver runs do not pass --reference; each driver still defaults
# --reference to GCTA_LEGACY_REFERENCE when that variable is set in the
# environment, and otherwise runs the typed side only (explicit SKIP notices).
"${PYTHON}" "${ROOT}/tests/regression/test_new_ld_cli.py" \
    --gcta "${LSAN_WRAPPER}" --data "${ROOT}/tests/data" \
    --work "${LSAN_WORK}/ld" --scenario artifacts
"${PYTHON}" "${ROOT}/tests/regression/test_acat.py" \
    --gcta "${LSAN_WRAPPER}" --data "${ROOT}/tests/data" \
    --work "${LSAN_WORK}/acat" --scenario output
# BED-only GRM and REML paths: these scenarios do not open a PGEN file, so any
# leak report belongs to the workflow under test rather than to the known
# PgenReader leak.
"${PYTHON}" "${ROOT}/tests/regression/test_new_grm_cli.py" \
    --gcta "${LSAN_WRAPPER}" --data "${ROOT}/tests/data" \
    --work "${LSAN_WORK}/grm" --scenario artifacts
"${PYTHON}" "${ROOT}/tests/regression/test_new_reml_cli.py" \
    --gcta "${LSAN_WRAPPER}" --data "${ROOT}/tests/data" \
    --work "${LSAN_WORK}/reml" --scenario univariate
# fastGWA stays out of the LSan set: every BED fastGWA run reports the deferred
# PgenReader::Load 64-byte leak (K14 in docs/development/known_issues.md), which
# must not be suppressed. GRM and REML still exercise the BED reader here.

# Keep the outputs of failed tests only; everything else is reproducible.
python3 "${ROOT}/tests/clean_test_output.py" --build "${BUILD}" --remove-unknown
rm -rf "${LSAN_WORK}"
