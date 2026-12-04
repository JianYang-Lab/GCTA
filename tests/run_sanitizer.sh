#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD="$(realpath "${1:-${ROOT}/build/Sanitizer}")"
JOBS="${JOBS:-4}"

# ASan aborts when its runtime is not first in the preload list. Configure with
# it exported so tests that capture LD_PRELOAD append their own libraries after
# it; keep it out of the build tools, whose leak reports would fail the build.
ASAN_LIBRARY="$(gcc -print-file-name=libasan.so.8)"
if [[ ! -e "${ASAN_LIBRARY}" ]]; then
    ASAN_LIBRARY="$(gcc -print-file-name=libasan.so)"
fi
export ASAN_OPTIONS="detect_leaks=0:abort_on_error=1"
export LD_PRELOAD="${ASAN_LIBRARY}"

CMAKE_ARGS=()
if [[ -n "${MKL_DIR:-}" ]]; then
    CMAKE_ARGS+=("-DMKL_DIR=${MKL_DIR}")
fi
# ASan cannot see already-erased vector slots that remain inside capacity.
# Enable libstdc++ container assertions so the fixed-correlation reduction is
# checked at its real bounds.
CMAKE_ARGS+=("-DCMAKE_CXX_FLAGS=-D_GLIBCXX_ASSERTIONS")

cmake -S "${ROOT}" -B "${BUILD}" -G Ninja \
    -DCMAKE_BUILD_TYPE=RelWithDebInfo \
    -DGCTA_SANITIZE=address,undefined \
    "${CMAKE_ARGS[@]}"
unset LD_PRELOAD
cmake --build "${BUILD}" -j "${JOBS}"

export LD_PRELOAD="${ASAN_LIBRARY}"
export UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1"
ctest --test-dir "${BUILD}" --output-on-failure -j "${JOBS}" -L integration

# The unit label is not ASan-clean yet (analysis.cojo), but bgen.payload decodes
# heap-allocated BGEN payloads and must stay bounds-checked.
ctest --test-dir "${BUILD}" --output-on-failure -j "${JOBS}" -R '^bgen.payload$'

# LSan cannot run through ctest because the test environment rewrites LD_PRELOAD,
# so drive the leak-sensitive scenarios through a wrapper that sets it directly.
unset LD_PRELOAD
LSAN_WORK="${BUILD}/output/lsan"
mkdir -p "${LSAN_WORK}"
LSAN_WRAPPER="${BUILD}/gcta64-lsan"
cat > "${LSAN_WRAPPER}" <<EOF
#!/bin/sh
LD_PRELOAD="${ASAN_LIBRARY}" ASAN_OPTIONS="detect_leaks=1:abort_on_error=1" exec "${BUILD}/gcta64" "\$@"
EOF
chmod +x "${LSAN_WRAPPER}"

echo "Running LSan on non-PGEN workflows, including BED genotype loading; the known PgenReader leak is not suppressed."
python3 "${ROOT}/tests/regression/test_legacy_commands.py" \
    --gcta "${LSAN_WRAPPER}" --data "${ROOT}/tests/data" \
    --work "${LSAN_WORK}/ld-file" --scenario ld-file
python3 "${ROOT}/tests/regression/test_ld_legacy.py" \
    --gcta "${LSAN_WRAPPER}" --data "${ROOT}/tests/data" \
    --work "${LSAN_WORK}/ld-pruning" --scenario pruning
python3 "${ROOT}/tests/regression/test_acat.py" \
    --gcta "${LSAN_WRAPPER}" --data "${ROOT}/tests/data" \
    --work "${LSAN_WORK}/acat" --scenario output

# Keep the outputs of failed tests only; everything else is reproducible.
python3 "${ROOT}/tests/clean_test_output.py" --build "${BUILD}" --remove-unknown
rm -rf "${LSAN_WORK}"
