#!/usr/bin/env bash

set -uo pipefail

package_script="${1:?usage: package_dependencies_test.sh <package.sh>}"
work_dir="$(mktemp -d)"
trap 'rm -rf "${work_dir}"' EXIT
failures=0

run_case() {
    local name="$1" output status
    shift
    output="$("$@" 2>&1)"
    status=$?
    if [ "${status}" -eq 0 ]; then
        printf 'PASS %s\n' "${name}"
    else
        printf 'FAIL %s\n%s\n' "${name}" "${output}" >&2
        failures=$((failures + 1))
    fi
}

test_collect_from() (
    set -euo pipefail

    # Source only the production dependency loop and its system-library
    # predicate; replace their collaborators to avoid host-library dependencies.
    source <(sed -n \
        -e '/^is_system_library() {/,/^}/p' \
        -e '/^collect_from() {/,/^}/p' \
        "${package_script}")

    events_file="${work_dir}/collect-events"
    : >"${events_file}"

    needed_sonames() {
        printf '%s\n' \
            ld-linux-x86-64.so.2 \
            libc.so.6 \
            libgcc_s.so.1
    }

    resolve_dependency() {
        # Command substitution runs this collaborator in a subshell, so persist
        # the trace in a file rather than a shell array.
        printf 'resolve %s\n' "$2" >>"${events_file}"
        printf '/bundle/%s\n' "$2"
    }

    register_library() {
        printf 'register %s %s\n' "$1" "$2" >>"${events_file}"
    }

    collect_from /fixture/libstdc++.so.6.0.30

    actual_events="$(cat "${events_file}")"
    expected_events="$(printf '%s\n' \
        'resolve libgcc_s.so.1' \
        'register libgcc_s.so.1 /bundle/libgcc_s.so.1')"
    if [[ "${actual_events}" != "${expected_events}" ]]; then
        printf 'unexpected dependency collection events\nexpected:\n%s\nactual:\n%s\n' \
            "${expected_events}" "${actual_events}" >&2
        return 1
    fi
)

run_openblas_block() (
    set -euo pipefail
    unset OPENBLAS_LIB

    source <(sed -n '/^needed_sonames() {/,/^}/p' "${package_script}")

    step() {
        printf '%s\n' "$*"
    }

    die() {
        printf '%s\n' "$*" >&2
        exit 1
    }

    register_library() {
        printf 'register %s %s\n' "$1" "$2"
    }

    ldconfig() {
        printf '%s\n' "${ldconfig_lines[@]}"
    }

    readelf() {
        local needed_name
        printf ' 0x000000000000000e (SONAME) Library soname: [%s]\n' "${openblas_soname}"
        for needed_name in "${openblas_needed[@]}"; do
            printf ' 0x0000000000000001 (NEEDED) Shared library: [%s]\n' "${needed_name}"
        done
    }

    # Extract the real discovery and validation block without running the rest
    # of the packaging script. All external library metadata comes from mocks.
    source <(sed -n '/^# GCTA loads the OpenBLAS runtime/,/^mapfile -t LIB_NAMES/p' \
        "${package_script}" | sed '$d')
)

check_openblas_registration() {
    local candidate="$1" expected actual
    if ! actual="$(run_openblas_block 2>&1)"; then
        printf 'OpenBLAS discovery failed:\n%s\n' "${actual}" >&2
        return 1
    fi
    expected="$(printf 'Locate OpenBLAS runtime\nregister libopenblaso.so.0 %s' "${candidate}")"
    if [[ "${actual}" != "${expected}" ]]; then
        printf 'unexpected OpenBLAS registration\nexpected:\n%s\nactual:\n%s\n' \
            "${expected}" "${actual}" >&2
        return 1
    fi
}

test_openblas_legacy() (
    set -euo pipefail
    local candidate="${work_dir}/libopenblaso-r0.3.20.so"
    : >"${candidate}"
    local -a ldconfig_lines=("libopenblaso.so.0 (libc6,x86-64) => ${candidate}")
    local openblas_soname=libopenblaso.so.0
    local -a openblas_needed=(libgomp.so.1 libc.so.6)
    check_openblas_registration "${candidate}"
)

test_openblas_generic() (
    set -euo pipefail
    local candidate="${work_dir}/libopenblasp-r0.3.20.so"
    : >"${candidate}"
    local -a ldconfig_lines=("libopenblas.so.0 (libc6,x86-64) => ${candidate}")
    local openblas_soname=libopenblas.so.0
    local -a openblas_needed=(libgomp.so.1 libc.so.6)
    check_openblas_registration "${candidate}"
)

test_openblas_rejects_pthread() (
    set -euo pipefail
    local candidate="${work_dir}/libopenblasp-pthread.so"
    local output status
    : >"${candidate}"
    local -a ldconfig_lines=("libopenblas.so.0 (libc6,x86-64) => ${candidate}")
    local openblas_soname=libopenblas.so.0
    local -a openblas_needed=(libpthread.so.0 libc.so.6)

    set +e
    output="$(run_openblas_block 2>&1)"
    status=$?
    set -e
    if [ "${status}" -eq 0 ] || [[ "${output}" != *libgomp.so.1* || "${output}" != *OpenMP* ]]; then
        printf 'generic OpenBLAS without libgomp was not rejected clearly:\n%s\n' "${output}" >&2
        return 1
    fi
)

test_openblas_ambiguous() (
    set -euo pipefail
    local generic="${work_dir}/libopenblas-generic.so"
    local legacy="${work_dir}/libopenblaso-legacy.so"
    local output status
    : >"${generic}"
    : >"${legacy}"
    local -a ldconfig_lines=(
        "libopenblas.so.0 (libc6,x86-64) => ${generic}"
        "libopenblaso.so.0 (libc6,x86-64) => ${legacy}"
    )
    local openblas_soname=libopenblas.so.0
    local -a openblas_needed=(libgomp.so.1)

    set +e
    output="$(run_openblas_block 2>&1)"
    status=$?
    set -e
    if [ "${status}" -eq 0 ] || [[ "${output}" != *ambiguous* \
        || "${output}" != *"${generic}"* || "${output}" != *"${legacy}"* ]]; then
        printf 'distinct OpenBLAS candidates did not produce the ambiguity error:\n%s\n' "${output}" >&2
        return 1
    fi
)

test_check_ldd_skips_system_libraries() (
    set -euo pipefail
    source <(sed -n \
        -e '/^is_system_library() {/,/^}/p' \
        -e '/^check_ldd() {/,/^}/p' \
        "${package_script}")

    local package_root="${work_dir}/check-ldd"
    local file="${package_root}/libstdc++.so.6"
    mkdir -p "${package_root}"
    : >"${file}"
    : >"${package_root}/libgcc_s.so.1"

    die() {
        printf '%s\n' "$*" >&2
        exit 1
    }

    needed_sonames() {
        printf '%s\n' ld-linux-x86-64.so.2 libc.so.6 libgcc_s.so.1
    }

    ldd() {
        printf '\t/lib64/ld-linux-x86-64.so.2 (0x0000000000000000)\n'
        printf '\tlibc.so.6 => /lib/x86_64-linux-gnu/libc.so.6 (0x0000000000000000)\n'
        printf '\tlibgcc_s.so.1 => %s/libgcc_s.so.1 (0x0000000000000000)\n' "${package_root}"
    }

    env() {
        ldd
    }

    check_ldd "${file}" "${package_root}"
)

run_case collect_from test_collect_from
run_case openblas_legacy test_openblas_legacy
run_case openblas_generic test_openblas_generic
run_case openblas_rejects_pthread test_openblas_rejects_pthread
run_case openblas_ambiguous test_openblas_ambiguous
run_case check_ldd_skips_system_libraries test_check_ldd_skips_system_libraries

exit "${failures}"
