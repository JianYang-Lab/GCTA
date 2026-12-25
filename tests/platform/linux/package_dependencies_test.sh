#!/usr/bin/env bash

set -euo pipefail

package_script="${1:?usage: package_dependencies_test.sh <package.sh>}"

# Source only the production dependency loop and its system-library predicate;
# replace their collaborators so the test needs no host libraries or tools.
source <(sed -n \
    -e '/^is_system_library() {/,/^}/p' \
    -e '/^collect_from() {/,/^}/p' \
    "${package_script}")

events_file="$(mktemp)"
trap 'rm -f "${events_file}"' EXIT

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
expected_events_text="$(printf '%s\n' \
    'resolve libgcc_s.so.1' \
    'register libgcc_s.so.1 /bundle/libgcc_s.so.1')"
if [[ "${actual_events}" != "${expected_events_text}" ]]; then
    printf 'unexpected dependency collection events\nexpected:\n%s\nactual:\n%s\n' \
        "${expected_events_text}" "${actual_events}" >&2
    exit 1
fi

printf '%s\n' "${actual_events}"
