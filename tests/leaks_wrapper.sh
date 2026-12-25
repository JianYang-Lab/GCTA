#!/bin/sh

# Runs one gcta invocation under the macOS leaks tool for tests/run_sanitizer.sh;
# GCTA_LEAKS_BINARY names the unsanitized executable.
#
# leaks -atExit returns 0 for every way the launched program can end when it
# finds no leak, including a non-zero exit or a fatal signal, and prints no
# report at all when the program dies before its at-exit check. The invocation
# therefore runs twice: plainly, which yields the exit status of gcta itself,
# then under leaks, whose exit status is the verdict (0 no leak, 1 leak, above
# 1 a tool error). The summary line is only checked to be there: it proves the
# check ran.
#
# The one excluded allocation belongs to libomp itself. A process that dies
# before its atexit handlers run leaves /tmp/__KMP_REGISTERED_LIB_<pid> behind,
# and the next process that gets that pid makes __kmp_register_library_startup
# register twice: the second round overwrites the file name it formatted first
# without freeing it. __kmp_str_format is libomp's string formatter, on the
# allocation stack of that path and on none of gcta's, which never calls it.
# leaks still counts an excluded allocation in its summary line, prints no
# stack for it and exits 0; K48 in docs/development/known_issues.md has the
# details.

set -u

GCTA="${GCTA_LEAKS_BINARY:?GCTA_LEAKS_BINARY must name the unsanitized gcta}"

"${GCTA}" "$@"
status=$?
if [ "${status}" -ne 0 ]; then
    exit "${status}"
fi

report="$(/usr/bin/leaks -quiet -atExit -exclude __kmp_str_format -- "${GCTA}" "$@" 2>&1)"
status=$?
printf '%s\n' "${report}"
if [ "${status}" -ne 0 ]; then
    echo "gcta-leaks: leaks exited with status ${status} for: ${GCTA} $*" >&2
    exit "${status}"
fi
if printf '%s\n' "${report}" | grep -q ': [0-9][0-9]* leaks* for [0-9][0-9]* total leaked bytes\.'; then
    exit 0
fi
echo "gcta-leaks: leaks printed no result, so gcta ended before its at-exit leak check (fatal signal) or the check did not run; command: ${GCTA} $*" >&2
exit 3
