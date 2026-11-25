#!/bin/bash
# Run the Dashboard tests that do not need VMD (plain Tcl shell)
# Usage: ./run_tests.sh [tclsh executable]
# The transport test also needs python3 (mock server); its curl part is skipped if curl
# is not available.

TCLSH=${1:-tclsh}
cd "$(dirname "$0")" || exit 1

failed=0
for test in test_*.tcl; do
    output=$("${TCLSH}" "${test}" 2>&1)
    status=$?
    if [ ${status} -ne 0 ]; then
        echo "${output}" | grep -v '^ok '
        failed=1
    else
        echo "${output}" | tail -n 1
    fi
done

if [ ${failed} -ne 0 ]; then
    echo "Some tests failed." >&2
fi
exit ${failed}
