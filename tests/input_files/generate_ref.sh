#!/bin/bash
# This script generates reference output for the AutoDiff tests.
# Run from the tests/input_files directory, with the test names as arguments, e.g.:
#   ./generate_ref.sh test1 test2 test3
# Set RUN to use a run_colvars_test binary other than the default build tree's

RUN=${RUN:-~/Projects/colvars/build/tests/functional/run_colvars_test}
TESTS=$*

for TEST in $TESTS
do
    # remove trailing _compare (or _spiff, used formerly) if present (output from ctest)
    TEST=${TEST%_compare}
    TEST=${TEST%_spiff}
    SETUP_ARGS=""
    if [ -f $TEST/setup_commands ] ; then
        SETUP_ARGS="--setup_commands $TEST/setup_commands"
    fi
    $RUN -c $TEST/test.in  -t trajectory.xyz --force -o $TEST/AutoDiff/test_out ${SETUP_ARGS}
    if [ -f $TEST/test.restart.in ] ; then
        # Second run, continuing from the state file of the first one
        $RUN -c $TEST/test.restart.in -t trajectory.xyz --force -o $TEST/AutoDiff/test_out.restart \
             --input_state $TEST/AutoDiff/test_out ${SETUP_ARGS}
    fi
done
