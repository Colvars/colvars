# Tests of the comparison tool cvcompare. Usage:
# cmake -DCVCOMPARE=<path to cvcompare> -DWORK_DIR=<directory for test files> -P test_cvcompare.cmake

file(MAKE_DIRECTORY ${WORK_DIR})
set(REF ${WORK_DIR}/reference.txt)
set(TEST ${WORK_DIR}/test.txt)

# Compare the current files, and check the exit status and (optionally) that the output matches a regex
function(check_files NAME EXPECTED_STATUS EXPECTED_OUTPUT)
  execute_process(COMMAND ${CVCOMPARE} ${ARGN} ${REF} ${TEST}
    RESULT_VARIABLE STATUS OUTPUT_VARIABLE OUTPUT ERROR_VARIABLE OUTPUT)
  if(NOT "${STATUS}" STREQUAL "${EXPECTED_STATUS}")
    message(SEND_ERROR "${NAME}: exit status ${STATUS} instead of ${EXPECTED_STATUS}\n${OUTPUT}")
  elseif(NOT "${OUTPUT}" MATCHES "${EXPECTED_OUTPUT}")
    message(SEND_ERROR "${NAME}: output does not match \"${EXPECTED_OUTPUT}\"\n${OUTPUT}")
  else()
    message(STATUS "${NAME}: passed")
  endif()
endfunction()

function(check NAME EXPECTED_STATUS EXPECTED_OUTPUT REF_TEXT TEST_TEXT)
  file(WRITE ${REF} "${REF_TEXT}")
  file(WRITE ${TEST} "${TEST_TEXT}")
  check_files("${NAME}" ${EXPECTED_STATUS} "${EXPECTED_OUTPUT}" ${ARGN})
endfunction()

# Files that match
check("identical" 0 "^$" "# step x\n 10 1.5e+00\n" "# step x\n 10 1.5e+00\n")
check("within relative tolerance" 0 "^$" "1.0000000e+03\n" "1.0000005e+03\n")
check("within absolute tolerance" 0 "^$" "1.0e-15\n" "-3.0e-14\n")
check("vector spacing" 0 "^$" "( 1.0 , 2.0 )\n" "(  1.0,2.0)\n")
check("line endings" 0 "^$" "a 1.0\n" "a 1.0\r\n")
check("line breaks" 0 "^$" "grid {\n 1.0\n}\n" "grid\n{ 1.0 }\n\n")
check("equal integers" 0 "^$" "10 0\n" "+010 -0\n")
# Integer larger than any double
set(DIGITS "")
foreach(I RANGE 1 40)
  string(APPEND DIGITS "1234567890")
endforeach()
check("very long integer" 0 "^$" "${DIGITS}\n" "+0${DIGITS}\n")
check("custom tolerances" 0 "^$" "1.0 0.0\n" "1.01 0.001\n" -r 0.1 -a 0.01)
check("absolute tolerance only" 1 "" "1000.0\n" "1000.00001\n" -r 0 -a 5e-6)

# Files that do not match
check("out of tolerance" 1 "line 2, column 4 .*relative 1e-05" "1.0\n10 1.00000e+00\n" "1.0\n10 1.00001e+00\n")
check("sign" 1 "" "1.0\n" "-1.0\n")
check("integer" 1 "line 1, column 1 " "10000000 1.0\n" "10000001 1.0\n")
check("long integer" 1 "" "100000000000000000001\n" "100000000000000000002\n")
check("very long different integer" 1 "" "${DIGITS}1\n" "${DIGITS}2\n")
check("very long integer and real" 1 "" "${DIGITS}\n" "1.0\n")
check("overflow" 1 "" "1.3e308\n" "-1.3e308\n" -r 1.5)
check("text" 1 "one -> two" "# one\n" "# two\n")
check("not a number" 1 "" "1.0\n" "nan\n")
check("infinity" 1 "" "1.0\n" "inf\n")
check("vector element" 1 "" "( 1.0 , 2.0 )\n" "( 1.0 , 2.1 )\n")
check("missing value" 1 "different number of tokens: 2 in reference, 1 in test" "1.0 2.0\n" "1.0\n")
check("extra line" 1 "different number of tokens: 1 in reference, 2 in test" "1.0\n" "1.0\n2.0\n")
check("empty test file" 1 "different number of tokens" "1.0\n" "")
check("too many files" 2 "two files are required" "1.0\n" "1.0\n" ${WORK_DIR})
check("limited report" 1 "1 more not shown.*Mismatches: 2 " "1.0 2.0\n" "3.0 4.0\n" -n 1)

# More than 50000 tokens, with a difference in the last one
set(LINES "")
foreach(I RANGE 1 10000)
  string(APPEND LINES "1.0 2.0 3.0 4.0 5.0 6.0\n")
endforeach()
check("long file" 1 "line 10001, " "${LINES}1.0\n" "${LINES}1.1\n")

# Errors
check("invalid tolerance" 2 "requires a non-negative number" "1.0\n" "1.0\n" -r x)
foreach(COUNT x -1 0.5 1e3 99999999999999999999999)
  check("invalid report count ${COUNT}" 2 "requires a non-negative integer" "1.0\n" "1.0\n" -n ${COUNT})
endforeach()
check("unknown option" 2 "unknown option" "1.0\n" "1.0\n" -z)
file(REMOVE ${TEST})
check_files("missing file" 2 "cannot open file")
