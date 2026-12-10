# Run the test suite on a coverage-instrumented build and generate a report with gcovr.
# Invoked by the "coverage" target: cmake -DBINARY_DIR=... -DSOURCE_DIR=... -DGCOVR=... -P runCoverage.cmake

# gcovr compares resolved paths: resolve symlinks so that the filter matches
get_filename_component(SOURCE_DIR ${SOURCE_DIR} REALPATH)
get_filename_component(BINARY_DIR ${BINARY_DIR} REALPATH)

# Remove counters from previous runs, so that the report reflects only this one
file(GLOB_RECURSE GCDA_FILES ${BINARY_DIR}/*.gcda)
if(GCDA_FILES)
  file(REMOVE ${GCDA_FILES})
endif()

# Keep going if some tests fail: the report is still useful, and the failure is reported at the end
# (gcov locks .gcda files when updating them, so tests may run in parallel)
cmake_host_system_information(RESULT NPROCS QUERY NUMBER_OF_LOGICAL_CORES)
execute_process(
  COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure --parallel ${NPROCS}
  WORKING_DIRECTORY ${BINARY_DIR}
  RESULT_VARIABLE CTEST_RESULT)

set(REPORT_DIR ${BINARY_DIR}/coverage)
file(REMOVE_RECURSE ${REPORT_DIR})
file(MAKE_DIRECTORY ${REPORT_DIR})

execute_process(
  COMMAND ${GCOVR}
    --root ${SOURCE_DIR}
    --object-directory ${BINARY_DIR}
    -j ${NPROCS}
    --filter ${SOURCE_DIR}/src/
    --exclude-unreachable-branches
    --exclude-throw-branches
    --html-details ${REPORT_DIR}/index.html
    --txt ${REPORT_DIR}/summary.txt
    --print-summary
  WORKING_DIRECTORY ${BINARY_DIR}
  RESULT_VARIABLE GCOVR_RESULT)

if(NOT GCOVR_RESULT EQUAL 0)
  message(FATAL_ERROR "gcovr failed")
endif()
message(STATUS "Coverage report: ${REPORT_DIR}/index.html (per-file summary in summary.txt)")

if(NOT CTEST_RESULT EQUAL 0)
  message(FATAL_ERROR "Some tests failed: coverage was collected anyway")
endif()
