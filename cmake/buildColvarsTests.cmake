if(BUILD_TESTS)

  # Build functional tests' executables
  add_subdirectory(${COLVARS_SOURCE_DIR}/tests/functional tests/functional)

  if(DEFINED CMAKE_SYSTEM_NAME)

    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")

      # Create a separate target for copying test files
      add_custom_target(copy_test_files ALL
        COMMENT "Copying test input files and configurations"
        VERBATIM
      )

      # TODO automate this step and make it OS-portable
      # add_custom_command(TARGET colvars POST_BUILD
      #   COMMAND bash build_tests.sh
      #   ${CMAKE_BINARY_DIR}/tests/functional
      #   WORKING_DIRECTORY ${COLVARS_SOURCE_DIR}/tests)

      # Copy the Colvars configuration files
      file(GLOB TEST_CONFIG_FILES ${COLVARS_SOURCE_DIR}/tests/input_files/*/test.in)
      if(NOT COLVARS_TORCH)
        # TODO create a way to detect test dependencies at some point
        list(REMOVE_ITEM TEST_CONFIG_FILES ${COLVARS_SOURCE_DIR}/tests/input_files/torchann-dihedral_harmonic-fixed/test.in)
      endif()
      if(NOT COLVARS_TCL)
        list(REMOVE_ITEM TEST_CONFIG_FILES ${COLVARS_SOURCE_DIR}/tests/input_files/scripted-tcl/test.in)
      endif()

      foreach(TEST_CONFIG_FILE ${TEST_CONFIG_FILES})
        get_filename_component(TEST_NAME ${TEST_CONFIG_FILE} DIRECTORY)
        get_filename_component(TEST_NAME ${TEST_NAME} NAME)
        # Optional scripting commands to run before reading the configuration
        set(TEST_SETUP_ARGS "")
        if(EXISTS ${COLVARS_SOURCE_DIR}/tests/input_files/${TEST_NAME}/setup_commands)
          set(TEST_SETUP_ARGS --setup_commands ${TEST_NAME}/setup_commands)
        endif()
        add_test(NAME ${TEST_NAME}
          COMMAND run_colvars_test --configuration_file ${TEST_NAME}/test.in --trajectory_file trajectory.xyz --output_prefix "${TEST_NAME}/test_out" --force ${TEST_SETUP_ARGS}
          WORKING_DIRECTORY
          ${CMAKE_CURRENT_BINARY_DIR}/tests/functional)
        add_test(NAME "${TEST_NAME}_spiff"
          COMMAND bash compare_test.sh ${TEST_NAME}
          WORKING_DIRECTORY
          ${CMAKE_CURRENT_BINARY_DIR}/tests/functional)
        add_test(NAME "${TEST_NAME}_trials"
          COMMAND bash compare_trials.sh ${TEST_NAME} test ${TEST_SETUP_ARGS}
          WORKING_DIRECTORY
          ${CMAKE_CURRENT_BINARY_DIR}/tests/functional)
        # Compare outputs only after they are written (also under ctest --parallel);
        # if the run fails, the comparison is skipped instead of using stale outputs
        set_tests_properties(${TEST_NAME} PROPERTIES FIXTURES_SETUP ${TEST_NAME}_output)
        set(TEST_SPIFF_FIXTURES ${TEST_NAME}_output)
        # Optional second run, continuing from the state file of the first one
        if(EXISTS ${COLVARS_SOURCE_DIR}/tests/input_files/${TEST_NAME}/test.restart.in)
          add_test(NAME "${TEST_NAME}_restart"
            COMMAND run_colvars_test --configuration_file ${TEST_NAME}/test.restart.in --trajectory_file trajectory.xyz --output_prefix "${TEST_NAME}/test_out.restart" --force --input_state "${TEST_NAME}/test_out" ${TEST_SETUP_ARGS}
            WORKING_DIRECTORY
            ${CMAKE_CURRENT_BINARY_DIR}/tests/functional)
          set_tests_properties("${TEST_NAME}_restart" PROPERTIES
            FIXTURES_REQUIRED ${TEST_NAME}_output
            FIXTURES_SETUP ${TEST_NAME}_restart_output)
          list(APPEND TEST_SPIFF_FIXTURES ${TEST_NAME}_restart_output)
          add_test(NAME "${TEST_NAME}_restart_trials"
            COMMAND bash compare_trials.sh ${TEST_NAME} test.restart --input_state "${TEST_NAME}/test_out" ${TEST_SETUP_ARGS}
            WORKING_DIRECTORY
            ${CMAKE_CURRENT_BINARY_DIR}/tests/functional)
          set_tests_properties("${TEST_NAME}_restart_trials" PROPERTIES
            FIXTURES_REQUIRED "${TEST_NAME}_output;${TEST_NAME}_restart_output")
        endif()
        set_tests_properties("${TEST_NAME}_spiff" PROPERTIES FIXTURES_REQUIRED "${TEST_SPIFF_FIXTURES}")
        set_tests_properties("${TEST_NAME}_trials" PROPERTIES FIXTURES_REQUIRED ${TEST_NAME}_output)
        if(ADDRESS_SANITIZER)
          # Ignore leaks in third-party libraries (e.g. Tcl)
          set(TEST_RUNS ${TEST_NAME} ${TEST_NAME}_trials)
          if(TEST ${TEST_NAME}_restart)
            list(APPEND TEST_RUNS ${TEST_NAME}_restart ${TEST_NAME}_restart_trials)
          endif()
          set_tests_properties(${TEST_RUNS} PROPERTIES ENVIRONMENT
            "LSAN_OPTIONS=suppressions=${COLVARS_SOURCE_DIR}/tests/lsan_suppressions.txt")
        endif()
      endforeach()

      # Integration of 3D gradient grids by the standalone Poisson integrator (colvartools)
      if(TARGET poisson_integrator)
        foreach(TEST_NAME poisson-3d poisson-3d-weighted)
          set(TEST_ARGS ${TEST_NAME}/gradients.grad --tol 1e-6 --itmax 10000)
          if(TEST_NAME MATCHES "weighted$")
            list(APPEND TEST_ARGS --weighted)
          endif()
          add_test(NAME ${TEST_NAME}
            COMMAND poisson_integrator ${TEST_ARGS}
            WORKING_DIRECTORY
            ${CMAKE_CURRENT_BINARY_DIR}/tests/functional)
          add_test(NAME "${TEST_NAME}_spiff"
            COMMAND bash compare_test.sh ${TEST_NAME}
            WORKING_DIRECTORY
            ${CMAKE_CURRENT_BINARY_DIR}/tests/functional)
          set_tests_properties(${TEST_NAME} PROPERTIES FIXTURES_SETUP ${TEST_NAME}_output)
          set_tests_properties("${TEST_NAME}_spiff" PROPERTIES FIXTURES_REQUIRED ${TEST_NAME}_output)
        endforeach()
      endif()

      # Copy input files (coordinates, index files, etc)
      add_custom_command(TARGET copy_test_files POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_directory
          ${COLVARS_SOURCE_DIR}/tests/input_files
          ${CMAKE_BINARY_DIR}/tests/functional
        COMMENT "Copying test input files"
      )

      # Make the main target depend on the copy target
      add_dependencies(colvars copy_test_files)

    endif()
  endif()
  enable_testing()
endif()

if(BUILD_UNITTESTS)
  # Build unit tests executables
  add_subdirectory(${COLVARS_SOURCE_DIR}/tests/unittests tests/unittests)
endif()
