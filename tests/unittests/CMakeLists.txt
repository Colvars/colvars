set(COLVARS_STUBS_DIR ${COLVARS_SOURCE_DIR}/misc_interfaces/stubs/)

add_custom_target(link_files)

set(UNIT_TESTS
  colvarvalue_unit3vector
  file_io
  memory_stream
  read_xyz_traj
  parse_error
  fatal_error
  empty_group_ref_positions
  reflection
  ui_estimator
  extended_total_force
  external_param_boundaries
  restraint_init_errors
  step_zero_restart
  scripting_commands
  input_errors_no_crash
  output_prefix
)
if(COLVARS_LEPTON)
  list(APPEND UNIT_TESTS periodic_custom_function)
endif()

foreach(CMD ${UNIT_TESTS})
  add_executable(${CMD} ${CMD}.cpp)
  target_link_libraries(${CMD} PRIVATE colvars)
  target_include_directories(${CMD} PRIVATE ${COLVARS_SOURCE_DIR}/src)
  target_include_directories(${CMD} PRIVATE ${COLVARS_STUBS_DIR})
  target_link_libraries(${CMD} PRIVATE colvars colvars_stubs)
  if(COLVARS_LEPTON)
    # Some classes (e.g. colvar) have members that depend on LEPTON:
    # use the same definition as the library to get the same layout
    target_compile_definitions(${CMD} PRIVATE LEPTON
      $<$<CXX_COMPILER_ID:MSVC>:LEPTON_USE_STATIC_LIBRARIES>)
    target_include_directories(${CMD} PRIVATE ${LEPTON_DIR}/include)
  endif()
  add_test(NAME ${CMD} COMMAND ${CMD})
  add_dependencies(${CMD} link_files)
endforeach()

if(COLVARS_TCL)
  add_executable(embedded_tcl embedded_tcl.cpp)
  target_link_libraries(embedded_tcl PRIVATE colvars)
  target_include_directories(embedded_tcl PRIVATE ${COLVARS_SOURCE_DIR}/src)
  add_test(NAME embedded_tcl COMMAND embedded_tcl)
endif()

if(CMAKE_HOST_SYSTEM_NAME STREQUAL "Windows")
  # Creating symbolic links requires special privileges on Windows
  set(LINK_FILE_COMMAND copy_if_different)
else()
  set(LINK_FILE_COMMAND create_symlink)
endif()

add_custom_command(
        TARGET link_files POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E ${LINK_FILE_COMMAND}
                ${CMAKE_CURRENT_SOURCE_DIR}/index.ndx
                ${CMAKE_CURRENT_BINARY_DIR}/index.ndx
        COMMAND ${CMAKE_COMMAND} -E ${LINK_FILE_COMMAND}
                ${CMAKE_CURRENT_SOURCE_DIR}/test.in
                ${CMAKE_CURRENT_BINARY_DIR}/test.in
        COMMAND ${CMAKE_COMMAND} -E ${LINK_FILE_COMMAND}
                ${CMAKE_CURRENT_SOURCE_DIR}/da-traj.xyz
                ${CMAKE_CURRENT_BINARY_DIR}/da-traj.xyz
        COMMAND ${CMAKE_COMMAND} -E ${LINK_FILE_COMMAND}
                ${CMAKE_CURRENT_SOURCE_DIR}/test_error.in
                ${CMAKE_CURRENT_BINARY_DIR}/test_error.in)
