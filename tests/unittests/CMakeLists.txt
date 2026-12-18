set(COLVARS_STUBS_DIR ${COLVARS_SOURCE_DIR}/misc_interfaces/stubs/)

add_custom_target(link_files)

foreach(CMD
    colvarvalue_unit3vector
    file_io
    memory_stream
    read_xyz_traj
    parse_error
    fatal_error
    fk_input_errors
    empty_group_ref_positions
    kernel
    reflection
    ui_estimator
    external_param_boundaries
  )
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

# Two copies of the FK bias, with k-d trees from 32 kernels up and without them
foreach(FK_COPY tree scan)
  add_library(fk_kdtree_${FK_COPY} OBJECT fk_kdtree_run.cpp)
  target_include_directories(fk_kdtree_${FK_COPY} PRIVATE ${COLVARS_SOURCE_DIR}/src ${COLVARS_STUBS_DIR})
  target_link_libraries(fk_kdtree_${FK_COPY} PRIVATE colvars)
  target_compile_definitions(fk_kdtree_${FK_COPY} PRIVATE
    colvarbias_fk=colvarbias_fk_${FK_COPY} FK_RUN=fk_run_${FK_COPY})
  if(COLVARS_LEPTON)
    # The colvar class has members that depend on LEPTON: use the same layout as the library
    target_compile_definitions(fk_kdtree_${FK_COPY} PRIVATE LEPTON
      $<$<CXX_COMPILER_ID:MSVC>:LEPTON_USE_STATIC_LIBRARIES>)
    target_include_directories(fk_kdtree_${FK_COPY} PRIVATE ${LEPTON_DIR}/include)
  endif()
endforeach()
target_compile_definitions(fk_kdtree_tree PRIVATE FK_KDTREE_MIN_KERNELS=32)
target_compile_definitions(fk_kdtree_scan PRIVATE FK_KDTREE_MIN_KERNELS=1000000000)
add_executable(fk_kdtree fk_kdtree.cpp $<TARGET_OBJECTS:fk_kdtree_tree> $<TARGET_OBJECTS:fk_kdtree_scan>)
target_link_libraries(fk_kdtree PRIVATE colvars colvars_stubs)
add_test(NAME fk_kdtree COMMAND fk_kdtree)

if(COLVARS_TCL)
  add_executable(embedded_tcl embedded_tcl.cpp)
  target_link_libraries(embedded_tcl PRIVATE colvars)
  target_include_directories(embedded_tcl PRIVATE ${COLVARS_SOURCE_DIR}/src)
  add_test(NAME embedded_tcl COMMAND embedded_tcl)
endif()

add_custom_command(
        TARGET link_files POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E create_symlink
                ${CMAKE_CURRENT_SOURCE_DIR}/index.ndx
                ${CMAKE_CURRENT_BINARY_DIR}/index.ndx
        COMMAND ${CMAKE_COMMAND} -E create_symlink
                ${CMAKE_CURRENT_SOURCE_DIR}/test.in
                ${CMAKE_CURRENT_BINARY_DIR}/test.in
        COMMAND ${CMAKE_COMMAND} -E create_symlink
                ${CMAKE_CURRENT_SOURCE_DIR}/da-traj.xyz
                ${CMAKE_CURRENT_BINARY_DIR}/da-traj.xyz
        COMMAND ${CMAKE_COMMAND} -E create_symlink
                ${CMAKE_CURRENT_SOURCE_DIR}/test_error.in
                ${CMAKE_CURRENT_BINARY_DIR}/test_error.in)
