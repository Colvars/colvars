# colvars-run: standalone command-line tool evaluating a Colvars configuration
# over an XYZ trajectory (minimal "stub" proxy, no MD engine)

option(BUILD_CLI "Build the colvars-run standalone executable" OFF)

if(BUILD_CLI)
  add_executable(colvars-run
    ${COLVARS_SOURCE_DIR}/misc_interfaces/standalone/colvars_run.cpp
    ${COLVARS_SOURCE_DIR}/misc_interfaces/stubs/colvarproxy_stub.cpp)
  target_include_directories(colvars-run PRIVATE
    ${COLVARS_SOURCE_DIR}/src
    ${COLVARS_SOURCE_DIR}/misc_interfaces/stubs
    ${COLVARS_SOURCE_DIR}/colvartools) # CLI11.hpp
  target_link_libraries(colvars-run PRIVATE colvars)
  if(COLVARS_LEPTON)
    # Only used to report the feature in --version
    target_compile_definitions(colvars-run PRIVATE LEPTON)
  endif()
  if(COLVARS_OPENMP AND OpenMP_CXX_FOUND)
    target_link_libraries(colvars-run PRIVATE OpenMP::OpenMP_CXX)
  endif()
endif()
