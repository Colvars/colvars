if(COLVARS_TRAP_FPE)
  add_definitions(-DCOLVARS_TRAP_FPE)
endif()

set(COLVARS_STUBS_DIR ${COLVARS_SOURCE_DIR}/misc_interfaces/stubs/)
add_library(colvars_stubs OBJECT ${COLVARS_STUBS_DIR}/colvarproxy_stub.cpp)
target_include_directories(colvars_stubs PRIVATE ${COLVARS_SOURCE_DIR}/src)


add_executable(run_colvars_test run_colvars_test.cpp)
target_link_libraries(run_colvars_test PRIVATE colvars colvars_stubs)
target_include_directories(run_colvars_test PRIVATE ${COLVARS_SOURCE_DIR}/src)
target_include_directories(run_colvars_test PRIVATE ${COLVARS_STUBS_DIR})

# Build spiff here where get_spiff may not work: Windows has no make or curses, and
# Apple Clang rejects implicit function declarations
set(SPIFF_DIR ${COLVARS_SOURCE_DIR}/devel-tools/spiff)
if((CMAKE_HOST_WIN32 OR CMAKE_HOST_APPLE) AND EXISTS ${SPIFF_DIR})
  enable_language(C)
  file(GLOB SPIFF_SOURCES ${SPIFF_DIR}/*.c)
  add_executable(spiff ${SPIFF_SOURCES})
  set_target_properties(spiff PROPERTIES C_STANDARD 90)
  target_compile_definitions(spiff PRIVATE NOCHATTER _CRT_SECURE_NO_WARNINGS)
  target_compile_options(spiff PRIVATE $<$<NOT:$<C_COMPILER_ID:MSVC>>:-Wno-implicit-function-declaration>)
endif()
