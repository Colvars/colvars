# JAX interface: a shared library with the Colvars library, its proxy and the XLA FFI handlers,
# loaded by the Python package in python/colvars_jax
cmake_minimum_required(VERSION 3.18)

project(colvars_jax CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# XLA headers, distributed with jaxlib
if(NOT DEFINED JAXLIB_INCLUDE_DIR)
  find_package(Python REQUIRED COMPONENTS Interpreter)
  execute_process(
    COMMAND ${Python_EXECUTABLE} -c "import jaxlib, os; print(os.path.join(os.path.dirname(jaxlib.__file__), 'include'))"
    OUTPUT_VARIABLE JAXLIB_INCLUDE_DIR
    OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE JAXLIB_RESULT)
  if(NOT JAXLIB_RESULT EQUAL 0)
    message(FATAL_ERROR "jaxlib not found by ${Python_EXECUTABLE}: install it or define JAXLIB_INCLUDE_DIR")
  endif()
endif()

set(BUILD_TOOLS OFF CACHE BOOL "Build standalone tools")
set(BUILD_TESTS OFF CACHE BOOL "Build tests")
# Lepton, for customFunction: downloaded from a pinned OpenMM commit unless LEPTON_DIR gives its sources
set(COLVARS_LEPTON_FETCH ON CACHE BOOL "Download Lepton if LEPTON_DIR does not exist")
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../cmake colvars EXCLUDE_FROM_ALL)

add_library(colvars_jax MODULE src/colvarproxy_jax.cpp src/colvars_jax.cpp)
target_include_directories(colvars_jax PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../src)
target_include_directories(colvars_jax SYSTEM PRIVATE ${JAXLIB_INCLUDE_DIR})
target_compile_options(colvars_jax PRIVATE -Wall -pedantic)
find_package(Threads REQUIRED)
target_link_libraries(colvars_jax PRIVATE colvars Threads::Threads ${CMAKE_DL_LIBS})

install(TARGETS colvars_jax LIBRARY DESTINATION colvars_jax)
