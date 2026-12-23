# Colvars Dashboard - the optional compiled backend (see cvdash_native.cpp).
#   cmake -S native -B native/build -DCMAKE_BUILD_TYPE=Release
#   cmake --build native/build
# writes native/cvdash_native-<os>-<machine>.<ext>, which the
# dashboard loads when it is there (cvdash info: native 1). Tcl 8.6 headers
# and its stubs library are needed (TCL_INCLUDE_PATH, TCL_STUB_LIBRARY, or
# found: Homebrew's tcl-tk@8, the system's tcl8.6-dev).
cmake_minimum_required(VERSION 3.12)
project(cvdash_native LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

file(GLOB _brew_tcl LIST_DIRECTORIES true /opt/homebrew/Cellar/tcl-tk@8/* /usr/local/Cellar/tcl-tk@8/*)
find_path(TCL_INCLUDE_PATH tcl.h
    HINTS ${_brew_tcl}
    PATH_SUFFIXES include/tcl-tk include include/tcl8.6 tcl8.6)
find_library(TCL_STUB_LIBRARY NAMES tclstub8.6 tclstub
    HINTS ${_brew_tcl}
    PATH_SUFFIXES lib lib/tcl8.6)
if(NOT TCL_INCLUDE_PATH OR NOT TCL_STUB_LIBRARY)
    message(FATAL_ERROR "Tcl 8.6 headers and stubs library not found: set TCL_INCLUDE_PATH and TCL_STUB_LIBRARY")
endif()

add_library(cvdash_native MODULE cvdash_native.cpp)
target_include_directories(cvdash_native PRIVATE ${TCL_INCLUDE_PATH})
target_compile_definitions(cvdash_native PRIVATE USE_TCL_STUBS)
# (no fused multiply-adds: the rounding of the Tcl code; no fast math)
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    target_compile_options(cvdash_native PRIVATE -ffp-contract=off)
endif()
target_link_libraries(cvdash_native PRIVATE ${TCL_STUB_LIBRARY})

# the name the dashboard looks for: $tcl_platform(os)-$tcl_platform(machine),
# without spaces
if(NOT CVDASH_PLATFORM)
    if(WIN32)
        set(CVDASH_PLATFORM "WindowsNT-amd64")
    else()
        set(CVDASH_PLATFORM "${CMAKE_SYSTEM_NAME}-${CMAKE_SYSTEM_PROCESSOR}")
    endif()
endif()
if(APPLE)
    set(_ext ".dylib")
elseif(WIN32)
    set(_ext ".dll")
else()
    set(_ext ".so")
endif()
set_target_properties(cvdash_native PROPERTIES
    PREFIX ""
    OUTPUT_NAME "cvdash_native-${CVDASH_PLATFORM}"
    SUFFIX "${_ext}"
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
message(STATUS "cvdash_native: ${CMAKE_CURRENT_SOURCE_DIR}/cvdash_native-${CVDASH_PLATFORM}${_ext}")
