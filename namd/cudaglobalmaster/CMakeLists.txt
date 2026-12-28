cmake_minimum_required(VERSION 3.21 FATAL_ERROR)
include(CheckIncludeFile)
project(cudaglobalmastercolvars LANGUAGES CXX)

option(NAMD_TCL "If your NAMD is built with TCL, use ON" ON)
option(USE_CUDA "Use the CUDA library (if your want to run NAMD on NVIDIA GPUs)" ON)
option(USE_HIP "Use the HIP library (if your want to run NAMD on AMD GPUs)" OFF)
option(NAMD_NVTX_ENABLED "If your NAMD is built with -DNAMD_NVTX_ENABLED, use ON" OFF)
set(NAMD_DIR "${CMAKE_CURRENT_SOURCE_DIR}/.." CACHE STRING "NAMD source code directory")
set(NAMD_HEADER_DIR "${NAMD_DIR}/src" CACHE STRING "NAMD header directory")
set(CHARM_HEADER_DIR "${NAMD_DIR}/charm/include" CACHE STRING "Charm++ header directory")
set(NAMD_INC_DIR "" CACHE STRING "Directory of the headers that a NAMD build generates from its .ci files (inc in the NAMD build directory)")
set(MOLFILE_PLUGIN_HEADER_DIR "${NAMD_DIR}/plugins/include" CACHE STRING "Molfile plugin header directory")
set(COLVARS_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../src" CACHE STRING "Colvars source code directory")
set(NAMD_TCL_INCLUDE_DIR "${NAMD_DIR}/tcl8.6.13-linux-x86_64-threaded/include" CACHE STRING "TCL header directory")
set(NAMD_LEPTON_DIR "${NAMD_DIR}/lepton" CACHE STRING "Lepton library directory")
set(NAMD_LEPTON_INCLUDE_DIR "${NAMD_LEPTON_DIR}/include" CACHE STRING "Lepton header directory")
set(NAMD_LEPTON_SOURCE_DIR "${NAMD_LEPTON_DIR}/src" CACHE STRING "Lepton source directory")

message(STATUS "NAMD_HEADER_DIR is ${NAMD_HEADER_DIR}")
message(STATUS "CHARM_HEADER_DIR is ${CHARM_HEADER_DIR}")
message(STATUS "NAMD_INC_DIR is ${NAMD_INC_DIR}")
message(STATUS "MOLFILE_PLUGIN_HEADER_DIR is ${MOLFILE_PLUGIN_HEADER_DIR}")
message(STATUS "COLVARS_SOURCE_DIR is ${COLVARS_SOURCE_DIR}")
message(STATUS "NAMD_TCL_INCLUDE_DIR is ${NAMD_TCL_INCLUDE_DIR}")
message(STATUS "NAMD_LEPTON_INCLUDE_DIR is ${NAMD_LEPTON_INCLUDE_DIR}")
message(STATUS "NAMD_LEPTON_SOURCE_DIR is ${NAMD_LEPTON_SOURCE_DIR}")

if(NOT EXISTS ${NAMD_HEADER_DIR})
  message(FATAL_ERROR "The NAMD header directory ${NAMD_HEADER_DIR} does not exist!")
endif()

if(NOT NAMD_INC_DIR)
  message(FATAL_ERROR "NAMD_INC_DIR is not set: set it to the inc directory of a NAMD build, which contains the headers generated from NAMD's .ci files (e.g. Node.decl.h).")
endif()

# Built on its own, this plugin needs an already built NAMD and Charm++. When
# NAMD's CMake build includes it, it may build them too, and orders the build.
if(PROJECT_IS_TOP_LEVEL)
  if(NOT EXISTS "${CHARM_HEADER_DIR}/charm++.h")
    message(FATAL_ERROR "The Charm++ header ${CHARM_HEADER_DIR}/charm++.h does not exist! Set CHARM_HEADER_DIR to the include directory of the Charm++ build used by NAMD (e.g. <charm>/multicore-linux-x86_64/include).")
  endif()
  if(NOT EXISTS "${NAMD_INC_DIR}/Node.decl.h")
    message(FATAL_ERROR "The NAMD header ${NAMD_INC_DIR}/Node.decl.h does not exist! Set NAMD_INC_DIR to the inc directory of a NAMD build.")
  endif()
endif()

if(NOT EXISTS ${MOLFILE_PLUGIN_HEADER_DIR})
  message(FATAL_ERROR "The molfile plugin header directory ${MOLFILE_PLUGIN_HEADER_DIR} does not exist!")
endif()

if(NOT EXISTS ${COLVARS_SOURCE_DIR})
  message(FATAL_ERROR "The Colvars source directory ${COLVARS_SOURCE_DIR} does not exist!")
endif()

if(NOT EXISTS ${NAMD_LEPTON_INCLUDE_DIR})
  message(FATAL_ERROR "The Lepton include directory ${NAMD_LEPTON_INCLUDE_DIR} does not exist!")
endif()

if(NOT EXISTS ${NAMD_LEPTON_SOURCE_DIR})
  message(FATAL_ERROR "The Lepton source directory ${NAMD_LEPTON_SOURCE_DIR} does not exist!")
endif()

if(NOT(USE_CUDA OR USE_HIP))
  message(FATAL_ERROR "This plugin depends on either CUDA or HIP")
endif()

file(GLOB COLVARS_SOURCES ${COLVARS_SOURCE_DIR}/[^.]*.cpp)
file(GLOB LEPTON_SOURCES ${NAMD_LEPTON_SOURCE_DIR}/[^.]*.cpp)

set(COLVARS_CUDA_HEADER ${COLVARS_SOURCE_DIR}/cuda/colvaratoms_kernel.h
                        ${COLVARS_SOURCE_DIR}/cuda/colvar_rotation_derivative_kernel.h
                        ${COLVARS_SOURCE_DIR}/cuda/colvartypes_kernel.h
                        ${COLVARS_SOURCE_DIR}/cuda/colvarcomp_distance_kernel.h
                        ${COLVARS_SOURCE_DIR}/cuda/colvarcomp_coordnums_kernel.h)
set(COLVARS_CUDA_SOURCE ${COLVARS_SOURCE_DIR}/cuda/colvaratoms_kernel.cu
                        ${COLVARS_SOURCE_DIR}/cuda/colvar_rotation_derivative_kernel.cu
                        ${COLVARS_SOURCE_DIR}/cuda/colvartypes_kernel.cu
                        ${COLVARS_SOURCE_DIR}/cuda/colvarcomp_distance_kernel.cu
                        ${COLVARS_SOURCE_DIR}/cuda/colvarcomp_coordnums_kernel.cu)

if(USE_CUDA)
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES native)
  endif()
  find_package(CUDAToolkit)
  include(CheckLanguage)
  check_language(CUDA)
  enable_language(CUDA)
  if(NOT DEFINED CMAKE_CUDA_STANDARD)
    set(CMAKE_CUDA_STANDARD 17)
    set(CMAKE_CUDA_STANDARD_REQUIRED ON)
  endif()
endif()

if(USE_HIP)
  if(NOT DEFINED CMAKE_HIP_ARCHITECTURES)
    set(CMAKE_HIP_ARCHITECTURES native)
  endif()
  find_package(hip)
  include(CheckLanguage)
  check_language(HIP)
  enable_language(HIP)
  if(NOT DEFINED CMAKE_HIP_STANDARD)
    set(CMAKE_HIP_STANDARD 17)
    set(CMAKE_HIP_STANDARD_REQUIRED ON)
  endif()
endif()

if(NAMD_TCL)
  message(STATUS "add -DNAMD_TCL to compiler flags")
  add_definitions(-DCOLVARS_TCL)
  if(NOT EXISTS ${NAMD_TCL_INCLUDE_DIR})
    message(WARNING "-DNAMD_TCL is enabled but TCL headers are not found in ${NAMD_TCL_INCLUDE_DIR}")
    message(WARNING "Trying to find TCL from the system")
    find_package(TCL)
    if(${TCL_FOUND})
      set(NAMD_TCL_INCLUDE_DIR CACHE STRING "${TCL_INCLUDE_PATH}")
    endif()
  endif()
  message(STATUS "TCL headers are found in ${NAMD_TCL_INCLUDE_DIR}")
endif()

if(NAMD_NVTX_ENABLED)
  message(STATUS "add -DNAMD_NVTX_ENABLED and -DCUDAGLOBALMASTERCOLVARS_CUDA_PROFILING to compiler flags")
  add_definitions(-DNAMD_NVTX_ENABLED -DCUDAGLOBALMASTERCOLVARS_CUDA_PROFILING)
endif()

add_definitions(-DNODEGROUP_FORCE_REGISTER -DLEPTON)

if(USE_CUDA)
  add_definitions(-DNAMD_CUDA -DCOLVARS_CUDA)
endif()

if(USE_HIP)
  add_definitions(-DNAMD_HIP -DCOLVARS_HIP)
endif()

add_library(
  cudaglobalmastercolvars SHARED
  colvarproxy_cudaglobalmaster.h
  colvarproxy_cudaglobalmaster.C
  colvarproxy_cudaglobalmaster_kernel.h
  colvarproxy_cudaglobalmaster_kernel.cu
  ${LEPTON_SOURCES}
  ${COLVARS_SOURCES}
  ${COLVARS_CUDA_HEADER}
  ${COLVARS_CUDA_SOURCE})
target_include_directories(cudaglobalmastercolvars
  PUBLIC "${COLVARS_SOURCE_DIR}"
  PUBLIC "${NAMD_HEADER_DIR}"
  PUBLIC "${NAMD_INC_DIR}"
  PUBLIC "${CHARM_HEADER_DIR}"
  PUBLIC "${MOLFILE_PLUGIN_HEADER_DIR}"
  PUBLIC "${NAMD_TCL_INCLUDE_DIR}"
  PUBLIC "${NAMD_LEPTON_INCLUDE_DIR}")
target_compile_options(cudaglobalmastercolvars PRIVATE -Wno-register)

# When included by NAMD's CMake build, wait for the headers in NAMD_INC_DIR,
# which are generated as part of this target
if(TARGET namd_core)
  add_dependencies(cudaglobalmastercolvars namd_core)
endif()

if(USE_CUDA)
  if(CUDAToolkit_VERSION_MAJOR GREATER_EQUAL 10)
    target_link_libraries(cudaglobalmastercolvars CUDA::cudart CUDA::nvtx3)
  else()
    target_link_libraries(cudaglobalmastercolvars CUDA::cudart CUDA::nvToolsExt)
  endif()
  set_property(TARGET cudaglobalmastercolvars PROPERTY LANGUAGE CUDA)
  # set_property(TARGET cudaglobalmastercolvars PROPERTY CUDA_ARCHITECTURES OFF)
endif()

if(USE_HIP)
  # Only hip::host: hip::device adds --offload-arch options from ROCm's
  # GPU_TARGETS (by default the GPUs of the build machine), which would
  # override CMAKE_HIP_ARCHITECTURES. The kernels are compiled as HIP sources,
  # which get CMAKE_HIP_ARCHITECTURES, and the other sources are host code.
  target_link_libraries(cudaglobalmastercolvars hip::host)
  set_property(TARGET cudaglobalmastercolvars PROPERTY LANGUAGE HIP)
  set_source_files_properties(${COLVARS_SOURCES} PROPERTIES LANGUAGE CXX)
  set_source_files_properties(${LEPTON_SOURCES} PROPERTIES LANGUAGE CXX)
  set_source_files_properties(colvarproxy_cudaglobalmaster.C PROPERTIES LANGUAGE CXX)
  set_source_files_properties(colvarproxy_cudaglobalmaster_kernel.cu PROPERTIES LANGUAGE HIP)
  set_source_files_properties(${COLVARS_CUDA_SOURCE} PROPERTIES LANGUAGE HIP)
endif()
