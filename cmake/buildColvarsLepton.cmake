# OpenMM commit providing Lepton when COLVARS_LEPTON_FETCH is ON; keep in sync
# with OPENMM_COMMIT in .github/workflows/colvars-wheels.yml
set(COLVARS_LEPTON_OPENMM_COMMIT ba0aa236ac4d07241382869604c4d2ea58c4f3f5)
set(COLVARS_LEPTON_OPENMM_SHA256 bf40b20bdf5cbc6c359970e742bea5515f0a9a265ce9748b1d744796a540a8d1)

if(COLVARS_LEPTON AND COLVARS_LEPTON_FETCH AND (NOT EXISTS ${LEPTON_DIR}))
  if(CMAKE_VERSION VERSION_LESS 3.18)
    message(FATAL_ERROR "COLVARS_LEPTON_FETCH requires CMake 3.18 or later")
  endif()
  set(OPENMM_SOURCE_DIR ${CMAKE_BINARY_DIR}/_deps/openmm-${COLVARS_LEPTON_OPENMM_COMMIT})
  if(NOT EXISTS ${OPENMM_SOURCE_DIR}/libraries/lepton)
    message(STATUS "Downloading Lepton from OpenMM commit ${COLVARS_LEPTON_OPENMM_COMMIT}")
    set(OPENMM_ARCHIVE ${CMAKE_BINARY_DIR}/_deps/openmm-${COLVARS_LEPTON_OPENMM_COMMIT}.tar.gz)
    file(DOWNLOAD
      https://github.com/openmm/openmm/archive/${COLVARS_LEPTON_OPENMM_COMMIT}.tar.gz
      ${OPENMM_ARCHIVE}
      EXPECTED_HASH SHA256=${COLVARS_LEPTON_OPENMM_SHA256}
      STATUS OPENMM_DOWNLOAD_STATUS)
    list(GET OPENMM_DOWNLOAD_STATUS 0 OPENMM_DOWNLOAD_ERROR)
    if(OPENMM_DOWNLOAD_ERROR)
      message(FATAL_ERROR "Failed to download OpenMM sources for Lepton: ${OPENMM_DOWNLOAD_STATUS}")
    endif()
    # Only the Lepton sources are needed
    file(ARCHIVE_EXTRACT INPUT ${OPENMM_ARCHIVE} DESTINATION ${CMAKE_BINARY_DIR}/_deps
      PATTERNS openmm-${COLVARS_LEPTON_OPENMM_COMMIT}/libraries/lepton)
    file(REMOVE ${OPENMM_ARCHIVE})
  endif()
  set(LEPTON_DIR ${OPENMM_SOURCE_DIR}/libraries/lepton)
endif()

if(COLVARS_LEPTON)

  if(NOT EXISTS ${LEPTON_DIR})
    message(FATAL_ERROR "With -DCOLVARS_LEPTON=ON, the lepton folder must be copied into ${COLVARS_SOURCE_DIR} or provided by -DLEPTON_DIR=xxx")
  endif()

  file(GLOB LEPTON_SOURCES ${LEPTON_DIR}/src/[^.]*.cpp)
  add_library(lepton OBJECT ${LEPTON_SOURCES})
  if(CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
    target_compile_options(lepton PRIVATE /DLEPTON_BUILDING_STATIC_LIBRARY /wd4267)
  endif()
  set_property(TARGET lepton PROPERTY POSITION_INDEPENDENT_CODE 1)
  target_include_directories(lepton PRIVATE ${LEPTON_DIR}/include)

  if(CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
    target_compile_options(colvars PRIVATE /DLEPTON /DLEPTON_USE_STATIC_LIBRARIES)
  else()
    target_compile_options(colvars PRIVATE -DLEPTON)
  endif()
  target_include_directories(colvars PRIVATE ${LEPTON_DIR}/include)
  target_link_libraries(colvars PRIVATE lepton)

  # Silence warnings for Lepton
  target_compile_options(lepton PRIVATE $<$<CXX_COMPILER_ID:Clang>:-Wno-tautological-undefined-compare -Wno-unknown-warning-option>)

endif()
