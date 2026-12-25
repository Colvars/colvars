# Download the Lepton library from a pinned commit of the OpenMM repository.
#
# Use either from another CMake file (OPENMM_SOURCE_DIR is then set to a subfolder of the build
# folder, unless already defined):
#   include(fetchLepton)
# or as a script:
#   cmake -D OPENMM_SOURCE_DIR=<new folder> -P cmake/fetchLepton.cmake
#
# Lepton will be in ${OPENMM_SOURCE_DIR}/libraries/lepton; nothing is done if that folder exists.

# To update Lepton, replace both values below with the output of:
#   gh api 'repos/openmm/openmm/commits?path=libraries/lepton&per_page=1' --jq '.[0].sha'
#   curl -sL https://github.com/openmm/openmm/archive/<commit>.tar.gz | sha256sum
set(COLVARS_LEPTON_OPENMM_COMMIT ba0aa236ac4d07241382869604c4d2ea58c4f3f5)
set(COLVARS_LEPTON_OPENMM_SHA256 bf40b20bdf5cbc6c359970e742bea5515f0a9a265ce9748b1d744796a540a8d1)

if(CMAKE_VERSION VERSION_LESS 3.18)
  message(FATAL_ERROR "Downloading Lepton requires CMake 3.18 or later")
endif()

if(CMAKE_SCRIPT_MODE_FILE)
  cmake_minimum_required(VERSION 3.18)
endif()

if(NOT OPENMM_SOURCE_DIR)
  if(CMAKE_SCRIPT_MODE_FILE)
    message(FATAL_ERROR "OPENMM_SOURCE_DIR must be defined to download Lepton")
  endif()
  # Use the commit in the name, so that existing builds follow updates of the commit
  set(OPENMM_SOURCE_DIR "${CMAKE_BINARY_DIR}/_deps/openmm-${COLVARS_LEPTON_OPENMM_COMMIT}")
endif()
get_filename_component(OPENMM_SOURCE_DIR "${OPENMM_SOURCE_DIR}" ABSOLUTE)

if(NOT EXISTS "${OPENMM_SOURCE_DIR}/libraries/lepton")

  message(STATUS "Downloading Lepton from OpenMM commit ${COLVARS_LEPTON_OPENMM_COMMIT}")

  # Work in a temporary folder, so that an interrupted extraction is not mistaken for a complete one
  set(OPENMM_TMP_DIR "${OPENMM_SOURCE_DIR}.tmp")
  set(OPENMM_ARCHIVE "${OPENMM_TMP_DIR}/openmm.tar.gz")

  # The checksum is verified below, to always give the same error message
  file(DOWNLOAD
    https://github.com/openmm/openmm/archive/${COLVARS_LEPTON_OPENMM_COMMIT}.tar.gz
    "${OPENMM_ARCHIVE}"
    STATUS OPENMM_DOWNLOAD_STATUS)
  list(GET OPENMM_DOWNLOAD_STATUS 0 OPENMM_DOWNLOAD_ERROR)
  if(NOT OPENMM_DOWNLOAD_ERROR)
    file(SHA256 "${OPENMM_ARCHIVE}" OPENMM_ARCHIVE_SHA256)
    if(NOT OPENMM_ARCHIVE_SHA256 STREQUAL COLVARS_LEPTON_OPENMM_SHA256)
      set(OPENMM_DOWNLOAD_ERROR 1)
      set(OPENMM_DOWNLOAD_STATUS "unexpected SHA256 checksum ${OPENMM_ARCHIVE_SHA256}")
    endif()
  endif()
  if(OPENMM_DOWNLOAD_ERROR)
    file(REMOVE_RECURSE "${OPENMM_TMP_DIR}")
    message(FATAL_ERROR "Failed to download Lepton from the OpenMM repository: ${OPENMM_DOWNLOAD_STATUS}\n"
      "If this is due to a missing SSL certificate, provide it with -D CMAKE_TLS_CAINFO=<file>. "
      "Otherwise, download https://github.com/openmm/openmm manually and use its libraries/lepton folder "
      "(for the Colvars library, with -D LEPTON_DIR=<folder>).")
  endif()

  # Only the Lepton sources are needed (the pattern includes the contents of the folder)
  file(ARCHIVE_EXTRACT INPUT "${OPENMM_ARCHIVE}" DESTINATION "${OPENMM_TMP_DIR}"
    PATTERNS openmm-${COLVARS_LEPTON_OPENMM_COMMIT}/libraries/lepton)
  file(RENAME "${OPENMM_TMP_DIR}/openmm-${COLVARS_LEPTON_OPENMM_COMMIT}" "${OPENMM_SOURCE_DIR}")
  file(REMOVE_RECURSE "${OPENMM_TMP_DIR}")

endif()
