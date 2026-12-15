#------------------------------------------------------------------------------#
# Copyright (c) 2023, Triad National Security, LLC.
# All rights reserved.
#------------------------------------------------------------------------------#

cmake_minimum_required(VERSION 3.23)

#------------------------------------------------------------------------------#
# Module Path
#------------------------------------------------------------------------------#

list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

#------------------------------------------------------------------------------#
# CMake policies.
#------------------------------------------------------------------------------#

cmake_policy(SET CMP0144 NEW) # ``PACKAGE_NAME''_ROOT
if(CMAKE_VERSION VERSION_GREATER_EQUAL "3.30.0")
  # squelch warning in newer CMake versions
  cmake_policy(SET CMP0167 NEW) # FindBoost
endif()

#------------------------------------------------------------------------------#
# Project.
#------------------------------------------------------------------------------#

project(FleCSI-SP LANGUAGES C CXX)
option(BUILD_SHARED_LIBS "Build shared libs" ON)
mark_as_advanced(BUILD_SHARED_LIBS)

set(CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_EXTENSIONS OFF)

set(default_build_type "Debug")
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS
    "Setting build type to '${default_build_type}' as none was specified.")
  set(CMAKE_BUILD_TYPE "${default_build_type}" CACHE
      STRING "Choose the type of build." FORCE)
  # Set the possible values of build type for cmake-gui
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
    "Debug" "Release" "MinSizeRel" "RelWithDebInfo")
endif()

#------------------------------------------------------------------------------#
# FleCSI-SP Version
#------------------------------------------------------------------------------#

include(version)

#------------------------------------------------------------------------------#
# Find the FleCSI package. This must be done early so that the FleCSI cmake
# packages will be available to the project, e.g., 'include(FleCSI/format)'.
#
# CMake documentation for FleCSI client applications is included in the
# FleCSI userguide.
#------------------------------------------------------------------------------#

if(NOT FleCSI_FOUND)
  find_package(FleCSI 2 REQUIRED)
endif()

#------------------------------------------------------------------------------#
# Formatting
#------------------------------------------------------------------------------#

option(ENABLE_FORMAT "Enable format target" OFF)
mark_as_advanced(ENABLE_FORMAT)

if(ENABLE_FORMAT)
  include(FleCSI/format)

  set(CLANG_FORMAT_VERSION "18...<19" CACHE STRING
      "Set the required version (major[.minor[.patch]]) of clang-format")
  mark_as_advanced(CLANG_FORMAT_VERSION)

  flecsi_add_format_target(${PROJECT_NAME} ${PROJECT_SOURCE_DIR} "${CLANG_FORMAT_VERSION}")
endif()

#------------------------------------------------------------------------------#
# Warnings
#------------------------------------------------------------------------------#

option(ENABLE_WARNINGS "Build with warnings" ON)
option(WARNINGS_FATAL "Make all warnings fatal errors" OFF)
mark_as_advanced(WARNINGS_FATAL)

#------------------------------------------------------------------------------#
# Documentation
#------------------------------------------------------------------------------#

set(GITHUB_PAGES_REPO "git@github.com:flecsi-sp/lib.git"
  CACHE STRING "Pages repository for pages branch")
option(ENABLE_DOCUMENTATION "Enable documentation" OFF)
mark_as_advanced(GITHUB_PAGES_REPO)
mark_as_advanced(ENABLE_DOCUMENTATION)

if(ENABLE_DOCUMENTATION)
  include(FleCSI/documentation)

  option(ENABLE_DOXYGEN "Enable Doxygen documentation" ON)
  option(ENABLE_SPHINX  "Enable Sphinx documentation"  ON)
  mark_as_advanced(ENABLE_DOXYGEN)
  mark_as_advanced(ENABLE_SPHINX)

  if(ENABLE_DOXYGEN)
    include(FleCSI/doxygen)

    # Create Doxygen output directory eagerly to avoid race condition.
    file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/doc/api)

    flecsi_add_doxygen_target(user
      CONFIGS
        ${CMAKE_SOURCE_DIR}/doc/doxygen/user.conf.in
        ${CMAKE_SOURCE_DIR}/doc/doxygen/conf.in
    )
  endif()

  if(ENABLE_SPHINX)
    include(FleCSI/sphinx)

    flecsi_add_sphinx_target(main
      CONFIG ${CMAKE_SOURCE_DIR}/doc/sphinx
      OUTPUT ${CMAKE_BINARY_DIR}/doc
    )

    # This is for local install of the documentation. To deploy the
    # documentation to the flecsi website, use the "deploy-documentation"
    # target.
    install(
      DIRECTORY
        ${CMAKE_BINARY_DIR}/doc/
      DESTINATION
        ${CMAKE_INSTALL_PREFIX}/share/doc/FleCSI-SP
      OPTIONAL
    )
  endif()

  if((NOT GITHUB_PAGES_REPO STREQUAL "") AND ENABLE_SPHINX AND ENABLE_DOXYGEN)
    flecsi_add_doc_deployment(deploy-docs GITHUB_PAGES_REPO ${GITHUB_PAGES_REPO})
  endif()
endif()

#------------------------------------------------------------------------------#
# Dependencies
#------------------------------------------------------------------------------#

set(PARMETIS_TEST_RUNS TRUE)
find_package(ParMETIS REQUIRED)

#------------------------------------------------------------------------------#
# FleCSI-SP Library
#------------------------------------------------------------------------------#

option(ENABLE_LIBRARY "Enable build of FleCSI-SP library" ON)
mark_as_advanced(ENABLE_LIBRARY)

if(ENABLE_LIBRARY)
  #----------------------------------------------------------------------------#
  # Define options and includes.
  #----------------------------------------------------------------------------#

  option(ENABLE_X3D "Build with X3D Support" ON)
  option(ENABLE_ZOLTAN "Enable domain decomposition with Zoltan" OFF)

  include(GNUInstallDirs)
  include(FleCSI-SP/exodusii)
  include(FleCSI-SP/vtk)

  #----------------------------------------------------------------------------#
  # Add library.
  #----------------------------------------------------------------------------#

  add_library(FleCSI-SP INTERFACE)
  add_library(FleCSI-SP::FleCSI-SP ALIAS FleCSI-SP)

  target_include_directories(FleCSI-SP
    INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
  )
  target_link_libraries(FleCSI-SP INTERFACE FleCSI::FleCSI)
  target_link_libraries(FleCSI-SP INTERFACE ParMetis::ParMetis)
  if(ENABLE_ZOLTAN)
    find_package(Zoltan REQUIRED)
    target_link_libraries(FleCSI-SP INTERFACE Zoltan::Zoltan)
  endif()

  #----------------------------------------------------------------------------#
  # Add options.
  #----------------------------------------------------------------------------#

  if(ENABLE_EXODUSII)
    flecsi_sp_enable_exodusii(FleCSI-SP)
  endif()
  if(ENABLE_VTK)
    flecsi_sp_enable_vtk(FleCSI-SP)
  endif()

  if(ENABLE_WARNINGS)
    target_compile_options(FleCSI-SP INTERFACE -Wall -Wundef -W -Wvla -Wextra-semi $<$<CXX_COMPILER_ID:Clang>:-fcolor-diagnostics>)
        if(Kokkos_ENABLE_HIP)
      target_compile_options(FleCSI-SP INTERFACE -Wno-unused-command-line-argument)
    endif()
    if(Kokkos_ENABLE_CUDA)
      target_compile_options(FleCSI-SP INTERFACE -Wno-unknown-cuda-version)
    endif()
    if(WARNINGS_FATAL)
      target_compile_options(FleCSI-SP INTERFACE -Werror)
    endif()
  endif()

  #----------------------------------------------------------------------------#
  # Capture enable settings.
  #----------------------------------------------------------------------------#

  get_cmake_property(_variableNames VARIABLES)
  string (REGEX MATCHALL "(^|;)ENABLE_[A-Za-z0-9_]*"
    _matchedVars "${_variableNames}")

  foreach(_variableName ${_matchedVars})
    set(FLECSI_SP_${_variableName} ${${_variableName}})
    set(FleCSI_SP_${_variableName} ${${_variableName}})
  endforeach()

  #----------------------------------------------------------------------------#
  # Configure header.
  #----------------------------------------------------------------------------#

  configure_file(${PROJECT_SOURCE_DIR}/flsp/config.hh.in
    ${CMAKE_BINARY_DIR}/flsp/config.hh @ONLY )
    
  install(
    FILES ${CMAKE_BINARY_DIR}/flsp/config.hh
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/flsp
  )

  #------------------------------------------------------------------------------#
  # Extract all project options so they can be exported to the
  # FleCSI-SPConfig.cmake file.
  #------------------------------------------------------------------------------#

  get_cmake_property(_variableNames VARIABLES)
  string (REGEX MATCHALL "(^|;)FLECSI_SP_[A-Za-z0-9_]*"
    _matchedVars "${_variableNames}")

  foreach(_variableName ${_matchedVars})
    string(REGEX REPLACE "FLSP" "FleCSI-SP" _tmpvariableName ${_variableName})
    set(FLECSI_SP_CONFIG_CODE
      "${FLECSI_SP_CONFIG_CODE}\nset(${_tmpvariableName} \"${${_variableName}}\")")
  endforeach()

  configure_file(${PROJECT_SOURCE_DIR}/cmake/FleCSI-SP/FleCSI-SPConfig.cmake.in
    ${CMAKE_BINARY_DIR}${CMAKE_FILES_DIRECTORY}/FleCSI-SPConfig.cmake @ONLY)
  
  install(
    FILES ${CMAKE_BINARY_DIR}${CMAKE_FILES_DIRECTORY}/FleCSI-SPConfig.cmake
          ${PROJECT_SOURCE_DIR}/cmake/FleCSI-SP/vtk.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/FleCSI-SP
  )

  if(ENABLE_EXODUSII)
    install(FILES ${PROJECT_SOURCE_DIR}/cmake/FindEXODUSII.cmake DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake)
  endif()

  install(FILES ${PROJECT_SOURCE_DIR}/cmake/FindParMETIS.cmake ${PROJECT_SOURCE_DIR}/cmake/FindMETIS.cmake DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake)
  install(FILES ${PROJECT_SOURCE_DIR}/cmake/FindZoltan.cmake DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake)

  #----------------------------------------------------------------------------#
  # Unit Tests
  #----------------------------------------------------------------------------#

  include(FleCSI/unit)

  option(ENABLE_UNIT_TESTS "Enable unit testing" OFF)
  mark_as_advanced(ENABLE_UNIT_TESTS)

  if(ENABLE_UNIT_TESTS)
    set(FLSP_DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/data)
    flecsi_enable_testing()
  endif()

  function(flsp_add_unit name)
    flecsi_add_test(${name} ${ARGN})
    if(TARGET ${name})
      target_link_libraries(${name} PUBLIC FleCSI-SP::FleCSI-SP)
    endif()
  endfunction()

  #----------------------------------------------------------------------------#
  # FleCSI-SP library sources.
  #----------------------------------------------------------------------------#

  add_subdirectory(flsp)

  #----------------------------------------------------------------------------#
  # Install
  #----------------------------------------------------------------------------#
  install(TARGETS FleCSI-SP
    EXPORT
      FleCSI-SPTargets
    DESTINATION
      ${CMAKE_INSTALL_LIBDIR}
    FILE_SET public_headers DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/flsp
  )

  install(EXPORT FleCSI-SPTargets
    FILE
    FleCSI-SPTargets.cmake
    NAMESPACE
      FleCSI-SP::
    DESTINATION
      ${CMAKE_INSTALL_LIBDIR}/cmake/FleCSI-SP
  )

  #----------------------------------------------------------------------------#
  # Version
  #----------------------------------------------------------------------------#
  set_target_properties(FleCSI-SP
    PROPERTIES
      VERSION ${FleCSI_SP_VERSION}
  )

  include(CMakePackageConfigHelpers)
  write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/FleCSI-SPConfigVersion.cmake
    VERSION ${FleCSI_SP_VERSION}
    COMPATIBILITY AnyNewerVersion
  )
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/FleCSI-SPConfigVersion.cmake
    DESTINATION
      ${CMAKE_INSTALL_LIBDIR}/cmake/FleCSI-SP
  )
endif()

#------------------------------------------------------------------------------#
# Output configuration summary.
#------------------------------------------------------------------------------#

include(FleCSI/summary)

flecsi_summary_header()
flecsi_summary_info("FleCSI-SP Version" "${FleCSI_SP_VERSION_BRIEF}" FALSE)

string(APPEND _summary "\n")

if(FleCSI_SP_REPO_STATE)
  flecsi_summary_info("Repository state" "${FleCSI_SP_REPO_STATE}" FALSE)
endif()

string(APPEND _summary "\n")

if(NOT ENABLE_SANITY_BUILD)
  flecsi_summary_info("CMAKE_BUILD_TYPE" "${CMAKE_BUILD_TYPE}" TRUE)
  flecsi_summary_info("CMAKE_INSTALL_PREFIX" "${CMAKE_INSTALL_PREFIX}" TRUE)
  string(APPEND _summary "\n")
  flecsi_summary_info("CMAKE_CXX_COMPILER" "${CMAKE_CXX_COMPILER}" TRUE)
  flecsi_summary_info("CMAKE_CXX_COMPILER_VERSION"
    "${CMAKE_CXX_COMPILER_VERSION}" TRUE)
  flecsi_summary_info("CMAKE_CXX_FLAGS" "${CMAKE_CXX_FLAGS}" TRUE)
  flecsi_summary_info("CMAKE_C_COMPILER" "${CMAKE_C_COMPILER}" TRUE)
  flecsi_summary_info("CMAKE_C_COMPILER_VERSION" "${CMAKE_C_COMPILER_VERSION}" TRUE)
  flecsi_summary_info("CMAKE_C_FLAGS" "${CMAKE_C_FLAGS}" TRUE)

  string(APPEND _summary "\n")
  flecsi_summary_option("ENABLE_UNIT_TESTS" "${ENABLE_UNIT_TESTS}" "")
  string(APPEND _summary "\n")
  flecsi_summary_option("ENABLE_X3D" "${ENABLE_X3D}" "")
  flecsi_summary_option("ENABLE_VTK" "${ENABLE_VTK}" "")
  flecsi_summary_option("ENABLE_EXODUSII" "${ENABLE_EXODUSII}" "")
  flecsi_summary_option("ENABLE_ZOLTAN" "${ENABLE_ZOLTAN}" "")
  string(APPEND _summary "\n")
endif()

if(ENABLE_FORMAT AND TARGET ClangFormat::ClangFormat)
  flecsi_summary_info("ClangFormat_EXECUTABLE" "${ClangFormat_EXECUTABLE}" TRUE)
endif()

message(STATUS ${_summary})
