# aim_check_version_sites.cmake -- no source prints the version by itself
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT
#
#   cmake -DSRC_DIR=<source dir> -P aim_check_version_sites.cmake
#
# The version of a build is one string, AIM_VERSION_STRING of include/aim/export.h, which has three parts and a fourth when
# the tweak (the n of a patch release 0.0.2.n) is not 0. aim_version_string() returns it, and every place that prints the
# version prints that string. A site that formats aim_version_major(), _minor() and _patch() itself, or the AIM_VERSION_MAJOR,
# _MINOR and _PATCH macros, drops the tweak. This script finds them in the library, the CLI, the manual generator and the tools.
# Allowed: the accessors themselves (aim_ctx.c) and the Quantum ESPRESSO layout, whose application version is three integers.

cmake_minimum_required(VERSION 3.20)

if(NOT DEFINED SRC_DIR)
  message(FATAL_ERROR "aim_check_version_sites.cmake: -DSRC_DIR= is required")
endif()
file(GLOB_RECURSE _files "${SRC_DIR}/src/*.c" "${SRC_DIR}/src/*.h" "${SRC_DIR}/manual/*.c" "${SRC_DIR}/tools/*.c"
     "${SRC_DIR}/examples/*.c")
set(_allowed "src/aim_ctx.c" "src/aim_solid_h5.c")
set(_patterns "aim_version_major(" "aim_version_minor(" "aim_version_patch(" "AIM_VERSION_MAJOR" "AIM_VERSION_MINOR"
              "AIM_VERSION_PATCH")
set(_bad "")
set(_checked 0)
foreach(_file IN LISTS _files)
  file(RELATIVE_PATH _rel "${SRC_DIR}" "${_file}")
  if(_rel IN_LIST _allowed)
    continue()
  endif()
  math(EXPR _checked "${_checked} + 1")
  file(READ "${_file}" _text)
  foreach(_pattern IN LISTS _patterns)
    string(FIND "${_text}" "${_pattern}" _at)
    if(NOT _at EQUAL -1)
      list(APPEND _bad "${_rel}: ${_pattern}")
    endif()
  endforeach()
endforeach()
if(_checked LESS 20)
  message(FATAL_ERROR "only ${_checked} sources were found under ${SRC_DIR}: the check looked in the wrong place")
endif()
if(_bad)
  string(REPLACE ";" "\n  " _list "${_bad}")
  message(FATAL_ERROR "these sources format the version themselves, and drop the tweak of a patch release; print "
          "aim_version_string() instead (CONVENTIONS.md Section 4.11, HOST_SYNC_SPEC.md \"Interface version\"):\n  ${_list}")
endif()
message(STATUS "PASS: ${_checked} sources print the version only through aim_version_string()")
