# cmake/aim_iso_only_run.cmake — configure, build and test the strict ISO C17 configuration (CONVENTIONS.md Section 1.6)
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT
#
# Run by the CTest cases c_iso_only_build and c_iso_only_smoke of the normal build:
#
#   cmake -DMODE=build|smoke -DSRC=<source dir> -DBIN=<build dir of the ISO-only tree> -DCC=<C compiler>
#         -DGENERATOR=<generator> -DCTEST=<ctest> -DJOBS=<parallel jobs> -DINT_MODEL=<ILP64|LP64> -DBUILD_TYPE=<build type>
#         -DC_FLAGS=<CMAKE_C_FLAGS> -DTARGETS=<targets, ;-separated>
#         -DTESTS=<regular expression of the tests to run> -P aim_iso_only_run.cmake
#
# build: configure a second tree of the same sources with AIM_ISO_ONLY=ON (the library and the hosted copy compiled with
#        AIM_DISABLE_POSIX in front of stub headers that refuse every POSIX header; no OpenMP, HDF5 or system BLAS) and
#        build the library, the hosted copy and the test programs of the smoke set. A POSIX header, a POSIX call without
#        its guard, or a warning in either makes the build fail.
# smoke: run the smoke set of that tree with CTest.

foreach(_var MODE SRC BIN CC GENERATOR CTEST)
  if(NOT DEFINED ${_var} OR "${${_var}}" STREQUAL "")
    message(FATAL_ERROR "aim_iso_only_run.cmake: ${_var} is not set")
  endif()
endforeach()
if(NOT "$ENV{AIM_TEST_THREAD_COUNT}" STREQUAL "")
  set(JOBS "$ENV{AIM_TEST_THREAD_COUNT}")
endif()
if(NOT DEFINED JOBS OR "${JOBS}" STREQUAL "")
  set(JOBS 1)
endif()
if(NOT JOBS MATCHES "^[0-9]+$")
  message(FATAL_ERROR "aim_iso_only_run.cmake: JOBS must be a positive integer <= INT32_MAX")
endif()
string(REGEX REPLACE "^0+" "" JOBS "${JOBS}")
string(LENGTH "${JOBS}" _jobs_digits)
if(JOBS STREQUAL "" OR _jobs_digits GREATER 10)
  message(FATAL_ERROR "aim_iso_only_run.cmake: JOBS must be a positive integer <= INT32_MAX")
elseif(JOBS GREATER 2147483647)
  message(FATAL_ERROR "aim_iso_only_run.cmake: JOBS must be a positive integer <= INT32_MAX")
endif()
unset(_jobs_digits)
if(NOT DEFINED INT_MODEL OR "${INT_MODEL}" STREQUAL "")
  set(INT_MODEL ILP64)
endif()

if(MODE STREQUAL "build")
  if(NOT DEFINED TARGETS OR "${TARGETS}" STREQUAL "")
    message(FATAL_ERROR "aim_iso_only_run.cmake: TARGETS is not set")
  endif()
  message(STATUS "ISO-only configuration: ${BIN} (compiler ${CC}, build type '${BUILD_TYPE}')")
  # the build type and the flags of the build that runs the test, so that the second tree warns about what the first does
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${SRC}" -B "${BIN}" -G "${GENERATOR}"
            "-DCMAKE_C_COMPILER=${CC}" "-DCMAKE_BUILD_TYPE=${BUILD_TYPE}" "-DCMAKE_C_FLAGS=${C_FLAGS}"
            -DAIM_ISO_ONLY=ON "-DAIM_INT_MODEL=${INT_MODEL}"
            -DAIM_ENABLE_WASM=OFF -DAIM_ENABLE_GTAGS=OFF -DAIM_ENABLE_MANUAL=OFF
            -DAIM_ENABLE_SANITIZERS=OFF -DAIM_ENABLE_COVERAGE=OFF -DAIM_ENABLE_LEGACY_LITERATURE=OFF
    RESULT_VARIABLE _rc)
  if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "the ISO-only configuration does not configure (status ${_rc})")
  endif()
  execute_process(
    COMMAND "${CMAKE_COMMAND}" --build "${BIN}" --parallel "${JOBS}" --target ${TARGETS}
    RESULT_VARIABLE _rc)
  if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "the ISO-only configuration does not compile (status ${_rc}): a POSIX header or call outside "
                        "its guard, or a warning; CONVENTIONS.md Section 1.6 lists what each switch removes")
  endif()
elseif(MODE STREQUAL "smoke")
  if(NOT DEFINED TESTS OR "${TESTS}" STREQUAL "")
    message(FATAL_ERROR "aim_iso_only_run.cmake: TESTS is not set")
  endif()
  execute_process(
    COMMAND "${CTEST}" --test-dir "${BIN}" -R "${TESTS}" --output-on-failure --no-tests=error
    RESULT_VARIABLE _rc)
  if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "a smoke test of the ISO-only configuration failed (status ${_rc})")
  endif()
else()
  message(FATAL_ERROR "aim_iso_only_run.cmake: MODE must be build or smoke")
endif()
