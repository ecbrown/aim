# aim_expect_compile_fail.cmake -- a source file must compile, and must not compile under each of some flags
# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT
#
# cmake -DAIM_CC=<compiler> [-DAIM_CC_ARG1=<first argument of the compiler>] -DAIM_MSVC=<ON|OFF>
#       -DAIM_INCLUDE_DIR=<dir with aim.h> -DAIM_SOURCE=<file> -DAIM_FLAGS=<flag>[|<flag>...] -DAIM_WORK_DIR=<scratch dir>
#       [-DAIM_EXPECT=<regular expression of the diagnostic>] -P aim_expect_compile_fail.cmake
#
# 1. the control: the source compiles with no flag. A refusal that is only a broken command line proves nothing.
# 2. for every flag of AIM_FLAGS the compiler fails, and its diagnostic matches AIM_EXPECT.
# Nothing is linked or run; the object goes to AIM_WORK_DIR and is removed.

foreach(_required AIM_CC AIM_INCLUDE_DIR AIM_SOURCE AIM_FLAGS AIM_WORK_DIR)
  if(NOT DEFINED ${_required})
    message(FATAL_ERROR "aim_expect_compile_fail.cmake: -D${_required}= is required")
  endif()
endforeach()
if(NOT DEFINED AIM_EXPECT)
  set(AIM_EXPECT "aim requires IEEE floating point")
endif()
if(NOT DEFINED AIM_CC_ARG1)
  set(AIM_CC_ARG1 "")
endif()
separate_arguments(_cc_arg1 NATIVE_COMMAND "${AIM_CC_ARG1}")
string(REPLACE "|" ";" _flags "${AIM_FLAGS}")
file(MAKE_DIRECTORY "${AIM_WORK_DIR}")
set(_object "${AIM_WORK_DIR}/aim_expect_compile_fail.o")

function(_aim_compile result_var text_var)
  if(AIM_MSVC)
    set(_command "${AIM_CC}" ${_cc_arg1} /nologo /c "/Fo${_object}" "/I${AIM_INCLUDE_DIR}" ${ARGN} "${AIM_SOURCE}")
  else()
    set(_command "${AIM_CC}" ${_cc_arg1} -std=c17 -c -o "${_object}" "-I${AIM_INCLUDE_DIR}" ${ARGN} "${AIM_SOURCE}")
  endif()
  execute_process(COMMAND ${_command} RESULT_VARIABLE _rc OUTPUT_VARIABLE _out ERROR_VARIABLE _err)
  file(REMOVE "${_object}")
  set(${result_var} "${_rc}" PARENT_SCOPE)
  set(${text_var} "${_out}${_err}" PARENT_SCOPE)
endfunction()

_aim_compile(_control_rc _control_text)
if(NOT _control_rc EQUAL 0)
  message(FATAL_ERROR "the control compile of ${AIM_SOURCE} failed (status ${_control_rc}), so a refusal under a flag would prove nothing:\n${_control_text}")
endif()

foreach(_flag IN LISTS _flags)
  _aim_compile(_rc _text ${_flag})
  if(_rc EQUAL 0)
    message(FATAL_ERROR "${AIM_SOURCE} compiled under ${_flag}; the header must refuse a fast-math model")
  endif()
  if(NOT _text MATCHES "${AIM_EXPECT}")
    message(FATAL_ERROR "${AIM_SOURCE} failed under ${_flag}, but not with the expected diagnostic (${AIM_EXPECT}):\n${_text}")
  endif()
  message(STATUS "refused under ${_flag}")
endforeach()
message(STATUS "PASS: compiles without a fast-math flag, refused under: ${_flags}")
