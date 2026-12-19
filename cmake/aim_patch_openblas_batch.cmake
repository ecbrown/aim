# Apply the dynamic-architecture pointer resolution fix to pinned OpenBLAS.
# Copyright (C) 2026 Eric C. Brown

if(NOT DEFINED SOURCE_DIR OR NOT IS_DIRECTORY "${SOURCE_DIR}/interface")
  message(FATAL_ERROR "SOURCE_DIR must name an OpenBLAS source checkout")
endif()

set(_file "${SOURCE_DIR}/interface/gemm_batch.c")
if(NOT EXISTS "${_file}")
  message(FATAL_ERROR "OpenBLAS grouped GEMM source is missing: ${_file}")
endif()

file(READ "${_file}" _source)
set(_replacements
  "gemm_small_kernel_b0[(group_transb<<2)|group_transa]|GEMM_SMALL_KERNEL_B0((group_transb<<2)|group_transa)"
  "gemm_small_kernel[(group_transb<<2)|group_transa]|GEMM_SMALL_KERNEL((group_transb<<2)|group_transa)"
  "zgemm_small_kernel_b0[(group_transb<<2)|group_transa]|ZGEMM_SMALL_KERNEL_B0((group_transb<<2)|group_transa)"
  "zgemm_small_kernel[(group_transb<<2)|group_transa]|ZGEMM_SMALL_KERNEL((group_transb<<2)|group_transa)")

set(_changed FALSE)
foreach(_replacement IN LISTS _replacements)
  string(REPLACE "|" ";" _parts "${_replacement}")
  list(GET _parts 0 _old)
  list(GET _parts 1 _new)
  string(FIND "${_source}" "${_old}" _old_pos)
  if(NOT _old_pos EQUAL -1)
    string(REPLACE "${_old}" "${_new}" _source "${_source}")
    set(_changed TRUE)
  else()
    string(FIND "${_source}" "${_new}" _new_pos)
    if(_new_pos EQUAL -1)
      message(FATAL_ERROR "Unsupported OpenBLAS grouped-GEMM source; cannot find either '${_old}' or '${_new}'")
    endif()
  endif()
endforeach()

if(_changed)
  file(WRITE "${_file}" "${_source}")
  message(STATUS "Applied OpenBLAS DYNAMIC_ARCH grouped-GEMM resolver fix")
else()
  message(STATUS "OpenBLAS DYNAMIC_ARCH grouped-GEMM resolver fix is already present")
endif()
