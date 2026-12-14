# Copyright (C) 2026 Eric Brown
file(READ "${HEADER}" _header)
set(_entries
  aim_ctx_create aim_ctx_destroy
  aim_wfn_load_file aim_wfn_destroy
  aim_search_critical_points aim_integrate_density_basins)
set(_excerpt "[source,c]\n----\n")
foreach(_entry IN LISTS _entries)
  string(REGEX MATCH "AIM_API[^\n]*${_entry}\\([^;]*\\);" _declaration "${_header}")
  if(_declaration STREQUAL "")
    message(FATAL_ERROR "The documented AIM declaration ${_entry} is absent from ${HEADER}")
  endif()
  string(APPEND _excerpt "${_declaration}\n\n")
endforeach()
string(APPEND _excerpt "----\n")
file(WRITE "${OUTPUT}" "${_excerpt}")
