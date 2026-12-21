# Copyright (C) 2026 Eric C. Brown
# Standalone CLI/library reference pages: roff needs no generator; GNU Info is
# generated at configure time only when makeinfo (from GNU Texinfo) is present.

set(_aim_cli_docs_dir "${CMAKE_CURRENT_BINARY_DIR}/docs/cli-reference")
file(MAKE_DIRECTORY "${_aim_cli_docs_dir}")

set(_aim_cli_man "${_aim_cli_docs_dir}/${AIM_CLI_NAME}.1")
set(_aim_lib_man "${_aim_cli_docs_dir}/${AIM_LIB_NAME}.3")
configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/docs/man/aim.1.in"
  "${_aim_cli_man}"
  @ONLY
)
configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/docs/man/aim.3.in"
  "${_aim_lib_man}"
  @ONLY
)
install(FILES "${_aim_cli_man}"
  DESTINATION "${CMAKE_INSTALL_MANDIR}/man1"
  COMPONENT Documentation
)
install(FILES "${_aim_lib_man}"
  DESTINATION "${CMAKE_INSTALL_MANDIR}/man3"
  COMPONENT Documentation
)

find_program(AIM_MAKEINFO_EXECUTABLE NAMES makeinfo)
if(AIM_MAKEINFO_EXECUTABLE)
  set(_aim_info_texi "${_aim_cli_docs_dir}/${AIM_CLI_NAME}.texi")
  set(_aim_info_file "${_aim_cli_docs_dir}/${AIM_CLI_NAME}.info")
  configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/docs/info/aim.texi.in"
    "${_aim_info_texi}"
    @ONLY
  )
  execute_process(
    COMMAND "${AIM_MAKEINFO_EXECUTABLE}" --no-split
            "--output=${_aim_info_file}" "${_aim_info_texi}"
    RESULT_VARIABLE _aim_makeinfo_result
    OUTPUT_VARIABLE _aim_makeinfo_output
    ERROR_VARIABLE _aim_makeinfo_error
  )
  if(NOT _aim_makeinfo_result STREQUAL "0")
    message(FATAL_ERROR
      "makeinfo could not generate the optional AIM Info manual: "
      "${_aim_makeinfo_output}${_aim_makeinfo_error}")
  endif()
  install(FILES "${_aim_info_file}"
    DESTINATION "${CMAKE_INSTALL_INFODIR}"
    COMPONENT Documentation
  )
  message(STATUS "AIM Info manual: ${CMAKE_INSTALL_INFODIR}/${AIM_CLI_NAME}.info")
else()
  message(STATUS
    "AIM Info manual skipped: install GNU Texinfo (makeinfo) and reconfigure to include it")
endif()
