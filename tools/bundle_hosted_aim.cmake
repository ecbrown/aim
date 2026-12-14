# bundle_hosted_aim.cmake — Pure-CMake single-file aim.h + aim.c hosted bundle generator
# Invoked at build time with -DSRC_DIR=... -DOUT_DIR=... -DMODULE_FILES="src/aim_linalg.c,..."
# Zero external scripting languages required (CONVENTIONS.md Section 1).

if(NOT DEFINED SRC_DIR OR NOT DEFINED OUT_DIR OR NOT DEFINED MODULE_FILES)
  message(FATAL_ERROR "bundle_hosted_aim.cmake requires -DSRC_DIR=..., -DOUT_DIR=..., and -DMODULE_FILES=...")
endif()

file(MAKE_DIRECTORY "${OUT_DIR}")

set(AIM_HEADER_PARTS
  "include/aim/export.h"
  "include/aim/types.h"
  "include/aim/ctx.h"
  "include/aim/wfn.h"
  "include/aim/ints.h"
  "include/aim/jet.h"
  "include/aim/topology.h"
  "include/aim/basin.h"
  "include/aim/h5.h"
  "include/aim/crystal.h"
  "include/aim/ga_lchem.h"
)

set(HOSTED_H "/*\n")
string(APPEND HOSTED_H " * aim.h — Single-File Public ISO C17 / C++17 Hosted Header (Generated Out-of-Source by CMake)\n")
string(APPEND HOSTED_H " * Authoritative specification: CONVENTIONS.md (aim.conventions.v1 / AIM-WFX-3.0)\n")
string(APPEND HOSTED_H " * Copyright (C) 2026 Eric Brown\n")
string(APPEND HOSTED_H " * SPDX-License-Identifier: MIT\n")
string(APPEND HOSTED_H " */\n\n")
string(APPEND HOSTED_H "#ifndef AIM_H\n")
string(APPEND HOSTED_H "#define AIM_H\n\n")
string(APPEND HOSTED_H "#include <stddef.h>\n")
string(APPEND HOSTED_H "#include <stdint.h>\n\n")

foreach(HDR_REL IN LISTS AIM_HEADER_PARTS)
  file(READ "${SRC_DIR}/${HDR_REL}" HDR_TEXT)
  string(REGEX REPLACE "#[ \t]*include[ \t]*<stddef\\.h>[^\n]*\n" "" HDR_TEXT "${HDR_TEXT}")
  string(REGEX REPLACE "#[ \t]*include[ \t]*<stdint\\.h>[^\n]*\n" "" HDR_TEXT "${HDR_TEXT}")
  string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim/[^\"]+\"[^\n]*\n" "" HDR_TEXT "${HDR_TEXT}")
  string(APPEND HOSTED_H "/* ==================== BEGIN ${HDR_REL} ==================== */\n")
  string(APPEND HOSTED_H "${HDR_TEXT}\n")
  string(APPEND HOSTED_H "/* ==================== END ${HDR_REL} ==================== */\n\n")
endforeach()

string(APPEND HOSTED_H "#endif /* AIM_H */\n")
file(WRITE "${OUT_DIR}/aim.h" "${HOSTED_H}")

file(READ "${SRC_DIR}/src/aim_internal.h" INT_HDR)
string(REGEX REPLACE "#[ \t]*include[ \t]*\"[Aa][Ii][Mm]\\.h\"[^\n]*\n" "" INT_HDR "${INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim/[^\"]+\"[^\n]*\n" "" INT_HDR "${INT_HDR}")

file(READ "${SRC_DIR}/src/aim_4c_internal.h" C4_INT_HDR)
string(REGEX REPLACE "#[ \t]*include[ \t]*\"[Aa][Ii][Mm]\\.h\"[^\n]*\n" "" C4_INT_HDR "${C4_INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim/[^\"]+\"[^\n]*\n" "" C4_INT_HDR "${C4_INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim_internal\\.h\"[^\n]*\n" "" C4_INT_HDR "${C4_INT_HDR}")

file(READ "${SRC_DIR}/src/aim_wfx_internal.h" WFX_INT_HDR)
string(REGEX REPLACE "#[ \t]*include[ \t]*\"[Aa][Ii][Mm]\\.h\"[^\n]*\n" "" WFX_INT_HDR "${WFX_INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim/[^\"]+\"[^\n]*\n" "" WFX_INT_HDR "${WFX_INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim_internal\\.h\"[^\n]*\n" "" WFX_INT_HDR "${WFX_INT_HDR}")

file(READ "${SRC_DIR}/src/aim_h5_internal.h" AIM_H5_INT_HDR)
string(REGEX REPLACE "#[ \t]*include[ \t]*\"[Aa][Ii][Mm]\\.h\"[^\n]*\n" "" AIM_H5_INT_HDR "${AIM_H5_INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim/[^\"]+\"[^\n]*\n" "" AIM_H5_INT_HDR "${AIM_H5_INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim_internal\\.h\"[^\n]*\n" "" AIM_H5_INT_HDR "${AIM_H5_INT_HDR}")

set(HOSTED_C "/*\n")
string(APPEND HOSTED_C " * aim.c — Single-File ISO C17 Hosted Library (Generated Out-of-Source by CMake)\n")
string(APPEND HOSTED_C " * Drop aim.h and aim.c into any C17/C++17/Fortran host quantum-chemistry build.\n")
string(APPEND HOSTED_C " * Compile with -ffp-contract=off: a build that contracts across statements (gcc -std=gnu17 -march=native)\n")
string(APPEND HOSTED_C " * can give values that depend on the derivative order asked for (CONVENTIONS.md Section 4.6). Under icx\n")
string(APPEND HOSTED_C " * the file sets precise floating point itself.\n")
string(APPEND HOSTED_C " * Authoritative specification: CONVENTIONS.md (aim.conventions.v1 / AIM-WFX-3.0)\n")
string(APPEND HOSTED_C " * Copyright (C) 2026 Eric Brown\n")
string(APPEND HOSTED_C " * SPDX-License-Identifier: MIT\n")
string(APPEND HOSTED_C " */\n\n")
string(APPEND HOSTED_C "#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)\n")
string(APPEND HOSTED_C "#  define _POSIX_C_SOURCE 200809L\n")
string(APPEND HOSTED_C "#endif\n")
string(APPEND HOSTED_C "#define AIM_HOSTED_TU 1\n\n")
string(APPEND HOSTED_C "#include \"aim.h\"\n\n")
string(APPEND HOSTED_C "${INT_HDR}\n\n")
string(APPEND HOSTED_C "${C4_INT_HDR}\n\n")
string(APPEND HOSTED_C "${WFX_INT_HDR}\n\n")
string(APPEND HOSTED_C "${AIM_H5_INT_HDR}\n\n")

string(REPLACE "," ";" MODULE_LIST "${MODULE_FILES}")
foreach(MOD_REL IN LISTS MODULE_LIST)
  file(READ "${SRC_DIR}/${MOD_REL}" MOD_TEXT)
  string(REGEX REPLACE "#[ \t]*include[ \t]*\"[Aa][Ii][Mm]\\.h\"[^\n]*\n" "" MOD_TEXT "${MOD_TEXT}")
  string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim/[^\"]+\"[^\n]*\n" "" MOD_TEXT "${MOD_TEXT}")
  string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim_internal\\.h\"[^\n]*\n" "" MOD_TEXT "${MOD_TEXT}")
  string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim_4c_internal\\.h\"[^\n]*\n" "" MOD_TEXT "${MOD_TEXT}")
  string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim_wfx_internal\\.h\"[^\n]*\n" "" MOD_TEXT "${MOD_TEXT}")
  string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim_h5_internal\\.h\"[^\n]*\n" "" MOD_TEXT "${MOD_TEXT}")
  string(APPEND HOSTED_C "/* ==================== BEGIN ${MOD_REL} ==================== */\n")
  string(APPEND HOSTED_C "${MOD_TEXT}\n")
  string(APPEND HOSTED_C "/* ==================== END ${MOD_REL} ==================== */\n\n")
endforeach()

file(WRITE "${OUT_DIR}/aim.c" "${HOSTED_C}")
