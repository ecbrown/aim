# bundle_hosted_aim.cmake — Pure-CMake single-file aim.h + aim.c hosted bundle generator
# Copyright (C) 2026 Eric C. Brown
# Invoked at build time with -DSRC_DIR=... -DOUT_DIR=... -DMODULE_FILES="src/aim_linalg.c,..." [-DAIM_VERSION=x.y.z]
# [-DHOSTED_LP64=ON]. Writes OUT_DIR/aim.h and aim.c, and OUT_DIR/aim_bundle_inputs.txt: the files that it read, with
# their sha256, and the digests of the two outputs. tools/vendor_hosted_aim.sh checks that stamp against the sources
# before it vendors a bundle. The outputs are replaced only when their content changes, so that a regeneration that
# changes nothing leaves the compile of aim.c alone.
# Zero external scripting languages required (CONVENTIONS.md Section 1).

if(NOT DEFINED SRC_DIR OR NOT DEFINED OUT_DIR OR NOT DEFINED MODULE_FILES)
  message(FATAL_ERROR "bundle_hosted_aim.cmake requires -DSRC_DIR=..., -DOUT_DIR=..., and -DMODULE_FILES=...")
endif()

file(MAKE_DIRECTORY "${OUT_DIR}")
# every file that the bundle is made of, relative to SRC_DIR
set(BUNDLE_INPUTS "tools/bundle_hosted_aim.cmake")
macro(aim_bundle_note REL)
  list(APPEND BUNDLE_INPUTS "${REL}")
endmacro()

aim_bundle_note("LICENSE")
aim_bundle_note("CMakeLists.txt")
file(READ "${SRC_DIR}/LICENSE" HOSTED_LICENSE)
string(STRIP "${HOSTED_LICENSE}" HOSTED_LICENSE)
set(HOSTED_LICENSE "/*\n${HOSTED_LICENSE}\n*/\n\n")

# Expand the public umbrella itself, retaining its include order and its feature guards.
aim_bundle_note("include/aim.h")
file(READ "${SRC_DIR}/include/aim.h" HOSTED_H)
string(REGEX MATCHALL "#[ \t]*include[ \t]*\"aim/[A-Za-z0-9_]+\\.h\"" PUBLIC_INCLUDES "${HOSTED_H}")
foreach(DIRECTIVE IN LISTS PUBLIC_INCLUDES)
  string(REGEX REPLACE "^.*\"(aim/[^\"]+)\"$" "\\1" HEADER "${DIRECTIVE}")
  aim_bundle_note("include/${HEADER}")
  file(READ "${SRC_DIR}/include/${HEADER}" HDR_TEXT)
  string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim/[^\"]+\"[^\n]*\n" "" HDR_TEXT "${HDR_TEXT}")
  string(REPLACE "${DIRECTIVE}" "/* include/${HEADER} */\n${HDR_TEXT}" HOSTED_H "${HOSTED_H}")
endforeach()
if(HOSTED_LP64)
  string(REPLACE "#define AIM_H\n" "#define AIM_H\n#if !defined(AIM_HOSTED_LP64) && !defined(AIM_INT_MODEL_ILP64)\n#  define AIM_HOSTED_LP64 1\n#endif\n"
         HOSTED_H "${HOSTED_H}")
endif()
# write a file only when its content changes (a rewrite with the same bytes would recompile everything that depends on it)
function(aim_bundle_write PATH CONTENT)
  file(WRITE "${PATH}.new" "${CONTENT}")
  execute_process(COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${PATH}.new" "${PATH}" RESULT_VARIABLE COPY_RC)
  file(REMOVE "${PATH}.new")
  if(NOT COPY_RC EQUAL 0)
    message(FATAL_ERROR "bundle_hosted_aim.cmake: cannot write ${PATH}")
  endif()
endfunction()

aim_bundle_write("${OUT_DIR}/aim.h" "${HOSTED_LICENSE}${HOSTED_H}")

aim_bundle_note("src/aim_internal.h")
file(READ "${SRC_DIR}/src/aim_internal.h" INT_HDR)
string(REGEX REPLACE "#[ \t]*include[ \t]*\"[Aa][Ii][Mm]\\.h\"[^\n]*\n" "" INT_HDR "${INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim/[^\"]+\"[^\n]*\n" "" INT_HDR "${INT_HDR}")

aim_bundle_note("src/aim_4c_internal.h")
file(READ "${SRC_DIR}/src/aim_4c_internal.h" C4_INT_HDR)
aim_bundle_note("src/aim_sym_double_group.h")
file(READ "${SRC_DIR}/src/aim_sym_double_group.h" C4_DOUBLE_GROUP_HDR)
string(REPLACE "#include \"aim_sym_double_group.h\"" "${C4_DOUBLE_GROUP_HDR}" C4_INT_HDR "${C4_INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"[Aa][Ii][Mm]\\.h\"[^\n]*\n" "" C4_INT_HDR "${C4_INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim/[^\"]+\"[^\n]*\n" "" C4_INT_HDR "${C4_INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim_internal\\.h\"[^\n]*\n" "" C4_INT_HDR "${C4_INT_HDR}")

aim_bundle_note("src/aim_wfx_internal.h")
file(READ "${SRC_DIR}/src/aim_wfx_internal.h" WFX_INT_HDR)
string(REGEX REPLACE "#[ \t]*include[ \t]*\"[Aa][Ii][Mm]\\.h\"[^\n]*\n" "" WFX_INT_HDR "${WFX_INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim/[^\"]+\"[^\n]*\n" "" WFX_INT_HDR "${WFX_INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim_internal\\.h\"[^\n]*\n" "" WFX_INT_HDR "${WFX_INT_HDR}")

aim_bundle_note("src/aim_h5_internal.h")
file(READ "${SRC_DIR}/src/aim_h5_internal.h" AIM_H5_INT_HDR)
string(REGEX REPLACE "#[ \t]*include[ \t]*\"[Aa][Ii][Mm]\\.h\"[^\n]*\n" "" AIM_H5_INT_HDR "${AIM_H5_INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim/[^\"]+\"[^\n]*\n" "" AIM_H5_INT_HDR "${AIM_H5_INT_HDR}")
string(REGEX REPLACE "#[ \t]*include[ \t]*\"aim_internal\\.h\"[^\n]*\n" "" AIM_H5_INT_HDR "${AIM_H5_INT_HDR}")

set(HOSTED_C "/*\n")
string(APPEND HOSTED_C " * aim.c — Single-File ISO C17 Hosted Library (Generated Out-of-Source by CMake)\n")
string(APPEND HOSTED_C " * Drop aim.h and aim.c into any C17/C++17/Fortran host quantum-chemistry build.\n")
string(APPEND HOSTED_C " * Compile with -ffp-contract=off: a build that contracts across statements (gcc -std=gnu17 -march=native)\n")
string(APPEND HOSTED_C " * can give values that depend on the derivative order asked for (CONVENTIONS.md Section 4.6). Compile with icx\n")
string(APPEND HOSTED_C " * only with /fp:precise (Windows) or -fp-model=precise (Linux): its default model is fast, and aim.h refuses it.\n")
string(APPEND HOSTED_C " * aim.c refuses -ffast-math, -Ofast, -ffinite-math-only\n")
string(APPEND HOSTED_C " * and /fp:fast at compile time, and must not be compiled with -funsafe-math-optimizations or\n")
string(APPEND HOSTED_C " * -fp-model=fast either (CONVENTIONS.md Section 1.5). Define AIM_DISABLE_POSIX to leave the POSIX layer out\n")
string(APPEND HOSTED_C " * (AIM_DISABLE_PTHREADS and AIM_DISABLE_DLOPEN to leave out threads and shared objects only; Section 1.6).\n")
string(APPEND HOSTED_C " * Authoritative specification: CONVENTIONS.md (aim.conventions.v1 / AIM-WFX-3.0)\n")
string(APPEND HOSTED_C " * Copyright (C) 2026 Eric C. Brown\n")
string(APPEND HOSTED_C " * SPDX-License-Identifier: MIT\n")
string(APPEND HOSTED_C " */\n\n")
string(APPEND HOSTED_C "#if !defined(_WIN32) && !defined(AIM_DISABLE_POSIX) && !defined(_POSIX_C_SOURCE)\n")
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
  aim_bundle_note("${MOD_REL}")
  file(READ "${SRC_DIR}/${MOD_REL}" MOD_TEXT)
  foreach(PRIVATE_HEADER aim_fci_basis.h aim_fci_basis_dyall_v2z.inc aim_eto_mixed_jet.h aim_eto_kramers_jet.h
                         aim_eto_kramers_pencil_jet.h aim_eto_magnetic_integrand_jet.h
                         aim_eto_biot_savart_jet.h aim_eto_current_jet.h aim_json_internal.h aim_sparse_ao.h
                         aim_gasscf_export_internal.h aim_gasscf_ensemble_internal.h
                         aim_gasscf_joint.h aim_gasscf_ci_manifold.h aim_gasscf_electric.h
                         aim_gasscf_magnetic_glue.inc aim_gasscf_magnetic.h
                         aim_gasscf_multiroot.h aim_gasscf_spin_projector.h
                         aim_sym_double_group.h aim_sym_det_action.h aim_sym_axial.h aim_nuclear_mass_ame2020.inc
                         aim_h4_scale_fedvr_internal.h aim_h5_native_mra_internal.h aim_dd.h)
    set(DIRECTIVE "#include \"${PRIVATE_HEADER}\"")
    string(FIND "${MOD_TEXT}" "${DIRECTIVE}" POSITION)
    if(NOT POSITION EQUAL -1)
      aim_bundle_note("src/${PRIVATE_HEADER}")
      file(READ "${SRC_DIR}/src/${PRIVATE_HEADER}" PRIVATE_TEXT)
      string(REPLACE "${DIRECTIVE}" "${PRIVATE_TEXT}" MOD_TEXT "${MOD_TEXT}")
    endif()
  endforeach()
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

aim_bundle_write("${OUT_DIR}/aim.c" "${HOSTED_LICENSE}${HOSTED_C}")

# the stamp of tools/vendor_hosted_aim.sh: version, integer model, the digests of the outputs, and of every input
if(NOT DEFINED AIM_VERSION)
  set(AIM_VERSION "unknown")
endif()
if(HOSTED_LP64)
  set(AIM_INT_MODEL "LP64")
else()
  set(AIM_INT_MODEL "ILP64")
endif()
list(REMOVE_DUPLICATES BUNDLE_INPUTS)
list(SORT BUNDLE_INPUTS)
set(STAMP "# aim hosted bundle: the files it was generated from (tools/bundle_hosted_aim.cmake); do not edit\n")
string(APPEND STAMP "format 1\nversion ${AIM_VERSION}\nint_model ${AIM_INT_MODEL}\n")
foreach(OUTPUT_NAME aim.h aim.c)
  file(SHA256 "${OUT_DIR}/${OUTPUT_NAME}" OUTPUT_DIGEST)
  string(APPEND STAMP "output ${OUTPUT_DIGEST} ${OUTPUT_NAME}\n")
endforeach()
foreach(REL IN LISTS BUNDLE_INPUTS)
  file(SHA256 "${SRC_DIR}/${REL}" INPUT_DIGEST)
  string(APPEND STAMP "input ${INPUT_DIGEST} ${REL}\n")
endforeach()
aim_bundle_write("${OUT_DIR}/aim_bundle_inputs.txt" "${STAMP}")
