# Copyright (C) 2026 Eric C. Brown
# CMake enumerates CTest inputs; C17 hashes and writes generated Zoo text.
cmake_minimum_required(VERSION 3.20)

foreach(required IN ITEMS GEN CTEST CTEST_DIR SOURCE_MANIFEST OUTPUT_ADOC OUTPUT_DIR
                         ZOO_ROOT ASCIIDOCTOR)
  if(NOT DEFINED ${required} OR "${${required}}" STREQUAL "")
    message(FATAL_ERROR "aim_manual_ctest.cmake requires ${required}")
  endif()
endforeach()

file(MAKE_DIRECTORY "${OUTPUT_DIR}" "${ZOO_ROOT}" "${ZOO_ROOT}/receipts")
set(inventory "${ZOO_ROOT}/ctest-inventory.json")
execute_process(
  COMMAND "${CTEST}" --test-dir "${CTEST_DIR}" --show-only=json-v1
  OUTPUT_FILE "${inventory}"
  RESULT_VARIABLE inventory_status
  ERROR_VARIABLE inventory_error)
if(NOT inventory_status EQUAL 0)
  message(FATAL_ERROR "CTest inventory enumeration failed: ${inventory_error}")
endif()

file(READ "${inventory}" inventory_json)
string(JSON n_tests ERROR_VARIABLE json_error LENGTH "${inventory_json}" tests)
if(json_error OR n_tests LESS 1)
  message(FATAL_ERROR "CTest produced no valid test inventory: ${json_error}")
endif()
math(EXPR last_test "${n_tests} - 1")
foreach(index RANGE 0 ${last_test})
  string(JSON test_id ERROR_VARIABLE json_error GET "${inventory_json}" tests ${index} name)
  if(json_error OR NOT test_id MATCHES "^[A-Za-z0-9_.-]+$" OR
     test_id STREQUAL "." OR test_id STREQUAL "..")
    message(FATAL_ERROR "Unsafe CTest ID for Zoo path: '${test_id}'")
  endif()
endforeach()
foreach(index RANGE 0 ${last_test})
  string(JSON test_id GET "${inventory_json}" tests ${index} name)
  file(MAKE_DIRECTORY "${ZOO_ROOT}/${test_id}")
endforeach()

set(generator_args --test-inventory "${inventory}" "${SOURCE_MANIFEST}"
                   "${OUTPUT_ADOC}" "${ZOO_ROOT}")
foreach(index RANGE 0 ${RECEIPT_COUNT})
  if(index EQUAL RECEIPT_COUNT)
    break()
  endif()
  set(variable "RECEIPT_${index}")
  set(receipt "${${variable}}")
  if(NOT EXISTS "${receipt}")
    message(FATAL_ERROR "Supplied CTest JUnit receipt does not exist: ${receipt}")
  endif()
  list(APPEND generator_args --receipt "${receipt}")
endforeach()
foreach(index RANGE 0 ${SIGNOFF_COUNT})
  if(index EQUAL SIGNOFF_COUNT)
    break()
  endif()
  set(variable "SIGNOFF_${index}")
  set(signoff "${${variable}}")
  if(NOT EXISTS "${signoff}")
    message(FATAL_ERROR "Supplied CTest signoff sidecar does not exist: ${signoff}")
  endif()
  list(APPEND generator_args --signoff "${signoff}")
endforeach()
if(REQUIRE_SIGNOFF)
  list(APPEND generator_args --require-signoff)
endif()
execute_process(COMMAND "${GEN}" ${generator_args} COMMAND_ERROR_IS_FATAL ANY)
execute_process(
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${SOURCE_MANIFEST}" "${ZOO_ROOT}/source-sha256.txt"
  COMMAND_ERROR_IS_FATAL ANY)
execute_process(COMMAND "${GEN}" --sha256 "${SOURCE_MANIFEST}"
                OUTPUT_VARIABLE source_manifest_digest
                OUTPUT_STRIP_TRAILING_WHITESPACE COMMAND_ERROR_IS_FATAL ANY)
execute_process(COMMAND "${GEN}" --sha256 "${ZOO_ROOT}/source-sha256.txt"
                OUTPUT_VARIABLE zoo_source_manifest_digest
                OUTPUT_STRIP_TRAILING_WHITESPACE COMMAND_ERROR_IS_FATAL ANY)
if(NOT source_manifest_digest STREQUAL zoo_source_manifest_digest)
  message(FATAL_ERROR "The staged Zoo source manifest does not match the build source manifest")
endif()

execute_process(
  COMMAND "${ASCIIDOCTOR}" --failure-level WARN --out-file "${ZOO_ROOT}/index.html"
          "${ZOO_ROOT}/index.adoc"
  COMMAND_ERROR_IS_FATAL ANY)

file(GLOB_RECURSE zoo_artifacts LIST_DIRECTORIES FALSE RELATIVE "${ZOO_ROOT}" "${ZOO_ROOT}/*")
list(REMOVE_ITEM zoo_artifacts SHA256SUMS SHA256SUMS.new)
list(SORT zoo_artifacts)
execute_process(
  COMMAND "${GEN}" --manifest "${ZOO_ROOT}" "${ZOO_ROOT}/SHA256SUMS" ${zoo_artifacts}
  COMMAND_ERROR_IS_FATAL ANY)
