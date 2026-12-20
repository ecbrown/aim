# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

# Check that regeneration replaces an existing table and produces the same index.
execute_process(COMMAND "${GEN}" "${SRC}" "${OUTPUT}" COMMAND_ERROR_IS_FATAL ANY)
file(SHA256 "${OUTPUT}" first_digest)
execute_process(COMMAND "${GEN}" "${SRC}" "${OUTPUT}" COMMAND_ERROR_IS_FATAL ANY)
file(SHA256 "${OUTPUT}" second_digest)
if(NOT first_digest STREQUAL second_digest)
  message(FATAL_ERROR "Regenerated TAGS differs from the original table")
endif()
