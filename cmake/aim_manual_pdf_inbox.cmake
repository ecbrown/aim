# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT

if(NOT DEFINED INBOX OR INBOX STREQUAL "")
  return()
endif()
if(NOT IS_DIRECTORY "${INBOX}")
  message(WARNING "The manual PDF was built, but its configured Inbox is unavailable: ${INBOX}")
  return()
endif()

string(TIMESTAMP stamp "%Y-%m-%d_%H%M%SZ" UTC)
string(RANDOM LENGTH 8 ALPHABET 0123456789abcdef suffix)
set(destination "${INBOX}/aim-manual-${stamp}-${suffix}.pdf")
configure_file("${PDF}" "${destination}.incoming" COPYONLY)
file(RENAME "${destination}.incoming" "${destination}")
message(STATUS "Archived the manual PDF in ${destination}")
