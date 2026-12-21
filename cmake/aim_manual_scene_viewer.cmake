# Copyright (C) 2026 Eric C. Brown
# SPDX-License-Identifier: MIT
# Attach the exact generated scene JSON to the existing viewer for file/offline use.
if(NOT DEFINED VIEWER OR NOT DEFINED SCENE OR NOT DEFINED OUTPUT)
  message(FATAL_ERROR "VIEWER, SCENE, and OUTPUT are required")
endif()
file(READ "${VIEWER}" viewer_text)
file(READ "${SCENE}" scene_json)
set(slot "<!-- AIM_EMBEDDED_SCENE_SLOT -->")
string(FIND "${viewer_text}" "${slot}" slot_position)
if(slot_position EQUAL -1)
  message(FATAL_ERROR "The scene viewer lacks its embedded-scene slot")
endif()
# In script raw-text content, escape characters that could terminate the element.
string(REPLACE "&" "\\u0026" scene_json "${scene_json}")
string(REPLACE "<" "\\u003c" scene_json "${scene_json}")
string(REPLACE ">" "\\u003e" scene_json "${scene_json}")
set(embedded "<script type=\"application/json\" id=\"aim-embedded-scene\">${scene_json}</script>")
string(REPLACE "${slot}" "${embedded}" viewer_text "${viewer_text}")
file(WRITE "${OUTPUT}.unchecked" "${viewer_text}")
file(RENAME "${OUTPUT}.unchecked" "${OUTPUT}")
