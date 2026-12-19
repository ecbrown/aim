/*
 * test_version_cxx17.h — The version macros of the public header in a C++17 host bridge
 *
 * Compiled as C++17 (-fsyntax-only, warnings are errors) against include/aim.h and against hosted/aim.h; nothing is
 * linked or run. A bridge written in C++ (BAGEL, ChronusQ, MADNESS, QCMaquis) pins the interfaces it was written for
 * the same way.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#if !AIM_VERSION_AT_LEAST(0, 0, 2)
#  error "aim 0.0.2 or later is required"
#endif

static_assert(AIM_VERSION_NUMBER >= 200, "aim 0.0.2 or later is required");
static_assert(AIM_VERSION_AT_LEAST(0, 0, 2), "aim 0.0.2 or later is required");
static_assert(AIM_VERSION_NUMBER == AIM_VERSION_MAJOR * 1000000 + AIM_VERSION_MINOR * 10000 +
                                        AIM_VERSION_PATCH * 100 + AIM_VERSION_TWEAK,
              "AIM_VERSION_NUMBER encodes major, minor, patch and tweak");
static_assert(sizeof(AIM_VERSION_STRING) >= sizeof("0.0.2"), "AIM_VERSION_STRING is a string literal");
