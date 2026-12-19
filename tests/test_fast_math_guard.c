/*
 * test_fast_math_guard.c — compiled only by cmake/aim_expect_compile_fail.cmake (CTest c_fast_math_refused and
 * c_fast_math_refused_hosted), never linked or run.
 *
 * The public header (include/aim.h, or the hosted aim.h) refuses a fast-math floating-point model at compile time: this
 * file compiles without such a flag and must fail to compile with -ffast-math, -ffinite-math-only or /fp:fast.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

int aim_fast_math_guard_probe(void);

int aim_fast_math_guard_probe(void)
{
    return aim_version() == AIM_VERSION_NUMBER ? 0 : 1;
}
