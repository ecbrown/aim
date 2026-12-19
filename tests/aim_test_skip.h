/*
 * aim_test_skip.h - a test that could not run part of itself says so, and does not pass.
 *
 * Every CTest case has SKIP_RETURN_CODE 77 (CMakeLists.txt, section 10). A test that has to leave a check out
 * (HDF5 not built, a fixture that is not there, a single worker where two are compared) calls aim_test_skip with the
 * reason, which is printed as "SKIP: ..." on the error stream, and ends with aim_test_status(rc): the exit code is rc
 * when something failed, 77 when every check that could run passed and one was left out, 0 only when nothing was.
 * CTest then lists the case as "Skipped" (not "Passed") in its summary, and the release record counts the cases it lists.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_TEST_SKIP_H
#define AIM_TEST_SKIP_H

#include <stdio.h>

#define AIM_TEST_SKIP_CODE 77

static int aim_test_n_skipped;

static inline void aim_test_skip(const char *what)
{
    fprintf(stderr, "SKIP: %s\n", what);
    ++aim_test_n_skipped;
}

static inline int aim_test_status(int rc)
{
    return rc != 0 ? rc : (aim_test_n_skipped > 0 ? AIM_TEST_SKIP_CODE : 0);
}

#endif
