/*
 * test_version_tweak.c — The version macros of a header whose AIM_VERSION_TWEAK is not 0
 *
 * A host-qualification patch release 0.0.2.n has a tweak n. The real header has tweak 0, so this test is compiled by
 * CMake (CTest c_version_tweak_1 and c_version_tweak_12) against a copy of include/aim/export.h whose tweak is set, and
 * checks the part of the header that only a tweak reaches: AIM_VERSION_STRING has four parts (the one formatter that
 * every place which prints the version uses, through aim_version_string()), AIM_VERSION_NUMBER carries the tweak in
 * its last two digits, and AIM_VERSION_AT_LEAST, which names a release, does not see it.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim/export.h"

#include <stdio.h>
#include <string.h>

#if !defined(EXPECT_TWEAK) || !defined(EXPECT_STRING) || !defined(EXPECT_NUMBER)
#  error "EXPECT_TWEAK, EXPECT_STRING and EXPECT_NUMBER are set by CMake"
#endif

/* ---- in the preprocessor ---- */
#if AIM_VERSION_TWEAK != EXPECT_TWEAK || AIM_VERSION_TWEAK <= 0
#  error "this test needs a header with the tweak that CMake set"
#endif
#if AIM_VERSION_NUMBER != EXPECT_NUMBER
#  error "AIM_VERSION_NUMBER does not carry the tweak in its last two digits"
#endif
#if !AIM_VERSION_AT_LEAST(AIM_VERSION_MAJOR, AIM_VERSION_MINOR, AIM_VERSION_PATCH)
#  error "a patch release is at least the release it patches"
#endif
#if AIM_VERSION_AT_LEAST(AIM_VERSION_MAJOR, AIM_VERSION_MINOR, AIM_VERSION_PATCH + 1)
#  error "a patch release is not the next release"
#endif
#if AIM_VERSION_NUMBER <= AIM_VERSION_ENCODE(AIM_VERSION_MAJOR, AIM_VERSION_MINOR, AIM_VERSION_PATCH, 0)
#  error "a patch release sorts after its release"
#endif

/* ---- in a constant expression ---- */
_Static_assert(sizeof(AIM_VERSION_STRING) == sizeof(EXPECT_STRING), "AIM_VERSION_STRING has the four parts and no padding");

int main(void)
{
    int failures = 0;
    if (strcmp(AIM_VERSION_STRING, EXPECT_STRING) != 0) {
        fprintf(stderr, "FAIL: AIM_VERSION_STRING is \"%s\", expected \"%s\"\n", AIM_VERSION_STRING, EXPECT_STRING);
        ++failures;
    }
    /* four numbers separated by three points, none of them padded */
    int points = 0;
    for (const char *p = AIM_VERSION_STRING; *p; ++p) {
        if (*p == '.') ++points;
    }
    if (points != 3) {
        fprintf(stderr, "FAIL: \"%s\" has %d points, a patch release has 3\n", AIM_VERSION_STRING, points);
        ++failures;
    }
    if (failures) return 1;
    printf("PASS: tweak %d gives AIM_VERSION_STRING \"%s\" and AIM_VERSION_NUMBER %d.\n", (int)AIM_VERSION_TWEAK,
           AIM_VERSION_STRING, (int)AIM_VERSION_NUMBER);
    return 0;
}
