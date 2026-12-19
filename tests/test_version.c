/*
 * test_version.c — Version macros and runtime version of the public header
 *
 * A host bridge tests AIM_VERSION_* at compile time (#if, _Static_assert / static_assert) and compares aim_version()
 * with AIM_VERSION_NUMBER at run time. This test is built twice, against the modular headers and libaim and against
 * the hosted bundle (hosted/aim.h + hosted/aim.c), and checks that
 *   - the macros are usable in the preprocessor and in a constant expression,
 *   - the encoding AIM_VERSION_NUMBER = 1000000 major + 10000 minor + 100 patch + tweak is the documented one,
 *   - the runtime functions report the version of the header they were built with,
 *   - the header, CMakeLists.txt (project VERSION, AIM_CMAKE_PROJECT_VERSION) and CONVENTIONS.md name one version.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- compile time: the preprocessor ---- */
#if !defined(AIM_VERSION_MAJOR) || !defined(AIM_VERSION_MINOR) || !defined(AIM_VERSION_PATCH) || \
    !defined(AIM_VERSION_TWEAK) || !defined(AIM_VERSION_NUMBER) || !defined(AIM_VERSION_STRING)
#  error "the version macros are missing"
#endif
#if !AIM_VERSION_AT_LEAST(0, 0, 2)
#  error "this test targets the 0.0.2 interfaces and later"
#endif
#if AIM_VERSION_AT_LEAST(AIM_VERSION_MAJOR, AIM_VERSION_MINOR, AIM_VERSION_PATCH + 1)
#  error "AIM_VERSION_AT_LEAST must be false for a release after this one"
#endif
#if AIM_VERSION_NUMBER < 200
#  error "AIM_VERSION_NUMBER must be at least 200 (0.0.2)"
#endif
#if AIM_VERSION_ENCODE(0, 0, 2, 0) != 200 || AIM_VERSION_ENCODE(0, 0, 2, 1) != 201 || \
    AIM_VERSION_ENCODE(0, 1, 0, 0) != 10000 || AIM_VERSION_ENCODE(1, 0, 0, 0) != 1000000 || \
    AIM_VERSION_ENCODE(0, 0, 1, 99) >= AIM_VERSION_ENCODE(0, 0, 2, 0)
#  error "AIM_VERSION_ENCODE is not 1000000 major + 10000 minor + 100 patch + tweak"
#endif

/* ---- compile time: a constant expression ---- */
_Static_assert(AIM_VERSION_NUMBER == AIM_VERSION_MAJOR * 1000000 + AIM_VERSION_MINOR * 10000 +
                                         AIM_VERSION_PATCH * 100 + AIM_VERSION_TWEAK,
               "AIM_VERSION_NUMBER encodes major, minor, patch and tweak");
_Static_assert(AIM_VERSION_MAJOR >= 0 && AIM_VERSION_MAJOR < 100 && AIM_VERSION_MINOR >= 0 &&
                   AIM_VERSION_MINOR < 100 && AIM_VERSION_PATCH >= 0 && AIM_VERSION_PATCH < 100 &&
                   AIM_VERSION_TWEAK >= 0 && AIM_VERSION_TWEAK < 100,
               "each part of the version is below 100");
_Static_assert(AIM_VERSION_AT_LEAST(0, 0, 2), "aim 0.0.2 or later");
_Static_assert(sizeof(AIM_VERSION_STRING) >= sizeof("0.0.2"), "AIM_VERSION_STRING is a string literal");

static int failures = 0;

#define CHECK(cond, msg)                                    \
    do {                                                    \
        if (!(cond)) {                                      \
            fprintf(stderr, "FAIL: %s\n", msg);             \
            ++failures;                                     \
        }                                                   \
    } while (0)

static char *read_text(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return NULL; }
    long size = ftell(fp);
    if (size < 0 || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return NULL; }
    char *text = (char *)malloc((size_t)size + 1u);
    if (!text) { fclose(fp); return NULL; }
    size_t got = fread(text, 1u, (size_t)size, fp);
    fclose(fp);
    text[got] = '\0';
    return text;
}

/* The integer after `"key":` inside the object that follows `"version"` of the machine-readable block */
static int conventions_part(const char *text, const char *key, int *out)
{
    const char *block = strstr(text, "\"version\": {");
    if (!block) return 0;
    const char *end = strchr(block, '}');
    char pattern[32];
    (void)snprintf(pattern, sizeof(pattern), "\"%s\":", key);
    const char *at = strstr(block, pattern);
    if (!at || (end && at > end)) return 0;
    *out = atoi(at + strlen(pattern));
    return 1;
}

int main(void)
{
    /* run time: the library reports the header it was built with */
    CHECK(aim_version() == AIM_VERSION_NUMBER, "aim_version() equals AIM_VERSION_NUMBER");
    CHECK(aim_version_major() == AIM_VERSION_MAJOR && aim_version_minor() == AIM_VERSION_MINOR &&
              aim_version_patch() == AIM_VERSION_PATCH && aim_version_tweak() == AIM_VERSION_TWEAK,
          "aim_version_major/minor/patch/tweak equal the macros");
    CHECK(aim_version() == aim_version_major() * 1000000 + aim_version_minor() * 10000 +
                               aim_version_patch() * 100 + aim_version_tweak(),
          "aim_version() is the encoding of its four parts");
    CHECK(strcmp(aim_version_string(), AIM_VERSION_STRING) == 0, "aim_version_string() equals AIM_VERSION_STRING");

    /* the string is major.minor.patch, with .tweak when the tweak is not 0 */
    {
        int ma = -1, mi = -1, pa = -1, tw = 0;
        const int n = sscanf(AIM_VERSION_STRING, "%d.%d.%d.%d", &ma, &mi, &pa, &tw);
        CHECK(n == (AIM_VERSION_TWEAK > 0 ? 4 : 3), "AIM_VERSION_STRING has three parts, or four for a patch release");
        CHECK(ma == AIM_VERSION_MAJOR && mi == AIM_VERSION_MINOR && pa == AIM_VERSION_PATCH && tw == AIM_VERSION_TWEAK,
              "AIM_VERSION_STRING names the parts of the macros");
    }

#ifdef AIM_CMAKE_PROJECT_VERSION
    CHECK(strcmp(AIM_CMAKE_PROJECT_VERSION, AIM_VERSION_STRING) == 0,
          "project(aim VERSION ...) of CMakeLists.txt equals AIM_VERSION_STRING");
#endif

#ifdef AIM_SOURCE_DIR
    {
        char path[1024];
        (void)snprintf(path, sizeof(path), "%s/CONVENTIONS.md", AIM_SOURCE_DIR);
        char *text = read_text(path);
        int ma = -1, mi = -1, pa = -1, tw = 0;
        const int ok = text && conventions_part(text, "major", &ma) && conventions_part(text, "minor", &mi) &&
                       conventions_part(text, "patch", &pa);
        CHECK(ok, "the aim.conventions.v1 block of CONVENTIONS.md names a version");
        if (ok) {
            (void)conventions_part(text, "tweak", &tw);
            CHECK(ma == AIM_VERSION_MAJOR && mi == AIM_VERSION_MINOR && pa == AIM_VERSION_PATCH && tw == AIM_VERSION_TWEAK,
                  "CONVENTIONS.md and the header name one version");
        }
        free(text);
    }
#endif

    if (failures) return 1;
    printf("PASS: aim %s (AIM_VERSION_NUMBER %d): version macros usable in #if and _Static_assert, runtime version matches.\n",
           aim_version_string(), (int)aim_version());
    return 0;
}
