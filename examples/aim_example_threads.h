/*
 * aim_example_threads.h - shared runtime AIM worker-count parsing for examples.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_EXAMPLE_THREADS_H
#define AIM_EXAMPLE_THREADS_H

#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static inline int32_t aim_example_thread_count(int32_t fallback)
{
    const char *val = getenv("AIM_TEST_THREAD_COUNT");
    if (!val || !val[0]) return fallback;
    for (const unsigned char *p = (const unsigned char *)val; *p; ++p) {
        if (*p < (unsigned char)'0' || *p > (unsigned char)'9') {
            fprintf(stderr, "Invalid AIM_TEST_THREAD_COUNT='%s': must be a positive integer <= INT32_MAX\n", val);
            return -1;
        }
    }
    char *end = NULL;
    errno = 0;
    long parsed = strtol(val, &end, 10);
    if (errno != 0 || end == val || *end != '\0' || parsed < 1L || parsed > (long)INT32_MAX) {
        fprintf(stderr, "Invalid AIM_TEST_THREAD_COUNT='%s': must be a positive integer <= INT32_MAX\n", val);
        return -1;
    }
    return (int32_t)parsed;
}

#endif
