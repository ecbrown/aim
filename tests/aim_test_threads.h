/*
 * aim_test_threads.h - runtime thread counts for the threaded contexts of the tests.
 *
 * AIM_TEST_THREAD_COUNT and AIM_TEST_BLAS_THREAD_COUNT are read from the environment
 * at test time, falling back to CMake's min(8, CPUs) configured defaults when unset.
 * AIM_TEST_THREAD_COUNT_ALT is the single-worker comparison count (two when the
 * active primary count is one), keeping determinism checks useful without
 * creating two full-size worker pools at once on large hosts.
 * Copyright (C) 2026 Eric C. Brown
 */
#ifndef AIM_TEST_THREADS_H
#define AIM_TEST_THREADS_H

#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef AIM_TEST_DEFAULT_THREAD_COUNT
#  define AIM_TEST_DEFAULT_THREAD_COUNT 4
#endif

#ifndef AIM_TEST_DEFAULT_BLAS_THREAD_COUNT
#  define AIM_TEST_DEFAULT_BLAS_THREAD_COUNT (AIM_TEST_DEFAULT_THREAD_COUNT)
#endif

static inline int32_t aim_test_parse_env_threads(const char *var_name, int32_t fallback)
{
    const char *val = getenv(var_name);
    if (!val || !val[0]) return fallback;
    for (const unsigned char *p = (const unsigned char *)val; *p; ++p) {
        if (*p < (unsigned char)'0' || *p > (unsigned char)'9') {
            fprintf(stderr, "Invalid %s='%s': must be a positive integer <= INT32_MAX\n", var_name, val);
            exit(2);
        }
    }
    char *end = NULL;
    errno = 0;
    long parsed = strtol(val, &end, 10);
    if (errno != 0 || end == val || *end != '\0' || parsed < 1L || parsed > (long)INT32_MAX) {
        fprintf(stderr, "Invalid %s='%s': must be a positive integer <= INT32_MAX\n", var_name, val);
        exit(2);
    }
    return (int32_t)parsed;
}

static inline int32_t aim_test_thread_count(void)
{
    return aim_test_parse_env_threads("AIM_TEST_THREAD_COUNT", (int32_t)(AIM_TEST_DEFAULT_THREAD_COUNT));
}

static inline int32_t aim_test_blas_thread_count(void)
{
    return aim_test_parse_env_threads("AIM_TEST_BLAS_THREAD_COUNT", (int32_t)(AIM_TEST_DEFAULT_BLAS_THREAD_COUNT));
}

#define AIM_TEST_THREAD_COUNT      (aim_test_thread_count())
#define AIM_TEST_BLAS_THREAD_COUNT (aim_test_blas_thread_count())
#define AIM_TEST_THREAD_COUNT_ALT  (aim_test_thread_count() > 1 ? 1 : 2)

/* OpenMP-built OpenBLAS can take its worker count from OMP_NUM_THREADS even
 * when OPENBLAS_NUM_THREADS is one. These outer-worker tests explicitly cap
 * the selected provider before launching any AIM or OpenMP work. */
#ifdef AIM_TEST_OPENBLAS_SET_THREADS
extern void AIM_TEST_OPENBLAS_SET_THREADS(int);
extern int AIM_TEST_OPENBLAS_GET_THREADS(void);
#endif
static inline int aim_test_serial_openblas(void)
{
#ifdef AIM_TEST_OPENBLAS_SET_THREADS
    AIM_TEST_OPENBLAS_SET_THREADS(1);
    if (AIM_TEST_OPENBLAS_GET_THREADS() != 1) {
        fprintf(stderr, "FAIL: OpenBLAS did not accept the serial BLAS worker count\n");
        return 0;
    }
#endif
    return 1;
}

/* A callback that counts its calls runs on several threads at once, so it counts with an atomic increment of a long. */
#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>
#define AIM_TEST_COUNT(counter) ((void)_InterlockedIncrement((volatile long *)&(counter)))
#elif defined(__TINYC__)
#include <stdatomic.h>
#define AIM_TEST_COUNT(counter) ((void)__atomic_fetch_add(&(counter), 1L, __ATOMIC_RELAXED))
#else
#define AIM_TEST_COUNT(counter) ((void)__atomic_fetch_add(&(counter), 1L, __ATOMIC_RELAXED))
#endif

#endif
