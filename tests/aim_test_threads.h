/*
 * aim_test_threads.h - thread counts for the threaded contexts of the tests.
 *
 * CMake assigns AIM_TEST_THREAD_COUNT workers to each threaded CTest case.
 * AIM_TEST_THREAD_COUNT_ALT is the single-worker comparison count (two when the
 * configured primary count is one), keeping determinism checks useful without
 * creating two full-size worker pools at once on large hosts.
 * Copyright (C) 2026 Eric C. Brown
 */
#ifndef AIM_TEST_THREADS_H
#define AIM_TEST_THREADS_H

#ifndef AIM_TEST_THREAD_COUNT
#define AIM_TEST_THREAD_COUNT 4
#endif

#define AIM_TEST_THREAD_COUNT_ALT (AIM_TEST_THREAD_COUNT > 1 ? 1 : 2)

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
