/*
 * test_threads_env.c - runtime reading and min(8, CPUs) defaults for AIM_TEST_THREAD_COUNT
 *                      and AIM_TEST_BLAS_THREAD_COUNT across AIM-worker and BLAS-worker CTest cases.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int check(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

int main(int argc, char **argv)
{
    if (argc == 3 && strcmp(argv[1], "parse-aim") == 0) {
        const int32_t got = AIM_TEST_THREAD_COUNT;
        const int32_t expected = (int32_t)strtol(argv[2], NULL, 10);
        return check(got == expected, "runtime AIM thread parser returns the expected count") ? 0 : 1;
    }
    if (argc == 3 && strcmp(argv[1], "parse-blas") == 0) {
        const int32_t got = AIM_TEST_BLAS_THREAD_COUNT;
        const int32_t expected = (int32_t)strtol(argv[2], NULL, 10);
        return check(got == expected, "runtime BLAS thread parser returns the expected count") ? 0 : 1;
    }
    if (argc == 2 && strcmp(argv[1], "parse-aim") == 0) {
        printf("PASS: AIM_TEST_THREAD_COUNT=%d\n", (int)AIM_TEST_THREAD_COUNT);
        return 0;
    }
    if (argc == 2 && strcmp(argv[1], "parse-blas") == 0) {
        printf("PASS: AIM_TEST_BLAS_THREAD_COUNT=%d\n", (int)AIM_TEST_BLAS_THREAD_COUNT);
        return 0;
    }
    const int is_blas_lane = (argc > 1 && strcmp(argv[1], "blas") == 0);
    const int32_t aim_n = AIM_TEST_THREAD_COUNT;
    const int32_t aim_alt = AIM_TEST_THREAD_COUNT_ALT;
    const int32_t blas_n = AIM_TEST_BLAS_THREAD_COUNT;

    if (!check(aim_n >= 1 && blas_n >= 1, "thread counts are positive")) return 1;
    if (!check(aim_alt == (aim_n > 1 ? 1 : 2), "AIM_TEST_THREAD_COUNT_ALT complements AIM_TEST_THREAD_COUNT")) return 1;

    const char *omp_env = getenv("OMP_NUM_THREADS");
    const char *openblas_env = getenv("OPENBLAS_NUM_THREADS");
    const char *mkl_env = getenv("MKL_NUM_THREADS");
    const char *blis_env = getenv("BLIS_NUM_THREADS");
    const char *veclib_env = getenv("VECLIB_MAXIMUM_THREADS");
    if (!check(omp_env && omp_env[0], "CTest sets OMP_NUM_THREADS")) return 1;
    if (!check(openblas_env && openblas_env[0], "CTest sets OPENBLAS_NUM_THREADS")) return 1;
    if (!check(mkl_env && mkl_env[0], "CTest sets MKL_NUM_THREADS")) return 1;
    if (!check(blis_env && blis_env[0], "CTest sets BLIS_NUM_THREADS")) return 1;
    if (!check(veclib_env && veclib_env[0], "CTest sets VECLIB_MAXIMUM_THREADS")) return 1;
    const long omp_v = strtol(omp_env, NULL, 10);
    const long ob_v = strtol(openblas_env, NULL, 10);
    const long mkl_v = strtol(mkl_env, NULL, 10);
    const long blis_v = strtol(blis_env, NULL, 10);
    const long veclib_v = strtol(veclib_env, NULL, 10);
    if (is_blas_lane) {
        if (!check(aim_n == 1, "BLAS-worker test clamps the inactive AIM count to one")) return 1;
        if (!check(omp_v == 1L, "BLAS-worker test clamps OMP_NUM_THREADS to 1")) return 1;
        if (!check(ob_v == (long)blas_n && mkl_v == (long)blas_n &&
                   blis_v == (long)blas_n && veclib_v == (long)blas_n,
                   "BLAS-worker test forwards runtime AIM_TEST_BLAS_THREAD_COUNT to BLAS env")) {
            fprintf(stderr, "      blas_n=%d OPENBLAS_NUM_THREADS=%s MKL_NUM_THREADS=%s\n",
                    (int)blas_n, openblas_env, mkl_env);
            return 1;
        }
    } else {
        if (!check(ob_v == 1L && mkl_v == 1L && blis_v == 1L && veclib_v == 1L,
                   "AIM-worker test clamps nested BLAS threads to 1")) return 1;
        if (!check(omp_v == (long)aim_n,
                   "AIM-worker test forwards runtime AIM_TEST_THREAD_COUNT to OMP_NUM_THREADS")) {
            fprintf(stderr, "      aim_n=%d OMP_NUM_THREADS=%s\n", (int)aim_n, omp_env);
            return 1;
        }
    }

    if (!is_blas_lane) {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, aim_n);
        if (!check(ctx != NULL, "aim_ctx_create with runtime AIM_TEST_THREAD_COUNT")) return 1;
        aim_ctx_destroy(ctx);
    }

    printf("PASS: runtime thread defaults (%s lane): aim=%d alt=%d blas=%d\n",
           is_blas_lane ? "blas" : "aim", (int)aim_n, (int)aim_alt, (int)blas_n);
    return 0;
}
