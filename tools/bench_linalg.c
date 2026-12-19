/*
 * bench_linalg.c -- Repeatable single and grouped GEMM timing grid.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static double wall_seconds(void)
{
    struct timespec now;
    if (timespec_get(&now, TIME_UTC) != TIME_UTC) return 0.0;
    return (double)now.tv_sec + (double)now.tv_nsec * 1.0e-9;
}

static int call_gemm(int32_t n, int32_t batch_count,
                     const double *const *a_batch,
                     const double *const *b_batch,
                     double *const *c_batch)
{
    if (batch_count == 1) {
        return aim_dgemm(0, 0, n, n, n, 1.0, a_batch[0], b_batch[0], 0.0, c_batch[0]);
    }
    return aim_dgemm_batch(0, 0, n, n, n, batch_count, 1.0,
                           a_batch, b_batch, 0.0, c_batch);
}

static int benchmark_case(int32_t n, int32_t batch_count, int32_t threads)
{
    const size_t nn = (size_t)n * (size_t)n;
    const size_t total = nn * (size_t)batch_count;
    double *a = (double *)malloc(total * sizeof(*a));
    double *b = (double *)malloc(total * sizeof(*b));
    double *c = (double *)malloc(total * sizeof(*c));
    const double **a_batch = (const double **)malloc((size_t)batch_count * sizeof(*a_batch));
    const double **b_batch = (const double **)malloc((size_t)batch_count * sizeof(*b_batch));
    double **c_batch = (double **)malloc((size_t)batch_count * sizeof(*c_batch));
    if (!a || !b || !c || !a_batch || !b_batch || !c_batch) {
        free(a);
        free(b);
        free(c);
        free(a_batch);
        free(b_batch);
        free(c_batch);
        return 0;
    }

    for (size_t i = 0; i < total; ++i) {
        a[i] = ((double)((int)(i % 97U) - 48)) / 97.0;
        b[i] = ((double)((int)(i % 89U) - 44)) / 89.0;
        c[i] = 0.0;
    }
    for (int32_t q = 0; q < batch_count; ++q) {
        size_t offset = (size_t)q * nn;
        a_batch[q] = a + offset;
        b_batch[q] = b + offset;
        c_batch[q] = c + offset;
    }

    const uint64_t work_per_call = UINT64_C(2) * (uint64_t)n * (uint64_t)n *
                                   (uint64_t)n * (uint64_t)batch_count;
    int32_t calibration_calls = work_per_call <= UINT64_C(200000) ? 32 : 1;
    double start = wall_seconds();
    for (int32_t i = 0; i < calibration_calls; ++i) {
        if (call_gemm(n, batch_count, a_batch, b_batch, c_batch) != AIM_OK) {
            free(a);
            free(b);
            free(c);
            free(a_batch);
            free(b_batch);
            free(c_batch);
            return 0;
        }
    }
    double calibration_seconds = wall_seconds() - start;
    if (!(calibration_seconds > 0.0) || !isfinite(calibration_seconds)) {
        free(a);
        free(b);
        free(c);
        free(a_batch);
        free(b_batch);
        free(c_batch);
        return 0;
    }

    const double target_seconds = 0.075;
    uint64_t iterations = (uint64_t)(target_seconds * (double)calibration_calls /
                                     calibration_seconds + 0.5);
    uint64_t work_limited_iterations = UINT64_C(50000000000) / work_per_call;
    if (work_limited_iterations == 0) work_limited_iterations = 1;
    if (iterations == 0) iterations = 1;
    if (iterations > work_limited_iterations) iterations = work_limited_iterations;
    if (iterations > UINT64_C(200000)) iterations = UINT64_C(200000);

    start = wall_seconds();
    for (uint64_t i = 0; i < iterations; ++i) {
        if (call_gemm(n, batch_count, a_batch, b_batch, c_batch) != AIM_OK) {
            free(a);
            free(b);
            free(c);
            free(a_batch);
            free(b_batch);
            free(c_batch);
            return 0;
        }
    }
    double elapsed = wall_seconds() - start;
    if (!(elapsed > 0.0) || !isfinite(elapsed)) {
        free(a);
        free(b);
        free(c);
        free(a_batch);
        free(b_batch);
        free(c_batch);
        return 0;
    }

    double checksum = 0.0;
    for (size_t i = 0; i < total; ++i) checksum += c[i];
    if (!isfinite(checksum)) {
        free(a);
        free(b);
        free(c);
        free(a_batch);
        free(b_batch);
        free(c_batch);
        return 0;
    }

    double ns_per_gemm = elapsed * 1.0e9 / ((double)iterations * (double)batch_count);
    double gflops = (double)work_per_call * (double)iterations / elapsed * 1.0e-9;
    printf("%d,%d,%d,%d,%d,%s,%llu,%.3f,%.6f,%.17g\n",
           aim_linalg_tier(), aim_linalg_int_bits(), n, batch_count, threads,
           getenv("AIM_BENCH_DYNAMIC") ? getenv("AIM_BENCH_DYNAMIC") : "unspecified",
           (unsigned long long)iterations, ns_per_gemm, gflops, checksum);

    free(a);
    free(b);
    free(c);
    free(a_batch);
    free(b_batch);
    free(c_batch);
    return 1;
}

int main(int argc, char **argv)
{
    static const int32_t dimensions[] = {4, 8, 32, 64, 128};
    static const int32_t batch_counts[] = {1, 4, 16, 64};
    char *end = NULL;
    long threads = 1;
    if (argc != 2) {
        fprintf(stderr, "usage: %s THREADS\n", argv[0]);
        return EXIT_FAILURE;
    }
    threads = strtol(argv[1], &end, 10);
    if (!end || *end != '\0' || threads < 1 || threads > INT32_MAX) {
        fprintf(stderr, "invalid thread count: %s\n", argv[1]);
        return EXIT_FAILURE;
    }

    for (size_t i = 0; i < sizeof(dimensions) / sizeof(dimensions[0]); ++i) {
        for (size_t j = 0; j < sizeof(batch_counts) / sizeof(batch_counts[0]); ++j) {
            if (!benchmark_case(dimensions[i], batch_counts[j], (int32_t)threads)) {
                fprintf(stderr, "GEMM benchmark failed at n=%d batch=%d\n",
                        (int)dimensions[i], (int)batch_counts[j]);
                return EXIT_FAILURE;
            }
        }
    }
    return EXIT_SUCCESS;
}
