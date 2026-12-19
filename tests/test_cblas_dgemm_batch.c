/*
 * test_cblas_dgemm_batch.c — Direct regression coverage for the optional
 * grouped CBLAS DGEMM entry point.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>

#if defined(AIM_TEST_BATCH_MKL)
#include <mkl.h>
typedef MKL_INT aim_test_blas_int;
#else
#include <cblas.h>
typedef blasint aim_test_blas_int;
#endif

static int check_value(const char *case_name, int matrix, size_t element,
                       double actual, double expected)
{
    double tolerance = 2.0e-12 * (1.0 + fabs(expected));
    if (!isfinite(actual) || fabs(actual - expected) > tolerance) {
        fprintf(stderr,
                "%s: matrix %d element %zu: got %.17g, expected %.17g\n",
                case_name, matrix, element, actual, expected);
        return 1;
    }
    return 0;
}

static void fill_values(double *values, size_t count, unsigned int seed)
{
    for (size_t i = 0; i < count; ++i) {
        seed = seed * 1664525U + 1013904223U;
        values[i] = ((double)((seed >> 8) % 2001U) - 1000.0) / 257.0;
    }
}

static int check_singleton(enum CBLAS_TRANSPOSE trans_a,
                           enum CBLAS_TRANSPOSE trans_b, double beta)
{
    aim_test_blas_int dim[1] = {3};
    aim_test_blas_int group_size[1] = {1};
    double alpha[1] = {1.25};
    double betas[1] = {beta};
    double a[9], b[9], actual[9], expected[9];
    const double *a_ptr[1] = {a};
    const double *b_ptr[1] = {b};
    double *actual_ptr[1] = {actual};
    enum CBLAS_TRANSPOSE ta[1] = {trans_a};
    enum CBLAS_TRANSPOSE tb[1] = {trans_b};
    const char *case_name = beta == 0.0 ? "singleton beta=0" : "singleton beta!=0";

    fill_values(a, 9, 31U);
    fill_values(b, 9, 79U);
    fill_values(actual, 9, 113U);
    for (size_t i = 0; i < 9; ++i) expected[i] = actual[i];
    if (beta == 0.0) {
        for (size_t i = 0; i < 9; ++i) actual[i] = NAN;
    }

    cblas_dgemm_batch(CblasRowMajor, ta, tb, dim, dim, dim, alpha,
                      a_ptr, dim, b_ptr, dim, betas, actual_ptr, dim,
                      (aim_test_blas_int)1, group_size);
    cblas_dgemm(CblasRowMajor, trans_a, trans_b, 3, 3, 3, alpha[0],
                a, trans_a == CblasNoTrans ? 3 : 3,
                b, trans_b == CblasNoTrans ? 3 : 3, beta, expected, 3);

    for (size_t i = 0; i < 9; ++i) {
        if (check_value(case_name, 0, i, actual[i], expected[i])) return 1;
    }
    return 0;
}

static int check_same_group(void)
{
    aim_test_blas_int dim[1] = {3};
    aim_test_blas_int lda[1] = {3};
    aim_test_blas_int group_size[1] = {4};
    double alpha[1] = {-0.75};
    double beta[1] = {0.5};
    double a[4][9], b[4][9], actual[4][9], expected[4][9];
    const double *a_ptr[4], *b_ptr[4];
    double *actual_ptr[4];
    enum CBLAS_TRANSPOSE ta[1] = {CblasNoTrans};
    enum CBLAS_TRANSPOSE tb[1] = {CblasTrans};

    for (int q = 0; q < 4; ++q) {
        fill_values(a[q], 9, (unsigned int)(151 + q));
        fill_values(b[q], 9, (unsigned int)(239 + q));
        fill_values(actual[q], 9, (unsigned int)(331 + q));
        for (size_t i = 0; i < 9; ++i) expected[q][i] = actual[q][i];
        a_ptr[q] = a[q];
        b_ptr[q] = b[q];
        actual_ptr[q] = actual[q];
    }

    cblas_dgemm_batch(CblasRowMajor, ta, tb, dim, dim, dim, alpha,
                      a_ptr, lda, b_ptr, lda, beta, actual_ptr, lda,
                      (aim_test_blas_int)1, group_size);
    for (int q = 0; q < 4; ++q) {
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, 3, 3, 3,
                    alpha[0], a[q], 3, b[q], 3, beta[0], expected[q], 3);
        for (size_t i = 0; i < 9; ++i) {
            if (check_value("one group of four", q, i, actual[q][i], expected[q][i])) return 1;
        }
    }
    return 0;
}

static int check_multiple_groups(void)
{
    aim_test_blas_int m[2] = {2, 3};
    aim_test_blas_int n[2] = {3, 2};
    aim_test_blas_int k[2] = {4, 3};
    aim_test_blas_int lda[2] = {4, 3};
    aim_test_blas_int ldb[2] = {3, 2};
    aim_test_blas_int ldc[2] = {3, 2};
    aim_test_blas_int group_size[2] = {2, 1};
    double alpha[2] = {1.25, -0.5};
    double beta[2] = {0.0, 0.25};
    double a[3][16], b[3][16], actual[3][16], expected[3][16];
    const double *a_ptr[3], *b_ptr[3];
    double *actual_ptr[3];
    enum CBLAS_TRANSPOSE ta[2] = {CblasNoTrans, CblasTrans};
    enum CBLAS_TRANSPOSE tb[2] = {CblasNoTrans, CblasNoTrans};

    for (int q = 0; q < 3; ++q) {
        fill_values(a[q], 16, (unsigned int)(401 + q));
        fill_values(b[q], 16, (unsigned int)(503 + q));
        fill_values(actual[q], 16, (unsigned int)(607 + q));
        for (size_t i = 0; i < 16; ++i) expected[q][i] = actual[q][i];
        a_ptr[q] = a[q];
        b_ptr[q] = b[q];
        actual_ptr[q] = actual[q];
    }
    for (size_t i = 0; i < 6; ++i) actual[0][i] = NAN;
    for (size_t i = 0; i < 6; ++i) actual[1][i] = NAN;

    cblas_dgemm_batch(CblasRowMajor, ta, tb, m, n, k, alpha,
                      a_ptr, lda, b_ptr, ldb, beta, actual_ptr, ldc,
                      (aim_test_blas_int)2, group_size);

    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, 2, 3, 4,
                alpha[0], a[0], lda[0], b[0], ldb[0], 0.0, expected[0], ldc[0]);
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, 2, 3, 4,
                alpha[0], a[1], lda[0], b[1], ldb[0], 0.0, expected[1], ldc[0]);
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, 3, 2, 3,
                alpha[1], a[2], lda[1], b[2], ldb[1], beta[1], expected[2], ldc[1]);

    for (int q = 0; q < 3; ++q) {
        for (size_t i = 0; i < 6; ++i) {
            if (check_value("two groups of different shapes", q, i, actual[q][i], expected[q][i])) return 1;
        }
    }
    return 0;
}

int main(void)
{
    if (check_singleton(CblasNoTrans, CblasNoTrans, 0.0) ||
        check_singleton(CblasNoTrans, CblasNoTrans, 0.5) ||
        check_singleton(CblasTrans, CblasNoTrans, 0.0) ||
        check_singleton(CblasNoTrans, CblasTrans, 0.0) ||
        check_same_group() || check_multiple_groups()) {
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
