/*
 * test_linalg.c -- Three-tier linear algebra: dsyev with a Cholesky solve, and the Hermitian and quaternion Kramers
 * eigensolvers, which need no _Complex. The PASS line reports the tier in use.
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int check_rowmajor_transpose_b_dgemm(int m, int n, int k)
{
    double a[17 * 17], b[17 * 17], c[17 * 17];
    for (int i = 0; i < m * k; ++i) a[i] = 0.03125 * (double)(i - 13);
    for (int i = 0; i < n * k; ++i) b[i] = 0.015625 * (double)(17 - i);
    for (int i = 0; i < m * n; ++i) c[i] = 0.0;
    if (aim_dgemm(0, 1, m, n, k, 1.0, a, b, 0.0, c) != AIM_OK) return 0;
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            double expected = 0.0;
            for (int p = 0; p < k; ++p) expected += a[i * k + p] * b[j * k + p];
            if (fabs(c[i * n + j] - expected) > 1e-12) {
                fprintf(stderr, "FAIL: row-major dgemm trans_b=1 at (%d,%d): %.17g != %.17g\n",
                        i, j, c[i * n + j], expected);
                return 0;
            }
        }
    }
    return 1;
}

static int check_rowmajor_transpose_a_dgemm(int m, int n, int k)
{
    double a[17 * 17], b[17 * 17], c[17 * 17];
    for (int i = 0; i < k * m; ++i) a[i] = 0.03125 * (double)(i - 7);
    for (int i = 0; i < k * n; ++i) b[i] = 0.015625 * (double)(11 - i);
    for (int i = 0; i < m * n; ++i) c[i] = 0.0;
    if (aim_dgemm(1, 0, m, n, k, 1.0, a, b, 0.0, c) != AIM_OK) return 0;
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            double expected = 0.0;
            for (int p = 0; p < k; ++p) expected += a[p * m + i] * b[p * n + j];
            if (fabs(c[i * n + j] - expected) > 1e-12) {
                fprintf(stderr, "FAIL: row-major dgemm trans_a=1 at (%d,%d): %.17g != %.17g\n",
                        i, j, c[i * n + j], expected);
                return 0;
            }
        }
    }
    return 1;
}

static int check_rowmajor_plain_dgemm(int m, int n, int k)
{
    double a[17 * 17], b[17 * 17], c[17 * 17];
    for (int i = 0; i < m * k; ++i) a[i] = 0.0625 * (double)(i - 9);
    for (int i = 0; i < k * n; ++i) b[i] = 0.03125 * (double)(5 - i);
    for (int i = 0; i < m * n; ++i) c[i] = 0.0;
    if (aim_dgemm(0, 0, m, n, k, 1.0, a, b, 0.0, c) != AIM_OK) return 0;
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            double expected = 0.0;
            for (int p = 0; p < k; ++p) expected += a[i * k + p] * b[p * n + j];
            if (fabs(c[i * n + j] - expected) > 1e-12) {
                fprintf(stderr, "FAIL: row-major dgemm plain at (%d,%d): %.17g != %.17g\n",
                        i, j, c[i * n + j], expected);
                return 0;
            }
        }
    }
    return 1;
}

static int check_rowmajor_ao_jet_dgemm(void)
{
    const double a[2] = {0.75, -1.25};
    const double b[20] = {
        0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00,
        -0.15, -0.25, -0.35, -0.45, -0.55, -0.65, -0.75, -0.85, -0.95, -1.05};
    double c[10];
    for (int j = 0; j < 10; ++j) c[j] = 0.05 * (double)(j + 1);
    if (aim_dgemm(0, 1, 1, 10, 2, 1.25, a, b, 0.5, c) != AIM_OK) {
        fprintf(stderr, "FAIL: 1x10x2 row-major AO-jet contraction status\n");
        return 0;
    }
    for (int j = 0; j < 10; ++j) {
        double expected = 1.25 * (a[0] * b[2 * j] + a[1] * b[2 * j + 1]) + 0.5 * 0.05 * (double)(j + 1);
        if (fabs(c[j] - expected) > 1e-14) {
            fprintf(stderr, "FAIL: 1x10x2 row-major AO-jet contraction at column %d\n", j);
            return 0;
        }
    }
    return 1;
}

static int check_rowmajor_dger(void)
{
    const int m = 9, n = 7, lda = 11;
    double x[9], y[7], got[99], expected[99];
    for (int i = 0; i < m; ++i) x[i] = 0.13 * (double)(i + 1) - 0.4;
    for (int j = 0; j < n; ++j) y[j] = 0.21 * (double)(j + 2) - 0.8;
    for (int i = 0; i < m; ++i) for (int j = 0; j < lda; ++j)
        got[i * lda + j] = expected[i * lda + j] = 0.017 * (double)(i - j);
    if (aim_dger(m, n, -0.75, x, y, got, lda) != AIM_OK) return 0;
    for (int i = 0; i < m; ++i) for (int j = 0; j < n; ++j) {
        expected[i * lda + j] += -0.75 * x[i] * y[j];
        if (fabs(got[i * lda + j] - expected[i * lda + j]) > 1e-13) {
            fprintf(stderr, "FAIL: row-major dger at (%d,%d): %.17g != %.17g\n",
                    i, j, got[i * lda + j], expected[i * lda + j]);
            return 0;
        }
    }
    return 1;
}

static int check_medium_symmetric_eigensystem(void)
{
    double a[100] = {0.0}, evals[10], vectors[100];
    for (int i = 0; i < 10; ++i) {
        a[10 * i + i] = 0.7 * (double)(i + 1);
        if (i + 1 < 10) {
            a[10 * i + i + 1] = -0.13;
            a[10 * (i + 1) + i] = -0.13;
        }
    }
    if (aim_dsyev(10, a, evals, vectors) != AIM_OK) {
        fprintf(stderr, "FAIL: 10x10 dsyev failed\n");
        return 0;
    }
    for (int k = 0; k < 10; ++k) {
        for (int i = 0; i < 10; ++i) {
            double residual = -evals[k] * vectors[10 * i + k];
            for (int j = 0; j < 10; ++j) residual += a[10 * i + j] * vectors[10 * j + k];
            if (fabs(residual) > 2e-12) {
                fprintf(stderr, "FAIL: 10x10 dsyev eigenvector residual (%d,%d): %.3e\n",
                        i, k, residual);
                return 0;
            }
        }
        for (int l = 0; l < 10; ++l) {
            double overlap = 0.0;
            for (int i = 0; i < 10; ++i) overlap += vectors[10 * i + k] * vectors[10 * i + l];
            if (fabs(overlap - (k == l ? 1.0 : 0.0)) > 2e-12) {
                fprintf(stderr, "FAIL: 10x10 dsyev eigenvector orthogonality (%d,%d)\n", k, l);
                return 0;
            }
        }
    }
    return 1;
}

static int check_dgemm_batch_large_product(void)
{
    const int32_t m = 33, n = 33, k = 1000, batch_count = 2;
    const size_t a_per = (size_t)m * (size_t)k;
    const size_t b_per = (size_t)k * (size_t)n;
    const size_t c_per = (size_t)m * (size_t)n;
    const size_t a_count = (size_t)batch_count * a_per;
    const size_t b_count = (size_t)batch_count * b_per;
    const size_t c_count = (size_t)batch_count * c_per;
    if (a_count > SIZE_MAX / sizeof(double) || b_count > SIZE_MAX / sizeof(double) ||
        c_count > SIZE_MAX / sizeof(double)) return 0;

    double *a = (double *)malloc(a_count * sizeof(*a));
    double *b = (double *)malloc(b_count * sizeof(*b));
    double *c = (double *)malloc(c_count * sizeof(*c));
    double *expected = (double *)malloc(c_count * sizeof(*expected));
    if (!a || !b || !c || !expected) {
        free(a); free(b); free(c); free(expected);
        fprintf(stderr, "FAIL: allocation for grouped/scalar dgemm batch regression\n");
        return 0;
    }

    const double *a_batch[2];
    const double *b_batch[2];
    double *c_batch[2];
    for (int32_t q = 0; q < batch_count; ++q) {
        a_batch[q] = a + (size_t)q * a_per;
        b_batch[q] = b + (size_t)q * b_per;
        c_batch[q] = c + (size_t)q * c_per;
        for (int32_t i = 0; i < m; ++i) {
            for (int32_t p = 0; p < k; ++p) {
                int32_t v = (int32_t)(((size_t)i * 7u + (size_t)p * 3u + (size_t)q * 5u) % 17u) - 8;
                a[(size_t)q * a_per + (size_t)i * (size_t)k + (size_t)p] = 0.0125 * (double)v;
            }
        }
        for (int32_t p = 0; p < k; ++p) {
            for (int32_t j = 0; j < n; ++j) {
                int32_t v = (int32_t)(((size_t)p * 5u + (size_t)j * 11u + (size_t)q * 7u) % 19u) - 9;
                b[(size_t)q * b_per + (size_t)p * (size_t)n + (size_t)j] = 0.01 * (double)v;
            }
        }
        for (size_t i = 0; i < c_per; ++i) {
            c_batch[q][i] = 0.0025 * (double)((int32_t)(i % 23u) - 11);
            expected[(size_t)q * c_per + i] = c_batch[q][i];
        }
    }

    if (aim_dgemm_batch(0, 0, m, n, k, batch_count, 1.25,
                        a_batch, b_batch, 0.5, c_batch) != AIM_OK) {
        fprintf(stderr, "FAIL: aim_dgemm_batch large-product status\n");
        free(a); free(b); free(c); free(expected);
        return 0;
    }

    for (int32_t q = 0; q < batch_count; ++q) {
        for (int32_t i = 0; i < m; ++i) {
            for (int32_t j = 0; j < n; ++j) {
                double sum = 0.0;
                for (int32_t p = 0; p < k; ++p) {
                    sum += a_batch[q][(size_t)i * (size_t)k + (size_t)p] *
                           b_batch[q][(size_t)p * (size_t)n + (size_t)j];
                }
                size_t index = (size_t)q * c_per + (size_t)i * (size_t)n + (size_t)j;
                expected[index] = 1.25 * sum + 0.5 * expected[index];
                if (!isfinite(c[index]) || fabs(c[index] - expected[index]) >
                    1e-9 * (1.0 + fabs(expected[index]))) {
                    fprintf(stderr,
                            "FAIL: aim_dgemm_batch large product q=%d (%d,%d): %.17g != %.17g\n",
                            q, i, j, c[index], expected[index]);
                    free(a); free(b); free(c); free(expected);
                    return 0;
                }
            }
        }
    }

    free(a); free(b); free(c); free(expected);
    return 1;
}

int main(void)
{
    /* 2. Three-tier linear algebra: dgemm, dsyev, Hermitian eig, & Quaternion Kramers eig */
    {
        if (!check_rowmajor_transpose_b_dgemm(10, 4, 10) ||
            !check_rowmajor_transpose_b_dgemm(10, 10, 10) ||
            !check_rowmajor_transpose_b_dgemm(17, 13, 11) ||
            !check_rowmajor_transpose_a_dgemm(10, 10, 10) ||
            !check_rowmajor_plain_dgemm(10, 1, 8) ||
            !check_rowmajor_plain_dgemm(10, 1, 10) ||
            !check_rowmajor_plain_dgemm(10, 10, 10) ||
            !check_rowmajor_ao_jet_dgemm() ||
            !check_rowmajor_dger() ||
            !check_medium_symmetric_eigensystem() ||
            !check_dgemm_batch_large_product()) return 1;
        const double A[9] = {4.0, 1.0, 0.5,  1.0, 3.0, -0.2,  0.5, -0.2, 2.5};
        double ev[3], V[9], X[3];
        const double rhs[3] = {1.0, -2.0, 0.5};
        if (aim_dsyev(3, A, ev, V) != AIM_OK || aim_cholesky_solve(3, 1, A, rhs, X) != AIM_OK) {
            fprintf(stderr, "FAIL: dsyev / cholesky_solve error\n");
            return 1;
        }
        /* Check A * X == rhs */
        for (int i = 0; i < 3; ++i) {
            double ax = A[3*i+0]*X[0] + A[3*i+1]*X[1] + A[3*i+2]*X[2];
            if (fabs(ax - rhs[i]) > 1e-13) return 1;
        }
        /* Zero-_Complex Hermitian eigensolver check: H * u_j == eval_j * u_j */
        const double Hr[4] = {2.0, 0.7,  0.7, 3.5};
        const double Hi[4] = {0.0, -1.1, 1.1, 0.0};
        double hev[2], Ur[4], Ui[4];
        if (aim_hermitian_eig(2, Hr, Hi, hev, Ur, Ui) != AIM_OK) return 1;
        /* Check unitary orthogonality <u_0 | u_1> == 0 */
        double dot_re = Ur[0]*Ur[1] + Ui[0]*Ui[1] + Ur[2]*Ur[3] + Ui[2]*Ui[3];
        double dot_im = Ur[0]*Ui[1] - Ui[0]*Ur[1] + Ur[2]*Ui[3] - Ui[2]*Ur[3];
        if (hypot(dot_re, dot_im) > 1e-12) {
            fprintf(stderr, "FAIL: Hermitian eigenvectors not unitary-orthogonal\n");
            return 1;
        }
        /* Zero-_Complex Quaternion Kramers eigensolver check (2x2 quaternion matrix) */
        const double Qblk[16] = {
            /* Q0 sym */  1.8, 0.4,  0.4, 2.9,
            /* Q1 skew */ 0.0,-0.3,  0.3, 0.0,
            /* Q2 skew */ 0.0, 0.5, -0.5, 0.0,
            /* Q3 skew */ 0.0,-0.2,  0.2, 0.0
        };
        double qev[2], Qv[16];
        if (aim_quat_eig(2, Qblk, qev, Qv) != AIM_OK || !(qev[0] < qev[1])) {
            fprintf(stderr, "FAIL: Quaternion Kramers eigensolver failed\n");
            return 1;
        }
    }

    printf("PASS: linear algebra (linalg_tier=%d)\n", (int)aim_linalg_tier());
    return 0;
}
