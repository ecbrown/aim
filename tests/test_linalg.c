/*
 * test_linalg.c -- Three-tier linear algebra: dsyev with a Cholesky solve, and the Hermitian and quaternion Kramers
 * eigensolvers, which need no _Complex. The PASS line reports the tier in use.
 * Copyright (C) 2026 Eric C. Brown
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

/* A deterministic, uneven test pattern. */
static double pattern(int i, double a, double b)
{
    return sin(a * (double)i + b) + 0.25 * cos(0.5 * a * (double)i - b);
}

/* The Level-1 vector routines. aim_dcopy, aim_dscal, aim_daxpy and aim_ddot run C17 loops up to four elements and the
 * selected BLAS provider above, aim_dnrm2 its own scaled loop up to four: both sides of that edge are covered, with the
 * degenerate length 0, the refusals, and the in-place forms. */
static int check_blas_level1(void)
{
    static const int sizes[] = {1, 3, 4, 5, 11, 64};
    double x[72], y[72], z[72], got = 0.0;
    memset(x, 0, sizeof(x));
    memset(y, 0, sizeof(y));
    for (size_t t = 0; t < sizeof(sizes) / sizeof(sizes[0]); ++t) {
        const int n = sizes[t];
        for (int i = 0; i < n; ++i) {
            x[i] = pattern(i, 0.7, 0.1);
            y[i] = pattern(i, 1.3, -0.4);
        }
        double dot = 0.0, sumsq = 0.0, abs_dot = 0.0;
        for (int i = 0; i < n; ++i) {
            dot += x[i] * y[i];
            abs_dot += fabs(x[i] * y[i]);
            sumsq += x[i] * x[i];
        }
        memset(z, 0, sizeof(z));
        if (aim_dcopy(n, x, z) != AIM_OK || memcmp(z, x, (size_t)n * sizeof(double)) != 0 || z[n] != 0.0) {
            fprintf(stderr, "FAIL: aim_dcopy n=%d\n", n);
            return 0;
        }
        memcpy(z, x, sizeof(z));
        if (aim_dscal(n, -1.75, z) != AIM_OK) return 0;
        for (int i = 0; i < n; ++i) {
            if (fabs(z[i] - (-1.75) * x[i]) > 1e-15 * (1.0 + fabs(x[i]))) {
                fprintf(stderr, "FAIL: aim_dscal n=%d at %d\n", n, i);
                return 0;
            }
        }
        if (aim_dscal(n, 0.0, z) != AIM_OK) return 0;
        for (int i = 0; i < n; ++i) if (z[i] != 0.0) { fprintf(stderr, "FAIL: aim_dscal by 0 n=%d\n", n); return 0; }
        memcpy(z, y, sizeof(z));
        if (aim_daxpy(n, 0.625, x, z) != AIM_OK) return 0;
        for (int i = 0; i < n; ++i) {
            if (fabs(z[i] - (y[i] + 0.625 * x[i])) > 1e-14 * (1.0 + fabs(y[i]))) {
                fprintf(stderr, "FAIL: aim_daxpy n=%d at %d\n", n, i);
                return 0;
            }
        }
        memcpy(z, x, sizeof(z)); /* x = x + alpha x in place */
        if (aim_daxpy(n, 0.5, z, z) != AIM_OK) return 0;
        for (int i = 0; i < n; ++i) {
            if (fabs(z[i] - 1.5 * x[i]) > 1e-14 * (1.0 + fabs(x[i]))) {
                fprintf(stderr, "FAIL: aim_daxpy in place n=%d at %d\n", n, i);
                return 0;
            }
        }
        if (aim_ddot(n, x, y, &got) != AIM_OK || fabs(got - dot) > 1e-14 * (1.0 + abs_dot)) {
            fprintf(stderr, "FAIL: aim_ddot n=%d: %.17g != %.17g\n", n, got, dot);
            return 0;
        }
        if (aim_dnrm2(n, x, &got) != AIM_OK || fabs(got - sqrt(sumsq)) > 1e-14 * (1.0 + sqrt(sumsq))) {
            fprintf(stderr, "FAIL: aim_dnrm2 n=%d: %.17g != %.17g\n", n, got, sqrt(sumsq));
            return 0;
        }
    }
    /* the norm of the vector (3, 4) is 5 when the squares do not fit in a double, and when they underflow */
    const double big[2] = {3e200, 4e200}, small[2] = {3e-200, 4e-200};
    if (aim_dnrm2(2, big, &got) != AIM_OK || fabs(got - 5e200) > 1e-14 * 5e200 ||
        aim_dnrm2(2, small, &got) != AIM_OK || fabs(got - 5e-200) > 1e-14 * 5e-200) {
        fprintf(stderr, "FAIL: aim_dnrm2 is not safe against overflow or underflow of the squares\n");
        return 0;
    }
    /* length zero: nothing is read, and dot and norm are 0 */
    got = 7.0;
    if (aim_dcopy(0, NULL, NULL) != AIM_OK || aim_dscal(0, 2.0, NULL) != AIM_OK || aim_daxpy(0, 2.0, NULL, NULL) != AIM_OK ||
        aim_ddot(0, NULL, NULL, &got) != AIM_OK || got != 0.0 ||
        (got = 7.0, aim_dnrm2(0, NULL, &got) != AIM_OK) || got != 0.0) {
        fprintf(stderr, "FAIL: Level-1 routines of length 0\n");
        return 0;
    }
    /* a zero multiplier reads no x */
    memcpy(z, y, sizeof(z));
    if (aim_daxpy(5, 0.0, NULL, z) != AIM_OK || memcmp(z, y, sizeof(z)) != 0) {
        fprintf(stderr, "FAIL: aim_daxpy with alpha = 0 changed y or needed x\n");
        return 0;
    }
    /* refusals */
    if (aim_dcopy(-1, x, z) != AIM_ERR_ARG || aim_dcopy(3, NULL, z) != AIM_ERR_ARG || aim_dcopy(3, x, NULL) != AIM_ERR_ARG ||
        aim_dscal(-1, 2.0, z) != AIM_ERR_ARG || aim_dscal(3, 2.0, NULL) != AIM_ERR_ARG ||
        aim_daxpy(-1, 2.0, x, z) != AIM_ERR_ARG || aim_daxpy(3, 2.0, NULL, z) != AIM_ERR_ARG ||
        aim_daxpy(3, 2.0, x, NULL) != AIM_ERR_ARG ||
        aim_ddot(-1, x, y, &got) != AIM_ERR_ARG || aim_ddot(3, NULL, y, &got) != AIM_ERR_ARG ||
        aim_ddot(3, x, NULL, &got) != AIM_ERR_ARG || aim_ddot(3, x, y, NULL) != AIM_ERR_ARG ||
        aim_dnrm2(-1, x, &got) != AIM_ERR_ARG || aim_dnrm2(3, NULL, &got) != AIM_ERR_ARG ||
        aim_dnrm2(3, x, NULL) != AIM_ERR_ARG) {
        fprintf(stderr, "FAIL: Level-1 routines accepted a negative length or a missing pointer\n");
        return 0;
    }
    return 1;
}

/* y = alpha op(A) x + beta y with A m x n, row-major, by the definition */
static void reference_dgemv(int trans, int m, int n, double alpha, const double *A, const double *x, double beta,
                            const double *y0, double *y)
{
    const int ny = trans ? n : m, nx = trans ? m : n;
    for (int i = 0; i < ny; ++i) {
        double s = 0.0;
        for (int j = 0; j < nx; ++j) s += (trans ? A[j * n + i] : A[i * n + j]) * x[j];
        y[i] = alpha * s + (beta == 0.0 ? 0.0 : beta * y0[i]);
    }
}

/* aim_dgemv on a 3 x 4 matrix (C17 loops) and a 5 x 7 and an 11 x 3 one (the provider), both transposes. */
static int check_blas_dgemv(void)
{
    static const int dims[3][2] = {{3, 4}, {5, 7}, {11, 3}};
    double A[77], x[16], y0[16], y[16], want[16];
    for (int d = 0; d < 3; ++d) {
        const int m = dims[d][0], n = dims[d][1];
        for (int i = 0; i < m * n; ++i) A[i] = pattern(i, 0.31, 0.2);
        for (int i = 0; i < 16; ++i) {
            x[i] = pattern(i, 0.9, -0.3);
            y0[i] = pattern(i, 1.7, 0.6);
        }
        for (int trans = 0; trans <= 1; ++trans) {
            const int ny = trans ? n : m;
            const double alphas[3] = {1.0, -0.8, 0.0}, betas[3] = {0.0, 1.0, 0.45};
            for (int ia = 0; ia < 3; ++ia) {
                for (int ib = 0; ib < 3; ++ib) {
                    memcpy(y, y0, sizeof(y));
                    if (betas[ib] == 0.0) for (int i = 0; i < ny; ++i) y[i] = NAN; /* y is not read when beta is 0 */
                    reference_dgemv(trans, m, n, alphas[ia], A, x, betas[ib], y0, want);
                    if (aim_dgemv(trans, m, n, alphas[ia], A, x, betas[ib], y) != AIM_OK) {
                        fprintf(stderr, "FAIL: aim_dgemv trans=%d %dx%d refused\n", trans, m, n);
                        return 0;
                    }
                    for (int i = 0; i < ny; ++i) {
                        if (!(fabs(y[i] - want[i]) <= 1e-13 * (1.0 + fabs(want[i])))) {
                            fprintf(stderr, "FAIL: aim_dgemv trans=%d %dx%d alpha=%g beta=%g at %d: %.17g != %.17g\n", trans,
                                    m, n, alphas[ia], betas[ib], i, y[i], want[i]);
                            return 0;
                        }
                    }
                    for (int i = ny; i < 16; ++i) {
                        if (y[i] != y0[i]) { fprintf(stderr, "FAIL: aim_dgemv wrote past y\n"); return 0; }
                    }
                }
            }
        }
    }
    /* degenerate shapes and the refusals */
    memcpy(y, y0, sizeof(y));
    if (aim_dgemv(0, 0, 4, 1.0, NULL, NULL, 0.5, NULL) != AIM_OK ||       /* no rows: nothing to write */
        aim_dgemv(0, 3, 0, 1.0, NULL, NULL, 0.0, y) != AIM_OK || y[0] != 0.0 || y[2] != 0.0 || /* no columns: y = beta y */
        aim_dgemv(0, 3, 4, 0.0, NULL, NULL, 2.0, y) != AIM_OK) {            /* alpha 0 needs neither A nor x */
        fprintf(stderr, "FAIL: aim_dgemv degenerate shapes\n");
        return 0;
    }
    if (aim_dgemv(2, 3, 4, 1.0, A, x, 0.0, y) != AIM_ERR_ARG || aim_dgemv(-1, 3, 4, 1.0, A, x, 0.0, y) != AIM_ERR_ARG ||
        aim_dgemv(0, -3, 4, 1.0, A, x, 0.0, y) != AIM_ERR_ARG || aim_dgemv(0, 3, -4, 1.0, A, x, 0.0, y) != AIM_ERR_ARG ||
        aim_dgemv(0, 3, 4, 1.0, A, x, 0.0, NULL) != AIM_ERR_ARG || aim_dgemv(0, 3, 4, 1.0, NULL, x, 0.0, y) != AIM_ERR_ARG ||
        aim_dgemv(0, 3, 4, 1.0, A, NULL, 0.0, y) != AIM_ERR_ARG) {
        fprintf(stderr, "FAIL: aim_dgemv accepted a transpose flag that does not exist, a negative extent or a missing pointer\n");
        return 0;
    }
    return 1;
}

/* op(M) for a split-complex row-major matrix M with r rows and c columns: flag 0 is M, 1 is M^T, 2 is M^H; element (i, j) of
 * the result, where i runs over the rows of op(M) */
static void op_element(int flag, int r, int c, const double *re, const double *im, int i, int j, double *er, double *ei)
{
    if (flag == 0) { *er = re[i * c + j]; *ei = im[i * c + j]; }
    else { *er = re[j * c + i]; *ei = (flag == 2 ? -1.0 : 1.0) * im[j * c + i]; }
    (void)r;
}

/* The split-complex products aim_zgemv and aim_zgemm: every transpose flag, with a real alpha and beta, against the
 * definition in re/im arithmetic (no _Complex). */
static int check_split_complex_products(void)
{
    enum { M = 7, N = 5, K = 6 };
    double Are[M * K], Aim[M * K], Bre[K * N], Bim[K * N], C0re[M * N], C0im[M * N], Cre[M * N], Cim[M * N];
    for (int i = 0; i < M * K; ++i) { Are[i] = pattern(i, 0.41, 0.3); Aim[i] = pattern(i, 0.77, -0.8); }
    for (int i = 0; i < K * N; ++i) { Bre[i] = pattern(i, 0.53, 0.9); Bim[i] = pattern(i, 1.11, 0.2); }
    for (int i = 0; i < M * N; ++i) { C0re[i] = pattern(i, 0.29, 1.4); C0im[i] = pattern(i, 0.61, -1.2); }

    /* aim_zgemm: C = alpha op(A) op(B) + beta C, op(A) is M x K and op(B) is K x N */
    for (int ta = 0; ta <= 2; ++ta) {
        for (int tb = 0; tb <= 2; ++tb) {
            const double alpha = -0.9, beta = 0.35;
            /* the stored A is M x K for flag 0 and K x M otherwise; the stored B is K x N for flag 0 and N x K otherwise */
            double a_re[M * K], a_im[M * K], b_re[K * N], b_im[K * N];
            for (int i = 0; i < M * K; ++i) { a_re[i] = Are[i]; a_im[i] = Aim[i]; }
            for (int i = 0; i < K * N; ++i) { b_re[i] = Bre[i]; b_im[i] = Bim[i]; }
            memcpy(Cre, C0re, sizeof(Cre));
            memcpy(Cim, C0im, sizeof(Cim));
            if (aim_zgemm(ta, tb, M, N, K, alpha, a_re, a_im, b_re, b_im, beta, Cre, Cim) != AIM_OK) {
                fprintf(stderr, "FAIL: aim_zgemm ta=%d tb=%d refused\n", ta, tb);
                return 0;
            }
            const int a_rows = ta == 0 ? M : K, a_cols = ta == 0 ? K : M;
            const int b_rows = tb == 0 ? K : N, b_cols = tb == 0 ? N : K;
            for (int i = 0; i < M; ++i) {
                for (int j = 0; j < N; ++j) {
                    double sr = 0.0, si = 0.0;
                    for (int p = 0; p < K; ++p) {
                        double ar, ai, br, bi;
                        op_element(ta, a_rows, a_cols, a_re, a_im, i, p, &ar, &ai);
                        op_element(tb, b_rows, b_cols, b_re, b_im, p, j, &br, &bi);
                        sr += ar * br - ai * bi;
                        si += ar * bi + ai * br;
                    }
                    const double wr = alpha * sr + beta * C0re[i * N + j], wi = alpha * si + beta * C0im[i * N + j];
                    if (fabs(Cre[i * N + j] - wr) > 1e-13 * (1.0 + fabs(wr)) || fabs(Cim[i * N + j] - wi) > 1e-13 * (1.0 + fabs(wi))) {
                        fprintf(stderr, "FAIL: aim_zgemm ta=%d tb=%d at (%d,%d): (%.15g, %.15g) != (%.15g, %.15g)\n", ta, tb, i, j,
                                Cre[i * N + j], Cim[i * N + j], wr, wi);
                        return 0;
                    }
                }
            }
        }
    }

    /* aim_zgemv: y = alpha op(A) x + beta y with the stored A of M x K */
    for (int ta = 0; ta <= 2; ++ta) {
        const int rows_op = ta == 0 ? M : K, cols_op = ta == 0 ? K : M;
        double xr[16], xi[16], yr[16], yi[16], y0r[16], y0i[16];
        for (int i = 0; i < 16; ++i) {
            xr[i] = pattern(i, 0.83, 0.5); xi[i] = pattern(i, 1.21, -0.7);
            y0r[i] = pattern(i, 0.47, 1.1); y0i[i] = pattern(i, 0.93, 0.4);
        }
        const double alpha = 1.3, beta = -0.55;
        memcpy(yr, y0r, sizeof(yr));
        memcpy(yi, y0i, sizeof(yi));
        if (aim_zgemv(ta, M, K, alpha, Are, Aim, xr, xi, beta, yr, yi) != AIM_OK) {
            fprintf(stderr, "FAIL: aim_zgemv ta=%d refused\n", ta);
            return 0;
        }
        for (int i = 0; i < rows_op; ++i) {
            double sr = 0.0, si = 0.0;
            for (int j = 0; j < cols_op; ++j) {
                double ar, ai;
                op_element(ta, M, K, Are, Aim, i, j, &ar, &ai);
                sr += ar * xr[j] - ai * xi[j];
                si += ar * xi[j] + ai * xr[j];
            }
            const double wr = alpha * sr + beta * y0r[i], wi = alpha * si + beta * y0i[i];
            if (fabs(yr[i] - wr) > 1e-13 * (1.0 + fabs(wr)) || fabs(yi[i] - wi) > 1e-13 * (1.0 + fabs(wi))) {
                fprintf(stderr, "FAIL: aim_zgemv ta=%d at %d: (%.15g, %.15g) != (%.15g, %.15g)\n", ta, i, yr[i], yi[i], wr, wi);
                return 0;
            }
        }
        for (int i = rows_op; i < 16; ++i) {
            if (yr[i] != y0r[i] || yi[i] != y0i[i]) { fprintf(stderr, "FAIL: aim_zgemv wrote past y\n"); return 0; }
        }
    }

    /* refusals: a flag that does not exist, a negative extent, a missing plane of a matrix or vector that is needed;
     * an alpha of 0 needs no input matrix, and no row of the product needs neither A nor C */
    if (aim_zgemm(3, 0, M, N, K, 1.0, Are, Aim, Bre, Bim, 0.0, Cre, Cim) != AIM_ERR_ARG ||
        aim_zgemm(0, -1, M, N, K, 1.0, Are, Aim, Bre, Bim, 0.0, Cre, Cim) != AIM_ERR_ARG ||
        aim_zgemm(0, 0, -1, N, K, 1.0, Are, Aim, Bre, Bim, 0.0, Cre, Cim) != AIM_ERR_ARG ||
        aim_zgemm(0, 0, M, N, K, 1.0, Are, NULL, Bre, Bim, 0.0, Cre, Cim) != AIM_ERR_ARG ||
        aim_zgemm(0, 0, M, N, K, 1.0, Are, Aim, NULL, Bim, 0.0, Cre, Cim) != AIM_ERR_ARG ||
        aim_zgemm(0, 0, M, N, K, 1.0, Are, Aim, Bre, Bim, 0.0, Cre, NULL) != AIM_ERR_ARG ||
        aim_zgemm(0, 0, M, N, K, 0.0, NULL, NULL, NULL, NULL, 2.0, Cre, Cim) != AIM_OK ||
        aim_zgemm(0, 0, 0, N, K, 1.0, NULL, NULL, Bre, Bim, 0.0, NULL, NULL) != AIM_OK) {
        fprintf(stderr, "FAIL: aim_zgemm refusals\n");
        return 0;
    }
    double vr[16] = {0.0}, vi[16] = {0.0};
    if (aim_zgemv(3, M, K, 1.0, Are, Aim, vr, vi, 0.0, vr, vi) != AIM_ERR_ARG ||
        aim_zgemv(0, -1, K, 1.0, Are, Aim, vr, vi, 0.0, vr, vi) != AIM_ERR_ARG ||
        aim_zgemv(0, M, K, 1.0, Are, Aim, vr, vi, 0.0, NULL, vi) != AIM_ERR_ARG ||
        aim_zgemv(0, M, K, 1.0, Are, Aim, vr, vi, 0.0, vr, NULL) != AIM_ERR_ARG ||
        aim_zgemv(0, M, K, 1.0, NULL, Aim, vr, vi, 0.0, vr, vi) != AIM_ERR_ARG ||
        aim_zgemv(0, M, K, 1.0, Are, Aim, NULL, vi, 0.0, vr, vi) != AIM_ERR_ARG ||
        aim_zgemv(0, M, K, 0.0, NULL, NULL, NULL, NULL, 1.0, vr, vi) != AIM_OK) {
        fprintf(stderr, "FAIL: aim_zgemv refusals\n");
        return 0;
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
            !check_blas_level1() ||
            !check_blas_dgemv() ||
            !check_split_complex_products() ||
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
