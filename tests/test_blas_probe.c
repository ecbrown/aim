/*
 * test_blas_probe.c — Runtime 32-bit (LP64) vs 64-bit (ILP64) BLAS/LAPACK sentinel probe test.
 *
 * Linked directly with src/aim_linalg.c against mock Fortran BLAS/LAPACK symbols whose
 * DGEMM, DDOT, and DSYEV INTEGER widths can be selected independently.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if AIM_MOCK_BLAS_BITS == 32
typedef int32_t mock_blas_int;
#elif AIM_MOCK_BLAS_BITS == 64
typedef int64_t mock_blas_int;
#else
#  error "AIM_MOCK_BLAS_BITS must be 32 or 64"
#endif

#ifndef AIM_MOCK_DGEMM_BITS
#  define AIM_MOCK_DGEMM_BITS AIM_MOCK_BLAS_BITS
#endif
#ifndef AIM_MOCK_DDOT_BITS
#  define AIM_MOCK_DDOT_BITS AIM_MOCK_BLAS_BITS
#endif
#ifndef AIM_MOCK_DSYEV_BITS
#  define AIM_MOCK_DSYEV_BITS AIM_MOCK_BLAS_BITS
#endif
#if (AIM_MOCK_DGEMM_BITS != 32 && AIM_MOCK_DGEMM_BITS != 64) || \
    (AIM_MOCK_DDOT_BITS != 32 && AIM_MOCK_DDOT_BITS != 64) || \
    (AIM_MOCK_DSYEV_BITS != 32 && AIM_MOCK_DSYEV_BITS != 64)
#  error "Mock BLAS/LAPACK entry widths must be 32 or 64"
#endif

static int64_t mock_read_integer(const void *address, int bits)
{
    if (bits == 32) {
        int32_t value;
        memcpy(&value, address, sizeof(value));
        return value;
    }
    int64_t value;
    memcpy(&value, address, sizeof(value));
    return value;
}

static void mock_write_integer(void *address, int bits, int64_t value)
{
    if (bits == 32) {
        int32_t value32 = (int32_t)value;
        memcpy(address, &value32, sizeof(value32));
        return;
    }
    memcpy(address, &value, sizeof(value));
}

static int mock_dgemm_calls;

void dgemm_(
    const char *transa, const char *transb,
    const void *m, const void *n, const void *k,
    const double *alpha, const double *a, const void *lda,
    const double *b, const void *ldb,
    const double *beta, double *c, const void *ldc,
    size_t ta_len, size_t tb_len)
{
    ++mock_dgemm_calls;
#ifdef AIM_MOCK_DGEMM_MUST_NOT_BE_CALLED
    (void)transa; (void)transb; (void)m; (void)n; (void)k; (void)alpha; (void)a; (void)lda;
    (void)b; (void)ldb; (void)beta; (void)c; (void)ldc; (void)ta_len; (void)tb_len;
    return;
#else
    (void)ta_len; (void)tb_len;
    int64_t mm = mock_read_integer(m, AIM_MOCK_DGEMM_BITS);
    int64_t nn = mock_read_integer(n, AIM_MOCK_DGEMM_BITS);
    int64_t kk = mock_read_integer(k, AIM_MOCK_DGEMM_BITS);
    int64_t la = mock_read_integer(lda, AIM_MOCK_DGEMM_BITS);
    int64_t lb = mock_read_integer(ldb, AIM_MOCK_DGEMM_BITS);
    int64_t lc = mock_read_integer(ldc, AIM_MOCK_DGEMM_BITS);
    int ta = (transa[0] == 'T' || transa[0] == 't');
    int tb = (transb[0] == 'T' || transb[0] == 't');
    for (int64_t j = 0; j < nn; ++j) {
        for (int64_t i = 0; i < mm; ++i) {
            double s = 0.0;
            for (int64_t p = 0; p < kk; ++p) {
                double av = ta ? a[i * la + p] : a[p * la + i];
                double bv = tb ? b[p * lb + j] : b[j * lb + p];
                s += av * bv;
            }
            c[j * lc + i] = (*beta == 0.0 ? 0.0 : (*beta) * c[j * lc + i]) + (*alpha) * s;
        }
    }
#endif
}

void dsyev_(
    const char *jobz, const char *uplo, const void *n,
    double *a, const void *lda, double *w,
    double *work, const void *lwork, void *info,
    size_t j_len, size_t u_len)
{
    (void)jobz; (void)uplo; (void)lda; (void)w; (void)j_len; (void)u_len;
    int64_t nn = mock_read_integer(n, AIM_MOCK_DSYEV_BITS);
    int64_t work_length = mock_read_integer(lwork, AIM_MOCK_DSYEV_BITS);
    if (work_length == -1) {
        work[0] = 3.0 * (double)nn;
        mock_write_integer(info, AIM_MOCK_DSYEV_BITS, 0);
        return;
    }
    /* Force non-zero *info if invoked beyond lwork query on mock diagonalizer, triggering clean fallback */
    (void)a;
    mock_write_integer(info, AIM_MOCK_DSYEV_BITS, 1);
}

void dcopy_(const mock_blas_int *n, const double *x, const mock_blas_int *incx,
            double *y, const mock_blas_int *incy)
{
    for (mock_blas_int i = 0; i < *n; ++i) y[i * *incy] = x[i * *incx];
}

void dscal_(const mock_blas_int *n, const double *alpha, double *x, const mock_blas_int *incx)
{
    for (mock_blas_int i = 0; i < *n; ++i) x[i * *incx] *= *alpha;
}

void daxpy_(const mock_blas_int *n, const double *alpha, const double *x,
            const mock_blas_int *incx, double *y, const mock_blas_int *incy)
{
    for (mock_blas_int i = 0; i < *n; ++i) y[i * *incy] += *alpha * x[i * *incx];
}

double ddot_(const void *n, const double *x, const void *incx,
             const double *y, const void *incy)
{
    int64_t nn = mock_read_integer(n, AIM_MOCK_DDOT_BITS);
    if (nn <= 0) return 0.0;
    if (nn > 1) return NAN;
    int64_t ix = mock_read_integer(incx, AIM_MOCK_DDOT_BITS);
    int64_t iy = mock_read_integer(incy, AIM_MOCK_DDOT_BITS);
    double sum = 0.0;
    for (int64_t i = 0; i < nn; ++i) sum += x[i * ix] * y[i * iy];
    return sum;
}

double dnrm2_(const mock_blas_int *n, const double *x, const mock_blas_int *incx)
{
    double sum = 0.0;
    for (mock_blas_int i = 0; i < *n; ++i) sum += x[i * *incx] * x[i * *incx];
    return sqrt(sum);
}

void dger_(const mock_blas_int *m, const mock_blas_int *n, const double *alpha,
           const double *x, const mock_blas_int *incx, const double *y,
           const mock_blas_int *incy, double *a, const mock_blas_int *lda)
{
    for (mock_blas_int j = 0; j < *n; ++j) {
        for (mock_blas_int i = 0; i < *m; ++i) {
            a[j * *lda + i] += *alpha * x[i * *incx] * y[j * *incy];
        }
    }
}

void dgemv_(const char *trans, const mock_blas_int *m, const mock_blas_int *n, const double *alpha,
            const double *a, const mock_blas_int *lda, const double *x, const mock_blas_int *incx,
            const double *beta, double *y, const mock_blas_int *incy, size_t trans_len)
{
    (void)trans; (void)m; (void)n; (void)alpha; (void)a; (void)lda; (void)x; (void)incx;
    (void)beta; (void)y; (void)incy; (void)trans_len;
}

void dgetrf_(const mock_blas_int *m, const mock_blas_int *n, double *a, const mock_blas_int *lda,
             mock_blas_int *ipiv, mock_blas_int *info)
{
    (void)m; (void)n; (void)a; (void)lda; (void)ipiv;
    *info = 0;
}

void dgetrs_(const char *trans, const mock_blas_int *n, const mock_blas_int *nrhs, const double *a,
             const mock_blas_int *lda, const mock_blas_int *ipiv, double *b, const mock_blas_int *ldb,
             mock_blas_int *info, size_t trans_len)
{
    (void)trans; (void)n; (void)nrhs; (void)a; (void)lda; (void)ipiv; (void)b; (void)ldb; (void)trans_len;
    *info = 0;
}

void dpotrf_(const char *uplo, const mock_blas_int *n, double *a, const mock_blas_int *lda,
             mock_blas_int *info, size_t uplo_len)
{
    (void)uplo; (void)n; (void)a; (void)lda; (void)uplo_len;
    *info = 0;
}

void dpotrs_(const char *uplo, const mock_blas_int *n, const mock_blas_int *nrhs, const double *a,
             const mock_blas_int *lda, double *b, const mock_blas_int *ldb, mock_blas_int *info,
             size_t uplo_len)
{
    (void)uplo; (void)n; (void)nrhs; (void)a; (void)lda; (void)b; (void)ldb; (void)uplo_len;
    *info = 0;
}

int main(void)
{
    int32_t bits = aim_linalg_int_bits();
    int32_t tier = aim_linalg_tier();
#ifdef AIM_EXPECT_INTERNAL_ABI_MISMATCH
    if (bits != 0 || tier != AIM_LINALG_INTERNAL) {
        fprintf(stderr, "FAIL: split BLAS/LAPACK widths expected bits=0, tier=INTERNAL, got %d, %d\n",
                (int)bits, (int)tier);
        return 1;
    }
#elif defined(AIM_BLAS_ILP64)
    if (AIM_MOCK_BLAS_BITS == 32) {
        if (bits != -32 || tier != AIM_LINALG_INTERNAL) {
            fprintf(stderr, "FAIL: forced ILP64 against 32-bit BLAS expected bits=-32, tier=INTERNAL, got %d, %d\n",
                    (int)bits, (int)tier);
            return 1;
        }
    }
#else
    if (bits != AIM_MOCK_BLAS_BITS || tier != AIM_LINALG_SYSTEM) {
        fprintf(stderr, "FAIL: probe mode %s expected bits=%d, tier=SYSTEM, got %d, %d\n",
                AIM_TEST_PROBE_MODE, (int)AIM_MOCK_BLAS_BITS, (int)bits, (int)tier);
        return 1;
    }
#endif

    /* Verify dgemm dispatch through external mock (size 8x8x8 > 64) */
    double A[64], B[64], C[64];
    for (int i = 0; i < 64; ++i) {
        A[i] = (double)(i % 7) * 0.25;
        B[i] = (i / 8 == i % 8) ? 2.0 : 0.0;
        C[i] = 0.0;
    }
    if (aim_dgemm(0, 0, 8, 8, 8, 1.0, A, B, 0.0, C) != AIM_OK) {
        fprintf(stderr, "FAIL: aim_dgemm via mock failed\n");
        return 1;
    }
    int expected_dgemm_calls = (bits > 0 && tier == AIM_LINALG_SYSTEM) ? 1 : 0;
    if (mock_dgemm_calls != expected_dgemm_calls) {
        fprintf(stderr, "FAIL: expected %d external mock dgemm calls, observed %d\n",
                expected_dgemm_calls, mock_dgemm_calls);
        return 1;
    }
    for (int i = 0; i < 64; ++i) {
        if (fabs(C[i] - 2.0 * A[i]) > 1e-13) {
            fprintf(stderr, "FAIL: mock dgemm numeric mismatch at %d\n", i);
            return 1;
        }
    }

    printf("PASS: BLAS sentinel probe verified (mode=%s, mock=%d, detected_bits=%d, tier=%d)\n",
           AIM_TEST_PROBE_MODE, (int)AIM_MOCK_BLAS_BITS, (int)bits, (int)tier);
    return 0;
}
