/*
 * aim_linalg.c — Three-Tier BLAS/LAPACK & Self-Contained Pure-C17 Mathlib
 *
 * Implements CONVENTIONS.md Section 1.5:
 *   Tier 1: System BLAS/LAPACK (-DAIM_HAVE_SYSTEM_BLAS_LAPACK=1)
 *   Tier 2: Optional CMake FetchContent Reference-LAPACK (-DAIM_HAVE_FETCH_LAPACK=1)
 *   Tier 3: Built-in pure-C17 fallback (always compiled; forced under -DAIM_FORCE_INTERNAL_MATHLIB=1)
 *
 * Zero VLAs, zero C99 _Complex, zero mutable global state.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#if !defined(AIM_FORCE_INTERNAL_MATHLIB) && \
    (defined(AIM_HAVE_SYSTEM_BLAS_LAPACK) || defined(AIM_HAVE_FETCH_LAPACK))
#  if defined(_MSC_VER) && !defined(__clang__)
#    include <intrin.h>
#  else
#    include <stdatomic.h>
#  endif
#endif

#if defined(AIM_HAVE_ACCELERATE) && !defined(AIM_FORCE_INTERNAL_MATHLIB)
#  include <Accelerate/Accelerate.h>
#  ifdef I
#    undef I
#  endif
#  ifdef complex
#    undef complex
#  endif
#endif

#if defined(AIM_HAVE_CBLAS_DGEMM_BATCH) && !defined(AIM_FORCE_INTERNAL_MATHLIB)
#  if defined(AIM_HAVE_MKL)
#    include <mkl_cblas.h>
#  else
#    include <cblas.h>
#  endif
/* OpenBLAS's CBLAS header includes <complex.h>, whose I macro collides with
 * ordinary index variables in the single-file hosted translation unit. */
#  ifdef I
#    undef I
#  endif
#  ifdef complex
#    undef complex
#  endif
#endif

#if !defined(AIM_FORCE_INTERNAL_MATHLIB) && \
    (defined(AIM_HAVE_SYSTEM_BLAS_LAPACK) || defined(AIM_HAVE_FETCH_LAPACK) || defined(AIM_HAVE_ACCELERATE))
#  define AIM_USE_EXTERNAL_LINALG 1
#  if defined(AIM_HAVE_ACCELERATE)
#    if defined(ACCELERATE_NEW_LAPACK)
typedef __LAPACK_int aim_accelerate_int;
#    else
typedef __CLPK_integer aim_accelerate_int;
#      if defined(__clang__)
#        pragma clang diagnostic push
#        pragma clang diagnostic ignored "-Wdeprecated-declarations"
#      endif
#    endif
#    if defined(AIM_ACCELERATE_ILP64)
_Static_assert(sizeof(aim_accelerate_int) == sizeof(int64_t),
               "Accelerate ILP64 requires a 64-bit declared integer type");
#    else
_Static_assert(sizeof(aim_accelerate_int) == sizeof(int32_t),
               "Accelerate LP64 requires a 32-bit declared integer type");
#    endif
#    define AIM_ACCELERATE_INTP(p) ((aim_accelerate_int *)(p))
#    define AIM_ACCELERATE_INTP_MUT(p) ((aim_accelerate_int *)(p))

/* Accelerate's CBLAS entry points are typed and carry no Fortran character
 * lengths. Preserve the facade's common adapter signature here, but cross the
 * framework boundary only with its declared integer type. */
static void aim_ext_dgemm(const char *transa, const char *transb,
                          const void *m, const void *n, const void *k,
                          const double *alpha, const double *a, const void *lda,
                          const double *b, const void *ldb,
                          const double *beta, double *c, const void *ldc,
                          size_t transa_len, size_t transb_len)
{
    (void)transa_len; (void)transb_len;
    cblas_dgemm(CblasColMajor, *transa == 'T' ? CblasTrans : CblasNoTrans,
                *transb == 'T' ? CblasTrans : CblasNoTrans,
                *AIM_ACCELERATE_INTP(m), *AIM_ACCELERATE_INTP(n), *AIM_ACCELERATE_INTP(k),
                *alpha, a, *AIM_ACCELERATE_INTP(lda), b, *AIM_ACCELERATE_INTP(ldb),
                *beta, c, *AIM_ACCELERATE_INTP(ldc));
}

static void aim_ext_dgemv(const char *trans, const void *m, const void *n,
                          const double *alpha, const double *a, const void *lda,
                          const double *x, const void *incx, const double *beta, double *y,
                          const void *incy, size_t trans_len)
{
    (void)trans_len;
    cblas_dgemv(CblasColMajor, *trans == 'T' ? CblasTrans : CblasNoTrans,
                *AIM_ACCELERATE_INTP(m), *AIM_ACCELERATE_INTP(n), *alpha,
                a, *AIM_ACCELERATE_INTP(lda), x, *AIM_ACCELERATE_INTP(incx),
                *beta, y, *AIM_ACCELERATE_INTP(incy));
}

static void aim_ext_daxpy(const void *n, const double *alpha, const double *x, const void *incx,
                          double *y, const void *incy)
{
    cblas_daxpy(*AIM_ACCELERATE_INTP(n), *alpha, x, *AIM_ACCELERATE_INTP(incx),
                y, *AIM_ACCELERATE_INTP(incy));
}

static double aim_ext_ddot(const void *n, const double *x, const void *incx,
                           const double *y, const void *incy)
{
    return cblas_ddot(*AIM_ACCELERATE_INTP(n), x, *AIM_ACCELERATE_INTP(incx),
                      y, *AIM_ACCELERATE_INTP(incy));
}

static double aim_ext_dnrm2(const void *n, const double *x, const void *incx)
{
    return cblas_dnrm2(*AIM_ACCELERATE_INTP(n), x, *AIM_ACCELERATE_INTP(incx));
}

static void aim_ext_dscal(const void *n, const double *alpha, double *x, const void *incx)
{
    cblas_dscal(*AIM_ACCELERATE_INTP(n), *alpha, x, *AIM_ACCELERATE_INTP(incx));
}

static void aim_ext_dcopy(const void *n, const double *x, const void *incx, double *y, const void *incy)
{
    cblas_dcopy(*AIM_ACCELERATE_INTP(n), x, *AIM_ACCELERATE_INTP(incx),
                y, *AIM_ACCELERATE_INTP(incy));
}

static void aim_ext_dger(const void *m, const void *n, const double *alpha,
                         const double *x, const void *incx, const double *y, const void *incy,
                         double *a, const void *lda)
{
    cblas_dger(CblasColMajor, *AIM_ACCELERATE_INTP(m), *AIM_ACCELERATE_INTP(n), *alpha,
               x, *AIM_ACCELERATE_INTP(incx), y, *AIM_ACCELERATE_INTP(incy),
               a, *AIM_ACCELERATE_INTP(lda));
}

static void aim_ext_dsyev(const char *jobz, const char *uplo, const void *n,
                          double *a, const void *lda, double *w, double *work,
                          const void *lwork, void *info, size_t jobz_len, size_t uplo_len)
{
    (void)jobz_len; (void)uplo_len;
    dsyev_(jobz, uplo, AIM_ACCELERATE_INTP(n), a, AIM_ACCELERATE_INTP(lda), w,
           work, AIM_ACCELERATE_INTP(lwork), AIM_ACCELERATE_INTP_MUT(info));
}

static void aim_ext_dgetrf(const void *m, const void *n, double *a, const void *lda,
                           void *ipiv, void *info)
{
    dgetrf_(AIM_ACCELERATE_INTP(m), AIM_ACCELERATE_INTP(n), a, AIM_ACCELERATE_INTP(lda),
            AIM_ACCELERATE_INTP_MUT(ipiv), AIM_ACCELERATE_INTP_MUT(info));
}

static void aim_ext_dgetrs(const char *trans, const void *n, const void *nrhs, const double *a,
                           const void *lda, const void *ipiv, double *b, const void *ldb,
                           void *info, size_t trans_len)
{
    (void)trans_len;
    dgetrs_(trans, AIM_ACCELERATE_INTP(n), AIM_ACCELERATE_INTP(nrhs), a, AIM_ACCELERATE_INTP(lda),
            AIM_ACCELERATE_INTP(ipiv), b, AIM_ACCELERATE_INTP(ldb), AIM_ACCELERATE_INTP_MUT(info));
}

static void aim_ext_dpotrf(const char *uplo, const void *n, double *a, const void *lda,
                           void *info, size_t uplo_len)
{
    (void)uplo_len;
    dpotrf_(uplo, AIM_ACCELERATE_INTP(n), a, AIM_ACCELERATE_INTP(lda), AIM_ACCELERATE_INTP_MUT(info));
}

static void aim_ext_dpotrs(const char *uplo, const void *n, const void *nrhs, const double *a,
                           const void *lda, double *b, const void *ldb, void *info, size_t uplo_len)
{
    (void)uplo_len;
    dpotrs_(uplo, AIM_ACCELERATE_INTP(n), AIM_ACCELERATE_INTP(nrhs), a, AIM_ACCELERATE_INTP(lda),
            b, AIM_ACCELERATE_INTP(ldb), AIM_ACCELERATE_INTP_MUT(info));
}
#    if !defined(ACCELERATE_NEW_LAPACK) && defined(__clang__)
#      pragma clang diagnostic pop
#    endif
#  else
#  if defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define AIM_BLAS_PASTE2(a, b) a##b
#    define AIM_BLAS_PASTE(a, b) AIM_BLAS_PASTE2(a, b)
#  endif
#  if defined(AIM_BLAS_DGEMM_SYMBOL)
#    define aim_ext_dgemm AIM_BLAS_DGEMM_SYMBOL
#  elif defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define aim_ext_dgemm AIM_BLAS_PASTE(dgemm_, AIM_BLAS_SYMBOL_SUFFIX)
#  else
#    define aim_ext_dgemm dgemm_
#  endif
#  if defined(AIM_BLAS_DSYEV_SYMBOL)
#    define aim_ext_dsyev AIM_BLAS_DSYEV_SYMBOL
#  elif defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define aim_ext_dsyev AIM_BLAS_PASTE(dsyev_, AIM_BLAS_SYMBOL_SUFFIX)
#  else
#    define aim_ext_dsyev dsyev_
#  endif
#  if defined(AIM_BLAS_DGEMV_SYMBOL)
#    define aim_ext_dgemv AIM_BLAS_DGEMV_SYMBOL
#  elif defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define aim_ext_dgemv AIM_BLAS_PASTE(dgemv_, AIM_BLAS_SYMBOL_SUFFIX)
#  else
#    define aim_ext_dgemv dgemv_
#  endif
#  if defined(AIM_BLAS_DAXPY_SYMBOL)
#    define aim_ext_daxpy AIM_BLAS_DAXPY_SYMBOL
#  elif defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define aim_ext_daxpy AIM_BLAS_PASTE(daxpy_, AIM_BLAS_SYMBOL_SUFFIX)
#  else
#    define aim_ext_daxpy daxpy_
#  endif
#  if defined(AIM_BLAS_DDOT_SYMBOL)
#    define aim_ext_ddot AIM_BLAS_DDOT_SYMBOL
#  elif defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define aim_ext_ddot AIM_BLAS_PASTE(ddot_, AIM_BLAS_SYMBOL_SUFFIX)
#  else
#    define aim_ext_ddot ddot_
#  endif
#  if defined(AIM_BLAS_DNRM2_SYMBOL)
#    define aim_ext_dnrm2 AIM_BLAS_DNRM2_SYMBOL
#  elif defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define aim_ext_dnrm2 AIM_BLAS_PASTE(dnrm2_, AIM_BLAS_SYMBOL_SUFFIX)
#  else
#    define aim_ext_dnrm2 dnrm2_
#  endif
#  if defined(AIM_BLAS_DSCAL_SYMBOL)
#    define aim_ext_dscal AIM_BLAS_DSCAL_SYMBOL
#  elif defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define aim_ext_dscal AIM_BLAS_PASTE(dscal_, AIM_BLAS_SYMBOL_SUFFIX)
#  else
#    define aim_ext_dscal dscal_
#  endif
#  if defined(AIM_BLAS_DCOPY_SYMBOL)
#    define aim_ext_dcopy AIM_BLAS_DCOPY_SYMBOL
#  elif defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define aim_ext_dcopy AIM_BLAS_PASTE(dcopy_, AIM_BLAS_SYMBOL_SUFFIX)
#  else
#    define aim_ext_dcopy dcopy_
#  endif
#  if defined(AIM_BLAS_DGER_SYMBOL)
#    define aim_ext_dger AIM_BLAS_DGER_SYMBOL
#  elif defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define aim_ext_dger AIM_BLAS_PASTE(dger_, AIM_BLAS_SYMBOL_SUFFIX)
#  else
#    define aim_ext_dger dger_
#  endif
#  if defined(AIM_BLAS_DGETRF_SYMBOL)
#    define aim_ext_dgetrf AIM_BLAS_DGETRF_SYMBOL
#  elif defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define aim_ext_dgetrf AIM_BLAS_PASTE(dgetrf_, AIM_BLAS_SYMBOL_SUFFIX)
#  else
#    define aim_ext_dgetrf dgetrf_
#  endif
#  if defined(AIM_BLAS_DGETRS_SYMBOL)
#    define aim_ext_dgetrs AIM_BLAS_DGETRS_SYMBOL
#  elif defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define aim_ext_dgetrs AIM_BLAS_PASTE(dgetrs_, AIM_BLAS_SYMBOL_SUFFIX)
#  else
#    define aim_ext_dgetrs dgetrs_
#  endif
#  if defined(AIM_BLAS_DPOTRF_SYMBOL)
#    define aim_ext_dpotrf AIM_BLAS_DPOTRF_SYMBOL
#  elif defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define aim_ext_dpotrf AIM_BLAS_PASTE(dpotrf_, AIM_BLAS_SYMBOL_SUFFIX)
#  else
#    define aim_ext_dpotrf dpotrf_
#  endif
#  if defined(AIM_BLAS_DPOTRS_SYMBOL)
#    define aim_ext_dpotrs AIM_BLAS_DPOTRS_SYMBOL
#  elif defined(AIM_BLAS_SYMBOL_SUFFIX)
#    define aim_ext_dpotrs AIM_BLAS_PASTE(dpotrs_, AIM_BLAS_SYMBOL_SUFFIX)
#  else
#    define aim_ext_dpotrs dpotrs_
#  endif
extern void aim_ext_dgemm(
    const char *transa, const char *transb,
    const void *m, const void *n, const void *k,
    const double *alpha, const double *a, const void *lda,
    const double *b, const void *ldb,
    const double *beta, double *c, const void *ldc,
    size_t transa_len, size_t transb_len);
extern void aim_ext_dgemv(
    const char *trans, const void *m, const void *n,
    const double *alpha, const double *a, const void *lda,
    const double *x, const void *incx, const double *beta, double *y, const void *incy,
    size_t trans_len);
extern void aim_ext_daxpy(const void *n, const double *alpha, const double *x, const void *incx,
                          double *y, const void *incy);
extern double aim_ext_ddot(const void *n, const double *x, const void *incx,
                           const double *y, const void *incy);
extern double aim_ext_dnrm2(const void *n, const double *x, const void *incx);
extern void aim_ext_dscal(const void *n, const double *alpha, double *x, const void *incx);
extern void aim_ext_dcopy(const void *n, const double *x, const void *incx, double *y, const void *incy);
extern void aim_ext_dger(const void *m, const void *n, const double *alpha,
                         const double *x, const void *incx, const double *y, const void *incy,
                         double *a, const void *lda);
extern void aim_ext_dsyev(
    const char *jobz, const char *uplo, const void *n,
    double *a, const void *lda, double *w,
    double *work, const void *lwork, void *info,
    size_t jobz_len, size_t uplo_len);
extern void aim_ext_dgetrf(const void *m, const void *n, double *a, const void *lda, void *ipiv, void *info);
extern void aim_ext_dgetrs(
    const char *trans, const void *n, const void *nrhs, const double *a, const void *lda,
    const void *ipiv, double *b, const void *ldb, void *info, size_t trans_len);
extern void aim_ext_dpotrf(const char *uplo, const void *n, double *a, const void *lda,
                           void *info, size_t uplo_len);
extern void aim_ext_dpotrs(const char *uplo, const void *n, const void *nrhs, const double *a,
                           const void *lda, double *b, const void *ldb, void *info, size_t uplo_len);
#  endif
#endif

const char *aim_data_model_name(void)
{
    if (sizeof(void *) == 8u) {
        if (sizeof(long) == 8u) {
            return (sizeof(int) == 8u) ? "ILP64" : "LP64";
        }
        return "LLP64";
    }
    return "ILP32";
}

int32_t aim_default_int_bits(void)
{
    return (int32_t)AIM_DEFAULT_INT_BITS;
}

#if defined(AIM_USE_EXTERNAL_LINALG) && !defined(AIM_HAVE_ACCELERATE)
/* Detect the LAPACK integer width independently with an empty DSYEV workspace
 * query. N=0 and LWORK=-1 have the same representation at either width. Both
 * 32-bit words of LDA are 1, so either byte order sees a legal leading
 * dimension, and DSYEV cannot reference a matrix element. */
static int32_t aim_detect_dsyev_int_bits(void)
{
    union { int64_t i64; uint32_t u32[2]; } info;
    int64_t n = 0, lda = INT64_C(0x100000001), lwork = -1;
    info.u32[0] = info.u32[1] = UINT32_C(0x5a5a5a5a);
    double a = 0.0, w = 0.0, work = 0.0;
    char jobz = 'N', uplo = 'U';
    aim_ext_dsyev(&jobz, &uplo, &n, &a, &lda, &w, &work, &lwork, &info, 1, 1);
    if ((info.u32[0] == 0 && info.u32[1] == UINT32_C(0x5a5a5a5a)) ||
        (info.u32[1] == 0 && info.u32[0] == UINT32_C(0x5a5a5a5a))) return 32;
    if (info.i64 == 0) return 64;
    return 0;
}

/* DDOT is a BLAS-width sentinel independent of DSYEV's LAPACK width. The
 * one-element vectors bound the only positive-N interpretation to one term:
 * on little endian, LP64 sees N=1 and ILP64 sees N=-4294967295; on big
 * endian, LP64 sees N=0 and ILP64 sees N=1. BLAS requires DDOT to return zero
 * for N<=0. The nonstandard byte orders and non-8-bit-byte targets stay on
 * the internal implementation. */
static int32_t aim_detect_ddot_int_bits(void)
{
    if (CHAR_BIT != 8) return 0;
    uint32_t endian_marker = UINT32_C(0x01020304);
    const unsigned char *bytes = (const unsigned char *)&endian_marker;
    int little_endian;
    if (bytes[0] == 0x04 && bytes[1] == 0x03 && bytes[2] == 0x02 && bytes[3] == 0x01)
        little_endian = 1;
    else if (bytes[0] == 0x01 && bytes[1] == 0x02 && bytes[2] == 0x03 && bytes[3] == 0x04)
        little_endian = 0;
    else
        return 0;

    int64_t n = little_endian ? -INT64_C(4294967295) : INT64_C(1);
    int64_t increment = 1;
    const double x = 2.0, y = 3.0;
    double dot = aim_ext_ddot(&n, &x, &increment, &y, &increment);
    if (dot == 6.0) return little_endian ? 32 : 64;
    if (dot == 0.0) return little_endian ? 64 : 32;
    return 0;
}
#endif

int32_t aim_linalg_int_bits(void)
{
#ifndef AIM_USE_EXTERNAL_LINALG
    return 0;
#elif defined(AIM_HAVE_ACCELERATE)
    return (int32_t)(sizeof(aim_accelerate_int) * CHAR_BIT);
#else
    /* Publish one matching, positive width or an internal-only 0 result. The
     * cache keeps both ABI sentinels out of later calls and is safe when math
     * first runs on multiple worker threads. */
#  if defined(_MSC_VER) && !defined(__clang__)
    static volatile long detected_cache = INT32_MIN;
    int32_t cached = (int32_t)_InterlockedCompareExchange(&detected_cache, INT32_MIN, INT32_MIN);
#  else
    static atomic_int detected_cache = INT32_MIN;
    int cached = atomic_load_explicit(&detected_cache, memory_order_relaxed);
#  endif
    if (cached != INT32_MIN) return (int32_t)cached;
    int32_t lapack_bits = aim_detect_dsyev_int_bits();
    int32_t blas_bits = aim_detect_ddot_int_bits();
    int32_t detected = (lapack_bits > 0 && lapack_bits == blas_bits) ? lapack_bits : 0;
    int32_t result = detected;
#  if defined(AIM_BLAS_LP64)
    if (detected == 64) result = -64;
#  elif defined(AIM_BLAS_ILP64)
    if (detected == 32) result = -32;
#  endif
#  if defined(_MSC_VER) && !defined(__clang__)
    long previous = _InterlockedCompareExchange(&detected_cache, (long)result, INT32_MIN);
    return previous == INT32_MIN ? result : (int32_t)previous;
#  else
    int expected = INT32_MIN;
    (void)atomic_compare_exchange_strong_explicit(&detected_cache, &expected, result,
                                                   memory_order_relaxed, memory_order_relaxed);
    return (int32_t)atomic_load_explicit(&detected_cache, memory_order_relaxed);
#  endif
#endif
}

int32_t aim_linalg_tier(void)
{
#if defined(AIM_FORCE_INTERNAL_MATHLIB)
    return AIM_LINALG_INTERNAL;
#elif defined(AIM_HAVE_SYSTEM_BLAS_LAPACK)
    return (aim_linalg_int_bits() > 0) ? AIM_LINALG_SYSTEM : AIM_LINALG_INTERNAL;
#elif defined(AIM_HAVE_FETCH_LAPACK)
    return (aim_linalg_int_bits() > 0) ? AIM_LINALG_FETCH : AIM_LINALG_INTERNAL;
#else
    return AIM_LINALG_INTERNAL;
#endif
}

/* Counts must describe an addressable array before forming either the element
 * product or its size in bytes, including on wasm32. */
static int aim_matrix_fits(uint64_t rows, uint64_t cols)
{
    return rows == 0 || cols <= SIZE_MAX / sizeof(double) / rows;
}

static int aim_small_dgemm(int32_t trans_a, int32_t trans_b, int32_t m, int32_t n, int32_t k,
                           double alpha, const double *A, const double *B, double beta, double *C)
{
    /* Besides the 4x4 fixed-size algebra, keep AO-jet contractions local:
     * density evaluation multiplies up to four MO rows by ten jet components
     * and at most four AO columns for the common small-basis case. */
    if (m > 4 || n > 10 || k > 4) return 0;
    if (k == 0 || alpha == 0.0) {
        for (int32_t i = 0; i < m * n; ++i) C[i] = (beta == 0.0) ? 0.0 : beta * C[i];
        return 1;
    }
    /* Accumulate one output row at a time. The no-transpose B rows are
     * contiguous across j, exposing the short dot products to compiler SIMD
     * while keeping each output's k accumulation order fixed. */
    for (int32_t i = 0; i < m; ++i) {
        double sums[10] = {0.0};
        for (int32_t p = 0; p < k; ++p) {
            double a = trans_a ? A[(size_t)p * (size_t)m + (size_t)i]
                               : A[(size_t)i * (size_t)k + (size_t)p];
            if (!trans_b) {
                const double *b_row = B + (size_t)p * (size_t)n;
                for (int32_t j = 0; j < n; ++j) sums[j] += a * b_row[j];
            } else {
                for (int32_t j = 0; j < n; ++j)
                    sums[j] += a * B[(size_t)j * (size_t)k + (size_t)p];
            }
        }
        for (int32_t j = 0; j < n; ++j) {
            size_t ij = (size_t)i * (size_t)n + (size_t)j;
            C[ij] = alpha * sums[j] + ((beta == 0.0) ? 0.0 : beta * C[ij]);
        }
    }
    return 1;
}

/* Scale one contiguous row-major matrix with bounded BLAS vector lengths.
 * Calling dscal once per row makes degenerate GEMM pay repeated provider
 * dispatch cost; a flat range keeps it to one call for ordinary matrices and
 * remains valid for matrices larger than the LP64 vector-count limit. */
static int32_t aim_scale_contiguous(size_t count, double beta, double *values)
{
    if (count == 0 || beta == 1.0) return AIM_OK;
    if (beta == 0.0) {
        memset(values, 0, count * sizeof(*values));
        return AIM_OK;
    }
    while (count > 0) {
        int32_t chunk = (count > (size_t)INT32_MAX) ? INT32_MAX : (int32_t)count;
        int32_t rc = aim_dscal(chunk, beta, values);
        if (rc != AIM_OK) return rc;
        values += (size_t)chunk;
        count -= (size_t)chunk;
    }
    return AIM_OK;
}

/* Pure-C17 cache-tiled row-major dgemm */
static void aim_internal_dgemm(
    int32_t trans_a, int32_t trans_b,
    int64_t m, int64_t n, int64_t k,
    double alpha, const double *A, const double *B,
    double beta, double *C)
{
    for (int64_t i = 0; i < m; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            C[(size_t)i * (size_t)n + (size_t)j] = (beta == 0.0)
                ? 0.0
                : beta * C[(size_t)i * (size_t)n + (size_t)j];
        }
    }
    if (alpha == 0.0 || k == 0) {
        return;
    }

    const int64_t BS = 32;
    for (int64_t i0 = 0; i0 < m; i0 += BS) {
        int64_t imax = (i0 + BS < m) ? (i0 + BS) : m;
        for (int64_t p0 = 0; p0 < k; p0 += BS) {
            int64_t pmax = (p0 + BS < k) ? (p0 + BS) : k;
            for (int64_t j0 = 0; j0 < n; j0 += BS) {
                int64_t jmax = (j0 + BS < n) ? (j0 + BS) : n;
                for (int64_t i = i0; i < imax; ++i) {
                    double *c_row = C + (size_t)i * (size_t)n;
                    for (int64_t p = p0; p < pmax; ++p) {
                        double a_ip = alpha * (trans_a
                            ? A[(size_t)p * (size_t)m + (size_t)i]
                            : A[(size_t)i * (size_t)k + (size_t)p]);
                        if (a_ip == 0.0) continue;
                        if (!trans_b) {
                            const double *b_row = B + (size_t)p * (size_t)n;
                            for (int64_t j = j0; j < jmax; ++j) {
                                c_row[j] += a_ip * b_row[j];
                            }
                        } else {
                            for (int64_t j = j0; j < jmax; ++j) {
                                c_row[j] += a_ip * B[(size_t)j * (size_t)k + (size_t)p];
                            }
                        }
                    }
                }
            }
        }
    }
}

#if defined(AIM_HAVE_MKL) && !defined(AIM_FORCE_INTERNAL_MATHLIB)
extern int MKL_Set_Num_Threads_Local(int nth);
#endif

static AIM_THREAD_LOCAL int g_aim_in_parallel_worker = 0;

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_linalg_parallel_worker_enter(void)
{
    int32_t saved = -1;
    if (g_aim_in_parallel_worker++ == 0) {
#if defined(AIM_HAVE_MKL) && !defined(AIM_FORCE_INTERNAL_MATHLIB)
        saved = (int32_t)MKL_Set_Num_Threads_Local(1);
#endif
    }
    return saved;
}

AIM_INTERNAL AIM_MAYBE_UNUSED void aim_linalg_parallel_worker_leave(int32_t saved)
{
    if (g_aim_in_parallel_worker <= 0) return;
    if (--g_aim_in_parallel_worker == 0 && saved >= 0) {
#if defined(AIM_HAVE_MKL) && !defined(AIM_FORCE_INTERNAL_MATHLIB)
        (void)MKL_Set_Num_Threads_Local((int)saved);
#endif
    }
}

static AIM_MAYBE_UNUSED int32_t aim_mkl_serial_guard_enter(int force_serial)
{
#if defined(AIM_HAVE_MKL) && !defined(AIM_FORCE_INTERNAL_MATHLIB)
    if (!g_aim_in_parallel_worker) {
        int in_par = 0;
#  if defined(_OPENMP)
        in_par = omp_in_parallel();
#  endif
        if (force_serial || in_par) {
            return (int32_t)MKL_Set_Num_Threads_Local(1);
        }
    }
#else
    (void)force_serial;
#endif
    return -1;
}

static AIM_MAYBE_UNUSED void aim_mkl_serial_guard_leave(int32_t saved)
{
#if defined(AIM_HAVE_MKL) && !defined(AIM_FORCE_INTERNAL_MATHLIB)
    if (saved >= 0) (void)MKL_Set_Num_Threads_Local((int)saved);
#else
    (void)saved;
#endif
}

int32_t aim_dgemm(
    int32_t trans_a, int32_t trans_b,
    int32_t m, int32_t n, int32_t k,
    double alpha, const double *A, const double *B,
    double beta, double *C)
{
    if ((trans_a != 0 && trans_a != 1) || (trans_b != 0 && trans_b != 1) ||
        m < 0 || n < 0 || k < 0 || (m > 0 && n > 0 && !C) ||
        (alpha != 0.0 && m > 0 && k > 0 && !A) ||
        (alpha != 0.0 && k > 0 && n > 0 && !B)) {
        return AIM_ERR_ARG;
    }
    if (m == 0 || n == 0) return AIM_OK;
    if (!aim_matrix_fits(m, n) ||
        (alpha != 0.0 && k > 0 && (!aim_matrix_fits(m, k) || !aim_matrix_fits(k, n)))) return AIM_ERR_RANGE;
    if (alpha == 0.0 || k == 0) {
        return aim_scale_contiguous((size_t)m * (size_t)n, beta, C);
    }
    /* Keep products through 4x4 local: provider dispatch inside AIM's parallel
     * point evaluators costs more than these fixed-size contractions. Above
     * that range, use the tuned external provider when available; the C17
     * implementation remains the fallback for builds without a provider. */
    if (aim_small_dgemm(trans_a, trans_b, m, n, k, alpha, A, B, beta, C)) return AIM_OK;
#ifdef AIM_USE_EXTERNAL_LINALG
    /* Check the cached BLAS integer width so LP64 and ILP64 interfaces never mix pointers. */
    int32_t bits = aim_linalg_int_bits();
    if (bits <= 0) goto internal;
    int32_t aim_mkl_saved = aim_mkl_serial_guard_enter(
        (int64_t)m * (int64_t)n <= INT64_C(2000000) / (int64_t)(k > 0 ? k : 1));
    /* Row-major C[m x n] = op(A) * op(B) <=> Col-major C^T[n x m] = op(B)^T * op(A)^T */
    char tb_f = trans_b ? 'T' : 'N';
    char ta_f = trans_a ? 'T' : 'N';
    if (bits == 32) {
        int32_t n_f = n, m_f = m, k_f = k;
        int32_t ldb_f = trans_b ? k_f : n_f;
        int32_t lda_f = trans_a ? m_f : k_f;
        int32_t ldc_f = n_f;
        if (ldb_f < 1) ldb_f = 1;
        if (lda_f < 1) lda_f = 1;
        if (ldc_f < 1) ldc_f = 1;
        aim_ext_dgemm(&tb_f, &ta_f, &n_f, &m_f, &k_f, &alpha, B, &ldb_f, A, &lda_f,
                      &beta, C, &ldc_f, (size_t)1, (size_t)1);
    } else {
        int64_t n_f = (int64_t)n, m_f = (int64_t)m, k_f = (int64_t)k;
        int64_t ldb_f = trans_b ? k_f : n_f;
        int64_t lda_f = trans_a ? m_f : k_f;
        int64_t ldc_f = n_f;
        if (ldb_f < 1) ldb_f = 1;
        if (lda_f < 1) lda_f = 1;
        if (ldc_f < 1) ldc_f = 1;
        aim_ext_dgemm(&tb_f, &ta_f, &n_f, &m_f, &k_f, &alpha, B, &ldb_f, A, &lda_f,
                      &beta, C, &ldc_f, (size_t)1, (size_t)1);
    }
    aim_mkl_serial_guard_leave(aim_mkl_saved);
    return AIM_OK;
#endif
#ifdef AIM_USE_EXTERNAL_LINALG
internal:
#endif
    aim_internal_dgemm(trans_a, trans_b, (int64_t)m, (int64_t)n, (int64_t)k, alpha, A, B, beta, C);
    return AIM_OK;
}

int32_t aim_dgemm_batch(int32_t trans_a, int32_t trans_b, int32_t m, int32_t n, int32_t k,
                        int32_t batch_count, double alpha, const double *const *A_batch,
                        const double *const *B_batch, double beta, double *const *C_batch)
{
    if ((trans_a != 0 && trans_a != 1) || (trans_b != 0 && trans_b != 1) ||
        m < 0 || n < 0 || k < 0 || batch_count < 0) return AIM_ERR_ARG;
    if (batch_count == 0 || m == 0 || n == 0) return AIM_OK;
    if (!C_batch || (alpha != 0.0 && k > 0 && (!A_batch || !B_batch))) return AIM_ERR_ARG;
    if (!aim_matrix_fits(m, n) ||
        (alpha != 0.0 && k > 0 && (!aim_matrix_fits(m, k) || !aim_matrix_fits(k, n)))) return AIM_ERR_RANGE;
    for (int32_t q = 0; q < batch_count; ++q) {
        if (!C_batch[q] || (alpha != 0.0 && k > 0 && (!A_batch[q] || !B_batch[q]))) return AIM_ERR_ARG;
    }
    if (alpha == 0.0 || k == 0) {
        for (int32_t q = 0; q < batch_count; ++q) {
            int32_t rc = aim_scale_contiguous((size_t)m * (size_t)n, beta, C_batch[q]);
            if (rc != AIM_OK) return rc;
        }
        return AIM_OK;
    }

#if defined(AIM_HAVE_CBLAS_DGEMM_BATCH) && !defined(AIM_FORCE_INTERNAL_MATHLIB)
    /* A single grouped CBLAS call amortizes dispatch for independent products.
     * Keep tiny singleton work on the fixed-size kernels and reject an external
     * call when the selected BLAS integer ABI failed its runtime check. */
    /* Dispatch baseline: Arch Linux, x86_64, Intel Core
     * i9-14900K, GCC 16.2. Here, measured 1x1..4x4 cases are cheaper in AIM's
     * fixed-size C17 kernels than in oneMKL's grouped dispatch. Keep small
     * batches local; use the provider batch entry for larger products it can
     * amortize. These are starting cutoffs, not portable guarantees; remeasure
     * them with the target CPU, compiler, and BLAS provider. */
    /* Matched timing grid from tools/bench_linalg_grid.sh on this same host:
     * for 64 independent 128x128 products, AIM's internal C17 path measured
     * about 7.9 GFLOP/s; oneMKL ILP64 reached about 510 GFLOP/s at 8 threads,
     * and patched OpenBLAS LP64 reached about 489 GFLOP/s at 8 threads. With
     * fixed 32-thread settings those providers measured about 322 and 436
     * GFLOP/s, respectively. Keep the host thread count as an upper bound:
     * more workers are not always faster for a finite batch. */
    int32_t use_provider_batch = batch_count >= 2 && (m > 4 || n > 4 || k > 4);
#  if defined(AIM_HAVE_OPENBLAS)
    /* OpenBLAS's grouped path selects its small-matrix kernel while m*n*k is
     * at most 100^3. Measurement provenance: Arch Linux,
     * x86_64, Intel Core i9-14900K, GCC 16.2, one BLAS thread. There, grouped
     * 8x8 products cost about 165-180 ns each versus 61-68 ns for direct CBLAS
     * calls; at 128x128 the grouped and direct paths are approximately level.
     * Thus 1,000,000 multiply-accumulates is a machine-tuned starting boundary.
     * Rebenchmark this cutoff for other CPUs, compilers, and OpenBLAS builds. */
    if (use_provider_batch && (int64_t)m * (int64_t)n <= INT64_C(1000000) / (int64_t)k)
        use_provider_batch = 0;
#  endif
    if (use_provider_batch) {
        CBLAS_TRANSPOSE ta[1] = {trans_a ? CblasTrans : CblasNoTrans};
        CBLAS_TRANSPOSE tb[1] = {trans_b ? CblasTrans : CblasNoTrans};
        double alphas[1] = {alpha}, betas[1] = {beta};
#  if defined(AIM_HAVE_MKL)
        if (aim_linalg_int_bits() == (int32_t)(sizeof(MKL_INT) * CHAR_BIT)) {
            int64_t mn = (int64_t)m * (int64_t)n;
            int64_t bk = (int64_t)batch_count * (int64_t)(k > 0 ? k : 1);
            int32_t aim_mkl_saved = aim_mkl_serial_guard_enter(mn <= INT64_C(2000000) / (bk > 0 ? bk : 1));
            MKL_INT m_v[1] = {(MKL_INT)m}, n_v[1] = {(MKL_INT)n}, k_v[1] = {(MKL_INT)k};
            MKL_INT lda_v[1] = {(MKL_INT)(trans_a ? m : k)};
            MKL_INT ldb_v[1] = {(MKL_INT)(trans_b ? k : n)};
            MKL_INT ldc_v[1] = {(MKL_INT)n}, group_count = 1, group_size[1] = {(MKL_INT)batch_count};
            cblas_dgemm_batch(CblasRowMajor, ta, tb, m_v, n_v, k_v, alphas,
                              (const double **)A_batch, lda_v, (const double **)B_batch, ldb_v,
                              betas, (double **)C_batch, ldc_v, group_count, group_size);
            aim_mkl_serial_guard_leave(aim_mkl_saved);
            return AIM_OK;
        }
#  else
        if (aim_linalg_int_bits() == (int32_t)(sizeof(blasint) * CHAR_BIT)) {
            blasint m_v[1] = {(blasint)m}, n_v[1] = {(blasint)n}, k_v[1] = {(blasint)k};
            blasint lda_v[1] = {(blasint)(trans_a ? m : k)};
            blasint ldb_v[1] = {(blasint)(trans_b ? k : n)};
            blasint ldc_v[1] = {(blasint)n}, group_count = 1, group_size[1] = {(blasint)batch_count};
            cblas_dgemm_batch(CblasRowMajor, ta, tb, m_v, n_v, k_v, alphas,
                              (const double **)A_batch, lda_v, (const double **)B_batch, ldb_v,
                              betas, (double **)C_batch, ldc_v, group_count, group_size);
            return AIM_OK;
        }
#  endif
    }
#endif

    for (int32_t q = 0; q < batch_count; ++q) {
        int32_t rc = aim_dgemm(trans_a, trans_b, m, n, k, alpha,
                               A_batch ? A_batch[q] : NULL, B_batch ? B_batch[q] : NULL,
                               beta, C_batch[q]);
        if (rc != AIM_OK) return rc;
    }
    return AIM_OK;
}

/* Row-major y = alpha * op(A) * x + beta * y. */
int32_t aim_dgemv(int32_t trans_a, int32_t m, int32_t n, double alpha, const double *A,
                  const double *x, double beta, double *y)
{
    if ((trans_a != 0 && trans_a != 1) || m < 0 || n < 0) return AIM_ERR_ARG;
    int32_t nx = trans_a ? m : n, ny = trans_a ? n : m;
    if (ny > 0 && !y) return AIM_ERR_ARG;
    if (alpha != 0.0 && m > 0 && n > 0 && (!A || !x)) return AIM_ERR_ARG;
    if (!aim_matrix_fits(ny, 1) || (alpha != 0.0 && nx > 0 && !aim_matrix_fits(m, n))) return AIM_ERR_RANGE;
    if (ny == 0) return AIM_OK;
    if (alpha == 0.0 || nx == 0) {
        if (beta == 0.0) memset(y, 0, (size_t)ny * sizeof(*y));
        else if (beta != 1.0) (void)aim_dscal(ny, beta, y);
        return AIM_OK;
    }
#ifdef AIM_USE_EXTERNAL_LINALG
    if (m > 4 || n > 4) {
        int32_t bits = aim_linalg_int_bits();
        if (bits > 0) {
            int32_t aim_mkl_saved = aim_mkl_serial_guard_enter((int64_t)m * (int64_t)n < INT64_C(1000000));
            char trans_f = trans_a ? 'N' : 'T';
            int32_t inc = 1;
            if (bits == 32) {
                int32_t m_f = n, n_f = m, lda = (n > 0) ? n : 1;
                aim_ext_dgemv(&trans_f, &m_f, &n_f, &alpha, A, &lda, x, &inc, &beta, y, &inc, (size_t)1);
            } else {
                int64_t m_f = n, n_f = m, lda = (n > 0) ? n : 1, inc64 = 1;
                aim_ext_dgemv(&trans_f, &m_f, &n_f, &alpha, A, &lda, x, &inc64, &beta, y, &inc64, (size_t)1);
            }
            aim_mkl_serial_guard_leave(aim_mkl_saved);
            return AIM_OK;
        }
    }
#endif
    for (int32_t i = 0; i < ny; ++i) {
        double sum = 0.0;
        for (int32_t j = 0; j < nx; ++j) {
            double a = trans_a ? A[(size_t)j * (size_t)n + (size_t)i]
                               : A[(size_t)i * (size_t)n + (size_t)j];
            sum += a * x[j];
        }
        y[i] = alpha * sum + ((beta == 0.0) ? 0.0 : beta * y[i]);
    }
    return AIM_OK;
}

int32_t aim_dcopy(int32_t n, const double *x, double *y)
{
    if (n < 0 || (n > 0 && (!x || !y))) return AIM_ERR_ARG;
    if ((size_t)n > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (n == 0 || x == y) return AIM_OK;
    if (n <= 4) {
        memcpy(y, x, (size_t)n * sizeof(double));
        return AIM_OK;
    }
#ifdef AIM_USE_EXTERNAL_LINALG
    int32_t bits = aim_linalg_int_bits();
    if (bits == 32) {
        int32_t inc = 1;
        aim_ext_dcopy(&n, x, &inc, y, &inc);
        return AIM_OK;
    }
    if (bits == 64) {
        int64_t nn = n, inc = 1;
        aim_ext_dcopy(&nn, x, &inc, y, &inc);
        return AIM_OK;
    }
#endif
    memcpy(y, x, (size_t)n * sizeof(double));
    return AIM_OK;
}

int32_t aim_dscal(int32_t n, double alpha, double *x)
{
    if (n < 0 || (n > 0 && !x)) return AIM_ERR_ARG;
    if ((size_t)n > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (n == 0) return AIM_OK;
    if (n <= 4) {
        for (int32_t i = 0; i < n; ++i) x[i] *= alpha;
        return AIM_OK;
    }
#ifdef AIM_USE_EXTERNAL_LINALG
    int32_t bits = aim_linalg_int_bits();
    if (bits == 32) {
        int32_t inc = 1;
        aim_ext_dscal(&n, &alpha, x, &inc);
        return AIM_OK;
    }
    if (bits == 64) {
        int64_t nn = n, inc = 1;
        aim_ext_dscal(&nn, &alpha, x, &inc);
        return AIM_OK;
    }
#endif
    for (int32_t i = 0; i < n; ++i) x[i] *= alpha;
    return AIM_OK;
}

int32_t aim_daxpy(int32_t n, double alpha, const double *x, double *y)
{
    if (n < 0 || (n > 0 && !y) || (n > 0 && alpha != 0.0 && !x)) return AIM_ERR_ARG;
    if ((size_t)n > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (n == 0 || alpha == 0.0) return AIM_OK;
    if (x == y) return aim_dscal(n, 1.0 + alpha, y);
    if (n <= 4) {
        for (int32_t i = 0; i < n; ++i) y[i] += alpha * x[i];
        return AIM_OK;
    }
#ifdef AIM_USE_EXTERNAL_LINALG
    int32_t bits = aim_linalg_int_bits();
    if (bits == 32) {
        int32_t inc = 1;
        aim_ext_daxpy(&n, &alpha, x, &inc, y, &inc);
        return AIM_OK;
    }
    if (bits == 64) {
        int64_t nn = n, inc = 1;
        aim_ext_daxpy(&nn, &alpha, x, &inc, y, &inc);
        return AIM_OK;
    }
#endif
    for (int32_t i = 0; i < n; ++i) y[i] += alpha * x[i];
    return AIM_OK;
}

int32_t aim_ddot(int32_t n, const double *x, const double *y, double *dot_out)
{
    if (n < 0 || !dot_out || (n > 0 && (!x || !y))) return AIM_ERR_ARG;
    if ((size_t)n > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (n == 0) {
        *dot_out = 0.0;
        return AIM_OK;
    }
    if (n <= 4) {
        double sum = 0.0;
        for (int32_t i = 0; i < n; ++i) sum += x[i] * y[i];
        *dot_out = sum;
        return AIM_OK;
    }
#ifdef AIM_USE_EXTERNAL_LINALG
    int32_t bits = aim_linalg_int_bits();
    if (bits == 32) {
        int32_t inc = 1;
        *dot_out = aim_ext_ddot(&n, x, &inc, y, &inc);
        return AIM_OK;
    }
    if (bits == 64) {
        int64_t nn = n, inc = 1;
        *dot_out = aim_ext_ddot(&nn, x, &inc, y, &inc);
        return AIM_OK;
    }
#endif
    double sum = 0.0;
    for (int32_t i = 0; i < n; ++i) sum += x[i] * y[i];
    *dot_out = sum;
    return AIM_OK;
}

int32_t aim_dnrm2(int32_t n, const double *x, double *norm_out)
{
    if (n < 0 || !norm_out || (n > 0 && !x)) return AIM_ERR_ARG;
    if ((size_t)n > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (n == 0) {
        *norm_out = 0.0;
        return AIM_OK;
    }
#ifdef AIM_USE_EXTERNAL_LINALG
    if (n > 4) {
        int32_t bits = aim_linalg_int_bits();
        if (bits == 32) {
            int32_t inc = 1;
            *norm_out = aim_ext_dnrm2(&n, x, &inc);
            return AIM_OK;
        }
        if (bits == 64) {
            int64_t nn = n, inc = 1;
            *norm_out = aim_ext_dnrm2(&nn, x, &inc);
            return AIM_OK;
        }
    }
#endif
    double scale = 0.0, sumsq = 1.0;
    for (int32_t i = 0; i < n; ++i) {
        double a = fabs(x[i]);
        if (a == 0.0) continue;
        if (scale < a) {
            double r = scale / a;
            sumsq = 1.0 + sumsq * r * r;
            scale = a;
        } else {
            double r = a / scale;
            sumsq += r * r;
        }
    }
    *norm_out = (scale == 0.0) ? 0.0 : scale * sqrt(sumsq);
    return AIM_OK;
}

int32_t aim_dger(int32_t m, int32_t n, double alpha,
                 const double *x, const double *y, double *A, int32_t lda)
{
    if (m < 0 || n < 0 || lda < n || (m > 0 && n > 0 && alpha != 0.0 && (!x || !y || !A)))
        return AIM_ERR_ARG;
    if (m == 0 || n == 0 || alpha == 0.0) return AIM_OK;
    if (!aim_matrix_fits(m, lda)) return AIM_ERR_RANGE;
#ifdef AIM_USE_EXTERNAL_LINALG
    if (m > 4 || n > 4) {
        int32_t bits = aim_linalg_int_bits();
        if (bits == 32) {
            int32_t inc = 1, m_f = n, n_f = m, lda_f = lda;
            aim_ext_dger(&m_f, &n_f, &alpha, y, &inc, x, &inc, A, &lda_f);
            return AIM_OK;
        }
        if (bits == 64) {
            int64_t inc = 1, m_f = n, n_f = m, lda_f = lda;
            aim_ext_dger(&m_f, &n_f, &alpha, y, &inc, x, &inc, A, &lda_f);
            return AIM_OK;
        }
    }
#endif
    for (int32_t i = 0; i < m; ++i)
        for (int32_t j = 0; j < n; ++j)
            A[(size_t)i * (size_t)lda + (size_t)j] += alpha * x[i] * y[j];
    return AIM_OK;
}

int32_t aim_zgemv(int32_t trans_a, int32_t m, int32_t n, double alpha,
                  const double *A_re, const double *A_im,
                  const double *x_re, const double *x_im, double beta,
                  double *y_re, double *y_im)
{
    if (trans_a < 0 || trans_a > 2 || m < 0 || n < 0) return AIM_ERR_ARG;
    int32_t trans = trans_a != 0;
    double sign_im = (trans_a == 2) ? -1.0 : 1.0;
    int32_t ny = trans ? n : m;
    if (ny > 0 && (!y_re || !y_im)) return AIM_ERR_ARG;
    if (alpha != 0.0 && m > 0 && n > 0 && (!A_re || !A_im || !x_re || !x_im)) return AIM_ERR_ARG;
    if (!aim_matrix_fits(ny, 1) || (alpha != 0.0 && !aim_matrix_fits(m, n))) return AIM_ERR_RANGE;
    int32_t rc = aim_dgemv(trans, m, n, alpha, A_re, x_re, beta, y_re);
    if (rc == AIM_OK) rc = aim_dgemv(trans, m, n, -alpha * sign_im, A_im, x_im, 1.0, y_re);
    if (rc == AIM_OK) rc = aim_dgemv(trans, m, n, alpha, A_re, x_im, beta, y_im);
    if (rc == AIM_OK) rc = aim_dgemv(trans, m, n, alpha * sign_im, A_im, x_re, 1.0, y_im);
    return rc;
}

int32_t aim_zgemm(int32_t trans_a, int32_t trans_b, int32_t m, int32_t n, int32_t k, double alpha,
                  const double *A_re, const double *A_im, const double *B_re, const double *B_im,
                  double beta, double *C_re, double *C_im)
{
    if (trans_a < 0 || trans_a > 2 || trans_b < 0 || trans_b > 2 || m < 0 || n < 0 || k < 0 ||
        (m > 0 && n > 0 && (!C_re || !C_im)) ||
        (alpha != 0.0 && m > 0 && k > 0 && (!A_re || !A_im)) ||
        (alpha != 0.0 && k > 0 && n > 0 && (!B_re || !B_im))) return AIM_ERR_ARG;
    if (!aim_matrix_fits(m, n) ||
        (alpha != 0.0 && k > 0 && (!aim_matrix_fits(m, k) || !aim_matrix_fits(k, n)))) return AIM_ERR_RANGE;
    int32_t ta = (trans_a != 0), tb = (trans_b != 0);
    double sa = (trans_a == 2) ? -1.0 : 1.0;
    double sb = (trans_b == 2) ? -1.0 : 1.0;
    int32_t rc = aim_dgemm(ta, tb, m, n, k, alpha, A_re, B_re, beta, C_re);
    if (rc == AIM_OK) rc = aim_dgemm(ta, tb, m, n, k, -alpha * sa * sb, A_im, B_im, 1.0, C_re);
    if (rc == AIM_OK) rc = aim_dgemm(ta, tb, m, n, k, alpha * sb, A_re, B_im, beta, C_im);
    if (rc == AIM_OK) rc = aim_dgemm(ta, tb, m, n, k, alpha * sa, A_im, B_re, 1.0, C_im);
    return rc;
}

static int aim_finite_vector(size_t n, const double *x)
{
    for (size_t i = 0; i < n; ++i) if (!isfinite(x[i])) return 0;
    return 1;
}

static int aim_lu_finite(int32_t n, const double *a)
{
    size_t nn = (size_t)n * (size_t)n;
    return aim_finite_vector(nn, a);
}

static int aim_lower_finite(int32_t n, const double *a)
{
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = 0; j <= i; ++j)
            if (!isfinite(a[(size_t)i * (size_t)n + (size_t)j])) return 0;
    return 1;
}

int32_t aim_dgetrf(int32_t n, double *A_lu, int32_t *pivots, int32_t *bad_pivot_out)
{
    if (bad_pivot_out) *bad_pivot_out = -1;
    if (n <= 0 || !A_lu || !pivots) return AIM_ERR_ARG;
    if (!aim_matrix_fits(n, n)) return AIM_ERR_RANGE;
    if (!aim_lu_finite(n, A_lu)) return AIM_ERR_ARG;
#ifdef AIM_USE_EXTERNAL_LINALG
    if (n > 4) {
    int32_t bits = aim_linalg_int_bits();
    if (bits == 32) {
        int32_t info = 0, lda = n;
        int32_t aim_mkl_saved = aim_mkl_serial_guard_enter(n <= 128);
        aim_ext_dgetrf(&n, &n, A_lu, &lda, pivots, &info);
        aim_mkl_serial_guard_leave(aim_mkl_saved);
        if (info > 0) { if (bad_pivot_out) *bad_pivot_out = info - 1; return AIM_ERR_CONVERGE; }
        if (info != 0) return AIM_ERR_ARG;
        for (int32_t i = 0; i < n; ++i) if (pivots[i] < 1 || pivots[i] > n) return AIM_ERR_RANGE;
        return aim_lu_finite(n, A_lu) ? AIM_OK : AIM_ERR_RANGE;
    }
    if (bits == 64) {
        if ((size_t)n > SIZE_MAX / sizeof(int64_t)) return AIM_ERR_RANGE;
        int64_t *piv64 = (int64_t *)malloc((size_t)n * sizeof(*piv64));
        if (!piv64) return AIM_ERR_NOMEM;
        int64_t nn = n, lda = n, info = 0;
        int32_t aim_mkl_saved = aim_mkl_serial_guard_enter(n <= 128);
        aim_ext_dgetrf(&nn, &nn, A_lu, &lda, piv64, &info);
        aim_mkl_serial_guard_leave(aim_mkl_saved);
        if (info > 0) { if (bad_pivot_out) *bad_pivot_out = (int32_t)(info - 1); free(piv64); return AIM_ERR_CONVERGE; }
        if (info != 0) { free(piv64); return AIM_ERR_ARG; }
        for (int32_t i = 0; i < n; ++i) {
            if (piv64[i] < 1 || piv64[i] > n) { free(piv64); return AIM_ERR_RANGE; }
            pivots[i] = (int32_t)piv64[i];
        }
        free(piv64);
        return aim_lu_finite(n, A_lu) ? AIM_OK : AIM_ERR_RANGE;
    }
    }
#endif
    for (int32_t k = 0; k < n; ++k) {
        int32_t p = k;
        double pabs = fabs(A_lu[(size_t)k * (size_t)n + (size_t)k]);
        for (int32_t i = k + 1; i < n; ++i) {
            double v = fabs(A_lu[(size_t)i * (size_t)n + (size_t)k]);
            if (v > pabs) { p = i; pabs = v; }
        }
        if (!(pabs > DBL_MIN) || !isfinite(pabs)) {
            if (bad_pivot_out) *bad_pivot_out = k;
            return AIM_ERR_CONVERGE;
        }
        pivots[k] = p + 1;
        if (p != k) for (int32_t j = 0; j < n; ++j) {
            double t = A_lu[(size_t)k * (size_t)n + (size_t)j];
            A_lu[(size_t)k * (size_t)n + (size_t)j] = A_lu[(size_t)p * (size_t)n + (size_t)j];
            A_lu[(size_t)p * (size_t)n + (size_t)j] = t;
        }
        double akk = A_lu[(size_t)k * (size_t)n + (size_t)k];
        for (int32_t i = k + 1; i < n; ++i) {
            size_t ik = (size_t)i * (size_t)n + (size_t)k;
            A_lu[ik] /= akk;
            double f = A_lu[ik];
            for (int32_t j = k + 1; j < n; ++j)
                A_lu[(size_t)i * (size_t)n + (size_t)j] -= f * A_lu[(size_t)k * (size_t)n + (size_t)j];
        }
    }
    return aim_lu_finite(n, A_lu) ? AIM_OK : AIM_ERR_RANGE;
}

int32_t aim_dgetrs(int32_t n, int32_t nrhs, const double *A_lu, const int32_t *pivots,
                   const double *B_rhs, double *X_out)
{
    if (n <= 0 || nrhs <= 0 || !A_lu || !pivots || !B_rhs || !X_out) return AIM_ERR_ARG;
    if (!aim_matrix_fits(n, n) || !aim_matrix_fits(n, nrhs)) return AIM_ERR_RANGE;
    for (int32_t i = 0; i < n; ++i) if (pivots[i] < 1 || pivots[i] > n) return AIM_ERR_ARG;
    size_t count = (size_t)n * (size_t)nrhs;
    if (count > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
#ifdef AIM_USE_EXTERNAL_LINALG
    if (n > 4) {
    int32_t bits = aim_linalg_int_bits();
    if (bits > 0) {
        double *bcol = X_out;
        if (nrhs == 1) {
            if (X_out != B_rhs) memmove(X_out, B_rhs, count * sizeof(double));
        } else {
            bcol = (double *)malloc(count * sizeof(*bcol));
            if (!bcol) return AIM_ERR_NOMEM;
            for (int32_t i = 0; i < n; ++i) for (int32_t j = 0; j < nrhs; ++j)
                bcol[(size_t)j * (size_t)n + (size_t)i] = B_rhs[(size_t)i * (size_t)nrhs + (size_t)j];
        }
        char trans = 'T';
        int32_t info = 0;
        if (bits == 32) {
            int32_t lda = n, ldb = n;
            aim_ext_dgetrs(&trans, &n, &nrhs, A_lu, &lda, pivots, bcol, &ldb, &info, (size_t)1);
        } else {
            if ((size_t)n > SIZE_MAX / sizeof(int64_t)) { if (nrhs != 1) free(bcol); return AIM_ERR_RANGE; }
            int64_t *piv64 = (int64_t *)malloc((size_t)n * sizeof(*piv64));
            if (!piv64) { if (nrhs != 1) free(bcol); return AIM_ERR_NOMEM; }
            for (int32_t i = 0; i < n; ++i) piv64[i] = pivots[i];
            int64_t nn = n, nr = nrhs, lda = n, ldb = n, info64 = 0;
            aim_ext_dgetrs(&trans, &nn, &nr, A_lu, &lda, piv64, bcol, &ldb, &info64, (size_t)1);
            free(piv64);
            if (info64 != 0) { if (nrhs != 1) free(bcol); return AIM_ERR_CONVERGE; }
            info = (int32_t)info64;
        }
        if (info != 0) { if (nrhs != 1) free(bcol); return AIM_ERR_CONVERGE; }
        if (nrhs != 1) {
            for (int32_t i = 0; i < n; ++i) for (int32_t j = 0; j < nrhs; ++j)
                X_out[(size_t)i * (size_t)nrhs + (size_t)j] = bcol[(size_t)j * (size_t)n + (size_t)i];
            free(bcol);
        }
        return aim_finite_vector(count, X_out) ? AIM_OK : AIM_ERR_RANGE;
    }
    }
#endif
    memmove(X_out, B_rhs, count * sizeof(double));
    for (int32_t k = 0; k < n; ++k) if (pivots[k] - 1 != k) for (int32_t j = 0; j < nrhs; ++j) {
        size_t a = (size_t)k * (size_t)nrhs + (size_t)j;
        size_t b = (size_t)(pivots[k] - 1) * (size_t)nrhs + (size_t)j;
        double t = X_out[a]; X_out[a] = X_out[b]; X_out[b] = t;
    }
    for (int32_t i = 0; i < n; ++i) for (int32_t k = 0; k < i; ++k) for (int32_t j = 0; j < nrhs; ++j)
        X_out[(size_t)i * (size_t)nrhs + (size_t)j] -= A_lu[(size_t)i * (size_t)n + (size_t)k] *
                                                        X_out[(size_t)k * (size_t)nrhs + (size_t)j];
    for (int32_t i = n; i-- > 0;) {
        double d = A_lu[(size_t)i * (size_t)n + (size_t)i];
        if (!(fabs(d) > DBL_MIN) || !isfinite(d)) return AIM_ERR_CONVERGE;
        for (int32_t k = i + 1; k < n; ++k) for (int32_t j = 0; j < nrhs; ++j)
            X_out[(size_t)i * (size_t)nrhs + (size_t)j] -= A_lu[(size_t)i * (size_t)n + (size_t)k] *
                                                            X_out[(size_t)k * (size_t)nrhs + (size_t)j];
        for (int32_t j = 0; j < nrhs; ++j) X_out[(size_t)i * (size_t)nrhs + (size_t)j] /= d;
    }
    return aim_finite_vector(count, X_out) ? AIM_OK : AIM_ERR_RANGE;
}

int32_t aim_dpotrf(int32_t n, double *A_lower, int32_t *bad_pivot_out)
{
    if (bad_pivot_out) *bad_pivot_out = -1;
    if (n <= 0 || !A_lower) return AIM_ERR_ARG;
    if (!aim_matrix_fits(n, n)) return AIM_ERR_RANGE;
    for (int32_t i = 0; i < n; ++i) for (int32_t j = 0; j <= i; ++j)
        if (!isfinite(A_lower[(size_t)i * (size_t)n + (size_t)j])) return AIM_ERR_ARG;
#ifdef AIM_USE_EXTERNAL_LINALG
    if (n > 4) {
    int32_t bits = aim_linalg_int_bits();
    if (bits == 32) {
        char uplo = 'U';
        int32_t info = 0, lda = n;
        int32_t aim_mkl_saved = aim_mkl_serial_guard_enter(n <= 128);
        aim_ext_dpotrf(&uplo, &n, A_lower, &lda, &info, (size_t)1);
        aim_mkl_serial_guard_leave(aim_mkl_saved);
        if (info > 0) { if (bad_pivot_out) *bad_pivot_out = info - 1; return AIM_ERR_CONVERGE; }
        if (info != 0) return AIM_ERR_ARG;
        return aim_lower_finite(n, A_lower) ? AIM_OK : AIM_ERR_RANGE;
    }
    if (bits == 64) {
        char uplo = 'U';
        int64_t nn = n, lda = n, info = 0;
        int32_t aim_mkl_saved = aim_mkl_serial_guard_enter(n <= 128);
        aim_ext_dpotrf(&uplo, &nn, A_lower, &lda, &info, (size_t)1);
        aim_mkl_serial_guard_leave(aim_mkl_saved);
        if (info > 0) { if (bad_pivot_out) *bad_pivot_out = (int32_t)(info - 1); return AIM_ERR_CONVERGE; }
        if (info != 0) return AIM_ERR_ARG;
        return aim_lower_finite(n, A_lower) ? AIM_OK : AIM_ERR_RANGE;
    }
    }
#endif
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j <= i; ++j) {
            double s = A_lower[(size_t)i * (size_t)n + (size_t)j];
            for (int32_t k = 0; k < j; ++k)
                s -= A_lower[(size_t)i * (size_t)n + (size_t)k] * A_lower[(size_t)j * (size_t)n + (size_t)k];
            if (i == j) {
                if (!isfinite(s) || s <= 0.0) {
                    if (bad_pivot_out) *bad_pivot_out = i;
                    return AIM_ERR_CONVERGE;
                }
                A_lower[(size_t)i * (size_t)n + (size_t)i] = sqrt(s);
            } else {
                double d = A_lower[(size_t)j * (size_t)n + (size_t)j];
                if (!(d > DBL_MIN)) return AIM_ERR_CONVERGE;
                A_lower[(size_t)i * (size_t)n + (size_t)j] = s / d;
            }
        }
    }
    return aim_lower_finite(n, A_lower) ? AIM_OK : AIM_ERR_RANGE;
}

int32_t aim_dpotrs(int32_t n, int32_t nrhs, const double *A_lower, const double *B_rhs, double *X_out)
{
    if (n <= 0 || nrhs <= 0 || !A_lower || !B_rhs || !X_out) return AIM_ERR_ARG;
    if (!aim_matrix_fits(n, n) || !aim_matrix_fits(n, nrhs)) return AIM_ERR_RANGE;
    size_t count = (size_t)n * (size_t)nrhs;
    if (count > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
#ifdef AIM_USE_EXTERNAL_LINALG
    if (n > 4) {
    int32_t bits = aim_linalg_int_bits();
    if (bits > 0) {
        double *bcol = X_out;
        if (nrhs == 1) {
            if (X_out != B_rhs) memmove(X_out, B_rhs, count * sizeof(double));
        } else {
            bcol = (double *)malloc(count * sizeof(*bcol));
            if (!bcol) return AIM_ERR_NOMEM;
            for (int32_t i = 0; i < n; ++i) for (int32_t j = 0; j < nrhs; ++j)
                bcol[(size_t)j * (size_t)n + (size_t)i] = B_rhs[(size_t)i * (size_t)nrhs + (size_t)j];
        }
        char uplo = 'U';
        int32_t info = 0;
        if (bits == 32) {
            int32_t lda = n, ldb = n;
            aim_ext_dpotrs(&uplo, &n, &nrhs, A_lower, &lda, bcol, &ldb, &info, (size_t)1);
        } else {
            int64_t nn = n, nr = nrhs, lda = n, ldb = n, info64 = 0;
            aim_ext_dpotrs(&uplo, &nn, &nr, A_lower, &lda, bcol, &ldb, &info64, (size_t)1);
            if (info64 != 0) { if (nrhs != 1) free(bcol); return AIM_ERR_CONVERGE; }
        }
        if (info != 0) { if (nrhs != 1) free(bcol); return AIM_ERR_CONVERGE; }
        if (nrhs != 1) {
            for (int32_t i = 0; i < n; ++i) for (int32_t j = 0; j < nrhs; ++j)
                X_out[(size_t)i * (size_t)nrhs + (size_t)j] = bcol[(size_t)j * (size_t)n + (size_t)i];
            free(bcol);
        }
        return aim_finite_vector(count, X_out) ? AIM_OK : AIM_ERR_RANGE;
    }
    }
#endif
    memmove(X_out, B_rhs, count * sizeof(double));
    for (int32_t i = 0; i < n; ++i) {
        double d = A_lower[(size_t)i * (size_t)n + (size_t)i];
        if (!(d > DBL_MIN) || !isfinite(d)) return AIM_ERR_CONVERGE;
        for (int32_t j = 0; j < nrhs; ++j) {
            double v = X_out[(size_t)i * (size_t)nrhs + (size_t)j];
            for (int32_t k = 0; k < i; ++k)
                v -= A_lower[(size_t)i * (size_t)n + (size_t)k] * X_out[(size_t)k * (size_t)nrhs + (size_t)j];
            X_out[(size_t)i * (size_t)nrhs + (size_t)j] = v / d;
        }
    }
    for (int32_t i = n; i-- > 0;) for (int32_t j = 0; j < nrhs; ++j) {
        double v = X_out[(size_t)i * (size_t)nrhs + (size_t)j];
        for (int32_t k = i + 1; k < n; ++k)
            v -= A_lower[(size_t)k * (size_t)n + (size_t)i] * X_out[(size_t)k * (size_t)nrhs + (size_t)j];
        X_out[(size_t)i * (size_t)nrhs + (size_t)j] = v / A_lower[(size_t)i * (size_t)n + (size_t)i];
    }
    return aim_finite_vector(count, X_out) ? AIM_OK : AIM_ERR_RANGE;
}

/* Average symmetric partners without overflowing or flushing equal subnormals. */
static double aim_linalg_midpoint(double a, double b)
{
    if (fabs(a) <= DBL_MAX / 2 && fabs(b) <= DBL_MAX / 2) return (a + b) * 0.5;
    return a * 0.5 + b * 0.5;
}

/* Pure-C17 Householder tridiagonalization + implicit Wilkinson QL symmetric eigensolver */
static int32_t aim_internal_dsyev(int32_t n, const double *A_sym, double *d, double *Z_out)
{
    size_t nn = (size_t)n * (size_t)n;
    double *Z = (double *)malloc(nn * sizeof(double));
    double *e = (double *)calloc((size_t)n + 1, sizeof(double));
    if (!Z || !e) {
        free(Z);
        free(e);
        return AIM_ERR_NOMEM;
    }
    double peak = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            size_t ij = (size_t)i * (size_t)n + (size_t)j;
            Z[ij] = aim_linalg_midpoint(A_sym[ij], A_sym[(size_t)j * (size_t)n + (size_t)i]);
            if (!isfinite(Z[ij])) { free(Z); free(e); return AIM_ERR_ARG; }
            peak = fmax(peak, fabs(Z[ij]));
        }
    }

    /* Keep the tridiagonal reduction and QL rotations within normal range.
     * Scaling by an exact power of two leaves the eigenvectors unchanged. */
    int scale_exp = 0;
    if (peak > sqrt(DBL_MAX) || (peak > 0.0 && peak < sqrt(DBL_MIN))) {
        frexp(peak, &scale_exp);
        for (size_t k = 0; k < nn; ++k) Z[k] = ldexp(Z[k], -scale_exp);
    }

    /* 1. Householder reduction to real symmetric tridiagonal form (tred2) */
    for (int32_t i = n - 1; i >= 1; --i) {
        int32_t l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            for (int32_t k = 0; k <= l; ++k) {
                scale += fabs(Z[(size_t)i * (size_t)n + (size_t)k]);
            }
            if (scale == 0.0) {
                e[i] = Z[(size_t)i * (size_t)n + (size_t)l];
            } else {
                for (int32_t k = 0; k <= l; ++k) {
                    Z[(size_t)i * (size_t)n + (size_t)k] /= scale;
                    double v = Z[(size_t)i * (size_t)n + (size_t)k];
                    h += v * v;
                }
                double f = Z[(size_t)i * (size_t)n + (size_t)l];
                double g = (f >= 0.0) ? -sqrt(h) : sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                Z[(size_t)i * (size_t)n + (size_t)l] = f - g;
                f = 0.0;
                for (int32_t j = 0; j <= l; ++j) {
                    Z[(size_t)j * (size_t)n + (size_t)i] = Z[(size_t)i * (size_t)n + (size_t)j] / h;
                    g = 0.0;
                    for (int32_t k = 0; k <= j; ++k) {
                        g += Z[(size_t)j * (size_t)n + (size_t)k] * Z[(size_t)i * (size_t)n + (size_t)k];
                    }
                    for (int32_t k = j + 1; k <= l; ++k) {
                        g += Z[(size_t)k * (size_t)n + (size_t)j] * Z[(size_t)i * (size_t)n + (size_t)k];
                    }
                    e[j] = g / h;
                    f += e[j] * Z[(size_t)i * (size_t)n + (size_t)j];
                }
                double hh = f / (h + h);
                for (int32_t j = 0; j <= l; ++j) {
                    f = Z[(size_t)i * (size_t)n + (size_t)j];
                    e[j] = g = e[j] - hh * f;
                    for (int32_t k = 0; k <= j; ++k) {
                        Z[(size_t)j * (size_t)n + (size_t)k] -= (
                            f * e[k] + g * Z[(size_t)i * (size_t)n + (size_t)k]);
                    }
                }
            }
        } else {
            e[i] = Z[(size_t)i * (size_t)n + (size_t)l];
        }
        d[i] = h;
    }
    d[0] = 0.0;
    e[0] = 0.0;

    for (int32_t i = 0; i < n; ++i) {
        int32_t l = i - 1;
        if (d[i] != 0.0) {
            for (int32_t j = 0; j <= l; ++j) {
                double g = 0.0;
                for (int32_t k = 0; k <= l; ++k) {
                    g += Z[(size_t)i * (size_t)n + (size_t)k] * Z[(size_t)k * (size_t)n + (size_t)j];
                }
                for (int32_t k = 0; k <= l; ++k) {
                    Z[(size_t)k * (size_t)n + (size_t)j] -= g * Z[(size_t)k * (size_t)n + (size_t)i];
                }
            }
        }
        d[i] = Z[(size_t)i * (size_t)n + (size_t)i];
        Z[(size_t)i * (size_t)n + (size_t)i] = 1.0;
        for (int32_t j = 0; j <= l; ++j) {
            Z[(size_t)j * (size_t)n + (size_t)i] = 0.0;
            Z[(size_t)i * (size_t)n + (size_t)j] = 0.0;
        }
    }

    /* 2. Implicit Wilkinson-shifted QL iterations (tqli) */
    for (int32_t i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0;

    for (int32_t l = 0; l < n; ++l) {
        int32_t iter = 0;
        int32_t m;
        do {
            for (m = l; m < n - 1; ++m) {
                double dd = fabs(d[m]) + fabs(d[m + 1]);
                if (fabs(e[m]) <= 1e-15 * dd) break;
            }
            if (m != l) {
                if (++iter > 120) {
                    free(Z);
                    free(e);
                    return AIM_ERR_CONVERGE;
                }
                double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
                double r = hypot(g, 1.0);
                g = d[m] - d[l] + e[l] / (g + ((g >= 0.0) ? fabs(r) : -fabs(r)));
                double s = 1.0, c = 1.0, p = 0.0;
                int32_t i;
                for (i = m - 1; i >= l; --i) {
                    double f = s * e[i];
                    double b = c * e[i];
                    r = hypot(f, g);
                    e[i + 1] = r;
                    if (r == 0.0) {
                        d[i + 1] -= p;
                        e[m] = 0.0;
                        break;
                    }
                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;
                    for (int32_t k = 0; k < n; ++k) {
                        double fz = Z[(size_t)k * (size_t)n + (size_t)(i + 1)];
                        Z[(size_t)k * (size_t)n + (size_t)(i + 1)] = s * Z[(size_t)k * (size_t)n + (size_t)i] + c * fz;
                        Z[(size_t)k * (size_t)n + (size_t)i]       = c * Z[(size_t)k * (size_t)n + (size_t)i] - s * fz;
                    }
                }
                if (r == 0.0 && i >= l) continue;
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        } while (m != l);
    }

    /* Sort eigenvalues ascending and reorder columns of Z */
    for (int32_t i = 0; i < n - 1; ++i) {
        int32_t k = i;
        double p = d[i];
        for (int32_t j = i + 1; j < n; ++j) {
            if (d[j] < p) { k = j; p = d[j]; }
        }
        if (k != i) {
            d[k] = d[i];
            d[i] = p;
            for (int32_t r = 0; r < n; ++r) {
                double tmp = Z[(size_t)r * (size_t)n + (size_t)i];
                Z[(size_t)r * (size_t)n + (size_t)i] = Z[(size_t)r * (size_t)n + (size_t)k];
                Z[(size_t)r * (size_t)n + (size_t)k] = tmp;
            }
        }
    }

    for (int32_t i = 0; i < n; ++i) {
        if (scale_exp != 0) d[i] = ldexp(d[i], scale_exp);
        if (!isfinite(d[i])) { free(Z); free(e); return AIM_ERR_RANGE; }
    }
    if (Z_out) {
        memcpy(Z_out, Z, nn * sizeof(double));
    }
    free(Z);
    free(e);
    return AIM_OK;
}

/* Fixed-size Jacobi kernel avoids the allocator and LAPACK call overhead for the 1x1 through 4x4 systems that dominate
 * topology, geometry, and local response calculations. Eigenvectors are returned as columns in row-major storage. */
static int32_t aim_small_dsyev(int32_t n, const double *A_sym, double *evals, double *evecs)
{
    double a[16] = {0.0}, v[16] = {0.0};
    double peak = 0.0;
    int scale_exp = 0;
    for (int32_t i = 0; i < n; ++i) for (int32_t j = 0; j < n; ++j) {
        size_t ij = (size_t)i * (size_t)n + (size_t)j;
        a[ij] = aim_linalg_midpoint(A_sym[ij], A_sym[(size_t)j * (size_t)n + (size_t)i]);
        if (!isfinite(a[ij])) return AIM_ERR_ARG;
        peak = fmax(peak, fabs(a[ij]));
        if (evecs) v[ij] = (i == j) ? 1.0 : 0.0;
    }
    if (peak > sqrt(DBL_MAX) || (peak > 0.0 && peak < sqrt(DBL_MIN))) {
        frexp(peak, &scale_exp);
        for (int32_t i = 0; i < n * n; ++i) a[i] = ldexp(a[i], -scale_exp);
        peak = ldexp(peak, -scale_exp);
    }
    if (n > 1) {
        const double tol = 2.0 * DBL_EPSILON * peak;
        int converged = 0;
        for (int iter = 0; iter < 80; ++iter) {
            int32_t p = 0, q = 1;
            double off = 0.0;
            for (int32_t i = 0; i < n; ++i) for (int32_t j = i + 1; j < n; ++j) {
                double x = fabs(a[(size_t)i * (size_t)n + (size_t)j]);
                if (x > off) { off = x; p = i; q = j; }
            }
            if (off <= tol || off == 0.0) { converged = 1; break; }
            size_t pp = (size_t)p * (size_t)n + (size_t)p;
            size_t qq = (size_t)q * (size_t)n + (size_t)q;
            size_t pq = (size_t)p * (size_t)n + (size_t)q;
            double app = a[pp], aqq = a[qq], apq = a[pq];
            double tau = (aqq - app) / (2.0 * apq);
            double t = (tau >= 0.0) ? 1.0 / (tau + hypot(1.0, tau))
                                    : -1.0 / (-tau + hypot(1.0, tau));
            double c = 1.0 / hypot(1.0, t), s = t * c;
            a[pp] = app - t * apq;
            a[qq] = aqq + t * apq;
            a[pq] = a[(size_t)q * (size_t)n + (size_t)p] = 0.0;
            for (int32_t r = 0; r < n; ++r) {
                if (r != p && r != q) {
                    size_t rp = (size_t)r * (size_t)n + (size_t)p;
                    size_t rq = (size_t)r * (size_t)n + (size_t)q;
                    double arp = a[rp], arq = a[rq];
                    a[rp] = a[(size_t)p * (size_t)n + (size_t)r] = c * arp - s * arq;
                    a[rq] = a[(size_t)q * (size_t)n + (size_t)r] = s * arp + c * arq;
                }
                if (evecs) {
                    size_t rp = (size_t)r * (size_t)n + (size_t)p;
                    size_t rq = (size_t)r * (size_t)n + (size_t)q;
                    double vrp = v[rp], vrq = v[rq];
                    v[rp] = c * vrp - s * vrq;
                    v[rq] = s * vrp + c * vrq;
                }
            }
        }
        if (!converged) return AIM_ERR_CONVERGE;
    }
    for (int32_t i = 0; i < n; ++i) {
        evals[i] = ldexp(a[(size_t)i * (size_t)n + (size_t)i], scale_exp);
        if (!isfinite(evals[i])) return AIM_ERR_RANGE;
    }
    for (int32_t i = 0; i < n - 1; ++i) {
        int32_t k = i;
        for (int32_t j = i + 1; j < n; ++j) if (evals[j] < evals[k]) k = j;
        if (k != i) {
            double d = evals[i]; evals[i] = evals[k]; evals[k] = d;
            if (evecs) {
                for (int32_t r = 0; r < n; ++r) {
                    double x = v[(size_t)r * (size_t)n + (size_t)i];
                    v[(size_t)r * (size_t)n + (size_t)i] = v[(size_t)r * (size_t)n + (size_t)k];
                    v[(size_t)r * (size_t)n + (size_t)k] = x;
                }
            }
        }
    }
    if (evecs) memcpy(evecs, v, (size_t)n * (size_t)n * sizeof(double));
    return AIM_OK;
}

int32_t aim_dsyev(int32_t n, const double *A_sym, double *evals_out, double *evecs_out)
{
    if (n <= 0 || !A_sym || !evals_out) {
        return AIM_ERR_ARG;
    }
    if (!aim_matrix_fits(n, n)) return AIM_ERR_RANGE;
    /* Keep small and medium symmetric eigensystems on the provider-independent
     * kernels. Vendor DSYEV has previously shifted the H2+ L_chem result across
     * its tight parity tolerance; the tiny path also avoids dispatch for the
     * 1x1 through 4x4 cases. Revisit this cutoff only with parity evidence. */
    if (n <= 128)
        return (n <= 4) ? aim_small_dsyev(n, A_sym, evals_out, evecs_out)
                        : aim_internal_dsyev(n, A_sym, evals_out, evecs_out);
#ifdef AIM_USE_EXTERNAL_LINALG
    int32_t bits = aim_linalg_int_bits();
    if (bits <= 0) {
        return (n <= 4) ? aim_small_dsyev(n, A_sym, evals_out, evecs_out)
                        : aim_internal_dsyev(n, A_sym, evals_out, evecs_out);
    }
    size_t nn = (size_t)n * (size_t)n;
    double *A_col = (double *)malloc(nn * sizeof(double));
    if (!A_col) return AIM_ERR_NOMEM;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            size_t ij = (size_t)i * (size_t)n + (size_t)j, ji = (size_t)j * (size_t)n + (size_t)i;
            A_col[ji] = aim_linalg_midpoint(A_sym[ij], A_sym[ji]);
            if (!isfinite(A_col[ji])) { free(A_col); return AIM_ERR_ARG; }
        }
    }
    char jobz = evecs_out ? 'V' : 'N';
    char uplo = 'U';
    int64_t info_out = 0;
    int32_t aim_mkl_saved = aim_mkl_serial_guard_enter(n <= 128);
    if (bits == 32) {
        int32_t n_f = n, lda = n, info = 0, lwork = -1;
        double wk_opt = 0.0;
        aim_ext_dsyev(&jobz, &uplo, &n_f, A_col, &lda, evals_out, &wk_opt, &lwork, &info, (size_t)1, (size_t)1);
        if (info != 0 || !isfinite(wk_opt) || wk_opt < 1.0 || wk_opt > INT32_MAX) {
            aim_mkl_serial_guard_leave(aim_mkl_saved);
            free(A_col);
            return aim_internal_dsyev(n, A_sym, evals_out, evecs_out);
        }
        int64_t lw64 = (int64_t)ceil(wk_opt);
        if (lw64 < 3 * (int64_t)n) lw64 = 3 * (int64_t)n;
        if (lw64 > INT32_MAX || !aim_matrix_fits(1, lw64)) {
            aim_mkl_serial_guard_leave(aim_mkl_saved);
            free(A_col);
            return aim_internal_dsyev(n, A_sym, evals_out, evecs_out);
        }
        lwork = (int32_t)lw64;
        double *work = (double *)malloc((size_t)lwork * sizeof(double));
        if (!work) {
            aim_mkl_serial_guard_leave(aim_mkl_saved);
            free(A_col);
            return AIM_ERR_NOMEM;
        }
        info = 0;
        aim_ext_dsyev(&jobz, &uplo, &n_f, A_col, &lda, evals_out, work, &lwork, &info, (size_t)1, (size_t)1);
        free(work);
        info_out = (int64_t)info;
    } else {
        int64_t n_f = (int64_t)n, lda = (int64_t)n, info = 0, lwork = -1;
        double wk_opt = 0.0;
        aim_ext_dsyev(&jobz, &uplo, &n_f, A_col, &lda, evals_out, &wk_opt, &lwork, &info, (size_t)1, (size_t)1);
        if (info != 0 || !isfinite(wk_opt) || wk_opt < 1.0 || wk_opt >= 0x1p63) {
            aim_mkl_serial_guard_leave(aim_mkl_saved);
            free(A_col);
            return aim_internal_dsyev(n, A_sym, evals_out, evecs_out);
        }
        lwork = (int64_t)ceil(wk_opt);
        if (lwork < 3 * n_f) lwork = 3 * n_f;
        if (!aim_matrix_fits(1, lwork)) {
            aim_mkl_serial_guard_leave(aim_mkl_saved);
            free(A_col);
            return aim_internal_dsyev(n, A_sym, evals_out, evecs_out);
        }
        double *work = (double *)malloc((size_t)lwork * sizeof(double));
        if (!work) {
            aim_mkl_serial_guard_leave(aim_mkl_saved);
            free(A_col);
            return AIM_ERR_NOMEM;
        }
        info = 0;
        aim_ext_dsyev(&jobz, &uplo, &n_f, A_col, &lda, evals_out, work, &lwork, &info, (size_t)1, (size_t)1);
        free(work);
        info_out = info;
    }
    aim_mkl_serial_guard_leave(aim_mkl_saved);
    if (info_out != 0) {
        free(A_col);
        return aim_internal_dsyev(n, A_sym, evals_out, evecs_out);
    }
    for (int32_t i = 0; i < n; ++i) {
        if (!isfinite(evals_out[i])) { free(A_col); return AIM_ERR_RANGE; }
    }
    if (evecs_out) {
        /* Fortran col j of A_col -> row-major column j of evecs_out (evecs_out[i*n + j]) */
        for (int32_t i = 0; i < n; ++i) {
            for (int32_t j = 0; j < n; ++j) {
                evecs_out[(size_t)i * (size_t)n + (size_t)j] = A_col[(size_t)j * (size_t)n + (size_t)i];
            }
        }
    }
    free(A_col);
    return AIM_OK;
#else
    return (n <= 4) ? aim_small_dsyev(n, A_sym, evals_out, evecs_out)
                    : aim_internal_dsyev(n, A_sym, evals_out, evecs_out);
#endif
}

/* Zero-_Complex Hermitian eigensolver via 2n x 2n real symmetric isomorphism */
int32_t aim_hermitian_eig(
    int32_t n,
    const double *A_re,
    const double *A_im,
    double *evals_out,
    double *U_re_out,
    double *U_im_out)
{
    if (n <= 0 || !A_re || !A_im || !evals_out) {
        return AIM_ERR_ARG;
    }
    if ((size_t)n > (size_t)INT32_MAX / 2u) return AIM_ERR_RANGE;
    size_t n2s = 2u * (size_t)n;
    if (!aim_matrix_fits(n2s, n2s)) return AIM_ERR_RANGE;
    int32_t n2 = (int32_t)n2s;
    size_t sz2 = n2s * n2s;
    double *M = (double *)calloc(sz2, sizeof(double));
    double *ev2 = (double *)calloc(n2s, sizeof(double));
    double *V2 = (double *)calloc(sz2, sizeof(double));
    double *picked = (double *)calloc(n2s * n2s, sizeof(double));
    if (!M || !ev2 || !V2 || !picked) {
        free(M); free(ev2); free(V2); free(picked);
        return AIM_ERR_NOMEM;
    }

    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            size_t ij = (size_t)i * (size_t)n + (size_t)j;
            size_t ji = (size_t)j * (size_t)n + (size_t)i;
            double re = aim_linalg_midpoint(A_re[ij], A_re[ji]);
            double im = aim_linalg_midpoint(A_im[ij], -A_im[ji]);
            M[(size_t)i * n2s + (size_t)j]             =  re;
            M[(size_t)i * n2s + (size_t)(j + n)]       = -im;
            M[(size_t)(i + n) * n2s + (size_t)j]       =  im;
            M[(size_t)(i + n) * n2s + (size_t)(j + n)] =  re;
        }
    }
    int32_t rc = aim_dsyev(n2, M, ev2, V2);
    if (rc != AIM_OK) {
        free(M); free(ev2); free(V2); free(picked);
        return rc;
    }

    /* Select n symplectic-orthogonal representatives (projecting out both w_m and J w_m), scanning the columns in
     * order and taking each column whose residual after the projection is at least t_sel.
     *
     * Why the scan cannot end short. The 2n columns of V2 are orthonormal. After k representatives the picked
     * vectors w_m, J w_m span a space P of dimension 2k (J maps P onto itself and is antisymmetric, so J w is
     * orthogonal to P when w is), and the squared residuals |(I - P) c|^2 of the 2n columns sum to exactly 2n - 2k.
     * A skipped column stays below t_sel (P only grows), a picked one is 0. A scan that ended with k < n
     * representatives would have examined all 2n columns, so 2(n - k) < (2n - k) t_sel^2, which for k = n - 1 needs
     * (n + 1) t_sel^2 > 2. Hence any t_sel with (n + 1) t_sel^2 < 2 completes the scan; t_sel^2 = 1/(n + 1) is half
     * that bound.
     *
     * Why the threshold is not small. Normalising a residual r divides its error, that of the projection and that of
     * the eigenvectors, by r. The eigenvectors of a cluster of close eigenvalues carry errors far above machine
     * precision. With the earlier threshold r >= 1e-7, a column of a repeated eigenvalue that the picks already
     * spanned, kept above 1e-7 only by such errors, could be taken as a further representative, and the eigenvalue of
     * a later column was then lost with AIM_OK (BCC Li, a = 5.7751 bohr, nk 7, gcc: an overlap matrix came back
     * without its largest eigenvalue; tests/test_eigensolvers.c). With t_sel^2 = 1/(n + 1) the errors grow by at most
     * sqrt(n + 1), and a spanned column, whose residual is only such errors, cannot pass. */
    const double t_sel = 1.0 / sqrt((double)n + 1.0);
    int32_t n_sel = 0;
    double *cand = (double *)malloc((size_t)n2 * sizeof(double));
    if (!cand) {
        free(M); free(ev2); free(V2); free(picked);
        return AIM_ERR_NOMEM;
    }
    for (int32_t col = 0; col < n2 && n_sel < n; ++col) {
        for (int32_t r = 0; r < n2; ++r) cand[r] = V2[(size_t)r * n2 + col];
        for (int32_t pass = 0; pass < 2; ++pass) {
            for (int32_t b = 0; b < 2 * n_sel; ++b) {
                const double *qb = picked + (size_t)b * n2;
                double dot = 0.0;
                for (int32_t r = 0; r < n2; ++r) dot += qb[r] * cand[r];
                for (int32_t r = 0; r < n2; ++r) cand[r] -= dot * qb[r];
            }
        }
        double nrm = 0.0;
        for (int32_t r = 0; r < n2; ++r) nrm += cand[r] * cand[r];
        nrm = sqrt(nrm);
        if (nrm < t_sel) continue;
        for (int32_t r = 0; r < n2; ++r) cand[r] /= nrm;

        evals_out[n_sel] = ev2[col];
        double *q0 = picked + (size_t)(2 * n_sel) * n2;
        double *q1 = picked + (size_t)(2 * n_sel + 1) * n2;
        memcpy(q0, cand, (size_t)n2 * sizeof(double));
        /* J * q0 = (-v, u) */
        for (int32_t r = 0; r < n; ++r) {
            q1[r]     = -cand[r + n];
            q1[r + n] =  cand[r];
        }
        if (U_re_out && U_im_out) {
            for (int32_t r = 0; r < n; ++r) {
                U_re_out[(size_t)r * (size_t)n + (size_t)n_sel] = cand[r];
                U_im_out[(size_t)r * (size_t)n + (size_t)n_sel] = cand[(size_t)r + (size_t)n];
            }
        }
        ++n_sel;
    }

    free(cand);
    free(M); free(ev2); free(V2); free(picked);
    return (n_sel == n) ? AIM_OK : AIM_ERR_CONVERGE;
}

/* Zero-_Complex Quaternion Kramers Hermitian eigensolver via 4n x 4n real symmetric isomorphism */
int32_t aim_quat_eig(
    int32_t n,
    const double *Q_blocks4,
    double *evals_out,
    double *Q_vecs_out)
{
    if (n <= 0 || !Q_blocks4 || !evals_out) {
        return AIM_ERR_ARG;
    }
    if ((size_t)n > (size_t)INT32_MAX / 4u) return AIM_ERR_RANGE;
    size_t n4s = 4u * (size_t)n;
    if (!aim_matrix_fits(n4s, n4s)) return AIM_ERR_RANGE;
    int32_t n4 = (int32_t)n4s;
    size_t nn = (size_t)n * (size_t)n;
    size_t sz4 = n4s * n4s;
    const double *Q0 = Q_blocks4 + 0 * nn;
    const double *Q1 = Q_blocks4 + 1 * nn;
    const double *Q2 = Q_blocks4 + 2 * nn;
    const double *Q3 = Q_blocks4 + 3 * nn;

    double *M4 = (double *)calloc(sz4, sizeof(double));
    double *ev4 = (double *)calloc(n4s, sizeof(double));
    double *V4 = (double *)calloc(sz4, sizeof(double));
    double *picked = (double *)calloc(n4s * n4s, sizeof(double));
    if (!M4 || !ev4 || !V4 || !picked) {
        free(M4); free(ev4); free(V4); free(picked);
        return AIM_ERR_NOMEM;
    }

    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            size_t ij = (size_t)i * (size_t)n + (size_t)j;
            size_t ji = (size_t)j * (size_t)n + (size_t)i;
            double a0 = aim_linalg_midpoint(Q0[ij], Q0[ji]);
            double a1 = aim_linalg_midpoint(Q1[ij], -Q1[ji]);
            double a2 = aim_linalg_midpoint(Q2[ij], -Q2[ji]);
            double a3 = aim_linalg_midpoint(Q3[ij], -Q3[ji]);

            M4[(size_t)(0u * (size_t)n + (size_t)i) * n4s + (0u * (size_t)n + (size_t)j)] =  a0;
            M4[(size_t)(0u * (size_t)n + (size_t)i) * n4s + (1u * (size_t)n + (size_t)j)] = -a1;
            M4[(size_t)(0u * (size_t)n + (size_t)i) * n4s + (2u * (size_t)n + (size_t)j)] = -a2;
            M4[(size_t)(0u * (size_t)n + (size_t)i) * n4s + (3u * (size_t)n + (size_t)j)] = -a3;

            M4[(size_t)(1u * (size_t)n + (size_t)i) * n4s + (0u * (size_t)n + (size_t)j)] =  a1;
            M4[(size_t)(1u * (size_t)n + (size_t)i) * n4s + (1u * (size_t)n + (size_t)j)] =  a0;
            M4[(size_t)(1u * (size_t)n + (size_t)i) * n4s + (2u * (size_t)n + (size_t)j)] = -a3;
            M4[(size_t)(1u * (size_t)n + (size_t)i) * n4s + (3u * (size_t)n + (size_t)j)] =  a2;

            M4[(size_t)(2u * (size_t)n + (size_t)i) * n4s + (0u * (size_t)n + (size_t)j)] =  a2;
            M4[(size_t)(2u * (size_t)n + (size_t)i) * n4s + (1u * (size_t)n + (size_t)j)] =  a3;
            M4[(size_t)(2u * (size_t)n + (size_t)i) * n4s + (2u * (size_t)n + (size_t)j)] =  a0;
            M4[(size_t)(2u * (size_t)n + (size_t)i) * n4s + (3u * (size_t)n + (size_t)j)] = -a1;

            M4[(size_t)(3u * (size_t)n + (size_t)i) * n4s + (0u * (size_t)n + (size_t)j)] =  a3;
            M4[(size_t)(3u * (size_t)n + (size_t)i) * n4s + (1u * (size_t)n + (size_t)j)] = -a2;
            M4[(size_t)(3u * (size_t)n + (size_t)i) * n4s + (2u * (size_t)n + (size_t)j)] =  a1;
            M4[(size_t)(3u * (size_t)n + (size_t)i) * n4s + (3u * (size_t)n + (size_t)j)] =  a0;
        }
    }

    int32_t rc = aim_dsyev(n4, M4, ev4, V4);
    if (rc != AIM_OK) {
        free(M4); free(ev4); free(V4); free(picked);
        return rc;
    }

    /* The count of aim_hermitian_eig with four vectors per representative: after k of them the picked vectors span
     * a space of dimension 4k (closed under the three right multiplications, which are antisymmetric), and the
     * squared residuals of the 4n columns sum to 4n - 4k. A scan that ended short would need
     * 4(n - k) < (4n - k) t_sel^2, for k = n - 1 (3n + 1) t_sel^2 > 4. Hence any t_sel with (3n + 1) t_sel^2 < 4
     * completes the scan; t_sel^2 = 2/(3n + 1) is half that bound, and a column that the picks already span cannot
     * pass (see there). */
    const double t_sel = sqrt(2.0 / (3.0 * (double)n + 1.0));
    int32_t n_sel = 0;
    double *cand = (double *)malloc((size_t)n4 * sizeof(double));
    if (!cand) {
        free(M4); free(ev4); free(V4); free(picked);
        return AIM_ERR_NOMEM;
    }
    for (int32_t col = 0; col < n4 && n_sel < n; ++col) {
        for (int32_t r = 0; r < n4; ++r) cand[r] = V4[(size_t)r * n4 + col];
        for (int32_t pass = 0; pass < 2; ++pass) {
            for (int32_t b = 0; b < 4 * n_sel; ++b) {
                const double *qb = picked + (size_t)b * n4;
                double dot = 0.0;
                for (int32_t r = 0; r < n4; ++r) dot += qb[r] * cand[r];
                for (int32_t r = 0; r < n4; ++r) cand[r] -= dot * qb[r];
            }
        }
        double nrm = 0.0;
        for (int32_t r = 0; r < n4; ++r) nrm += cand[r] * cand[r];
        nrm = sqrt(nrm);
        if (nrm < t_sel) continue;
        for (int32_t r = 0; r < n4; ++r) cand[r] /= nrm;

        evals_out[n_sel] = ev4[col];
        double *b0 = picked + (size_t)(4 * n_sel + 0) * n4;
        double *b1 = picked + (size_t)(4 * n_sel + 1) * n4;
        double *b2 = picked + (size_t)(4 * n_sel + 2) * n4;
        double *b3 = picked + (size_t)(4 * n_sel + 3) * n4;
        memcpy(b0, cand, (size_t)n4 * sizeof(double));
        for (int32_t r = 0; r < n; ++r) {
            double v0 = cand[0 * n + r], v1 = cand[1 * n + r], v2 = cand[2 * n + r], v3 = cand[3 * n + r];
            /* Right quaternion multiplication by i, j, k spans the 4D Kramers eigenspace */
            b1[0 * n + r] = -v1; b1[1 * n + r] =  v0; b1[2 * n + r] =  v3; b1[3 * n + r] = -v2;
            b2[0 * n + r] = -v2; b2[1 * n + r] = -v3; b2[2 * n + r] =  v0; b2[3 * n + r] =  v1;
            b3[0 * n + r] = -v3; b3[1 * n + r] =  v2; b3[2 * n + r] = -v1; b3[3 * n + r] =  v0;
            if (Q_vecs_out) {
                Q_vecs_out[0 * nn + (size_t)r * n + n_sel] = v0;
                Q_vecs_out[1 * nn + (size_t)r * n + n_sel] = v1;
                Q_vecs_out[2 * nn + (size_t)r * n + n_sel] = v2;
                Q_vecs_out[3 * nn + (size_t)r * n + n_sel] = v3;
            }
        }
        ++n_sel;
    }

    free(cand);
    free(M4); free(ev4); free(V4); free(picked);
    return (n_sel == n) ? AIM_OK : AIM_ERR_CONVERGE;
}

int32_t aim_cholesky_solve(
    int32_t n, int32_t nrhs, const double *A_spd, const double *B_rhs, double *X_out)
{
    if (n <= 0 || nrhs <= 0 || !A_spd || !B_rhs || !X_out) {
        return AIM_ERR_ARG;
    }
    size_t ns = (size_t)n, nrs = (size_t)nrhs;
    if (!aim_matrix_fits(ns, ns) || !aim_matrix_fits(ns, nrs)) return AIM_ERR_RANGE;
    if (n <= 4) {
        double L[16] = {0.0};
        for (int32_t i = 0; i < n; ++i) for (int32_t j = 0; j <= i; ++j)
            L[(size_t)i * ns + (size_t)j] = aim_linalg_midpoint(
                A_spd[(size_t)i * ns + (size_t)j], A_spd[(size_t)j * ns + (size_t)i]);
        int32_t rc = aim_dpotrf(n, L, NULL);
        return (rc == AIM_OK) ? aim_dpotrs(n, nrhs, L, B_rhs, X_out) : rc;
    }
    size_t nn = ns * ns;
    if (nn > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *L = (double *)calloc(nn, sizeof(double));
    if (!L) return AIM_ERR_NOMEM;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j <= i; ++j)
            L[(size_t)i * ns + (size_t)j] = aim_linalg_midpoint(
                A_spd[(size_t)i * ns + (size_t)j], A_spd[(size_t)j * ns + (size_t)i]);
    }
    int32_t rc = aim_dpotrf(n, L, NULL);
    if (rc == AIM_OK) rc = aim_dpotrs(n, nrhs, L, B_rhs, X_out);
    free(L);
    return rc;
}

/* LP64 providers cannot accept dimensions or leading dimensions beyond
 * INT32_MAX. This adapter packs moderate contiguous tiles, including when a
 * source matrix's full row stride is itself too wide for LP64. */
#ifdef AIM_USE_EXTERNAL_LINALG
static int32_t aim_dgemm_i64_lp64_tiles(
    int32_t trans_a, int32_t trans_b, int64_t m, int64_t n, int64_t k,
    double alpha, const double *A, const double *B, double beta, double *C)
{
    const int64_t max_tile_elements = INT64_C(1) << 20;
    int64_t tm = (m < 1024) ? m : 1024;
    int64_t tk = (k < 1024) ? k : 1024;
    int64_t tn = n;
    int64_t n_cap = max_tile_elements / tm;
    if (tn > n_cap) tn = n_cap;
    int64_t k_cap_m = max_tile_elements / tm;
    int64_t k_cap_n = max_tile_elements / tn;
    if (tk > k_cap_m) tk = k_cap_m;
    if (tk > k_cap_n) tk = k_cap_n;
    if (tm <= 0 || tn <= 0 || tk <= 0 || tm > INT32_MAX || tn > INT32_MAX || tk > INT32_MAX)
        return AIM_ERR_RANGE;

    size_t tm_size = (size_t)tm, tn_size = (size_t)tn, tk_size = (size_t)tk;
    size_t a_cap = tm_size * tk_size, b_cap = tk_size * tn_size, c_cap = tm_size * tn_size;
    if (a_cap > SIZE_MAX / sizeof(double) || b_cap > SIZE_MAX / sizeof(double) ||
        c_cap > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *a_tile = (double *)malloc(a_cap * sizeof(*a_tile));
    double *b_tile = (double *)malloc(b_cap * sizeof(*b_tile));
    double *c_tile = (double *)malloc(c_cap * sizeof(*c_tile));
    if (!a_tile || !b_tile || !c_tile) {
        free(a_tile); free(b_tile); free(c_tile);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = AIM_OK;
    for (int64_t i0 = 0; i0 < m && rc == AIM_OK;) {
        int64_t mi = (m - i0 < tm) ? m - i0 : tm;
        for (int64_t j0 = 0; j0 < n && rc == AIM_OK;) {
            int64_t nj = (n - j0 < tn) ? n - j0 : tn;
            size_t mi_size = (size_t)mi, nj_size = (size_t)nj;
            for (int64_t i = 0; i < mi; ++i) {
                for (int64_t j = 0; j < nj; ++j) {
                    size_t dst = (size_t)i * nj_size + (size_t)j;
                    if (beta == 0.0) c_tile[dst] = 0.0;
                    else c_tile[dst] = C[(size_t)(i0 + i) * (size_t)n + (size_t)(j0 + j)];
                }
            }
            for (int64_t k0 = 0; k0 < k && rc == AIM_OK;) {
                int64_t ki = (k - k0 < tk) ? k - k0 : tk;
                size_t ki_size = (size_t)ki;
                if (!trans_a) {
                    for (int64_t i = 0; i < mi; ++i)
                        for (int64_t p = 0; p < ki; ++p)
                            a_tile[(size_t)i * ki_size + (size_t)p] =
                                A[(size_t)(i0 + i) * (size_t)k + (size_t)(k0 + p)];
                } else {
                    for (int64_t p = 0; p < ki; ++p)
                        for (int64_t i = 0; i < mi; ++i)
                            a_tile[(size_t)p * mi_size + (size_t)i] =
                                A[(size_t)(k0 + p) * (size_t)m + (size_t)(i0 + i)];
                }
                if (!trans_b) {
                    for (int64_t p = 0; p < ki; ++p)
                        for (int64_t j = 0; j < nj; ++j)
                            b_tile[(size_t)p * nj_size + (size_t)j] =
                                B[(size_t)(k0 + p) * (size_t)n + (size_t)(j0 + j)];
                } else {
                    for (int64_t j = 0; j < nj; ++j)
                        for (int64_t p = 0; p < ki; ++p)
                            b_tile[(size_t)j * ki_size + (size_t)p] =
                                B[(size_t)(j0 + j) * (size_t)k + (size_t)(k0 + p)];
                }
                rc = aim_dgemm(trans_a, trans_b, (int32_t)mi, (int32_t)nj, (int32_t)ki,
                               alpha, a_tile, b_tile, (k0 == 0) ? beta : 1.0, c_tile);
                k0 += ki;
            }
            if (rc == AIM_OK) {
                for (int64_t i = 0; i < mi; ++i)
                    for (int64_t j = 0; j < nj; ++j)
                        C[(size_t)(i0 + i) * (size_t)n + (size_t)(j0 + j)] =
                            c_tile[(size_t)i * nj_size + (size_t)j];
            }
            j0 += nj;
        }
        i0 += mi;
    }
    free(a_tile); free(b_tile); free(c_tile);
    return rc;
}
#endif

int32_t aim_dgemm_i64(
    int64_t trans_a, int64_t trans_b,
    int64_t m, int64_t n, int64_t k,
    double alpha, const double *A, const double *B,
    double beta, double *C)
{
    if (m < 0 || n < 0 || k < 0 || (trans_a != 0 && trans_a != 1) || (trans_b != 0 && trans_b != 1) ||
        (m > 0 && n > 0 && !C) || (alpha != 0.0 && m > 0 && k > 0 && !A) ||
        (alpha != 0.0 && k > 0 && n > 0 && !B)) {
        return AIM_ERR_ARG;
    }
    if (m == 0 || n == 0) return AIM_OK;
    if (!aim_matrix_fits(m, n)) return AIM_ERR_RANGE;
    if (alpha != 0.0 && k > 0 && (!aim_matrix_fits(m, k) || !aim_matrix_fits(k, n))) return AIM_ERR_RANGE;
    if (alpha == 0.0 || k == 0) {
        if (beta == 1.0) return AIM_OK;
        size_t count = (size_t)m * (size_t)n;
        if (beta == 0.0) {
            for (size_t i = 0; i < count; ++i) C[i] = 0.0;
        } else {
            for (size_t i = 0; i < count; ++i) C[i] *= beta;
        }
        return AIM_OK;
    }
    if (m <= INT32_MAX && n <= INT32_MAX && k <= INT32_MAX) {
        return aim_dgemm((int32_t)trans_a, (int32_t)trans_b, (int32_t)m, (int32_t)n, (int32_t)k,
                         alpha, A, B, beta, C);
    }
#ifdef AIM_USE_EXTERNAL_LINALG
    if (aim_linalg_int_bits() == 64) {
        int32_t aim_mkl_saved = aim_mkl_serial_guard_enter(0);
        char tb_f = trans_b ? 'T' : 'N';
        char ta_f = trans_a ? 'T' : 'N';
        int64_t ldb_f = trans_b ? k : n;
        int64_t lda_f = trans_a ? m : k;
        int64_t ldc_f = n;
        if (ldb_f < 1) ldb_f = 1;
        if (lda_f < 1) lda_f = 1;
        if (ldc_f < 1) ldc_f = 1;
        aim_ext_dgemm(&tb_f, &ta_f, &n, &m, &k, &alpha, B, &ldb_f, A, &lda_f,
                      &beta, C, &ldc_f, (size_t)1, (size_t)1);
        aim_mkl_serial_guard_leave(aim_mkl_saved);
        return AIM_OK;
    }
    if (aim_linalg_int_bits() == 32)
        return aim_dgemm_i64_lp64_tiles((int32_t)trans_a, (int32_t)trans_b, m, n, k,
                                        alpha, A, B, beta, C);
#endif
    /* The internal C17 kernel is already indexed with int64_t and preserves
     * the full row-major dimensions when no compatible ILP64 provider exists. */
    aim_internal_dgemm((int32_t)trans_a, (int32_t)trans_b, m, n, k, alpha, A, B, beta, C);
    return AIM_OK;
}

int32_t aim_dsyev_i64(int64_t n, const double *A_sym, double *evals_out, double *evecs_out)
{
    if (n <= 0 || !A_sym || !evals_out) return AIM_ERR_ARG;
    if (n > INT32_MAX) return AIM_ERR_RANGE;
    return aim_dsyev((int32_t)n, A_sym, evals_out, evecs_out);
}

int32_t aim_hermitian_eig_i64(
    int64_t n, const double *A_re, const double *A_im,
    double *evals_out, double *U_re_out, double *U_im_out)
{
    if (n <= 0 || !A_re || !A_im || !evals_out) return AIM_ERR_ARG;
    if (n > INT32_MAX / 2) return AIM_ERR_RANGE;
    return aim_hermitian_eig((int32_t)n, A_re, A_im, evals_out, U_re_out, U_im_out);
}

int32_t aim_quat_eig_i64(
    int64_t n, const double *Q_blocks4, double *evals_out, double *Q_vecs_out)
{
    if (n <= 0 || !Q_blocks4 || !evals_out) return AIM_ERR_ARG;
    if (n > INT32_MAX / 4) return AIM_ERR_RANGE;
    return aim_quat_eig((int32_t)n, Q_blocks4, evals_out, Q_vecs_out);
}

int32_t aim_cholesky_solve_i64(
    int64_t n, int64_t nrhs, const double *A_spd, const double *B_rhs, double *X_out)
{
    if (n <= 0 || nrhs <= 0 || !A_spd || !B_rhs || !X_out) return AIM_ERR_ARG;
    if (n > INT32_MAX || nrhs > INT32_MAX) return AIM_ERR_RANGE;
    return aim_cholesky_solve((int32_t)n, (int32_t)nrhs, A_spd, B_rhs, X_out);
}
