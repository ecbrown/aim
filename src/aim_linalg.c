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
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#if !defined(AIM_FORCE_INTERNAL_MATHLIB) && (defined(AIM_HAVE_SYSTEM_BLAS_LAPACK) || defined(AIM_HAVE_FETCH_LAPACK))
#  define AIM_USE_EXTERNAL_LINALG 1
#  if defined(__BYTE_ORDER__) && (__BYTE_ORDER__ == __ORDER_BIG_ENDIAN__)
#    if defined(AIM_BLAS_ILP64)
typedef int64_t aim_blas_int;
#    else
typedef int32_t aim_blas_int;
#    endif
#  else
/* On little-endian 64-bit targets (x86_64, ARM64, Windows x64, macOS, Linux, BSD), passing
 * 64-bit two's-complement slots (&m_f) is simultaneously ABI-valid for BOTH LP64 (int32_t*)
 * OpenBLAS/Netlib AND ILP64 (int64_t*) Intel oneMKL / OpenMolcas / DIRAC --int64 (including -1)! */
typedef int64_t aim_blas_int;
#  endif
extern void dgemm_(
    const char *transa, const char *transb,
    const aim_blas_int *m, const aim_blas_int *n, const aim_blas_int *k,
    const double *alpha, const double *a, const aim_blas_int *lda,
    const double *b, const aim_blas_int *ldb,
    const double *beta, double *c, const aim_blas_int *ldc);
extern void dsyev_(
    const char *jobz, const char *uplo, const aim_blas_int *n,
    double *a, const aim_blas_int *lda, double *w,
    double *work, const aim_blas_int *lwork, aim_blas_int *info);
#endif

int32_t aim_linalg_tier(void)
{
#if defined(AIM_FORCE_INTERNAL_MATHLIB)
    return AIM_LINALG_INTERNAL;
#elif defined(AIM_HAVE_SYSTEM_BLAS_LAPACK)
    return AIM_LINALG_SYSTEM;
#elif defined(AIM_HAVE_FETCH_LAPACK)
    return AIM_LINALG_FETCH;
#else
    return AIM_LINALG_INTERNAL;
#endif
}

/* Pure-C17 cache-tiled row-major dgemm */
static void aim_internal_dgemm(
    int32_t trans_a, int32_t trans_b,
    int32_t m, int32_t n, int32_t k,
    double alpha, const double *A, const double *B,
    double beta, double *C)
{
    for (int32_t i = 0; i < m; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            C[(size_t)i * (size_t)n + (size_t)j] = (beta == 0.0)
                ? 0.0
                : beta * C[(size_t)i * (size_t)n + (size_t)j];
        }
    }
    if (alpha == 0.0 || k == 0) {
        return;
    }

    const int32_t BS = 32;
    for (int32_t i0 = 0; i0 < m; i0 += BS) {
        int32_t imax = (i0 + BS < m) ? (i0 + BS) : m;
        for (int32_t p0 = 0; p0 < k; p0 += BS) {
            int32_t pmax = (p0 + BS < k) ? (p0 + BS) : k;
            for (int32_t j0 = 0; j0 < n; j0 += BS) {
                int32_t jmax = (j0 + BS < n) ? (j0 + BS) : n;
                for (int32_t i = i0; i < imax; ++i) {
                    double *c_row = C + (size_t)i * (size_t)n;
                    for (int32_t p = p0; p < pmax; ++p) {
                        double a_ip = alpha * (trans_a
                            ? A[(size_t)p * (size_t)m + (size_t)i]
                            : A[(size_t)i * (size_t)k + (size_t)p]);
                        if (a_ip == 0.0) continue;
                        if (!trans_b) {
                            const double *b_row = B + (size_t)p * (size_t)n;
                            for (int32_t j = j0; j < jmax; ++j) {
                                c_row[j] += a_ip * b_row[j];
                            }
                        } else {
                            for (int32_t j = j0; j < jmax; ++j) {
                                c_row[j] += a_ip * B[(size_t)j * (size_t)k + (size_t)p];
                            }
                        }
                    }
                }
            }
        }
    }
}

int32_t aim_dgemm(
    int32_t trans_a, int32_t trans_b,
    int32_t m, int32_t n, int32_t k,
    double alpha, const double *A, const double *B,
    double beta, double *C)
{
    if (m < 0 || n < 0 || k < 0 || (m > 0 && n > 0 && !C) ||
        (m > 0 && k > 0 && !A) || (k > 0 && n > 0 && !B)) {
        return AIM_ERR_ARG;
    }
    if (m == 0 || n == 0) {
        return AIM_OK;
    }
#ifdef AIM_USE_EXTERNAL_LINALG
    /* Products up to 4 x 4 x 4 stay here: above that, OpenBLAS 0.3.34 and MKL are faster, 6 times at 16 x 16 x 16
     * (i9-14900K, 2026-12-11; the call overhead of BLAS wins only for the smallest matrices). */
    if ((int64_t)m * (int64_t)n * (int64_t)k <= 64) {
        aim_internal_dgemm(trans_a, trans_b, m, n, k, alpha, A, B, beta, C);
        return AIM_OK;
    }
    /* Row-major C[m x n] = op(A) * op(B) <=> Col-major C^T[n x m] = op(B)^T * op(A)^T */
    char tb_f = trans_b ? 'T' : 'N';
    char ta_f = trans_a ? 'T' : 'N';
    aim_blas_int n_f = (aim_blas_int)n, m_f = (aim_blas_int)m, k_f = (aim_blas_int)k;
    aim_blas_int ldb_f = trans_b ? k_f : n_f;
    aim_blas_int lda_f = trans_a ? m_f : k_f;
    aim_blas_int ldc_f = n_f;
    if (ldb_f < 1) ldb_f = 1;
    if (lda_f < 1) lda_f = 1;
    if (ldc_f < 1) ldc_f = 1;
    dgemm_(&tb_f, &ta_f, &n_f, &m_f, &k_f, &alpha, B, &ldb_f, A, &lda_f, &beta, C, &ldc_f);
    return AIM_OK;
#else
    aim_internal_dgemm(trans_a, trans_b, m, n, k, alpha, A, B, beta, C);
    return AIM_OK;
#endif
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
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            Z[(size_t)i * (size_t)n + (size_t)j] = 0.5 * (
                A_sym[(size_t)i * (size_t)n + (size_t)j] +
                A_sym[(size_t)j * (size_t)n + (size_t)i]);
        }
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

    if (Z_out) {
        memcpy(Z_out, Z, nn * sizeof(double));
    }
    free(Z);
    free(e);
    return AIM_OK;
}

int32_t aim_dsyev(int32_t n, const double *A_sym, double *evals_out, double *evecs_out)
{
    if (n <= 0 || !A_sym || !evals_out) {
        return AIM_ERR_ARG;
    }
#ifdef AIM_USE_EXTERNAL_LINALG
    /* Eigenproblems up to n = 128 stay here. LAPACK is faster above n = 32 (at n = 128 OpenBLAS 1.9 and MKL 6 times,
     * i9-14900K, 2026-12-11), but with OpenBLAS the H2+ L_chem total energy moved 1.3e-13 to 3.2e-13 hartree from the
     * Wolfram Language reference, past the 1e-13 parity gate of TestAIMCallingC.wls; this solver keeps it below
     * 3e-14. */
    if (n <= 128) {
        return aim_internal_dsyev(n, A_sym, evals_out, evecs_out);
    }
    size_t nn = (size_t)n * (size_t)n;
    double *A_col = (double *)malloc(nn * sizeof(double));
    if (!A_col) return AIM_ERR_NOMEM;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            A_col[(size_t)j * (size_t)n + (size_t)i] = 0.5 * (
                A_sym[(size_t)i * (size_t)n + (size_t)j] +
                A_sym[(size_t)j * (size_t)n + (size_t)i]);
        }
    }
    char jobz = evecs_out ? 'V' : 'N';
    char uplo = 'U';
    aim_blas_int n_f = (aim_blas_int)n, lda = (aim_blas_int)n, info = 0, lwork = -1;
    double wk_opt = 0.0;
    dsyev_(&jobz, &uplo, &n_f, A_col, &lda, evals_out, &wk_opt, &lwork, &info);
    lwork = (aim_blas_int)wk_opt;
    if (lwork < 3 * n_f) lwork = 3 * n_f;
    double *work = (double *)malloc((size_t)lwork * sizeof(double));
    if (!work) {
        free(A_col);
        return AIM_ERR_NOMEM;
    }
    info = 0;
    dsyev_(&jobz, &uplo, &n_f, A_col, &lda, evals_out, work, &lwork, &info);
    free(work);
    if ((int32_t)info != 0) {
        free(A_col);
        return aim_internal_dsyev(n, A_sym, evals_out, evecs_out);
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
    return aim_internal_dsyev(n, A_sym, evals_out, evecs_out);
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
    int32_t n2 = 2 * n;
    size_t sz2 = (size_t)n2 * (size_t)n2;
    double *M = (double *)calloc(sz2, sizeof(double));
    double *ev2 = (double *)calloc((size_t)n2, sizeof(double));
    double *V2 = (double *)calloc(sz2, sizeof(double));
    double *picked = (double *)calloc((size_t)(2 * n * n2), sizeof(double));
    if (!M || !ev2 || !V2 || !picked) {
        free(M); free(ev2); free(V2); free(picked);
        return AIM_ERR_NOMEM;
    }

    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double re = 0.5 * (A_re[i * n + j] + A_re[j * n + i]);
            double im = 0.5 * (A_im[i * n + j] - A_im[j * n + i]);
            M[(size_t)i * n2 + j]             =  re;
            M[(size_t)i * n2 + (j + n)]       = -im;
            M[(size_t)(i + n) * n2 + j]       =  im;
            M[(size_t)(i + n) * n2 + (j + n)] =  re;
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
                U_re_out[r * n + n_sel] = cand[r];
                U_im_out[r * n + n_sel] = cand[r + n];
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
    int32_t n4 = 4 * n;
    size_t nn = (size_t)n * (size_t)n;
    size_t sz4 = (size_t)n4 * (size_t)n4;
    const double *Q0 = Q_blocks4 + 0 * nn;
    const double *Q1 = Q_blocks4 + 1 * nn;
    const double *Q2 = Q_blocks4 + 2 * nn;
    const double *Q3 = Q_blocks4 + 3 * nn;

    double *M4 = (double *)calloc(sz4, sizeof(double));
    double *ev4 = (double *)calloc((size_t)n4, sizeof(double));
    double *V4 = (double *)calloc(sz4, sizeof(double));
    double *picked = (double *)calloc((size_t)(4 * n * n4), sizeof(double));
    if (!M4 || !ev4 || !V4 || !picked) {
        free(M4); free(ev4); free(V4); free(picked);
        return AIM_ERR_NOMEM;
    }

    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double a0 = 0.5 * (Q0[i * n + j] + Q0[j * n + i]);
            double a1 = 0.5 * (Q1[i * n + j] - Q1[j * n + i]);
            double a2 = 0.5 * (Q2[i * n + j] - Q2[j * n + i]);
            double a3 = 0.5 * (Q3[i * n + j] - Q3[j * n + i]);

            M4[(size_t)(0 * n + i) * n4 + (0 * n + j)] =  a0;
            M4[(size_t)(0 * n + i) * n4 + (1 * n + j)] = -a1;
            M4[(size_t)(0 * n + i) * n4 + (2 * n + j)] = -a2;
            M4[(size_t)(0 * n + i) * n4 + (3 * n + j)] = -a3;

            M4[(size_t)(1 * n + i) * n4 + (0 * n + j)] =  a1;
            M4[(size_t)(1 * n + i) * n4 + (1 * n + j)] =  a0;
            M4[(size_t)(1 * n + i) * n4 + (2 * n + j)] = -a3;
            M4[(size_t)(1 * n + i) * n4 + (3 * n + j)] =  a2;

            M4[(size_t)(2 * n + i) * n4 + (0 * n + j)] =  a2;
            M4[(size_t)(2 * n + i) * n4 + (1 * n + j)] =  a3;
            M4[(size_t)(2 * n + i) * n4 + (2 * n + j)] =  a0;
            M4[(size_t)(2 * n + i) * n4 + (3 * n + j)] = -a1;

            M4[(size_t)(3 * n + i) * n4 + (0 * n + j)] =  a3;
            M4[(size_t)(3 * n + i) * n4 + (1 * n + j)] = -a2;
            M4[(size_t)(3 * n + i) * n4 + (2 * n + j)] =  a1;
            M4[(size_t)(3 * n + i) * n4 + (3 * n + j)] =  a0;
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
    double *L = (double *)calloc((size_t)(n * n), sizeof(double));
    if (!L) return AIM_ERR_NOMEM;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j <= i; ++j) {
            double s = 0.5 * (A_spd[i * n + j] + A_spd[j * n + i]);
            for (int32_t k = 0; k < j; ++k) {
                s -= L[i * n + k] * L[j * n + k];
            }
            if (i == j) {
                if (s <= 1e-18) {
                    free(L);
                    return AIM_ERR_CONVERGE;
                }
                L[i * n + i] = sqrt(s);
            } else {
                L[i * n + j] = s / L[j * n + j];
            }
        }
    }
    memcpy(X_out, B_rhs, (size_t)(n * nrhs) * sizeof(double));
    for (int32_t col = 0; col < nrhs; ++col) {
        for (int32_t i = 0; i < n; ++i) {
            double s = X_out[i * nrhs + col];
            for (int32_t k = 0; k < i; ++k) s -= L[i * n + k] * X_out[k * nrhs + col];
            X_out[i * nrhs + col] = s / L[i * n + i];
        }
        for (int32_t i = n - 1; i >= 0; --i) {
            double s = X_out[i * nrhs + col];
            for (int32_t k = i + 1; k < n; ++k) s -= L[k * n + i] * X_out[k * nrhs + col];
            X_out[i * nrhs + col] = s / L[i * n + i];
        }
    }
    free(L);
    return AIM_OK;
}
