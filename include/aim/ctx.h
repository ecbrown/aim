/*
 * aim/ctx.h — Context lifecycle, Three-Tier linear algebra & Boys batch evaluator
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_CTX_H
#define AIM_CTX_H

#include "aim/types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 1. Version, Conventions Metadata, & Reentrant Context Lifecycle
 * ------------------------------------------------------------------------- */
AIM_API int32_t aim_version_major(void);
AIM_API int32_t aim_version_minor(void);
AIM_API int32_t aim_version_patch(void);
AIM_API int32_t aim_version_tweak(void);
/* AIM_VERSION_NUMBER (export.h) of the library that is running: a bridge compares it with the AIM_VERSION_NUMBER of the
 * header it was compiled against. aim_version_string() is its AIM_VERSION_STRING, "0.0.2" or "0.0.2.1", a static string. */
AIM_API int32_t aim_version(void);
AIM_API const char *aim_version_string(void);
AIM_API int32_t aim_has_openmp(void);
AIM_API int32_t aim_has_legacy_literature(void);
AIM_API int32_t aim_available_cpus(void);
AIM_API int32_t aim_linalg_tier(void);
/* Reports the active provider's integer width in bits: 0 = internal pure-C17 mathlib,
 * 32 = LP64, 64 = ILP64, or negative (-32/-64) when a forced generic-provider width
 * disagrees with its runtime probe (falling back safely to internal pure-C17 mathlib).
 * Accelerate reports the width of its selected typed header interface. */
AIM_API int32_t aim_linalg_int_bits(void);
/* Returns host C17 data model string: "ILP32", "LLP64", "LP64", or "ILP64". */
AIM_API const char *aim_data_model_name(void);
/* Returns default AIM build integer width in bits: 64 (ILP64 default) or 32 (LP64 hosted compatibility). */
AIM_API int32_t aim_default_int_bits(void);
AIM_API int32_t aim_shell_ncomp(int32_t l, int32_t is_cartesian);

/* Canonical Keith 1..84 (s..i) <-> (lx, ly, lz) mapping (CONVENTIONS.md Section 4.2) */
AIM_API int32_t aim_keith_type_to_lxyz(int32_t keith_type, int32_t *lxyz_out3);
AIM_API int32_t aim_lxyz_to_keith_type(int32_t lx, int32_t ly, int32_t lz);

/* n_threads <= 0 uses every processor the system reports (4 where it reports none); n_threads == 1 runs serially.
 * AIM_EXEC_GCD uses Grand Central Dispatch on Apple and falls back to OS threads elsewhere. */
AIM_API aim_ctx *aim_ctx_create(int32_t backend, int32_t n_threads);
AIM_API int32_t    aim_ctx_set_custom_executor(aim_ctx *ctx, aim_executor_fn exec_fn, void *user_pool);
AIM_API int32_t    aim_ctx_backend(const aim_ctx *ctx);
AIM_API int32_t    aim_ctx_num_threads(const aim_ctx *ctx);
AIM_API void       aim_ctx_destroy(aim_ctx *ctx);

/* Reentrant progress observation (silent by default when unset; invoked on the coordinating thread only). */
typedef struct aim_progress_event {
    const char *phase;       /* e.g. "topology", "approx", "paths", "graph", "basins", "bie", "integrals" */
    const char *detail;      /* nullable human-readable status note */
    int32_t     phase_index; /* 1-based phase index when inside a multi-phase driver, or 0 */
    int32_t     phase_count; /* total phases in driver, or 0 */
    int32_t     step_done;   /* completed sub-units inside current phase */
    int32_t     step_total;  /* total sub-units inside current phase */
    double      fraction;    /* phase completion fraction in [0.0, 1.0] */
} aim_progress_event;

typedef void (*aim_progress_fn)(const aim_progress_event *ev, void *user_data);

AIM_API int32_t aim_ctx_set_progress(aim_ctx *ctx, aim_progress_fn fn, void *user_data);

/* Three evaluation modes shared across topology, basin/BIE integration, scene & CLI drivers:
 *   AIM_DF_MODE_POLISH (0): opt-in DF-guided mode (--df polish, or implicit when --df-* fit options
 *                           are supplied); seeds CPs and guides IAS/flow/cubature from Gaussian DF
 *                           while polishing every CP (Newton), every IAS/Zero-ODE boundary (exact
 *                           grad rho), and volume integrals to canonical exact tolerance.
 *   AIM_DF_MODE_EXACT  (1): default mode on fresh contexts; canonical exact wavefunction evaluation
 *                           on every path with zero Gaussian DF setup.
 *   AIM_DF_MODE_ONLY   (2): self-consistent C^infinity Gaussian DF ("cartoon world") with zero exact
 *                           fallback, tagged non-research (research_grade=0). */
enum aim_df_mode {
    AIM_DF_MODE_POLISH = 0,
    AIM_DF_MODE_EXACT  = 1,
    AIM_DF_MODE_ONLY   = 2
};

AIM_API int32_t aim_ctx_set_df_mode(
    aim_ctx *ctx,
    int32_t df_mode);

AIM_API int32_t aim_ctx_df_mode(
    const aim_ctx *ctx);

/* -------------------------------------------------------------------------
 * 2. Three-Tier Linear Algebra (System BLAS/LAPACK -> Fetch -> C17 Mathlib)
 * ------------------------------------------------------------------------- */
/* Row-major C[m x n] = alpha * op(A)[m x k] * op(B)[k x n] + beta * C[m x n] */
AIM_API int32_t aim_dgemm(
    int32_t trans_a,
    int32_t trans_b,
    int32_t m,
    int32_t n,
    int32_t k,
    double alpha,
    const double *A,
    const double *B,
    double beta,
    double *C);

/* Grouped row-major GEMM. Each pointer array has batch_count entries and each
 * operation uses the same dimensions, transpose flags, alpha, and beta. Output
 * matrices must be disjoint. A vendor CBLAS batch routine is used when present;
 * otherwise this calls aim_dgemm for each item. */
AIM_API int32_t aim_dgemm_batch(
    int32_t trans_a,
    int32_t trans_b,
    int32_t m,
    int32_t n,
    int32_t k,
    int32_t batch_count,
    double alpha,
    const double *const *A_batch,
    const double *const *B_batch,
    double beta,
    double *const *C_batch);

/* Row-major y = alpha * op(A) * x + beta * y. trans_a is 0 for A*x and 1 for A^T*x. */
AIM_API int32_t aim_dgemv(
    int32_t trans_a,
    int32_t m,
    int32_t n,
    double alpha,
    const double *A,
    const double *x,
    double beta,
    double *y);

/* Split-complex row-major y = alpha * op(A) * x + beta * y. Transpose flags
 * match aim_zgemm: 0 (N), 1 (T), and 2 (conjugate transpose). */
AIM_API int32_t aim_zgemv(
    int32_t trans_a,
    int32_t m,
    int32_t n,
    double alpha,
    const double *A_re,
    const double *A_im,
    const double *x_re,
    const double *x_im,
    double beta,
    double *y_re,
    double *y_im);

/* Contiguous Level-1 vector operations. They dispatch to the selected BLAS
 * provider when its integer ABI is compatible, and use C17 loops otherwise. */
AIM_API int32_t aim_dcopy(int32_t n, const double *x, double *y);
AIM_API int32_t aim_dscal(int32_t n, double alpha, double *x);
AIM_API int32_t aim_daxpy(int32_t n, double alpha, const double *x, double *y);
AIM_API int32_t aim_ddot(int32_t n, const double *x, const double *y, double *dot_out);
AIM_API int32_t aim_dnrm2(int32_t n, const double *x, double *norm_out);

/* Row-major rank-1 update A[m x n] += alpha * x[m] * y[n]; lda >= n. */
AIM_API int32_t aim_dger(int32_t m, int32_t n, double alpha,
                         const double *x, const double *y, double *A, int32_t lda);

/* Split-complex row-major C = alpha * op(A) * op(B) + beta * C. Each real/imaginary
 * array is a dense matrix; transpose flags are 0 (N), 1 (T), and 2 (conjugate transpose). */
AIM_API int32_t aim_zgemm(
    int32_t trans_a,
    int32_t trans_b,
    int32_t m,
    int32_t n,
    int32_t k,
    double alpha,
    const double *A_re,
    const double *A_im,
    const double *B_re,
    const double *B_im,
    double beta,
    double *C_re,
    double *C_im);

/* Real symmetric eigensolver (ascending evals[n], row-major evecs[n*n] with V[:,j] = eigenvector j) */
AIM_API int32_t aim_dsyev(
    int32_t n,
    const double *A_sym,
    double *evals_out,
    double *evecs_out);

/* Zero-_Complex Hermitian eigensolver (H = A_re + i A_im, evals[n] ascending, U_re[n*n], U_im[n*n]),
 * preserving repeated and nearly degenerate eigenvalues. */
AIM_API int32_t aim_hermitian_eig(
    int32_t n,
    const double *A_re,
    const double *A_im,
    double *evals_out,
    double *U_re_out,
    double *U_im_out);

/* Zero-_Complex Quaternion Kramers Hermitian eigensolver (Q = Q0 + i Q1 + j Q2 + k Q3):
 * returns n Kramers-pair eigenvalues evals_out[n] and quaternion eigenvectors Q_vecs_out[4 * n * n]. */
AIM_API int32_t aim_quat_eig(
    int32_t n,
    const double *Q_blocks4, /* [4 * n * n]: Q0 (sym), Q1, Q2, Q3 (skew-sym) */
    double *evals_out,
    double *Q_vecs_out);

/* Cholesky SPD linear solver A * X = B (row-major A[n*n], B[n*nrhs], X_out[n*nrhs]) */
AIM_API int32_t aim_cholesky_solve(
    int32_t n,
    int32_t nrhs,
    const double *A_spd,
    const double *B_rhs,
    double *X_out);

/* Native 64-bit integer (ILP64 / INTEGER*8 / int64_t) Linear Algebra Entry Points.
 * GEMM uses compact row-major matrices and tiles/packs dimensions that exceed an LP64
 * provider's integer range. A and B must not overlap C. Full-matrix LAPACK problems
 * remain limited by the solver's integer width. */
AIM_API int32_t aim_dgemm_i64(
    int64_t trans_a,
    int64_t trans_b,
    int64_t m,
    int64_t n,
    int64_t k,
    double alpha,
    const double *A,
    const double *B,
    double beta,
    double *C);

AIM_API int32_t aim_dsyev_i64(
    int64_t n,
    const double *A_sym,
    double *evals_out,
    double *evecs_out);

AIM_API int32_t aim_hermitian_eig_i64(
    int64_t n,
    const double *A_re,
    const double *A_im,
    double *evals_out,
    double *U_re_out,
    double *U_im_out);

AIM_API int32_t aim_quat_eig_i64(
    int64_t n,
    const double *Q_blocks4,
    double *evals_out,
    double *Q_vecs_out);

AIM_API int32_t aim_cholesky_solve_i64(
    int64_t n,
    int64_t nrhs,
    const double *A_spd,
    const double *B_rhs,
    double *X_out);

/* -------------------------------------------------------------------------
 * 3. Boys Function, Wavefunctions, .wfn / Wide-WFN / AIM-WFX-3.0, & <EDF>
 * ------------------------------------------------------------------------- */
AIM_API int32_t aim_boys_batch(
    int32_t m_max,
    aim_int n_pts,
    const double *T_arr,
    double *F_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_CTX_H */
