/*
 * aim/ctx.h — Context lifecycle, Three-Tier linear algebra & Boys batch evaluator
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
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
AIM_API int32_t aim_has_openmp(void);
AIM_API int32_t aim_linalg_tier(void);
AIM_API int32_t aim_shell_ncomp(int32_t l, int32_t is_cartesian);

/* Canonical Keith 1..84 (s..i) <-> (lx, ly, lz) mapping (CONVENTIONS.md Section 4.2) */
AIM_API int32_t aim_keith_type_to_lxyz(int32_t keith_type, int32_t *lxyz_out3);
AIM_API int32_t aim_lxyz_to_keith_type(int32_t lx, int32_t ly, int32_t lz);

/* n_threads <= 0 uses every processor the system reports (4 where it reports none); n_threads == 1 runs serially. */
AIM_API aim_ctx *aim_ctx_create(int32_t backend, int32_t n_threads);
AIM_API int32_t    aim_ctx_set_custom_executor(aim_ctx *ctx, aim_executor_fn exec_fn, void *user_pool);
AIM_API int32_t    aim_ctx_backend(const aim_ctx *ctx);
AIM_API int32_t    aim_ctx_num_threads(const aim_ctx *ctx);
AIM_API void       aim_ctx_destroy(aim_ctx *ctx);

/* Reentrant progress observation (silent by default when unset; invoked on the coordinating thread only). */
typedef struct aim_progress_event {
    const char *phase;       /* e.g. "topology", "approx", "paths", "graph", "basins", "iqa", "integrals" */
    const char *detail;      /* nullable human-readable status note */
    int32_t     phase_index; /* 1-based phase index when inside a multi-phase driver, or 0 */
    int32_t     phase_count; /* total phases in driver, or 0 */
    int32_t     step_done;   /* completed sub-units inside current phase */
    int32_t     step_total;  /* total sub-units inside current phase */
    double      fraction;    /* phase completion fraction in [0.0, 1.0] */
} aim_progress_event;

typedef void (*aim_progress_fn)(const aim_progress_event *ev, void *user_data);

AIM_API int32_t aim_ctx_set_progress(aim_ctx *ctx, aim_progress_fn fn, void *user_data);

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
