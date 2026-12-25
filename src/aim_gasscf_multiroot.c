/*
 * aim_gasscf_multiroot.c — Exact-sector block multi-root CI eigensolver
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_multiroot.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int aim_gas_mr_count(size_t a, size_t b, size_t *out)
{
    if (a != 0u && b > SIZE_MAX / a) return 0;
    *out = a * b;
    return *out <= SIZE_MAX / sizeof(double);
}

typedef struct aim_gas_mr_operator_context {
    aim_gas_ci_batch_op_fn h_apply;
    aim_gas_ci_batch_op_fn spin_project;
    aim_gas_ci_batch_op_fn sector_project;
    void *user_context;
} aim_gas_mr_operator_context;

static int32_t aim_gas_mr_h_adapter(void *context, int32_t n_det, int32_t n_vec, const double *in, double *out)
{
    aim_gas_mr_operator_context *op = (aim_gas_mr_operator_context *)context;
    return op->h_apply(op->user_context, n_det, n_vec, in, out);
}

static int32_t aim_gas_mr_project_adapter(void *context, int32_t n_det, int32_t n_vec, const double *in, double *out)
{
    aim_gas_mr_operator_context *op = (aim_gas_mr_operator_context *)context;
    if (!op->spin_project) return op->sector_project(op->user_context, n_det, n_vec, in, out);
    size_t count = 0u;
    if (!aim_gas_mr_count((size_t)n_vec, (size_t)n_det, &count)) return AIM_ERR_RANGE;
    double *spin_projected = (double *)malloc(count * sizeof(double));
    if (!spin_projected) return AIM_ERR_NOMEM;
    int32_t rc = op->spin_project(op->user_context, n_det, n_vec, in, spin_projected);
    if (rc == AIM_OK) rc = op->sector_project(op->user_context, n_det, n_vec, spin_projected, out);
    free(spin_projected);
    return rc;
}

static double aim_gas_mr_dot(int32_t n, const double *a, const double *b)
{
    double s = 0.0;
    for (int32_t i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
}

static double aim_gas_mr_norm(int32_t n, const double *a)
{
    double scale = 0.0, sumsq = 1.0;
    for (int32_t i = 0; i < n; ++i) {
        double x = fabs(a[i]);
        if (x == 0.0) continue;
        if (!isfinite(x)) return 0.0;
        if (scale < x) {
            double r = scale / x;
            sumsq = 1.0 + sumsq * r * r;
            scale = x;
        } else {
            double r = x / scale;
            sumsq += r * r;
        }
    }
    return scale > 0.0 ? scale * sqrt(sumsq) : 0.0;
}

static int aim_gas_mr_finite(int32_t n, const double *a)
{
    for (int32_t i = 0; i < n; ++i) if (!isfinite(a[i])) return 0;
    return 1;
}

static int aim_gas_mr_finite_count(size_t n, const double *a)
{
    for (size_t i = 0u; i < n; ++i) if (!isfinite(a[i])) return 0;
    return 1;
}

static double aim_gas_mr_max_abs(int32_t n, const double *a)
{
    double m = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        double x = fabs(a[i]);
        if (x > m) m = x;
    }
    return m;
}

/* Check idempotence and contraction as every candidate enters the subspace.
 * The exact projector contract also requires self-adjointness; dense mode checks
 * that property for its complete matrix, and matrix-free callers supply it. */
static int32_t aim_gas_mr_project_checked(
    int32_t n_det,
    aim_gas_ci_batch_op_fn project,
    void *context,
    const double *in,
    double *out,
    double *check,
    double tolerance)
{
    if (!aim_gas_mr_finite(n_det, in)) return AIM_ERR_RANGE;
    int32_t rc = project(context, n_det, 1, in, out);
    if (rc != AIM_OK) return rc;
    if (!aim_gas_mr_finite(n_det, out)) return AIM_ERR_RANGE;
    double input_norm = aim_gas_mr_norm(n_det, in);
    double output_norm = aim_gas_mr_norm(n_det, out);
    if (!isfinite(input_norm) || !isfinite(output_norm)) return AIM_ERR_RANGE;
    if (output_norm > input_norm * (1.0 + tolerance) + tolerance) return AIM_ERR_PRECISION;
    rc = project(context, n_det, 1, out, check);
    if (rc != AIM_OK) return rc;
    if (!aim_gas_mr_finite(n_det, check)) return AIM_ERR_RANGE;
    double defect = 0.0;
    for (int32_t i = 0; i < n_det; ++i) {
        double d = fabs(check[i] - out[i]);
        if (d > defect) defect = d;
    }
    if (defect > tolerance * fmax(1.0, aim_gas_mr_max_abs(n_det, out))) return AIM_ERR_PRECISION;
    double self_adjoint_defect = fabs(aim_gas_mr_dot(n_det, in, out) - aim_gas_mr_dot(n_det, out, out));
    if (self_adjoint_defect > tolerance * fmax(1.0, input_norm * output_norm)) return AIM_ERR_PRECISION;
    return AIM_OK;
}

/* Twice-reorthogonalized modified Gram-Schmidt. Returns zero for a dependent
 * vector and one for an accepted vector. */
static int aim_gas_mr_orthogonalize(int32_t n, double *v, const double *basis, int32_t n_basis, size_t ld)
{
    for (int pass = 0; pass < 2; ++pass) {
        for (int32_t k = 0; k < n_basis; ++k) {
            const double *q = basis + (size_t)k * ld;
            double d = aim_gas_mr_dot(n, q, v);
            for (int32_t i = 0; i < n; ++i) v[i] -= d * q[i];
        }
    }
    double norm = aim_gas_mr_norm(n, v);
    if (!(norm > 1e-12) || !isfinite(norm)) return 0;
    double inv = 1.0 / norm;
    for (int32_t i = 0; i < n; ++i) v[i] *= inv;
    return 1;
}

static int32_t aim_gas_mr_prepare_references(
    int32_t n_det,
    int32_t n_initial,
    const double *initial,
    aim_gas_ci_batch_op_fn project,
    void *context,
    double projector_tolerance,
    double *refs,
    int32_t *ref_source,
    int32_t *n_refs_out)
{
    int32_t n_refs = 0;
    double *projected = (double *)malloc((size_t)n_det * sizeof(double));
    double *check = (double *)malloc((size_t)n_det * sizeof(double));
    if (!projected || !check) { free(projected); free(check); return AIM_ERR_NOMEM; }
    for (int32_t k = 0; k < n_initial; ++k) {
        double *ref = refs + (size_t)n_refs * (size_t)n_det;
        int32_t rc = aim_gas_mr_project_checked(n_det, project, context,
            initial + (size_t)k * (size_t)n_det, projected, check, projector_tolerance);
        if (rc != AIM_OK) { free(projected); free(check); return rc; }
        double norm = aim_gas_mr_norm(n_det, projected);
        if (!(norm > 1e-12)) continue;
        double inv = 1.0 / norm;
        for (int32_t i = 0; i < n_det; ++i) ref[i] = projected[i] * inv;
        ref_source[n_refs] = k;
        ++n_refs;
    }
    free(projected);
    free(check);
    *n_refs_out = n_refs;
    return AIM_OK;
}

static int32_t aim_gas_mr_dense(
    int32_t n_det,
    int32_t n_roots,
    aim_gas_ci_batch_op_fn h_apply,
    aim_gas_ci_batch_op_fn project,
    void *context,
    double projector_tolerance,
    double *energies,
    double *vectors,
    int32_t *sector_dimension_out)
{
    size_t nn = 0u;
    if (!aim_gas_mr_count((size_t)n_det, (size_t)n_det, &nn)) return AIM_ERR_RANGE;
    double *pmat = (double *)calloc(nn, sizeof(double));
    double *q = (double *)calloc(nn, sizeof(double));
    double *hq = (double *)malloc(nn * sizeof(double));
    double *a = (double *)malloc(nn * sizeof(double));
    double *eval = (double *)malloc((size_t)n_det * sizeof(double));
    double *u = (double *)malloc(nn * sizeof(double));
    double *unit = (double *)calloc((size_t)n_det, sizeof(double));
    double *pcol = (double *)malloc((size_t)n_det * sizeof(double));
    double *pcheck = (double *)malloc((size_t)n_det * sizeof(double));
    if (!pmat || !q || !hq || !a || !eval || !u || !unit || !pcol || !pcheck) {
        free(pmat); free(q); free(hq); free(a); free(eval); free(u); free(unit); free(pcol); free(pcheck);
        return AIM_ERR_NOMEM;
    }

    int32_t rank = 0;
    int32_t rc = AIM_OK;
    for (int32_t col = 0; col < n_det && rc == AIM_OK; ++col) {
        memset(unit, 0, (size_t)n_det * sizeof(double));
        unit[col] = 1.0;
        rc = aim_gas_mr_project_checked(n_det, project, context, unit, pcol, pcheck, projector_tolerance);
        if (rc != AIM_OK) break;
        for (int32_t row = 0; row < n_det; ++row) pmat[(size_t)row * (size_t)n_det + (size_t)col] = pcol[row];
        double *qnext = q + (size_t)rank * (size_t)n_det;
        memcpy(qnext, pcol, (size_t)n_det * sizeof(double));
        if (aim_gas_mr_orthogonalize(n_det, qnext, q, rank, (size_t)n_det)) ++rank;
    }
    if (rc == AIM_OK) {
        double defect = 0.0, scale = 1.0;
        for (int32_t i = 0; i < n_det; ++i) for (int32_t j = i + 1; j < n_det; ++j) {
            double x = pmat[(size_t)i * (size_t)n_det + (size_t)j];
            double y = pmat[(size_t)j * (size_t)n_det + (size_t)i];
            double d = fabs(x - y);
            if (d > defect) defect = d;
            if (fabs(x) > scale) scale = fabs(x);
            if (fabs(y) > scale) scale = fabs(y);
        }
        if (defect > projector_tolerance * scale) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK && rank < n_roots) rc = AIM_ERR_RANGE;
    if (rc == AIM_OK) rc = h_apply(context, n_det, rank, q, hq);
    if (rc == AIM_OK && !aim_gas_mr_finite_count((size_t)rank * (size_t)n_det, hq)) rc = AIM_ERR_RANGE;
    if (rc == AIM_OK) {
        double scale = 1.0, defect = 0.0;
        for (int32_t i = 0; i < rank; ++i) for (int32_t j = 0; j < rank; ++j) {
            double x = aim_gas_mr_dot(n_det, q + (size_t)i * (size_t)n_det, hq + (size_t)j * (size_t)n_det);
            a[(size_t)i * (size_t)rank + (size_t)j] = x;
            if (fabs(x) > scale) scale = fabs(x);
        }
        for (int32_t i = 0; i < rank; ++i) for (int32_t j = i + 1; j < rank; ++j) {
            double x = a[(size_t)i * (size_t)rank + (size_t)j];
            double y = a[(size_t)j * (size_t)rank + (size_t)i];
            double d = fabs(x - y);
            if (d > defect) defect = d;
            double midpoint = 0.5 * x + 0.5 * y;
            a[(size_t)i * (size_t)rank + (size_t)j] = midpoint;
            a[(size_t)j * (size_t)rank + (size_t)i] = midpoint;
        }
        if (defect > 1e-8 * scale) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) rc = aim_dsyev(rank, a, eval, u);
    if (rc == AIM_OK) {
        for (int32_t r = 0; r < n_roots; ++r) {
            energies[r] = eval[r];
            double *v = vectors + (size_t)r * (size_t)n_det;
            memset(v, 0, (size_t)n_det * sizeof(double));
            for (int32_t k = 0; k < rank; ++k) {
                double c = u[(size_t)k * (size_t)rank + (size_t)r];
                const double *qk = q + (size_t)k * (size_t)n_det;
                for (int32_t i = 0; i < n_det; ++i) v[i] += c * qk[i];
            }
        }
        *sector_dimension_out = rank;
    }
    free(pmat); free(q); free(hq); free(a); free(eval); free(u); free(unit); free(pcol); free(pcheck);
    return rc;
}

static uint64_t aim_gas_mr_next_u64(uint64_t *state)
{
    uint64_t x = *state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *state = x;
    return x * UINT64_C(2685821657736338717);
}

static int32_t aim_gas_mr_add_candidate(
    int32_t n_det,
    double *basis,
    double *h_basis,
    int32_t *n_basis,
    int32_t max_subspace,
    const double *input,
    double *candidate,
    double *check,
    aim_gas_ci_batch_op_fn project,
    aim_gas_ci_batch_op_fn h_apply,
    void *context,
    double projector_tolerance)
{
    if (*n_basis >= max_subspace) return AIM_ERR_RANGE;
    int32_t rc = aim_gas_mr_project_checked(n_det, project, context, input, candidate, check, projector_tolerance);
    if (rc != AIM_OK) return rc;
    if (!aim_gas_mr_orthogonalize(n_det, candidate, basis, *n_basis, (size_t)n_det)) return AIM_OK;
    rc = h_apply(context, n_det, 1, candidate, h_basis + (size_t)(*n_basis) * (size_t)n_det);
    if (rc != AIM_OK) return rc;
    if (!aim_gas_mr_finite(n_det, h_basis + (size_t)(*n_basis) * (size_t)n_det)) return AIM_ERR_RANGE;
    memcpy(basis + (size_t)(*n_basis) * (size_t)n_det, candidate, (size_t)n_det * sizeof(double));
    ++*n_basis;
    return AIM_OK;
}

static int32_t aim_gas_mr_davidson(
    int32_t n_det,
    int32_t n_roots,
    int32_t max_iterations,
    int32_t max_subspace,
    double residual_tolerance,
    double projector_tolerance,
    const double *diag,
    aim_gas_ci_batch_op_fn h_apply,
    aim_gas_ci_batch_op_fn project,
    void *context,
    int32_t n_refs,
    const double *refs,
    double *energies,
    double *vectors,
    double *residuals,
    aim_gas_ci_multiroot_report *report)
{
    size_t basis_count = 0u, matrix_count = 0u;
    if (!aim_gas_mr_count((size_t)max_subspace, (size_t)n_det, &basis_count) ||
        !aim_gas_mr_count((size_t)max_subspace, (size_t)max_subspace, &matrix_count)) return AIM_ERR_RANGE;
    double *basis = (double *)calloc(basis_count, sizeof(double));
    double *h_basis = (double *)calloc(basis_count, sizeof(double));
    double *sub = (double *)malloc(matrix_count * sizeof(double));
    double *u = (double *)malloc(matrix_count * sizeof(double));
    double *eval = (double *)malloc((size_t)max_subspace * sizeof(double));
    double *candidate = (double *)malloc((size_t)n_det * sizeof(double));
    double *check = (double *)malloc((size_t)n_det * sizeof(double));
    double *random_input = (double *)malloc((size_t)n_det * sizeof(double));
    size_t root_count = 0u;
    if (!aim_gas_mr_count((size_t)n_roots, (size_t)n_det, &root_count)) {
        free(basis); free(h_basis); free(sub); free(u); free(eval); free(candidate); free(check); free(random_input);
        return AIM_ERR_RANGE;
    }
    double *ritz = (double *)malloc(root_count * sizeof(double));
    double *h_ritz = (double *)malloc(root_count * sizeof(double));
    double *resvec = (double *)malloc((size_t)n_det * sizeof(double));
    if (!basis || !h_basis || !sub || !u || !eval || !candidate || !check || !random_input || !ritz || !h_ritz || !resvec) {
        free(basis); free(h_basis); free(sub); free(u); free(eval); free(candidate); free(check); free(random_input); free(ritz); free(h_ritz); free(resvec);
        return AIM_ERR_NOMEM;
    }

    int32_t n_basis = 0, rc = AIM_OK;
    for (int32_t k = 0; k < n_refs && n_basis < max_subspace; ++k) {
        rc = aim_gas_mr_add_candidate(n_det, basis, h_basis, &n_basis, max_subspace,
            refs + (size_t)k * (size_t)n_det, candidate, check, project, h_apply, context, projector_tolerance);
        if (rc != AIM_OK) break;
    }
    if (diag && rc == AIM_OK && n_basis < max_subspace) {
        int32_t n_diag_seeds = n_roots * 4 < 16 ? 16 : n_roots * 4;
        if (n_diag_seeds > max_subspace - n_basis) n_diag_seeds = max_subspace - n_basis;
        if (n_diag_seeds > n_det) n_diag_seeds = n_det;
        uint8_t *picked = (uint8_t *)calloc((size_t)n_det, sizeof(uint8_t));
        if (!picked) {
            rc = AIM_ERR_NOMEM;
        } else {
            for (int32_t s = 0; s < n_diag_seeds && rc == AIM_OK && n_basis < max_subspace; ++s) {
                int32_t best = -1;
                double best_val = INFINITY;
                for (int32_t i = 0; i < n_det; ++i) {
                    if (!picked[i] && diag[i] < best_val) {
                        best_val = diag[i];
                        best = i;
                    }
                }
                if (best < 0) break;
                picked[best] = 1u;
                memset(random_input, 0, (size_t)n_det * sizeof(double));
                random_input[best] = 1.0;
                rc = aim_gas_mr_add_candidate(n_det, basis, h_basis, &n_basis, max_subspace,
                    random_input, candidate, check, project, h_apply, context, projector_tolerance);
            }
            free(picked);
        }
    }
    uint64_t seed = UINT64_C(0x9e3779b97f4a7c15);
    int32_t attempts = 0;
    int64_t attempts64 = (int64_t)n_roots * 8 + 32;
    if (attempts64 < 32) attempts64 = 32;
    if (attempts64 > 2048) attempts64 = 2048;
    int32_t max_attempts = (int32_t)attempts64;
    while (rc == AIM_OK && n_basis < n_roots && attempts < max_attempts) {
        seed ^= UINT64_C(0xd1b54a32d192ed03) + (uint64_t)(uint32_t)attempts;
        for (int32_t i = 0; i < n_det; ++i)
            random_input[i] = (aim_gas_mr_next_u64(&seed) & UINT64_C(1)) ? 1.0 : -1.0;
        rc = aim_gas_mr_add_candidate(n_det, basis, h_basis, &n_basis, max_subspace,
            random_input, candidate, check, project, h_apply, context, projector_tolerance);
        ++attempts;
    }
    if (rc == AIM_OK && n_basis < n_roots) rc = AIM_ERR_RANGE;

    for (int32_t iter = 0; rc == AIM_OK && iter < max_iterations; ++iter) {
        memset(sub, 0, (size_t)n_basis * (size_t)n_basis * sizeof(double));
        double hscale = 1.0, hdefect = 0.0;
        for (int32_t i = 0; i < n_basis; ++i) for (int32_t j = i; j < n_basis; ++j) {
            double x = aim_gas_mr_dot(n_det, basis + (size_t)i * (size_t)n_det,
                h_basis + (size_t)j * (size_t)n_det);
            double y = aim_gas_mr_dot(n_det, basis + (size_t)j * (size_t)n_det,
                h_basis + (size_t)i * (size_t)n_det);
            double d = fabs(x - y);
            if (d > hdefect) hdefect = d;
            if (fabs(x) > hscale) hscale = fabs(x);
            if (fabs(y) > hscale) hscale = fabs(y);
            double m = 0.5 * x + 0.5 * y;
            sub[(size_t)i * (size_t)n_basis + (size_t)j] = m;
            sub[(size_t)j * (size_t)n_basis + (size_t)i] = m;
        }
        if (hdefect > 1e-8 * hscale) { rc = AIM_ERR_PRECISION; break; }
        rc = aim_dsyev(n_basis, sub, eval, u);
        if (rc != AIM_OK) break;
        for (int32_t r = 0; r < n_roots; ++r) {
            double *x = ritz + (size_t)r * (size_t)n_det;
            double *hx = h_ritz + (size_t)r * (size_t)n_det;
            memset(x, 0, (size_t)n_det * sizeof(double));
            memset(hx, 0, (size_t)n_det * sizeof(double));
            for (int32_t k = 0; k < n_basis; ++k) {
                double c = u[(size_t)k * (size_t)n_basis + (size_t)r];
                const double *bk = basis + (size_t)k * (size_t)n_det;
                const double *hbk = h_basis + (size_t)k * (size_t)n_det;
                for (int32_t i = 0; i < n_det; ++i) {
                    x[i] += c * bk[i];
                    hx[i] += c * hbk[i];
                }
            }
            double *out = vectors + (size_t)r * (size_t)n_det;
            double r2 = 0.0;
            for (int32_t i = 0; i < n_det; ++i) {
                double rv = hx[i] - eval[r] * x[i];
                out[i] = x[i];
                r2 += rv * rv;
            }
            energies[r] = eval[r];
            residuals[r] = sqrt(r2);
        }
        report->iterations = iter + 1;
        report->converged_roots = 0;
        report->max_residual = 0.0;
        for (int32_t r = 0; r < n_roots; ++r) {
            if (residuals[r] <= residual_tolerance) ++report->converged_roots;
            if (residuals[r] > report->max_residual) report->max_residual = residuals[r];
        }
        if (report->converged_roots == n_roots) { rc = AIM_OK; break; }
        if (iter + 1 >= max_iterations) { rc = AIM_ERR_CONVERGE; break; }

        if (n_basis >= max_subspace) {
            for (int32_t r = 0; r < n_roots; ++r) {
                memcpy(basis + (size_t)r * (size_t)n_det, ritz + (size_t)r * (size_t)n_det,
                    (size_t)n_det * sizeof(double));
                memcpy(h_basis + (size_t)r * (size_t)n_det, h_ritz + (size_t)r * (size_t)n_det,
                    (size_t)n_det * sizeof(double));
            }
            n_basis = n_roots;
        }

        int32_t n_added = 0;
        for (int32_t r = 0; r < n_roots && n_basis < max_subspace; ++r) {
            if (residuals[r] <= residual_tolerance) continue;
            const double *x = ritz + (size_t)r * (size_t)n_det;
            const double *hx = h_ritz + (size_t)r * (size_t)n_det;
            double denom_floor = 1e-3 * fmax(1.0, fabs(energies[r]));
            for (int32_t i = 0; i < n_det; ++i) {
                double rv = hx[i] - energies[r] * x[i];
                if (diag) {
                    double den = energies[r] - diag[i];
                    if (fabs(den) < denom_floor) den = den < 0.0 ? -denom_floor : denom_floor;
                    resvec[i] = rv / den;
                } else {
                    resvec[i] = rv;
                }
            }
            int32_t before = n_basis;
            rc = aim_gas_mr_add_candidate(n_det, basis, h_basis, &n_basis, max_subspace,
                resvec, candidate, check, project, h_apply, context, projector_tolerance);
            if (rc != AIM_OK) break;
            if (n_basis > before) ++n_added;
        }
        if (rc == AIM_OK && n_added == 0) {
            report->stagnated = 1;
            rc = AIM_ERR_CONVERGE;
        }
    }
    if (rc == AIM_OK && report->converged_roots != n_roots) rc = AIM_ERR_CONVERGE;
    free(basis); free(h_basis); free(sub); free(u); free(eval); free(candidate); free(check); free(random_input); free(ritz); free(h_ritz); free(resvec);
    return rc;
}

/* Rectangular Hungarian assignment: every valid previous root gets a distinct
 * current root, maximizing total absolute overlap. */
static int32_t aim_gas_mr_assign(
    int32_t n_refs,
    int32_t n_roots,
    const double *overlap,
    int32_t *ref_for_root)
{
    for (int32_t r = 0; r < n_roots; ++r) ref_for_root[r] = -1;
    if (n_refs == 0) return AIM_OK;
    if (n_refs > n_roots) return AIM_ERR_RANGE;
    double *u = (double *)calloc((size_t)n_refs + 1u, sizeof(double));
    double *v = (double *)calloc((size_t)n_roots + 1u, sizeof(double));
    double *minv = (double *)malloc(((size_t)n_roots + 1u) * sizeof(double));
    int32_t *p = (int32_t *)calloc((size_t)n_roots + 1u, sizeof(int32_t));
    int32_t *way = (int32_t *)calloc((size_t)n_roots + 1u, sizeof(int32_t));
    uint8_t *used = (uint8_t *)malloc((size_t)n_roots + 1u);
    if (!u || !v || !minv || !p || !way || !used) {
        free(u); free(v); free(minv); free(p); free(way); free(used);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 1; i <= n_refs; ++i) {
        p[0] = i;
        int32_t j0 = 0;
        for (int32_t j = 0; j <= n_roots; ++j) { minv[j] = DBL_MAX; used[j] = 0u; }
        do {
            used[j0] = 1u;
            int32_t i0 = p[j0], j1 = 0;
            double delta = DBL_MAX;
            for (int32_t j = 1; j <= n_roots; ++j) if (!used[j]) {
                double w = overlap[(size_t)(i0 - 1) * (size_t)n_roots + (size_t)(j - 1)];
                double cur = 1.0 - w - u[i0] - v[j];
                if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                if (minv[j] < delta) { delta = minv[j]; j1 = j; }
            }
            for (int32_t j = 0; j <= n_roots; ++j) {
                if (used[j]) { u[p[j]] += delta; v[j] -= delta; }
                else minv[j] -= delta;
            }
            j0 = j1;
        } while (p[j0] != 0);
        do {
            int32_t j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
        } while (j0 != 0);
    }
    for (int32_t j = 1; j <= n_roots; ++j) if (p[j] > 0) {
        int32_t ri = p[j] - 1, root = j - 1;
        double ov = overlap[(size_t)ri * (size_t)n_roots + (size_t)root];
        if (ov >= 1e-8) ref_for_root[root] = ri;
    }
    free(u); free(v); free(minv); free(p); free(way); free(used);
    return AIM_OK;
}

static int32_t aim_gas_mr_finalize(
    int32_t n_det,
    int32_t n_roots,
    int32_t n_refs,
    const double *refs,
    const int32_t *ref_source,
    const int32_t *initial_labels,
    aim_gas_ci_batch_op_fn h_apply,
    aim_gas_ci_batch_op_fn project,
    void *context,
    double residual_tolerance,
    double degeneracy_tolerance,
    double projector_tolerance,
    double *energies,
    double *vectors,
    double *residuals,
    int32_t *ordinals,
    int32_t *labels,
    double *overlaps,
    aim_gas_ci_multiroot_report *report)
{
    size_t overlap_count = 0u, root_count = 0u;
    if (!aim_gas_mr_count((size_t)n_refs, (size_t)n_roots, &overlap_count) ||
        !aim_gas_mr_count((size_t)n_roots, (size_t)n_det, &root_count)) return AIM_ERR_RANGE;
    double *ovmat = overlap_count ? (double *)malloc(overlap_count * sizeof(double)) : NULL;
    int32_t *match = (int32_t *)malloc((size_t)n_roots * sizeof(int32_t));
    double *hx = (double *)malloc(root_count * sizeof(double));
    double *pvec = (double *)malloc((size_t)n_det * sizeof(double));
    double *pcheck = (double *)malloc((size_t)n_det * sizeof(double));
    double *cluster_old = (double *)malloc(root_count * sizeof(double));
    double *cluster_new = (double *)malloc(root_count * sizeof(double));
    int32_t *cluster_slot = (int32_t *)malloc((size_t)n_roots * sizeof(int32_t));
    uint8_t *cluster_used = (uint8_t *)calloc((size_t)n_roots, sizeof(uint8_t));
    double *candidate = (double *)malloc((size_t)n_det * sizeof(double));
    if ((overlap_count && !ovmat) || !match || !hx || !pvec || !pcheck || !cluster_old || !cluster_new || !cluster_slot || !cluster_used || !candidate) {
        free(ovmat); free(match); free(hx); free(pvec); free(pcheck); free(cluster_old); free(cluster_new); free(cluster_slot); free(cluster_used); free(candidate);
        return AIM_ERR_NOMEM;
    }

    for (int32_t i = 0; i < n_refs; ++i) for (int32_t r = 0; r < n_roots; ++r)
        ovmat[(size_t)i * (size_t)n_roots + (size_t)r] = fabs(aim_gas_mr_dot(n_det,
            refs + (size_t)i * (size_t)n_det, vectors + (size_t)r * (size_t)n_det));
    int32_t rc = aim_gas_mr_assign(n_refs, n_roots, ovmat, match);
    if (rc != AIM_OK) {
        free(ovmat); free(match); free(hx); free(pvec); free(pcheck); free(cluster_old); free(cluster_new); free(cluster_slot); free(cluster_used); free(candidate);
        return rc;
    }

    double align_tol = degeneracy_tolerance > 0.0 ? degeneracy_tolerance : 0.1 * residual_tolerance;
    if (align_tol > 0.1 * residual_tolerance) align_tol = 0.1 * residual_tolerance;
    if (align_tol < 0.0) align_tol = 0.0;
    for (int32_t first = 0; first < n_roots;) {
        int32_t last = first + 1;
        while (last < n_roots && energies[last] - energies[first] <= align_tol) ++last;
        int32_t width = last - first;
        int has_match = 0;
        for (int32_t r = first; r < last; ++r) if (match[r] >= 0) has_match = 1;
        if (width > 1 && has_match) {
            memset(cluster_used, 0, (size_t)width * sizeof(uint8_t));
            memcpy(cluster_old, vectors + (size_t)first * (size_t)n_det,
                (size_t)width * (size_t)n_det * sizeof(double));
            int32_t filled = 0;
            for (int32_t r = first; r < last; ++r) if (match[r] >= 0) {
                const double *ref = refs + (size_t)match[r] * (size_t)n_det;
                memset(candidate, 0, (size_t)n_det * sizeof(double));
                for (int32_t k = 0; k < width; ++k) {
                    const double *old = cluster_old + (size_t)k * (size_t)n_det;
                    double d = aim_gas_mr_dot(n_det, old, ref);
                    for (int32_t i = 0; i < n_det; ++i) candidate[i] += d * old[i];
                }
                if (aim_gas_mr_orthogonalize(n_det, candidate, cluster_new, filled, (size_t)n_det)) {
                    memcpy(cluster_new + (size_t)filled * (size_t)n_det, candidate, (size_t)n_det * sizeof(double));
                    cluster_slot[filled] = r - first;
                    cluster_used[r - first] = 1u;
                    ++filled;
                } else {
                    match[r] = -1;
                }
            }
            for (int32_t k = 0; k < width && filled < width; ++k) {
                memcpy(candidate, cluster_old + (size_t)k * (size_t)n_det, (size_t)n_det * sizeof(double));
                if (aim_gas_mr_orthogonalize(n_det, candidate, cluster_new, filled, (size_t)n_det)) {
                    int32_t target = 0;
                    while (target < width && cluster_used[target]) ++target;
                    if (target >= width) break;
                    memcpy(cluster_new + (size_t)filled * (size_t)n_det, candidate, (size_t)n_det * sizeof(double));
                    cluster_slot[filled] = target;
                    cluster_used[target] = 1u;
                    ++filled;
                }
            }
            if (filled == width) {
                double mean = 0.0;
                for (int32_t r = first; r < last; ++r) mean += energies[r] / (double)width;
                for (int32_t k = 0; k < width; ++k) {
                    memcpy(vectors + (size_t)(first + cluster_slot[k]) * (size_t)n_det,
                        cluster_new + (size_t)k * (size_t)n_det, (size_t)n_det * sizeof(double));
                }
                for (int32_t r = first; r < last; ++r) energies[r] = mean;
            }
        }
        first = last;
    }

    report->converged_roots = 0;
    report->max_residual = 0.0;
    for (int32_t r = 0; r < n_roots && rc == AIM_OK; ++r) {
        double *v = vectors + (size_t)r * (size_t)n_det;
        double norm = aim_gas_mr_norm(n_det, v);
        if (!(norm > 0.0)) { rc = AIM_ERR_PRECISION; break; }
        double inv = 1.0 / norm;
        for (int32_t i = 0; i < n_det; ++i) v[i] *= inv;
        int32_t prc = aim_gas_mr_project_checked(n_det, project, context, v, pvec, pcheck, projector_tolerance);
        if (prc != AIM_OK) { rc = prc; break; }
        double project_defect = 0.0;
        for (int32_t i = 0; i < n_det; ++i) {
            double d = fabs(pvec[i] - v[i]);
            if (d > project_defect) project_defect = d;
        }
        if (project_defect > projector_tolerance * fmax(1.0, aim_gas_mr_max_abs(n_det, v))) {
            /* A Ritz vector is a finite linear combination of projected basis
             * vectors, so roundoff can move it just outside the exact range.
             * Retract that drift with the already validated orthogonal
             * projector, then let the full H residual and root checks below
             * decide acceptance. */
            double projected_norm = aim_gas_mr_norm(n_det, pvec);
            if (!(projected_norm > 0.0) || !isfinite(projected_norm)) {
                rc = AIM_ERR_PRECISION;
                break;
            }
            const double projected_inv_norm = 1.0 / projected_norm;
            for (int32_t i = 0; i < n_det; ++i) v[i] = pvec[i] * projected_inv_norm;
        }
    }
    if (rc == AIM_OK) rc = h_apply(context, n_det, n_roots, vectors, hx);
    if (rc == AIM_OK && !aim_gas_mr_finite_count(root_count, hx)) rc = AIM_ERR_RANGE;
    for (int32_t r = 0; r < n_roots && rc == AIM_OK; ++r) {
        double *v = vectors + (size_t)r * (size_t)n_det;
        double r2 = 0.0;
        const double *hv = hx + (size_t)r * (size_t)n_det;
        for (int32_t i = 0; i < n_det; ++i) {
            double d = hv[i] - energies[r] * v[i];
            r2 += d * d;
        }
        residuals[r] = sqrt(r2);
        if (residuals[r] <= residual_tolerance) ++report->converged_roots;
        if (residuals[r] > report->max_residual) report->max_residual = residuals[r];
        if (ordinals) ordinals[r] = r;
        if (labels) {
            if (match[r] < 0) labels[r] = -1;
            else {
                int32_t source = ref_source[match[r]];
                labels[r] = initial_labels ? initial_labels[source] : source;
            }
        }
        if (overlaps) {
            overlaps[r] = match[r] < 0 ? 0.0 : fabs(aim_gas_mr_dot(n_det,
                refs + (size_t)match[r] * (size_t)n_det, v));
        }
    }
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < n_roots; ++i) for (int32_t j = i + 1; j < n_roots; ++j) {
            double d = fabs(aim_gas_mr_dot(n_det, vectors + (size_t)i * (size_t)n_det,
                vectors + (size_t)j * (size_t)n_det));
            if (d > 1e-8) rc = AIM_ERR_PRECISION;
        }
        if (rc == AIM_OK && report->converged_roots != n_roots) rc = AIM_ERR_CONVERGE;
    }
    free(ovmat); free(match); free(hx); free(pvec); free(pcheck); free(cluster_old); free(cluster_new); free(cluster_slot); free(cluster_used); free(candidate);
    return rc;
}

AIM_INTERNAL int32_t aim_gas_ci_multiroot_solve(
    int32_t n_det,
    aim_gas_ci_batch_op_fn h_apply,
    aim_gas_ci_batch_op_fn sector_project,
    void *context,
    const aim_gas_ci_multiroot_options *options,
    double *energies_out,
    double *vectors_root_major_out,
    double *residuals_out,
    int32_t *root_ordinals_out,
    int32_t *root_labels_out,
    double *root_overlaps_out,
    aim_gas_ci_multiroot_report *report_out)
{
    if (!options || n_det <= 0 || !h_apply || !sector_project || !energies_out ||
        !vectors_root_major_out || !residuals_out || !report_out || options->n_roots <= 0 ||
        options->n_roots > n_det || options->n_initial_vectors < 0 ||
        options->n_initial_vectors > options->n_roots ||
        (options->n_initial_vectors > 0 && !options->initial_vectors) ||
        options->max_iterations < 0 || options->max_subspace < 0 || options->dense_limit < 0 ||
        !isfinite(options->residual_tolerance) || !(options->residual_tolerance > 0.0) ||
        !isfinite(options->degeneracy_tolerance) || options->degeneracy_tolerance < 0.0 ||
        !isfinite(options->projector_tolerance) || options->projector_tolerance < 0.0) return AIM_ERR_ARG;
    memset(report_out, 0, sizeof(*report_out));
    report_out->sector_dimension = -1;
    size_t output_count = 0u, initial_count = 0u;
    if (!aim_gas_mr_count((size_t)options->n_roots, (size_t)n_det, &output_count) ||
        !aim_gas_mr_count((size_t)options->n_initial_vectors, (size_t)n_det, &initial_count)) return AIM_ERR_RANGE;
    (void)output_count;
    (void)initial_count;
    if (options->diagonal_preconditioner) {
        for (int32_t i = 0; i < n_det; ++i) if (!isfinite(options->diagonal_preconditioner[i])) return AIM_ERR_ARG;
    }
    int32_t max_iterations = options->max_iterations > 0 ? options->max_iterations : 80;
    int32_t dense_limit = options->dense_limit > 0 ? options->dense_limit : 128;
    double projector_tolerance = options->projector_tolerance > 0.0 ? options->projector_tolerance : 1e-9;
    aim_gas_mr_operator_context op_context;
    op_context.h_apply = h_apply;
    op_context.spin_project = options->spin_project;
    op_context.sector_project = sector_project;
    op_context.user_context = context;
    size_t refs_count = 0u;
    if (!aim_gas_mr_count((size_t)options->n_initial_vectors, (size_t)n_det, &refs_count)) return AIM_ERR_RANGE;
    double *refs = refs_count ? (double *)malloc(refs_count * sizeof(double)) : NULL;
    int32_t *ref_source = options->n_initial_vectors ? (int32_t *)malloc((size_t)options->n_initial_vectors * sizeof(int32_t)) : NULL;
    if ((refs_count && !refs) || (options->n_initial_vectors && !ref_source)) { free(refs); free(ref_source); return AIM_ERR_NOMEM; }
    int32_t n_refs = 0;
    int32_t rc = aim_gas_mr_prepare_references(n_det, options->n_initial_vectors, options->initial_vectors,
        aim_gas_mr_project_adapter, &op_context, projector_tolerance, refs, ref_source, &n_refs);
    if (rc != AIM_OK) { free(refs); free(ref_source); return rc; }

    if (n_det <= dense_limit) {
        report_out->used_dense = 1;
        rc = aim_gas_mr_dense(n_det, options->n_roots, aim_gas_mr_h_adapter,
            aim_gas_mr_project_adapter, &op_context, projector_tolerance,
            energies_out, vectors_root_major_out, &report_out->sector_dimension);
        if (rc == AIM_OK) report_out->iterations = 1;
    } else {
        int32_t max_subspace = options->max_subspace;
        if (max_subspace == 0) {
            int64_t proposed = (int64_t)options->n_roots * 4 + 8;
            if (proposed < 32) proposed = 32;
            if (proposed > n_det) proposed = n_det;
            max_subspace = (int32_t)proposed;
        }
        if (max_subspace > n_det) max_subspace = n_det;
        if (max_subspace < options->n_roots) rc = AIM_ERR_ARG;
        if (rc == AIM_OK) rc = aim_gas_mr_davidson(n_det, options->n_roots, max_iterations, max_subspace,
            options->residual_tolerance, projector_tolerance, options->diagonal_preconditioner,
            aim_gas_mr_h_adapter, aim_gas_mr_project_adapter, &op_context, n_refs, refs,
            energies_out, vectors_root_major_out,
            residuals_out, report_out);
    }
    if ((rc == AIM_OK || rc == AIM_ERR_CONVERGE) && (report_out->used_dense || report_out->iterations > 0)) {
        int32_t frc = aim_gas_mr_finalize(n_det, options->n_roots, n_refs, refs, ref_source,
            options->initial_labels, aim_gas_mr_h_adapter, aim_gas_mr_project_adapter, &op_context, options->residual_tolerance,
            options->degeneracy_tolerance, projector_tolerance, energies_out, vectors_root_major_out,
            residuals_out, root_ordinals_out, root_labels_out, root_overlaps_out, report_out);
        rc = frc;
    }
    free(refs);
    free(ref_source);
    return rc;
}
