/*
 * aim_gasscf_ci_manifold.c — Exact multi-root CI manifold derivatives
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_ci_manifold.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

static int aim_gasscf_ci_count(int32_t n_det, int32_t n_roots, size_t *count_out)
{
    if (n_det <= 0 || n_roots <= 0 || !count_out) return 0;
    if ((size_t)n_det > SIZE_MAX / (size_t)n_roots) return 0;
    const size_t count = (size_t)n_det * (size_t)n_roots;
    if (count > SIZE_MAX / sizeof(double)) return 0;
    *count_out = count;
    return 1;
}

static int aim_gasscf_ci_matrix_count(int32_t n_roots, size_t *count_out)
{
    if (n_roots <= 0 || !count_out) return 0;
    if ((size_t)n_roots > SIZE_MAX / (size_t)n_roots) return 0;
    const size_t count = (size_t)n_roots * (size_t)n_roots;
    if (count > SIZE_MAX / sizeof(double)) return 0;
    *count_out = count;
    return 1;
}

static int aim_gasscf_ci_finite(size_t count, const double *values)
{
    for (size_t i = 0u; i < count; ++i) if (!isfinite(values[i])) return 0;
    return 1;
}

static double aim_gasscf_ci_dot(int32_t n, const double *a, const double *b)
{
    long double sum = 0.0L;
    long double correction = 0.0L;
    for (int32_t i = 0; i < n; ++i) {
        const long double term = (long double)a[i] * (long double)b[i] - correction;
        const long double next = sum + term;
        correction = (next - sum) - term;
        sum = next;
    }
    return (double)sum;
}

static double aim_gasscf_ci_max_abs(size_t count, const double *values)
{
    double maximum = 0.0;
    for (size_t i = 0u; i < count; ++i) {
        const double value = fabs(values[i]);
        if (value > maximum) maximum = value;
    }
    return maximum;
}

static int32_t aim_gasscf_ci_project_checked(
    int32_t n_det,
    int32_t n_roots,
    const double *input,
    aim_gas_ci_batch_op_fn sector_project,
    void *context,
    size_t count,
    double *output)
{
    if (!aim_gasscf_ci_finite(count, input)) return AIM_ERR_RANGE;
    int32_t rc = sector_project(context, n_det, n_roots, input, output);
    if (rc != AIM_OK) return rc;
    return aim_gasscf_ci_finite(count, output) ? AIM_OK : AIM_ERR_PRECISION;
}

int32_t aim_gasscf_ci_manifold_validate(
    int32_t n_det,
    int32_t n_roots,
    const double *roots,
    const double *weights,
    aim_gas_ci_batch_op_fn sector_project,
    void *context,
    double tolerance)
{
    size_t count = 0u;
    if (!aim_gasscf_ci_count(n_det, n_roots, &count) || !roots || !weights ||
        !sector_project || !(tolerance > 0.0) || !isfinite(tolerance)) return AIM_ERR_ARG;
    if (!aim_gasscf_ci_finite(count, roots)) return AIM_ERR_RANGE;

    long double weight_sum = 0.0L;
    for (int32_t r = 0; r < n_roots; ++r) {
        if (!isfinite(weights[r]) || weights[r] < 0.0) return AIM_ERR_RANGE;
        weight_sum += (long double)weights[r];
    }
    if (fabsl(weight_sum - 1.0L) > (long double)tolerance) return AIM_ERR_PRECISION;

    double gram_defect = 0.0;
    for (int32_t r = 0; r < n_roots; ++r) {
        const double *cr = roots + (size_t)r * (size_t)n_det;
        for (int32_t s = 0; s <= r; ++s) {
            const double *cs = roots + (size_t)s * (size_t)n_det;
            const double expected = r == s ? 1.0 : 0.0;
            const double defect = fabs(aim_gasscf_ci_dot(n_det, cr, cs) - expected);
            if (defect > gram_defect) gram_defect = defect;
        }
    }
    if (gram_defect > tolerance) return AIM_ERR_PRECISION;

    double *projected = (double *)malloc(count * sizeof(double));
    if (!projected) return AIM_ERR_NOMEM;
    const int32_t rc = aim_gasscf_ci_project_checked(
        n_det, n_roots, roots, sector_project, context, count, projected);
    if (rc != AIM_OK) { free(projected); return rc; }
    double closure_defect = 0.0;
    for (size_t i = 0u; i < count; ++i) {
        const double defect = fabs(projected[i] - roots[i]);
        if (defect > closure_defect) closure_defect = defect;
    }
    free(projected);
    return closure_defect <= tolerance * fmax(1.0, aim_gasscf_ci_max_abs(count, roots))
        ? AIM_OK : AIM_ERR_PRECISION;
}

static int32_t aim_gasscf_ci_tangent_project_validated(
    int32_t n_det,
    int32_t n_roots,
    const double *roots,
    const double *weights,
    const double *ambient,
    int32_t mode,
    aim_gas_ci_batch_op_fn sector_project,
    void *context,
    size_t count,
    double *tangent)
{
    if (mode != AIM_GASSCF_CI_TANGENT_STIEFEL &&
        mode != AIM_GASSCF_CI_TANGENT_PROJECTIVE) return AIM_ERR_ARG;
    if (!aim_gasscf_ci_finite(count, ambient)) return AIM_ERR_RANGE;
    int32_t rc = aim_gasscf_ci_project_checked(
        n_det, n_roots, ambient, sector_project, context, count, tangent);
    if (rc != AIM_OK) return rc;

    size_t matrix_count = 0u;
    if (!aim_gasscf_ci_matrix_count(n_roots, &matrix_count)) return AIM_ERR_RANGE;
    double *overlap = (double *)malloc(matrix_count * sizeof(double));
    if (!overlap) return AIM_ERR_NOMEM;
    for (int32_t s = 0; s < n_roots; ++s) {
        const double *cs = roots + (size_t)s * (size_t)n_det;
        for (int32_t r = 0; r < n_roots; ++r) {
            const double *zr = tangent + (size_t)r * (size_t)n_det;
            overlap[(size_t)s * (size_t)n_roots + (size_t)r] =
                aim_gasscf_ci_dot(n_det, cs, zr);
        }
    }
    for (int32_t r = 0; r < n_roots; ++r) {
        double *yr = tangent + (size_t)r * (size_t)n_det;
        for (int32_t i = 0; i < n_det; ++i) {
            double normal = 0.0;
            for (int32_t s = 0; s < n_roots; ++s) {
                const double sr = overlap[(size_t)s * (size_t)n_roots + (size_t)r];
                const double rs = overlap[(size_t)r * (size_t)n_roots + (size_t)s];
                normal += roots[(size_t)s * (size_t)n_det + (size_t)i] * (0.5 * (sr + rs));
            }
            yr[i] -= normal;
        }
    }
    if (mode == AIM_GASSCF_CI_TANGENT_PROJECTIVE) {
        for (int32_t r = 0; r < n_roots; ++r) {
            if (!(weights[r] > 0.0)) continue;
            double *yr = tangent + (size_t)r * (size_t)n_det;
            for (int32_t s = 0; s < n_roots; ++s) {
                if (weights[s] != weights[r]) continue;
                const double omega = 0.5 * (
                    overlap[(size_t)s * (size_t)n_roots + (size_t)r] -
                    overlap[(size_t)r * (size_t)n_roots + (size_t)s]);
                const double *cs = roots + (size_t)s * (size_t)n_det;
                for (int32_t i = 0; i < n_det; ++i) yr[i] -= omega * cs[i];
            }
        }
    }
    free(overlap);
    return aim_gasscf_ci_finite(count, tangent) ? AIM_OK : AIM_ERR_PRECISION;
}

int32_t aim_gasscf_ci_stiefel_project(
    int32_t n_det,
    int32_t n_roots,
    const double *roots,
    const double *weights,
    const double *ambient,
    int32_t mode,
    aim_gas_ci_batch_op_fn sector_project,
    void *context,
    double tolerance,
    double *tangent_out)
{
    size_t count = 0u;
    if (!aim_gasscf_ci_count(n_det, n_roots, &count) || !roots || !weights || !ambient ||
        !sector_project || !tangent_out || !(tolerance > 0.0) || !isfinite(tolerance)) return AIM_ERR_ARG;
    int32_t rc = aim_gasscf_ci_manifold_validate(
        n_det, n_roots, roots, weights, sector_project, context, tolerance);
    if (rc != AIM_OK) return rc;
    return aim_gasscf_ci_tangent_project_validated(
        n_det, n_roots, roots, weights, ambient, mode, sector_project, context, count, tangent_out);
}

static int32_t aim_gasscf_ci_apply_projected(
    int32_t n_det,
    int32_t n_roots,
    const double *input,
    aim_gas_ci_batch_op_fn apply,
    aim_gas_ci_batch_op_fn sector_project,
    void *context,
    size_t count,
    double *output)
{
    double *raw = (double *)malloc(count * sizeof(double));
    if (!raw) return AIM_ERR_NOMEM;
    int32_t rc = apply(context, n_det, n_roots, input, raw);
    if (rc == AIM_OK && !aim_gasscf_ci_finite(count, raw)) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) rc = aim_gasscf_ci_project_checked(
        n_det, n_roots, raw, sector_project, context, count, output);
    free(raw);
    return rc;
}

static int32_t aim_gasscf_ci_check_symmetric_projected_hamiltonian(
    int32_t n_det,
    int32_t n_roots,
    const double *roots,
    const double *h_roots,
    double tolerance,
    double *matrix_out)
{
    double scale = 1.0;
    double defect = 0.0;
    for (int32_t r = 0; r < n_roots; ++r) {
        const double *cr = roots + (size_t)r * (size_t)n_det;
        for (int32_t s = 0; s < n_roots; ++s) {
            const double *hs = h_roots + (size_t)s * (size_t)n_det;
            const double value = aim_gasscf_ci_dot(n_det, cr, hs);
            if (!isfinite(value)) return AIM_ERR_PRECISION;
            matrix_out[(size_t)r * (size_t)n_roots + (size_t)s] = value;
            if (fabs(value) > scale) scale = fabs(value);
        }
    }
    for (int32_t r = 0; r < n_roots; ++r) for (int32_t s = r + 1; s < n_roots; ++s) {
        const double a = matrix_out[(size_t)r * (size_t)n_roots + (size_t)s];
        const double b = matrix_out[(size_t)s * (size_t)n_roots + (size_t)r];
        const double d = fabs(a - b);
        if (d > defect) defect = d;
    }
    return defect <= tolerance * scale ? AIM_OK : AIM_ERR_PRECISION;
}

int32_t aim_gasscf_ci_weighted_gradient(
    int32_t n_det,
    int32_t n_roots,
    const double *roots,
    const double *weights,
    aim_gas_ci_batch_op_fn h_apply,
    aim_gas_ci_batch_op_fn sector_project,
    void *context,
    double tolerance,
    double *objective_out,
    double *gradient_out)
{
    size_t count = 0u;
    if (!aim_gasscf_ci_count(n_det, n_roots, &count) || !roots || !weights || !h_apply ||
        !sector_project || !objective_out || !gradient_out || !(tolerance > 0.0) || !isfinite(tolerance))
        return AIM_ERR_ARG;
    int32_t rc = aim_gasscf_ci_manifold_validate(
        n_det, n_roots, roots, weights, sector_project, context, tolerance);
    if (rc != AIM_OK) return rc;
    size_t matrix_count = 0u;
    if (!aim_gasscf_ci_matrix_count(n_roots, &matrix_count)) return AIM_ERR_RANGE;
    double *h_roots = (double *)malloc(count * sizeof(double));
    double *matrix = (double *)malloc(matrix_count * sizeof(double));
    double *ambient = (double *)malloc(count * sizeof(double));
    if (!h_roots || !matrix || !ambient) {
        free(h_roots); free(matrix); free(ambient);
        return AIM_ERR_NOMEM;
    }
    rc = aim_gasscf_ci_apply_projected(
        n_det, n_roots, roots, h_apply, sector_project, context, count, h_roots);
    if (rc == AIM_OK) rc = aim_gasscf_ci_check_symmetric_projected_hamiltonian(
        n_det, n_roots, roots, h_roots, tolerance, matrix);
    double objective = 0.0;
    if (rc == AIM_OK) {
        for (int32_t r = 0; r < n_roots; ++r) {
            objective += weights[r] * matrix[(size_t)r * (size_t)n_roots + (size_t)r];
            double *gr = ambient + (size_t)r * (size_t)n_det;
            const double *hr = h_roots + (size_t)r * (size_t)n_det;
            for (int32_t i = 0; i < n_det; ++i) gr[i] = 2.0 * weights[r] * hr[i];
        }
        if (!isfinite(objective)) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) rc = aim_gasscf_ci_tangent_project_validated(
        n_det, n_roots, roots, weights, ambient, AIM_GASSCF_CI_TANGENT_STIEFEL,
        sector_project, context, count, gradient_out);
    if (rc == AIM_OK) *objective_out = objective;
    free(h_roots); free(matrix); free(ambient);
    return rc;
}

int32_t aim_gasscf_ci_weighted_hvp(
    int32_t n_det,
    int32_t n_roots,
    const double *roots,
    const double *weights,
    const double *direction,
    const double *dH_roots,
    int32_t mode,
    aim_gas_ci_batch_op_fn h_apply,
    aim_gas_ci_batch_op_fn sector_project,
    void *context,
    double tolerance,
    double *hvp_out)
{
    size_t count = 0u;
    if (!aim_gasscf_ci_count(n_det, n_roots, &count) || !roots || !weights || !direction ||
        !dH_roots || !h_apply || !sector_project || !hvp_out ||
        (mode != AIM_GASSCF_CI_TANGENT_STIEFEL && mode != AIM_GASSCF_CI_TANGENT_PROJECTIVE) ||
        !(tolerance > 0.0) || !isfinite(tolerance)) return AIM_ERR_ARG;
    int32_t rc = aim_gasscf_ci_manifold_validate(
        n_det, n_roots, roots, weights, sector_project, context, tolerance);
    if (rc != AIM_OK) return rc;
    if (!aim_gasscf_ci_finite(count, dH_roots)) return AIM_ERR_RANGE;

    double *eta = (double *)malloc(count * sizeof(double));
    double *h_roots = (double *)malloc(count * sizeof(double));
    double *h_eta = (double *)malloc(count * sizeof(double));
    double *mixed = (double *)malloc(count * sizeof(double));
    double *ambient = (double *)malloc(count * sizeof(double));
    size_t matrix_count = 0u;
    if (!aim_gasscf_ci_matrix_count(n_roots, &matrix_count)) {
        free(eta); free(h_roots); free(h_eta); free(mixed); free(ambient);
        return AIM_ERR_RANGE;
    }
    double *matrix = (double *)malloc(matrix_count * sizeof(double));
    double *lagrange = (double *)malloc(matrix_count * sizeof(double));
    if (!eta || !h_roots || !h_eta || !mixed || !ambient || !matrix || !lagrange) {
        free(eta); free(h_roots); free(h_eta); free(mixed); free(ambient); free(matrix); free(lagrange);
        return AIM_ERR_NOMEM;
    }
    rc = aim_gasscf_ci_tangent_project_validated(
        n_det, n_roots, roots, weights, direction, mode, sector_project, context, count, eta);
    if (rc == AIM_OK) rc = aim_gasscf_ci_apply_projected(
        n_det, n_roots, roots, h_apply, sector_project, context, count, h_roots);
    if (rc == AIM_OK) rc = aim_gasscf_ci_apply_projected(
        n_det, n_roots, eta, h_apply, sector_project, context, count, h_eta);
    if (rc == AIM_OK) rc = aim_gasscf_ci_project_checked(
        n_det, n_roots, dH_roots, sector_project, context, count, mixed);
    if (rc == AIM_OK) rc = aim_gasscf_ci_check_symmetric_projected_hamiltonian(
        n_det, n_roots, roots, h_roots, tolerance, matrix);
    if (rc == AIM_OK) {
        for (int32_t r = 0; r < n_roots; ++r) for (int32_t s = 0; s < n_roots; ++s) {
            const double ars = matrix[(size_t)r * (size_t)n_roots + (size_t)s];
            const double asr = matrix[(size_t)s * (size_t)n_roots + (size_t)r];
            lagrange[(size_t)r * (size_t)n_roots + (size_t)s] =
                ars * weights[s] + asr * weights[r];
        }
        for (int32_t r = 0; r < n_roots; ++r) {
            double *zr = ambient + (size_t)r * (size_t)n_det;
            const double *her = h_eta + (size_t)r * (size_t)n_det;
            const double *mr = mixed + (size_t)r * (size_t)n_det;
            for (int32_t i = 0; i < n_det; ++i) {
                double curvature = 0.0;
                for (int32_t s = 0; s < n_roots; ++s)
                    curvature += eta[(size_t)s * (size_t)n_det + (size_t)i] *
                        lagrange[(size_t)s * (size_t)n_roots + (size_t)r];
                zr[i] = 2.0 * weights[r] * (her[i] + mr[i]) - curvature;
            }
        }
        rc = aim_gasscf_ci_tangent_project_validated(
            n_det, n_roots, roots, weights, ambient, mode, sector_project, context, count, hvp_out);
    }
    free(eta); free(h_roots); free(h_eta); free(mixed); free(ambient); free(matrix); free(lagrange);
    return rc;
}

int32_t aim_gasscf_ci_zero_weight_residual(
    int32_t n_det,
    int32_t n_roots,
    const double *roots,
    const double *weights,
    const double *target_energies,
    aim_gas_ci_batch_op_fn h_apply,
    aim_gas_ci_batch_op_fn sector_project,
    void *context,
    double tolerance,
    double *residual_out)
{
    size_t count = 0u;
    if (!aim_gasscf_ci_count(n_det, n_roots, &count) || !roots || !weights || !target_energies ||
        !h_apply || !sector_project || !residual_out || !(tolerance > 0.0) || !isfinite(tolerance))
        return AIM_ERR_ARG;
    int32_t rc = aim_gasscf_ci_manifold_validate(
        n_det, n_roots, roots, weights, sector_project, context, tolerance);
    if (rc != AIM_OK) return rc;
    for (int32_t r = 0; r < n_roots; ++r)
        if (weights[r] == 0.0 && !isfinite(target_energies[r])) return AIM_ERR_RANGE;
    double *h_roots = (double *)malloc(count * sizeof(double));
    if (!h_roots) return AIM_ERR_NOMEM;
    rc = aim_gasscf_ci_apply_projected(
        n_det, n_roots, roots, h_apply, sector_project, context, count, h_roots);
    if (rc == AIM_OK) {
        for (int32_t r = 0; r < n_roots; ++r) {
            double *rr = residual_out + (size_t)r * (size_t)n_det;
            const double *hr = h_roots + (size_t)r * (size_t)n_det;
            const double *cr = roots + (size_t)r * (size_t)n_det;
            const double energy = target_energies[r];
            for (int32_t i = 0; i < n_det; ++i)
                rr[i] = weights[r] == 0.0 ? hr[i] - energy * cr[i] : 0.0;
        }
        if (!aim_gasscf_ci_finite(count, residual_out)) rc = AIM_ERR_PRECISION;
    }
    free(h_roots);
    return rc;
}

int32_t aim_gasscf_ci_zero_weight_response_jvp(
    int32_t n_det,
    int32_t n_roots,
    const double *roots,
    const double *weights,
    const double *target_energies,
    const double *direction,
    const double *dH_roots,
    aim_gas_ci_batch_op_fn h_apply,
    aim_gas_ci_batch_op_fn sector_project,
    void *context,
    double tolerance,
    double *response_out)
{
    size_t count = 0u;
    if (!aim_gasscf_ci_count(n_det, n_roots, &count) || !roots || !weights || !target_energies ||
        !direction || !dH_roots || !h_apply || !sector_project || !response_out ||
        !(tolerance > 0.0) || !isfinite(tolerance)) return AIM_ERR_ARG;
    int32_t rc = aim_gasscf_ci_manifold_validate(
        n_det, n_roots, roots, weights, sector_project, context, tolerance);
    if (rc != AIM_OK) return rc;
    for (int32_t r = 0; r < n_roots; ++r)
        if (weights[r] == 0.0 && !isfinite(target_energies[r])) return AIM_ERR_RANGE;
    if (!aim_gasscf_ci_finite(count, dH_roots)) return AIM_ERR_RANGE;
    double *eta = (double *)malloc(count * sizeof(double));
    double *h_roots = (double *)malloc(count * sizeof(double));
    double *h_eta = (double *)malloc(count * sizeof(double));
    double *mixed = (double *)malloc(count * sizeof(double));
    if (!eta || !h_roots || !h_eta || !mixed) {
        free(eta); free(h_roots); free(h_eta); free(mixed);
        return AIM_ERR_NOMEM;
    }
    rc = aim_gasscf_ci_tangent_project_validated(
        n_det, n_roots, roots, weights, direction, AIM_GASSCF_CI_TANGENT_STIEFEL,
        sector_project, context, count, eta);
    if (rc == AIM_OK) rc = aim_gasscf_ci_apply_projected(
        n_det, n_roots, roots, h_apply, sector_project, context, count, h_roots);
    if (rc == AIM_OK) rc = aim_gasscf_ci_apply_projected(
        n_det, n_roots, eta, h_apply, sector_project, context, count, h_eta);
    if (rc == AIM_OK) rc = aim_gasscf_ci_project_checked(
        n_det, n_roots, dH_roots, sector_project, context, count, mixed);
    if (rc == AIM_OK) {
        memset(response_out, 0, count * sizeof(double));
        for (int32_t r = 0; r < n_roots; ++r) {
            if (weights[r] != 0.0) continue;
            const double *cr = roots + (size_t)r * (size_t)n_det;
            const double *er = eta + (size_t)r * (size_t)n_det;
            const double *hcr = h_roots + (size_t)r * (size_t)n_det;
            const double *her = h_eta + (size_t)r * (size_t)n_det;
            const double *mr = mixed + (size_t)r * (size_t)n_det;
            const double energy_derivative = aim_gasscf_ci_dot(n_det, er, hcr) +
                aim_gasscf_ci_dot(n_det, cr, her) + aim_gasscf_ci_dot(n_det, cr, mr);
            double *rr = response_out + (size_t)r * (size_t)n_det;
            for (int32_t i = 0; i < n_det; ++i)
                rr[i] = her[i] + mr[i] - target_energies[r] * er[i] - energy_derivative * cr[i];
        }
        if (!aim_gasscf_ci_finite(count, response_out)) rc = AIM_ERR_PRECISION;
    }
    free(eta); free(h_roots); free(h_eta); free(mixed);
    return rc;
}
