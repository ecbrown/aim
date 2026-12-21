/*
 * aim_gasscf_ci_manifold.c — Exact multi-root CI manifold derivatives
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_ci_manifold.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

struct aim_gasscf_projected_basis {
    int32_t n_ambient;
    int32_t rank;
    int32_t identity;
    double *vectors; /* [rank][n_ambient], each row is one unit basis vector */
    double idempotence_defect;
    double orthogonality_defect;
    double completeness_defect;
    double trace_defect;
};

static double aim_gasscf_ci_dot(int32_t n, const double *a, const double *b);

static int32_t aim_gasscf_basis_apply(
    int32_t n, aim_gas_ci_batch_op_fn projector, void *context,
    const double *input, double *output)
{
    if (!projector) {
        if (input != output) memcpy(output, input, (size_t)n * sizeof(double));
        return AIM_OK;
    }
    return projector(context, n, 1, input, output);
}

int32_t aim_gasscf_projected_basis_create_bounded(
    int32_t n_ambient,
    aim_gas_ci_batch_op_fn projector,
    void *projector_context,
    double tolerance,
    int32_t maximum_rank,
    aim_gasscf_projected_basis **basis_out,
    int32_t *rank_out)
{
    if (basis_out) *basis_out = NULL;
    if (rank_out) *rank_out = -1;
    if (!basis_out || n_ambient <= 0 || maximum_rank < 0 ||
        !(tolerance > 0.0) || !isfinite(tolerance)) return AIM_ERR_ARG;
    const size_t n = (size_t)n_ambient;
    if (n > SIZE_MAX / (3u * sizeof(double))) return AIM_ERR_RANGE;
    const double check_tolerance = fmax(1e-13, 20.0 * tolerance);
    double *storage = (double *)calloc(3u * n, sizeof(double));
    if (!storage) return AIM_ERR_NOMEM;
    double *unit = storage;
    double *projected = storage + n;
    double *twice = storage + 2u * n;
    long double trace = 0.0L;
    double idempotence_defect = 0.0;
    double identity_defect = 0.0;
    int32_t rc = AIM_OK;
    for (int32_t i = 0; i < n_ambient && rc == AIM_OK; ++i) {
        memset(unit, 0, n * sizeof(double));
        memset(twice, 0, n * sizeof(double));
        unit[i] = 1.0;
        rc = aim_gasscf_basis_apply(n_ambient, projector, projector_context, unit, projected);
        if (rc == AIM_OK) rc = aim_gasscf_basis_apply(n_ambient, projector, projector_context, projected, twice);
        if (rc != AIM_OK) break;
        for (size_t k = 0u; k < n; ++k) {
            if (!isfinite(projected[k]) || !isfinite(twice[k])) { rc = AIM_ERR_PRECISION; break; }
            idempotence_defect = fmax(idempotence_defect, fabs(twice[k] - projected[k]));
            identity_defect = fmax(identity_defect, fabs(projected[k] - unit[k]));
        }
        trace += (long double)projected[i];
    }
    if (rc == AIM_OK && idempotence_defect > check_tolerance) rc = AIM_ERR_PRECISION;
    if (rc != AIM_OK) { free(storage); return rc; }
    const double trace_value = (double)trace;
    const double rounded_trace = floor(trace_value + 0.5);
    const double trace_defect = fabs(trace_value - rounded_trace);
    if (!isfinite(trace_value) || rounded_trace < 0.0 || rounded_trace > (double)n_ambient ||
        trace_defect > check_tolerance * fmax(1.0, (double)n_ambient)) {
        free(storage);
        return AIM_ERR_PRECISION;
    }
    const int32_t rank = (int32_t)rounded_trace;
    if (rank_out) *rank_out = rank;
    if (maximum_rank > 0 && rank > maximum_rank) {
        free(storage);
        return AIM_ERR_CONVERGE;
    }
    aim_gasscf_projected_basis *basis = (aim_gasscf_projected_basis *)calloc(1u, sizeof(*basis));
    if (!basis) { free(storage); return AIM_ERR_NOMEM; }
    basis->n_ambient = n_ambient;
    basis->rank = rank;
    basis->idempotence_defect = idempotence_defect;
    basis->trace_defect = trace_defect;
    if (identity_defect <= check_tolerance && rank == n_ambient) {
        basis->identity = 1;
        free(storage);
        *basis_out = basis;
        return AIM_OK;
    }
    if (rank > 0) {
        if ((size_t)rank > SIZE_MAX / n || (size_t)rank * n > SIZE_MAX / sizeof(double)) {
            free(storage); free(basis); return AIM_ERR_RANGE;
        }
        basis->vectors = (double *)calloc((size_t)rank * n, sizeof(double));
        if (!basis->vectors) { free(storage); free(basis); return AIM_ERR_NOMEM; }
    }
    int32_t found = 0;
    const double basis_tolerance = fmax(1e-13, 4.0 * tolerance);
    for (int32_t i = 0; i < n_ambient && rc == AIM_OK; ++i) {
        memset(unit, 0, n * sizeof(double));
        unit[i] = 1.0;
        rc = aim_gasscf_basis_apply(n_ambient, projector, projector_context, unit, projected);
        if (rc != AIM_OK) break;
        for (int32_t pass = 0; pass < 2; ++pass) for (int32_t q = 0; q < found; ++q) {
            const double *previous = basis->vectors + (size_t)q * n;
            const double overlap = aim_gasscf_ci_dot(n_ambient, previous, projected);
            for (size_t k = 0u; k < n; ++k) projected[k] -= overlap * previous[k];
        }
        double norm2 = aim_gasscf_ci_dot(n_ambient, projected, projected);
        if (!isfinite(norm2) || norm2 < -check_tolerance) { rc = AIM_ERR_PRECISION; break; }
        const double norm = sqrt(fmax(0.0, norm2));
        if (norm <= basis_tolerance) continue;
        if (found >= rank) { rc = AIM_ERR_PRECISION; break; }
        double *next = basis->vectors + (size_t)found * n;
        for (size_t k = 0u; k < n; ++k) next[k] = projected[k] / norm;
        ++found;
    }
    if (rc == AIM_OK && found != rank) rc = AIM_ERR_PRECISION;
    double orthogonality_defect = 0.0;
    for (int32_t i = 0; i < found && rc == AIM_OK; ++i) {
        const double *qi = basis->vectors + (size_t)i * n;
        for (int32_t j = 0; j <= i; ++j) {
            const double *qj = basis->vectors + (size_t)j * n;
            const double expected = i == j ? 1.0 : 0.0;
            orthogonality_defect = fmax(orthogonality_defect,
                fabs(aim_gasscf_ci_dot(n_ambient, qi, qj) - expected));
        }
        rc = aim_gasscf_basis_apply(n_ambient, projector, projector_context, qi, twice);
        if (rc == AIM_OK) for (size_t k = 0u; k < n; ++k)
            if (!isfinite(twice[k])) { rc = AIM_ERR_PRECISION; break; }
        if (rc == AIM_OK) for (size_t k = 0u; k < n; ++k)
            if (fabs(twice[k] - qi[k]) > check_tolerance) { rc = AIM_ERR_PRECISION; break; }
    }
    double completeness_defect = 0.0;
    for (int32_t i = 0; i < n_ambient && rc == AIM_OK; ++i) {
        memset(unit, 0, n * sizeof(double));
        memset(twice, 0, n * sizeof(double));
        unit[i] = 1.0;
        rc = aim_gasscf_basis_apply(n_ambient, projector, projector_context, unit, projected);
        if (rc != AIM_OK) break;
        for (int32_t q = 0; q < found; ++q) {
            const double *vector = basis->vectors + (size_t)q * n;
            const double overlap = aim_gasscf_ci_dot(n_ambient, vector, unit);
            for (size_t k = 0u; k < n; ++k) twice[k] += overlap * vector[k];
        }
        for (size_t k = 0u; k < n; ++k)
            completeness_defect = fmax(completeness_defect, fabs(projected[k] - twice[k]));
        memset(twice, 0, n * sizeof(double));
    }
    free(storage);
    if (rc == AIM_OK && (orthogonality_defect > check_tolerance || completeness_defect > check_tolerance))
        rc = AIM_ERR_PRECISION;
    if (rc != AIM_OK) { aim_gasscf_projected_basis_destroy(basis); return rc; }
    basis->orthogonality_defect = orthogonality_defect;
    basis->completeness_defect = completeness_defect;
    *basis_out = basis;
    return AIM_OK;
}

int32_t aim_gasscf_projected_basis_create(
    int32_t n_ambient,
    aim_gas_ci_batch_op_fn projector,
    void *projector_context,
    double tolerance,
    aim_gasscf_projected_basis **basis_out)
{
    return aim_gasscf_projected_basis_create_bounded(n_ambient, projector, projector_context,
        tolerance, 0, basis_out, NULL);
}

aim_gasscf_projected_basis *aim_gasscf_projected_basis_identity(int32_t n)
{
    if (n <= 0) return NULL;
    aim_gasscf_projected_basis *basis = (aim_gasscf_projected_basis *)calloc(1u, sizeof(*basis));
    if (!basis) return NULL;
    basis->n_ambient = n;
    basis->rank = n;
    basis->identity = 1;
    return basis;
}

int32_t aim_gasscf_projected_basis_rank(const aim_gasscf_projected_basis *basis)
{
    return basis ? basis->rank : -1;
}

int32_t aim_gasscf_projected_basis_is_identity(const aim_gasscf_projected_basis *basis)
{
    return basis ? basis->identity : 0;
}

int32_t aim_gasscf_projected_basis_lift(
    const aim_gasscf_projected_basis *basis,
    int32_t n_vec,
    const double *reduced,
    double *ambient)
{
    if (!basis || n_vec < 1 || !reduced || !ambient || reduced == ambient) return AIM_ERR_ARG;
    const size_t nr = (size_t)basis->rank, na = (size_t)basis->n_ambient;
    if (nr == 0u) return AIM_ERR_UNSUPPORTED;
    if ((size_t)n_vec > SIZE_MAX / nr / sizeof(double) || (size_t)n_vec > SIZE_MAX / na / sizeof(double))
        return AIM_ERR_RANGE;
    if (basis->identity) {
        memcpy(ambient, reduced, (size_t)n_vec * na * sizeof(double));
        return AIM_OK;
    }
    for (int32_t r = 0; r < n_vec; ++r) for (size_t i = 0u; i < na; ++i) {
        double value = 0.0;
        for (size_t q = 0u; q < nr; ++q)
            value += basis->vectors[q * na + i] * reduced[(size_t)r * nr + q];
        ambient[(size_t)r * na + i] = value;
    }
    return AIM_OK;
}

int32_t aim_gasscf_projected_basis_restrict(
    const aim_gasscf_projected_basis *basis,
    int32_t n_vec,
    const double *ambient,
    double *reduced)
{
    if (!basis || n_vec < 1 || !ambient || !reduced || ambient == reduced) return AIM_ERR_ARG;
    const size_t nr = (size_t)basis->rank, na = (size_t)basis->n_ambient;
    if (nr == 0u) return AIM_ERR_UNSUPPORTED;
    if ((size_t)n_vec > SIZE_MAX / nr / sizeof(double) || (size_t)n_vec > SIZE_MAX / na / sizeof(double))
        return AIM_ERR_RANGE;
    if (basis->identity) {
        memcpy(reduced, ambient, (size_t)n_vec * na * sizeof(double));
        return AIM_OK;
    }
    for (int32_t r = 0; r < n_vec; ++r) for (size_t q = 0u; q < nr; ++q)
        reduced[(size_t)r * nr + q] = aim_gasscf_ci_dot(basis->n_ambient,
            basis->vectors + q * na, ambient + (size_t)r * na);
    return AIM_OK;
}

int32_t aim_gasscf_projected_basis_defects(
    const aim_gasscf_projected_basis *basis,
    double *idempotence_out,
    double *orthogonality_out,
    double *completeness_out,
    double *trace_out)
{
    if (!basis || !idempotence_out || !orthogonality_out || !completeness_out || !trace_out) return AIM_ERR_ARG;
    *idempotence_out = basis->idempotence_defect;
    *orthogonality_out = basis->orthogonality_defect;
    *completeness_out = basis->completeness_defect;
    *trace_out = basis->trace_defect;
    return AIM_OK;
}

void aim_gasscf_projected_basis_destroy(aim_gasscf_projected_basis *basis)
{
    if (!basis) return;
    free(basis->vectors);
    free(basis);
}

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

int32_t aim_gasscf_ci_root_representation(
    int32_t n_det,
    int32_t n_roots,
    int32_t n_ops,
    const double *roots,
    const double *weights,
    aim_gasscf_ci_group_action_fn group_action,
    void *action_context,
    double *R_all,
    double *operation_defect_out)
{
    size_t count = 0u, root_matrix_count = 0u;
    if (!aim_gasscf_ci_count(n_det, n_roots, &count) ||
        !aim_gasscf_ci_matrix_count(n_roots, &root_matrix_count) || n_ops < 1 ||
        !roots || !weights || !group_action || !R_all || !operation_defect_out) return AIM_ERR_ARG;
    if ((size_t)n_ops > SIZE_MAX / root_matrix_count ||
        (size_t)n_ops * root_matrix_count > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (!aim_gasscf_ci_finite(count, roots)) return AIM_ERR_PRECISION;
    for (int32_t r = 0; r < n_roots; ++r)
        if (!isfinite(weights[r]) || weights[r] < 0.0) return AIM_ERR_RANGE;
    double root_gram_defect = 0.0;
    for (int32_t i = 0; i < n_roots; ++i) for (int32_t j = 0; j < n_roots; ++j) {
        const double expected = i == j ? 1.0 : 0.0;
        root_gram_defect = fmax(root_gram_defect, fabs(aim_gasscf_ci_dot(n_det,
            roots + (size_t)i * (size_t)n_det,
            roots + (size_t)j * (size_t)n_det) - expected));
    }
    double *transformed = (double *)calloc(count, sizeof(double));
    if (!transformed) return AIM_ERR_NOMEM;
    const double scale = fmax(1.0, aim_gasscf_ci_max_abs(count, roots));
    int32_t rc = AIM_OK;
    for (int32_t op = 0; op < n_ops && rc == AIM_OK; ++op) {
        double *R = R_all + (size_t)op * root_matrix_count;
        double closure_defect = 0.0, orthogonality_defect = 0.0, weight_defect = 0.0;
        rc = group_action(action_context, op, n_det, n_roots, roots, transformed);
        if (rc != AIM_OK) break;
        if (!aim_gasscf_ci_finite(count, transformed)) { rc = AIM_ERR_PRECISION; break; }
        for (int32_t i = 0; i < n_roots; ++i) for (int32_t j = 0; j < n_roots; ++j)
            R[(size_t)i * (size_t)n_roots + (size_t)j] = aim_gasscf_ci_dot(n_det,
                roots + (size_t)i * (size_t)n_det,
                transformed + (size_t)j * (size_t)n_det);
        for (int32_t j = 0; j < n_roots; ++j) for (int32_t k = 0; k < n_det; ++k) {
            double represented = 0.0;
            for (int32_t i = 0; i < n_roots; ++i)
                represented += roots[(size_t)i * (size_t)n_det + (size_t)k] *
                               R[(size_t)i * (size_t)n_roots + (size_t)j];
            closure_defect = fmax(closure_defect,
                fabs(transformed[(size_t)j * (size_t)n_det + (size_t)k] - represented) / scale);
        }
        for (int32_t i = 0; i < n_roots; ++i) for (int32_t j = 0; j < n_roots; ++j) {
            double orthogonal = 0.0, weighted = 0.0;
            for (int32_t k = 0; k < n_roots; ++k) {
                orthogonal += R[(size_t)k * (size_t)n_roots + (size_t)i] *
                              R[(size_t)k * (size_t)n_roots + (size_t)j];
                weighted += R[(size_t)i * (size_t)n_roots + (size_t)k] * weights[k] *
                            R[(size_t)j * (size_t)n_roots + (size_t)k];
            }
            orthogonality_defect = fmax(orthogonality_defect,
                fabs(orthogonal - (i == j ? 1.0 : 0.0)));
            weight_defect = fmax(weight_defect,
                fabs(weighted - (i == j ? weights[i] : 0.0)));
        }
        operation_defect_out[op] = fmax(root_gram_defect,
            fmax(closure_defect, fmax(orthogonality_defect, weight_defect)));
        if (!isfinite(operation_defect_out[op])) rc = AIM_ERR_PRECISION;
    }
    free(transformed);
    return rc;
}

int32_t aim_gasscf_ci_intertwiner_project(
    int32_t n_det,
    int32_t n_roots,
    int32_t n_ops,
    const int32_t *selected_ops,
    int32_t n_selected,
    const double *R_all,
    aim_gasscf_ci_group_action_fn group_action,
    void *action_context,
    const double *input,
    double *output)
{
    size_t count = 0u, root_matrix_count = 0u;
    if (!aim_gasscf_ci_count(n_det, n_roots, &count) ||
        !aim_gasscf_ci_matrix_count(n_roots, &root_matrix_count) || n_ops < 1 ||
        !selected_ops || n_selected < 1 || n_selected > n_ops || !R_all || !group_action ||
        !input || !output || input == output) return AIM_ERR_ARG;
    if ((size_t)n_ops > SIZE_MAX / root_matrix_count ||
        (size_t)n_ops * root_matrix_count > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *transformed = (double *)calloc(count, sizeof(double));
    if (!transformed) return AIM_ERR_NOMEM;
    memset(output, 0, count * sizeof(double));
    int32_t rc = AIM_OK;
    for (int32_t q = 0; q < n_selected && rc == AIM_OK; ++q) {
        const int32_t op = selected_ops[q];
        if (op < 0 || op >= n_ops) { rc = AIM_ERR_RANGE; break; }
        const double *R = R_all + (size_t)op * root_matrix_count;
        rc = group_action(action_context, op, n_det, n_roots, input, transformed);
        if (rc != AIM_OK) break;
        for (int32_t out_root = 0; out_root < n_roots; ++out_root)
            for (int32_t in_root = 0; in_root < n_roots; ++in_root) {
                const double coefficient = R[(size_t)out_root * (size_t)n_roots + (size_t)in_root];
                const double *source = transformed + (size_t)in_root * (size_t)n_det;
                double *destination = output + (size_t)out_root * (size_t)n_det;
                for (int32_t k = 0; k < n_det; ++k) destination[k] += coefficient * source[k];
            }
    }
    if (rc == AIM_OK) {
        const double inv = 1.0 / (double)n_selected;
        for (size_t i = 0u; i < count; ++i) output[i] *= inv;
        if (!aim_gasscf_ci_finite(count, output)) rc = AIM_ERR_PRECISION;
    }
    free(transformed);
    if (rc != AIM_OK) memset(output, 0, count * sizeof(double));
    return rc;
}

int32_t aim_gasscf_ci_equivariant_polar_retract(
    int32_t n_det,
    int32_t n_roots,
    int32_t n_ops,
    const int32_t *selected_ops,
    int32_t n_selected,
    const double *R_all,
    aim_gasscf_ci_group_action_fn group_action,
    void *action_context,
    const double *candidate,
    double tolerance,
    double *retracted,
    double *max_defect_out)
{
    size_t count = 0u, matrix_count = 0u;
    if (max_defect_out) *max_defect_out = 0.0;
    if (!aim_gasscf_ci_count(n_det, n_roots, &count) ||
        !aim_gasscf_ci_matrix_count(n_roots, &matrix_count) || n_ops < 1 ||
        !selected_ops || n_selected < 1 || n_selected > n_ops || !R_all || !group_action ||
        !candidate || !retracted || candidate == retracted || !max_defect_out ||
        !(tolerance > 0.0) || !isfinite(tolerance)) return AIM_ERR_ARG;
    double *equivariant = (double *)calloc(count, sizeof(double));
    double *gram = (double *)calloc(matrix_count, sizeof(double));
    double *eigenvalues = (double *)calloc((size_t)n_roots, sizeof(double));
    double *eigenvectors = (double *)calloc(matrix_count, sizeof(double));
    double *invsqrt = (double *)calloc(matrix_count, sizeof(double));
    if (!equivariant || !gram || !eigenvalues || !eigenvectors || !invsqrt) {
        free(equivariant); free(gram); free(eigenvalues); free(eigenvectors); free(invsqrt);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_gasscf_ci_intertwiner_project(n_det, n_roots, n_ops,
        selected_ops, n_selected, R_all, group_action, action_context, candidate, equivariant);
    if (rc == AIM_OK) for (int32_t i = 0; i < n_roots; ++i)
        for (int32_t j = 0; j < n_roots; ++j)
            gram[(size_t)i * (size_t)n_roots + (size_t)j] = aim_gasscf_ci_dot(n_det,
                equivariant + (size_t)i * (size_t)n_det,
                equivariant + (size_t)j * (size_t)n_det);
    if (rc == AIM_OK) rc = aim_dsyev(n_roots, gram, eigenvalues, eigenvectors);
    if (rc == AIM_OK) {
        double largest = 0.0;
        for (int32_t i = 0; i < n_roots; ++i) largest = fmax(largest, eigenvalues[i]);
        if (!isfinite(largest) || !(largest > 0.0)) rc = AIM_ERR_PRECISION;
        for (int32_t i = 0; i < n_roots && rc == AIM_OK; ++i)
            if (!isfinite(eigenvalues[i]) || !(eigenvalues[i] > tolerance * largest)) rc = AIM_ERR_CONVERGE;
    }
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < n_roots; ++i) for (int32_t j = 0; j < n_roots; ++j) {
            double value = 0.0;
            for (int32_t k = 0; k < n_roots; ++k)
                value += eigenvectors[(size_t)i * (size_t)n_roots + (size_t)k] *
                         (1.0 / sqrt(eigenvalues[k])) *
                         eigenvectors[(size_t)j * (size_t)n_roots + (size_t)k];
            invsqrt[(size_t)i * (size_t)n_roots + (size_t)j] = value;
        }
        memset(retracted, 0, count * sizeof(double));
        for (int32_t out_root = 0; out_root < n_roots; ++out_root)
            for (int32_t in_root = 0; in_root < n_roots; ++in_root) {
                const double coefficient = invsqrt[(size_t)in_root * (size_t)n_roots + (size_t)out_root];
                const double *source = equivariant + (size_t)in_root * (size_t)n_det;
                double *destination = retracted + (size_t)out_root * (size_t)n_det;
                for (int32_t k = 0; k < n_det; ++k) destination[k] += coefficient * source[k];
            }
        for (int32_t i = 0; i < n_roots; ++i) for (int32_t j = 0; j < n_roots; ++j) {
            double value = aim_gasscf_ci_dot(n_det,
                retracted + (size_t)i * (size_t)n_det,
                retracted + (size_t)j * (size_t)n_det);
            *max_defect_out = fmax(*max_defect_out, fabs(value - (i == j ? 1.0 : 0.0)));
        }
        double *transformed = (double *)calloc(count, sizeof(double));
        if (!transformed) rc = AIM_ERR_NOMEM;
        for (int32_t q = 0; q < n_selected && rc == AIM_OK; ++q) {
            const int32_t op = selected_ops[q];
            if (op < 0 || op >= n_ops) { rc = AIM_ERR_RANGE; break; }
            rc = group_action(action_context, op, n_det, n_roots, retracted, transformed);
            if (rc != AIM_OK) break;
            const double *R = R_all + (size_t)op * matrix_count;
            for (int32_t j = 0; j < n_roots; ++j) for (int32_t k = 0; k < n_det; ++k) {
                double represented = 0.0;
                for (int32_t i = 0; i < n_roots; ++i)
                    represented += retracted[(size_t)i * (size_t)n_det + (size_t)k] *
                                   R[(size_t)i * (size_t)n_roots + (size_t)j];
                *max_defect_out = fmax(*max_defect_out,
                    fabs(transformed[(size_t)j * (size_t)n_det + (size_t)k] - represented));
            }
        }
        free(transformed);
        if (rc == AIM_OK && *max_defect_out > tolerance)
            rc = AIM_ERR_PRECISION;
    }
    if (rc != AIM_OK) memset(retracted, 0, count * sizeof(double));
    free(equivariant); free(gram); free(eigenvalues); free(eigenvectors); free(invsqrt);
    return rc;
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
