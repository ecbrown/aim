/*
 * aim_gasscf_ci_manifold.c — Exact multi-root CI manifold derivatives
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_ci_manifold.h"

#include <float.h>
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

/* The orthonormal basis of the range of a symmetric projector P of rank r, by the pivoted Cholesky factorization P = L L^t:
 * the columns of L are orthonormal and span the range (L^t L = I because P^2 = P and L has full column rank), and the
 * factorization needs the diagonal of P (known from the trace pass) and r of its columns, one per pivot. The pivot is the largest
 * remaining diagonal element, never below (r - k) / n (the remaining trace is r - k), so a column is normalized by at least
 * sqrt(1 / n) and the noise of a projector that is symmetric only to 1e-9 is not amplified. The Gram-Schmidt of the columns in
 * index order that the caller tries first divides a column by its norm, and a column whose norm is at the noise of the
 * projector (a coordinate that belongs to the range by 1e-9) becomes a spurious basis vector: the (r+1)-th, refused. */
static int32_t aim_gasscf_basis_pivoted_cholesky(
    int32_t n_ambient, aim_gas_ci_batch_op_fn projector, void *projector_context,
    const double *diagonal, int32_t rank, double *vectors)
{
    const size_t n = (size_t)n_ambient;
    double *storage = (double *)calloc(3u * n, sizeof(double));
    if (!storage) return AIM_ERR_NOMEM;
    double *remaining = storage, *unit = storage + n, *column = storage + 2u * n;
    memcpy(remaining, diagonal, n * sizeof(double));
    int32_t rc = AIM_OK;
    for (int32_t k = 0; k < rank && rc == AIM_OK; ++k) {
        size_t pivot = 0u;
        for (size_t i = 1u; i < n; ++i) if (remaining[i] > remaining[pivot]) pivot = i;
        const double largest = remaining[pivot];
        if (!isfinite(largest) || !(largest > 0.1 * (double)(rank - k) / (double)n_ambient)) { rc = AIM_ERR_PRECISION; break; }
        memset(unit, 0, n * sizeof(double));
        unit[pivot] = 1.0;
        rc = aim_gasscf_basis_apply(n_ambient, projector, projector_context, unit, column);
        if (rc != AIM_OK) break;
        double *next = vectors + (size_t)k * n;
        for (int32_t pass = 0; pass < 2; ++pass) for (int32_t q = 0; q < k; ++q) {
            const double *previous = vectors + (size_t)q * n;
            const double coefficient = pass == 0 ? previous[pivot] : aim_gasscf_ci_dot(n_ambient, previous, column);
            for (size_t i = 0u; i < n; ++i) column[i] -= coefficient * previous[i];
        }
        const double norm2 = aim_gasscf_ci_dot(n_ambient, column, column);
        if (!isfinite(norm2) || !(norm2 > 0.1 * largest)) { rc = AIM_ERR_PRECISION; break; }
        const double inverse = 1.0 / sqrt(norm2);
        for (size_t i = 0u; i < n; ++i) {
            next[i] = column[i] * inverse;
            remaining[i] -= next[i] * next[i];
        }
        remaining[pivot] = 0.0;
    }
    free(storage);
    return rc;
}

int32_t aim_gasscf_apply_at_unit_scale(
    int32_t n, double *vector, aim_gasscf_inplace_fn operation, void *context)
{
    if (n < 0 || (n > 0 && !vector) || !operation) return AIM_ERR_ARG;
    long double norm2 = 0.0L;
    for (int32_t i = 0; i < n; ++i) norm2 += (long double)vector[i] * (long double)vector[i];
    const double norm = (double)sqrtl(norm2);
    int exponent = 0;
    if (isfinite(norm) && norm > 1.0) (void)frexp(norm, &exponent); /* norm = f 2^exponent, 0.5 <= f < 1 */
    if (exponent > 0) for (int32_t i = 0; i < n; ++i) vector[i] = ldexp(vector[i], -exponent);
    const int32_t rc = operation(context, n, vector);
    if (exponent > 0) for (int32_t i = 0; i < n; ++i) vector[i] = ldexp(vector[i], exponent);
    return rc;
}

static int32_t aim_gasscf_basis_pivoted_cholesky_dense(
    int32_t n_ambient, const double *P_mat,
    const double *diagonal, int32_t rank, double *vectors)
{
    const size_t n = (size_t)n_ambient;
    double *storage = (double *)calloc(2u * n, sizeof(double));
    if (!storage) return AIM_ERR_NOMEM;
    double *remaining = storage, *column = storage + n;
    memcpy(remaining, diagonal, n * sizeof(double));
    int32_t rc = AIM_OK;
    for (int32_t k = 0; k < rank && rc == AIM_OK; ++k) {
        size_t pivot = 0u;
        for (size_t i = 1u; i < n; ++i) if (remaining[i] > remaining[pivot]) pivot = i;
        const double largest = remaining[pivot];
        if (!isfinite(largest) || !(largest > 0.1 * (double)(rank - k) / (double)n_ambient)) { rc = AIM_ERR_PRECISION; break; }
        memcpy(column, P_mat + pivot * n, n * sizeof(double));
        double *next = vectors + (size_t)k * n;
        for (int32_t pass = 0; pass < 2; ++pass) for (int32_t q = 0; q < k; ++q) {
            const double *previous = vectors + (size_t)q * n;
            double coefficient = 0.0;
            if (pass == 0) {
                coefficient = previous[pivot];
            } else {
                for (size_t i = 0u; i < n; ++i) coefficient += previous[i] * column[i];
            }
            for (size_t i = 0u; i < n; ++i) column[i] -= coefficient * previous[i];
        }
        double norm2 = 0.0;
        for (size_t i = 0u; i < n; ++i) norm2 += column[i] * column[i];
        if (!isfinite(norm2) || !(norm2 > 0.1 * largest)) { rc = AIM_ERR_PRECISION; break; }
        const double inverse = 1.0 / sqrt(norm2);
        for (size_t i = 0u; i < n; ++i) {
            next[i] = column[i] * inverse;
            remaining[i] -= next[i] * next[i];
        }
        remaining[pivot] = 0.0;
    }
    free(storage);
    return rc;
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
    const double check_tolerance = fmax(1e-13, 20.0 * tolerance);
    const double basis_tolerance = fmax(1e-13, 4.0 * tolerance);
    if (n_ambient <= 2048) {
        const size_t n2 = n * n;
        const int32_t batch_cap = n_ambient < 64 ? n_ambient : 64;
        double *P_mat = (double *)calloc(n2, sizeof(double));
        double *P2 = (double *)calloc(n2, sizeof(double));
        double *eye = (double *)calloc((size_t)batch_cap * n, sizeof(double));
        double *diagonal = (double *)calloc(n, sizeof(double));
        if (!P_mat || !P2 || !eye || !diagonal) {
            free(P_mat); free(P2); free(eye); free(diagonal);
            return AIM_ERR_NOMEM;
        }
        int32_t rc = AIM_OK;
        int32_t active_batch_cap = batch_cap;
        for (int32_t i0 = 0; i0 < n_ambient && rc == AIM_OK; ) {
            const int32_t nb = (n_ambient - i0 < active_batch_cap) ? (n_ambient - i0) : active_batch_cap;
            if (!projector) {
                for (int32_t b = 0; b < nb; ++b) P_mat[(size_t)(i0 + b) * n + (size_t)(i0 + b)] = 1.0;
                i0 += nb;
            } else {
                memset(eye, 0, (size_t)nb * n * sizeof(double));
                for (int32_t b = 0; b < nb; ++b) eye[(size_t)b * n + (size_t)(i0 + b)] = 1.0;
                rc = projector(projector_context, n_ambient, nb, eye, P_mat + (size_t)i0 * n);
                if (rc == AIM_ERR_ARG && i0 == 0 && nb > 1) {
                    active_batch_cap = 1;
                    rc = AIM_OK;
                    continue;
                }
                if (rc == AIM_OK) i0 += nb;
            }
        }
        free(eye);
        long double trace = 0.0L;
        double identity_defect = 0.0;
        for (size_t i = 0u; i < n && rc == AIM_OK; ++i) {
            const double *row = P_mat + i * n;
            for (size_t k = 0u; k < n; ++k) {
                if (!isfinite(row[k])) { rc = AIM_ERR_PRECISION; break; }
                identity_defect = fmax(identity_defect, fabs(row[k] - (i == k ? 1.0 : 0.0)));
            }
            trace += (long double)row[i];
            diagonal[i] = row[i];
        }
        if (rc == AIM_OK)
            rc = aim_dgemm(0, 0, n_ambient, n_ambient, n_ambient, 1.0, P_mat, P_mat, 0.0, P2);
        double idempotence_defect = 0.0;
        for (size_t idx = 0u; idx < n2 && rc == AIM_OK; ++idx) {
            if (!isfinite(P2[idx])) { rc = AIM_ERR_PRECISION; break; }
            idempotence_defect = fmax(idempotence_defect, fabs(P2[idx] - P_mat[idx]));
        }
        if (rc == AIM_OK && idempotence_defect > check_tolerance) rc = AIM_ERR_PRECISION;
        if (rc != AIM_OK) { free(P_mat); free(P2); free(diagonal); return rc; }
        const double trace_value = (double)trace;
        const double rounded_trace = floor(trace_value + 0.5);
        const double trace_defect = fabs(trace_value - rounded_trace);
        if (!isfinite(trace_value) || rounded_trace < 0.0 || rounded_trace > (double)n_ambient ||
            trace_defect > check_tolerance * fmax(1.0, (double)n_ambient)) {
            free(P_mat); free(P2); free(diagonal);
            return AIM_ERR_PRECISION;
        }
        const int32_t rank = (int32_t)rounded_trace;
        if (rank_out) *rank_out = rank;
        if (maximum_rank > 0 && rank > maximum_rank) {
            free(P_mat); free(P2); free(diagonal);
            return AIM_ERR_CONVERGE;
        }
        aim_gasscf_projected_basis *basis = (aim_gasscf_projected_basis *)calloc(1u, sizeof(*basis));
        if (!basis) { free(P_mat); free(P2); free(diagonal); return AIM_ERR_NOMEM; }
        basis->n_ambient = n_ambient;
        basis->rank = rank;
        basis->idempotence_defect = idempotence_defect;
        basis->trace_defect = trace_defect;
        if (identity_defect <= check_tolerance && rank == n_ambient) {
            basis->identity = 1;
            free(P_mat); free(P2); free(diagonal);
            *basis_out = basis;
            return AIM_OK;
        }
        double *col = NULL;
        if (rank > 0) {
            basis->vectors = (double *)calloc((size_t)rank * n, sizeof(double));
            col = (double *)calloc(n, sizeof(double));
            if (!basis->vectors || !col) {
                free(P_mat); free(P2); free(diagonal); free(col);
                aim_gasscf_projected_basis_destroy(basis);
                return AIM_ERR_NOMEM;
            }
        }
        int32_t found = 0;
        int count_failed = 0;
        for (size_t i = 0u; i < n && rc == AIM_OK && rank > 0; ++i) {
            memcpy(col, P_mat + i * n, n * sizeof(double));
            for (int32_t pass = 0; pass < 2; ++pass) for (int32_t q = 0; q < found; ++q) {
                const double *previous = basis->vectors + (size_t)q * n;
                double overlap = 0.0;
                for (size_t k = 0u; k < n; ++k) overlap += previous[k] * col[k];
                for (size_t k = 0u; k < n; ++k) col[k] -= overlap * previous[k];
            }
            double norm2 = 0.0;
            for (size_t k = 0u; k < n; ++k) norm2 += col[k] * col[k];
            if (!isfinite(norm2) || norm2 < -check_tolerance) { rc = AIM_ERR_PRECISION; break; }
            const double norm = sqrt(fmax(0.0, norm2));
            if (norm <= basis_tolerance) continue;
            if (found >= rank) { count_failed = 1; rc = AIM_ERR_PRECISION; break; }
            double *next = basis->vectors + (size_t)found * n;
            const double inv = 1.0 / norm;
            for (size_t k = 0u; k < n; ++k) next[k] = col[k] * inv;
            ++found;
        }
        free(col);
        if (rc == AIM_OK && found != rank) { count_failed = 1; rc = AIM_ERR_PRECISION; }
        if (rc == AIM_ERR_PRECISION && count_failed && rank > 0) {
            memset(basis->vectors, 0, (size_t)rank * n * sizeof(double));
            rc = aim_gasscf_basis_pivoted_cholesky_dense(n_ambient, P_mat, diagonal, rank, basis->vectors);
            if (rc == AIM_OK) found = rank;
        }
        double orthogonality_defect = 0.0;
        double completeness_defect = 0.0;
        if (rc == AIM_OK && found > 0) {
            double *G_q = (double *)calloc((size_t)found * (size_t)found, sizeof(double));
            double *QP = (double *)calloc((size_t)found * n, sizeof(double));
            if (!G_q || !QP) { free(G_q); free(QP); rc = AIM_ERR_NOMEM; }
            if (rc == AIM_OK)
                rc = aim_dgemm(0, 1, found, found, n_ambient, 1.0, basis->vectors, basis->vectors, 0.0, G_q);
            for (int32_t i = 0; i < found && rc == AIM_OK; ++i)
                for (int32_t j = 0; j <= i; ++j)
                    orthogonality_defect = fmax(orthogonality_defect,
                        fabs(G_q[(size_t)i * (size_t)found + (size_t)j] - (i == j ? 1.0 : 0.0)));
            if (rc == AIM_OK)
                rc = aim_dgemm(0, 0, found, n_ambient, n_ambient, 1.0, basis->vectors, P_mat, 0.0, QP);
            for (size_t idx = 0u; idx < (size_t)found * n && rc == AIM_OK; ++idx) {
                if (!isfinite(QP[idx]) || fabs(QP[idx] - basis->vectors[idx]) > check_tolerance) {
                    rc = AIM_ERR_PRECISION;
                    break;
                }
            }
            if (rc == AIM_OK)
                rc = aim_dgemm(1, 0, n_ambient, n_ambient, found, 1.0, basis->vectors, basis->vectors, 0.0, P2);
            free(G_q); free(QP);
        } else if (rc == AIM_OK) {
            memset(P2, 0, n2 * sizeof(double));
        }
        for (size_t idx = 0u; idx < n2 && rc == AIM_OK; ++idx)
            completeness_defect = fmax(completeness_defect, fabs(P_mat[idx] - P2[idx]));
        free(P_mat); free(P2); free(diagonal);
        if (rc == AIM_OK && (orthogonality_defect > check_tolerance || completeness_defect > check_tolerance))
            rc = AIM_ERR_PRECISION;
        if (rc != AIM_OK) { aim_gasscf_projected_basis_destroy(basis); return rc; }
        basis->orthogonality_defect = orthogonality_defect;
        basis->completeness_defect = completeness_defect;
        *basis_out = basis;
        return AIM_OK;
    }
    if (n > SIZE_MAX / (4u * sizeof(double))) return AIM_ERR_RANGE;
    double *storage = (double *)calloc(4u * n, sizeof(double));
    if (!storage) return AIM_ERR_NOMEM;
    double *unit = storage;
    double *projected = storage + n;
    double *twice = storage + 2u * n;
    double *diagonal = storage + 3u * n;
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
        diagonal[i] = projected[i];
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
    int count_failed = 0;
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
        if (found >= rank) { count_failed = 1; rc = AIM_ERR_PRECISION; break; }
        double *next = basis->vectors + (size_t)found * n;
        for (size_t k = 0u; k < n; ++k) next[k] = projected[k] / norm;
        ++found;
    }
    if (rc == AIM_OK && found != rank) { count_failed = 1; rc = AIM_ERR_PRECISION; }
    if (rc == AIM_ERR_PRECISION && count_failed) {
        /* the columns held more directions than the trace counts: columns at the noise of the projector were taken for basis
         * vectors. The projector is idempotent to the check tolerance (the first pass), so its range has the dimension that its
         * trace says; the pivoted Cholesky finds that range from the large columns first. The checks below judge the result. */
        memset(basis->vectors, 0, (size_t)rank * n * sizeof(double));
        rc = aim_gasscf_basis_pivoted_cholesky(n_ambient, projector, projector_context, diagonal, rank, basis->vectors);
        if (rc == AIM_OK) found = rank;
    }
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
            const double overlap = vector[i];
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
    return aim_dgemm(0, 0, n_vec, basis->n_ambient, basis->rank, 1.0, reduced, basis->vectors, 0.0, ambient);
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
    return aim_dgemm(0, 1, n_vec, basis->rank, basis->n_ambient, 1.0, ambient, basis->vectors, 0.0, reduced);
}

int32_t aim_gasscf_projected_basis_restrict_diagonal(
    const aim_gasscf_projected_basis *basis,
    const double *ambient_diagonal,
    double *reduced_diagonal)
{
    if (!basis || !ambient_diagonal || !reduced_diagonal) return AIM_ERR_ARG;
    const size_t nr = (size_t)basis->rank, na = (size_t)basis->n_ambient;
    if (nr == 0u) return AIM_ERR_UNSUPPORTED;
    if (basis->identity) {
        if (reduced_diagonal != ambient_diagonal)
            memcpy(reduced_diagonal, ambient_diagonal, na * sizeof(double));
        return AIM_OK;
    }
    for (size_t q = 0u; q < nr; ++q) {
        const double *vq = basis->vectors + q * na;
        double sum = 0.0;
        for (size_t i = 0u; i < na; ++i) sum += (vq[i] * vq[i]) * ambient_diagonal[i];
        reduced_diagonal[q] = sum;
    }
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

int32_t aim_gasscf_projected_rank_count(
    int32_t n_ambient,
    aim_gas_ci_batch_op_fn projector,
    void *projector_context,
    double tolerance,
    int32_t *rank_out)
{
    if (rank_out) *rank_out = -1;
    if (!rank_out || n_ambient <= 0 || !(tolerance > 0.0) || !isfinite(tolerance)) return AIM_ERR_ARG;
    const size_t n = (size_t)n_ambient;
    if (n > SIZE_MAX / (2u * sizeof(double))) return AIM_ERR_RANGE;
    const double check_tolerance = fmax(1e-13, 20.0 * tolerance);
    double *storage = (double *)calloc(2u * n, sizeof(double));
    if (!storage) return AIM_ERR_NOMEM;
    double *unit = storage;
    double *projected = storage + n;
    long double trace = 0.0L;
    int32_t rc = AIM_OK;
    for (int32_t i = 0; i < n_ambient && rc == AIM_OK; ++i) {
        unit[i] = 1.0;
        rc = aim_gasscf_basis_apply(n_ambient, projector, projector_context, unit, projected);
        unit[i] = 0.0;
        if (rc != AIM_OK) break;
        if (!isfinite(projected[i])) { rc = AIM_ERR_PRECISION; break; }
        trace += (long double)projected[i];
    }
    free(storage);
    if (rc != AIM_OK) return rc;
    const double trace_value = (double)trace;
    const double rounded_trace = floor(trace_value + 0.5);
    if (!isfinite(trace_value) || rounded_trace < 0.0 || rounded_trace > (double)n_ambient ||
        fabs(trace_value - rounded_trace) > check_tolerance * fmax(1.0, (double)n_ambient)) return AIM_ERR_PRECISION;
    *rank_out = (int32_t)rounded_trace;
    return AIM_OK;
}

/* The rank at which the scratch of the certificate was estimated, and refused, before the rank bound was raised to 1024: a size of the
 * ambient space whose scratch does not fit at this rank is refused up front, and one that fits is certified up to the rank that its
 * scratch permits. */
enum { AIM_GASSCF_CERTIFICATE_SCRATCH_FLOOR_RANK = 512 };

static int32_t aim_gasscf_projected_hessian_workspace_bound(
    int32_t n_ambient, int32_t maximum_rank, size_t *bytes_out)
{
    if (bytes_out) *bytes_out = 0u;
    if (!bytes_out || n_ambient <= 0 || maximum_rank < 1) return AIM_ERR_ARG;
    const size_t n = (size_t)n_ambient;
    const size_t r = n < (size_t)maximum_rank ? n : (size_t)maximum_rank;
    if (r != 0u && n > SIZE_MAX / r) return AIM_ERR_RANGE;
    if (r != 0u && r > SIZE_MAX / r) return AIM_ERR_RANGE;
    const size_t basis_doubles = r * n;
    const size_t r2 = r * r;
    if (r2 > SIZE_MAX / 4u || n > SIZE_MAX / 6u || r > SIZE_MAX / 4u) return AIM_ERR_RANGE;
    const size_t dense_doubles = 4u * r2;
    const size_t six_n = 6u * n;
    const size_t four_r = 4u * r;
    if (six_n > SIZE_MAX - four_r) return AIM_ERR_RANGE;
    const size_t vector_doubles = six_n + four_r;
    if (basis_doubles > SIZE_MAX - dense_doubles ||
        basis_doubles + dense_doubles > SIZE_MAX - vector_doubles) return AIM_ERR_RANGE;
    const size_t total_doubles = basis_doubles + dense_doubles + vector_doubles;
    if (total_doubles > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    *bytes_out = total_doubles * sizeof(double);
    return AIM_OK;
}

int32_t aim_gasscf_projected_hessian_certify_minimum(
    int32_t n_ambient,
    aim_gas_ci_batch_op_fn projector,
    void *projector_context,
    aim_newton_hvp_fn hessian_vector,
    void *hessian_context,
    double projector_tolerance,
    int32_t maximum_rank,
    size_t maximum_workspace_bytes,
    double symmetry_relative_tolerance,
    double negative_relative_tolerance,
    aim_gasscf_projected_hessian_report *report_out)
{
    if (report_out) {
        memset(report_out, 0, sizeof(*report_out));
        report_out->rank = -1;
        report_out->minimum_eigenvalue = NAN;
        report_out->maximum_eigenvalue = NAN;
        report_out->symmetry_scale = 1.0;
    }
    if (!report_out || n_ambient <= 0 || !hessian_vector || maximum_rank < 1 ||
        maximum_workspace_bytes == 0u || !(projector_tolerance > 0.0) || !isfinite(projector_tolerance) ||
        !(symmetry_relative_tolerance > 0.0) || !isfinite(symmetry_relative_tolerance) ||
        !(negative_relative_tolerance >= 0.0) || !isfinite(negative_relative_tolerance)) return AIM_ERR_ARG;

    /* The scratch is a function of the rank, which is known only after the projector has been counted, and the count costs one
     * application of the projector per coordinate: a size of the ambient space that cannot fit even the range that was
     * supported before the bound was raised is refused before any application (the estimate at that rank, as it has always been
     * reported). The rank that is then allowed is the largest one whose scratch fits: a case that fitted at the old bound still
     * fits, at any size of the ambient space, and the new range is available where the scratch permits it. */
    const int32_t floor_rank = maximum_rank < AIM_GASSCF_CERTIFICATE_SCRATCH_FLOOR_RANK
        ? maximum_rank : AIM_GASSCF_CERTIFICATE_SCRATCH_FLOOR_RANK;
    int32_t rc = aim_gasscf_projected_hessian_workspace_bound(
        n_ambient, floor_rank, &report_out->workspace_bytes);
    if (rc != AIM_OK) {
        report_out->failure_stage = "dense projected-Hessian workspace size";
        return rc;
    }
    if (report_out->workspace_bytes > maximum_workspace_bytes) {
        report_out->failure_stage = "dense projected-Hessian workspace bound";
        return AIM_ERR_CONVERGE;
    }
    int32_t allowed_rank = maximum_rank < n_ambient ? maximum_rank : n_ambient;
    for (; allowed_rank > floor_rank; --allowed_rank) {
        size_t bytes = 0u;
        if (aim_gasscf_projected_hessian_workspace_bound(n_ambient, allowed_rank, &bytes) == AIM_OK &&
            bytes <= maximum_workspace_bytes) break;
    }

    aim_gasscf_projected_basis *tangent = NULL;
    rc = aim_gasscf_projected_basis_create_bounded(n_ambient, projector, projector_context,
        projector_tolerance, allowed_rank, &tangent, &report_out->rank);
    if (rc != AIM_OK) {
        if (rc == AIM_ERR_CONVERGE && report_out->rank > maximum_rank) {
            report_out->failure_stage = "projected tangent rank exceeds dense certificate bound";
        } else if (rc == AIM_ERR_CONVERGE && report_out->rank > allowed_rank) {
            /* the rank is within the bound, and its scratch is not within the limit */
            size_t bytes = 0u;
            if (aim_gasscf_projected_hessian_workspace_bound(n_ambient, report_out->rank, &bytes) == AIM_OK)
                report_out->workspace_bytes = bytes;
            report_out->failure_stage = "dense projected-Hessian workspace bound";
        } else {
            /* the projector or the basis construction failed (a non-converged eigensolve in the projector is also AIM_ERR_CONVERGE) */
            report_out->failure_stage = "projected tangent basis construction";
        }
        return rc;
    }
    if (report_out->rank > floor_rank) {
        size_t bytes = 0u;
        if (aim_gasscf_projected_hessian_workspace_bound(n_ambient, report_out->rank, &bytes) == AIM_OK)
            report_out->workspace_bytes = bytes;
    }
    const int32_t rank = report_out->rank;
    if (rank == 0) {
        aim_gasscf_projected_basis_destroy(tangent);
        return AIM_OK;
    }
    if ((size_t)rank > SIZE_MAX / (size_t)rank) {
        report_out->failure_stage = "projected-Hessian matrix size";
        aim_gasscf_projected_basis_destroy(tangent);
        return AIM_ERR_RANGE;
    }
    const size_t n2 = (size_t)rank * (size_t)rank;
    if (n2 > SIZE_MAX / sizeof(double)) {
        report_out->failure_stage = "projected-Hessian matrix size";
        aim_gasscf_projected_basis_destroy(tangent);
        return AIM_ERR_RANGE;
    }
    double *matrix = (double *)calloc(n2, sizeof(double));
    double *eigenvalues = (double *)calloc((size_t)rank, sizeof(double));
    double *basis_vector = (double *)calloc((size_t)rank, sizeof(double));
    double *reduced = (double *)calloc((size_t)n_ambient, sizeof(double));
    double *column_reduced = (double *)calloc((size_t)n_ambient, sizeof(double));
    double *column = (double *)calloc((size_t)rank, sizeof(double));
    if (!matrix || !eigenvalues || !basis_vector || !reduced || !column_reduced || !column) {
        free(matrix); free(eigenvalues); free(basis_vector); free(reduced); free(column_reduced); free(column);
        report_out->failure_stage = "projected-Hessian storage";
        aim_gasscf_projected_basis_destroy(tangent);
        return AIM_ERR_NOMEM;
    }
    for (int32_t j = 0; j < rank && rc == AIM_OK; ++j) {
        memset(basis_vector, 0, (size_t)rank * sizeof(double));
        basis_vector[j] = 1.0;
        rc = aim_gasscf_projected_basis_lift(tangent, 1, basis_vector, reduced);
        if (rc == AIM_OK) {
            memset(column_reduced, 0, (size_t)n_ambient * sizeof(double));
            ++report_out->hvp_applications;
            rc = hessian_vector(hessian_context, n_ambient, reduced, column_reduced);
        }
        if (rc == AIM_OK) rc = aim_gasscf_projected_basis_restrict(tangent, 1, column_reduced, column);
        if (rc == AIM_OK) for (int32_t i = 0; i < rank; ++i) {
            if (!isfinite(column[i])) { rc = AIM_ERR_PRECISION; break; }
            matrix[(size_t)i * (size_t)rank + (size_t)j] = column[i];
        }
        if (rc != AIM_OK) report_out->failure_stage = "exact projected Hessian-vector product";
    }
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < rank && rc == AIM_OK; ++i) for (int32_t j = i + 1; j < rank; ++j) {
            const double a = matrix[(size_t)i * (size_t)rank + (size_t)j];
            const double b = matrix[(size_t)j * (size_t)rank + (size_t)i];
            if (!isfinite(a) || !isfinite(b)) { rc = AIM_ERR_PRECISION; break; }
            report_out->symmetry_scale = fmax(report_out->symmetry_scale, fmax(fabs(a), fabs(b)));
            report_out->symmetry_defect = fmax(report_out->symmetry_defect, fabs(a - b));
        }
        if (rc == AIM_OK && report_out->symmetry_defect >
            symmetry_relative_tolerance * report_out->symmetry_scale) {
            rc = AIM_ERR_PRECISION;
            report_out->failure_stage = "projected joint Hessian symmetry certificate";
        }
    }
    if (rc == AIM_OK) {
        rc = aim_dsyev(rank, matrix, eigenvalues, NULL);
        if (rc != AIM_OK) report_out->failure_stage = "projected joint Hessian eigensolve";
    }
    if (rc == AIM_OK) {
        report_out->minimum_eigenvalue = eigenvalues[0];
        report_out->maximum_eigenvalue = eigenvalues[rank - 1];
        if (eigenvalues[0] < -negative_relative_tolerance *
            fmax(1.0, fabs(eigenvalues[rank - 1]))) {
            rc = AIM_ERR_CONVERGE;
            report_out->failure_stage = "negative projected joint-Hessian eigenvalue";
        }
    }
    free(matrix); free(eigenvalues); free(basis_vector); free(reduced); free(column_reduced); free(column);
    aim_gasscf_projected_basis_destroy(tangent);
    return rc;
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

AIM_INTERNAL double aim_gasscf_ci_dot(int32_t n, const double *a, const double *b)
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

static double aim_gasscf_ci_batch_dot(
    int32_t n_det, int32_t n_positive, int32_t n_zero,
    const double *a, const double *b)
{
    long double sum = 0.0L;
    for (int32_t r = 0; r < n_positive; ++r)
        sum += (long double)aim_gasscf_ci_dot(n_det,
            a + (size_t)r * (size_t)n_det, b + (size_t)r * (size_t)n_det);
    const size_t positive_count = (size_t)n_det * (size_t)n_positive;
    for (int32_t r = 0; r < n_zero; ++r)
        sum += (long double)aim_gasscf_ci_dot(n_det,
            a + positive_count + (size_t)r * (size_t)n_det,
            b + positive_count + (size_t)r * (size_t)n_det);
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
        const double overlap = aim_gasscf_ci_dot(n_det,
            roots + (size_t)i * (size_t)n_det,
            roots + (size_t)j * (size_t)n_det);
        if (!isfinite(overlap)) return AIM_ERR_PRECISION;
        root_gram_defect = fmax(root_gram_defect, fabs(overlap - expected));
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
        for (int32_t i = 0; i < n_roots && rc == AIM_OK; ++i)
            for (int32_t j = 0; j < n_roots; ++j) {
                const double value = aim_gasscf_ci_dot(n_det,
                    roots + (size_t)i * (size_t)n_det,
                    transformed + (size_t)j * (size_t)n_det);
                if (!isfinite(value)) { rc = AIM_ERR_PRECISION; break; }
                R[(size_t)i * (size_t)n_roots + (size_t)j] = value;
            }
        if (rc != AIM_OK) break;
        for (int32_t j = 0; j < n_roots && rc == AIM_OK; ++j)
            for (int32_t k = 0; k < n_det; ++k) {
                double represented = 0.0;
                for (int32_t i = 0; i < n_roots; ++i)
                    represented += roots[(size_t)i * (size_t)n_det + (size_t)k] *
                                   R[(size_t)i * (size_t)n_roots + (size_t)j];
                if (!isfinite(represented)) { rc = AIM_ERR_PRECISION; break; }
                closure_defect = fmax(closure_defect,
                    fabs(transformed[(size_t)j * (size_t)n_det + (size_t)k] - represented) / scale);
            }
        if (rc != AIM_OK) break;
        for (int32_t i = 0; i < n_roots && rc == AIM_OK; ++i)
            for (int32_t j = 0; j < n_roots; ++j) {
                double orthogonal = 0.0, weighted = 0.0;
                for (int32_t k = 0; k < n_roots; ++k) {
                    orthogonal += R[(size_t)k * (size_t)n_roots + (size_t)i] *
                                  R[(size_t)k * (size_t)n_roots + (size_t)j];
                    weighted += R[(size_t)i * (size_t)n_roots + (size_t)k] * weights[k] *
                                R[(size_t)j * (size_t)n_roots + (size_t)k];
                }
                if (!isfinite(orthogonal) || !isfinite(weighted)) { rc = AIM_ERR_PRECISION; break; }
                orthogonality_defect = fmax(orthogonality_defect,
                    fabs(orthogonal - (i == j ? 1.0 : 0.0)));
                weight_defect = fmax(weight_defect,
                    fabs(weighted - (i == j ? weights[i] : 0.0)));
            }
        if (rc != AIM_OK) break;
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
    if ((size_t)n_ops > SIZE_MAX / matrix_count ||
        (size_t)n_ops * matrix_count > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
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
    if (rc == AIM_OK) for (int32_t i = 0; i < n_roots && rc == AIM_OK; ++i)
        for (int32_t j = 0; j < n_roots; ++j) {
            const double value = aim_gasscf_ci_dot(n_det,
                equivariant + (size_t)i * (size_t)n_det,
                equivariant + (size_t)j * (size_t)n_det);
            if (!isfinite(value)) { rc = AIM_ERR_PRECISION; break; }
            gram[(size_t)i * (size_t)n_roots + (size_t)j] = value;
        }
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
        for (int32_t i = 0; i < n_roots && rc == AIM_OK; ++i)
            for (int32_t j = 0; j < n_roots; ++j) {
                double value = aim_gasscf_ci_dot(n_det,
                    retracted + (size_t)i * (size_t)n_det,
                    retracted + (size_t)j * (size_t)n_det);
                if (!isfinite(value)) { rc = AIM_ERR_PRECISION; break; }
                *max_defect_out = fmax(*max_defect_out, fabs(value - (i == j ? 1.0 : 0.0)));
            }
        double *transformed = rc == AIM_OK ? (double *)calloc(count, sizeof(double)) : NULL;
        if (rc == AIM_OK && !aim_gasscf_ci_finite(count, retracted)) rc = AIM_ERR_PRECISION;
        if (rc == AIM_OK && !transformed) rc = AIM_ERR_NOMEM;
        for (int32_t q = 0; q < n_selected && rc == AIM_OK; ++q) {
            const int32_t op = selected_ops[q];
            if (op < 0 || op >= n_ops) { rc = AIM_ERR_RANGE; break; }
            rc = group_action(action_context, op, n_det, n_roots, retracted, transformed);
            if (rc != AIM_OK) break;
            if (!aim_gasscf_ci_finite(count, transformed)) { rc = AIM_ERR_PRECISION; break; }
            const double *R = R_all + (size_t)op * matrix_count;
            for (int32_t j = 0; j < n_roots && rc == AIM_OK; ++j)
                for (int32_t k = 0; k < n_det; ++k) {
                    double represented = 0.0;
                    for (int32_t i = 0; i < n_roots; ++i) {
                    represented += retracted[(size_t)i * (size_t)n_det + (size_t)k] *
                                   R[(size_t)i * (size_t)n_roots + (size_t)j];
                        if (!isfinite(represented)) { rc = AIM_ERR_PRECISION; break; }
                    }
                    if (rc != AIM_OK) break;
                    *max_defect_out = fmax(*max_defect_out,
                        fabs(transformed[(size_t)j * (size_t)n_det + (size_t)k] - represented));
                }
            if (rc != AIM_OK) break;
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

/* ------------------------------------------------------------------------------------------------------------------------------
 * The cache of the Stiefel constraint normals (see aim_gasscf_stiefel_cache in the header).
 * ---------------------------------------------------------------------------------------------------------------------------- */
enum { AIM_GASSCF_STIEFEL_CACHE_ENTRIES = 2 };

typedef struct aim_gasscf_stiefel_entry {
    int valid;
    uint64_t stamp;
    int32_t n_det, n_positive, n_zero;
    size_t n_constraints, total_count;
    aim_gas_ci_batch_op_fn positive_project, zero_project;
    double *roots;        /* the positive roots, then the zero-weight roots */
    double *normals;      /* [n_constraints][total_count], the positive part of each normal first */
    double *eigenvalues;  /* [n_constraints] */
    double *eigenvectors; /* [n_constraints * n_constraints] */
} aim_gasscf_stiefel_entry;

struct aim_gasscf_stiefel_cache {
    aim_gasscf_stiefel_entry entry[AIM_GASSCF_STIEFEL_CACHE_ENTRIES];
    uint64_t clock;
    int verify; /* 0: off, 1: every hit is recomputed without the cache and compared, 2: the first 25 hits and every 100th */
    int64_t hits, misses, verified, mismatches;
};

/* whether this hit is to be checked (the hit has been counted) */
static int aim_gasscf_stiefel_cache_should_verify(const aim_gasscf_stiefel_cache *cache)
{
    if (cache->verify == 1) return 1;
    if (cache->verify == 2) return cache->hits <= 25 || cache->hits % 100 == 0;
    return 0;
}

static int aim_gasscf_stiefel_cache_default = 0;

void aim_gasscf_stiefel_cache_default_verify(int verify)
{
    aim_gasscf_stiefel_cache_default = verify == 1 ? 1 : (verify == 2 ? 2 : 0);
}

aim_gasscf_stiefel_cache *aim_gasscf_stiefel_cache_create(void)
{
    aim_gasscf_stiefel_cache *cache = (aim_gasscf_stiefel_cache *)calloc(1u, sizeof(*cache));
    if (!cache) return NULL;
    /* the test switch: "1" checks every hit (the family gate), "sample" the first 25 hits and every hundredth (a run of hours); a test
     * that has no environment to set gives the default with aim_gasscf_stiefel_cache_default_verify */
    const char *verify = getenv("AIM_TEST_GASSCF_STIEFEL_CACHE_VERIFY");
    if (verify && strcmp(verify, "1") == 0) cache->verify = 1;
    else if (verify && strcmp(verify, "sample") == 0) cache->verify = 2;
    else cache->verify = aim_gasscf_stiefel_cache_default;
    return cache;
}

static void aim_gasscf_stiefel_entry_free(aim_gasscf_stiefel_entry *entry)
{
    free(entry->roots); free(entry->normals); free(entry->eigenvalues); free(entry->eigenvectors);
    memset(entry, 0, sizeof(*entry));
}

void aim_gasscf_stiefel_cache_destroy(aim_gasscf_stiefel_cache *cache)
{
    if (!cache) return;
    for (int k = 0; k < AIM_GASSCF_STIEFEL_CACHE_ENTRIES; ++k) aim_gasscf_stiefel_entry_free(&cache->entry[k]);
    free(cache);
}

void aim_gasscf_stiefel_cache_set_verify(aim_gasscf_stiefel_cache *cache, int verify)
{
    if (cache) cache->verify = verify == 1 ? 1 : (verify == 2 ? 2 : 0);
}

void aim_gasscf_stiefel_cache_counters(
    const aim_gasscf_stiefel_cache *cache, int64_t *hits_out, int64_t *misses_out,
    int64_t *verified_out, int64_t *mismatches_out)
{
    if (hits_out) *hits_out = cache ? cache->hits : 0;
    if (misses_out) *misses_out = cache ? cache->misses : 0;
    if (verified_out) *verified_out = cache ? cache->verified : 0;
    if (mismatches_out) *mismatches_out = cache ? cache->mismatches : 0;
}

/* The entry of these roots and these projectors (bit for bit), or NULL. */
static aim_gasscf_stiefel_entry *aim_gasscf_stiefel_cache_find(
    aim_gasscf_stiefel_cache *cache, int32_t n_det, int32_t n_positive, int32_t n_zero,
    aim_gas_ci_batch_op_fn positive_project, aim_gas_ci_batch_op_fn zero_project,
    const double *positive_roots, const double *zero_roots, size_t n_constraints, size_t total_count)
{
    const size_t positive_bytes = (size_t)n_det * (size_t)n_positive * sizeof(double);
    const size_t zero_bytes = (size_t)n_det * (size_t)n_zero * sizeof(double);
    for (int k = 0; k < AIM_GASSCF_STIEFEL_CACHE_ENTRIES; ++k) {
        aim_gasscf_stiefel_entry *entry = &cache->entry[k];
        if (!entry->valid || entry->n_det != n_det || entry->n_positive != n_positive || entry->n_zero != n_zero ||
            entry->positive_project != positive_project || entry->zero_project != zero_project ||
            entry->n_constraints != n_constraints || entry->total_count != total_count) continue;
        if (memcmp(entry->roots, positive_roots, positive_bytes) != 0) continue;
        if (zero_bytes > 0u && memcmp((const char *)entry->roots + positive_bytes, zero_roots, zero_bytes) != 0) continue;
        entry->stamp = ++cache->clock;
        return entry;
    }
    return NULL;
}

/* Store the normals (ownership passes to the cache) with the eigendecomposition of their Gram matrix; returns the entry, or NULL
 * if there was no memory (the call then goes on without a cache entry, as it would have without a cache). */
static aim_gasscf_stiefel_entry *aim_gasscf_stiefel_cache_store(
    aim_gasscf_stiefel_cache *cache, int32_t n_det, int32_t n_positive, int32_t n_zero,
    aim_gas_ci_batch_op_fn positive_project, aim_gas_ci_batch_op_fn zero_project,
    const double *positive_roots, const double *zero_roots, size_t n_constraints, size_t total_count,
    double *normals, const double *eigenvalues, const double *eigenvectors)
{
    aim_gasscf_stiefel_entry *slot = NULL;
    for (int k = 0; k < AIM_GASSCF_STIEFEL_CACHE_ENTRIES && !slot; ++k)
        if (!cache->entry[k].valid) slot = &cache->entry[k];
    if (!slot) {
        slot = &cache->entry[0];
        for (int k = 1; k < AIM_GASSCF_STIEFEL_CACHE_ENTRIES; ++k)
            if (cache->entry[k].stamp < slot->stamp) slot = &cache->entry[k];
    }
    aim_gasscf_stiefel_entry_free(slot);
    const size_t positive_bytes = (size_t)n_det * (size_t)n_positive * sizeof(double);
    const size_t zero_bytes = (size_t)n_det * (size_t)n_zero * sizeof(double);
    slot->roots = (double *)malloc(positive_bytes + zero_bytes > 0u ? positive_bytes + zero_bytes : 1u);
    slot->eigenvalues = (double *)malloc(n_constraints * sizeof(double));
    slot->eigenvectors = (double *)malloc(n_constraints * n_constraints * sizeof(double));
    if (!slot->roots || !slot->eigenvalues || !slot->eigenvectors) {
        aim_gasscf_stiefel_entry_free(slot);
        free(normals);
        return NULL;
    }
    memcpy(slot->roots, positive_roots, positive_bytes);
    if (zero_bytes > 0u) memcpy((char *)slot->roots + positive_bytes, zero_roots, zero_bytes);
    memcpy(slot->eigenvalues, eigenvalues, n_constraints * sizeof(double));
    memcpy(slot->eigenvectors, eigenvectors, n_constraints * n_constraints * sizeof(double));
    slot->normals = normals;
    slot->n_det = n_det; slot->n_positive = n_positive; slot->n_zero = n_zero;
    slot->n_constraints = n_constraints; slot->total_count = total_count;
    slot->positive_project = positive_project; slot->zero_project = zero_project;
    slot->stamp = ++cache->clock;
    slot->valid = 1;
    return slot;
}

static int32_t aim_gasscf_ci_intersection_normal(
    int32_t n_det,
    int32_t n_positive,
    int32_t n_zero,
    size_t constraint,
    const double *positive_roots,
    const double *zero_roots,
    aim_gas_ci_batch_op_fn positive_project,
    void *positive_context,
    aim_gas_ci_batch_op_fn zero_project,
    void *zero_context,
    size_t positive_count,
    size_t zero_count,
    double *positive_raw,
    double *positive_projected,
    double *zero_raw,
    double *zero_projected)
{
    const size_t nd = (size_t)n_det;
    const size_t nz = (size_t)n_zero;
    const size_t cross_count = (size_t)n_positive * nz;
    memset(positive_raw, 0, positive_count * sizeof(double));
    if (zero_count > 0u) memset(zero_raw, 0, zero_count * sizeof(double));
    const size_t positive_triangular = (size_t)n_positive * ((size_t)n_positive + 1u) / 2u;
    if (constraint < positive_triangular) {
        size_t triangular = constraint;
        int32_t i = 0, j = 0;
        for (i = 0; i < n_positive; ++i) {
            const size_t row = (size_t)n_positive - (size_t)i;
            if (triangular < row) { j = i + (int32_t)triangular; break; }
            triangular -= row;
        }
        if (i >= n_positive || j < i || j >= n_positive) return AIM_ERR_PRECISION;
        if (i == j) memcpy(positive_raw + (size_t)i * nd,
            positive_roots + (size_t)i * nd, nd * sizeof(double));
        else {
            memcpy(positive_raw + (size_t)i * nd, positive_roots + (size_t)j * nd,
                nd * sizeof(double));
            memcpy(positive_raw + (size_t)j * nd, positive_roots + (size_t)i * nd,
                nd * sizeof(double));
        }
    } else if (constraint < positive_triangular + cross_count) {
        const size_t cross = constraint - positive_triangular;
        if (nz == 0u) return AIM_ERR_PRECISION;
        const int32_t p = (int32_t)(cross / nz);
        const int32_t z = (int32_t)(cross % nz);
        memcpy(positive_raw + (size_t)p * nd, zero_roots + (size_t)z * nd,
            nd * sizeof(double));
        memcpy(zero_raw + (size_t)z * nd, positive_roots + (size_t)p * nd,
            nd * sizeof(double));
    } else {
        size_t triangular = constraint - positive_triangular - cross_count;
        int32_t i = 0, j = 0;
        for (i = 0; i < n_zero; ++i) {
            const size_t row = (size_t)n_zero - (size_t)i;
            if (triangular < row) { j = i + (int32_t)triangular; break; }
            triangular -= row;
        }
        if (i >= n_zero || j < i || j >= n_zero) return AIM_ERR_PRECISION;
        if (i == j) memcpy(zero_raw + (size_t)i * nd, zero_roots + (size_t)i * nd,
            nd * sizeof(double));
        else {
            memcpy(zero_raw + (size_t)i * nd, zero_roots + (size_t)j * nd, nd * sizeof(double));
            memcpy(zero_raw + (size_t)j * nd, zero_roots + (size_t)i * nd, nd * sizeof(double));
        }
    }
    int32_t rc = positive_project(positive_context, n_det, n_positive,
        positive_raw, positive_projected);
    if (rc == AIM_OK && n_zero > 0) rc = zero_project(zero_context, n_det, n_zero,
        zero_raw, zero_projected);
    if (rc == AIM_OK && (!aim_gasscf_ci_finite(positive_count, positive_projected) ||
        (zero_count > 0u && !aim_gasscf_ci_finite(zero_count, zero_projected)))) rc = AIM_ERR_PRECISION;
    return rc;
}

static int32_t aim_gasscf_ci_positive_zero_stiefel_core(
    int32_t n_det,
    int32_t n_positive,
    int32_t n_zero,
    const double *positive_roots,
    const double *zero_roots,
    const double *positive_ambient,
    const double *zero_ambient,
    aim_gas_ci_batch_op_fn positive_project,
    void *positive_context,
    aim_gas_ci_batch_op_fn zero_project,
    void *zero_context,
    double tolerance,
    double *positive_out,
    double *zero_out,
    double *max_defect_out,
    aim_gasscf_stiefel_cache *cache,
    int *hit_out)
{
    if (hit_out) *hit_out = 0;
    size_t positive_count = 0u, zero_count = 0u;
    if (!aim_gasscf_ci_count(n_det, n_positive, &positive_count) ||
        !aim_gasscf_ci_count(n_det, n_zero, &zero_count) || !positive_roots || !zero_roots ||
        !positive_ambient || !zero_ambient || !positive_project || !zero_project ||
        !(tolerance > 0.0) || !isfinite(tolerance) || !positive_out || !zero_out ||
        !max_defect_out || positive_out == zero_out) return AIM_ERR_ARG;
    *max_defect_out = 0.0;
    if (!aim_gasscf_ci_finite(positive_count, positive_roots) ||
        !aim_gasscf_ci_finite(zero_count, zero_roots) ||
        !aim_gasscf_ci_finite(positive_count, positive_ambient) ||
        !aim_gasscf_ci_finite(zero_count, zero_ambient)) return AIM_ERR_PRECISION;
    for (int32_t i = 0; i < n_positive; ++i) {
        for (int32_t j = 0; j < n_positive; ++j) {
            const double value = aim_gasscf_ci_dot(n_det,
                positive_roots + (size_t)i * (size_t)n_det,
                positive_roots + (size_t)j * (size_t)n_det);
            if (!isfinite(value) || fabs(value - (i == j ? 1.0 : 0.0)) > tolerance)
                return AIM_ERR_PRECISION;
        }
        for (int32_t j = 0; j < n_zero; ++j) {
            const double value = aim_gasscf_ci_dot(n_det,
                positive_roots + (size_t)i * (size_t)n_det,
                zero_roots + (size_t)j * (size_t)n_det);
            if (!isfinite(value) || fabs(value) > tolerance) return AIM_ERR_PRECISION;
        }
    }
    for (int32_t i = 0; i < n_zero; ++i) for (int32_t j = 0; j < n_zero; ++j) {
        const double value = aim_gasscf_ci_dot(n_det,
            zero_roots + (size_t)i * (size_t)n_det,
            zero_roots + (size_t)j * (size_t)n_det);
        if (!isfinite(value) || fabs(value - (i == j ? 1.0 : 0.0)) > tolerance)
            return AIM_ERR_PRECISION;
    }
    if ((size_t)n_positive > SIZE_MAX / ((size_t)n_positive + 1u) ||
        (size_t)n_positive > SIZE_MAX / (size_t)n_zero) return AIM_ERR_RANGE;
    const size_t positive_constraints = (size_t)n_positive * ((size_t)n_positive + 1u) / 2u;
    const size_t cross_count = (size_t)n_positive * (size_t)n_zero;
    const size_t nz = (size_t)n_zero;
    if (nz == SIZE_MAX || nz > SIZE_MAX / (nz + 1u)) return AIM_ERR_RANGE;
    const size_t zero_constraints = nz * (nz + 1u) / 2u;
    if (cross_count > SIZE_MAX - zero_constraints ||
        positive_constraints > SIZE_MAX - cross_count - zero_constraints) return AIM_ERR_RANGE;
    const size_t n_constraints = positive_constraints + cross_count + zero_constraints;
    const size_t n_det_size = (size_t)n_det;
    if (n_constraints > (size_t)INT32_MAX || n_constraints > SIZE_MAX / n_constraints ||
        n_constraints * n_constraints > SIZE_MAX / sizeof(double) ||
        positive_count > SIZE_MAX - zero_count) return AIM_ERR_RANGE;
    const size_t total_count = positive_count + zero_count;
    double *positive_raw = (double *)calloc(positive_count, sizeof(double));
    double *positive_projected = (double *)calloc(positive_count, sizeof(double));
    double *zero_raw = (double *)calloc(zero_count, sizeof(double));
    double *zero_projected = (double *)calloc(zero_count, sizeof(double));
    double *normal_a = (double *)calloc(total_count, sizeof(double));
    double *normal_b = (double *)calloc(total_count, sizeof(double));
    double *gram = (double *)calloc(n_constraints * n_constraints, sizeof(double));
    double *eigenvectors = (double *)calloc(n_constraints * n_constraints, sizeof(double));
    double *eigenvalues = (double *)calloc(n_constraints, sizeof(double));
    double *rhs = (double *)calloc(n_constraints, sizeof(double));
    double *multipliers = (double *)calloc(n_constraints, sizeof(double));
    if (!positive_raw || !positive_projected || !zero_raw || !zero_projected ||
        !normal_a || !normal_b || !gram || !eigenvectors || !eigenvalues || !rhs || !multipliers) {
        free(positive_raw); free(positive_projected); free(zero_raw); free(zero_projected);
        free(normal_a); free(normal_b); free(gram); free(eigenvectors); free(eigenvalues); free(rhs); free(multipliers);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = positive_project(positive_context, n_det, n_positive,
        positive_ambient, positive_out);
    if (rc == AIM_OK) rc = zero_project(zero_context, n_det, n_zero, zero_ambient, zero_out);
    if (rc == AIM_OK && (!aim_gasscf_ci_finite(positive_count, positive_out) ||
        !aim_gasscf_ci_finite(zero_count, zero_out))) rc = AIM_ERR_PRECISION;
    /* The normals, their Gram matrix and its eigendecomposition depend on the roots and the projectors alone. */
    aim_gasscf_stiefel_entry *stored = NULL;
    if (rc == AIM_OK && cache)
        stored = aim_gasscf_stiefel_cache_find(cache, n_det, n_positive, n_zero, positive_project, zero_project,
            positive_roots, zero_roots, n_constraints, total_count);
    const int cache_hit = stored != NULL;
    if (hit_out) *hit_out = cache_hit;
    if (cache_hit) {
        for (size_t a = 0u; a < n_constraints && rc == AIM_OK; ++a) {
            const double *cached_normal = stored->normals + a * total_count;
            long double rhs_sum = 0.0L;
            for (int32_t p = 0; p < n_positive; ++p)
                rhs_sum += (long double)aim_gasscf_ci_dot(n_det,
                    cached_normal + (size_t)p * n_det, positive_out + (size_t)p * n_det);
            for (int32_t z = 0; z < n_zero; ++z)
                rhs_sum += (long double)aim_gasscf_ci_dot(n_det,
                    cached_normal + positive_count + (size_t)z * n_det,
                    zero_out + (size_t)z * n_det);
            const double rhs_value = (double)rhs_sum;
            if (!isfinite(rhs_value)) { rc = AIM_ERR_PRECISION; break; }
            rhs[a] = rhs_value;
        }
        memcpy(eigenvalues, stored->eigenvalues, n_constraints * sizeof(double));
        memcpy(eigenvectors, stored->eigenvectors, n_constraints * n_constraints * sizeof(double));
    }
    double *all_normals = NULL;
    if (rc == AIM_OK && !cache_hit && total_count <= SIZE_MAX / sizeof(double) / n_constraints) {
        all_normals = (double *)malloc(n_constraints * total_count * sizeof(double));
        if (!all_normals) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK && !cache_hit) {
        if (all_normals) {
            for (size_t a = 0u; a < n_constraints && rc == AIM_OK; ++a) {
                rc = aim_gasscf_ci_intersection_normal(n_det, n_positive, n_zero, a,
                    positive_roots, zero_roots, positive_project, positive_context,
                    zero_project, zero_context, positive_count, zero_count,
                    positive_raw, positive_projected, zero_raw, zero_projected);
                if (rc != AIM_OK) break;
                double *na = all_normals + a * total_count;
                memcpy(na, positive_projected, positive_count * sizeof(double));
                memcpy(na + positive_count, zero_projected, zero_count * sizeof(double));
                long double rhs_sum = 0.0L;
                for (int32_t p = 0; p < n_positive; ++p)
                    rhs_sum += (long double)aim_gasscf_ci_dot(n_det,
                        na + (size_t)p * n_det, positive_out + (size_t)p * n_det);
                for (int32_t z = 0; z < n_zero; ++z)
                    rhs_sum += (long double)aim_gasscf_ci_dot(n_det,
                        na + positive_count + (size_t)z * n_det,
                        zero_out + (size_t)z * n_det);
                const double rhs_value = (double)rhs_sum;
                if (!isfinite(rhs_value)) { rc = AIM_ERR_PRECISION; break; }
                rhs[a] = rhs_value;
                for (size_t b = 0u; b <= a && rc == AIM_OK; ++b) {
                    const double *nb = all_normals + b * total_count;
                    const double value = aim_gasscf_ci_batch_dot(n_det, n_positive, n_zero, na, nb);
                    if (!isfinite(value) || (b == a && value < 0.0)) { rc = AIM_ERR_PRECISION; break; }
                    gram[a * n_constraints + b] = value;
                    gram[b * n_constraints + a] = value;
                }
            }
        } else {
            for (size_t a = 0u; a < n_constraints && rc == AIM_OK; ++a) {
                rc = aim_gasscf_ci_intersection_normal(n_det, n_positive, n_zero, a,
                    positive_roots, zero_roots, positive_project, positive_context,
                    zero_project, zero_context, positive_count, zero_count,
                    positive_raw, positive_projected, zero_raw, zero_projected);
                if (rc != AIM_OK) break;
                memcpy(normal_a, positive_projected, positive_count * sizeof(double));
                memcpy(normal_a + positive_count, zero_projected, zero_count * sizeof(double));
                long double rhs_sum = 0.0L;
                for (int32_t p = 0; p < n_positive; ++p)
                    rhs_sum += (long double)aim_gasscf_ci_dot(n_det,
                        normal_a + (size_t)p * n_det, positive_out + (size_t)p * n_det);
                for (int32_t z = 0; z < n_zero; ++z)
                    rhs_sum += (long double)aim_gasscf_ci_dot(n_det,
                        normal_a + positive_count + (size_t)z * n_det,
                        zero_out + (size_t)z * n_det);
                const double rhs_value = (double)rhs_sum;
                if (!isfinite(rhs_value)) { rc = AIM_ERR_PRECISION; break; }
                rhs[a] = rhs_value;
                for (size_t b = 0u; b <= a && rc == AIM_OK; ++b) {
                    if (b == a) {
                        const double norm2 = aim_gasscf_ci_batch_dot(n_det, n_positive, n_zero,
                            normal_a, normal_a);
                        if (!isfinite(norm2) || norm2 < 0.0) { rc = AIM_ERR_PRECISION; break; }
                        gram[a * n_constraints + a] = norm2;
                        continue;
                    }
                    rc = aim_gasscf_ci_intersection_normal(n_det, n_positive, n_zero, b,
                        positive_roots, zero_roots, positive_project, positive_context,
                        zero_project, zero_context, positive_count, zero_count,
                        positive_raw, positive_projected, zero_raw, zero_projected);
                    if (rc != AIM_OK) break;
                    memcpy(normal_b, positive_projected, positive_count * sizeof(double));
                    memcpy(normal_b + positive_count, zero_projected, zero_count * sizeof(double));
                    const double value = aim_gasscf_ci_batch_dot(n_det, n_positive, n_zero,
                        normal_a, normal_b);
                    if (!isfinite(value)) { rc = AIM_ERR_PRECISION; break; }
                    gram[a * n_constraints + b] = value;
                    gram[b * n_constraints + a] = value;
                }
            }
        }
    }
    if (rc == AIM_OK && !cache_hit) rc = aim_dsyev((int32_t)n_constraints, gram, eigenvalues, eigenvectors);
    if (rc == AIM_OK && cache && !cache_hit && all_normals) {
        stored = aim_gasscf_stiefel_cache_store(cache, n_det, n_positive, n_zero,
            positive_project, zero_project, positive_roots, zero_roots, n_constraints, total_count,
            all_normals, eigenvalues, eigenvectors);
        all_normals = NULL;
    }
    free(all_normals);
    all_normals = NULL;
    double largest = 0.0, rhs_norm2 = 0.0;
    if (rc == AIM_OK) {
        for (size_t i = 0u; i < n_constraints; ++i) {
            largest = fmax(largest, eigenvalues[i]);
            rhs_norm2 += rhs[i] * rhs[i];
        }
        if (!isfinite(largest) || !isfinite(rhs_norm2) || rhs_norm2 < 0.0) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK && largest > 0.0) {
        const double eigen_cutoff = 128.0 * DBL_EPSILON * (double)n_constraints * largest;
        const double null_rhs_tolerance = tolerance * fmax(1.0, sqrt(rhs_norm2));
        for (size_t k = 0u; k < n_constraints && rc == AIM_OK; ++k) {
            const double eigenvalue = eigenvalues[k];
            if (!isfinite(eigenvalue) || eigenvalue < -eigen_cutoff) {
                rc = AIM_ERR_PRECISION;
                break;
            }
            double component = 0.0;
            for (size_t i = 0u; i < n_constraints; ++i)
                component += eigenvectors[i * n_constraints + k] * rhs[i];
            if (!isfinite(component)) { rc = AIM_ERR_PRECISION; break; }
            if (eigenvalue <= eigen_cutoff) {
                if (fabs(component) > null_rhs_tolerance) rc = AIM_ERR_PRECISION;
                continue;
            }
            const double coefficient = component / eigenvalue;
            if (!isfinite(coefficient)) { rc = AIM_ERR_PRECISION; break; }
            for (size_t i = 0u; i < n_constraints; ++i)
                multipliers[i] += eigenvectors[i * n_constraints + k] * coefficient;
        }
    } else if (rc == AIM_OK && sqrt(rhs_norm2) > tolerance) {
        rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) for (size_t a = 0u; a < n_constraints; ++a) {
        if (multipliers[a] == 0.0) continue;
        if (stored) {
            const double *cached_normal = stored->normals + a * total_count;
            for (size_t i = 0u; i < positive_count; ++i)
                positive_out[i] -= multipliers[a] * cached_normal[i];
            for (size_t i = 0u; i < zero_count; ++i)
                zero_out[i] -= multipliers[a] * cached_normal[positive_count + i];
            continue;
        }
        rc = aim_gasscf_ci_intersection_normal(n_det, n_positive, n_zero, a,
            positive_roots, zero_roots, positive_project, positive_context,
            zero_project, zero_context, positive_count, zero_count,
            positive_raw, positive_projected, zero_raw, zero_projected);
        if (rc != AIM_OK) break;
        for (size_t i = 0u; i < positive_count; ++i)
            positive_out[i] -= multipliers[a] * positive_projected[i];
        for (size_t i = 0u; i < zero_count; ++i)
            zero_out[i] -= multipliers[a] * zero_projected[i];
    }
    double scale = 1.0;
    if (rc == AIM_OK) {
        if (!aim_gasscf_ci_finite(positive_count, positive_out) ||
            !aim_gasscf_ci_finite(zero_count, zero_out)) rc = AIM_ERR_PRECISION;
        for (size_t i = 0u; i < positive_count && rc == AIM_OK; ++i) scale = fmax(scale, fabs(positive_out[i]));
        for (size_t i = 0u; i < zero_count && rc == AIM_OK; ++i) scale = fmax(scale, fabs(zero_out[i]));
        for (int32_t p = 0; p < n_positive && rc == AIM_OK; ++p)
            for (int32_t z = 0; z < n_zero; ++z) {
                const double defect = aim_gasscf_ci_dot(n_det,
                    positive_roots + (size_t)p * n_det_size,
                    zero_out + (size_t)z * n_det_size) +
                    aim_gasscf_ci_dot(n_det,
                    positive_out + (size_t)p * n_det_size,
                    zero_roots + (size_t)z * n_det_size);
                if (!isfinite(defect)) { rc = AIM_ERR_PRECISION; break; }
                *max_defect_out = fmax(*max_defect_out, fabs(defect));
            }
        for (int32_t i = 0; i < n_zero && rc == AIM_OK; ++i)
            for (int32_t j = i; j < n_zero; ++j) {
                const double defect = aim_gasscf_ci_dot(n_det,
                    zero_roots + (size_t)i * n_det_size,
                    zero_out + (size_t)j * n_det_size) +
                    (i == j ? 0.0 : aim_gasscf_ci_dot(n_det,
                        zero_out + (size_t)i * n_det_size,
                        zero_roots + (size_t)j * n_det_size));
                const double normalized = i == j ? 0.5 * defect : defect;
                if (!isfinite(normalized)) { rc = AIM_ERR_PRECISION; break; }
                *max_defect_out = fmax(*max_defect_out, fabs(normalized));
            }
        if (rc == AIM_OK && *max_defect_out > tolerance * scale) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) {
        rc = positive_project(positive_context, n_det, n_positive,
            positive_out, positive_projected);
        if (rc == AIM_OK) rc = zero_project(zero_context, n_det, n_zero,
            zero_out, zero_projected);
        if (rc == AIM_OK) for (size_t i = 0u; i < positive_count; ++i)
            *max_defect_out = fmax(*max_defect_out, fabs(positive_out[i] - positive_projected[i]));
        if (rc == AIM_OK) for (size_t i = 0u; i < zero_count; ++i)
            *max_defect_out = fmax(*max_defect_out, fabs(zero_out[i] - zero_projected[i]));
        if (rc == AIM_OK && *max_defect_out > tolerance * scale) rc = AIM_ERR_PRECISION;
    }
    if (rc != AIM_OK) {
        memset(positive_out, 0, positive_count * sizeof(double));
        memset(zero_out, 0, zero_count * sizeof(double));
    }
    free(positive_raw); free(positive_projected); free(zero_raw); free(zero_projected);
    free(normal_a); free(normal_b); free(gram); free(eigenvectors); free(eigenvalues); free(rhs); free(multipliers);
    return rc;
}

int32_t aim_gasscf_ci_positive_zero_stiefel_project_cached(
    int32_t n_det,
    int32_t n_positive,
    int32_t n_zero,
    const double *positive_roots,
    const double *zero_roots,
    const double *positive_ambient,
    const double *zero_ambient,
    aim_gas_ci_batch_op_fn positive_project,
    void *positive_context,
    aim_gas_ci_batch_op_fn zero_project,
    void *zero_context,
    double tolerance,
    double *positive_out,
    double *zero_out,
    double *max_defect_out,
    aim_gasscf_stiefel_cache *cache)
{
    int hit = 0;
    int32_t rc = aim_gasscf_ci_positive_zero_stiefel_core(n_det, n_positive, n_zero, positive_roots, zero_roots,
        positive_ambient, zero_ambient, positive_project, positive_context, zero_project, zero_context,
        tolerance, positive_out, zero_out, max_defect_out, cache, &hit);
    if (!cache) return rc;
    if (hit) ++cache->hits; else ++cache->misses;
    if (hit && rc == AIM_OK && aim_gasscf_stiefel_cache_should_verify(cache)) {
        /* the same call without the cache, compared bit for bit */
        const size_t positive_count = (size_t)n_det * (size_t)n_positive, zero_count = (size_t)n_det * (size_t)n_zero;
        double *check_positive = (double *)calloc(positive_count ? positive_count : 1u, sizeof(double));
        double *check_zero = (double *)calloc(zero_count ? zero_count : 1u, sizeof(double));
        double check_defect = 0.0;
        if (!check_positive || !check_zero) rc = AIM_ERR_NOMEM;
        else {
            const int32_t check_rc = aim_gasscf_ci_positive_zero_stiefel_core(n_det, n_positive, n_zero, positive_roots,
                zero_roots, positive_ambient, zero_ambient, positive_project, positive_context, zero_project,
                zero_context, tolerance, check_positive, check_zero, &check_defect, NULL, NULL);
            if (check_rc != rc || memcmp(positive_out, check_positive, positive_count * sizeof(double)) != 0 ||
                memcmp(zero_out, check_zero, zero_count * sizeof(double)) != 0 ||
                memcmp(max_defect_out, &check_defect, sizeof(double)) != 0) {
                ++cache->mismatches;
                memset(positive_out, 0, positive_count * sizeof(double));
                memset(zero_out, 0, zero_count * sizeof(double));
                *max_defect_out = INFINITY;
                rc = AIM_ERR_PRECISION;
            } else ++cache->verified;
        }
        free(check_positive); free(check_zero);
    }
    return rc;
}

int32_t aim_gasscf_ci_positive_zero_stiefel_project(
    int32_t n_det,
    int32_t n_positive,
    int32_t n_zero,
    const double *positive_roots,
    const double *zero_roots,
    const double *positive_ambient,
    const double *zero_ambient,
    aim_gas_ci_batch_op_fn positive_project,
    void *positive_context,
    aim_gas_ci_batch_op_fn zero_project,
    void *zero_context,
    double tolerance,
    double *positive_out,
    double *zero_out,
    double *max_defect_out)
{
    return aim_gasscf_ci_positive_zero_stiefel_project_cached(n_det, n_positive, n_zero, positive_roots, zero_roots,
        positive_ambient, zero_ambient, positive_project, positive_context, zero_project, zero_context,
        tolerance, positive_out, zero_out, max_defect_out, NULL);
}

static int32_t aim_gasscf_ci_positive_stiefel_core(
    int32_t n_det,
    int32_t n_roots,
    const double *roots,
    const double *ambient,
    aim_gas_ci_batch_op_fn base_project,
    void *base_context,
    double tolerance,
    double *tangent_out,
    double *max_defect_out,
    aim_gasscf_stiefel_cache *cache,
    int *hit_out)
{
    if (hit_out) *hit_out = 0;
    size_t count = 0u;
    if (!aim_gasscf_ci_count(n_det, n_roots, &count) || !roots || !ambient ||
        !base_project || !tangent_out || !max_defect_out || !(tolerance > 0.0) ||
        !isfinite(tolerance)) return AIM_ERR_ARG;
    *max_defect_out = 0.0;
    if (!aim_gasscf_ci_finite(count, roots) || !aim_gasscf_ci_finite(count, ambient))
        return AIM_ERR_PRECISION;
    for (int32_t i = 0; i < n_roots; ++i) for (int32_t j = 0; j < n_roots; ++j) {
        const double overlap = aim_gasscf_ci_dot(n_det,
            roots + (size_t)i * (size_t)n_det, roots + (size_t)j * (size_t)n_det);
        if (!isfinite(overlap) || fabs(overlap - (i == j ? 1.0 : 0.0)) > tolerance)
            return AIM_ERR_PRECISION;
    }
    const size_t nr = (size_t)n_roots;
    if (nr > SIZE_MAX / (nr + 1u)) return AIM_ERR_RANGE;
    const size_t n_constraints = nr * (nr + 1u) / 2u;
    if (n_constraints > (size_t)INT32_MAX || n_constraints > SIZE_MAX / n_constraints ||
        n_constraints * n_constraints > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *raw = (double *)calloc(count, sizeof(double));
    double *normal = (double *)calloc(count, sizeof(double));
    double *normal_b = (double *)calloc(count, sizeof(double));
    double *gram = (double *)calloc(n_constraints * n_constraints, sizeof(double));
    double *eigenvectors = (double *)calloc(n_constraints * n_constraints, sizeof(double));
    double *eigenvalues = (double *)calloc(n_constraints, sizeof(double));
    double *rhs = (double *)calloc(n_constraints, sizeof(double));
    double *multipliers = (double *)calloc(n_constraints, sizeof(double));
    double *check = (double *)calloc(count, sizeof(double));
    if (!raw || !normal || !normal_b || !gram || !eigenvectors || !eigenvalues || !rhs ||
        !multipliers || !check) {
        free(raw); free(normal); free(normal_b); free(gram); free(eigenvectors);
        free(eigenvalues); free(rhs); free(multipliers); free(check);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = base_project(base_context, n_det, n_roots, ambient, tangent_out);
    /* The normals, their Gram matrix and its eigendecomposition depend on the roots and the projector alone. */
    aim_gasscf_stiefel_entry *stored = NULL;
    if (rc == AIM_OK && cache)
        stored = aim_gasscf_stiefel_cache_find(cache, n_det, n_roots, 0, base_project, NULL, roots, NULL,
            n_constraints, count);
    const int cache_hit = stored != NULL;
    if (hit_out) *hit_out = cache_hit;
    if (cache_hit) {
        for (size_t a = 0u; a < n_constraints && rc == AIM_OK; ++a) {
            rhs[a] = aim_gasscf_ci_batch_dot(n_det, n_roots, 0, stored->normals + a * count, tangent_out);
            if (!isfinite(rhs[a])) rc = AIM_ERR_PRECISION;
        }
        memcpy(eigenvalues, stored->eigenvalues, n_constraints * sizeof(double));
        memcpy(eigenvectors, stored->eigenvectors, n_constraints * n_constraints * sizeof(double));
    } else
    for (size_t a = 0u; a < n_constraints && rc == AIM_OK; ++a) {
        size_t triangular = a;
        int32_t i = 0, j = 0;
        for (i = 0; i < n_roots; ++i) {
            const size_t row = (size_t)n_roots - (size_t)i;
            if (triangular < row) { j = i + (int32_t)triangular; break; }
            triangular -= row;
        }
        if (i >= n_roots || j < i || j >= n_roots) { rc = AIM_ERR_PRECISION; break; }
        memset(raw, 0, count * sizeof(double));
        if (i == j) memcpy(raw + (size_t)i * (size_t)n_det,
            roots + (size_t)i * (size_t)n_det, (size_t)n_det * sizeof(double));
        else {
            memcpy(raw + (size_t)i * (size_t)n_det,
                roots + (size_t)j * (size_t)n_det, (size_t)n_det * sizeof(double));
            memcpy(raw + (size_t)j * (size_t)n_det,
                roots + (size_t)i * (size_t)n_det, (size_t)n_det * sizeof(double));
        }
        rc = base_project(base_context, n_det, n_roots, raw, normal);
        if (rc != AIM_OK || !aim_gasscf_ci_finite(count, normal)) {
            if (rc == AIM_OK) rc = AIM_ERR_PRECISION;
            break;
        }
        rhs[a] = aim_gasscf_ci_batch_dot(n_det, n_roots, 0, normal, tangent_out);
        if (!isfinite(rhs[a])) { rc = AIM_ERR_PRECISION; break; }
        for (size_t b = 0u; b <= a; ++b) {
            if (b != a) {
                size_t other = b;
                int32_t p = 0, q = 0;
                for (p = 0; p < n_roots; ++p) {
                    const size_t row = (size_t)n_roots - (size_t)p;
                    if (other < row) { q = p + (int32_t)other; break; }
                    other -= row;
                }
                if (p >= n_roots || q < p || q >= n_roots) { rc = AIM_ERR_PRECISION; break; }
                memset(raw, 0, count * sizeof(double));
                if (p == q) memcpy(raw + (size_t)p * (size_t)n_det,
                    roots + (size_t)p * (size_t)n_det, (size_t)n_det * sizeof(double));
                else {
                    memcpy(raw + (size_t)p * (size_t)n_det,
                        roots + (size_t)q * (size_t)n_det, (size_t)n_det * sizeof(double));
                    memcpy(raw + (size_t)q * (size_t)n_det,
                        roots + (size_t)p * (size_t)n_det, (size_t)n_det * sizeof(double));
                }
                rc = base_project(base_context, n_det, n_roots, raw, normal_b);
                if (rc != AIM_OK || !aim_gasscf_ci_finite(count, normal_b)) {
                    if (rc == AIM_OK) rc = AIM_ERR_PRECISION;
                    break;
                }
            } else memcpy(normal_b, normal, count * sizeof(double));
            const double value = aim_gasscf_ci_batch_dot(n_det, n_roots, 0, normal, normal_b);
            if (!isfinite(value)) { rc = AIM_ERR_PRECISION; break; }
            gram[a * n_constraints + b] = value;
            gram[b * n_constraints + a] = value;
        }
    }
    if (rc == AIM_OK && !cache_hit) rc = aim_dsyev((int32_t)n_constraints, gram, eigenvalues, eigenvectors);
    if (rc == AIM_OK && cache && !cache_hit && count <= SIZE_MAX / sizeof(double) / n_constraints) {
        /* the miss fills the cache: the normals once more, in the order of the constraints (the values of the loop above) */
        double *fresh = (double *)malloc(n_constraints * count * sizeof(double));
        int filled = fresh != NULL;
        for (size_t a = 0u; a < n_constraints && filled; ++a) {
            size_t triangular = a;
            int32_t i = 0, j = 0;
            for (i = 0; i < n_roots; ++i) {
                const size_t row = (size_t)n_roots - (size_t)i;
                if (triangular < row) { j = i + (int32_t)triangular; break; }
                triangular -= row;
            }
            memset(raw, 0, count * sizeof(double));
            if (i == j) memcpy(raw + (size_t)i * (size_t)n_det,
                roots + (size_t)i * (size_t)n_det, (size_t)n_det * sizeof(double));
            else {
                memcpy(raw + (size_t)i * (size_t)n_det,
                    roots + (size_t)j * (size_t)n_det, (size_t)n_det * sizeof(double));
                memcpy(raw + (size_t)j * (size_t)n_det,
                    roots + (size_t)i * (size_t)n_det, (size_t)n_det * sizeof(double));
            }
            if (base_project(base_context, n_det, n_roots, raw, fresh + a * count) != AIM_OK) filled = 0;
        }
        if (filled) stored = aim_gasscf_stiefel_cache_store(cache, n_det, n_roots, 0, base_project, NULL,
            roots, NULL, n_constraints, count, fresh, eigenvalues, eigenvectors);
        else free(fresh);
    }
    double largest = 0.0, rhs_norm2 = 0.0;
    if (rc == AIM_OK) for (size_t i = 0u; i < n_constraints; ++i) {
        largest = fmax(largest, eigenvalues[i]);
        rhs_norm2 += rhs[i] * rhs[i];
    }
    if (rc == AIM_OK && (!isfinite(largest) || !isfinite(rhs_norm2) || rhs_norm2 < 0.0)) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK && largest > 0.0) {
        const double cutoff = 128.0 * DBL_EPSILON * (double)n_constraints * largest;
        const double null_tolerance = tolerance * fmax(1.0, sqrt(rhs_norm2));
        for (size_t k = 0u; k < n_constraints && rc == AIM_OK; ++k) {
            const double eigenvalue = eigenvalues[k];
            if (!isfinite(eigenvalue) || eigenvalue < -cutoff) { rc = AIM_ERR_PRECISION; break; }
            double component = 0.0;
            for (size_t i = 0u; i < n_constraints; ++i)
                component += eigenvectors[i * n_constraints + k] * rhs[i];
            if (!isfinite(component)) { rc = AIM_ERR_PRECISION; break; }
            if (eigenvalue <= cutoff) {
                if (fabs(component) > null_tolerance) rc = AIM_ERR_PRECISION;
                continue;
            }
            const double multiplier = component / eigenvalue;
            if (!isfinite(multiplier)) { rc = AIM_ERR_PRECISION; break; }
            for (size_t i = 0u; i < n_constraints; ++i)
                multipliers[i] += eigenvectors[i * n_constraints + k] * multiplier;
        }
    } else if (rc == AIM_OK && sqrt(rhs_norm2) > tolerance) rc = AIM_ERR_PRECISION;
    for (size_t a = 0u; a < n_constraints && rc == AIM_OK; ++a) {
        if (multipliers[a] == 0.0) continue;
        if (stored) {
            const double *cached_normal = stored->normals + a * count;
            for (size_t vector_index = 0u; vector_index < count; ++vector_index)
                tangent_out[vector_index] -= multipliers[a] * cached_normal[vector_index];
            continue;
        }
        size_t triangular = a;
        int32_t i = 0, j = 0;
        for (i = 0; i < n_roots; ++i) {
            const size_t row = (size_t)n_roots - (size_t)i;
            if (triangular < row) { j = i + (int32_t)triangular; break; }
            triangular -= row;
        }
        memset(raw, 0, count * sizeof(double));
        if (i == j) memcpy(raw + (size_t)i * (size_t)n_det,
            roots + (size_t)i * (size_t)n_det, (size_t)n_det * sizeof(double));
        else {
            memcpy(raw + (size_t)i * (size_t)n_det,
                roots + (size_t)j * (size_t)n_det, (size_t)n_det * sizeof(double));
            memcpy(raw + (size_t)j * (size_t)n_det,
                roots + (size_t)i * (size_t)n_det, (size_t)n_det * sizeof(double));
        }
        rc = base_project(base_context, n_det, n_roots, raw, normal);
        if (rc == AIM_OK) for (size_t vector_index = 0u; vector_index < count; ++vector_index)
            tangent_out[vector_index] -= multipliers[a] * normal[vector_index];
    }
    double scale = 1.0;
    if (rc == AIM_OK) {
        if (!aim_gasscf_ci_finite(count, tangent_out)) rc = AIM_ERR_PRECISION;
        for (size_t i = 0u; i < count; ++i) scale = fmax(scale, fabs(tangent_out[i]));
        for (int32_t i = 0; i < n_roots && rc == AIM_OK; ++i)
            for (int32_t j = i; j < n_roots; ++j) {
                const double defect = aim_gasscf_ci_dot(n_det,
                    roots + (size_t)i * (size_t)n_det, tangent_out + (size_t)j * (size_t)n_det) +
                    (i == j ? 0.0 : aim_gasscf_ci_dot(n_det,
                        roots + (size_t)j * (size_t)n_det, tangent_out + (size_t)i * (size_t)n_det));
                const double normalized = i == j ? 0.5 * defect : defect;
                if (!isfinite(normalized)) { rc = AIM_ERR_PRECISION; break; }
                *max_defect_out = fmax(*max_defect_out, fabs(normalized));
            }
        if (rc == AIM_OK) rc = base_project(base_context, n_det, n_roots, tangent_out, check);
        if (rc == AIM_OK) for (size_t i = 0u; i < count; ++i)
            *max_defect_out = fmax(*max_defect_out, fabs(check[i] - tangent_out[i]));
        if (rc == AIM_OK && *max_defect_out > tolerance * scale) rc = AIM_ERR_PRECISION;
    }
    if (rc != AIM_OK) {
        memset(tangent_out, 0, count * sizeof(double));
        *max_defect_out = INFINITY;
    }
    free(raw); free(normal); free(normal_b); free(gram); free(eigenvectors);
    free(eigenvalues); free(rhs); free(multipliers); free(check);
    return rc;
}

int32_t aim_gasscf_ci_positive_stiefel_intersection_project_cached(
    int32_t n_det,
    int32_t n_roots,
    const double *roots,
    const double *ambient,
    aim_gas_ci_batch_op_fn base_project,
    void *base_context,
    double tolerance,
    double *tangent_out,
    double *max_defect_out,
    aim_gasscf_stiefel_cache *cache)
{
    int hit = 0;
    int32_t rc = aim_gasscf_ci_positive_stiefel_core(n_det, n_roots, roots, ambient, base_project, base_context,
        tolerance, tangent_out, max_defect_out, cache, &hit);
    if (!cache) return rc;
    if (hit) ++cache->hits; else ++cache->misses;
    if (hit && rc == AIM_OK && aim_gasscf_stiefel_cache_should_verify(cache)) {
        /* the same call without the cache, compared bit for bit */
        const size_t count = (size_t)n_det * (size_t)n_roots;
        double *check_tangent = (double *)calloc(count ? count : 1u, sizeof(double));
        double check_defect = 0.0;
        if (!check_tangent) rc = AIM_ERR_NOMEM;
        else {
            const int32_t check_rc = aim_gasscf_ci_positive_stiefel_core(n_det, n_roots, roots, ambient, base_project,
                base_context, tolerance, check_tangent, &check_defect, NULL, NULL);
            if (check_rc != rc || memcmp(tangent_out, check_tangent, count * sizeof(double)) != 0 ||
                memcmp(max_defect_out, &check_defect, sizeof(double)) != 0) {
                ++cache->mismatches;
                memset(tangent_out, 0, count * sizeof(double));
                *max_defect_out = INFINITY;
                rc = AIM_ERR_PRECISION;
            } else ++cache->verified;
        }
        free(check_tangent);
    }
    return rc;
}

int32_t aim_gasscf_ci_positive_stiefel_intersection_project(
    int32_t n_det,
    int32_t n_roots,
    const double *roots,
    const double *ambient,
    aim_gas_ci_batch_op_fn base_project,
    void *base_context,
    double tolerance,
    double *tangent_out,
    double *max_defect_out)
{
    return aim_gasscf_ci_positive_stiefel_intersection_project_cached(n_det, n_roots, roots, ambient, base_project,
        base_context, tolerance, tangent_out, max_defect_out, NULL);
}

int32_t aim_gasscf_ci_equal_weight_gauge_project(
    int32_t n_det,
    int32_t n_roots,
    const double *roots,
    int32_t n_ops,
    const int32_t *selected_ops,
    int32_t n_selected,
    const double *R_all,
    int32_t n_pairs,
    const int32_t *pair_i,
    const int32_t *pair_j,
    double tolerance,
    double *tangent,
    double *max_defect_out)
{
    size_t count = 0u, root_matrix_count = 0u;
    if (!aim_gasscf_ci_count(n_det, n_roots, &count) ||
        !aim_gasscf_ci_matrix_count(n_roots, &root_matrix_count) || n_ops < 1 ||
        n_selected < 1 || n_selected > n_ops || !selected_ops || !R_all || n_pairs < 0 ||
        (n_pairs > 0 && (!pair_i || !pair_j)) || !roots || !tangent || !max_defect_out ||
        !(tolerance > 0.0) || !isfinite(tolerance)) return AIM_ERR_ARG;
    *max_defect_out = 0.0;
    if ((size_t)n_ops > SIZE_MAX / root_matrix_count ||
        (size_t)n_ops * root_matrix_count > SIZE_MAX / sizeof(double) ||
        (size_t)n_roots > SIZE_MAX / (size_t)n_roots) return AIM_ERR_RANGE;
    if (!aim_gasscf_ci_finite(count, roots) || !aim_gasscf_ci_finite(count, tangent))
        return AIM_ERR_PRECISION;
    double root_defect = 0.0;
    for (int32_t i = 0; i < n_roots; ++i) for (int32_t j = 0; j < n_roots; ++j) {
        const double overlap = aim_gasscf_ci_dot(n_det,
            roots + (size_t)i * (size_t)n_det, roots + (size_t)j * (size_t)n_det);
        if (!isfinite(overlap)) return AIM_ERR_PRECISION;
        root_defect = fmax(root_defect, fabs(overlap - (i == j ? 1.0 : 0.0)));
    }
    if (root_defect > tolerance) return AIM_ERR_PRECISION;
    if (n_pairs == 0) { *max_defect_out = root_defect; return AIM_OK; }
    if ((size_t)n_pairs > SIZE_MAX / (size_t)n_pairs ||
        (size_t)n_pairs * (size_t)n_pairs > SIZE_MAX / sizeof(double) ||
        (size_t)n_roots > SIZE_MAX / (size_t)n_roots) return AIM_ERR_RANGE;
    const size_t nr = (size_t)n_roots, nr2 = nr * nr;
    if (nr2 > SIZE_MAX / (size_t)n_selected) return AIM_ERR_RANGE;
    const size_t comm_dim = (size_t)n_selected * nr2;
    if ((size_t)n_pairs > SIZE_MAX / comm_dim ||
        (size_t)n_pairs * comm_dim > SIZE_MAX / sizeof(double) ||
        count > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    for (int32_t a = 0; a < n_pairs; ++a) {
        if (pair_i[a] < 0 || pair_j[a] <= pair_i[a] || pair_j[a] >= n_roots)
            return AIM_ERR_ARG;
        for (int32_t b = 0; b < a; ++b)
            if (pair_i[a] == pair_i[b] && pair_j[a] == pair_j[b]) return AIM_ERR_ARG;
    }
    double *commutator = (double *)calloc((size_t)n_pairs * comm_dim, sizeof(double));
    double *gram = (double *)calloc((size_t)n_pairs * (size_t)n_pairs, sizeof(double));
    double *eigenvectors = (double *)calloc((size_t)n_pairs * (size_t)n_pairs, sizeof(double));
    double *eigenvalues = (double *)calloc((size_t)n_pairs, sizeof(double));
    double *omega = (double *)calloc(nr2, sizeof(double));
    double *gauge = (double *)calloc(count, sizeof(double));
    if (!commutator || !gram || !eigenvectors || !eigenvalues || !omega || !gauge) {
        free(commutator); free(gram); free(eigenvectors); free(eigenvalues); free(omega); free(gauge);
        return AIM_ERR_NOMEM;
    }
    const double inverse_sqrt_two = 1.0 / sqrt(2.0);
    int32_t rc = AIM_OK;
    double representation_defect = 0.0;
    for (int32_t q = 0; q < n_selected && rc == AIM_OK; ++q) {
        const int32_t op = selected_ops[q];
        if (op < 0 || op >= n_ops) { rc = AIM_ERR_RANGE; break; }
        for (int32_t p = 0; p < q; ++p)
            if (selected_ops[p] == op) { rc = AIM_ERR_ARG; break; }
        if (rc != AIM_OK) break;
        const double *R = R_all + (size_t)op * nr2;
        if (!aim_gasscf_ci_finite(nr2, R)) { rc = AIM_ERR_PRECISION; break; }
        for (int32_t i = 0; i < n_roots; ++i) for (int32_t j = 0; j < n_roots; ++j) {
            double value = 0.0;
            for (int32_t k = 0; k < n_roots; ++k)
                value += R[(size_t)k * nr + (size_t)i] * R[(size_t)k * nr + (size_t)j];
            if (!isfinite(value)) { rc = AIM_ERR_PRECISION; break; }
            representation_defect = fmax(representation_defect,
                fabs(value - (i == j ? 1.0 : 0.0)));
        }
        for (int32_t a = 0; a < n_pairs && rc == AIM_OK; ++a) {
            memset(omega, 0, nr2 * sizeof(double));
            omega[(size_t)pair_i[a] * nr + (size_t)pair_j[a]] = inverse_sqrt_two;
            omega[(size_t)pair_j[a] * nr + (size_t)pair_i[a]] = -inverse_sqrt_two;
            double *comm = commutator + (size_t)a * comm_dim + (size_t)q * nr2;
            for (size_t i = 0u; i < nr; ++i) for (size_t j = 0u; j < nr; ++j) {
                double left = 0.0, right = 0.0;
                for (size_t k = 0u; k < nr; ++k) {
                    left += omega[i * nr + k] * R[k * nr + j];
                    right += R[i * nr + k] * omega[k * nr + j];
                }
                comm[i * nr + j] = left - right;
                if (!isfinite(comm[i * nr + j])) { rc = AIM_ERR_PRECISION; break; }
            }
        }
    }
    if (rc == AIM_OK && representation_defect > tolerance) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) for (int32_t a = 0; a < n_pairs; ++a)
        for (int32_t b = 0; b <= a; ++b) {
            long double sum = 0.0L;
            for (size_t i = 0u; i < comm_dim; ++i)
                sum += (long double)commutator[(size_t)a * comm_dim + i] *
                    commutator[(size_t)b * comm_dim + i];
            const double value = (double)sum;
            if (!isfinite(value)) { rc = AIM_ERR_PRECISION; break; }
            gram[(size_t)a * (size_t)n_pairs + (size_t)b] = value;
            gram[(size_t)b * (size_t)n_pairs + (size_t)a] = value;
        }
    if (rc == AIM_OK) rc = aim_dsyev(n_pairs, gram, eigenvalues, eigenvectors);
    double largest = 0.0;
    if (rc == AIM_OK) for (int32_t k = 0; k < n_pairs; ++k) {
        if (!isfinite(eigenvalues[k])) { rc = AIM_ERR_PRECISION; break; }
        largest = fmax(largest, eigenvalues[k]);
    }
    if (rc == AIM_OK && (!isfinite(largest) || largest < 0.0)) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) {
        const double cutoff = 512.0 * DBL_EPSILON * (double)n_pairs * fmax(1.0, largest);
        const double commutator_tolerance = tolerance * fmax(1.0, 2.0 * sqrt((double)n_selected));
        for (int32_t k = 0; k < n_pairs && rc == AIM_OK; ++k) {
            const double eigenvalue = eigenvalues[k];
            if (eigenvalue < -cutoff) { rc = AIM_ERR_PRECISION; break; }
            if (eigenvalue > cutoff) continue;
            double residual2 = 0.0;
            for (size_t i = 0u; i < comm_dim; ++i) {
                double value = 0.0;
                for (int32_t a = 0; a < n_pairs; ++a)
                    value += eigenvectors[(size_t)a * (size_t)n_pairs + (size_t)k] *
                        commutator[(size_t)a * comm_dim + i];
                residual2 += value * value;
            }
            if (!isfinite(residual2) || residual2 < 0.0 ||
                sqrt(residual2) > commutator_tolerance) { rc = AIM_ERR_PRECISION; break; }
            *max_defect_out = fmax(*max_defect_out, sqrt(residual2));
            memset(omega, 0, nr2 * sizeof(double));
            for (int32_t a = 0; a < n_pairs; ++a) {
                const double coefficient = eigenvectors[(size_t)a * (size_t)n_pairs + (size_t)k] *
                    inverse_sqrt_two;
                omega[(size_t)pair_i[a] * nr + (size_t)pair_j[a]] += coefficient;
                omega[(size_t)pair_j[a] * nr + (size_t)pair_i[a]] -= coefficient;
            }
            memset(gauge, 0, count * sizeof(double));
            for (size_t r = 0u; r < nr; ++r) for (size_t s = 0u; s < nr; ++s) {
                const double coefficient = omega[s * nr + r];
                if (coefficient == 0.0) continue;
                for (int32_t d = 0; d < n_det; ++d)
                    gauge[r * (size_t)n_det + (size_t)d] +=
                        coefficient * roots[s * (size_t)n_det + (size_t)d];
            }
            const double gauge_norm = sqrt(aim_gasscf_ci_batch_dot(n_det, n_roots, 0, gauge, gauge));
            if (!isfinite(gauge_norm) || fabs(gauge_norm - 1.0) > tolerance) {
                rc = AIM_ERR_PRECISION;
                break;
            }
            const double overlap = aim_gasscf_ci_batch_dot(n_det, n_roots, 0, gauge, tangent);
            if (!isfinite(overlap)) { rc = AIM_ERR_PRECISION; break; }
            for (size_t i = 0u; i < count; ++i) tangent[i] -= overlap * gauge[i];
        }
    }
    if (rc == AIM_OK && !aim_gasscf_ci_finite(count, tangent)) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) *max_defect_out = fmax(*max_defect_out,
        fmax(root_defect, representation_defect));
    else {
        memset(tangent, 0, count * sizeof(double));
        *max_defect_out = INFINITY;
    }
    free(commutator); free(gram); free(eigenvectors); free(eigenvalues); free(omega); free(gauge);
    return rc;
}

int32_t aim_gasscf_ci_component_block_lift_project(
    int32_t n_det,
    int32_t n_roots,
    int32_t n_coordinate,
    int32_t n_component,
    const int32_t *coordinate_root,
    const int32_t *coordinate_component,
    const double *small_projector,
    aim_gas_ci_component_block_op_fn apply_component_block,
    void *component_context,
    const double *ambient_root_major,
    double tolerance,
    double *projected_root_major_out,
    double *max_defect_out)
{
    size_t count = 0u;
    if (!aim_gasscf_ci_count(n_det, n_roots, &count) || n_coordinate < 1 || n_component < 1 ||
        !coordinate_root || !coordinate_component || !small_projector ||
        !ambient_root_major || !projected_root_major_out ||
        ambient_root_major == projected_root_major_out || !max_defect_out ||
        !(tolerance > 0.0) || !isfinite(tolerance)) return AIM_ERR_ARG;
    if ((size_t)n_coordinate > SIZE_MAX / (size_t)n_coordinate ||
        (size_t)n_coordinate * (size_t)n_coordinate > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if ((size_t)n_component > SIZE_MAX / (size_t)n_component ||
        (size_t)n_component * (size_t)n_component > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    *max_defect_out = 0.0;
    if (!aim_gasscf_ci_finite(count, ambient_root_major) ||
        !aim_gasscf_ci_finite((size_t)n_coordinate * (size_t)n_coordinate, small_projector))
        return AIM_ERR_PRECISION;
    double projector_defect = 0.0;
    int has_nonzero = 0;
    for (int32_t i = 0; i < n_coordinate; ++i) {
        if (coordinate_root[i] < 0 || coordinate_root[i] >= n_roots || coordinate_component[i] < 0)
            return AIM_ERR_ARG;
        if (coordinate_component[i] >= n_component) return AIM_ERR_ARG;
        for (int32_t j = 0; j < n_coordinate; ++j) {
            const double entry = small_projector[(size_t)i * (size_t)n_coordinate + (size_t)j];
            if (entry != 0.0) has_nonzero = 1;
            double product = 0.0;
            for (int32_t k = 0; k < n_coordinate; ++k)
                product += small_projector[(size_t)i * (size_t)n_coordinate + (size_t)k] *
                    small_projector[(size_t)k * (size_t)n_coordinate + (size_t)j];
            projector_defect = fmax(projector_defect,
                fabs(small_projector[(size_t)i * (size_t)n_coordinate + (size_t)j] -
                    small_projector[(size_t)j * (size_t)n_coordinate + (size_t)i]));
            projector_defect = fmax(projector_defect,
                fabs(product - small_projector[(size_t)i * (size_t)n_coordinate + (size_t)j]));
        }
    }
    if (!isfinite(projector_defect) || projector_defect > tolerance) return AIM_ERR_PRECISION;
    if (has_nonzero && !apply_component_block) return AIM_ERR_ARG;
    memset(projected_root_major_out, 0, count * sizeof(double));
    size_t component_count = (size_t)n_component * (size_t)n_component;
    double *component_operator = (double *)calloc(component_count, sizeof(double));
    double *block_value = (double *)calloc((size_t)n_det, sizeof(double));
    if (!component_operator || !block_value) {
        free(component_operator); free(block_value);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_OK;
    for (int32_t output_root = 0; output_root < n_roots && rc == AIM_OK; ++output_root) {
        double *destination = projected_root_major_out + (size_t)output_root * (size_t)n_det;
        for (int32_t input_root = 0; input_root < n_roots && rc == AIM_OK; ++input_root) {
            memset(component_operator, 0, component_count * sizeof(double));
            int block_nonzero = 0;
            for (int32_t i = 0; i < n_coordinate; ++i) {
                if (coordinate_root[i] != output_root) continue;
                for (int32_t j = 0; j < n_coordinate; ++j) {
                    if (coordinate_root[j] != input_root) continue;
                    const double coefficient = small_projector[(size_t)i * (size_t)n_coordinate + (size_t)j];
                    component_operator[(size_t)coordinate_component[i] * (size_t)n_component +
                        (size_t)coordinate_component[j]] = coefficient;
                    if (coefficient != 0.0) block_nonzero = 1;
                }
            }
            if (!block_nonzero) continue;
            const double *source = ambient_root_major + (size_t)input_root * (size_t)n_det;
            rc = apply_component_block(component_context, n_det, output_root, input_root,
                n_component, component_operator, source, block_value);
            if (rc == AIM_OK) for (int32_t d = 0; d < n_det; ++d)
                destination[d] += block_value[d];
        }
    }
    if (rc == AIM_OK && !aim_gasscf_ci_finite(count, projected_root_major_out))
        rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) *max_defect_out = projector_defect;
    else {
        memset(projected_root_major_out, 0, count * sizeof(double));
        *max_defect_out = INFINITY;
    }
    free(component_operator);
    free(block_value);
    return rc;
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
