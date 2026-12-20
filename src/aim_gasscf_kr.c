/*
 * aim_gasscf_kr.c — Kramers-restricted complex kernels for native active spaces
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static size_t aim_kr_i2(size_t n, size_t i, size_t j)
{
    return i * n + j;
}

static size_t aim_kr_i4(size_t n, size_t p, size_t r, size_t q, size_t s)
{
    return (((p * n + r) * n + q) * n + s);
}

static void aim_kr_zadd_product(double ar, double ai, double br, double bi, double *sr, double *si)
{
    *sr += ar * br - ai * bi;
    *si += ar * bi + ai * br;
}

static int aim_kr_complex_arrays_finite(size_t count, const double *re, const double *im)
{
    if (!re || !im) return 0;
    for (size_t i = 0u; i < count; ++i)
        if (!isfinite(re[i]) || !isfinite(im[i])) return 0;
    return 1;
}

static double aim_kr_max_abs(size_t count, const double *re, const double *im)
{
    double result = 0.0;
    for (size_t i = 0u; i < count; ++i) {
        const double value = hypot(re[i], im[i]);
        if (value > result) result = value;
    }
    return result;
}

static int32_t aim_kr_time_reverse_map_validate(
    int32_t n, const int32_t *partner, const double *phase_re, const double *phase_im, double tolerance)
{
    if (n < 2 || (n & 1) != 0 || !partner || !phase_re || !phase_im || !isfinite(tolerance) || !(tolerance > 0.0))
        return AIM_ERR_ARG;
    for (int32_t p = 0; p < n; ++p) {
        const int32_t bp = partner[p];
        if (bp < 0 || bp >= n || partner[bp] != p || bp == p ||
            !isfinite(phase_re[p]) || !isfinite(phase_im[p]) ||
            fabs(hypot(phase_re[p], phase_im[p]) - 1.0) > tolerance) return AIM_ERR_UNSUPPORTED;
        const double square_re = phase_re[p] * phase_re[bp] + phase_im[p] * phase_im[bp];
        const double square_im = phase_re[p] * phase_im[bp] - phase_im[p] * phase_re[bp];
        if (fabs(square_re + 1.0) > tolerance || fabs(square_im) > tolerance) return AIM_ERR_UNSUPPORTED;
    }
    return AIM_OK;
}

static double aim_kr_hermitian_defect_1(int32_t n, const double *re, const double *im)
{
    double result = 0.0;
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q) {
            const size_t pq = aim_kr_i2((size_t)n, (size_t)p, (size_t)q);
            const size_t qp = aim_kr_i2((size_t)n, (size_t)q, (size_t)p);
            const double defect = hypot(re[pq] - re[qp], im[pq] + im[qp]);
            if (defect > result) result = defect;
        }
    return result;
}

static double aim_kr_tr_defect_1_map(
    int32_t n, const int32_t *partner, const double *phase_re, const double *phase_im,
    const double *re, const double *im)
{
    double result = 0.0;
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q) {
            const size_t pq = aim_kr_i2((size_t)n, (size_t)p, (size_t)q);
            const size_t bp_bq = aim_kr_i2((size_t)n, (size_t)partner[p], (size_t)partner[q]);
            const double fr = phase_re[p] * phase_re[q] + phase_im[p] * phase_im[q];
            const double fi = phase_im[p] * phase_re[q] - phase_re[p] * phase_im[q];
            const double want_re = fr * re[pq] + fi * im[pq];
            const double want_im = fi * re[pq] - fr * im[pq];
            const double defect = hypot(re[bp_bq] - want_re, im[bp_bq] - want_im);
            if (defect > result) result = defect;
        }
    return result;
}

static double aim_kr_hermitian_defect_2(int32_t n, const double *re, const double *im)
{
    double result = 0.0;
    for (int32_t p = 0; p < n; ++p)
        for (int32_t r = 0; r < n; ++r)
            for (int32_t q = 0; q < n; ++q)
                for (int32_t s = 0; s < n; ++s) {
                    const size_t prqs = aim_kr_i4((size_t)n, (size_t)p, (size_t)r, (size_t)q, (size_t)s);
                    const size_t qspr = aim_kr_i4((size_t)n, (size_t)q, (size_t)s, (size_t)p, (size_t)r);
                    const double defect = hypot(re[prqs] - re[qspr], im[prqs] + im[qspr]);
                    if (defect > result) result = defect;
                }
    return result;
}

static double aim_kr_antisymmetry_defect_2(int32_t n, const double *re, const double *im)
{
    double result = 0.0;
    for (int32_t p = 0; p < n; ++p)
        for (int32_t r = 0; r < n; ++r)
            for (int32_t q = 0; q < n; ++q)
                for (int32_t s = 0; s < n; ++s) {
                    const size_t prqs = aim_kr_i4((size_t)n, (size_t)p, (size_t)r, (size_t)q, (size_t)s);
                    const size_t rpqs = aim_kr_i4((size_t)n, (size_t)r, (size_t)p, (size_t)q, (size_t)s);
                    const size_t prsq = aim_kr_i4((size_t)n, (size_t)p, (size_t)r, (size_t)s, (size_t)q);
                    const double d1 = hypot(re[prqs] + re[rpqs], im[prqs] + im[rpqs]);
                    const double d2 = hypot(re[prqs] + re[prsq], im[prqs] + im[prsq]);
                    if (d1 > result) result = d1;
                    if (d2 > result) result = d2;
                }
    return result;
}

static double aim_kr_tr_defect_2_map(
    int32_t n, const int32_t *partner, const double *phase_re, const double *phase_im,
    const double *re, const double *im)
{
    double result = 0.0;
    for (int32_t p = 0; p < n; ++p)
        for (int32_t r = 0; r < n; ++r)
            for (int32_t q = 0; q < n; ++q)
                for (int32_t s = 0; s < n; ++s) {
                    const size_t prqs = aim_kr_i4((size_t)n, (size_t)p, (size_t)r, (size_t)q, (size_t)s);
                    const size_t bpbrbqbs = aim_kr_i4((size_t)n, (size_t)partner[p], (size_t)partner[r],
                                                      (size_t)partner[q], (size_t)partner[s]);
                    double fr = phase_re[p] * phase_re[r] - phase_im[p] * phase_im[r];
                    double fi = phase_re[p] * phase_im[r] + phase_im[p] * phase_re[r];
                    const double qr = phase_re[q] * phase_re[s] - phase_im[q] * phase_im[s];
                    const double qi = phase_re[q] * phase_im[s] + phase_im[q] * phase_re[s];
                    const double product_re = fr * qr + fi * qi;
                    const double product_im = fi * qr - fr * qi;
                    const double want_re = product_re * re[prqs] + product_im * im[prqs];
                    const double want_im = product_im * re[prqs] - product_re * im[prqs];
                    const double defect = hypot(re[bpbrbqbs] - want_re, im[bpbrbqbs] - want_im);
                    if (defect > result) result = defect;
                }
    return result;
}

int32_t aim_gasscf_kr_project_tangent(
    int32_t n_kramers_pairs,
    const double *generator_re,
    const double *generator_im,
    double *tangent_re,
    double *tangent_im,
    double *discarded_frobenius_norm_out)
{
    if (n_kramers_pairs < 1 || !generator_re || !generator_im || !tangent_re || !tangent_im ||
        tangent_re == tangent_im || !discarded_frobenius_norm_out) return AIM_ERR_ARG;
    if (n_kramers_pairs > INT32_MAX / 2) return AIM_ERR_RANGE;
    const int32_t n = 2 * n_kramers_pairs;
    if ((size_t)n > SIZE_MAX / (size_t)n / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n2 = (size_t)n * (size_t)n;
    double *out_re = (double *)calloc(n2, sizeof(double));
    double *out_im = (double *)calloc(n2, sizeof(double));
    if (!out_re || !out_im) {
        free(out_re);
        free(out_im);
        return AIM_ERR_NOMEM;
    }
    if (!aim_kr_complex_arrays_finite(n2, generator_re, generator_im)) {
        free(out_re);
        free(out_im);
        return AIM_ERR_ARG;
    }

    double discarded2 = 0.0;
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q) {
            const int32_t bp = p ^ 1, bq = q ^ 1;
            const double sign = ((p & 1) == (q & 1)) ? 1.0 : -1.0;
            const size_t pq = aim_kr_i2((size_t)n, (size_t)p, (size_t)q);
            const size_t qp = aim_kr_i2((size_t)n, (size_t)q, (size_t)p);
            const size_t bpbq = aim_kr_i2((size_t)n, (size_t)bp, (size_t)bq);
            const size_t bqbp = aim_kr_i2((size_t)n, (size_t)bq, (size_t)bp);
            const double pr = 0.5 * (generator_re[pq] + sign * generator_re[bpbq]);
            const double pi = 0.5 * (generator_im[pq] - sign * generator_im[bpbq]);
            const double qr = 0.5 * (generator_re[qp] + sign * generator_re[bqbp]);
            const double qi = 0.5 * (generator_im[qp] - sign * generator_im[bqbp]);
            out_re[pq] = 0.5 * (pr - qr);
            out_im[pq] = 0.5 * (pi + qi);
            const double dr = generator_re[pq] - out_re[pq];
            const double di = generator_im[pq] - out_im[pq];
            discarded2 += dr * dr + di * di;
        }
    memcpy(tangent_re, out_re, n2 * sizeof(double));
    memcpy(tangent_im, out_im, n2 * sizeof(double));
    *discarded_frobenius_norm_out = sqrt(discarded2);
    free(out_re);
    free(out_im);
    return AIM_OK;
}

int32_t aim_gasscf_kr_project_tangent_map(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    const double *generator_re,
    const double *generator_im,
    double *tangent_re,
    double *tangent_im,
    double *discarded_frobenius_norm_out)
{
    if (n_spinors < 2 || n_spinors > 64 || (n_spinors & 1) != 0 || !time_reverse_partner ||
        !time_reverse_phase_re || !time_reverse_phase_im || !generator_re || !generator_im || !tangent_re ||
        !tangent_im || tangent_re == tangent_im || !discarded_frobenius_norm_out) return AIM_ERR_ARG;
    const size_t n = (size_t)n_spinors;
    if (n > SIZE_MAX / n / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n2 = n * n;
    if (!aim_kr_complex_arrays_finite(n2, generator_re, generator_im)) return AIM_ERR_ARG;
    for (int32_t p = 0; p < n_spinors; ++p) {
        const int32_t bp = time_reverse_partner[p];
        if (bp < 0 || bp >= n_spinors || time_reverse_partner[bp] != p || bp == p ||
            !isfinite(time_reverse_phase_re[p]) || !isfinite(time_reverse_phase_im[p]) ||
            fabs(hypot(time_reverse_phase_re[p], time_reverse_phase_im[p]) - 1.0) > 1e-10) return AIM_ERR_UNSUPPORTED;
        const double square_re = time_reverse_phase_re[p] * time_reverse_phase_re[bp] +
                                 time_reverse_phase_im[p] * time_reverse_phase_im[bp];
        const double square_im = time_reverse_phase_re[p] * time_reverse_phase_im[bp] -
                                 time_reverse_phase_im[p] * time_reverse_phase_re[bp];
        if (fabs(square_re + 1.0) > 1e-10 || fabs(square_im) > 1e-10) return AIM_ERR_UNSUPPORTED;
    }
    double *projected_re = (double *)malloc(n2 * sizeof(double));
    double *projected_im = (double *)malloc(n2 * sizeof(double));
    double *out_re = (double *)malloc(n2 * sizeof(double));
    double *out_im = (double *)malloc(n2 * sizeof(double));
    if (!projected_re || !projected_im || !out_re || !out_im) {
        free(projected_re); free(projected_im); free(out_re); free(out_im);
        return AIM_ERR_NOMEM;
    }
    for (int32_t p = 0; p < n_spinors; ++p)
        for (int32_t q = 0; q < n_spinors; ++q) {
            const int32_t bp = time_reverse_partner[p], bq = time_reverse_partner[q];
            const size_t pq = aim_kr_i2(n, (size_t)p, (size_t)q);
            const size_t bpbq = aim_kr_i2(n, (size_t)bp, (size_t)bq);
            const double fr = time_reverse_phase_re[bp] * time_reverse_phase_re[bq] +
                              time_reverse_phase_im[bp] * time_reverse_phase_im[bq];
            const double fi = time_reverse_phase_im[bp] * time_reverse_phase_re[bq] -
                              time_reverse_phase_re[bp] * time_reverse_phase_im[bq];
            const double tr_re = fr * generator_re[bpbq] + fi * generator_im[bpbq];
            const double tr_im = fi * generator_re[bpbq] - fr * generator_im[bpbq];
            projected_re[pq] = 0.5 * (generator_re[pq] + tr_re);
            projected_im[pq] = 0.5 * (generator_im[pq] + tr_im);
        }
    double discarded2 = 0.0;
    for (int32_t p = 0; p < n_spinors; ++p)
        for (int32_t q = 0; q < n_spinors; ++q) {
            const size_t pq = aim_kr_i2(n, (size_t)p, (size_t)q);
            const size_t qp = aim_kr_i2(n, (size_t)q, (size_t)p);
            out_re[pq] = 0.5 * (projected_re[pq] - projected_re[qp]);
            out_im[pq] = 0.5 * (projected_im[pq] + projected_im[qp]);
            const double dr = generator_re[pq] - out_re[pq];
            const double di = generator_im[pq] - out_im[pq];
            discarded2 += dr * dr + di * di;
        }
    memcpy(tangent_re, out_re, n2 * sizeof(double));
    memcpy(tangent_im, out_im, n2 * sizeof(double));
    *discarded_frobenius_norm_out = sqrt(discarded2);
    free(projected_re); free(projected_im); free(out_re); free(out_im);
    return AIM_OK;
}

int32_t aim_gasscf_kr_build_orbital_tangent_basis(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    const int32_t *orbital_space_by_spinor,
    int32_t max_basis,
    double tolerance,
    double *basis_re_out,
    double *basis_im_out,
    int32_t *n_basis_out)
{
    if (n_spinors < 2 || n_spinors > 64 || (n_spinors & 1) != 0 || !time_reverse_partner ||
        !time_reverse_phase_re || !time_reverse_phase_im || !orbital_space_by_spinor || max_basis < 1 ||
        !basis_re_out || !basis_im_out || basis_re_out == basis_im_out || !n_basis_out ||
        !isfinite(tolerance) || !(tolerance > 0.0)) return AIM_ERR_ARG;
    const size_t n = (size_t)n_spinors;
    if (n > SIZE_MAX / n / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n2 = n * n;
    if ((size_t)max_basis > SIZE_MAX / n2 / sizeof(double)) return AIM_ERR_RANGE;
    if (aim_kr_time_reverse_map_validate(n_spinors, time_reverse_partner, time_reverse_phase_re,
                                         time_reverse_phase_im, tolerance) != AIM_OK) return AIM_ERR_UNSUPPORTED;
    for (int32_t p = 0; p < n_spinors; ++p) {
        const int32_t bp = time_reverse_partner[p];
        if (bp < 0 || bp >= n_spinors || time_reverse_partner[bp] != p || bp == p ||
            orbital_space_by_spinor[p] != orbital_space_by_spinor[bp]) return AIM_ERR_UNSUPPORTED;
    }
    double *seed_re = (double *)calloc(n2, sizeof(double));
    double *seed_im = (double *)calloc(n2, sizeof(double));
    double *candidate_re = (double *)malloc(n2 * sizeof(double));
    double *candidate_im = (double *)malloc(n2 * sizeof(double));
    if (!seed_re || !seed_im || !candidate_re || !candidate_im) {
        free(seed_re); free(seed_im); free(candidate_re); free(candidate_im);
        return AIM_ERR_NOMEM;
    }
    int32_t n_basis = 0;
    int32_t rc = AIM_OK;
    for (int32_t p = 0; p < n_spinors && rc == AIM_OK; ++p)
        for (int32_t q = 0; q < n_spinors && rc == AIM_OK; ++q) {
            if (orbital_space_by_spinor[p] == orbital_space_by_spinor[q]) continue;
            for (int component = 0; component < 2 && rc == AIM_OK; ++component) {
                memset(seed_re, 0, n2 * sizeof(double));
                memset(seed_im, 0, n2 * sizeof(double));
                const size_t pq = aim_kr_i2(n, (size_t)p, (size_t)q);
                if (component == 0) seed_re[pq] = 1.0;
                else seed_im[pq] = 1.0;
                double discarded = 0.0;
                rc = aim_gasscf_kr_project_tangent_map(n_spinors, time_reverse_partner,
                                                       time_reverse_phase_re, time_reverse_phase_im,
                                                       seed_re, seed_im, candidate_re, candidate_im, &discarded);
                if (rc != AIM_OK) break;
                for (int pass = 0; pass < 2; ++pass)
                    for (int32_t b = 0; b < n_basis; ++b) {
                        const size_t off = (size_t)b * n2;
                        double dot = 0.0;
                        for (size_t ix = 0u; ix < n2; ++ix)
                            dot += candidate_re[ix] * basis_re_out[off + ix] +
                                   candidate_im[ix] * basis_im_out[off + ix];
                        for (size_t ix = 0u; ix < n2; ++ix) {
                            candidate_re[ix] -= dot * basis_re_out[off + ix];
                            candidate_im[ix] -= dot * basis_im_out[off + ix];
                        }
                    }
                double norm2 = 0.0;
                for (size_t ix = 0u; ix < n2; ++ix)
                    norm2 += candidate_re[ix] * candidate_re[ix] + candidate_im[ix] * candidate_im[ix];
                const double norm = sqrt(norm2);
                if (norm <= tolerance) continue;
                if (n_basis >= max_basis) {
                    rc = AIM_ERR_RANGE;
                    break;
                }
                const size_t off = (size_t)n_basis * n2;
                for (size_t ix = 0u; ix < n2; ++ix) {
                    basis_re_out[off + ix] = candidate_re[ix] / norm;
                    basis_im_out[off + ix] = candidate_im[ix] / norm;
                }
                ++n_basis;
            }
        }
    if (rc == AIM_OK) *n_basis_out = n_basis;
    free(seed_re); free(seed_im); free(candidate_re); free(candidate_im);
    return rc;
}

int32_t aim_gasscf_kr_average_rdms(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    int32_t n_states,
    const double *weights,
    const double *gamma1_re_by_state,
    const double *gamma1_im_by_state,
    const double *gamma2_re_by_state,
    const double *gamma2_im_by_state,
    double *gamma1_re_out,
    double *gamma1_im_out,
    double *gamma2_re_out,
    double *gamma2_im_out,
    double tolerance,
    double *time_reversal_defect_out)
{
    if (n_spinors < 2 || n_spinors > 64 || (n_spinors & 1) != 0 || !time_reverse_partner ||
        !time_reverse_phase_re || !time_reverse_phase_im || n_states < 1 || !weights ||
        !gamma1_re_by_state || !gamma1_im_by_state ||
        !gamma1_re_out || !gamma1_im_out || !isfinite(tolerance) || !(tolerance > 0.0) ||
        !time_reversal_defect_out || ((gamma2_re_by_state == NULL) != (gamma2_im_by_state == NULL)) ||
        ((gamma2_re_by_state == NULL) != (gamma2_re_out == NULL)) ||
        ((gamma2_im_by_state == NULL) != (gamma2_im_out == NULL)) || gamma1_re_out == gamma1_im_out ||
        (gamma2_re_out && gamma2_re_out == gamma2_im_out)) return AIM_ERR_ARG;
    const int32_t n = n_spinors;
    if ((size_t)n > SIZE_MAX / (size_t)n / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n2 = (size_t)n * (size_t)n;
    if (n2 > SIZE_MAX / (size_t)n2 / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n4 = n2 * n2;
    if (aim_kr_time_reverse_map_validate(n, time_reverse_partner, time_reverse_phase_re,
                                         time_reverse_phase_im, tolerance) != AIM_OK) return AIM_ERR_UNSUPPORTED;
    if ((size_t)n_states > SIZE_MAX / n2 || (gamma2_re_by_state && (size_t)n_states > SIZE_MAX / n4))
        return AIM_ERR_RANGE;
    const size_t state_n2 = (size_t)n_states * n2;
    const size_t state_n4 = gamma2_re_by_state ? (size_t)n_states * n4 : 0u;
    if (gamma1_re_by_state == gamma1_im_by_state ||
        (gamma2_re_by_state && gamma2_re_by_state == gamma2_im_by_state) ||
        !aim_kr_complex_arrays_finite(state_n2, gamma1_re_by_state, gamma1_im_by_state) ||
        (gamma2_re_by_state && !aim_kr_complex_arrays_finite(state_n4, gamma2_re_by_state, gamma2_im_by_state)))
        return AIM_ERR_ARG;
    double weight_sum = 0.0;
    for (int32_t state = 0; state < n_states; ++state) {
        if (!isfinite(weights[state]) || weights[state] < 0.0) return AIM_ERR_ARG;
        weight_sum += weights[state];
    }
    if (fabs(weight_sum - 1.0) > tolerance) return AIM_ERR_ARG;

    memset(gamma1_re_out, 0, n2 * sizeof(double));
    memset(gamma1_im_out, 0, n2 * sizeof(double));
    if (gamma2_re_out) {
        memset(gamma2_re_out, 0, n4 * sizeof(double));
        memset(gamma2_im_out, 0, n4 * sizeof(double));
    }
    for (int32_t state = 0; state < n_states; ++state) {
        const double weight = weights[state];
        const size_t off2 = (size_t)state * n2;
        for (size_t i = 0u; i < n2; ++i) {
            gamma1_re_out[i] += weight * gamma1_re_by_state[off2 + i];
            gamma1_im_out[i] += weight * gamma1_im_by_state[off2 + i];
        }
        if (gamma2_re_out) {
            const size_t off4 = (size_t)state * n4;
            for (size_t i = 0u; i < n4; ++i) {
                gamma2_re_out[i] += weight * gamma2_re_by_state[off4 + i];
                gamma2_im_out[i] += weight * gamma2_im_by_state[off4 + i];
            }
        }
    }
    if (!aim_kr_complex_arrays_finite(n2, gamma1_re_out, gamma1_im_out) ||
        (gamma2_re_out && !aim_kr_complex_arrays_finite(n4, gamma2_re_out, gamma2_im_out))) return AIM_ERR_PRECISION;

    const double scale1 = fmax(1.0, aim_kr_max_abs(n2, gamma1_re_out, gamma1_im_out));
    const double tr1 = aim_kr_tr_defect_1_map(n, time_reverse_partner, time_reverse_phase_re,
                                              time_reverse_phase_im, gamma1_re_out, gamma1_im_out);
    double defect = tr1;
    if (aim_kr_hermitian_defect_1(n, gamma1_re_out, gamma1_im_out) > tolerance * scale1) return AIM_ERR_PRECISION;
    if (tr1 > tolerance * scale1) {
        *time_reversal_defect_out = tr1;
        return AIM_ERR_UNSUPPORTED;
    }
    if (gamma2_re_out) {
        const double scale2 = fmax(1.0, aim_kr_max_abs(n4, gamma2_re_out, gamma2_im_out));
        const double tr2 = aim_kr_tr_defect_2_map(n, time_reverse_partner, time_reverse_phase_re,
                                                  time_reverse_phase_im, gamma2_re_out, gamma2_im_out);
        if (tr2 > defect) defect = tr2;
        if (aim_kr_hermitian_defect_2(n, gamma2_re_out, gamma2_im_out) > tolerance * scale2 ||
            aim_kr_antisymmetry_defect_2(n, gamma2_re_out, gamma2_im_out) > tolerance * scale2)
            return AIM_ERR_PRECISION;
        if (tr2 > tolerance * scale2) {
            *time_reversal_defect_out = defect;
            return AIM_ERR_UNSUPPORTED;
        }
    }
    *time_reversal_defect_out = defect;
    return AIM_OK;
}

static int aim_kr_popcount64(uint64_t value)
{
    int count = 0;
    while (value != 0u) {
        value &= value - UINT64_C(1);
        ++count;
    }
    return count;
}

static size_t aim_kr_det_hash(uint64_t determinant, size_t capacity)
{
    determinant ^= determinant >> 30;
    determinant *= UINT64_C(0xbf58476d1ce4e5b9);
    determinant ^= determinant >> 27;
    determinant *= UINT64_C(0x94d049bb133111eb);
    determinant ^= determinant >> 31;
    return (size_t)(determinant % (uint64_t)capacity);
}

static int32_t aim_kr_det_find(
    uint64_t determinant, size_t capacity, const uint64_t *keys, const int32_t *values, const uint8_t *used)
{
    size_t slot = aim_kr_det_hash(determinant, capacity);
    for (size_t probe = 0u; probe < capacity; ++probe) {
        if (!used[slot]) return -1;
        if (keys[slot] == determinant) return values[slot];
        if (++slot == capacity) slot = 0u;
    }
    return -1;
}

int32_t aim_gasscf_kr_ci_transition_rdm1(
    int32_t n_spinors,
    int32_t n_determinants,
    const uint64_t *determinants,
    const double *bra_re,
    const double *bra_im,
    const double *ket_re,
    const double *ket_im,
    double *gamma_re_out,
    double *gamma_im_out)
{
    if (n_spinors < 2 || n_spinors > 64 || (n_spinors & 1) != 0 || n_determinants < 1 || !determinants ||
        !bra_re || !bra_im || !ket_re || !ket_im || !gamma_re_out || !gamma_im_out ||
        gamma_re_out == gamma_im_out || gamma_re_out == bra_re || gamma_re_out == bra_im ||
        gamma_re_out == ket_re || gamma_re_out == ket_im || gamma_im_out == bra_re ||
        gamma_im_out == bra_im || gamma_im_out == ket_re || gamma_im_out == ket_im) return AIM_ERR_ARG;
    if ((size_t)n_spinors > SIZE_MAX / (size_t)n_spinors / sizeof(double) ||
        (size_t)n_determinants > SIZE_MAX / 2u) return AIM_ERR_RANGE;
    const size_t n2 = (size_t)n_spinors * (size_t)n_spinors;
    const size_t capacity = (size_t)n_determinants * 2u;
    if (capacity > SIZE_MAX / sizeof(uint64_t) || capacity > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    if (!aim_kr_complex_arrays_finite((size_t)n_determinants, bra_re, bra_im) ||
        !aim_kr_complex_arrays_finite((size_t)n_determinants, ket_re, ket_im)) return AIM_ERR_ARG;

    const uint64_t valid_mask = n_spinors == 64 ? UINT64_MAX : ((UINT64_C(1) << n_spinors) - UINT64_C(1));
    const int electron_count = aim_kr_popcount64(determinants[0]);
    uint64_t *keys = (uint64_t *)calloc(capacity, sizeof(uint64_t));
    int32_t *values = (int32_t *)malloc(capacity * sizeof(int32_t));
    uint8_t *used = (uint8_t *)calloc(capacity, sizeof(uint8_t));
    if (!keys || !values || !used) {
        free(keys); free(values); free(used);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_OK;
    for (int32_t det = 0; det < n_determinants; ++det) {
        const uint64_t bits = determinants[det];
        if ((bits & ~valid_mask) != 0u || aim_kr_popcount64(bits) != electron_count) {
            rc = AIM_ERR_ARG;
            break;
        }
        size_t slot = aim_kr_det_hash(bits, capacity);
        while (used[slot] && keys[slot] != bits) {
            if (++slot == capacity) slot = 0u;
        }
        if (used[slot]) {
            rc = AIM_ERR_ARG;
            break;
        }
        used[slot] = 1u;
        keys[slot] = bits;
        values[slot] = det;
    }
    if (rc == AIM_OK) {
        memset(gamma_re_out, 0, n2 * sizeof(double));
        memset(gamma_im_out, 0, n2 * sizeof(double));
        for (int32_t ket = 0; ket < n_determinants; ++ket) {
            const uint64_t ket_bits = determinants[ket];
            for (int32_t q = 0; q < n_spinors; ++q) {
                const uint64_t qbit = UINT64_C(1) << q;
                if ((ket_bits & qbit) == 0u) continue;
                const uint64_t qlower = q == 0 ? UINT64_C(0) : ((UINT64_C(1) << q) - UINT64_C(1));
                const uint64_t removed = ket_bits & ~qbit;
                const double sign_q = (aim_kr_popcount64(ket_bits & qlower) & 1) ? -1.0 : 1.0;
                for (int32_t p = 0; p < n_spinors; ++p) {
                    const uint64_t pbit = UINT64_C(1) << p;
                    if (p != q && (removed & pbit) != 0u) continue;
                    const uint64_t plower = p == 0 ? UINT64_C(0) : ((UINT64_C(1) << p) - UINT64_C(1));
                    const double sign_p = (aim_kr_popcount64(removed & plower) & 1) ? -1.0 : 1.0;
                    const uint64_t target = removed | pbit;
                    const int32_t bra = aim_kr_det_find(target, capacity, keys, values, used);
                    if (bra < 0) continue;
                    const double sign = sign_q * sign_p;
                    const double rr = sign * (bra_re[bra] * ket_re[ket] + bra_im[bra] * ket_im[ket]);
                    const double ri = sign * (bra_re[bra] * ket_im[ket] - bra_im[bra] * ket_re[ket]);
                    const size_t pq = aim_kr_i2((size_t)n_spinors, (size_t)p, (size_t)q);
                    gamma_re_out[pq] += rr;
                    gamma_im_out[pq] += ri;
                }
            }
        }
        if (!aim_kr_complex_arrays_finite(n2, gamma_re_out, gamma_im_out)) rc = AIM_ERR_PRECISION;
    }
    free(keys); free(values); free(used);
    return rc;
}

int32_t aim_gasscf_kr_ci_transition_rdm2(
    int32_t n_spinors,
    int32_t n_determinants,
    const uint64_t *determinants,
    const double *bra_re,
    const double *bra_im,
    const double *ket_re,
    const double *ket_im,
    double *gamma2_re_out,
    double *gamma2_im_out)
{
    if (n_spinors < 2 || n_spinors > 64 || (n_spinors & 1) != 0 || n_determinants < 1 || !determinants ||
        !bra_re || !bra_im || !ket_re || !ket_im || !gamma2_re_out || !gamma2_im_out ||
        gamma2_re_out == gamma2_im_out || gamma2_re_out == bra_re || gamma2_re_out == bra_im ||
        gamma2_re_out == ket_re || gamma2_re_out == ket_im || gamma2_im_out == bra_re ||
        gamma2_im_out == bra_im || gamma2_im_out == ket_re || gamma2_im_out == ket_im) return AIM_ERR_ARG;
    if ((size_t)n_spinors > SIZE_MAX / (size_t)n_spinors / sizeof(double) ||
        (size_t)n_determinants > SIZE_MAX / 2u) return AIM_ERR_RANGE;
    const size_t n2 = (size_t)n_spinors * (size_t)n_spinors;
    if (n2 > SIZE_MAX / n2 / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n4 = n2 * n2;
    const size_t capacity = (size_t)n_determinants * 2u;
    if (capacity > SIZE_MAX / sizeof(uint64_t) || capacity > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    if (!aim_kr_complex_arrays_finite((size_t)n_determinants, bra_re, bra_im) ||
        !aim_kr_complex_arrays_finite((size_t)n_determinants, ket_re, ket_im)) return AIM_ERR_ARG;

    const uint64_t valid_mask = n_spinors == 64 ? UINT64_MAX : ((UINT64_C(1) << n_spinors) - UINT64_C(1));
    const int electron_count = aim_kr_popcount64(determinants[0]);
    uint64_t *keys = (uint64_t *)calloc(capacity, sizeof(uint64_t));
    int32_t *values = (int32_t *)malloc(capacity * sizeof(int32_t));
    uint8_t *used = (uint8_t *)calloc(capacity, sizeof(uint8_t));
    if (!keys || !values || !used) {
        free(keys); free(values); free(used);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_OK;
    for (int32_t det = 0; det < n_determinants; ++det) {
        const uint64_t bits = determinants[det];
        if ((bits & ~valid_mask) != 0u || aim_kr_popcount64(bits) != electron_count) {
            rc = AIM_ERR_ARG;
            break;
        }
        size_t slot = aim_kr_det_hash(bits, capacity);
        while (used[slot] && keys[slot] != bits) {
            if (++slot == capacity) slot = 0u;
        }
        if (used[slot]) {
            rc = AIM_ERR_ARG;
            break;
        }
        used[slot] = 1u;
        keys[slot] = bits;
        values[slot] = det;
    }
    if (rc == AIM_OK) {
        memset(gamma2_re_out, 0, n4 * sizeof(double));
        memset(gamma2_im_out, 0, n4 * sizeof(double));
        for (int32_t ket = 0; ket < n_determinants; ++ket) {
            const uint64_t ket_bits = determinants[ket];
            for (int32_t q = 0; q < n_spinors; ++q) {
                const uint64_t qbit = UINT64_C(1) << q;
                if ((ket_bits & qbit) == 0u) continue;
                const uint64_t qlower = q == 0 ? UINT64_C(0) : ((UINT64_C(1) << q) - UINT64_C(1));
                const uint64_t after_q = ket_bits & ~qbit;
                const double sign_q = (aim_kr_popcount64(ket_bits & qlower) & 1) ? -1.0 : 1.0;
                for (int32_t s = 0; s < n_spinors; ++s) {
                    const uint64_t sbit = UINT64_C(1) << s;
                    if ((after_q & sbit) == 0u) continue;
                    const uint64_t slower = s == 0 ? UINT64_C(0) : ((UINT64_C(1) << s) - UINT64_C(1));
                    const uint64_t after_s = after_q & ~sbit;
                    const double sign_s = (aim_kr_popcount64(after_q & slower) & 1) ? -1.0 : 1.0;
                    for (int32_t r = 0; r < n_spinors; ++r) {
                        const uint64_t rbit = UINT64_C(1) << r;
                        if ((after_s & rbit) != 0u) continue;
                        const uint64_t rlower = r == 0 ? UINT64_C(0) : ((UINT64_C(1) << r) - UINT64_C(1));
                        const uint64_t after_r = after_s | rbit;
                        const double sign_r = (aim_kr_popcount64(after_s & rlower) & 1) ? -1.0 : 1.0;
                        for (int32_t p = 0; p < n_spinors; ++p) {
                            const uint64_t pbit = UINT64_C(1) << p;
                            if ((after_r & pbit) != 0u) continue;
                            const uint64_t plower = p == 0 ? UINT64_C(0) : ((UINT64_C(1) << p) - UINT64_C(1));
                            const double sign_p = (aim_kr_popcount64(after_r & plower) & 1) ? -1.0 : 1.0;
                            const uint64_t target = after_r | pbit;
                            const int32_t bra = aim_kr_det_find(target, capacity, keys, values, used);
                            if (bra < 0) continue;
                            const double sign = sign_q * sign_s * sign_r * sign_p;
                            const double rr = sign * (bra_re[bra] * ket_re[ket] + bra_im[bra] * ket_im[ket]);
                            const double ri = sign * (bra_re[bra] * ket_im[ket] - bra_im[bra] * ket_re[ket]);
                            const size_t prqs = aim_kr_i4((size_t)n_spinors, (size_t)p, (size_t)r,
                                                          (size_t)q, (size_t)s);
                            gamma2_re_out[prqs] += rr;
                            gamma2_im_out[prqs] += ri;
                        }
                    }
                }
            }
        }
        if (!aim_kr_complex_arrays_finite(n4, gamma2_re_out, gamma2_im_out)) rc = AIM_ERR_PRECISION;
    }
    free(keys); free(values); free(used);
    return rc;
}

int32_t aim_gasscf_kr_ci_build_hamiltonian(
    int32_t n_spinors,
    int32_t n_determinants,
    const uint64_t *determinants,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    double tolerance,
    double *hamiltonian_re_out,
    double *hamiltonian_im_out)
{
    if (n_spinors < 2 || n_spinors > 64 || (n_spinors & 1) != 0 || n_determinants < 1 || !determinants ||
        !h_re || !h_im || !hamiltonian_re_out || !hamiltonian_im_out || hamiltonian_re_out == hamiltonian_im_out ||
        !isfinite(tolerance) || !(tolerance > 0.0) || ((g_re == NULL) != (g_im == NULL))) return AIM_ERR_ARG;
    if ((size_t)n_spinors > SIZE_MAX / (size_t)n_spinors / sizeof(double) ||
        (size_t)n_determinants > SIZE_MAX / (size_t)n_determinants / sizeof(double) ||
        (size_t)n_determinants > SIZE_MAX / 2u) return AIM_ERR_RANGE;
    const size_t n2 = (size_t)n_spinors * (size_t)n_spinors;
    if (n2 > SIZE_MAX / n2 / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n4 = n2 * n2;
    const size_t nd = (size_t)n_determinants;
    const size_t nd2 = nd * nd;
    const size_t capacity = nd * 2u;
    if (capacity > SIZE_MAX / sizeof(uint64_t) || capacity > SIZE_MAX / sizeof(int32_t) ||
        !aim_kr_complex_arrays_finite(n2, h_re, h_im) ||
        (g_re && !aim_kr_complex_arrays_finite(n4, g_re, g_im))) return AIM_ERR_ARG;
    const double h_scale = fmax(1.0, aim_kr_max_abs(n2, h_re, h_im));
    if (aim_kr_hermitian_defect_1(n_spinors, h_re, h_im) > tolerance * h_scale) return AIM_ERR_PRECISION;
    if (g_re) {
        const double g_scale = fmax(1.0, aim_kr_max_abs(n4, g_re, g_im));
        if (aim_kr_hermitian_defect_2(n_spinors, g_re, g_im) > tolerance * g_scale ||
            aim_kr_antisymmetry_defect_2(n_spinors, g_re, g_im) > tolerance * g_scale) return AIM_ERR_PRECISION;
    }
    if (hamiltonian_re_out == h_re || hamiltonian_re_out == h_im || hamiltonian_im_out == h_re ||
        hamiltonian_im_out == h_im || (g_re && (hamiltonian_re_out == g_re || hamiltonian_re_out == g_im ||
                                                hamiltonian_im_out == g_re || hamiltonian_im_out == g_im)))
        return AIM_ERR_ARG;

    const uint64_t valid_mask = n_spinors == 64 ? UINT64_MAX : ((UINT64_C(1) << n_spinors) - UINT64_C(1));
    const int electron_count = aim_kr_popcount64(determinants[0]);
    uint64_t *keys = (uint64_t *)calloc(capacity, sizeof(uint64_t));
    int32_t *values = (int32_t *)malloc(capacity * sizeof(int32_t));
    uint8_t *used = (uint8_t *)calloc(capacity, sizeof(uint8_t));
    if (!keys || !values || !used) {
        free(keys); free(values); free(used);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_OK;
    for (int32_t det = 0; det < n_determinants; ++det) {
        const uint64_t bits = determinants[det];
        if ((bits & ~valid_mask) != 0u || aim_kr_popcount64(bits) != electron_count) {
            rc = AIM_ERR_ARG;
            break;
        }
        size_t slot = aim_kr_det_hash(bits, capacity);
        while (used[slot] && keys[slot] != bits) {
            if (++slot == capacity) slot = 0u;
        }
        if (used[slot]) {
            rc = AIM_ERR_ARG;
            break;
        }
        used[slot] = 1u;
        keys[slot] = bits;
        values[slot] = det;
    }
    if (rc == AIM_OK) {
        memset(hamiltonian_re_out, 0, nd2 * sizeof(double));
        memset(hamiltonian_im_out, 0, nd2 * sizeof(double));
        for (int32_t ket = 0; ket < n_determinants; ++ket) {
            const uint64_t ket_bits = determinants[ket];
            for (int32_t q = 0; q < n_spinors; ++q) {
                const uint64_t qbit = UINT64_C(1) << q;
                if ((ket_bits & qbit) == 0u) continue;
                const uint64_t qlower = q == 0 ? UINT64_C(0) : ((UINT64_C(1) << q) - UINT64_C(1));
                const uint64_t after_q = ket_bits & ~qbit;
                const double sign_q = (aim_kr_popcount64(ket_bits & qlower) & 1) ? -1.0 : 1.0;
                for (int32_t p = 0; p < n_spinors; ++p) {
                    const uint64_t pbit = UINT64_C(1) << p;
                    if (p != q && (after_q & pbit) != 0u) continue;
                    const uint64_t plower = p == 0 ? UINT64_C(0) : ((UINT64_C(1) << p) - UINT64_C(1));
                    const double sign_p = (aim_kr_popcount64(after_q & plower) & 1) ? -1.0 : 1.0;
                    const uint64_t target = after_q | pbit;
                    const int32_t bra = aim_kr_det_find(target, capacity, keys, values, used);
                    if (bra < 0) continue;
                    const size_t hpq = aim_kr_i2((size_t)n_spinors, (size_t)p, (size_t)q);
                    const size_t hb = (size_t)bra * nd + (size_t)ket;
                    const double sign = sign_q * sign_p;
                    hamiltonian_re_out[hb] += sign * h_re[hpq];
                    hamiltonian_im_out[hb] += sign * h_im[hpq];
                }
            }
            if (!g_re) continue;
            for (int32_t q = 0; q < n_spinors; ++q) {
                const uint64_t qbit = UINT64_C(1) << q;
                if ((ket_bits & qbit) == 0u) continue;
                const uint64_t qlower = q == 0 ? UINT64_C(0) : ((UINT64_C(1) << q) - UINT64_C(1));
                const uint64_t after_q = ket_bits & ~qbit;
                const double sign_q = (aim_kr_popcount64(ket_bits & qlower) & 1) ? -1.0 : 1.0;
                for (int32_t s = 0; s < n_spinors; ++s) {
                    const uint64_t sbit = UINT64_C(1) << s;
                    if ((after_q & sbit) == 0u) continue;
                    const uint64_t slower = s == 0 ? UINT64_C(0) : ((UINT64_C(1) << s) - UINT64_C(1));
                    const uint64_t after_s = after_q & ~sbit;
                    const double sign_s = (aim_kr_popcount64(after_q & slower) & 1) ? -1.0 : 1.0;
                    for (int32_t r = 0; r < n_spinors; ++r) {
                        const uint64_t rbit = UINT64_C(1) << r;
                        if ((after_s & rbit) != 0u) continue;
                        const uint64_t rlower = r == 0 ? UINT64_C(0) : ((UINT64_C(1) << r) - UINT64_C(1));
                        const uint64_t after_r = after_s | rbit;
                        const double sign_r = (aim_kr_popcount64(after_s & rlower) & 1) ? -1.0 : 1.0;
                        for (int32_t p = 0; p < n_spinors; ++p) {
                            const uint64_t pbit = UINT64_C(1) << p;
                            if ((after_r & pbit) != 0u) continue;
                            const uint64_t plower = p == 0 ? UINT64_C(0) : ((UINT64_C(1) << p) - UINT64_C(1));
                            const double sign_p = (aim_kr_popcount64(after_r & plower) & 1) ? -1.0 : 1.0;
                            const uint64_t target = after_r | pbit;
                            const int32_t bra = aim_kr_det_find(target, capacity, keys, values, used);
                            if (bra < 0) continue;
                            const size_t gprqs = aim_kr_i4((size_t)n_spinors, (size_t)p, (size_t)r,
                                                           (size_t)q, (size_t)s);
                            const size_t hb = (size_t)bra * nd + (size_t)ket;
                            const double sign = 0.25 * sign_q * sign_s * sign_r * sign_p;
                            hamiltonian_re_out[hb] += sign * g_re[gprqs];
                            hamiltonian_im_out[hb] += sign * g_im[gprqs];
                        }
                    }
                }
            }
        }
        if (!aim_kr_complex_arrays_finite(nd2, hamiltonian_re_out, hamiltonian_im_out)) rc = AIM_ERR_PRECISION;
        double scale = fmax(1.0, aim_kr_max_abs(nd2, hamiltonian_re_out, hamiltonian_im_out));
        double defect = 0.0;
        for (size_t i = 0u; i < nd; ++i)
            for (size_t j = 0u; j < nd; ++j) {
                const size_t ij = i * nd + j, ji = j * nd + i;
                const double d = hypot(hamiltonian_re_out[ij] - hamiltonian_re_out[ji],
                                       hamiltonian_im_out[ij] + hamiltonian_im_out[ji]);
                if (d > defect) defect = d;
            }
        if (defect > tolerance * scale) rc = AIM_ERR_PRECISION;
    }
    free(keys); free(values); free(used);
    return rc;
}

int32_t aim_gasscf_kr_ci_build_time_reverse_map(
    int32_t n_spinors,
    int32_t n_determinants,
    const uint64_t *determinants,
    const int32_t *spinor_time_reverse_partner,
    const double *spinor_time_reverse_phase_re,
    const double *spinor_time_reverse_phase_im,
    int32_t *det_time_reverse_partner_out,
    double *det_time_reverse_phase_re_out,
    double *det_time_reverse_phase_im_out)
{
    if (n_spinors < 2 || n_spinors > 64 || (n_spinors & 1) != 0 || n_determinants < 1 || !determinants ||
        !spinor_time_reverse_partner || !spinor_time_reverse_phase_re || !spinor_time_reverse_phase_im ||
        !det_time_reverse_partner_out || !det_time_reverse_phase_re_out || !det_time_reverse_phase_im_out ||
        det_time_reverse_partner_out == (const int32_t *)determinants ||
        det_time_reverse_phase_re_out == det_time_reverse_phase_im_out) return AIM_ERR_ARG;
    if ((size_t)n_determinants > SIZE_MAX / 2u) return AIM_ERR_RANGE;
    const size_t capacity = (size_t)n_determinants * 2u;
    if (capacity > SIZE_MAX / sizeof(uint64_t) || capacity > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    for (int32_t p = 0; p < n_spinors; ++p) {
        const int32_t partner = spinor_time_reverse_partner[p];
        if (partner < 0 || partner >= n_spinors || spinor_time_reverse_partner[partner] != p ||
            !isfinite(spinor_time_reverse_phase_re[p]) || !isfinite(spinor_time_reverse_phase_im[p]) ||
            fabs(hypot(spinor_time_reverse_phase_re[p], spinor_time_reverse_phase_im[p]) - 1.0) > 1e-10)
            return AIM_ERR_UNSUPPORTED;
        const double square_re = spinor_time_reverse_phase_re[p] * spinor_time_reverse_phase_re[partner] +
                                 spinor_time_reverse_phase_im[p] * spinor_time_reverse_phase_im[partner];
        const double square_im = spinor_time_reverse_phase_re[p] * spinor_time_reverse_phase_im[partner] -
                                 spinor_time_reverse_phase_im[p] * spinor_time_reverse_phase_re[partner];
        if (fabs(square_re + 1.0) > 1e-10 || fabs(square_im) > 1e-10 || partner == p) return AIM_ERR_UNSUPPORTED;
    }
    uint64_t *keys = (uint64_t *)calloc(capacity, sizeof(uint64_t));
    int32_t *values = (int32_t *)malloc(capacity * sizeof(int32_t));
    uint8_t *used = (uint8_t *)calloc(capacity, sizeof(uint8_t));
    if (!keys || !values || !used) {
        free(keys); free(values); free(used);
        return AIM_ERR_NOMEM;
    }
    const uint64_t valid_mask = n_spinors == 64 ? UINT64_MAX : ((UINT64_C(1) << n_spinors) - UINT64_C(1));
    const int electron_count = aim_kr_popcount64(determinants[0]);
    int32_t rc = AIM_OK;
    for (int32_t det = 0; det < n_determinants; ++det) {
        const uint64_t bits = determinants[det];
        if ((bits & ~valid_mask) != 0u || aim_kr_popcount64(bits) != electron_count) {
            rc = AIM_ERR_ARG;
            break;
        }
        size_t slot = aim_kr_det_hash(bits, capacity);
        while (used[slot] && keys[slot] != bits) {
            if (++slot == capacity) slot = 0u;
        }
        if (used[slot]) {
            rc = AIM_ERR_ARG;
            break;
        }
        used[slot] = 1u;
        keys[slot] = bits;
        values[slot] = det;
    }
    if (rc == AIM_OK) {
        for (int32_t det = 0; det < n_determinants; ++det) {
            const uint64_t bits = determinants[det];
            uint64_t image = 0u;
            uint64_t mapped_before = 0u;
            double phase_re = 1.0, phase_im = 0.0;
            int inversions = 0;
            for (int32_t p = 0; p < n_spinors; ++p) {
                if ((bits & (UINT64_C(1) << p)) == 0u) continue;
                const int32_t partner = spinor_time_reverse_partner[p];
                uint64_t greater_mask = 0u;
                if (partner < n_spinors - 1) {
                    const uint64_t low_through_partner = (UINT64_C(1) << (partner + 1)) - UINT64_C(1);
                    greater_mask = ~low_through_partner;
                }
                inversions += aim_kr_popcount64(mapped_before & greater_mask);
                mapped_before |= UINT64_C(1) << partner;
                image |= UINT64_C(1) << partner;
                const double next_re = phase_re * spinor_time_reverse_phase_re[p] -
                                       phase_im * spinor_time_reverse_phase_im[p];
                const double next_im = phase_re * spinor_time_reverse_phase_im[p] +
                                       phase_im * spinor_time_reverse_phase_re[p];
                phase_re = next_re;
                phase_im = next_im;
            }
            if (inversions & 1) {
                phase_re = -phase_re;
                phase_im = -phase_im;
            }
            const int32_t partner_det = aim_kr_det_find(image, capacity, keys, values, used);
            if (partner_det < 0) {
                rc = AIM_ERR_UNSUPPORTED;
                break;
            }
            det_time_reverse_partner_out[det] = partner_det;
            det_time_reverse_phase_re_out[det] = phase_re;
            det_time_reverse_phase_im_out[det] = phase_im;
        }
        if (rc == AIM_OK) {
            const double expected = (electron_count & 1) ? -1.0 : 1.0;
            for (int32_t det = 0; det < n_determinants; ++det) {
                const int32_t partner_det = det_time_reverse_partner_out[det];
                if (partner_det < 0 || partner_det >= n_determinants ||
                    det_time_reverse_partner_out[partner_det] != det) {
                    rc = AIM_ERR_PRECISION;
                    break;
                }
                const double square_im = det_time_reverse_phase_re_out[det] *
                                             det_time_reverse_phase_im_out[partner_det] -
                                         det_time_reverse_phase_im_out[det] *
                                             det_time_reverse_phase_re_out[partner_det];
                const double corrected_re = det_time_reverse_phase_re_out[det] *
                                                det_time_reverse_phase_re_out[partner_det] +
                                            det_time_reverse_phase_im_out[det] *
                                                det_time_reverse_phase_im_out[partner_det];
                if (fabs(corrected_re - expected) > 1e-10 || fabs(square_im) > 1e-10) {
                    rc = AIM_ERR_PRECISION;
                    break;
                }
            }
        }
    }
    free(keys); free(values); free(used);
    return rc;
}

typedef struct aim_kr_gas_enum_ctx {
    int32_t n_gas;
    int32_t max_determinants;
    int32_t n_determinants;
    int32_t capacity;
    int32_t active_electrons;
    const int32_t *pair_first;
    const int32_t *pair_second;
    const int32_t *gas_norb;
    const int32_t *cum_min;
    const int32_t *cum_max;
    const int32_t *group_offset;
    const int32_t *group_pairs;
    uint64_t core_bits;
    uint64_t *determinants;
    int32_t status;
} aim_kr_gas_enum_ctx;

static void aim_kr_gas_enum_group(
    aim_kr_gas_enum_ctx *ctx,
    int32_t gas,
    int32_t pair_offset,
    int32_t electrons_in_group,
    int32_t cumulative_electrons,
    uint64_t active_bits)
{
    if (ctx->status != AIM_OK) return;
    if (gas == ctx->n_gas) {
        if (cumulative_electrons != ctx->active_electrons) return;
        if (ctx->n_determinants >= ctx->max_determinants) {
            ctx->status = AIM_ERR_RANGE;
            return;
        }
        if (ctx->n_determinants == ctx->capacity) {
            int32_t next = ctx->capacity > INT32_MAX / 2 ? ctx->max_determinants : 2 * ctx->capacity;
            if (next > ctx->max_determinants) next = ctx->max_determinants;
            if (next <= ctx->capacity || (size_t)next > SIZE_MAX / sizeof(uint64_t)) {
                ctx->status = AIM_ERR_RANGE;
                return;
            }
            uint64_t *grown = (uint64_t *)realloc(ctx->determinants, (size_t)next * sizeof(uint64_t));
            if (!grown) {
                ctx->status = AIM_ERR_NOMEM;
                return;
            }
            ctx->determinants = grown;
            ctx->capacity = next;
        }
        ctx->determinants[ctx->n_determinants++] = ctx->core_bits | active_bits;
        return;
    }
    if (pair_offset == ctx->gas_norb[gas]) {
        const int32_t next_cumulative = cumulative_electrons + electrons_in_group;
        if (next_cumulative < ctx->cum_min[gas] || next_cumulative > ctx->cum_max[gas]) return;
        aim_kr_gas_enum_group(ctx, gas + 1, 0, 0, next_cumulative, active_bits);
        return;
    }

    const int32_t pair = ctx->group_pairs[ctx->group_offset[gas] + pair_offset];
    const uint64_t first = UINT64_C(1) << ctx->pair_first[pair];
    const uint64_t second = UINT64_C(1) << ctx->pair_second[pair];
    aim_kr_gas_enum_group(ctx, gas, pair_offset + 1, electrons_in_group,
                          cumulative_electrons, active_bits);
    aim_kr_gas_enum_group(ctx, gas, pair_offset + 1, electrons_in_group + 1,
                          cumulative_electrons, active_bits | first);
    aim_kr_gas_enum_group(ctx, gas, pair_offset + 1, electrons_in_group + 1,
                          cumulative_electrons, active_bits | second);
    aim_kr_gas_enum_group(ctx, gas, pair_offset + 1, electrons_in_group + 2,
                          cumulative_electrons, active_bits | first | second);
}

int32_t aim_gasscf_kr_gas_enumerate(
    int32_t n_kramers_pairs,
    int32_t n_electrons_total,
    int32_t n_gas,
    const int32_t *pair_first_spinor,
    const int32_t *pair_second_spinor,
    const int32_t *pair_space,
    const int32_t *gas_norb,
    const int32_t *cum_min,
    const int32_t *cum_max,
    int32_t max_determinants,
    uint64_t **determinants_out,
    int32_t *n_determinants_out)
{
    if (n_kramers_pairs < 1 || n_kramers_pairs > 32 || n_electrons_total < 0 ||
        n_electrons_total > 2 * n_kramers_pairs || n_gas < 1 || n_gas > AIM_GASSCF_MAX_SPACES ||
        !pair_first_spinor || !pair_second_spinor || !pair_space || !gas_norb || !cum_min || !cum_max ||
        max_determinants < 1 || !determinants_out || !n_determinants_out || *determinants_out != NULL)
        return AIM_ERR_ARG;
    int32_t pair_counts[AIM_GASSCF_MAX_SPACES] = {0};
    int32_t pair_offsets[AIM_GASSCF_MAX_SPACES + 1] = {0};
    uint64_t seen_spinors = 0u, core_bits = 0u;
    int32_t n_inactive = 0;
    for (int32_t pair = 0; pair < n_kramers_pairs; ++pair) {
        const int32_t first = pair_first_spinor[pair];
        const int32_t second = pair_second_spinor[pair];
        const int32_t space = pair_space[pair];
        if (first < 0 || first >= 2 * n_kramers_pairs || second < 0 || second >= 2 * n_kramers_pairs ||
            first == second || space < -1 || space > n_gas) return AIM_ERR_ARG;
        const uint64_t first_bit = UINT64_C(1) << first;
        const uint64_t second_bit = UINT64_C(1) << second;
        if ((seen_spinors & (first_bit | second_bit)) != 0u) return AIM_ERR_ARG;
        seen_spinors |= first_bit | second_bit;
        if (space == -1) {
            ++n_inactive;
            core_bits |= first_bit | second_bit;
        } else if (space < n_gas) {
            ++pair_counts[space];
        }
    }
    if (seen_spinors != (n_kramers_pairs == 32 ? UINT64_MAX : ((UINT64_C(1) << (2 * n_kramers_pairs)) - 1u)))
        return AIM_ERR_ARG;
    int32_t cumulative_pairs = 0;
    for (int32_t gas = 0; gas < n_gas; ++gas) {
        if (gas_norb[gas] < 1 || gas_norb[gas] != pair_counts[gas] || cum_min[gas] < 0 ||
            cum_max[gas] < cum_min[gas] || cum_max[gas] > 2 * (cumulative_pairs + gas_norb[gas]) ||
            (gas > 0 && (cum_min[gas] < cum_min[gas - 1] || cum_max[gas] < cum_max[gas - 1]))) return AIM_ERR_ARG;
        cumulative_pairs += gas_norb[gas];
        pair_offsets[gas + 1] = cumulative_pairs;
    }
    const int32_t active_electrons = n_electrons_total - 2 * n_inactive;
    if (active_electrons < 0 || cum_min[n_gas - 1] != cum_max[n_gas - 1] ||
        cum_min[n_gas - 1] != active_electrons || active_electrons > 2 * cumulative_pairs)
        return AIM_ERR_ARG;
    if ((size_t)cumulative_pairs > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    int32_t *group_pairs = cumulative_pairs ? (int32_t *)malloc((size_t)cumulative_pairs * sizeof(int32_t)) : NULL;
    int32_t *next = (int32_t *)malloc((size_t)n_gas * sizeof(int32_t));
    if ((cumulative_pairs && !group_pairs) || !next) {
        free(group_pairs); free(next);
        return AIM_ERR_NOMEM;
    }
    for (int32_t gas = 0; gas < n_gas; ++gas) next[gas] = pair_offsets[gas];
    for (int32_t pair = 0; pair < n_kramers_pairs; ++pair)
        if (pair_space[pair] >= 0 && pair_space[pair] < n_gas)
            group_pairs[next[pair_space[pair]]++] = pair;

    aim_kr_gas_enum_ctx ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.n_gas = n_gas;
    ctx.max_determinants = max_determinants;
    ctx.active_electrons = active_electrons;
    ctx.pair_first = pair_first_spinor;
    ctx.pair_second = pair_second_spinor;
    ctx.gas_norb = gas_norb;
    ctx.cum_min = cum_min;
    ctx.cum_max = cum_max;
    ctx.group_offset = pair_offsets;
    ctx.group_pairs = group_pairs;
    ctx.core_bits = core_bits;
    ctx.capacity = max_determinants < 64 ? max_determinants : 64;
    ctx.determinants = (uint64_t *)malloc((size_t)ctx.capacity * sizeof(uint64_t));
    ctx.status = ctx.determinants ? AIM_OK : AIM_ERR_NOMEM;
    if (ctx.status == AIM_OK) aim_kr_gas_enum_group(&ctx, 0, 0, 0, 0, 0u);
    free(group_pairs); free(next);
    if (ctx.status != AIM_OK || ctx.n_determinants == 0) {
        free(ctx.determinants);
        return ctx.status != AIM_OK ? ctx.status : AIM_ERR_CONVERGE;
    }
    uint64_t *trimmed = (uint64_t *)realloc(ctx.determinants, (size_t)ctx.n_determinants * sizeof(uint64_t));
    *determinants_out = trimmed ? trimmed : ctx.determinants;
    *n_determinants_out = ctx.n_determinants;
    return AIM_OK;
}

static void aim_kr_apply_generator_1(
    int32_t n, const double *k_re, const double *k_im, const double *a_re, const double *a_im,
    double *out_re, double *out_im)
{
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q) {
            double rr = 0.0, ri = 0.0;
            for (int32_t a = 0; a < n; ++a) {
                const size_t pa = aim_kr_i2((size_t)n, (size_t)p, (size_t)a);
                const size_t aq = aim_kr_i2((size_t)n, (size_t)a, (size_t)q);
                aim_kr_zadd_product(-k_re[pa], -k_im[pa], a_re[aq], a_im[aq], &rr, &ri);
                aim_kr_zadd_product(a_re[pa], a_im[pa], k_re[aq], k_im[aq], &rr, &ri);
            }
            const size_t pq = aim_kr_i2((size_t)n, (size_t)p, (size_t)q);
            out_re[pq] = rr;
            out_im[pq] = ri;
        }
}

static void aim_kr_apply_generator_2(
    int32_t n, const double *k_re, const double *k_im, const double *a_re, const double *a_im,
    double *out_re, double *out_im)
{
    for (int32_t p = 0; p < n; ++p)
        for (int32_t r = 0; r < n; ++r)
            for (int32_t q = 0; q < n; ++q)
                for (int32_t s = 0; s < n; ++s) {
                    double rr = 0.0, ri = 0.0;
                    for (int32_t a = 0; a < n; ++a) {
                        size_t pa = aim_kr_i2((size_t)n, (size_t)p, (size_t)a);
                        size_t ra = aim_kr_i2((size_t)n, (size_t)r, (size_t)a);
                        size_t aq = aim_kr_i2((size_t)n, (size_t)a, (size_t)q);
                        size_t as = aim_kr_i2((size_t)n, (size_t)a, (size_t)s);
                        size_t arqs = aim_kr_i4((size_t)n, (size_t)a, (size_t)r, (size_t)q, (size_t)s);
                        size_t paras = aim_kr_i4((size_t)n, (size_t)p, (size_t)a, (size_t)q, (size_t)s);
                        aim_kr_zadd_product(-k_re[pa], -k_im[pa], a_re[arqs], a_im[arqs], &rr, &ri);
                        aim_kr_zadd_product(-k_re[ra], -k_im[ra], a_re[paras], a_im[paras], &rr, &ri);
                        size_t pra_s = aim_kr_i4((size_t)n, (size_t)p, (size_t)r, (size_t)a, (size_t)s);
                        size_t prq_a = aim_kr_i4((size_t)n, (size_t)p, (size_t)r, (size_t)q, (size_t)a);
                        aim_kr_zadd_product(a_re[pra_s], a_im[pra_s], k_re[aq], k_im[aq], &rr, &ri);
                        aim_kr_zadd_product(a_re[prq_a], a_im[prq_a], k_re[as], k_im[as], &rr, &ri);
                    }
                    const size_t prqs = aim_kr_i4((size_t)n, (size_t)p, (size_t)r, (size_t)q, (size_t)s);
                    out_re[prqs] = rr;
                    out_im[prqs] = ri;
                }
}

int32_t aim_gasscf_kr_operator_direction(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    const double *tangent_re,
    const double *tangent_im,
    double tolerance,
    double *dh_re_out,
    double *dh_im_out,
    double *dg_re_out,
    double *dg_im_out)
{
    if (n_spinors < 2 || n_spinors > 64 || (n_spinors & 1) != 0 || !time_reverse_partner ||
        !time_reverse_phase_re || !time_reverse_phase_im || !h_re || !h_im || !tangent_re || !tangent_im ||
        !dh_re_out || !dh_im_out || dh_re_out == dh_im_out || !isfinite(tolerance) || !(tolerance > 0.0) ||
        ((g_re == NULL) != (g_im == NULL)) || ((g_re == NULL) != (dg_re_out == NULL)) ||
        ((g_im == NULL) != (dg_im_out == NULL)) || (dg_re_out && dg_re_out == dg_im_out)) return AIM_ERR_ARG;
    if (aim_kr_time_reverse_map_validate(n_spinors, time_reverse_partner, time_reverse_phase_re,
                                         time_reverse_phase_im, tolerance) != AIM_OK) return AIM_ERR_UNSUPPORTED;
    const size_t n = (size_t)n_spinors;
    if (n > SIZE_MAX / n / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n2 = n * n;
    if (n2 > SIZE_MAX / n2 / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n4 = n2 * n2;
    if (!aim_kr_complex_arrays_finite(n2, h_re, h_im) || !aim_kr_complex_arrays_finite(n2, tangent_re, tangent_im) ||
        (g_re && !aim_kr_complex_arrays_finite(n4, g_re, g_im))) return AIM_ERR_ARG;
    if (dh_re_out == h_re || dh_re_out == h_im || dh_im_out == h_re || dh_im_out == h_im ||
        (g_re && (dg_re_out == g_re || dg_re_out == g_im || dg_im_out == g_re || dg_im_out == g_im)))
        return AIM_ERR_ARG;
    const double h_scale = fmax(1.0, aim_kr_max_abs(n2, h_re, h_im));
    if (aim_kr_hermitian_defect_1(n_spinors, h_re, h_im) > tolerance * h_scale ||
        aim_kr_tr_defect_1_map(n_spinors, time_reverse_partner, time_reverse_phase_re,
                               time_reverse_phase_im, h_re, h_im) > tolerance * h_scale) return AIM_ERR_UNSUPPORTED;
    if (g_re) {
        const double g_scale = fmax(1.0, aim_kr_max_abs(n4, g_re, g_im));
        if (aim_kr_hermitian_defect_2(n_spinors, g_re, g_im) > tolerance * g_scale ||
            aim_kr_antisymmetry_defect_2(n_spinors, g_re, g_im) > tolerance * g_scale ||
            aim_kr_tr_defect_2_map(n_spinors, time_reverse_partner, time_reverse_phase_re,
                                   time_reverse_phase_im, g_re, g_im) > tolerance * g_scale)
            return AIM_ERR_UNSUPPORTED;
    }
    double *k_re = (double *)malloc(n2 * sizeof(double));
    double *k_im = (double *)malloc(n2 * sizeof(double));
    if (!k_re || !k_im) {
        free(k_re); free(k_im);
        return AIM_ERR_NOMEM;
    }
    double discarded = 0.0;
    int32_t rc = aim_gasscf_kr_project_tangent_map(n_spinors, time_reverse_partner,
                                                   time_reverse_phase_re, time_reverse_phase_im,
                                                   tangent_re, tangent_im, k_re, k_im, &discarded);
    const double k_scale = fmax(1.0, aim_kr_max_abs(n2, tangent_re, tangent_im) * sqrt((double)n2));
    if (rc == AIM_OK && discarded > tolerance * k_scale) rc = AIM_ERR_ARG;
    if (rc == AIM_OK) {
        aim_kr_apply_generator_1(n_spinors, k_re, k_im, h_re, h_im, dh_re_out, dh_im_out);
        if (g_re) aim_kr_apply_generator_2(n_spinors, k_re, k_im, g_re, g_im, dg_re_out, dg_im_out);
        const double dh_scale = fmax(1.0, aim_kr_max_abs(n2, dh_re_out, dh_im_out));
        if (aim_kr_hermitian_defect_1(n_spinors, dh_re_out, dh_im_out) > tolerance * dh_scale ||
            aim_kr_tr_defect_1_map(n_spinors, time_reverse_partner, time_reverse_phase_re,
                                   time_reverse_phase_im, dh_re_out, dh_im_out) > tolerance * dh_scale)
            rc = AIM_ERR_PRECISION;
        if (g_re) {
            const double dg_scale = fmax(1.0, aim_kr_max_abs(n4, dg_re_out, dg_im_out));
            if (aim_kr_hermitian_defect_2(n_spinors, dg_re_out, dg_im_out) > tolerance * dg_scale ||
                aim_kr_antisymmetry_defect_2(n_spinors, dg_re_out, dg_im_out) > tolerance * dg_scale ||
                aim_kr_tr_defect_2_map(n_spinors, time_reverse_partner, time_reverse_phase_re,
                                       time_reverse_phase_im, dg_re_out, dg_im_out) > tolerance * dg_scale)
                rc = AIM_ERR_PRECISION;
        }
    }
    free(k_re); free(k_im);
    return rc;
}

int32_t aim_gasscf_kr_orbital_retract_transform(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    const double *generator_re,
    const double *generator_im,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    double tolerance,
    double *unitary_re_out,
    double *unitary_im_out,
    double *rotated_h_re_out,
    double *rotated_h_im_out,
    double *rotated_g_re_out,
    double *rotated_g_im_out)
{
    if (n_spinors < 2 || n_spinors > 64 || (n_spinors & 1) != 0 || !time_reverse_partner ||
        !time_reverse_phase_re || !time_reverse_phase_im || !generator_re || !generator_im || !h_re || !h_im ||
        !unitary_re_out || !unitary_im_out || !rotated_h_re_out || !rotated_h_im_out ||
        unitary_re_out == unitary_im_out || rotated_h_re_out == rotated_h_im_out ||
        !isfinite(tolerance) || !(tolerance > 0.0) || ((g_re == NULL) != (g_im == NULL)) ||
        ((g_re == NULL) != (rotated_g_re_out == NULL)) || ((g_im == NULL) != (rotated_g_im_out == NULL)) ||
        (rotated_g_re_out && rotated_g_re_out == rotated_g_im_out)) return AIM_ERR_ARG;
    const size_t n = (size_t)n_spinors;
    if (n > SIZE_MAX / n / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n2 = n * n;
    if (n2 > SIZE_MAX / n2 / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n4 = n2 * n2;
    if (!aim_kr_complex_arrays_finite(n2, generator_re, generator_im) ||
        !aim_kr_complex_arrays_finite(n2, h_re, h_im) ||
        (g_re && !aim_kr_complex_arrays_finite(n4, g_re, g_im))) return AIM_ERR_ARG;
    if (unitary_re_out == generator_re || unitary_re_out == generator_im || unitary_im_out == generator_re ||
        unitary_im_out == generator_im || rotated_h_re_out == h_re || rotated_h_re_out == h_im ||
        rotated_h_im_out == h_re || rotated_h_im_out == h_im ||
        (g_re && (rotated_g_re_out == g_re || rotated_g_re_out == g_im ||
                  rotated_g_im_out == g_re || rotated_g_im_out == g_im))) return AIM_ERR_ARG;
    double *k_re = (double *)malloc(n2 * sizeof(double));
    double *k_im = (double *)malloc(n2 * sizeof(double));
    double *a_re = (double *)malloc(n2 * sizeof(double));
    double *a_im = (double *)malloc(n2 * sizeof(double));
    double *rhs_re = (double *)malloc(n2 * sizeof(double));
    double *rhs_im = (double *)malloc(n2 * sizeof(double));
    if (!k_re || !k_im || !a_re || !a_im || !rhs_re || !rhs_im) {
        free(k_re); free(k_im); free(a_re); free(a_im); free(rhs_re); free(rhs_im);
        return AIM_ERR_NOMEM;
    }
    double discarded = 0.0;
    int32_t rc = aim_gasscf_kr_project_tangent_map(n_spinors, time_reverse_partner,
                                                   time_reverse_phase_re, time_reverse_phase_im,
                                                   generator_re, generator_im, k_re, k_im, &discarded);
    const double k_scale = fmax(1.0, aim_kr_max_abs(n2, generator_re, generator_im) * sqrt((double)n2));
    if (rc == AIM_OK && discarded > tolerance * k_scale) rc = AIM_ERR_ARG;
    if (rc == AIM_OK) {
        for (int32_t p = 0; p < n_spinors; ++p)
            for (int32_t q = 0; q < n_spinors; ++q) {
                const size_t pq = aim_kr_i2(n, (size_t)p, (size_t)q);
                const double identity = p == q ? 1.0 : 0.0;
                a_re[pq] = identity - 0.5 * k_re[pq];
                a_im[pq] = -0.5 * k_im[pq];
                rhs_re[pq] = identity + 0.5 * k_re[pq];
                rhs_im[pq] = 0.5 * k_im[pq];
            }
        for (int32_t pivot = 0; pivot < n_spinors && rc == AIM_OK; ++pivot) {
            int32_t best = pivot;
            double best_norm = 0.0;
            for (int32_t row = pivot; row < n_spinors; ++row) {
                const size_t rp = aim_kr_i2(n, (size_t)row, (size_t)pivot);
                const double value = hypot(a_re[rp], a_im[rp]);
                if (value > best_norm) { best_norm = value; best = row; }
            }
            if (!(best_norm > DBL_MIN) || !isfinite(best_norm)) { rc = AIM_ERR_PRECISION; break; }
            if (best != pivot) {
                for (int32_t col = 0; col < n_spinors; ++col) {
                    const size_t a = aim_kr_i2(n, (size_t)pivot, (size_t)col);
                    const size_t b = aim_kr_i2(n, (size_t)best, (size_t)col);
                    double tmp = a_re[a]; a_re[a] = a_re[b]; a_re[b] = tmp;
                    tmp = a_im[a]; a_im[a] = a_im[b]; a_im[b] = tmp;
                    tmp = rhs_re[a]; rhs_re[a] = rhs_re[b]; rhs_re[b] = tmp;
                    tmp = rhs_im[a]; rhs_im[a] = rhs_im[b]; rhs_im[b] = tmp;
                }
            }
            const size_t pp = aim_kr_i2(n, (size_t)pivot, (size_t)pivot);
            const double pr = a_re[pp], pi = a_im[pp];
            const double denominator = pr * pr + pi * pi;
            if (!(denominator > DBL_MIN) || !isfinite(denominator)) { rc = AIM_ERR_PRECISION; break; }
            const double inv_re = pr / denominator, inv_im = -pi / denominator;
            for (int32_t col = 0; col < n_spinors; ++col) {
                const size_t ix = aim_kr_i2(n, (size_t)pivot, (size_t)col);
                const double ar = a_re[ix], ai = a_im[ix];
                a_re[ix] = inv_re * ar - inv_im * ai;
                a_im[ix] = inv_re * ai + inv_im * ar;
                const double br = rhs_re[ix], bi = rhs_im[ix];
                rhs_re[ix] = inv_re * br - inv_im * bi;
                rhs_im[ix] = inv_re * bi + inv_im * br;
            }
            for (int32_t row = 0; row < n_spinors; ++row) {
                if (row == pivot) continue;
                const size_t rp = aim_kr_i2(n, (size_t)row, (size_t)pivot);
                const double fr = a_re[rp], fi = a_im[rp];
                for (int32_t col = 0; col < n_spinors; ++col) {
                    const size_t ix = aim_kr_i2(n, (size_t)row, (size_t)col);
                    const size_t px = aim_kr_i2(n, (size_t)pivot, (size_t)col);
                    const double ar = a_re[ix] - (fr * a_re[px] - fi * a_im[px]);
                    const double ai = a_im[ix] - (fr * a_im[px] + fi * a_re[px]);
                    a_re[ix] = ar; a_im[ix] = ai;
                    const double br = rhs_re[ix] - (fr * rhs_re[px] - fi * rhs_im[px]);
                    const double bi = rhs_im[ix] - (fr * rhs_im[px] + fi * rhs_re[px]);
                    rhs_re[ix] = br; rhs_im[ix] = bi;
                }
            }
        }
    }
    if (rc == AIM_OK) {
        const double unitary_scale = fmax(1.0, aim_kr_max_abs(n2, rhs_re, rhs_im));
        double unitarity_defect = 0.0;
        for (int32_t p = 0; p < n_spinors; ++p)
            for (int32_t q = 0; q < n_spinors; ++q) {
                double rr = 0.0, ri = 0.0;
                for (int32_t row = 0; row < n_spinors; ++row) {
                    const size_t rp = aim_kr_i2(n, (size_t)row, (size_t)p);
                    const size_t rq = aim_kr_i2(n, (size_t)row, (size_t)q);
                    aim_kr_zadd_product(rhs_re[rp], -rhs_im[rp], rhs_re[rq], rhs_im[rq], &rr, &ri);
                }
                const double defect = hypot(rr - (p == q ? 1.0 : 0.0), ri);
                if (defect > unitarity_defect) unitarity_defect = defect;
            }
        if (unitarity_defect > tolerance * unitary_scale ||
            aim_kr_tr_defect_1_map(n_spinors, time_reverse_partner, time_reverse_phase_re,
                                   time_reverse_phase_im, rhs_re, rhs_im) > tolerance * unitary_scale)
            rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) {
        for (int32_t p = 0; p < n_spinors; ++p)
            for (int32_t q = 0; q < n_spinors; ++q) {
                double rr = 0.0, ri = 0.0;
                for (int32_t a = 0; a < n_spinors; ++a)
                    for (int32_t b = 0; b < n_spinors; ++b) {
                        const size_t ap = aim_kr_i2(n, (size_t)a, (size_t)p);
                        const size_t ab = aim_kr_i2(n, (size_t)a, (size_t)b);
                        const size_t bq = aim_kr_i2(n, (size_t)b, (size_t)q);
                        double tr = 0.0, ti = 0.0;
                        aim_kr_zadd_product(rhs_re[ap], -rhs_im[ap], h_re[ab], h_im[ab], &tr, &ti);
                        aim_kr_zadd_product(tr, ti, rhs_re[bq], rhs_im[bq], &rr, &ri);
                    }
                const size_t pq = aim_kr_i2(n, (size_t)p, (size_t)q);
                rotated_h_re_out[pq] = rr;
                rotated_h_im_out[pq] = ri;
            }
        if (g_re) {
            double *tmp_a_re = (double *)malloc(n4 * sizeof(double));
            double *tmp_a_im = (double *)malloc(n4 * sizeof(double));
            double *tmp_b_re = (double *)malloc(n4 * sizeof(double));
            double *tmp_b_im = (double *)malloc(n4 * sizeof(double));
            if (!tmp_a_re || !tmp_a_im || !tmp_b_re || !tmp_b_im) {
                free(tmp_a_re); free(tmp_a_im); free(tmp_b_re); free(tmp_b_im);
                rc = AIM_ERR_NOMEM;
            } else {
                for (int32_t p = 0; p < n_spinors; ++p)
                    for (int32_t r = 0; r < n_spinors; ++r)
                        for (int32_t q = 0; q < n_spinors; ++q)
                            for (int32_t s = 0; s < n_spinors; ++s) {
                                double rr = 0.0, ri = 0.0;
                                for (int32_t a = 0; a < n_spinors; ++a) {
                                    const size_t ap = aim_kr_i2(n, (size_t)a, (size_t)p);
                                    const size_t arqs = aim_kr_i4(n, (size_t)a, (size_t)r, (size_t)q, (size_t)s);
                                    aim_kr_zadd_product(rhs_re[ap], -rhs_im[ap], g_re[arqs], g_im[arqs], &rr, &ri);
                                }
                                const size_t ix = aim_kr_i4(n, (size_t)p, (size_t)r, (size_t)q, (size_t)s);
                                tmp_a_re[ix] = rr; tmp_a_im[ix] = ri;
                            }
                for (int32_t p = 0; p < n_spinors; ++p)
                    for (int32_t r = 0; r < n_spinors; ++r)
                        for (int32_t q = 0; q < n_spinors; ++q)
                            for (int32_t s = 0; s < n_spinors; ++s) {
                                double rr = 0.0, ri = 0.0;
                                for (int32_t b = 0; b < n_spinors; ++b) {
                                    const size_t br = aim_kr_i2(n, (size_t)b, (size_t)r);
                                    const size_t pbrqs = aim_kr_i4(n, (size_t)p, (size_t)b, (size_t)q, (size_t)s);
                                    aim_kr_zadd_product(rhs_re[br], -rhs_im[br], tmp_a_re[pbrqs], tmp_a_im[pbrqs], &rr, &ri);
                                }
                                const size_t ix = aim_kr_i4(n, (size_t)p, (size_t)r, (size_t)q, (size_t)s);
                                tmp_b_re[ix] = rr; tmp_b_im[ix] = ri;
                            }
                for (int32_t p = 0; p < n_spinors; ++p)
                    for (int32_t r = 0; r < n_spinors; ++r)
                        for (int32_t q = 0; q < n_spinors; ++q)
                            for (int32_t s = 0; s < n_spinors; ++s) {
                                double rr = 0.0, ri = 0.0;
                                for (int32_t c = 0; c < n_spinors; ++c) {
                                    const size_t pqcs = aim_kr_i4(n, (size_t)p, (size_t)r, (size_t)c, (size_t)s);
                                    const size_t cq = aim_kr_i2(n, (size_t)c, (size_t)q);
                                    aim_kr_zadd_product(tmp_b_re[pqcs], tmp_b_im[pqcs], rhs_re[cq], rhs_im[cq], &rr, &ri);
                                }
                                const size_t ix = aim_kr_i4(n, (size_t)p, (size_t)r, (size_t)q, (size_t)s);
                                tmp_a_re[ix] = rr; tmp_a_im[ix] = ri;
                            }
                for (int32_t p = 0; p < n_spinors; ++p)
                    for (int32_t r = 0; r < n_spinors; ++r)
                        for (int32_t q = 0; q < n_spinors; ++q)
                            for (int32_t s = 0; s < n_spinors; ++s) {
                                double rr = 0.0, ri = 0.0;
                                for (int32_t d = 0; d < n_spinors; ++d) {
                                    const size_t pqrd = aim_kr_i4(n, (size_t)p, (size_t)r, (size_t)q, (size_t)d);
                                    const size_t ds = aim_kr_i2(n, (size_t)d, (size_t)s);
                                    aim_kr_zadd_product(tmp_a_re[pqrd], tmp_a_im[pqrd], rhs_re[ds], rhs_im[ds], &rr, &ri);
                                }
                                const size_t ix = aim_kr_i4(n, (size_t)p, (size_t)r, (size_t)q, (size_t)s);
                                rotated_g_re_out[ix] = rr;
                                rotated_g_im_out[ix] = ri;
                            }
                free(tmp_a_re); free(tmp_a_im); free(tmp_b_re); free(tmp_b_im);
            }
        }
    }
    if (rc == AIM_OK) {
        const double h_scale = fmax(1.0, aim_kr_max_abs(n2, rotated_h_re_out, rotated_h_im_out));
        if (aim_kr_hermitian_defect_1(n_spinors, rotated_h_re_out, rotated_h_im_out) > tolerance * h_scale ||
            aim_kr_tr_defect_1_map(n_spinors, time_reverse_partner, time_reverse_phase_re,
                                   time_reverse_phase_im, rotated_h_re_out, rotated_h_im_out) > tolerance * h_scale)
            rc = AIM_ERR_PRECISION;
        if (g_re) {
            const double g_scale = fmax(1.0, aim_kr_max_abs(n4, rotated_g_re_out, rotated_g_im_out));
            if (aim_kr_hermitian_defect_2(n_spinors, rotated_g_re_out, rotated_g_im_out) > tolerance * g_scale ||
                aim_kr_antisymmetry_defect_2(n_spinors, rotated_g_re_out, rotated_g_im_out) > tolerance * g_scale ||
                aim_kr_tr_defect_2_map(n_spinors, time_reverse_partner, time_reverse_phase_re,
                                       time_reverse_phase_im, rotated_g_re_out, rotated_g_im_out) > tolerance * g_scale)
                rc = AIM_ERR_PRECISION;
        }
    }
    if (rc == AIM_OK) {
        memcpy(unitary_re_out, rhs_re, n2 * sizeof(double));
        memcpy(unitary_im_out, rhs_im, n2 * sizeof(double));
    }
    free(k_re); free(k_im); free(a_re); free(a_im); free(rhs_re); free(rhs_im);
    return rc;
}

static void aim_kr_contract(
    size_t count, const double *op_re, const double *op_im, const double *rdm_re, const double *rdm_im,
    double factor, double *sum_re, double *sum_im)
{
    for (size_t i = 0u; i < count; ++i)
        aim_kr_zadd_product(factor * op_re[i], factor * op_im[i], rdm_re[i], rdm_im[i], sum_re, sum_im);
}

int32_t aim_gasscf_kr_rdm_directional_hessian(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    const double *gamma1_re,
    const double *gamma1_im,
    const double *gamma2_re,
    const double *gamma2_im,
    const double *tangent_re,
    const double *tangent_im,
    double tolerance,
    double *energy_out,
    double *first_derivative_out,
    double *second_derivative_out)
{
    if (n_spinors < 2 || n_spinors > 64 || (n_spinors & 1) != 0 || !time_reverse_partner ||
        !time_reverse_phase_re || !time_reverse_phase_im || !h_re || !h_im || !gamma1_re || !gamma1_im ||
        !tangent_re || !tangent_im ||
        !energy_out || !first_derivative_out || !second_derivative_out || !isfinite(tolerance) || !(tolerance > 0.0) ||
        ((g_re == NULL) != (g_im == NULL)) || ((g_re == NULL) != (gamma2_re == NULL)) ||
        ((g_im == NULL) != (gamma2_im == NULL))) return AIM_ERR_ARG;
    const int32_t n = n_spinors;
    if (aim_kr_time_reverse_map_validate(n, time_reverse_partner, time_reverse_phase_re,
                                         time_reverse_phase_im, tolerance) != AIM_OK) return AIM_ERR_UNSUPPORTED;
    if ((size_t)n > SIZE_MAX / (size_t)n / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n2 = (size_t)n * (size_t)n;
    if (n2 > SIZE_MAX / n2 / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n4 = n2 * n2;
    if (!aim_kr_complex_arrays_finite(n2, h_re, h_im) || !aim_kr_complex_arrays_finite(n2, gamma1_re, gamma1_im) ||
        !aim_kr_complex_arrays_finite(n2, tangent_re, tangent_im) ||
        (g_re && (!aim_kr_complex_arrays_finite(n4, g_re, g_im) ||
                  !aim_kr_complex_arrays_finite(n4, gamma2_re, gamma2_im)))) return AIM_ERR_ARG;

    const double h_scale = fmax(1.0, aim_kr_max_abs(n2, h_re, h_im));
    const double gamma1_scale = fmax(1.0, aim_kr_max_abs(n2, gamma1_re, gamma1_im));
    if (!isfinite(h_scale) || !isfinite(gamma1_scale)) return AIM_ERR_ARG;
    if (aim_kr_hermitian_defect_1(n, h_re, h_im) > tolerance * h_scale ||
        aim_kr_hermitian_defect_1(n, gamma1_re, gamma1_im) > tolerance * gamma1_scale) return AIM_ERR_PRECISION;
    if (aim_kr_tr_defect_1_map(n, time_reverse_partner, time_reverse_phase_re,
                               time_reverse_phase_im, h_re, h_im) > tolerance * h_scale ||
        aim_kr_tr_defect_1_map(n, time_reverse_partner, time_reverse_phase_re,
                               time_reverse_phase_im, gamma1_re, gamma1_im) > tolerance * gamma1_scale)
        return AIM_ERR_UNSUPPORTED;
    if (g_re) {
        const double g_scale = fmax(1.0, aim_kr_max_abs(n4, g_re, g_im));
        const double gamma2_scale = fmax(1.0, aim_kr_max_abs(n4, gamma2_re, gamma2_im));
        if (!isfinite(g_scale) || !isfinite(gamma2_scale)) return AIM_ERR_ARG;
        if (aim_kr_hermitian_defect_2(n, g_re, g_im) > tolerance * g_scale ||
            aim_kr_hermitian_defect_2(n, gamma2_re, gamma2_im) > tolerance * gamma2_scale ||
            aim_kr_antisymmetry_defect_2(n, g_re, g_im) > tolerance * g_scale ||
            aim_kr_antisymmetry_defect_2(n, gamma2_re, gamma2_im) > tolerance * gamma2_scale)
            return AIM_ERR_PRECISION;
        if (aim_kr_tr_defect_2_map(n, time_reverse_partner, time_reverse_phase_re,
                                   time_reverse_phase_im, g_re, g_im) > tolerance * g_scale ||
            aim_kr_tr_defect_2_map(n, time_reverse_partner, time_reverse_phase_re,
                                   time_reverse_phase_im, gamma2_re, gamma2_im) > tolerance * gamma2_scale)
            return AIM_ERR_UNSUPPORTED;
    }

    size_t n2_bytes = n2 * sizeof(double);
    size_t n4_bytes = n4 * sizeof(double);
    double *kproj_re = (double *)malloc(n2_bytes), *kproj_im = (double *)malloc(n2_bytes);
    double *dh_re = (double *)malloc(n2_bytes), *dh_im = (double *)malloc(n2_bytes);
    double *d2h_re = (double *)malloc(n2_bytes), *d2h_im = (double *)malloc(n2_bytes);
    double *dg_re = g_re ? (double *)malloc(n4_bytes) : NULL;
    double *dg_im = g_re ? (double *)malloc(n4_bytes) : NULL;
    double *d2g_re = g_re ? (double *)malloc(n4_bytes) : NULL;
    double *d2g_im = g_re ? (double *)malloc(n4_bytes) : NULL;
    if (!kproj_re || !kproj_im || !dh_re || !dh_im || !d2h_re || !d2h_im ||
        (g_re && (!dg_re || !dg_im || !d2g_re || !d2g_im))) {
        free(kproj_re); free(kproj_im); free(dh_re); free(dh_im); free(d2h_re); free(d2h_im);
        free(dg_re); free(dg_im); free(d2g_re); free(d2g_im);
        return AIM_ERR_NOMEM;
    }
    double discarded = 0.0;
    int32_t rc = aim_gasscf_kr_project_tangent_map(n_spinors, time_reverse_partner,
                                                   time_reverse_phase_re, time_reverse_phase_im,
                                                   tangent_re, tangent_im, kproj_re, kproj_im, &discarded);
    const double tangent_scale = fmax(1.0, aim_kr_max_abs(n2, tangent_re, tangent_im) * sqrt((double)n2));
    if (rc == AIM_OK && discarded > tolerance * tangent_scale) rc = AIM_ERR_ARG;
    double e_re = 0.0, e_im = 0.0, d_re = 0.0, d_im = 0.0, d2_re = 0.0, d2_im = 0.0;
    if (rc == AIM_OK) {
        aim_kr_contract(n2, h_re, h_im, gamma1_re, gamma1_im, 1.0, &e_re, &e_im);
        if (g_re) aim_kr_contract(n4, g_re, g_im, gamma2_re, gamma2_im, 0.25, &e_re, &e_im);
        aim_kr_apply_generator_1(n, kproj_re, kproj_im, h_re, h_im, dh_re, dh_im);
        aim_kr_apply_generator_1(n, kproj_re, kproj_im, dh_re, dh_im, d2h_re, d2h_im);
        aim_kr_contract(n2, dh_re, dh_im, gamma1_re, gamma1_im, 1.0, &d_re, &d_im);
        aim_kr_contract(n2, d2h_re, d2h_im, gamma1_re, gamma1_im, 1.0, &d2_re, &d2_im);
        if (g_re) {
            aim_kr_apply_generator_2(n, kproj_re, kproj_im, g_re, g_im, dg_re, dg_im);
            aim_kr_apply_generator_2(n, kproj_re, kproj_im, dg_re, dg_im, d2g_re, d2g_im);
            aim_kr_contract(n4, dg_re, dg_im, gamma2_re, gamma2_im, 0.25, &d_re, &d_im);
            aim_kr_contract(n4, d2g_re, d2g_im, gamma2_re, gamma2_im, 0.25, &d2_re, &d2_im);
        }
        if (!isfinite(e_re) || !isfinite(e_im) || !isfinite(d_re) || !isfinite(d_im) ||
            !isfinite(d2_re) || !isfinite(d2_im)) rc = AIM_ERR_PRECISION;
        const double energy_scale = fmax(1.0, fabs(e_re));
        if (fabs(e_im) > tolerance * energy_scale || fabs(d_im) > tolerance * fmax(1.0, fabs(d_re)) ||
            fabs(d2_im) > tolerance * fmax(1.0, fabs(d2_re))) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) {
        *energy_out = e_re;
        *first_derivative_out = d_re;
        *second_derivative_out = d2_re;
    }
    free(kproj_re); free(kproj_im); free(dh_re); free(dh_im); free(d2h_re); free(d2h_im);
    free(dg_re); free(dg_im); free(d2g_re); free(d2g_im);
    return rc;
}

int32_t aim_gasscf_kr_rdm_mixed_hessian(
    int32_t n_spinors,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    const double *gamma1_re,
    const double *gamma1_im,
    const double *gamma2_re,
    const double *gamma2_im,
    const double *tangent_a_re,
    const double *tangent_a_im,
    const double *tangent_b_re,
    const double *tangent_b_im,
    double tolerance,
    double *mixed_second_derivative_out)
{
    if (n_spinors < 2 || n_spinors > 64 || (n_spinors & 1) != 0 || !time_reverse_partner ||
        !time_reverse_phase_re || !time_reverse_phase_im || !tangent_a_re || !tangent_a_im ||
        !tangent_b_re || !tangent_b_im ||
        !mixed_second_derivative_out) return AIM_ERR_ARG;
    const size_t n = (size_t)n_spinors;
    if (n > SIZE_MAX / n / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n2 = n * n;
    double *sum_re = (double *)malloc(n2 * sizeof(double));
    double *sum_im = (double *)malloc(n2 * sizeof(double));
    if (!sum_re || !sum_im) {
        free(sum_re);
        free(sum_im);
        return AIM_ERR_NOMEM;
    }
    for (size_t i = 0u; i < n2; ++i) {
        sum_re[i] = tangent_a_re[i] + tangent_b_re[i];
        sum_im[i] = tangent_a_im[i] + tangent_b_im[i];
    }
    double energy = 0.0, first = 0.0, second_sum = 0.0;
    double second_a = 0.0, second_b = 0.0;
    int32_t rc = aim_gasscf_kr_rdm_directional_hessian(
        n_spinors, time_reverse_partner, time_reverse_phase_re, time_reverse_phase_im,
        h_re, h_im, g_re, g_im, gamma1_re, gamma1_im, gamma2_re, gamma2_im,
        sum_re, sum_im, tolerance, &energy, &first, &second_sum);
    if (rc == AIM_OK)
        rc = aim_gasscf_kr_rdm_directional_hessian(
            n_spinors, time_reverse_partner, time_reverse_phase_re, time_reverse_phase_im,
            h_re, h_im, g_re, g_im, gamma1_re, gamma1_im, gamma2_re, gamma2_im,
            tangent_a_re, tangent_a_im, tolerance, &energy, &first, &second_a);
    if (rc == AIM_OK)
        rc = aim_gasscf_kr_rdm_directional_hessian(
            n_spinors, time_reverse_partner, time_reverse_phase_re, time_reverse_phase_im,
            h_re, h_im, g_re, g_im, gamma1_re, gamma1_im, gamma2_re, gamma2_im,
            tangent_b_re, tangent_b_im, tolerance, &energy, &first, &second_b);
    if (rc == AIM_OK) {
        const double value = 0.5 * (second_sum - second_a - second_b);
        if (!isfinite(value)) rc = AIM_ERR_PRECISION;
        else *mixed_second_derivative_out = value;
    }
    free(sum_re);
    free(sum_im);
    return rc;
}

static void aim_kr_ci_dot(
    int32_t n, int32_t n_roots, const double *left_re, const double *left_im, int32_t left_root,
    const double *right_re, const double *right_im, int32_t right_root,
    double *dot_re, double *dot_im)
{
    *dot_re = 0.0;
    *dot_im = 0.0;
    for (int32_t row = 0; row < n; ++row) {
        const size_t ix = (size_t)row * (size_t)n_roots;
        const double ar = left_re[ix + (size_t)left_root];
        const double ai = left_im[ix + (size_t)left_root];
        const double br = right_re[ix + (size_t)right_root];
        const double bi = right_im[ix + (size_t)right_root];
        *dot_re += ar * br + ai * bi;
        *dot_im += ar * bi - ai * br;
    }
}

static int aim_kr_ci_degenerate(double ei, double ej, double tol)
{
    return fabs(ei - ej) <= tol * fmax(1.0, fmax(fabs(ei), fabs(ej)));
}

int32_t aim_gasscf_kr_ci_response(
    int32_t dimension,
    int32_t time_reversal_square,
    const double *eigenvalues,
    const double *eigenvectors_re,
    const double *eigenvectors_im,
    const double *perturbation_re,
    const double *perturbation_im,
    const int32_t *time_reverse_partner,
    const double *time_reverse_phase_re,
    const double *time_reverse_phase_im,
    int32_t n_model_states,
    const int32_t *model_roots,
    const double *model_weights,
    double degeneracy_tolerance,
    double *energy_derivative_by_state_out,
    double *ensemble_energy_derivative_out,
    double *response_vectors_re_out,
    double *response_vectors_im_out,
    double *response_residual_max_out)
{
    if (dimension < 1 || (time_reversal_square != -1 && time_reversal_square != 1) || n_model_states < 1 ||
        !eigenvalues || !eigenvectors_re || !eigenvectors_im ||
        !perturbation_re || !perturbation_im || !time_reverse_partner || !time_reverse_phase_re ||
        !time_reverse_phase_im || !model_roots || !model_weights || !energy_derivative_by_state_out ||
        !ensemble_energy_derivative_out || !response_vectors_re_out || !response_vectors_im_out ||
        response_vectors_re_out == response_vectors_im_out || !response_residual_max_out ||
        !isfinite(degeneracy_tolerance) || !(degeneracy_tolerance > 0.0)) return AIM_ERR_ARG;
    if ((size_t)dimension > SIZE_MAX / (size_t)dimension / sizeof(double) ||
        (size_t)n_model_states > SIZE_MAX / (size_t)dimension / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n2 = (size_t)dimension * (size_t)dimension;
    const size_t model_n = (size_t)n_model_states * (size_t)dimension;
    if (n_model_states > dimension || !aim_kr_complex_arrays_finite(n2, eigenvectors_re, eigenvectors_im) ||
        !aim_kr_complex_arrays_finite(n2, perturbation_re, perturbation_im)) return AIM_ERR_ARG;
    for (int32_t i = 0; i < dimension; ++i)
        if (!isfinite(eigenvalues[i]) || !isfinite(time_reverse_phase_re[i]) || !isfinite(time_reverse_phase_im[i]))
            return AIM_ERR_ARG;

    const double op_scale = fmax(1.0, aim_kr_max_abs(n2, perturbation_re, perturbation_im));
    if (!isfinite(op_scale) || aim_kr_hermitian_defect_1(dimension, perturbation_re, perturbation_im) > 1e-10 * op_scale)
        return AIM_ERR_PRECISION;
    int32_t *model_index = (int32_t *)malloc((size_t)dimension * sizeof(int32_t));
    double *mat_re = (double *)calloc(model_n, sizeof(double));
    double *mat_im = (double *)calloc(model_n, sizeof(double));
    double *response_re = (double *)calloc(model_n, sizeof(double));
    double *response_im = (double *)calloc(model_n, sizeof(double));
    double *derivative = (double *)calloc((size_t)n_model_states, sizeof(double));
    double *vc_re = (double *)malloc((size_t)dimension * sizeof(double));
    double *vc_im = (double *)malloc((size_t)dimension * sizeof(double));
    if (!model_index || !mat_re || !mat_im || !response_re || !response_im || !derivative || !vc_re || !vc_im) {
        free(model_index); free(mat_re); free(mat_im); free(response_re); free(response_im); free(derivative);
        free(vc_re); free(vc_im);
        return AIM_ERR_NOMEM;
    }
    for (int32_t root = 0; root < dimension; ++root) model_index[root] = -1;
    double weight_sum = 0.0;
    for (int32_t m = 0; m < n_model_states; ++m) {
        const int32_t root = model_roots[m];
        if (root < 0 || root >= dimension || model_index[root] >= 0 || !isfinite(model_weights[m]) ||
            model_weights[m] < 0.0) {
            free(model_index); free(mat_re); free(mat_im); free(response_re); free(response_im); free(derivative);
            free(vc_re); free(vc_im);
            return AIM_ERR_ARG;
        }
        model_index[root] = m;
        weight_sum += model_weights[m];
    }
    if (fabs(weight_sum - 1.0) > 1e-12) {
        free(model_index); free(mat_re); free(mat_im); free(response_re); free(response_im); free(derivative);
        free(vc_re); free(vc_im);
        return AIM_ERR_ARG;
    }

    for (int32_t root = 0; root < dimension; ++root) {
        const int32_t partner = time_reverse_partner[root];
        const double phase_norm = hypot(time_reverse_phase_re[root], time_reverse_phase_im[root]);
        if (partner < 0 || partner >= dimension || (time_reversal_square == -1 && partner == root) ||
            time_reverse_partner[partner] != root ||
            fabs(phase_norm - 1.0) > 1e-10 ||
            hypot(time_reverse_phase_re[partner] - (double)time_reversal_square * time_reverse_phase_re[root],
                  time_reverse_phase_im[partner] - (double)time_reversal_square * time_reverse_phase_im[root]) > 1e-10 ||
            (partner != root && !aim_kr_ci_degenerate(eigenvalues[root], eigenvalues[partner], degeneracy_tolerance))) {
            free(model_index); free(mat_re); free(mat_im); free(response_re); free(response_im); free(derivative);
            free(vc_re); free(vc_im);
            return AIM_ERR_UNSUPPORTED;
        }
    }
    for (int32_t m = 0; m < n_model_states; ++m) {
        const int32_t root = model_roots[m];
        const int32_t partner = time_reverse_partner[root];
        const int32_t partner_index = model_index[partner];
        if (partner_index < 0 || fabs(model_weights[m] - model_weights[partner_index]) > 1e-12) {
            free(model_index); free(mat_re); free(mat_im); free(response_re); free(response_im); free(derivative);
            free(vc_re); free(vc_im);
            return AIM_ERR_UNSUPPORTED;
        }
        for (int32_t other = 0; other < dimension; ++other) {
            double ov_re = 0.0, ov_im = 0.0;
            aim_kr_ci_dot(dimension, dimension, eigenvectors_re, eigenvectors_im, root,
                          eigenvectors_re, eigenvectors_im, other, &ov_re, &ov_im);
            const double expected = root == other ? 1.0 : 0.0;
            if (hypot(ov_re - expected, ov_im) > 1e-8) {
                free(model_index); free(mat_re); free(mat_im); free(response_re); free(response_im); free(derivative);
                free(vc_re); free(vc_im);
                return AIM_ERR_PRECISION;
            }
        }
        for (int32_t p = 0; p < dimension; ++p) {
            double rr = 0.0, ri = 0.0;
            for (int32_t q = 0; q < dimension; ++q) {
                const size_t pq = aim_kr_i2((size_t)dimension, (size_t)p, (size_t)q);
                const size_t qr = aim_kr_i2((size_t)dimension, (size_t)q, (size_t)root);
                aim_kr_zadd_product(perturbation_re[pq], perturbation_im[pq],
                                    eigenvectors_re[qr], eigenvectors_im[qr], &rr, &ri);
            }
            vc_re[p] = rr;
            vc_im[p] = ri;
        }
        for (int32_t state = 0; state < dimension; ++state) {
            double rr = 0.0, ri = 0.0;
            for (int32_t p = 0; p < dimension; ++p) {
                const size_t ps = aim_kr_i2((size_t)dimension, (size_t)p, (size_t)state);
                rr += eigenvectors_re[ps] * vc_re[p] + eigenvectors_im[ps] * vc_im[p];
                ri += eigenvectors_re[ps] * vc_im[p] - eigenvectors_im[ps] * vc_re[p];
            }
            mat_re[(size_t)m * (size_t)dimension + (size_t)state] = rr;
            mat_im[(size_t)m * (size_t)dimension + (size_t)state] = ri;
        }
        derivative[m] = mat_re[(size_t)m * (size_t)dimension + (size_t)root];
        if (fabs(mat_im[(size_t)m * (size_t)dimension + (size_t)root]) > 1e-10 * op_scale) {
            free(model_index); free(mat_re); free(mat_im); free(response_re); free(response_im); free(derivative);
            free(vc_re); free(vc_im);
            return AIM_ERR_PRECISION;
        }
    }

    const double tr_tol = 1e-10 * op_scale;
    const double degenerate_matrix_tol = fmax(1e-10, degeneracy_tolerance) * op_scale;
    for (int32_t m = 0; m < n_model_states; ++m) {
        const int32_t root = model_roots[m];
        const int32_t partner_root = time_reverse_partner[root];
        const int32_t partner_model = model_index[partner_root];
        for (int32_t state = 0; state < dimension; ++state) {
            const int32_t reverse_state = time_reverse_partner[state];
            const size_t ix = (size_t)m * (size_t)dimension + (size_t)state;
            const size_t reverse_ix = (size_t)partner_model * (size_t)dimension + (size_t)reverse_state;
            const double er = time_reverse_phase_re[state] * time_reverse_phase_re[root] +
                              time_reverse_phase_im[state] * time_reverse_phase_im[root];
            const double ei = time_reverse_phase_im[state] * time_reverse_phase_re[root] -
                              time_reverse_phase_re[state] * time_reverse_phase_im[root];
            const double want_re = er * mat_re[ix] + ei * mat_im[ix];
            const double want_im = ei * mat_re[ix] - er * mat_im[ix];
            if (hypot(mat_re[reverse_ix] - want_re, mat_im[reverse_ix] - want_im) > tr_tol) {
                free(model_index); free(mat_re); free(mat_im); free(response_re); free(response_im); free(derivative);
                free(vc_re); free(vc_im);
                return AIM_ERR_UNSUPPORTED;
            }
        }
    }

    double residual_max = 0.0;
    for (int32_t m = 0; m < n_model_states; ++m) {
        const int32_t root = model_roots[m];
        const double ei = eigenvalues[root];
        for (int32_t state = 0; state < dimension; ++state) {
            const size_t ix = (size_t)m * (size_t)dimension + (size_t)state;
            const double delta = ei - eigenvalues[state];
            double cr = 0.0, ci = 0.0;
            if (root != state && !aim_kr_ci_degenerate(ei, eigenvalues[state], degeneracy_tolerance)) {
                cr = mat_re[ix] / delta;
                ci = mat_im[ix] / delta;
                const double rr = (eigenvalues[state] - ei) * cr + mat_re[ix];
                const double ri = (eigenvalues[state] - ei) * ci + mat_im[ix];
                if (hypot(rr, ri) > residual_max) residual_max = hypot(rr, ri);
                for (int32_t p = 0; p < dimension; ++p) {
                    const size_t ps = aim_kr_i2((size_t)dimension, (size_t)p, (size_t)state);
                    const size_t po = (size_t)m * (size_t)dimension + (size_t)p;
                    response_re[po] += eigenvectors_re[ps] * cr - eigenvectors_im[ps] * ci;
                    response_im[po] += eigenvectors_re[ps] * ci + eigenvectors_im[ps] * cr;
                }
            } else if (root == state) {
                const double rr = mat_re[ix] - derivative[m];
                const double ri = mat_im[ix];
                if (hypot(rr, ri) > residual_max) residual_max = hypot(rr, ri);
            } else {
                const int32_t other_model = model_index[state];
                if (other_model < 0 || fabs(model_weights[m] - model_weights[other_model]) > 1e-12 ||
                    fabs(derivative[m] - derivative[other_model]) > degenerate_matrix_tol ||
                    hypot(mat_re[ix], mat_im[ix]) > degenerate_matrix_tol) {
                    free(model_index); free(mat_re); free(mat_im); free(response_re); free(response_im); free(derivative);
                    free(vc_re); free(vc_im);
                    return AIM_ERR_UNSUPPORTED;
                }
                if (hypot(mat_re[ix], mat_im[ix]) > residual_max) residual_max = hypot(mat_re[ix], mat_im[ix]);
            }
        }
    }

    double ensemble_derivative = 0.0;
    for (int32_t m = 0; m < n_model_states; ++m) ensemble_derivative += model_weights[m] * derivative[m];
    if (!isfinite(ensemble_derivative) || !isfinite(residual_max) ||
        !aim_kr_complex_arrays_finite(model_n, response_re, response_im)) {
        free(model_index); free(mat_re); free(mat_im); free(response_re); free(response_im); free(derivative);
        free(vc_re); free(vc_im);
        return AIM_ERR_PRECISION;
    }
    memcpy(energy_derivative_by_state_out, derivative, (size_t)n_model_states * sizeof(double));
    memcpy(response_vectors_re_out, response_re, model_n * sizeof(double));
    memcpy(response_vectors_im_out, response_im, model_n * sizeof(double));
    *ensemble_energy_derivative_out = ensemble_derivative;
    *response_residual_max_out = residual_max;

    free(model_index); free(mat_re); free(mat_im); free(response_re); free(response_im); free(derivative);
    free(vc_re); free(vc_im);
    return AIM_OK;
}

static double aim_kr_ci_hamiltonian_tr_defect(
    int32_t n,
    const double *h_re,
    const double *h_im,
    const int32_t *partner,
    const double *phase_re,
    const double *phase_im)
{
    double defect = 0.0;
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q) {
            const size_t pq = aim_kr_i2((size_t)n, (size_t)p, (size_t)q);
            const size_t bp_bq = aim_kr_i2((size_t)n, (size_t)partner[p], (size_t)partner[q]);
            const double fr = phase_re[p] * phase_re[q] + phase_im[p] * phase_im[q];
            const double fi = phase_im[p] * phase_re[q] - phase_re[p] * phase_im[q];
            const double want_re = fr * h_re[pq] + fi * h_im[pq];
            const double want_im = fi * h_re[pq] - fr * h_im[pq];
            const double d = hypot(h_re[bp_bq] - want_re, h_im[bp_bq] - want_im);
            if (d > defect) defect = d;
        }
    return defect;
}

static double aim_kr_ci_time_reverse_defect(
    int32_t dimension,
    int32_t n_states,
    const double *vectors_re,
    const double *vectors_im,
    const int32_t *det_partner,
    const double *det_phase_re,
    const double *det_phase_im,
    const int32_t *root_partner,
    const double *root_phase_re,
    const double *root_phase_im)
{
    double defect = 0.0;
    for (int32_t root = 0; root < n_states; ++root)
        for (int32_t row = 0; row < dimension; ++row) {
            const int32_t br = det_partner[row];
            const size_t source = (size_t)br * (size_t)n_states + (size_t)root;
            const size_t target = (size_t)row * (size_t)n_states + (size_t)root_partner[root];
            const double tr_re = det_phase_re[br] * vectors_re[source] + det_phase_im[br] * vectors_im[source];
            const double tr_im = det_phase_im[br] * vectors_re[source] - det_phase_re[br] * vectors_im[source];
            const double want_re = root_phase_re[root] * vectors_re[target] - root_phase_im[root] * vectors_im[target];
            const double want_im = root_phase_re[root] * vectors_im[target] + root_phase_im[root] * vectors_re[target];
            const double d = hypot(tr_re - want_re, tr_im - want_im);
            if (d > defect) defect = d;
        }
    return defect;
}

static int32_t aim_kr_ci_map_validate(
    int32_t n,
    int32_t square,
    const int32_t *partner,
    const double *phase_re,
    const double *phase_im,
    double tolerance)
{
    if (n < 1 || (square != -1 && square != 1) || !partner || !phase_re || !phase_im ||
        !isfinite(tolerance) || !(tolerance > 0.0)) return AIM_ERR_ARG;
    for (int32_t i = 0; i < n; ++i) {
        const int32_t pi = partner[i];
        if (pi < 0 || pi >= n || partner[pi] != i || (square == -1 && pi == i) ||
            !isfinite(phase_re[i]) || !isfinite(phase_im[i]) ||
            fabs(hypot(phase_re[i], phase_im[i]) - 1.0) > tolerance) return AIM_ERR_UNSUPPORTED;
        const double sr = phase_re[i] * phase_re[pi] + phase_im[i] * phase_im[pi];
        const double si = phase_re[i] * phase_im[pi] - phase_im[i] * phase_re[pi];
        if (fabs(sr - (double)square) > tolerance || fabs(si) > tolerance) return AIM_ERR_UNSUPPORTED;
    }
    return AIM_OK;
}

static void aim_kr_ci_apply(
    int32_t dimension,
    int32_t n_states,
    const double *h_re,
    const double *h_im,
    const double *c_re,
    const double *c_im,
    double *hc_re,
    double *hc_im)
{
    for (int32_t p = 0; p < dimension; ++p)
        for (int32_t root = 0; root < n_states; ++root) {
            double rr = 0.0, ri = 0.0;
            for (int32_t q = 0; q < dimension; ++q) {
                const size_t pq = aim_kr_i2((size_t)dimension, (size_t)p, (size_t)q);
                const size_t qr = (size_t)q * (size_t)n_states + (size_t)root;
                aim_kr_zadd_product(h_re[pq], h_im[pq], c_re[qr], c_im[qr], &rr, &ri);
            }
            const size_t pr = (size_t)p * (size_t)n_states + (size_t)root;
            hc_re[pr] = rr;
            hc_im[pr] = ri;
        }
}

static double aim_kr_ci_real_inner(
    int32_t dimension,
    int32_t n_states,
    const double *left_re,
    const double *left_im,
    int32_t left_root,
    const double *right_re,
    const double *right_im,
    int32_t right_root)
{
    double rr = 0.0;
    for (int32_t row = 0; row < dimension; ++row) {
        const size_t a = (size_t)row * (size_t)n_states + (size_t)left_root;
        const size_t b = (size_t)row * (size_t)n_states + (size_t)right_root;
        rr += left_re[a] * right_re[b] + left_im[a] * right_im[b];
    }
    return rr;
}

static double aim_kr_joint_spectral_step(
    int32_t n,
    const double *eigenvalues,
    const double *eigenvectors,
    const double *gradient,
    double shift,
    double *step)
{
    memset(step, 0, (size_t)n * sizeof(double));
    for (int32_t k = 0; k < n; ++k) {
        const double denominator = eigenvalues[k] + shift;
        if (!(denominator > 0.0)) return INFINITY;
        double projection = 0.0;
        for (int32_t j = 0; j < n; ++j)
            projection += eigenvectors[(size_t)j * (size_t)n + (size_t)k] * gradient[j];
        const double coefficient = -projection / denominator;
        for (int32_t j = 0; j < n; ++j)
            step[j] += eigenvectors[(size_t)j * (size_t)n + (size_t)k] * coefficient;
    }
    double norm2 = 0.0;
    for (int32_t j = 0; j < n; ++j) norm2 += step[j] * step[j];
    return sqrt(norm2);
}

int32_t aim_gasscf_kr_joint_newton_step(
    int32_t dimension,
    int32_t n_states,
    int32_t n_orbital_coordinates,
    int32_t n_ci_tangents,
    int32_t time_reversal_square,
    const int32_t *det_time_reverse_partner,
    const double *det_time_reverse_phase_re,
    const double *det_time_reverse_phase_im,
    const int32_t *root_time_reverse_partner,
    const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im,
    const double *hamiltonian_re,
    const double *hamiltonian_im,
    const double *orbital_h1_re,
    const double *orbital_h1_im,
    const double *orbital_hessian_fixed,
    const double *ci_re,
    const double *ci_im,
    const double *weights,
    const double *ci_tangent_re,
    const double *ci_tangent_im,
    double degeneracy_tolerance,
    double tolerance,
    double trust_radius,
    double *orbital_step_out,
    double *ci_step_re_out,
    double *ci_step_im_out,
    double *gradient_norm_out,
    double *predicted_reduction_out,
    double *regularization_shift_out)
{
    if (dimension < 1 || n_states < 1 || n_states > dimension || n_orbital_coordinates < 1 || n_ci_tangents < 0 ||
        (time_reversal_square != -1 && time_reversal_square != 1) || !det_time_reverse_partner ||
        !det_time_reverse_phase_re || !det_time_reverse_phase_im || !root_time_reverse_partner ||
        !root_time_reverse_phase_re || !root_time_reverse_phase_im || !hamiltonian_re || !hamiltonian_im ||
        !orbital_h1_re || !orbital_h1_im || !orbital_hessian_fixed || !ci_re || !ci_im || !weights ||
        (n_ci_tangents > 0 && (!ci_tangent_re || !ci_tangent_im || !ci_step_re_out || !ci_step_im_out ||
                               ci_step_re_out == ci_step_im_out)) ||
        (n_ci_tangents == 0 && (ci_step_re_out || ci_step_im_out)) || !orbital_step_out ||
        !gradient_norm_out || !predicted_reduction_out || !regularization_shift_out ||
        !isfinite(degeneracy_tolerance) || !(degeneracy_tolerance > 0.0) || !isfinite(tolerance) || !(tolerance > 0.0) ||
        !isfinite(trust_radius) || !(trust_radius > 0.0)) return AIM_ERR_ARG;

    if ((size_t)dimension > SIZE_MAX / (size_t)dimension / sizeof(double) ||
        (size_t)dimension > SIZE_MAX / (size_t)n_states / sizeof(double) ||
        (size_t)n_orbital_coordinates > SIZE_MAX / (size_t)dimension / (size_t)dimension / sizeof(double) ||
        (size_t)n_ci_tangents > SIZE_MAX / (size_t)dimension / (size_t)n_states / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nd = (size_t)dimension;
    const size_t nr = (size_t)n_states;
    const size_t nd2 = nd * nd;
    const size_t nvec = nd * nr;
    const size_t n_orb = (size_t)n_orbital_coordinates;
    const size_t n_ci = (size_t)n_ci_tangents;
    const size_t n_coord_s = n_orb + n_ci;
    if (n_coord_s > (size_t)INT32_MAX || n_coord_s > SIZE_MAX / n_coord_s / sizeof(double)) return AIM_ERR_RANGE;
    const int32_t n_coord = (int32_t)n_coord_s;
    const size_t n_coord2 = n_coord_s * n_coord_s;
    if (n_orb > SIZE_MAX / nd2 || n_ci > SIZE_MAX / nvec) return AIM_ERR_RANGE;
    const size_t h1_count = n_orb * nd2;
    const size_t ci_basis_count = n_ci * nvec;

    if (!aim_kr_complex_arrays_finite(nd2, hamiltonian_re, hamiltonian_im) ||
        !aim_kr_complex_arrays_finite(h1_count, orbital_h1_re, orbital_h1_im) ||
        !aim_kr_complex_arrays_finite(nvec, ci_re, ci_im) ||
        (n_ci > 0u && !aim_kr_complex_arrays_finite(ci_basis_count, ci_tangent_re, ci_tangent_im)))
        return AIM_ERR_ARG;
    if (aim_kr_hermitian_defect_1(dimension, hamiltonian_re, hamiltonian_im) >
        tolerance * fmax(1.0, aim_kr_max_abs(nd2, hamiltonian_re, hamiltonian_im))) return AIM_ERR_PRECISION;

    double weight_sum = 0.0;
    for (int32_t root = 0; root < n_states; ++root) {
        if (!isfinite(weights[root]) || weights[root] < 0.0 || !isfinite(root_time_reverse_phase_re[root]) ||
            !isfinite(root_time_reverse_phase_im[root])) return AIM_ERR_ARG;
        weight_sum += weights[root];
        const int32_t partner = root_time_reverse_partner[root];
        const double phase_norm = hypot(root_time_reverse_phase_re[root], root_time_reverse_phase_im[root]);
        if (partner < 0 || partner >= n_states || root_time_reverse_partner[partner] != root ||
            (time_reversal_square == -1 && partner == root) || fabs(phase_norm - 1.0) > tolerance ||
            fabs(weights[root] - weights[partner]) > tolerance) return AIM_ERR_UNSUPPORTED;
        const double square_re = root_time_reverse_phase_re[root] * root_time_reverse_phase_re[partner] +
                                 root_time_reverse_phase_im[root] * root_time_reverse_phase_im[partner];
        const double square_im = root_time_reverse_phase_re[root] * root_time_reverse_phase_im[partner] -
                                 root_time_reverse_phase_im[root] * root_time_reverse_phase_re[partner];
        if (fabs(square_re - (double)time_reversal_square) > tolerance || fabs(square_im) > tolerance)
            return AIM_ERR_UNSUPPORTED;
    }
    if (fabs(weight_sum - 1.0) > tolerance) return AIM_ERR_ARG;

    for (int32_t det = 0; det < dimension; ++det) {
        const int32_t partner = det_time_reverse_partner[det];
        if (partner < 0 || partner >= dimension || det_time_reverse_partner[partner] != det ||
            !isfinite(det_time_reverse_phase_re[det]) || !isfinite(det_time_reverse_phase_im[det]) ||
            fabs(hypot(det_time_reverse_phase_re[det], det_time_reverse_phase_im[det]) - 1.0) > tolerance)
            return AIM_ERR_UNSUPPORTED;
        const double square_re = det_time_reverse_phase_re[det] * det_time_reverse_phase_re[partner] +
                                 det_time_reverse_phase_im[det] * det_time_reverse_phase_im[partner];
        const double square_im = det_time_reverse_phase_re[det] * det_time_reverse_phase_im[partner] -
                                 det_time_reverse_phase_im[det] * det_time_reverse_phase_re[partner];
        if (fabs(square_re - (double)time_reversal_square) > tolerance || fabs(square_im) > tolerance)
            return AIM_ERR_UNSUPPORTED;
    }
    const double h_scale = fmax(1.0, aim_kr_max_abs(nd2, hamiltonian_re, hamiltonian_im));
    if (aim_kr_ci_hamiltonian_tr_defect(dimension, hamiltonian_re, hamiltonian_im,
                                        det_time_reverse_partner, det_time_reverse_phase_re,
                                        det_time_reverse_phase_im) > tolerance * h_scale ||
        aim_kr_ci_time_reverse_defect(dimension, n_states, ci_re, ci_im,
                                      det_time_reverse_partner, det_time_reverse_phase_re,
                                      det_time_reverse_phase_im, root_time_reverse_partner,
                                      root_time_reverse_phase_re, root_time_reverse_phase_im) > tolerance)
        return AIM_ERR_UNSUPPORTED;

    for (int32_t orbital = 0; orbital < n_orbital_coordinates; ++orbital) {
        const size_t offset = (size_t)orbital * nd2;
        const double scale = fmax(1.0, aim_kr_max_abs(nd2, orbital_h1_re + offset, orbital_h1_im + offset));
        if (aim_kr_hermitian_defect_1(dimension, orbital_h1_re + offset, orbital_h1_im + offset) > tolerance * scale ||
            aim_kr_ci_hamiltonian_tr_defect(dimension, orbital_h1_re + offset, orbital_h1_im + offset,
                                            det_time_reverse_partner, det_time_reverse_phase_re,
                                            det_time_reverse_phase_im) > tolerance * scale) return AIM_ERR_UNSUPPORTED;
    }
    double hess_scale = 1.0;
    for (size_t ix = 0u; ix < n_orb * n_orb; ++ix) {
        if (!isfinite(orbital_hessian_fixed[ix])) return AIM_ERR_ARG;
        if (fabs(orbital_hessian_fixed[ix]) > hess_scale) hess_scale = fabs(orbital_hessian_fixed[ix]);
    }
    for (size_t i = 0u; i < n_orb; ++i)
        for (size_t j = 0u; j < n_orb; ++j)
            if (fabs(orbital_hessian_fixed[i * n_orb + j] - orbital_hessian_fixed[j * n_orb + i]) >
                tolerance * hess_scale) return AIM_ERR_PRECISION;

    double *hc_re = (double *)malloc(nvec * sizeof(double));
    double *hc_im = (double *)malloc(nvec * sizeof(double));
    double *hd_re = n_ci ? (double *)malloc(nvec * sizeof(double)) : NULL;
    double *hd_im = n_ci ? (double *)malloc(nvec * sizeof(double)) : NULL;
    double *lambda_re = (double *)malloc(nr * nr * sizeof(double));
    double *lambda_im = (double *)malloc(nr * nr * sizeof(double));
    double *gradient = (double *)calloc(n_coord_s, sizeof(double));
    double *hessian = (double *)calloc(n_coord2, sizeof(double));
    double *eigval = (double *)malloc(n_coord_s * sizeof(double));
    double *eigvec = (double *)malloc(n_coord2 * sizeof(double));
    double *step = (double *)calloc(n_coord_s, sizeof(double));
    if (!hc_re || !hc_im || (n_ci && (!hd_re || !hd_im)) || !lambda_re || !lambda_im || !gradient ||
        !hessian || !eigval || !eigvec || !step) {
        free(hc_re); free(hc_im); free(hd_re); free(hd_im); free(lambda_re); free(lambda_im);
        free(gradient); free(hessian); free(eigval); free(eigvec); free(step);
        return AIM_ERR_NOMEM;
    }

    aim_kr_ci_apply(dimension, n_states, hamiltonian_re, hamiltonian_im, ci_re, ci_im, hc_re, hc_im);
    for (int32_t root = 0; root < n_states; ++root) {
        double norm_re = 0.0, norm_im = 0.0;
        aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, root, ci_re, ci_im, root, &norm_re, &norm_im);
        if (fabs(norm_re - 1.0) > tolerance || fabs(norm_im) > tolerance) {
            free(hc_re); free(hc_im); free(hd_re); free(hd_im); free(lambda_re); free(lambda_im);
            free(gradient); free(hessian); free(eigval); free(eigvec); free(step);
            return AIM_ERR_PRECISION;
        }
        for (int32_t other = 0; other < root; ++other) {
            double ov_re = 0.0, ov_im = 0.0;
            aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, root, ci_re, ci_im, other, &ov_re, &ov_im);
            if (hypot(ov_re, ov_im) > tolerance) {
                free(hc_re); free(hc_im); free(hd_re); free(hd_im); free(lambda_re); free(lambda_im);
                free(gradient); free(hessian); free(eigval); free(eigvec); free(step);
                return AIM_ERR_PRECISION;
            }
        }
        aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, root, hc_re, hc_im, root, &norm_re, &norm_im);
        for (int32_t other = 0; other < n_states; ++other) {
            double rr = 0.0, ri = 0.0;
            aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, root, hc_re, hc_im, other, &rr, &ri);
            lambda_re[(size_t)root * nr + (size_t)other] = rr;
            lambda_im[(size_t)root * nr + (size_t)other] = ri;
        }
    }
    for (int32_t i = 0; i < n_states; ++i)
        for (int32_t j = i + 1; j < n_states; ++j)
            if (aim_kr_ci_degenerate(lambda_re[(size_t)i * nr + (size_t)i],
                                     lambda_re[(size_t)j * nr + (size_t)j], degeneracy_tolerance) &&
                fabs(weights[i] - weights[j]) > tolerance) {
                free(hc_re); free(hc_im); free(hd_re); free(hd_im); free(lambda_re); free(lambda_im);
                free(gradient); free(hessian); free(eigval); free(eigvec); free(step);
                return AIM_ERR_UNSUPPORTED;
            }

    for (int32_t orbital = 0; orbital < n_orbital_coordinates; ++orbital) {
        const size_t off = (size_t)orbital * nd2;
        double *h1c_re = (double *)malloc(nvec * sizeof(double));
        double *h1c_im = (double *)malloc(nvec * sizeof(double));
        if (!h1c_re || !h1c_im) {
            free(h1c_re); free(h1c_im);
            free(hc_re); free(hc_im); free(hd_re); free(hd_im); free(lambda_re); free(lambda_im);
            free(gradient); free(hessian); free(eigval); free(eigvec); free(step);
            return AIM_ERR_NOMEM;
        }
        aim_kr_ci_apply(dimension, n_states, orbital_h1_re + off, orbital_h1_im + off, ci_re, ci_im, h1c_re, h1c_im);
        for (int32_t root = 0; root < n_states; ++root) {
            double rr = 0.0, ri = 0.0;
            aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, root, h1c_re, h1c_im, root, &rr, &ri);
            gradient[orbital] += weights[root] * rr;
        }
        for (int32_t tangent = 0; tangent < n_ci_tangents; ++tangent) {
            const size_t d_off = (size_t)tangent * nvec;
            for (int32_t root = 0; root < n_states; ++root) {
                double rr = 0.0, ri = 0.0;
                aim_kr_ci_dot(dimension, n_states, ci_tangent_re + d_off, ci_tangent_im + d_off, root,
                              h1c_re, h1c_im, root, &rr, &ri);
                hessian[(size_t)orbital * n_coord_s + n_orb + (size_t)tangent] += 2.0 * weights[root] * rr;
            }
        }
        free(h1c_re); free(h1c_im);
    }
    for (size_t i = 0u; i < n_orb; ++i) {
        for (size_t j = 0u; j < n_orb; ++j)
            hessian[i * n_coord_s + j] = orbital_hessian_fixed[i * n_orb + j];
    }
    for (size_t i = 0u; i < n_orb; ++i)
        for (size_t j = 0u; j < n_ci; ++j) {
            const size_t ix = i * n_coord_s + n_orb + j;
            hessian[(n_orb + j) * n_coord_s + i] = hessian[ix];
        }

    for (int32_t tangent = 0; tangent < n_ci_tangents; ++tangent) {
        const size_t d_off = (size_t)tangent * nvec;
        double tangent_defect = 0.0;
        for (int32_t i = 0; i < n_states; ++i)
            for (int32_t j = 0; j < n_states; ++j) {
                double dc_re = 0.0, dc_im = 0.0, cd_re = 0.0, cd_im = 0.0;
                aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, i, ci_tangent_re + d_off, ci_tangent_im + d_off, j,
                              &dc_re, &dc_im);
                aim_kr_ci_dot(dimension, n_states, ci_tangent_re + d_off, ci_tangent_im + d_off, i, ci_re, ci_im, j,
                              &cd_re, &cd_im);
                const double defect = hypot(dc_re + cd_re, dc_im + cd_im);
                if (defect > tangent_defect) tangent_defect = defect;
            }
        if (tangent_defect > tolerance ||
            aim_kr_ci_time_reverse_defect(dimension, n_states, ci_tangent_re + d_off, ci_tangent_im + d_off,
                                          det_time_reverse_partner, det_time_reverse_phase_re,
                                          det_time_reverse_phase_im, root_time_reverse_partner,
                                          root_time_reverse_phase_re, root_time_reverse_phase_im) > tolerance) {
            free(hc_re); free(hc_im); free(hd_re); free(hd_im); free(lambda_re); free(lambda_im);
            free(gradient); free(hessian); free(eigval); free(eigvec); free(step);
            return AIM_ERR_UNSUPPORTED;
        }
        for (int32_t previous = 0; previous <= tangent; ++previous) {
            const size_t other_off = (size_t)previous * nvec;
            double inner_re = 0.0, inner_im = 0.0;
            for (int32_t root = 0; root < n_states; ++root) {
                double rr = 0.0, ri = 0.0;
                aim_kr_ci_dot(dimension, n_states, ci_tangent_re + other_off, ci_tangent_im + other_off, root,
                              ci_tangent_re + d_off, ci_tangent_im + d_off, root, &rr, &ri);
                inner_re += rr;
                inner_im += ri;
            }
            const double expected = previous == tangent ? 1.0 : 0.0;
            if (hypot(inner_re - expected, inner_im) > tolerance) {
                free(hc_re); free(hc_im); free(hd_re); free(hd_im); free(lambda_re); free(lambda_im);
                free(gradient); free(hessian); free(eigval); free(eigvec); free(step);
                return AIM_ERR_PRECISION;
            }
        }
        for (int32_t root = 0; root < n_states; ++root) {
            double rr = 0.0, ri = 0.0;
            aim_kr_ci_dot(dimension, n_states, ci_tangent_re + d_off, ci_tangent_im + d_off, root,
                          hc_re, hc_im, root, &rr, &ri);
            gradient[n_orb + (size_t)tangent] += 2.0 * weights[root] * rr;
        }
    }

    for (int32_t tangent_c = 0; tangent_c < n_ci_tangents; ++tangent_c) {
        const size_t c_off = (size_t)tangent_c * nvec;
        aim_kr_ci_apply(dimension, n_states, hamiltonian_re, hamiltonian_im,
                        ci_tangent_re + c_off, ci_tangent_im + c_off, hd_re, hd_im);
        for (int32_t tangent_b = 0; tangent_b <= tangent_c; ++tangent_b) {
            const size_t b_off = (size_t)tangent_b * nvec;
            double hterm = 0.0, correction = 0.0;
            for (int32_t root = 0; root < n_states; ++root) {
                hterm += 2.0 * weights[root] * aim_kr_ci_real_inner(
                    dimension, n_states, ci_tangent_re + b_off, ci_tangent_im + b_off, root,
                    hd_re, hd_im, root);
                for (int32_t other = 0; other < n_states; ++other) {
                    double m1_re = 0.0, m1_im = 0.0, m2_re = 0.0, m2_im = 0.0;
                    aim_kr_ci_dot(dimension, n_states, ci_tangent_re + b_off, ci_tangent_im + b_off, root,
                                  ci_tangent_re + c_off, ci_tangent_im + c_off, other, &m1_re, &m1_im);
                    aim_kr_ci_dot(dimension, n_states, ci_tangent_re + c_off, ci_tangent_im + c_off, root,
                                  ci_tangent_re + b_off, ci_tangent_im + b_off, other, &m2_re, &m2_im);
                    const double mr = m1_re + m2_re, mi = m1_im + m2_im;
                    const size_t lor = (size_t)other * nr + (size_t)root;
                    correction += weights[root] * (mr * lambda_re[lor] - mi * lambda_im[lor]);
                }
            }
            const double value = hterm - correction;
            hessian[(n_orb + (size_t)tangent_b) * n_coord_s + n_orb + (size_t)tangent_c] = value;
            hessian[(n_orb + (size_t)tangent_c) * n_coord_s + n_orb + (size_t)tangent_b] = value;
        }
    }

    double gnorm2 = 0.0;
    for (int32_t i = 0; i < n_coord; ++i) {
        if (!isfinite(gradient[i])) {
            free(hc_re); free(hc_im); free(hd_re); free(hd_im); free(lambda_re); free(lambda_im);
            free(gradient); free(hessian); free(eigval); free(eigvec); free(step);
            return AIM_ERR_PRECISION;
        }
        gnorm2 += gradient[i] * gradient[i];
    }
    const double gnorm = sqrt(gnorm2);
    if (gnorm <= tolerance) {
        memset(orbital_step_out, 0, n_orb * sizeof(double));
        if (n_ci > 0u) {
            memset(ci_step_re_out, 0, nvec * sizeof(double));
            memset(ci_step_im_out, 0, nvec * sizeof(double));
        }
        *gradient_norm_out = gnorm;
        *predicted_reduction_out = 0.0;
        *regularization_shift_out = 0.0;
        free(hc_re); free(hc_im); free(hd_re); free(hd_im); free(lambda_re); free(lambda_im);
        free(gradient); free(hessian); free(eigval); free(eigvec); free(step);
        return AIM_OK;
    }

    int32_t rc = aim_dsyev(n_coord, hessian, eigval, eigvec);
    if (rc != AIM_OK) {
        free(hc_re); free(hc_im); free(hd_re); free(hd_im); free(lambda_re); free(lambda_im);
        free(gradient); free(hessian); free(eigval); free(eigvec); free(step);
        return rc;
    }
    double eig_scale = 1.0;
    for (int32_t k = 0; k < n_coord; ++k) if (fabs(eigval[k]) > eig_scale) eig_scale = fabs(eigval[k]);
    double shift = fmax(0.0, 1e-10 * eig_scale - eigval[0]);
    double step_norm = aim_kr_joint_spectral_step(n_coord, eigval, eigvec, gradient, shift, step);
    if (!isfinite(step_norm)) {
        rc = AIM_ERR_PRECISION;
    } else if (step_norm > trust_radius) {
        double lo = shift;
        double hi = fmax(eig_scale, lo + eig_scale);
        double hi_norm = aim_kr_joint_spectral_step(n_coord, eigval, eigvec, gradient, hi, step);
        for (int32_t grow = 0; hi_norm > trust_radius && grow < 80; ++grow) {
            hi *= 2.0;
            hi_norm = aim_kr_joint_spectral_step(n_coord, eigval, eigvec, gradient, hi, step);
        }
        if (!isfinite(hi_norm) || hi_norm > trust_radius) rc = AIM_ERR_CONVERGE;
        else {
            for (int32_t iter = 0; iter < 80; ++iter) {
                const double mid = 0.5 * (lo + hi);
                const double mid_norm = aim_kr_joint_spectral_step(n_coord, eigval, eigvec, gradient, mid, step);
                if (mid_norm > trust_radius) lo = mid;
                else hi = mid;
            }
            shift = hi;
            step_norm = aim_kr_joint_spectral_step(n_coord, eigval, eigvec, gradient, shift, step);
        }
    }
    double predicted = 0.0;
    if (rc == AIM_OK) {
        double linear = 0.0, quadratic = 0.0;
        for (int32_t i = 0; i < n_coord; ++i) {
            linear += gradient[i] * step[i];
            for (int32_t j = 0; j < n_coord; ++j)
                quadratic += 0.5 * step[i] * hessian[(size_t)i * n_coord_s + (size_t)j] * step[j];
        }
        predicted = -linear - quadratic;
        if (!isfinite(predicted) || predicted < -tolerance * fmax(1.0, gnorm * step_norm)) rc = AIM_ERR_PRECISION;
        else if (predicted < 0.0) predicted = 0.0;
    }
    if (rc == AIM_OK) {
        memcpy(orbital_step_out, step, n_orb * sizeof(double));
        if (n_ci > 0u) {
            memset(ci_step_re_out, 0, nvec * sizeof(double));
            memset(ci_step_im_out, 0, nvec * sizeof(double));
            for (size_t tangent = 0u; tangent < n_ci; ++tangent) {
                const double coefficient = step[n_orb + tangent];
                const size_t offset = tangent * nvec;
                for (size_t ix = 0u; ix < nvec; ++ix) {
                    ci_step_re_out[ix] += coefficient * ci_tangent_re[offset + ix];
                    ci_step_im_out[ix] += coefficient * ci_tangent_im[offset + ix];
                }
            }
        }
        *gradient_norm_out = gnorm;
        *predicted_reduction_out = predicted;
        *regularization_shift_out = shift;
    }

    free(hc_re); free(hc_im); free(hd_re); free(hd_im); free(lambda_re); free(lambda_im);
    free(gradient); free(hessian); free(eigval); free(eigvec); free(step);
    return rc;
}

int32_t aim_gasscf_kr_ci_tangent_basis(
    int32_t dimension,
    int32_t n_states,
    int32_t time_reversal_square,
    const int32_t *det_time_reverse_partner,
    const double *det_time_reverse_phase_re,
    const double *det_time_reverse_phase_im,
    const int32_t *root_time_reverse_partner,
    const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im,
    const double *ci_re,
    const double *ci_im,
    int32_t max_tangents,
    double tolerance,
    double *tangent_re_out,
    double *tangent_im_out,
    int32_t *n_tangents_out)
{
    if (dimension < 1 || n_states < 1 || n_states > dimension || max_tangents < 1 ||
        (time_reversal_square != -1 && time_reversal_square != 1) || !det_time_reverse_partner ||
        !det_time_reverse_phase_re || !det_time_reverse_phase_im || !root_time_reverse_partner ||
        !root_time_reverse_phase_re || !root_time_reverse_phase_im || !ci_re || !ci_im ||
        !tangent_re_out || !tangent_im_out || tangent_re_out == tangent_im_out || !n_tangents_out ||
        !isfinite(tolerance) || !(tolerance > 0.0)) return AIM_ERR_ARG;
    if ((size_t)dimension > SIZE_MAX / (size_t)n_states / sizeof(double) ||
        (size_t)max_tangents > SIZE_MAX / (size_t)dimension / (size_t)n_states / sizeof(double) ||
        (size_t)n_states > SIZE_MAX / (size_t)n_states / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nd = (size_t)dimension, nr = (size_t)n_states, nvec = nd * nr, nr2 = nr * nr;
    const size_t tangent_count = (size_t)max_tangents * nvec;
    if (aim_kr_ci_map_validate(dimension, time_reversal_square, det_time_reverse_partner,
                               det_time_reverse_phase_re, det_time_reverse_phase_im, tolerance) != AIM_OK ||
        aim_kr_ci_map_validate(n_states, time_reversal_square, root_time_reverse_partner,
                               root_time_reverse_phase_re, root_time_reverse_phase_im, tolerance) != AIM_OK ||
        !aim_kr_complex_arrays_finite(nvec, ci_re, ci_im) ||
        aim_kr_ci_time_reverse_defect(dimension, n_states, ci_re, ci_im,
                                      det_time_reverse_partner, det_time_reverse_phase_re,
                                      det_time_reverse_phase_im, root_time_reverse_partner,
                                      root_time_reverse_phase_re, root_time_reverse_phase_im) > tolerance)
        return AIM_ERR_UNSUPPORTED;
    for (int32_t i = 0; i < n_states; ++i)
        for (int32_t j = 0; j < n_states; ++j) {
            double rr = 0.0, ri = 0.0;
            aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, i, ci_re, ci_im, j, &rr, &ri);
            if (hypot(rr - (i == j ? 1.0 : 0.0), ri) > tolerance) return AIM_ERR_PRECISION;
        }

    double *seed_re = (double *)calloc(nvec, sizeof(double));
    double *seed_im = (double *)calloc(nvec, sizeof(double));
    double *candidate_re = (double *)malloc(nvec * sizeof(double));
    double *candidate_im = (double *)malloc(nvec * sizeof(double));
    double *projected_re = (double *)malloc(nvec * sizeof(double));
    double *projected_im = (double *)malloc(nvec * sizeof(double));
    double *a_re = (double *)malloc(nr2 * sizeof(double));
    double *a_im = (double *)malloc(nr2 * sizeof(double));
    double *sym_re = (double *)malloc(nr2 * sizeof(double));
    double *sym_im = (double *)malloc(nr2 * sizeof(double));
    if (!seed_re || !seed_im || !candidate_re || !candidate_im || !projected_re || !projected_im ||
        !a_re || !a_im || !sym_re || !sym_im || tangent_count > SIZE_MAX / sizeof(double)) {
        free(seed_re); free(seed_im); free(candidate_re); free(candidate_im); free(projected_re); free(projected_im);
        free(a_re); free(a_im); free(sym_re); free(sym_im);
        return AIM_ERR_NOMEM;
    }
    int32_t n_tangents = 0;
    int32_t rc = AIM_OK;
    for (size_t seed = 0u; seed < nvec && rc == AIM_OK; ++seed)
        for (int component = 0; component < 2 && rc == AIM_OK; ++component) {
            memset(seed_re, 0, nvec * sizeof(double));
            memset(seed_im, 0, nvec * sizeof(double));
            if (component == 0) seed_re[seed] = 1.0;
            else seed_im[seed] = 1.0;
            for (int32_t root = 0; root < n_states; ++root)
                for (int32_t row = 0; row < dimension; ++row) {
                    const int32_t br = det_time_reverse_partner[row];
                    const int32_t bi = root_time_reverse_partner[root];
                    const size_t source = (size_t)br * nr + (size_t)bi;
                    const size_t target = (size_t)row * nr + (size_t)root;
                    const double cr = det_time_reverse_phase_re[br] * root_time_reverse_phase_re[bi] +
                                      det_time_reverse_phase_im[br] * root_time_reverse_phase_im[bi];
                    const double ci = det_time_reverse_phase_im[br] * root_time_reverse_phase_re[bi] -
                                      det_time_reverse_phase_re[br] * root_time_reverse_phase_im[bi];
                    const double tr_re = cr * seed_re[source] + ci * seed_im[source];
                    const double tr_im = ci * seed_re[source] - cr * seed_im[source];
                    projected_re[target] = 0.5 * (seed_re[target] + tr_re);
                    projected_im[target] = 0.5 * (seed_im[target] + tr_im);
                }
            for (int32_t i = 0; i < n_states; ++i)
                for (int32_t j = 0; j < n_states; ++j) {
                    double rr = 0.0, ri = 0.0;
                    for (int32_t row = 0; row < dimension; ++row) {
                        const size_t cr = (size_t)row * nr + (size_t)i;
                        const size_t zr = (size_t)row * nr + (size_t)j;
                        rr += ci_re[cr] * projected_re[zr] + ci_im[cr] * projected_im[zr];
                        ri += ci_re[cr] * projected_im[zr] - ci_im[cr] * projected_re[zr];
                    }
                    const size_t ij = (size_t)i * nr + (size_t)j;
                    a_re[ij] = rr;
                    a_im[ij] = ri;
                }
            for (int32_t i = 0; i < n_states; ++i)
                for (int32_t j = 0; j < n_states; ++j) {
                    const size_t ij = (size_t)i * nr + (size_t)j;
                    const size_t ji = (size_t)j * nr + (size_t)i;
                    sym_re[ij] = 0.5 * (a_re[ij] + a_re[ji]);
                    sym_im[ij] = 0.5 * (a_im[ij] - a_im[ji]);
                }
            for (int32_t row = 0; row < dimension; ++row)
                for (int32_t root = 0; root < n_states; ++root) {
                    double rr = 0.0, ri = 0.0;
                    for (int32_t j = 0; j < n_states; ++j) {
                        const size_t rj = (size_t)row * nr + (size_t)j;
                        const size_t jr = (size_t)j * nr + (size_t)root;
                        aim_kr_zadd_product(ci_re[rj], ci_im[rj], sym_re[jr], sym_im[jr], &rr, &ri);
                    }
                    const size_t ix = (size_t)row * nr + (size_t)root;
                    candidate_re[ix] = projected_re[ix] - rr;
                    candidate_im[ix] = projected_im[ix] - ri;
                }
            for (int pass = 0; pass < 2; ++pass)
                for (int32_t b = 0; b < n_tangents; ++b) {
                    const size_t off = (size_t)b * nvec;
                    double dot = 0.0;
                    for (size_t ix = 0u; ix < nvec; ++ix)
                        dot += candidate_re[ix] * tangent_re_out[off + ix] +
                               candidate_im[ix] * tangent_im_out[off + ix];
                    for (size_t ix = 0u; ix < nvec; ++ix) {
                        candidate_re[ix] -= dot * tangent_re_out[off + ix];
                        candidate_im[ix] -= dot * tangent_im_out[off + ix];
                    }
                }
            double norm2 = 0.0;
            for (size_t ix = 0u; ix < nvec; ++ix)
                norm2 += candidate_re[ix] * candidate_re[ix] + candidate_im[ix] * candidate_im[ix];
            const double norm = sqrt(norm2);
            if (norm <= tolerance) continue;
            if (n_tangents >= max_tangents) { rc = AIM_ERR_RANGE; break; }
            const size_t off = (size_t)n_tangents * nvec;
            for (size_t ix = 0u; ix < nvec; ++ix) {
                tangent_re_out[off + ix] = candidate_re[ix] / norm;
                tangent_im_out[off + ix] = candidate_im[ix] / norm;
            }
            ++n_tangents;
        }
    if (rc == AIM_OK) *n_tangents_out = n_tangents;
    free(seed_re); free(seed_im); free(candidate_re); free(candidate_im); free(projected_re); free(projected_im);
    free(a_re); free(a_im); free(sym_re); free(sym_im);
    return rc;
}

int32_t aim_gasscf_kr_joint_step_from_operator(
    int32_t n_spinors,
    int32_t n_determinants,
    int32_t n_states,
    int32_t n_orbital_coordinates,
    int32_t n_ci_tangents,
    const int32_t *spinor_time_reverse_partner,
    const double *spinor_time_reverse_phase_re,
    const double *spinor_time_reverse_phase_im,
    const uint64_t *determinants,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    const double *orbital_basis_re,
    const double *orbital_basis_im,
    const int32_t *root_time_reverse_partner,
    const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im,
    const double *ci_re,
    const double *ci_im,
    const double *weights,
    const double *ci_tangent_re,
    const double *ci_tangent_im,
    double degeneracy_tolerance,
    double tolerance,
    double trust_radius,
    double *orbital_step_out,
    double *ci_step_re_out,
    double *ci_step_im_out,
    double *gradient_norm_out,
    double *predicted_reduction_out,
    double *regularization_shift_out)
{
    if (n_spinors < 2 || n_spinors > 64 || (n_spinors & 1) != 0 || n_determinants < 1 || n_states < 1 ||
        n_states > n_determinants || n_orbital_coordinates < 1 || n_ci_tangents < 0 ||
        !spinor_time_reverse_partner || !spinor_time_reverse_phase_re || !spinor_time_reverse_phase_im ||
        !determinants || !h_re || !h_im || !orbital_basis_re || !orbital_basis_im ||
        !root_time_reverse_partner || !root_time_reverse_phase_re || !root_time_reverse_phase_im ||
        !ci_re || !ci_im || !weights || (n_ci_tangents > 0 && (!ci_tangent_re || !ci_tangent_im)) ||
        !orbital_step_out || !gradient_norm_out || !predicted_reduction_out || !regularization_shift_out ||
        (n_ci_tangents > 0 && (!ci_step_re_out || !ci_step_im_out)) ||
        (n_ci_tangents == 0 && (ci_step_re_out || ci_step_im_out)) ||
        !isfinite(degeneracy_tolerance) || !(degeneracy_tolerance > 0.0) ||
        !isfinite(tolerance) || !(tolerance > 0.0) || !isfinite(trust_radius) || !(trust_radius > 0.0))
        return AIM_ERR_ARG;
    if ((g_re == NULL) != (g_im == NULL) || (size_t)n_spinors > SIZE_MAX / (size_t)n_spinors / sizeof(double) ||
        (size_t)n_determinants > SIZE_MAX / (size_t)n_determinants / sizeof(double) ||
        (size_t)n_determinants > SIZE_MAX / (size_t)n_states / sizeof(double)) return AIM_ERR_RANGE;

    const size_t ns = (size_t)n_spinors;
    const size_t nd = (size_t)n_determinants;
    const size_t nr = (size_t)n_states;
    const size_t n2 = ns * ns;
    if (n2 > SIZE_MAX / n2 / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n4 = n2 * n2;
    const size_t nd2 = nd * nd;
    const size_t nvec = nd * nr;
    const size_t n_orb = (size_t)n_orbital_coordinates;
    const size_t n_ci = (size_t)n_ci_tangents;
    if (n_orb > SIZE_MAX / n2 / sizeof(double) || n_orb > SIZE_MAX / nd2 / sizeof(double) ||
        n_orb > SIZE_MAX / n_orb / sizeof(double) || n_ci > SIZE_MAX / nvec / sizeof(double) ||
        nr > SIZE_MAX / n2 / sizeof(double) || (g_re && nr > SIZE_MAX / n4 / sizeof(double)))
        return AIM_ERR_RANGE;
    const size_t h1_count = n_orb * nd2;
    const size_t fixed_hessian_count = n_orb * n_orb;
    const size_t gamma1_count = nr * n2;
    const size_t gamma2_count = g_re ? nr * n4 : 0u;
    const int32_t electron_count = aim_kr_popcount64(determinants[0]);
    const int32_t time_reversal_square = (electron_count & 1) ? -1 : 1;
    if (!aim_kr_complex_arrays_finite(n_orb * n2, orbital_basis_re, orbital_basis_im)) return AIM_ERR_ARG;
    for (size_t a = 0u; a < n_orb; ++a)
        for (size_t b = 0u; b <= a; ++b) {
            double dot = 0.0;
            const size_t a_off = a * n2, b_off = b * n2;
            for (size_t ix = 0u; ix < n2; ++ix)
                dot += orbital_basis_re[a_off + ix] * orbital_basis_re[b_off + ix] +
                       orbital_basis_im[a_off + ix] * orbital_basis_im[b_off + ix];
            const double expected = a == b ? 1.0 : 0.0;
            if (fabs(dot - expected) > tolerance) return AIM_ERR_ARG;
        }

    int32_t *det_partner = (int32_t *)malloc(nd * sizeof(int32_t));
    double *det_phase_re = (double *)malloc(nd * sizeof(double));
    double *det_phase_im = (double *)malloc(nd * sizeof(double));
    double *hamiltonian_re = (double *)malloc(nd2 * sizeof(double));
    double *hamiltonian_im = (double *)malloc(nd2 * sizeof(double));
    double *root_vec_re = (double *)malloc(nvec * sizeof(double));
    double *root_vec_im = (double *)malloc(nvec * sizeof(double));
    double *gamma1_by_state_re = (double *)malloc(gamma1_count * sizeof(double));
    double *gamma1_by_state_im = (double *)malloc(gamma1_count * sizeof(double));
    double *gamma2_by_state_re = g_re ? (double *)malloc(gamma2_count * sizeof(double)) : NULL;
    double *gamma2_by_state_im = g_re ? (double *)malloc(gamma2_count * sizeof(double)) : NULL;
    double *gamma1_re = (double *)malloc(n2 * sizeof(double));
    double *gamma1_im = (double *)malloc(n2 * sizeof(double));
    double *gamma2_re = g_re ? (double *)malloc(n4 * sizeof(double)) : NULL;
    double *gamma2_im = g_re ? (double *)malloc(n4 * sizeof(double)) : NULL;
    double *h1_re = (double *)malloc(h1_count * sizeof(double));
    double *h1_im = (double *)malloc(h1_count * sizeof(double));
    double *fixed_hessian = (double *)malloc(fixed_hessian_count * sizeof(double));
    double *dh_re = (double *)malloc(n2 * sizeof(double));
    double *dh_im = (double *)malloc(n2 * sizeof(double));
    double *dg_re = g_re ? (double *)malloc(n4 * sizeof(double)) : NULL;
    double *dg_im = g_re ? (double *)malloc(n4 * sizeof(double)) : NULL;
    int32_t rc = AIM_ERR_NOMEM;
    if (!det_partner || !det_phase_re || !det_phase_im || !hamiltonian_re || !hamiltonian_im ||
        !root_vec_re || !root_vec_im || !gamma1_by_state_re || !gamma1_by_state_im ||
        (g_re && (!gamma2_by_state_re || !gamma2_by_state_im || !gamma2_re || !gamma2_im || !dg_re || !dg_im)) ||
        !gamma1_re || !gamma1_im || !h1_re || !h1_im || !fixed_hessian || !dh_re || !dh_im) goto cleanup;

    rc = aim_gasscf_kr_ci_build_time_reverse_map(n_spinors, n_determinants, determinants,
                                                  spinor_time_reverse_partner, spinor_time_reverse_phase_re,
                                                  spinor_time_reverse_phase_im, det_partner, det_phase_re, det_phase_im);
    if (rc != AIM_OK) goto cleanup;
    rc = aim_gasscf_kr_ci_build_hamiltonian(n_spinors, n_determinants, determinants, h_re, h_im,
                                             g_re, g_im, tolerance, hamiltonian_re, hamiltonian_im);
    if (rc != AIM_OK) goto cleanup;
    for (int32_t det = 0; det < n_determinants; ++det)
        for (int32_t root = 0; root < n_states; ++root) {
            const size_t source = (size_t)det * nr + (size_t)root;
            const size_t target = (size_t)root * nd + (size_t)det;
            root_vec_re[target] = ci_re[source];
            root_vec_im[target] = ci_im[source];
        }
    for (int32_t root = 0; root < n_states; ++root) {
        const size_t off1 = (size_t)root * n2;
        rc = aim_gasscf_kr_ci_transition_rdm1(
            n_spinors, n_determinants, determinants, root_vec_re + (size_t)root * nd,
            root_vec_im + (size_t)root * nd, root_vec_re + (size_t)root * nd,
            root_vec_im + (size_t)root * nd, gamma1_by_state_re + off1, gamma1_by_state_im + off1);
        if (rc != AIM_OK) goto cleanup;
        if (g_re) {
            const size_t off2 = (size_t)root * n4;
            rc = aim_gasscf_kr_ci_transition_rdm2(
                n_spinors, n_determinants, determinants, root_vec_re + (size_t)root * nd,
                root_vec_im + (size_t)root * nd, root_vec_re + (size_t)root * nd,
                root_vec_im + (size_t)root * nd, gamma2_by_state_re + off2, gamma2_by_state_im + off2);
            if (rc != AIM_OK) goto cleanup;
        }
    }
    double tr_defect = 0.0;
    rc = aim_gasscf_kr_average_rdms(
        n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
        n_states, weights, gamma1_by_state_re, gamma1_by_state_im, gamma2_by_state_re, gamma2_by_state_im,
        gamma1_re, gamma1_im, gamma2_re, gamma2_im, tolerance, &tr_defect);
    if (rc != AIM_OK) goto cleanup;

    for (int32_t orbital = 0; orbital < n_orbital_coordinates; ++orbital) {
        const size_t basis_offset = (size_t)orbital * n2;
        const size_t h1_offset = (size_t)orbital * nd2;
        rc = aim_gasscf_kr_operator_direction(
            n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
            h_re, h_im, g_re, g_im, orbital_basis_re + basis_offset, orbital_basis_im + basis_offset,
            tolerance, dh_re, dh_im, dg_re, dg_im);
        if (rc != AIM_OK) goto cleanup;
        rc = aim_gasscf_kr_ci_build_hamiltonian(
            n_spinors, n_determinants, determinants, dh_re, dh_im, dg_re, dg_im,
            tolerance, h1_re + h1_offset, h1_im + h1_offset);
        if (rc != AIM_OK) goto cleanup;
    }
    for (int32_t a = 0; a < n_orbital_coordinates; ++a)
        for (int32_t b = a; b < n_orbital_coordinates; ++b) {
            const size_t a_offset = (size_t)a * n2, b_offset = (size_t)b * n2;
            double value = 0.0;
            rc = aim_gasscf_kr_rdm_mixed_hessian(
                n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re,
                spinor_time_reverse_phase_im, h_re, h_im, g_re, g_im,
                gamma1_re, gamma1_im, gamma2_re, gamma2_im,
                orbital_basis_re + a_offset, orbital_basis_im + a_offset,
                orbital_basis_re + b_offset, orbital_basis_im + b_offset, tolerance, &value);
            if (rc != AIM_OK) goto cleanup;
            fixed_hessian[(size_t)a * n_orb + (size_t)b] = value;
            fixed_hessian[(size_t)b * n_orb + (size_t)a] = value;
        }
    rc = aim_gasscf_kr_joint_newton_step(
        n_determinants, n_states, n_orbital_coordinates, n_ci_tangents, time_reversal_square,
        det_partner, det_phase_re, det_phase_im, root_time_reverse_partner,
        root_time_reverse_phase_re, root_time_reverse_phase_im, hamiltonian_re, hamiltonian_im,
        h1_re, h1_im, fixed_hessian, ci_re, ci_im, weights, ci_tangent_re, ci_tangent_im,
        degeneracy_tolerance, tolerance, trust_radius, orbital_step_out, ci_step_re_out, ci_step_im_out,
        gradient_norm_out, predicted_reduction_out, regularization_shift_out);

cleanup:
    free(det_partner); free(det_phase_re); free(det_phase_im); free(hamiltonian_re); free(hamiltonian_im);
    free(root_vec_re); free(root_vec_im); free(gamma1_by_state_re); free(gamma1_by_state_im);
    free(gamma2_by_state_re); free(gamma2_by_state_im); free(gamma1_re); free(gamma1_im);
    free(gamma2_re); free(gamma2_im); free(h1_re); free(h1_im); free(fixed_hessian);
    free(dh_re); free(dh_im); free(dg_re); free(dg_im);
    return rc;
}

int32_t aim_gasscf_kr_ci_stiefel_retract(
    int32_t dimension,
    int32_t n_states,
    int32_t time_reversal_square,
    const int32_t *det_time_reverse_partner,
    const double *det_time_reverse_phase_re,
    const double *det_time_reverse_phase_im,
    const int32_t *root_time_reverse_partner,
    const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im,
    const double *ci_re,
    const double *ci_im,
    const double *ci_tangent_re,
    const double *ci_tangent_im,
    double step_scale,
    double tolerance,
    double *ci_trial_re_out,
    double *ci_trial_im_out)
{
    if (dimension < 1 || n_states < 1 || n_states > dimension ||
        (time_reversal_square != -1 && time_reversal_square != 1) || !det_time_reverse_partner ||
        !det_time_reverse_phase_re || !det_time_reverse_phase_im || !root_time_reverse_partner ||
        !root_time_reverse_phase_re || !root_time_reverse_phase_im || !ci_re || !ci_im ||
        !ci_tangent_re || !ci_tangent_im || !ci_trial_re_out || !ci_trial_im_out ||
        ci_trial_re_out == ci_trial_im_out || !isfinite(step_scale) || step_scale < 0.0 ||
        !isfinite(tolerance) || !(tolerance > 0.0)) return AIM_ERR_ARG;
    if ((size_t)dimension > SIZE_MAX / (size_t)n_states / sizeof(double) ||
        (size_t)n_states > SIZE_MAX / (size_t)n_states / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n = (size_t)dimension, nr = (size_t)n_states, nvec = n * nr, nr2 = nr * nr;
    if (aim_kr_ci_map_validate(dimension, time_reversal_square, det_time_reverse_partner,
                               det_time_reverse_phase_re, det_time_reverse_phase_im, tolerance) != AIM_OK ||
        aim_kr_ci_map_validate(n_states, time_reversal_square, root_time_reverse_partner,
                               root_time_reverse_phase_re, root_time_reverse_phase_im, tolerance) != AIM_OK)
        return AIM_ERR_UNSUPPORTED;
    if (!aim_kr_complex_arrays_finite(nvec, ci_re, ci_im) ||
        !aim_kr_complex_arrays_finite(nvec, ci_tangent_re, ci_tangent_im)) return AIM_ERR_ARG;
    if (aim_kr_ci_time_reverse_defect(dimension, n_states, ci_re, ci_im,
                                      det_time_reverse_partner, det_time_reverse_phase_re,
                                      det_time_reverse_phase_im, root_time_reverse_partner,
                                      root_time_reverse_phase_re, root_time_reverse_phase_im) > tolerance ||
        aim_kr_ci_time_reverse_defect(dimension, n_states, ci_tangent_re, ci_tangent_im,
                                      det_time_reverse_partner, det_time_reverse_phase_re,
                                      det_time_reverse_phase_im, root_time_reverse_partner,
                                      root_time_reverse_phase_re, root_time_reverse_phase_im) > tolerance)
        return AIM_ERR_UNSUPPORTED;
    for (int32_t i = 0; i < n_states; ++i)
        for (int32_t j = 0; j < n_states; ++j) {
            double c_re = 0.0, c_im = 0.0, t_re = 0.0, t_im = 0.0;
            aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, i, ci_re, ci_im, j, &c_re, &c_im);
            for (int32_t row = 0; row < dimension; ++row) {
                const size_t ri = (size_t)row * nr + (size_t)i;
                const size_t rj = (size_t)row * nr + (size_t)j;
                t_re += ci_re[ri] * ci_tangent_re[rj] + ci_im[ri] * ci_tangent_im[rj];
                t_im += ci_re[ri] * ci_tangent_im[rj] - ci_im[ri] * ci_tangent_re[rj];
                t_re += ci_tangent_re[ri] * ci_re[rj] + ci_tangent_im[ri] * ci_im[rj];
                t_im += ci_tangent_re[ri] * ci_im[rj] - ci_tangent_im[ri] * ci_re[rj];
            }
            if (hypot(c_re - (i == j ? 1.0 : 0.0), c_im) > tolerance || hypot(t_re, t_im) > tolerance)
                return AIM_ERR_PRECISION;
        }

    double *y_re = (double *)malloc(nvec * sizeof(double));
    double *y_im = (double *)malloc(nvec * sizeof(double));
    double *gram_re = (double *)malloc(nr2 * sizeof(double));
    double *gram_im = (double *)malloc(nr2 * sizeof(double));
    double *evals = (double *)malloc(nr * sizeof(double));
    double *vec_re = (double *)malloc(nr2 * sizeof(double));
    double *vec_im = (double *)malloc(nr2 * sizeof(double));
    double *invroot_re = (double *)calloc(nr2, sizeof(double));
    double *invroot_im = (double *)calloc(nr2, sizeof(double));
    if (!y_re || !y_im || !gram_re || !gram_im || !evals || !vec_re || !vec_im || !invroot_re || !invroot_im) {
        free(y_re); free(y_im); free(gram_re); free(gram_im); free(evals); free(vec_re); free(vec_im);
        free(invroot_re); free(invroot_im);
        return AIM_ERR_NOMEM;
    }
    for (size_t ix = 0u; ix < nvec; ++ix) {
        y_re[ix] = ci_re[ix] + step_scale * ci_tangent_re[ix];
        y_im[ix] = ci_im[ix] + step_scale * ci_tangent_im[ix];
    }
    for (int32_t i = 0; i < n_states; ++i)
        for (int32_t j = 0; j < n_states; ++j) {
            double rr = 0.0, ri = 0.0;
            for (int32_t row = 0; row < dimension; ++row) {
                const size_t a = (size_t)row * nr + (size_t)i;
                const size_t b = (size_t)row * nr + (size_t)j;
                rr += y_re[a] * y_re[b] + y_im[a] * y_im[b];
                ri += y_re[a] * y_im[b] - y_im[a] * y_re[b];
            }
            const size_t ij = (size_t)i * nr + (size_t)j;
            gram_re[ij] = rr;
            gram_im[ij] = ri;
        }
    int32_t rc = aim_hermitian_eig(n_states, gram_re, gram_im, evals, vec_re, vec_im);
    if (rc == AIM_OK) {
        for (int32_t k = 0; k < n_states; ++k) {
            if (!(evals[k] > tolerance) || !isfinite(evals[k])) { rc = AIM_ERR_CONVERGE; break; }
            const double factor = 1.0 / sqrt(evals[k]);
            for (int32_t i = 0; i < n_states; ++i)
                for (int32_t j = 0; j < n_states; ++j) {
                    const size_t ik = (size_t)i * nr + (size_t)k;
                    const size_t jk = (size_t)j * nr + (size_t)k;
                    const size_t ij = (size_t)i * nr + (size_t)j;
                    invroot_re[ij] += factor * (vec_re[ik] * vec_re[jk] + vec_im[ik] * vec_im[jk]);
                    invroot_im[ij] += factor * (vec_im[ik] * vec_re[jk] - vec_re[ik] * vec_im[jk]);
                }
        }
    }
    if (rc == AIM_OK) {
        for (int32_t row = 0; row < dimension; ++row)
            for (int32_t j = 0; j < n_states; ++j) {
                double rr = 0.0, ri = 0.0;
                for (int32_t k = 0; k < n_states; ++k) {
                    const size_t rk = (size_t)row * nr + (size_t)k;
                    const size_t kj = (size_t)k * nr + (size_t)j;
                    aim_kr_zadd_product(y_re[rk], y_im[rk], invroot_re[kj], invroot_im[kj], &rr, &ri);
                }
                const size_t rj = (size_t)row * nr + (size_t)j;
                ci_trial_re_out[rj] = rr;
                ci_trial_im_out[rj] = ri;
            }
        if (aim_kr_ci_time_reverse_defect(dimension, n_states, ci_trial_re_out, ci_trial_im_out,
                                          det_time_reverse_partner, det_time_reverse_phase_re,
                                          det_time_reverse_phase_im, root_time_reverse_partner,
                                          root_time_reverse_phase_re, root_time_reverse_phase_im) > tolerance)
            rc = AIM_ERR_PRECISION;
        for (int32_t i = 0; i < n_states && rc == AIM_OK; ++i)
            for (int32_t j = 0; j < n_states; ++j) {
                double rr = 0.0, ri = 0.0;
                aim_kr_ci_dot(dimension, n_states, ci_trial_re_out, ci_trial_im_out, i,
                              ci_trial_re_out, ci_trial_im_out, j, &rr, &ri);
                if (hypot(rr - (i == j ? 1.0 : 0.0), ri) > tolerance) { rc = AIM_ERR_PRECISION; break; }
            }
    }
    free(y_re); free(y_im); free(gram_re); free(gram_im); free(evals); free(vec_re); free(vec_im);
    free(invroot_re); free(invroot_im);
    return rc;
}

static double aim_kr_vector_norm(int32_t n, const double *re, const double *im)
{
    double norm2 = 0.0;
    for (int32_t i = 0; i < n; ++i) norm2 += re[i] * re[i] + im[i] * im[i];
    return sqrt(norm2);
}

static void aim_kr_vector_axpy(int32_t n, double ar, double ai, const double *x_re, const double *x_im,
                               double *y_re, double *y_im)
{
    for (int32_t i = 0; i < n; ++i) {
        y_re[i] += ar * x_re[i] - ai * x_im[i];
        y_im[i] += ar * x_im[i] + ai * x_re[i];
    }
}

static void aim_kr_vector_dot(int32_t n, const double *left_re, const double *left_im,
                              const double *right_re, const double *right_im,
                              double *dot_re, double *dot_im)
{
    *dot_re = 0.0;
    *dot_im = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        *dot_re += left_re[i] * right_re[i] + left_im[i] * right_im[i];
        *dot_im += left_re[i] * right_im[i] - left_im[i] * right_re[i];
    }
}

static void aim_kr_ci_vector_time_reverse(
    int32_t dimension,
    const int32_t *det_partner,
    const double *det_phase_re,
    const double *det_phase_im,
    const double *vector_re,
    const double *vector_im,
    double *reverse_re,
    double *reverse_im)
{
    for (int32_t row = 0; row < dimension; ++row) {
        const int32_t source = det_partner[row];
        const double pr = det_phase_re[source], pi = det_phase_im[source];
        reverse_re[row] = pr * vector_re[source] + pi * vector_im[source];
        reverse_im[row] = pi * vector_re[source] - pr * vector_im[source];
    }
}

static int32_t aim_kr_ci_orthogonalize_vector(
    int32_t dimension,
    int32_t n_roots,
    const double *roots_re,
    const double *roots_im,
    int32_t n_existing,
    const double *extra_re,
    const double *extra_im,
    double *vector_re,
    double *vector_im,
    double tolerance)
{
    if (n_existing < 0 || n_existing > n_roots || (n_existing > 0 && (!roots_re || !roots_im)) ||
        ((extra_re == NULL) != (extra_im == NULL))) return AIM_ERR_ARG;
    for (int32_t pass = 0; pass < 2; ++pass) {
        for (int32_t root = 0; root < n_existing; ++root) {
            const size_t root_offset = (size_t)root;
            double dot_re = 0.0, dot_im = 0.0;
            for (int32_t row = 0; row < dimension; ++row) {
                const size_t ix = (size_t)row * (size_t)n_roots + root_offset;
                dot_re += roots_re[ix] * vector_re[row] + roots_im[ix] * vector_im[row];
                dot_im += roots_re[ix] * vector_im[row] - roots_im[ix] * vector_re[row];
            }
            for (int32_t row = 0; row < dimension; ++row) {
                const size_t ix = (size_t)row * (size_t)n_roots + root_offset;
                vector_re[row] -= roots_re[ix] * dot_re - roots_im[ix] * dot_im;
                vector_im[row] -= roots_re[ix] * dot_im + roots_im[ix] * dot_re;
            }
        }
        if (extra_re && extra_im) {
            double dot_re = 0.0, dot_im = 0.0;
            aim_kr_vector_dot(dimension, extra_re, extra_im, vector_re, vector_im, &dot_re, &dot_im);
            aim_kr_vector_axpy(dimension, -dot_re, -dot_im, extra_re, extra_im, vector_re, vector_im);
        }
    }
    const double norm = aim_kr_vector_norm(dimension, vector_re, vector_im);
    if (!isfinite(norm)) return AIM_ERR_PRECISION;
    if (norm <= tolerance) return AIM_ERR_CONVERGE;
    for (int32_t row = 0; row < dimension; ++row) {
        vector_re[row] /= norm;
        vector_im[row] /= norm;
    }
    return AIM_OK;
}

static int32_t aim_kr_ci_initial_roots(
    int32_t dimension,
    int32_t n_states,
    int32_t time_reversal_square,
    const int32_t *det_partner,
    const double *det_phase_re,
    const double *det_phase_im,
    const double *hamiltonian_re,
    const double *hamiltonian_im,
    double tolerance,
    double degeneracy_tolerance,
    const double *weights,
    double *ci_re_out,
    double *ci_im_out,
    int32_t *root_partner_out,
    double *root_phase_re_out,
    double *root_phase_im_out)
{
    if (dimension < 1 || n_states < 1 || n_states > dimension ||
        (time_reversal_square != 1 && time_reversal_square != -1) || !det_partner || !det_phase_re ||
        !det_phase_im || !hamiltonian_re || !hamiltonian_im || !weights || !ci_re_out || !ci_im_out ||
        !root_partner_out || !root_phase_re_out || !root_phase_im_out ||
        (time_reversal_square == -1 && (n_states & 1) != 0)) return AIM_ERR_ARG;
    const size_t nd = (size_t)dimension, nr = (size_t)n_states;
    if (nd > SIZE_MAX / nd / sizeof(double) || nd > SIZE_MAX / nr / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nd2 = nd * nd, nvec = nd * nr;
    double *eigenvalues = (double *)malloc(nd * sizeof(double));
    double *eigen_re = (double *)malloc(nd2 * sizeof(double));
    double *eigen_im = (double *)malloc(nd2 * sizeof(double));
    double *candidate_re = (double *)malloc(nd * sizeof(double));
    double *candidate_im = (double *)malloc(nd * sizeof(double));
    double *reverse_re = (double *)malloc(nd * sizeof(double));
    double *reverse_im = (double *)malloc(nd * sizeof(double));
    double *alternate_re = (double *)malloc(nd * sizeof(double));
    double *alternate_im = (double *)malloc(nd * sizeof(double));
    if (!eigenvalues || !eigen_re || !eigen_im || !candidate_re || !candidate_im ||
        !reverse_re || !reverse_im || !alternate_re || !alternate_im) {
        free(eigenvalues); free(eigen_re); free(eigen_im); free(candidate_re); free(candidate_im);
        free(reverse_re); free(reverse_im); free(alternate_re); free(alternate_im);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_hermitian_eig(dimension, hamiltonian_re, hamiltonian_im,
                                    eigenvalues, eigen_re, eigen_im);
    if (rc == AIM_OK) {
        memset(ci_re_out, 0, nvec * sizeof(double));
        memset(ci_im_out, 0, nvec * sizeof(double));
        for (int32_t root = 0; root < n_states; ++root) {
            root_partner_out[root] = root;
            root_phase_re_out[root] = 1.0;
            root_phase_im_out[root] = 0.0;
        }
        int32_t selected = 0;
        for (int32_t eigen = 0; eigen < dimension && selected < n_states && rc == AIM_OK; ++eigen) {
            for (int32_t row = 0; row < dimension; ++row) {
                const size_t ix = (size_t)row * nd + (size_t)eigen;
                candidate_re[row] = eigen_re[ix];
                candidate_im[row] = eigen_im[ix];
            }
            rc = aim_kr_ci_orthogonalize_vector(dimension, n_states, ci_re_out, ci_im_out,
                                                selected, NULL, NULL, candidate_re, candidate_im, tolerance);
            if (rc == AIM_ERR_CONVERGE) { rc = AIM_OK; continue; }
            if (rc != AIM_OK) break;
            aim_kr_ci_vector_time_reverse(dimension, det_partner, det_phase_re, det_phase_im,
                                           candidate_re, candidate_im, reverse_re, reverse_im);
            if (time_reversal_square == -1) {
                rc = aim_kr_ci_orthogonalize_vector(dimension, n_states, ci_re_out, ci_im_out,
                                                    selected, candidate_re, candidate_im,
                                                    reverse_re, reverse_im, tolerance);
                if (rc == AIM_ERR_CONVERGE) { rc = AIM_OK; continue; }
                if (rc != AIM_OK) break;
                if (selected + 1 >= n_states ||
                    fabs(weights[selected] - weights[selected + 1]) > tolerance) {
                    rc = AIM_ERR_UNSUPPORTED;
                    break;
                }
                for (int32_t row = 0; row < dimension; ++row) {
                    const size_t a = (size_t)row * nr + (size_t)selected;
                    const size_t b = a + 1u;
                    ci_re_out[a] = candidate_re[row];
                    ci_im_out[a] = candidate_im[row];
                    ci_re_out[b] = reverse_re[row];
                    ci_im_out[b] = reverse_im[row];
                }
                root_partner_out[selected] = selected + 1;
                root_partner_out[selected + 1] = selected;
                root_phase_re_out[selected] = 1.0;
                root_phase_im_out[selected] = 0.0;
                root_phase_re_out[selected + 1] = -1.0;
                root_phase_im_out[selected + 1] = 0.0;
                selected += 2;
            } else {
                for (int32_t row = 0; row < dimension; ++row) {
                    alternate_re[row] = candidate_re[row] + reverse_re[row];
                    alternate_im[row] = candidate_im[row] + reverse_im[row];
                }
                int32_t even_rc = aim_kr_ci_orthogonalize_vector(
                    dimension, n_states, ci_re_out, ci_im_out, selected, NULL, NULL,
                    alternate_re, alternate_im, tolerance);
                if (even_rc != AIM_OK && even_rc != AIM_ERR_CONVERGE) { rc = even_rc; break; }
                if (even_rc == AIM_ERR_CONVERGE) {
                    for (int32_t row = 0; row < dimension; ++row) {
                        alternate_re[row] = -candidate_im[row] + reverse_im[row];
                        alternate_im[row] = candidate_re[row] - reverse_re[row];
                    }
                    even_rc = aim_kr_ci_orthogonalize_vector(
                        dimension, n_states, ci_re_out, ci_im_out, selected, NULL, NULL,
                        alternate_re, alternate_im, tolerance);
                    if (even_rc != AIM_OK && even_rc != AIM_ERR_CONVERGE) { rc = even_rc; break; }
                }
                if (even_rc == AIM_ERR_CONVERGE) continue;
                for (int32_t row = 0; row < dimension; ++row) {
                    const size_t ix = (size_t)row * nr + (size_t)selected;
                    ci_re_out[ix] = alternate_re[row];
                    ci_im_out[ix] = alternate_im[row];
                }
                double defect = 0.0;
                for (int32_t row = 0; row < dimension; ++row) {
                    const size_t ix = (size_t)row * nr + (size_t)selected;
                    candidate_re[row] = ci_re_out[ix];
                    candidate_im[row] = ci_im_out[ix];
                }
                aim_kr_ci_vector_time_reverse(dimension, det_partner, det_phase_re, det_phase_im,
                                               candidate_re, candidate_im, reverse_re, reverse_im);
                for (int32_t row = 0; row < dimension; ++row) {
                    const double d = hypot(candidate_re[row] - reverse_re[row], candidate_im[row] - reverse_im[row]);
                    if (d > defect) defect = d;
                }
                if (defect > 10.0 * tolerance) { rc = AIM_ERR_PRECISION; break; }
                ++selected;
            }
        }
        if (rc == AIM_OK && selected != n_states) rc = AIM_ERR_CONVERGE;
        if (rc == AIM_OK && aim_kr_ci_time_reverse_defect(
                dimension, n_states, ci_re_out, ci_im_out, det_partner, det_phase_re, det_phase_im,
                root_partner_out, root_phase_re_out, root_phase_im_out) > 10.0 * tolerance) rc = AIM_ERR_PRECISION;
        double *hc_re = (double *)malloc(nvec * sizeof(double));
        double *hc_im = (double *)malloc(nvec * sizeof(double));
        if (rc == AIM_OK && (!hc_re || !hc_im)) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) {
            aim_kr_ci_apply(dimension, n_states, hamiltonian_re, hamiltonian_im,
                            ci_re_out, ci_im_out, hc_re, hc_im);
            double *root_energy = (double *)malloc((size_t)n_states * sizeof(double));
            if (!root_energy) rc = AIM_ERR_NOMEM;
            else {
                for (int32_t root = 0; root < n_states; ++root) {
                    double rr = 0.0, ri = 0.0;
                    aim_kr_ci_dot(dimension, n_states, ci_re_out, ci_im_out, root,
                                  hc_re, hc_im, root, &rr, &ri);
                    root_energy[root] = rr;
                }
                for (int32_t i = 0; i < n_states && rc == AIM_OK; ++i)
                    for (int32_t j = i + 1; j < n_states; ++j)
                        if (aim_kr_ci_degenerate(root_energy[i], root_energy[j], degeneracy_tolerance) &&
                            fabs(weights[i] - weights[j]) > tolerance) {
                            rc = AIM_ERR_UNSUPPORTED;
                            break;
                        }
                free(root_energy);
            }
        }
        free(hc_re); free(hc_im);
    }
    free(eigenvalues); free(eigen_re); free(eigen_im); free(candidate_re); free(candidate_im);
    free(reverse_re); free(reverse_im); free(alternate_re); free(alternate_im);
    return rc;
}

static int32_t aim_kr_ci_energy_residual(
    int32_t dimension,
    int32_t n_states,
    const double *hamiltonian_re,
    const double *hamiltonian_im,
    const double *ci_re,
    const double *ci_im,
    const double *weights,
    double tolerance,
    double *energy_out,
    double *residual_norm_out)
{
    if (dimension < 1 || n_states < 1 || n_states > dimension || !hamiltonian_re || !hamiltonian_im ||
        !ci_re || !ci_im || !weights || !energy_out || !residual_norm_out ||
        (size_t)dimension > SIZE_MAX / (size_t)n_states / sizeof(double) ||
        (size_t)n_states > SIZE_MAX / (size_t)n_states / sizeof(double)) return AIM_ERR_ARG;
    const size_t nd = (size_t)dimension, nr = (size_t)n_states, nvec = nd * nr;
    double *hc_re = (double *)malloc(nvec * sizeof(double));
    double *hc_im = (double *)malloc(nvec * sizeof(double));
    double *lambda_re = (double *)malloc(nr * nr * sizeof(double));
    double *lambda_im = (double *)malloc(nr * nr * sizeof(double));
    if (!hc_re || !hc_im || !lambda_re || !lambda_im) {
        free(hc_re); free(hc_im); free(lambda_re); free(lambda_im);
        return AIM_ERR_NOMEM;
    }
    aim_kr_ci_apply(dimension, n_states, hamiltonian_re, hamiltonian_im, ci_re, ci_im, hc_re, hc_im);
    double energy = 0.0;
    for (int32_t i = 0; i < n_states; ++i)
        for (int32_t j = 0; j < n_states; ++j) {
            double rr = 0.0, ri = 0.0;
            aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, i, hc_re, hc_im, j, &rr, &ri);
            lambda_re[(size_t)i * nr + (size_t)j] = rr;
            lambda_im[(size_t)i * nr + (size_t)j] = ri;
            if (i == j) energy += weights[i] * rr;
        }
    double residual2 = 0.0;
    for (int32_t row = 0; row < dimension; ++row)
        for (int32_t root = 0; root < n_states; ++root) {
            double rr = weights[root] * hc_re[(size_t)row * nr + (size_t)root];
            double ri = weights[root] * hc_im[(size_t)row * nr + (size_t)root];
            for (int32_t source = 0; source < n_states; ++source) {
                const double scale = 0.5 * (weights[root] + weights[source]);
                const size_t lambda = (size_t)source * nr + (size_t)root;
                const size_t c = (size_t)row * nr + (size_t)source;
                const double ar = scale * lambda_re[lambda], ai = scale * lambda_im[lambda];
                rr -= ci_re[c] * ar - ci_im[c] * ai;
                ri -= ci_re[c] * ai + ci_im[c] * ar;
            }
            residual2 += rr * rr + ri * ri;
        }
    const double residual = sqrt(residual2);
    int32_t rc = AIM_OK;
    if (!isfinite(energy) || !isfinite(residual) || residual < 0.0 || !(tolerance > 0.0)) rc = AIM_ERR_PRECISION;
    else {
        *energy_out = energy;
        *residual_norm_out = residual;
    }
    free(hc_re); free(hc_im); free(lambda_re); free(lambda_im);
    return rc;
}

static void aim_kr_matrix_multiply(
    int32_t n, const double *a_re, const double *a_im, const double *b_re, const double *b_im,
    double *out_re, double *out_im)
{
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q) {
            double rr = 0.0, ri = 0.0;
            for (int32_t k = 0; k < n; ++k)
                aim_kr_zadd_product(a_re[aim_kr_i2((size_t)n, (size_t)p, (size_t)k)],
                                    a_im[aim_kr_i2((size_t)n, (size_t)p, (size_t)k)],
                                    b_re[aim_kr_i2((size_t)n, (size_t)k, (size_t)q)],
                                    b_im[aim_kr_i2((size_t)n, (size_t)k, (size_t)q)], &rr, &ri);
            const size_t pq = aim_kr_i2((size_t)n, (size_t)p, (size_t)q);
            out_re[pq] = rr;
            out_im[pq] = ri;
        }
}

static double aim_kr_complex_difference_norm(size_t count,
                                            const double *a_re, const double *a_im,
                                            const double *b_re, const double *b_im)
{
    double norm2 = 0.0;
    for (size_t ix = 0u; ix < count; ++ix) {
        const double dr = a_re[ix] - b_re[ix];
        const double di = a_im[ix] - b_im[ix];
        norm2 += dr * dr + di * di;
    }
    return sqrt(norm2);
}

static int32_t aim_kr_solve_operator_validate_spec(
    int32_t n_spinors,
    int32_t n_kramers_pairs,
    const aim_gasscf_kr_operator_spec *spec,
    const double *weights,
    int32_t *max_determinants_out,
    int32_t *max_iterations_out,
    int32_t *max_backtracks_out,
    double *grad_tol_out,
    double *residual_tol_out,
    double *degeneracy_tol_out,
    double *numerical_tol_out,
    double *trust_radius_out)
{
    if (n_spinors < 2 || n_spinors > 32 || (n_spinors & 1) != 0 || n_kramers_pairs != n_spinors / 2 ||
        !spec || !weights || !max_determinants_out || !max_iterations_out || !max_backtracks_out ||
        !grad_tol_out || !residual_tol_out || !degeneracy_tol_out || !numerical_tol_out || !trust_radius_out ||
        spec->n_electrons < 0 || spec->n_electrons > n_spinors || spec->n_gas < 1 ||
        spec->n_gas > AIM_GASSCF_MAX_SPACES || spec->n_states < 1 || spec->n_states > 128 ||
        spec->max_determinants < 1 || spec->max_determinants > 128) return AIM_ERR_ARG;
    if (spec->n_states > spec->max_determinants) return AIM_ERR_ARG;
    if ((spec->n_electrons & 1) != 0 && (spec->n_states & 1) != 0) return AIM_ERR_UNSUPPORTED;
    const int32_t max_iterations = spec->max_iterations > 0 ? spec->max_iterations : 100;
    const int32_t max_backtracks = spec->max_backtracks > 0 ? spec->max_backtracks : 8;
    const double grad_tol = spec->grad_tolerance > 0.0 ? spec->grad_tolerance : 1e-6;
    const double residual_tol = spec->residual_tolerance > 0.0 ? spec->residual_tolerance : 1e-7;
    const double degeneracy_tol = spec->degeneracy_tolerance > 0.0 ? spec->degeneracy_tolerance : 1e-8;
    const double numerical_tol = spec->numerical_tolerance > 0.0 ? spec->numerical_tolerance : 1e-9;
    const double trust_radius = spec->initial_trust_radius > 0.0 ? spec->initial_trust_radius : 0.1;
    if (max_iterations > 200 || max_backtracks > 16 || !isfinite(grad_tol) || !isfinite(residual_tol) ||
        !isfinite(degeneracy_tol) || !isfinite(numerical_tol) || !isfinite(trust_radius) ||
        !(grad_tol > 0.0) || !(residual_tol > 0.0) || !(degeneracy_tol > 0.0) ||
        !(numerical_tol > 0.0) || !(trust_radius > 0.0) || trust_radius > 2.0) return AIM_ERR_ARG;
    double weight_sum = 0.0;
    for (int32_t state = 0; state < spec->n_states; ++state) {
        if (!isfinite(weights[state]) || !(weights[state] > 0.0)) return AIM_ERR_ARG;
        weight_sum += weights[state];
    }
    if (fabs(weight_sum - 1.0) > numerical_tol) return AIM_ERR_ARG;
    *max_determinants_out = spec->max_determinants;
    *max_iterations_out = max_iterations;
    *max_backtracks_out = max_backtracks;
    *grad_tol_out = grad_tol;
    *residual_tol_out = residual_tol;
    *degeneracy_tol_out = degeneracy_tol;
    *numerical_tol_out = numerical_tol;
    *trust_radius_out = trust_radius;
    return AIM_OK;
}

static int32_t aim_kr_solve_report_error(aim_gasscf_kr_operator_report *report, int32_t status, const char *detail)
{
    if (report) {
        report->status = status;
        if (detail) snprintf(report->detail, sizeof(report->detail), "%s", detail);
    }
    return status;
}

int32_t aim_gasscf_kr_solve_operator(
    int32_t operator_kind,
    int32_t positive_energy_asserted,
    int32_t fixed_projector_rank,
    int32_t kinetic_balance,
    int32_t normalization_verified,
    double overlap_defect,
    double normalization_tolerance,
    double nuclear_repulsion_ha,
    int32_t n_spinors,
    const int32_t *spinor_time_reverse_partner,
    const double *spinor_time_reverse_phase_re,
    const double *spinor_time_reverse_phase_im,
    int32_t n_kramers_pairs,
    const int32_t *pair_first_spinor,
    const int32_t *pair_second_spinor,
    const int32_t *pair_space,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    const aim_gasscf_kr_operator_spec *spec,
    const double *weights,
    uint64_t *determinants_out,
    double *orbital_unitary_re_out,
    double *orbital_unitary_im_out,
    double *ci_re_out,
    double *ci_im_out,
    int32_t *root_time_reverse_partner_out,
    double *root_time_reverse_phase_re_out,
    double *root_time_reverse_phase_im_out,
    aim_gasscf_kr_operator_report *report_out)
{
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (!report_out || (operator_kind < 1 || operator_kind > 3) || positive_energy_asserted != 1 ||
        fixed_projector_rank != n_spinors || !isfinite(nuclear_repulsion_ha) || nuclear_repulsion_ha < 0.0 ||
        kinetic_balance != 1 || normalization_verified != 1 || !isfinite(overlap_defect) ||
        !isfinite(normalization_tolerance) || !(normalization_tolerance > 0.0) ||
        overlap_defect > normalization_tolerance ||
        !spinor_time_reverse_partner || !spinor_time_reverse_phase_re || !spinor_time_reverse_phase_im ||
        !pair_first_spinor || !pair_second_spinor || !pair_space || !h_re || !h_im || !g_re || !g_im ||
        !determinants_out || !orbital_unitary_re_out || !orbital_unitary_im_out || !ci_re_out || !ci_im_out ||
        !root_time_reverse_partner_out || !root_time_reverse_phase_re_out || !root_time_reverse_phase_im_out ||
        h_re == h_im || g_re == g_im || orbital_unitary_re_out == orbital_unitary_im_out ||
        ci_re_out == ci_im_out || root_time_reverse_phase_re_out == root_time_reverse_phase_im_out)
        return aim_kr_solve_report_error(report_out, AIM_ERR_ARG, "invalid KR-SA-GASSCF operator arguments");
    int32_t max_determinants = 0, max_iterations = 0, max_backtracks = 0;
    double grad_tol = 0.0, residual_tol = 0.0, degeneracy_tol = 0.0, numerical_tol = 0.0, trust_radius = 0.0;
    int32_t rc = aim_kr_solve_operator_validate_spec(
        n_spinors, n_kramers_pairs, spec, weights, &max_determinants, &max_iterations, &max_backtracks,
        &grad_tol, &residual_tol, &degeneracy_tol, &numerical_tol, &trust_radius);
    if (rc != AIM_OK) {
        report_out->status = rc;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "invalid KR-SA-GASSCF operator or convergence specification");
        return rc;
    }
    uint64_t *determinants = NULL;
    int32_t n_determinants = 0;
    size_t nvec = 0u, nd2 = 0u;
    int state_ready = 0;
    const size_t ns = (size_t)n_spinors, nd2s = (size_t)max_determinants * (size_t)max_determinants;
    if (ns > SIZE_MAX / ns / sizeof(double))
        return aim_kr_solve_report_error(report_out, AIM_ERR_RANGE, "spinor matrix size overflows addressable memory");
    const size_t n2 = ns * ns;
    if (n2 > SIZE_MAX / n2 / sizeof(double))
        return aim_kr_solve_report_error(report_out, AIM_ERR_RANGE, "spinor two-electron tensor size overflows addressable memory");
    const size_t n4 = n2 * n2;
    if ((size_t)spec->n_states > 4u * 1024u * 1024u / n4 ||
        (size_t)spec->n_states > SIZE_MAX / (size_t)max_determinants / sizeof(double)) {
        report_out->status = AIM_ERR_RANGE;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "KR spinor RDM working set exceeds the bounded dense source slice");
        return AIM_ERR_RANGE;
    }
    if (!aim_kr_complex_arrays_finite(n2, h_re, h_im) || !aim_kr_complex_arrays_finite(n4, g_re, g_im)) {
        report_out->status = AIM_ERR_ARG;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "KR operator contains a nonfinite integral");
        return AIM_ERR_ARG;
    }
    if (aim_kr_time_reverse_map_validate(n_spinors, spinor_time_reverse_partner,
                                         spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
                                         numerical_tol) != AIM_OK) {
        report_out->status = AIM_ERR_UNSUPPORTED;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "KR operator requires a valid spinor T^2=-1 pair map");
        return AIM_ERR_UNSUPPORTED;
    }
    const double operator_h_scale = fmax(1.0, aim_kr_max_abs(n2, h_re, h_im));
    const double operator_g_scale = fmax(1.0, aim_kr_max_abs(n4, g_re, g_im));
    if (aim_kr_tr_defect_1_map(n_spinors, spinor_time_reverse_partner,
                               spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
                               h_re, h_im) > numerical_tol * operator_h_scale ||
        aim_kr_tr_defect_2_map(n_spinors, spinor_time_reverse_partner,
                               spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
                               g_re, g_im) > numerical_tol * operator_g_scale) {
        report_out->status = AIM_ERR_UNSUPPORTED;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "KR-SA-GASSCF accepts only field-free time-reversal-even spinor operators");
        return AIM_ERR_UNSUPPORTED;
    }
    for (int32_t pair = 0; pair < n_kramers_pairs; ++pair) {
        const int32_t first = pair_first_spinor[pair], second = pair_second_spinor[pair];
        if (first < 0 || first >= n_spinors || second < 0 || second >= n_spinors || first == second ||
            spinor_time_reverse_partner[first] != second || spinor_time_reverse_partner[second] != first ||
            pair_space[pair] < -1 || pair_space[pair] > spec->n_gas) {
            report_out->status = AIM_ERR_UNSUPPORTED;
            snprintf(report_out->detail, sizeof(report_out->detail), "%s", "GAS assignment must close complete certified Kramers pairs");
            return AIM_ERR_UNSUPPORTED;
        }
    }
    if ((size_t)max_determinants > SIZE_MAX / (size_t)spec->n_states / sizeof(double) ||
        (size_t)max_determinants > SIZE_MAX / sizeof(uint64_t))
        return aim_kr_solve_report_error(report_out, AIM_ERR_RANGE, "CI output buffer size overflows addressable memory");
    int32_t *space_by_spinor = (int32_t *)malloc(ns * sizeof(int32_t));
    int32_t *det_partner = (int32_t *)malloc((size_t)max_determinants * sizeof(int32_t));
    double *det_phase_re = (double *)malloc((size_t)max_determinants * sizeof(double));
    double *det_phase_im = (double *)malloc((size_t)max_determinants * sizeof(double));
    double *current_h_re = (double *)malloc(n2 * sizeof(double));
    double *current_h_im = (double *)malloc(n2 * sizeof(double));
    double *trial_h_re = (double *)malloc(n2 * sizeof(double));
    double *trial_h_im = (double *)malloc(n2 * sizeof(double));
    double *current_g_re = (double *)malloc(n4 * sizeof(double));
    double *current_g_im = (double *)malloc(n4 * sizeof(double));
    double *trial_g_re = (double *)malloc(n4 * sizeof(double));
    double *trial_g_im = (double *)malloc(n4 * sizeof(double));
    double *hamiltonian_re = (double *)malloc(nd2s * sizeof(double));
    double *hamiltonian_im = (double *)malloc(nd2s * sizeof(double));
    double *trial_hamiltonian_re = (double *)malloc(nd2s * sizeof(double));
    double *trial_hamiltonian_im = (double *)malloc(nd2s * sizeof(double));
    const size_t ci_capacity = (size_t)max_determinants * (size_t)spec->n_states;
    double *ci_re = (double *)malloc(ci_capacity * sizeof(double));
    double *ci_im = (double *)malloc(ci_capacity * sizeof(double));
    double *trial_ci_re = (double *)malloc(ci_capacity * sizeof(double));
    double *trial_ci_im = (double *)malloc(ci_capacity * sizeof(double));
    double *ci_step_re = (double *)malloc(ci_capacity * sizeof(double));
    double *ci_step_im = (double *)malloc(ci_capacity * sizeof(double));
    double *unitary_step_re = (double *)malloc(n2 * sizeof(double));
    double *unitary_step_im = (double *)malloc(n2 * sizeof(double));
    double *unitary_total_re = (double *)calloc(n2, sizeof(double));
    double *unitary_total_im = (double *)calloc(n2, sizeof(double));
    double *unitary_next_re = (double *)malloc(n2 * sizeof(double));
    double *unitary_next_im = (double *)malloc(n2 * sizeof(double));
    double *generator_re = (double *)calloc(n2, sizeof(double));
    double *generator_im = (double *)calloc(n2, sizeof(double));
    double *orbital_step = NULL;
    int32_t *root_partner = (int32_t *)malloc((size_t)spec->n_states * sizeof(int32_t));
    double *root_phase_re = (double *)malloc((size_t)spec->n_states * sizeof(double));
    double *root_phase_im = (double *)malloc((size_t)spec->n_states * sizeof(double));
    double *orbital_space_basis_re = NULL, *orbital_space_basis_im = NULL;
    double *ci_tangent_re = NULL, *ci_tangent_im = NULL;
    int32_t n_orbital = 0, n_ci_tangents = 0;
    int32_t time_reversal_square = (spec->n_electrons & 1) ? -1 : 1;
    if (!space_by_spinor || !det_partner || !det_phase_re || !det_phase_im ||
        !current_h_re || !current_h_im || !trial_h_re || !trial_h_im || !current_g_re || !current_g_im ||
        !trial_g_re || !trial_g_im || !hamiltonian_re || !hamiltonian_im || !trial_hamiltonian_re ||
        !trial_hamiltonian_im || !ci_re || !ci_im || !trial_ci_re || !trial_ci_im || !ci_step_re || !ci_step_im ||
        !unitary_step_re || !unitary_step_im || !unitary_total_re || !unitary_total_im || !unitary_next_re ||
        !unitary_next_im || !generator_re || !generator_im || !root_partner || !root_phase_re || !root_phase_im) {
        rc = AIM_ERR_NOMEM;
        goto solve_cleanup;
    }
    for (int32_t i = 0; i < n_spinors; ++i) space_by_spinor[i] = spec->n_gas;
    for (int32_t pair = 0; pair < n_kramers_pairs; ++pair) {
        space_by_spinor[pair_first_spinor[pair]] = pair_space[pair];
        space_by_spinor[pair_second_spinor[pair]] = pair_space[pair];
    }
    rc = aim_gasscf_kr_gas_enumerate(n_kramers_pairs, spec->n_electrons, spec->n_gas,
                                      pair_first_spinor, pair_second_spinor, pair_space,
                                      spec->gas_norb, spec->cum_min, spec->cum_max,
                                      max_determinants, &determinants, &n_determinants);
    if (rc != AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "bounded Kramers-pair GAS determinant enumeration failed");
        goto solve_done;
    }
    nvec = (size_t)n_determinants * (size_t)spec->n_states;
    nd2 = (size_t)n_determinants * (size_t)n_determinants;
    rc = aim_gasscf_kr_ci_build_time_reverse_map(
        n_spinors, n_determinants, determinants, spinor_time_reverse_partner,
        spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
        det_partner, det_phase_re, det_phase_im);
    if (rc != AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "GAS determinant set is not closed under time reversal");
        goto solve_done;
    }
    memcpy(current_h_re, h_re, n2 * sizeof(double));
    memcpy(current_h_im, h_im, n2 * sizeof(double));
    memcpy(current_g_re, g_re, n4 * sizeof(double));
    memcpy(current_g_im, g_im, n4 * sizeof(double));
    for (int32_t i = 0; i < n_spinors; ++i) unitary_total_re[aim_kr_i2(ns, (size_t)i, (size_t)i)] = 1.0;
    rc = aim_gasscf_kr_ci_build_hamiltonian(n_spinors, n_determinants, determinants,
                                             current_h_re, current_h_im, current_g_re, current_g_im,
                                             numerical_tol, hamiltonian_re, hamiltonian_im);
    if (rc != AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "positive-span CI Hamiltonian violates Hermitian or time-reversal contract");
        goto solve_done;
    }
    const double ci_h_scale = fmax(1.0, aim_kr_max_abs(nd2, hamiltonian_re, hamiltonian_im));
    if (aim_kr_ci_hamiltonian_tr_defect(n_determinants, hamiltonian_re, hamiltonian_im,
                                        det_partner, det_phase_re, det_phase_im) > numerical_tol * ci_h_scale) {
        rc = AIM_ERR_UNSUPPORTED;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "CI Hamiltonian is not time-reversal stationary");
        goto solve_done;
    }
    rc = aim_kr_ci_initial_roots(n_determinants, spec->n_states, time_reversal_square,
                                 det_partner, det_phase_re, det_phase_im, hamiltonian_re, hamiltonian_im,
                                 numerical_tol, degeneracy_tol, weights, ci_re, ci_im,
                                 root_partner, root_phase_re, root_phase_im);
    if (rc != AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "fixed-span Hermitian eigensolve could not form a time-reversal-closed root bundle");
        goto solve_done;
    }
    double initial_electronic_energy = 0.0, current_energy = 0.0, current_residual = 0.0;
    rc = aim_kr_ci_energy_residual(n_determinants, spec->n_states, hamiltonian_re, hamiltonian_im,
                                    ci_re, ci_im, weights, numerical_tol,
                                    &current_energy, &current_residual);
    if (rc != AIM_OK) goto solve_done;
    state_ready = 1;
    initial_electronic_energy = current_energy;
    report_out->n_spinors = n_spinors;
    report_out->n_kramers_pairs = n_kramers_pairs;
    report_out->n_determinants = n_determinants;
    report_out->n_states = spec->n_states;
    report_out->operator_kind = operator_kind;
    report_out->spin_label_valid = 0;
    report_out->kinetic_balance = kinetic_balance;
    report_out->normalization_verified = normalization_verified;
    report_out->overlap_defect = overlap_defect;
    report_out->normalization_tolerance = normalization_tolerance;
    report_out->initial_weighted_energy_ha = initial_electronic_energy + nuclear_repulsion_ha;
    report_out->weighted_energy_ha = report_out->initial_weighted_energy_ha;
    report_out->ci_stiefel_residual_norm = current_residual;
    size_t orbital_basis_count = 0u;
    if ((size_t)n2 > SIZE_MAX / n2) { rc = AIM_ERR_RANGE; goto solve_done; }
    orbital_basis_count = n2 * n2;
    if (orbital_basis_count > SIZE_MAX / sizeof(double)) { rc = AIM_ERR_RANGE; goto solve_done; }
    orbital_space_basis_re = (double *)malloc(orbital_basis_count * sizeof(double));
    orbital_space_basis_im = (double *)malloc(orbital_basis_count * sizeof(double));
    if (!orbital_space_basis_re || !orbital_space_basis_im) { rc = AIM_ERR_NOMEM; goto solve_done; }
    rc = aim_gasscf_kr_build_orbital_tangent_basis(
        n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
        space_by_spinor, n2 > INT32_MAX ? INT32_MAX : (int32_t)n2, numerical_tol,
        orbital_space_basis_re, orbital_space_basis_im, &n_orbital);
    if (rc != AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "Kramers orbital tangent construction failed");
        goto solve_done;
    }
    if (n_orbital < 1 || n_orbital >= 512) {
        rc = AIM_ERR_UNSUPPORTED;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "positive span has no supported cross-space Kramers orbital tangent");
        goto solve_done;
    }
    orbital_step = (double *)malloc((size_t)n_orbital * sizeof(double));
    if (!orbital_step) { rc = AIM_ERR_NOMEM; goto solve_done; }
    const int32_t max_tangent_by_coordinates = 512 - n_orbital;
    const size_t ci_vector_bytes = nvec * sizeof(double);
    if (ci_vector_bytes > SIZE_MAX / 2u) { rc = AIM_ERR_RANGE; goto solve_done; }
    const size_t tangent_bytes_per_column = 2u * ci_vector_bytes;
    const size_t tangent_cap_bytes = 64u * 1024u * 1024u;
    int32_t max_ci_tangents = max_tangent_by_coordinates;
    if (tangent_bytes_per_column > 0u &&
        (size_t)max_ci_tangents > tangent_cap_bytes / tangent_bytes_per_column)
        max_ci_tangents = (int32_t)(tangent_cap_bytes / tangent_bytes_per_column);
    if (max_ci_tangents < 1) { rc = AIM_ERR_RANGE; goto solve_done; }
    const size_t max_ci_elements = (size_t)max_ci_tangents * nvec;
    if (max_ci_elements > SIZE_MAX / sizeof(double)) { rc = AIM_ERR_RANGE; goto solve_done; }
    ci_tangent_re = (double *)malloc(max_ci_elements * sizeof(double));
    ci_tangent_im = (double *)malloc(max_ci_elements * sizeof(double));
    if (!ci_tangent_re || !ci_tangent_im) { rc = AIM_ERR_NOMEM; goto solve_done; }
    rc = aim_gasscf_kr_ci_tangent_basis(
        n_determinants, spec->n_states, time_reversal_square, det_partner, det_phase_re, det_phase_im,
        root_partner, root_phase_re, root_phase_im, ci_re, ci_im, max_ci_tangents,
        numerical_tol, ci_tangent_re, ci_tangent_im, &n_ci_tangents);
    if (rc != AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "state-bundle Stiefel/Kramers tangent construction failed");
        goto solve_done;
    }
    report_out->n_spinors = n_spinors;
    report_out->n_kramers_pairs = n_kramers_pairs;
    report_out->n_determinants = n_determinants;
    report_out->n_states = spec->n_states;
    report_out->n_orbital_coordinates = n_orbital;
    report_out->n_ci_tangents = n_ci_tangents;
    report_out->operator_kind = operator_kind;
    report_out->spin_label_valid = 0;
    report_out->time_reversal_defect = fmax(
        aim_kr_tr_defect_1_map(n_spinors, spinor_time_reverse_partner,
                               spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
                               current_h_re, current_h_im),
        aim_kr_tr_defect_2_map(n_spinors, spinor_time_reverse_partner,
                               spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
                               current_g_re, current_g_im));
    double trust = trust_radius;
    int32_t accepted = 0;
    for (int32_t iteration = 0; iteration <= max_iterations; ++iteration) {
        rc = aim_gasscf_kr_ci_tangent_basis(
            n_determinants, spec->n_states, time_reversal_square, det_partner, det_phase_re, det_phase_im,
            root_partner, root_phase_re, root_phase_im, ci_re, ci_im, max_ci_tangents,
            numerical_tol, ci_tangent_re, ci_tangent_im, &n_ci_tangents);
        if (rc != AIM_OK) {
            snprintf(report_out->detail, sizeof(report_out->detail), "%s", "current CI bundle tangent reconstruction failed");
            goto solve_done;
        }
        report_out->n_ci_tangents = n_ci_tangents;
        if (n_ci_tangents == 0) {
            memset(ci_step_re, 0, nvec * sizeof(double));
            memset(ci_step_im, 0, nvec * sizeof(double));
        }
        double gradient_norm = INFINITY, predicted_reduction = 0.0, regularization_shift = 0.0;
        rc = aim_gasscf_kr_joint_step_from_operator(
            n_spinors, n_determinants, spec->n_states, n_orbital, n_ci_tangents,
            spinor_time_reverse_partner, spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
            determinants, current_h_re, current_h_im, current_g_re, current_g_im,
            orbital_space_basis_re, orbital_space_basis_im, root_partner, root_phase_re, root_phase_im,
            ci_re, ci_im, weights, ci_tangent_re, ci_tangent_im, degeneracy_tol, numerical_tol,
            trust, orbital_step, n_ci_tangents > 0 ? ci_step_re : NULL,
            n_ci_tangents > 0 ? ci_step_im : NULL, &gradient_norm,
            &predicted_reduction, &regularization_shift);
        if (rc != AIM_OK) {
            snprintf(report_out->detail, sizeof(report_out->detail), "%s", "analytic coupled orbital/CI Newton system failed");
            goto solve_done;
        }
        report_out->joint_gradient_norm = gradient_norm;
        report_out->regularization_shift = regularization_shift;
        report_out->ci_stiefel_residual_norm = current_residual;
        if (gradient_norm <= grad_tol && current_residual <= residual_tol) {
            report_out->converged = 1;
            report_out->status = AIM_OK;
            report_out->weighted_energy_ha = current_energy + nuclear_repulsion_ha;
            report_out->energy_change_ha = report_out->weighted_energy_ha - report_out->initial_weighted_energy_ha;
            report_out->accepted_trust_radius = trust;
            snprintf(report_out->detail, sizeof(report_out->detail), "%s", "joint Kramers-restricted state-averaged stationarity reached");
            rc = AIM_OK;
            goto solve_done;
        }
        if (iteration == max_iterations) {
            rc = AIM_ERR_CONVERGE;
            snprintf(report_out->detail, sizeof(report_out->detail), "%s", "joint orbital/CI solve reached its macroiteration limit");
            goto solve_done;
        }
        if (!(predicted_reduction > numerical_tol)) {
            rc = AIM_ERR_CONVERGE;
            snprintf(report_out->detail, sizeof(report_out->detail), "%s", "joint Newton model has no resolvable positive reduction");
            goto solve_done;
        }
        memset(generator_re, 0, n2 * sizeof(double));
        memset(generator_im, 0, n2 * sizeof(double));
        for (int32_t coordinate = 0; coordinate < n_orbital; ++coordinate) {
            const size_t offset = (size_t)coordinate * n2;
            for (size_t ix = 0u; ix < n2; ++ix) {
                generator_re[ix] += orbital_step[coordinate] * orbital_space_basis_re[offset + ix];
                generator_im[ix] += orbital_step[coordinate] * orbital_space_basis_im[offset + ix];
            }
        }
        double generator_norm2 = 0.0, ci_step_norm2 = 0.0;
        double orbital_coordinate_norm2 = 0.0;
        for (int32_t coordinate = 0; coordinate < n_orbital; ++coordinate)
            orbital_coordinate_norm2 += orbital_step[coordinate] * orbital_step[coordinate];
        for (size_t ix = 0u; ix < n2; ++ix)
            generator_norm2 += generator_re[ix] * generator_re[ix] + generator_im[ix] * generator_im[ix];
        for (size_t ix = 0u; ix < nvec; ++ix)
            ci_step_norm2 += ci_step_re[ix] * ci_step_re[ix] + ci_step_im[ix] * ci_step_im[ix];
        const double full_step_norm = sqrt(generator_norm2 + ci_step_norm2);
        int32_t trial_accepted = 0;
        for (int32_t backtrack = 0; backtrack <= max_backtracks; ++backtrack) {
            const double alpha = ldexp(1.0, -backtrack);
            memset(generator_re, 0, n2 * sizeof(double));
            memset(generator_im, 0, n2 * sizeof(double));
            for (int32_t coordinate = 0; coordinate < n_orbital; ++coordinate) {
                const size_t offset = (size_t)coordinate * n2;
                const double scaled_step = alpha * orbital_step[coordinate];
                for (size_t ix = 0u; ix < n2; ++ix) {
                    generator_re[ix] += scaled_step * orbital_space_basis_re[offset + ix];
                    generator_im[ix] += scaled_step * orbital_space_basis_im[offset + ix];
                }
            }
            rc = aim_gasscf_kr_orbital_retract_transform(
                n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re,
                spinor_time_reverse_phase_im, generator_re, generator_im,
                current_h_re, current_h_im, current_g_re, current_g_im, numerical_tol,
                unitary_step_re, unitary_step_im, trial_h_re, trial_h_im, trial_g_re, trial_g_im);
            if (rc != AIM_OK) {
                if (rc == AIM_ERR_PRECISION || rc == AIM_ERR_CONVERGE) { ++report_out->rejected_trials; continue; }
                goto solve_done;
            }
            rc = aim_gasscf_kr_ci_stiefel_retract(
                n_determinants, spec->n_states, time_reversal_square, det_partner, det_phase_re, det_phase_im,
                root_partner, root_phase_re, root_phase_im, ci_re, ci_im, ci_step_re, ci_step_im,
                alpha, numerical_tol, trial_ci_re, trial_ci_im);
            if (rc != AIM_OK) {
                ++report_out->rejected_trials;
                continue;
            }
            rc = aim_gasscf_kr_ci_build_hamiltonian(
                n_spinors, n_determinants, determinants, trial_h_re, trial_h_im,
                trial_g_re, trial_g_im, numerical_tol, trial_hamiltonian_re, trial_hamiltonian_im);
            if (rc != AIM_OK) {
                ++report_out->rejected_trials;
                continue;
            }
            double trial_electronic_energy = 0.0, trial_residual = 0.0;
            rc = aim_kr_ci_energy_residual(n_determinants, spec->n_states,
                                            trial_hamiltonian_re, trial_hamiltonian_im,
                                            trial_ci_re, trial_ci_im, weights, numerical_tol,
                                            &trial_electronic_energy, &trial_residual);
            if (rc != AIM_OK) { ++report_out->rejected_trials; continue; }
            const double actual_reduction = current_energy - trial_electronic_energy;
            const double scaled_prediction = alpha * predicted_reduction;
            const double rho = scaled_prediction > 0.0 ? actual_reduction / scaled_prediction : -INFINITY;
            const double hnorm = aim_kr_max_abs(nd2, hamiltonian_re, hamiltonian_im) * sqrt((double)nd2);
            const double trial_hnorm = aim_kr_max_abs(nd2, trial_hamiltonian_re, trial_hamiltonian_im) * sqrt((double)nd2);
            const double delta_h_norm = aim_kr_complex_difference_norm(
                nd2, hamiltonian_re, hamiltonian_im, trial_hamiltonian_re, trial_hamiltonian_im);
            const double delta_ci_norm = aim_kr_complex_difference_norm(
                nvec, ci_re, ci_im, trial_ci_re, trial_ci_im);
            const double residual_allowance = 2.0 * delta_h_norm +
                4.0 * fmax(hnorm, trial_hnorm) * delta_ci_norm + numerical_tol;
            if (!(actual_reduction > numerical_tol * fmax(1.0, fabs(current_energy))) ||
                !(rho >= 0.05) || trial_residual > current_residual + residual_allowance) {
                ++report_out->rejected_trials;
                continue;
            }
            aim_kr_matrix_multiply(n_spinors, unitary_total_re, unitary_total_im,
                                   unitary_step_re, unitary_step_im,
                                   unitary_next_re, unitary_next_im);
            memcpy(unitary_total_re, unitary_next_re, n2 * sizeof(double));
            memcpy(unitary_total_im, unitary_next_im, n2 * sizeof(double));
            memcpy(current_h_re, trial_h_re, n2 * sizeof(double));
            memcpy(current_h_im, trial_h_im, n2 * sizeof(double));
            memcpy(current_g_re, trial_g_re, n4 * sizeof(double));
            memcpy(current_g_im, trial_g_im, n4 * sizeof(double));
            memcpy(hamiltonian_re, trial_hamiltonian_re, nd2 * sizeof(double));
            memcpy(hamiltonian_im, trial_hamiltonian_im, nd2 * sizeof(double));
            memcpy(ci_re, trial_ci_re, nvec * sizeof(double));
            memcpy(ci_im, trial_ci_im, nvec * sizeof(double));
            current_energy = trial_electronic_energy;
            current_residual = trial_residual;
            report_out->joint_gradient_norm = gradient_norm;
            report_out->ci_stiefel_residual_norm = current_residual;
            report_out->weighted_energy_ha = current_energy + nuclear_repulsion_ha;
            report_out->energy_change_ha = report_out->weighted_energy_ha - report_out->initial_weighted_energy_ha;
            report_out->accepted_trust_radius = trust;
            report_out->last_orbital_step_norm = alpha * sqrt(orbital_coordinate_norm2);
            report_out->last_ci_step_norm = alpha * sqrt(ci_step_norm2);
            report_out->iterations = ++accepted;
            if (rho < 0.25) trust = fmax(1e-8, 0.5 * trust);
            else if (rho > 0.75 && alpha == 1.0 && full_step_norm >= 0.8 * trust) trust = fmin(2.0, 2.0 * trust);
            trial_accepted = 1;
            break;
        }
        if (!trial_accepted) {
            rc = AIM_ERR_CONVERGE;
            snprintf(report_out->detail, sizeof(report_out->detail), "%s", "actual energy/residual trust checks rejected every exact transformed trial");
            goto solve_done;
        }
    }
    rc = AIM_ERR_CONVERGE;
    snprintf(report_out->detail, sizeof(report_out->detail), "%s", "joint orbital/CI solve reached its macroiteration limit");

solve_done:
    report_out->status = rc;
    report_out->operator_kind = operator_kind;
    report_out->spin_label_valid = 0;
    if ((rc == AIM_OK || rc == AIM_ERR_CONVERGE) && state_ready && n_determinants > 0) {
        memcpy(determinants_out, determinants, (size_t)n_determinants * sizeof(uint64_t));
        memcpy(orbital_unitary_re_out, unitary_total_re, n2 * sizeof(double));
        memcpy(orbital_unitary_im_out, unitary_total_im, n2 * sizeof(double));
        memcpy(ci_re_out, ci_re, (size_t)n_determinants * (size_t)spec->n_states * sizeof(double));
        memcpy(ci_im_out, ci_im, (size_t)n_determinants * (size_t)spec->n_states * sizeof(double));
        memcpy(root_time_reverse_partner_out, root_partner, (size_t)spec->n_states * sizeof(int32_t));
        memcpy(root_time_reverse_phase_re_out, root_phase_re, (size_t)spec->n_states * sizeof(double));
        memcpy(root_time_reverse_phase_im_out, root_phase_im, (size_t)spec->n_states * sizeof(double));
    }
    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
        report_out->converged = 0;
        if (!report_out->detail[0]) snprintf(report_out->detail, sizeof(report_out->detail), "%s", "KR-SA-GASSCF setup or derivative evaluation failed");
    }
    if (rc == AIM_ERR_CONVERGE) report_out->converged = 0;
solve_cleanup:
    if (report_out) {
        report_out->status = rc;
        if (rc != AIM_OK && !report_out->detail[0])
            snprintf(report_out->detail, sizeof(report_out->detail), "%s", "KR-SA-GASSCF setup or derivative evaluation failed");
    }
    free(space_by_spinor); free(det_partner); free(det_phase_re); free(det_phase_im);
    free(current_h_re); free(current_h_im); free(trial_h_re); free(trial_h_im);
    free(current_g_re); free(current_g_im); free(trial_g_re); free(trial_g_im);
    free(hamiltonian_re); free(hamiltonian_im); free(trial_hamiltonian_re); free(trial_hamiltonian_im);
    free(ci_re); free(ci_im); free(trial_ci_re); free(trial_ci_im); free(ci_step_re); free(ci_step_im);
    free(unitary_step_re); free(unitary_step_im); free(unitary_total_re); free(unitary_total_im);
    free(unitary_next_re); free(unitary_next_im); free(generator_re); free(generator_im);
    free(orbital_step);
    free(root_partner); free(root_phase_re); free(root_phase_im);
    free(orbital_space_basis_re); free(orbital_space_basis_im); free(ci_tangent_re); free(ci_tangent_im);
    free(determinants);
    return rc;
}
