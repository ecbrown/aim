/*
 * aim_gasscf_kr.c — Kramers-restricted complex kernels for native active spaces
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Some ISO C17 float.h implementations omit DBL_TRUE_MIN.  The C17
 * nextafter function gives the least positive representable value, including
 * the subnormal floor when the floating-point format supports subnormals. */
#if defined(DBL_TRUE_MIN)
#define AIM_KR_TRUE_MIN DBL_TRUE_MIN
#else
#define AIM_KR_TRUE_MIN (nextafter(0.0, 1.0))
#endif

/* Opt-in guard diagnostics for the joint Kramers optimizer; default builds stay silent. */
#if defined(AIM_KR_JOINT_DIAGNOSTICS)
#define AIM_KR_JOINT_DIAG(...) ((void)fprintf(stderr, "KR_JOINT_DIAG " __VA_ARGS__))
#else
#define AIM_KR_JOINT_DIAG(...) ((void)0)
#endif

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

static void aim_kr_compensated_add(double value, double *sum, double *correction)
{
    const double next = *sum + value;
    if (fabs(*sum) >= fabs(value)) *correction += (*sum - next) + value;
    else *correction += (value - next) + *sum;
    *sum = next;
}

static double aim_kr_positive_upper_add(double left, double right)
{
    const double sum = left + right;
    return sum > 0.0 && isfinite(sum) ? nextafter(sum, INFINITY) : sum;
}

static double aim_kr_positive_upper_product(double left, double right)
{
    const double product = left * right;
    if (product == 0.0 && left > 0.0 && right > 0.0) return AIM_KR_TRUE_MIN;
    return product > 0.0 && isfinite(product) ? nextafter(product, INFINITY) : product;
}

int32_t aim_gasscf_kr_model_scaled_prediction(
    double linear_term,
    double quadratic_term,
    double roundoff_bound,
    double alpha,
    double *prediction_out,
    double *roundoff_bound_out)
{
    if (!prediction_out || !roundoff_bound_out || prediction_out == roundoff_bound_out ||
        !isfinite(linear_term) || !isfinite(quadratic_term) ||
        !isfinite(roundoff_bound) || roundoff_bound < 0.0 ||
        !isfinite(alpha) || !(alpha > 0.0) || alpha > 1.0) return AIM_ERR_ARG;
    const double alpha2 = alpha * alpha;
    const double scaled_linear = alpha * linear_term;
    const double scaled_quadratic = alpha2 * quadratic_term;
    double sum = 0.0, correction = 0.0;
    aim_kr_compensated_add(-scaled_linear, &sum, &correction);
    aim_kr_compensated_add(-scaled_quadratic, &sum, &correction);
    const double prediction = sum + correction;
    const double scaled_absolute = aim_kr_positive_upper_add(
        aim_kr_positive_upper_add(fabs(scaled_linear), fabs(scaled_quadratic)), fabs(prediction));
    const double bound = aim_kr_positive_upper_add(
        aim_kr_positive_upper_add(aim_kr_positive_upper_product(alpha, roundoff_bound),
                                  aim_kr_positive_upper_product(16.0 * DBL_EPSILON, scaled_absolute)),
        16.0 * AIM_KR_TRUE_MIN);
    if (!isfinite(prediction) || !isfinite(bound)) return AIM_ERR_PRECISION;
    *prediction_out = prediction;
    *roundoff_bound_out = bound;
    return AIM_OK;
}

int aim_kr_complex_arrays_finite(size_t count, const double *re, const double *im)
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

static int32_t aim_kr_group_identity(int32_t order, const int32_t *product)
{
    if (order < 1 || !product) return -1;
    for (int32_t e = 0; e < order; ++e) {
        int identity = 1;
        for (int32_t g = 0; g < order; ++g)
            if (product[(size_t)e * (size_t)order + (size_t)g] != g ||
                product[(size_t)g * (size_t)order + (size_t)e] != g) {
                identity = 0;
                break;
            }
        if (identity) return e;
    }
    return -1;
}

static int32_t aim_kr_group_validate_spinor(
    int32_t n, const int32_t *partner, const double *phase_re, const double *phase_im,
    const int32_t *space_by_spinor, const aim_gasscf_kr_group_action *group, double tolerance)
{
    if (!group || group->n_elements < 1 || group->n_elements > 256 || !group->product ||
        !group->matrix_re || !group->matrix_im || !space_by_spinor) return AIM_ERR_ARG;
    const int32_t order = group->n_elements;
    const size_t nn = (size_t)n * (size_t)n;
    if ((size_t)order > SIZE_MAX / (size_t)order / sizeof(int32_t) ||
        (size_t)order > SIZE_MAX / nn / sizeof(double)) return AIM_ERR_RANGE;
    for (size_t ix = 0u; ix < (size_t)order * (size_t)order; ++ix)
        if (group->product[ix] < 0 || group->product[ix] >= order) return AIM_ERR_UNSUPPORTED;
    const int32_t identity = aim_kr_group_identity(order, group->product);
    if (identity < 0) return AIM_ERR_UNSUPPORTED;
    const double *identity_re = group->matrix_re + (size_t)identity * nn;
    const double *identity_im = group->matrix_im + (size_t)identity * nn;
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q) {
            const size_t pq = aim_kr_i2((size_t)n, (size_t)p, (size_t)q);
            if (hypot(identity_re[pq] - (p == q ? 1.0 : 0.0), identity_im[pq]) > tolerance * 8.0)
                return AIM_ERR_UNSUPPORTED;
        }
    for (int32_t a = 0; a < order; ++a)
        for (int32_t b = 0; b < order; ++b)
            for (int32_t c = 0; c < order; ++c)
                if (group->product[(size_t)group->product[(size_t)a * (size_t)order + (size_t)b] * (size_t)order + (size_t)c] !=
                    group->product[(size_t)a * (size_t)order + (size_t)group->product[(size_t)b * (size_t)order + (size_t)c]])
                    return AIM_ERR_UNSUPPORTED;
    size_t operation_count = 0u;
    if ((size_t)order > SIZE_MAX / (size_t)order / (size_t)n / (size_t)n / (size_t)n)
        return AIM_ERR_RANGE;
    operation_count = (size_t)order * (size_t)order * (size_t)n * (size_t)n * (size_t)n;
    if (operation_count > 40000000u) return AIM_ERR_UNSUPPORTED;
    for (int32_t a = 0; a < order; ++a) {
        const int32_t *row = group->product + (size_t)a * (size_t)order;
        int has_inverse = 0;
        for (int32_t b = 0; b < order; ++b) {
            if (row[b] < 0 || row[b] >= order) return AIM_ERR_UNSUPPORTED;
            if (row[b] == identity && group->product[(size_t)b * (size_t)order + (size_t)a] == identity)
                has_inverse = 1;
        }
        if (!has_inverse) return AIM_ERR_UNSUPPORTED;
        const double *ur = group->matrix_re + (size_t)a * nn;
        const double *ui = group->matrix_im + (size_t)a * nn;
        if (!aim_kr_complex_arrays_finite(nn, ur, ui) ||
            aim_kr_tr_defect_1_map(n, partner, phase_re, phase_im, ur, ui) > tolerance)
            return AIM_ERR_UNSUPPORTED;
        for (int32_t p = 0; p < n; ++p)
            for (int32_t q = 0; q < n; ++q) {
                const double z = hypot(ur[aim_kr_i2((size_t)n, (size_t)p, (size_t)q)],
                                       ui[aim_kr_i2((size_t)n, (size_t)p, (size_t)q)]);
                if (space_by_spinor[p] != space_by_spinor[q] && z > tolerance)
                    return AIM_ERR_UNSUPPORTED;
            }
        for (int32_t b = 0; b < order; ++b) {
            const int32_t ab = group->product[(size_t)a * (size_t)order + (size_t)b];
            const double *br = group->matrix_re + (size_t)b * nn;
            const double *bi = group->matrix_im + (size_t)b * nn;
            const double *cr = group->matrix_re + (size_t)ab * nn;
            const double *ci = group->matrix_im + (size_t)ab * nn;
            for (int32_t p = 0; p < n; ++p)
                for (int32_t q = 0; q < n; ++q) {
                    double rr = 0.0, ri = 0.0;
                    for (int32_t k = 0; k < n; ++k)
                        aim_kr_zadd_product(ur[aim_kr_i2((size_t)n, (size_t)p, (size_t)k)],
                                            ui[aim_kr_i2((size_t)n, (size_t)p, (size_t)k)],
                                            br[aim_kr_i2((size_t)n, (size_t)k, (size_t)q)],
                                            bi[aim_kr_i2((size_t)n, (size_t)k, (size_t)q)], &rr, &ri);
                    if (hypot(rr - cr[aim_kr_i2((size_t)n, (size_t)p, (size_t)q)],
                              ri - ci[aim_kr_i2((size_t)n, (size_t)p, (size_t)q)]) > tolerance * 8.0)
                        return AIM_ERR_UNSUPPORTED;
                }
        }
    }
    return AIM_OK;
}

static double aim_kr_group_hamiltonian_defect(
    int32_t dimension, int32_t n_elements, const double *action_re, const double *action_im,
    const double *hamiltonian_re, const double *hamiltonian_im)
{
    const size_t nd = (size_t)dimension, nd2 = nd * nd;
    double *temporary_re = (double *)malloc(nd2 * sizeof(double));
    double *rotated_re = (double *)malloc(nd2 * sizeof(double));
    double *temporary_im = (double *)malloc(nd2 * sizeof(double));
    double *rotated_im = (double *)malloc(nd2 * sizeof(double));
    if (!temporary_re || !rotated_re || !temporary_im || !rotated_im) {
        free(temporary_re); free(rotated_re); free(temporary_im); free(rotated_im);
        return INFINITY;
    }
    double defect = 0.0;
    for (int32_t g = 0; g < n_elements; ++g) {
        const size_t goff = (size_t)g * nd2;
        for (int32_t p = 0; p < dimension; ++p)
            for (int32_t q = 0; q < dimension; ++q) {
                double rr = 0.0, ri = 0.0;
                for (int32_t k = 0; k < dimension; ++k)
                    aim_kr_zadd_product(hamiltonian_re[(size_t)p * nd + (size_t)k],
                                        hamiltonian_im[(size_t)p * nd + (size_t)k],
                                        action_re[goff + (size_t)k * nd + (size_t)q],
                                        action_im[goff + (size_t)k * nd + (size_t)q], &rr, &ri);
                temporary_re[(size_t)p * nd + (size_t)q] = rr;
                temporary_im[(size_t)p * nd + (size_t)q] = ri;
            }
        for (int32_t p = 0; p < dimension; ++p)
            for (int32_t q = 0; q < dimension; ++q) {
                double rr = 0.0, ri = 0.0;
                for (int32_t k = 0; k < dimension; ++k)
                    aim_kr_zadd_product(action_re[goff + (size_t)k * nd + (size_t)p],
                                        -action_im[goff + (size_t)k * nd + (size_t)p],
                                        temporary_re[(size_t)k * nd + (size_t)q],
                                        temporary_im[(size_t)k * nd + (size_t)q], &rr, &ri);
                rotated_re[(size_t)p * nd + (size_t)q] = rr;
                rotated_im[(size_t)p * nd + (size_t)q] = ri;
                const double d = hypot(rr - hamiltonian_re[(size_t)p * nd + (size_t)q],
                                       ri - hamiltonian_im[(size_t)p * nd + (size_t)q]);
                if (d > defect) defect = d;
            }
    }
    free(temporary_re); free(rotated_re); free(temporary_im); free(rotated_im);
    return defect;
}

static double aim_kr_group_commutator_defect(
    int32_t n, int32_t n_elements, const double *group_re, const double *group_im,
    const double *unitary_re, const double *unitary_im)
{
    const size_t nn = (size_t)n * (size_t)n;
    double defect = 0.0;
    for (int32_t g = 0; g < n_elements; ++g) {
        const size_t off = (size_t)g * nn;
        for (int32_t p = 0; p < n; ++p)
            for (int32_t q = 0; q < n; ++q) {
                double ar = 0.0, ai = 0.0, br = 0.0, bi = 0.0;
                for (int32_t k = 0; k < n; ++k) {
                    aim_kr_zadd_product(unitary_re[(size_t)p * (size_t)n + (size_t)k],
                                        unitary_im[(size_t)p * (size_t)n + (size_t)k],
                                        group_re[off + (size_t)k * (size_t)n + (size_t)q],
                                        group_im[off + (size_t)k * (size_t)n + (size_t)q], &ar, &ai);
                    aim_kr_zadd_product(group_re[off + (size_t)p * (size_t)n + (size_t)k],
                                        group_im[off + (size_t)p * (size_t)n + (size_t)k],
                                        unitary_re[(size_t)k * (size_t)n + (size_t)q],
                                        unitary_im[(size_t)k * (size_t)n + (size_t)q], &br, &bi);
                }
                const double d = hypot(ar - br, ai - bi);
                if (d > defect) defect = d;
            }
    }
    return defect;
}

static int32_t aim_kr_complex_minor_determinant(
    int32_t n_spinors, const double *matrix_re, const double *matrix_im,
    const int32_t *row_occupied, const int32_t *col_occupied, int32_t n_occupied,
    double *det_re_out, double *det_im_out)
{
    if (n_occupied < 0 || n_occupied > 32 || !det_re_out || !det_im_out) return AIM_ERR_ARG;
    if (n_occupied == 0) { *det_re_out = 1.0; *det_im_out = 0.0; return AIM_OK; }
    double ar[32 * 32], ai[32 * 32];
    for (int32_t i = 0; i < n_occupied; ++i)
        for (int32_t j = 0; j < n_occupied; ++j) {
            const size_t src = aim_kr_i2((size_t)n_spinors, (size_t)row_occupied[i], (size_t)col_occupied[j]);
            ar[(size_t)i * (size_t)n_occupied + (size_t)j] = matrix_re[src];
            ai[(size_t)i * (size_t)n_occupied + (size_t)j] = matrix_im[src];
        }
    double dr = 1.0, di = 0.0;
    for (int32_t k = 0; k < n_occupied; ++k) {
        int32_t pivot = k;
        double best = hypot(ar[(size_t)k * (size_t)n_occupied + (size_t)k],
                            ai[(size_t)k * (size_t)n_occupied + (size_t)k]);
        for (int32_t i = k + 1; i < n_occupied; ++i) {
            const double value = hypot(ar[(size_t)i * (size_t)n_occupied + (size_t)k],
                                       ai[(size_t)i * (size_t)n_occupied + (size_t)k]);
            if (value > best) { best = value; pivot = i; }
        }
        if (best <= DBL_MIN) { *det_re_out = 0.0; *det_im_out = 0.0; return AIM_OK; }
        if (pivot != k) {
            for (int32_t j = k; j < n_occupied; ++j) {
                const size_t x = (size_t)k * (size_t)n_occupied + (size_t)j;
                const size_t y = (size_t)pivot * (size_t)n_occupied + (size_t)j;
                const double tr = ar[x], ti = ai[x]; ar[x] = ar[y]; ai[x] = ai[y]; ar[y] = tr; ai[y] = ti;
            }
            dr = -dr; di = -di;
        }
        const size_t kk = (size_t)k * (size_t)n_occupied + (size_t)k;
        const double pr = ar[kk], pi = ai[kk];
        const double next_dr = dr * pr - di * pi;
        di = dr * pi + di * pr;
        dr = next_dr;
        for (int32_t i = k + 1; i < n_occupied; ++i) {
            const size_t ik = (size_t)i * (size_t)n_occupied + (size_t)k;
            const double xr = ar[ik], xi = ai[ik];
            const double denom = pr * pr + pi * pi;
            const double fr = (xr * pr + xi * pi) / denom;
            const double fi = (xi * pr - xr * pi) / denom;
            for (int32_t j = k + 1; j < n_occupied; ++j) {
                const size_t ij = (size_t)i * (size_t)n_occupied + (size_t)j;
                const size_t kj = (size_t)k * (size_t)n_occupied + (size_t)j;
                ar[ij] -= fr * ar[kj] - fi * ai[kj];
                ai[ij] -= fr * ai[kj] + fi * ar[kj];
            }
        }
    }
    *det_re_out = dr;
    *det_im_out = di;
    return AIM_OK;
}

int32_t aim_kr_group_build_determinant_actions(
    int32_t n_spinors, int32_t n_determinants, const uint64_t *determinants,
    const aim_gasscf_kr_group_action *group, int32_t n_electrons, double tolerance,
    double **action_re_out, double **action_im_out)
{
    if (!group || !determinants || !action_re_out || !action_im_out || n_electrons < 0 || n_electrons > n_spinors)
        return AIM_ERR_ARG;
    const int32_t ng = group->n_elements;
    const size_t nd = (size_t)n_determinants, nd2 = nd * nd, nn = (size_t)n_spinors * (size_t)n_spinors;
    if ((size_t)ng > SIZE_MAX / nd2 / sizeof(double)) return AIM_ERR_RANGE;
    const size_t work = (size_t)ng * nd2 * (size_t)(n_electrons > 0 ? n_electrons : 1) *
                        (size_t)(n_electrons > 0 ? n_electrons : 1) *
                        (size_t)(n_electrons > 0 ? n_electrons : 1);
    if (work > 100000000u) return AIM_ERR_UNSUPPORTED;
    double *mr = (double *)calloc((size_t)ng * nd2, sizeof(double));
    double *mi = (double *)calloc((size_t)ng * nd2, sizeof(double));
    if (!mr || !mi) { free(mr); free(mi); return AIM_ERR_NOMEM; }
    int32_t occ_row[32], occ_col[32];
    for (int32_t g = 0; g < ng; ++g) {
        const double *ur = group->matrix_re + (size_t)g * nn;
        const double *ui = group->matrix_im + (size_t)g * nn;
        for (int32_t row = 0; row < n_determinants; ++row) {
            int32_t nr = 0;
            for (int32_t p = 0; p < n_spinors; ++p)
                if ((determinants[row] & (UINT64_C(1) << p)) != 0u) occ_row[nr++] = p;
            if (nr != n_electrons) { free(mr); free(mi); return AIM_ERR_PRECISION; }
            for (int32_t col = 0; col < n_determinants; ++col) {
                int32_t nc = 0;
                for (int32_t p = 0; p < n_spinors; ++p)
                    if ((determinants[col] & (UINT64_C(1) << p)) != 0u) occ_col[nc++] = p;
                double dr = 0.0, di = 0.0;
                const int32_t rc = aim_kr_complex_minor_determinant(n_spinors, ur, ui, occ_row, occ_col,
                                                                     nc, &dr, &di);
                if (rc != AIM_OK) { free(mr); free(mi); return rc; }
                const size_t ix = (size_t)g * nd2 + (size_t)row * nd + (size_t)col;
                mr[ix] = dr; mi[ix] = di;
            }
        }
    }
    for (int32_t g = 0; g < ng; ++g) {
        const double *gr = mr + (size_t)g * nd2;
        const double *gi = mi + (size_t)g * nd2;
        for (int32_t a = 0; a < n_determinants; ++a)
            for (int32_t b = 0; b < n_determinants; ++b) {
                double rr = 0.0, ri = 0.0;
                for (int32_t k = 0; k < n_determinants; ++k)
                    aim_kr_zadd_product(gr[(size_t)k * nd + (size_t)a], -gi[(size_t)k * nd + (size_t)a],
                                        gr[(size_t)k * nd + (size_t)b], gi[(size_t)k * nd + (size_t)b], &rr, &ri);
                const double want_re = a == b ? 1.0 : 0.0;
                if (hypot(rr - want_re, ri) > tolerance * (double)(n_determinants + 1)) {
                    free(mr); free(mi); return AIM_ERR_UNSUPPORTED;
                }
            }
    }
    *action_re_out = mr;
    *action_im_out = mi;
    return AIM_OK;
}

int32_t aim_gasscf_kr_group_irrep_projector_apply(
    const aim_sym_rep *rep, int32_t irrep, int32_t n_determinants,
    const int32_t *product, const double *det_action_re, const double *det_action_im,
    int32_t time_reversal_square, const int32_t *det_partner,
    const double *det_phase_re, const double *det_phase_im, int32_t n_vectors,
    const double *input_re, const double *input_im, double *output_re, double *output_im,
    int32_t *projector_rank_out, double tolerance, double *defect_out)
{
    if (projector_rank_out) *projector_rank_out = 0;
    if (defect_out) *defect_out = 0.0;
    const int32_t n_group = aim_sym_rep_n_ops(rep);
    if (!rep || irrep < 0 || irrep >= aim_sym_rep_n_irrep(rep) || n_group < 1 || n_group > AIM_SYM_MAX_OPS ||
        n_determinants < 1 || n_determinants > 128 || !product || !det_action_re || !det_action_im ||
        (time_reversal_square != 1 && time_reversal_square != -1) || !det_partner || !det_phase_re ||
        !det_phase_im || n_vectors < 1 || !input_re || !input_im || !output_re || !output_im ||
        !projector_rank_out || input_re == input_im || output_re == output_im ||
        input_re == output_re || input_im == output_im ||
        input_re == output_im || input_im == output_re || !isfinite(tolerance) || !(tolerance > 0.0))
        return AIM_ERR_ARG;
    const size_t nd = (size_t)n_determinants, ng = (size_t)n_group, nd2 = nd * nd;
    if (nd > SIZE_MAX / nd / sizeof(double) || ng > SIZE_MAX / nd2 / sizeof(double) ||
        nd > SIZE_MAX / (size_t)n_vectors / sizeof(double)) return AIM_ERR_RANGE;
    const size_t batch_count = nd * (size_t)n_vectors;
    memset(output_re, 0, batch_count * sizeof(double));
    memset(output_im, 0, batch_count * sizeof(double));
    const double work_bound = (double)ng * (double)ng * (double)nd * (double)nd * (double)nd;
    if (work_bound > 100000000.0) return AIM_ERR_UNSUPPORTED;
    for (size_t k = 0u; k < batch_count; ++k)
        if (!isfinite(input_re[k]) || !isfinite(input_im[k])) return AIM_ERR_ARG;

    int32_t rc = AIM_OK;
    double defect = 0.0;
    for (int32_t g = 0; g < n_group && rc == AIM_OK; ++g) {
        if (product[(size_t)g * ng] != g || product[g] != g) { rc = AIM_ERR_PRECISION; break; }
        const double *ar = det_action_re + (size_t)g * nd2;
        const double *ai = det_action_im + (size_t)g * nd2;
        for (size_t k = 0u; k < nd2; ++k)
            if (!isfinite(ar[k]) || !isfinite(ai[k])) { rc = AIM_ERR_ARG; break; }
        for (int32_t row = 0; row < n_determinants && rc == AIM_OK; ++row)
            for (int32_t col = 0; col < n_determinants; ++col) {
                double ur = 0.0, ui = 0.0;
                for (int32_t k = 0; k < n_determinants; ++k) {
                    const size_t x = (size_t)k * nd + (size_t)row;
                    const size_t y = (size_t)k * nd + (size_t)col;
                    aim_kr_zadd_product(ar[x], -ai[x], ar[y], ai[y], &ur, &ui);
                }
                const double delta = hypot(ur - (row == col ? 1.0 : 0.0), ui);
                defect = fmax(defect, delta);
                if (!isfinite(delta) || delta > tolerance * (double)(n_determinants + 1)) rc = AIM_ERR_PRECISION;
            }
    }
    for (int32_t g = 0; g < n_group && rc == AIM_OK; ++g)
        for (int32_t h = 0; h < n_group && rc == AIM_OK; ++h) {
            const int32_t gh = product[(size_t)g * ng + (size_t)h];
            if (gh < 0 || gh >= n_group || gh != aim_sym_rep_product(rep, g, h)) { rc = AIM_ERR_PRECISION; break; }
            const double *gr = det_action_re + (size_t)g * nd2;
            const double *gi = det_action_im + (size_t)g * nd2;
            const double *hr = det_action_re + (size_t)h * nd2;
            const double *hi = det_action_im + (size_t)h * nd2;
            const double *pr = det_action_re + (size_t)gh * nd2;
            const double *pi = det_action_im + (size_t)gh * nd2;
            for (int32_t row = 0; row < n_determinants && rc == AIM_OK; ++row)
                for (int32_t col = 0; col < n_determinants; ++col) {
                    double rr = 0.0, ri = 0.0;
                    for (int32_t k = 0; k < n_determinants; ++k)
                        aim_kr_zadd_product(gr[(size_t)row * nd + (size_t)k], gi[(size_t)row * nd + (size_t)k],
                            hr[(size_t)k * nd + (size_t)col], hi[(size_t)k * nd + (size_t)col], &rr, &ri);
                    const double delta = hypot(rr - pr[(size_t)row * nd + (size_t)col],
                                               ri - pi[(size_t)row * nd + (size_t)col]);
                    defect = fmax(defect, delta);
                    if (!isfinite(delta) || delta > tolerance * (double)(n_determinants + 1)) rc = AIM_ERR_PRECISION;
                }
        }
    if (rc != AIM_OK) goto projector_done;

    double *projector_re = (double *)calloc(nd2, sizeof(double));
    double *projector_im = (double *)calloc(nd2, sizeof(double));
    double *square_re = (double *)calloc(nd2, sizeof(double));
    double *square_im = (double *)calloc(nd2, sizeof(double));
    if (!projector_re || !projector_im || !square_re || !square_im) {
        free(projector_re); free(projector_im); free(square_re); free(square_im);
        rc = AIM_ERR_NOMEM;
        goto projector_done;
    }
    const int32_t dimension = aim_sym_rep_irrep_dim(rep, irrep);
    const int32_t schur = aim_sym_rep_irrep_schur_dim(rep, irrep);
    if (dimension < 1 || schur < 1) rc = AIM_ERR_PRECISION;
    const double factor = (double)dimension / ((double)n_group * (double)schur);
    for (int32_t g = 0; g < n_group && rc == AIM_OK; ++g) {
        double character = NAN;
        rc = aim_sym_rep_character(rep, irrep, g, &character);
        if (rc != AIM_OK || !isfinite(character)) { rc = AIM_ERR_PRECISION; break; }
        const double coefficient = factor * character;
        const double *gr = det_action_re + (size_t)g * nd2;
        const double *gi = det_action_im + (size_t)g * nd2;
        for (size_t k = 0u; k < nd2; ++k) {
            projector_re[k] += coefficient * gr[k];
            projector_im[k] += coefficient * gi[k];
        }
    }
    double trace = 0.0, trace_im = 0.0;
    for (int32_t row = 0; row < n_determinants && rc == AIM_OK; ++row) {
        trace += projector_re[(size_t)row * nd + (size_t)row];
        trace_im += projector_im[(size_t)row * nd + (size_t)row];
        for (int32_t col = 0; col < n_determinants; ++col) {
            const size_t ix = (size_t)row * nd + (size_t)col;
            const size_t tx = (size_t)col * nd + (size_t)row;
            const double hermitian = hypot(projector_re[ix] - projector_re[tx],
                                           projector_im[ix] + projector_im[tx]);
            defect = fmax(defect, hermitian);
            if (!isfinite(hermitian) || hermitian > tolerance * (double)(n_determinants + 1)) rc = AIM_ERR_PRECISION;
            double rr = 0.0, ri = 0.0;
            for (int32_t k = 0; k < n_determinants; ++k)
                aim_kr_zadd_product(projector_re[(size_t)row * nd + (size_t)k],
                    projector_im[(size_t)row * nd + (size_t)k],
                    projector_re[(size_t)k * nd + (size_t)col],
                    projector_im[(size_t)k * nd + (size_t)col], &rr, &ri);
            square_re[ix] = rr;
            square_im[ix] = ri;
        }
    }
    int32_t projector_rank = 0;
    if (!isfinite(trace) || trace < -tolerance || trace > (double)n_determinants + tolerance || !isfinite(trace_im))
        rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) {
        projector_rank = (int32_t)llround(trace);
        const double rank_defect = fmax(fabs(trace - (double)projector_rank), fabs(trace_im));
        defect = fmax(defect, rank_defect);
        if (projector_rank < 0 || projector_rank > n_determinants ||
            rank_defect > tolerance * (double)(n_determinants + 1)) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK && projector_rank == 0) rc = AIM_ERR_UNSUPPORTED;
    if (rc == AIM_OK) *projector_rank_out = projector_rank;
    for (size_t k = 0u; k < nd2 && rc == AIM_OK; ++k) {
        const double delta = hypot(square_re[k] - projector_re[k], square_im[k] - projector_im[k]);
        defect = fmax(defect, delta);
        if (!isfinite(delta) || delta > tolerance * (double)(n_determinants + 1)) rc = AIM_ERR_PRECISION;
    }

    for (int32_t det = 0; det < n_determinants && rc == AIM_OK; ++det) {
        const int32_t partner = det_partner[det];
        if (partner < 0 || partner >= n_determinants || det_partner[partner] != det ||
            !isfinite(det_phase_re[det]) || !isfinite(det_phase_im[det]) ||
            hypot(hypot(det_phase_re[det], det_phase_im[det]) - 1.0, 0.0) > tolerance) {
            rc = AIM_ERR_PRECISION;
            break;
        }
        const double t2r = det_phase_re[partner] * det_phase_re[det] + det_phase_im[partner] * det_phase_im[det];
        const double t2i = det_phase_im[partner] * det_phase_re[det] - det_phase_re[partner] * det_phase_im[det];
        const double t2dev = hypot(t2r - (double)time_reversal_square, t2i);
        defect = fmax(defect, t2dev);
        if (t2dev > tolerance * 4.0) { rc = AIM_ERR_PRECISION; break; }
        /* Compare T P e_j and P T e_j for each determinant basis vector. */
        for (int32_t row = 0; row < n_determinants; ++row) {
            const int32_t source = det_partner[row];
            const double lhs_re = det_phase_re[source] * projector_re[(size_t)source * nd + (size_t)det] +
                                  det_phase_im[source] * projector_im[(size_t)source * nd + (size_t)det];
            const double lhs_im = det_phase_im[source] * projector_re[(size_t)source * nd + (size_t)det] -
                                  det_phase_re[source] * projector_im[(size_t)source * nd + (size_t)det];
            const double rhs_re_value = projector_re[(size_t)row * nd + (size_t)partner] * det_phase_re[det] -
                                        projector_im[(size_t)row * nd + (size_t)partner] * det_phase_im[det];
            const double rhs_im_value = projector_re[(size_t)row * nd + (size_t)partner] * det_phase_im[det] +
                                        projector_im[(size_t)row * nd + (size_t)partner] * det_phase_re[det];
            const double delta = hypot(lhs_re - rhs_re_value, lhs_im - rhs_im_value);
            defect = fmax(defect, delta);
            if (!isfinite(delta) || delta > tolerance * (double)(n_determinants + 1)) {
                rc = AIM_ERR_UNSUPPORTED;
                break;
            }
        }
    }
    if (rc == AIM_OK) {
        for (int32_t vec = 0; vec < n_vectors; ++vec)
            for (int32_t row = 0; row < n_determinants; ++row) {
                double rr = 0.0, ri = 0.0;
                for (int32_t col = 0; col < n_determinants; ++col) {
                    const size_t p = (size_t)row * nd + (size_t)col;
                    const size_t x = (size_t)vec * nd + (size_t)col;
                    aim_kr_zadd_product(projector_re[p], projector_im[p], input_re[x], input_im[x], &rr, &ri);
                }
                output_re[(size_t)vec * nd + (size_t)row] = rr;
                output_im[(size_t)vec * nd + (size_t)row] = ri;
            }
    } else {
        memset(output_re, 0, batch_count * sizeof(double));
        memset(output_im, 0, batch_count * sizeof(double));
    }
    free(projector_re); free(projector_im); free(square_re); free(square_im);
projector_done:
    if (defect_out) *defect_out = defect;
    return rc;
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

int32_t aim_kr_group_project_orbital_basis(
    int32_t n_spinors, const aim_gasscf_kr_group_action *group, int32_t n_basis_in,
    const double *basis_re_in, const double *basis_im_in, int32_t max_basis,
    const int32_t *time_reverse_partner, const double *time_reverse_phase_re,
    const double *time_reverse_phase_im, double tolerance,
    double *basis_re_out, double *basis_im_out, int32_t *n_basis_out)
{
    if (n_spinors < 2 || !group || n_basis_in < 0 || !basis_re_in || !basis_im_in || max_basis < 1 ||
        !time_reverse_partner || !time_reverse_phase_re || !time_reverse_phase_im ||
        !basis_re_out || !basis_im_out || !n_basis_out || !isfinite(tolerance) || !(tolerance > 0.0))
        return AIM_ERR_ARG;
    const size_t n = (size_t)n_spinors, n2 = n * n;
    const size_t ng = (size_t)group->n_elements;
    if (ng > SIZE_MAX / (size_t)(n_basis_in > 0 ? n_basis_in : 1) / n / n / n / sizeof(double))
        return AIM_ERR_RANGE;
    const size_t work = ng * (size_t)n_basis_in * n * n * n;
    if (work > 100000000u) return AIM_ERR_UNSUPPORTED;
    double *temporary_re = (double *)malloc(n2 * sizeof(double));
    double *temporary_im = (double *)malloc(n2 * sizeof(double));
    double *candidate_re = (double *)calloc(n2, sizeof(double));
    double *candidate_im = (double *)calloc(n2, sizeof(double));
    double *projected_re = (double *)malloc(n2 * sizeof(double));
    double *projected_im = (double *)malloc(n2 * sizeof(double));
    if (!temporary_re || !temporary_im || !candidate_re || !candidate_im || !projected_re || !projected_im) {
        free(temporary_re); free(temporary_im); free(candidate_re); free(candidate_im); free(projected_re); free(projected_im);
        return AIM_ERR_NOMEM;
    }
    int32_t n_basis = 0;
    for (int32_t coordinate = 0; coordinate < n_basis_in; ++coordinate) {
        memset(candidate_re, 0, n2 * sizeof(double));
        memset(candidate_im, 0, n2 * sizeof(double));
        const size_t basis_offset = (size_t)coordinate * n2;
        for (int32_t g = 0; g < group->n_elements; ++g) {
            const double *ur = group->matrix_re + (size_t)g * n2;
            const double *ui = group->matrix_im + (size_t)g * n2;
            for (int32_t p = 0; p < n_spinors; ++p)
                for (int32_t q = 0; q < n_spinors; ++q) {
                    double rr = 0.0, ri = 0.0;
                    for (int32_t k = 0; k < n_spinors; ++k)
                        aim_kr_zadd_product(basis_re_in[basis_offset + aim_kr_i2(n, (size_t)p, (size_t)k)],
                                            basis_im_in[basis_offset + aim_kr_i2(n, (size_t)p, (size_t)k)],
                                            ur[aim_kr_i2(n, (size_t)k, (size_t)q)],
                                            ui[aim_kr_i2(n, (size_t)k, (size_t)q)], &rr, &ri);
                    temporary_re[aim_kr_i2(n, (size_t)p, (size_t)q)] = rr;
                    temporary_im[aim_kr_i2(n, (size_t)p, (size_t)q)] = ri;
                }
            for (int32_t p = 0; p < n_spinors; ++p)
                for (int32_t q = 0; q < n_spinors; ++q) {
                    double rr = 0.0, ri = 0.0;
                    for (int32_t k = 0; k < n_spinors; ++k)
                        aim_kr_zadd_product(ur[aim_kr_i2(n, (size_t)k, (size_t)p)],
                                            -ui[aim_kr_i2(n, (size_t)k, (size_t)p)],
                                            temporary_re[aim_kr_i2(n, (size_t)k, (size_t)q)],
                                            temporary_im[aim_kr_i2(n, (size_t)k, (size_t)q)], &rr, &ri);
                    const size_t ix = aim_kr_i2(n, (size_t)p, (size_t)q);
                    candidate_re[ix] += rr / (double)ng;
                    candidate_im[ix] += ri / (double)ng;
                }
        }
        double discarded = 0.0;
        int32_t rc = aim_gasscf_kr_project_tangent_map(
            n_spinors, time_reverse_partner, time_reverse_phase_re, time_reverse_phase_im,
            candidate_re, candidate_im, projected_re, projected_im, &discarded);
        if (rc != AIM_OK) {
            free(temporary_re); free(temporary_im); free(candidate_re); free(candidate_im); free(projected_re); free(projected_im);
            return rc;
        }
        for (int pass = 0; pass < 2; ++pass)
            for (int32_t b = 0; b < n_basis; ++b) {
                const size_t off = (size_t)b * n2;
                double dot = 0.0;
                for (size_t ix = 0; ix < n2; ++ix)
                    dot += projected_re[ix] * basis_re_out[off + ix] + projected_im[ix] * basis_im_out[off + ix];
                for (size_t ix = 0; ix < n2; ++ix) {
                    projected_re[ix] -= dot * basis_re_out[off + ix];
                    projected_im[ix] -= dot * basis_im_out[off + ix];
                }
            }
        double norm2 = 0.0;
        for (size_t ix = 0; ix < n2; ++ix)
            norm2 += projected_re[ix] * projected_re[ix] + projected_im[ix] * projected_im[ix];
        const double norm = sqrt(norm2);
        if (norm <= tolerance) continue;
        if (n_basis >= max_basis) {
            free(temporary_re); free(temporary_im); free(candidate_re); free(candidate_im); free(projected_re); free(projected_im);
            return AIM_ERR_RANGE;
        }
        const size_t off = (size_t)n_basis * n2;
        for (size_t ix = 0; ix < n2; ++ix) {
            basis_re_out[off + ix] = projected_re[ix] / norm;
            basis_im_out[off + ix] = projected_im[ix] / norm;
        }
        ++n_basis;
    }
    *n_basis_out = n_basis;
    free(temporary_re); free(temporary_im); free(candidate_re); free(candidate_im); free(projected_re); free(projected_im);
    return AIM_OK;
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

static int32_t aim_kr_ci_build_hamiltonian_impl(
    int32_t n_spinors,
    int32_t n_determinants,
    const uint64_t *determinants,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    double tolerance,
    double *hamiltonian_re_out,
    double *hamiltonian_im_out,
    double *term_abs_l1_out)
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
    if (term_abs_l1_out && (term_abs_l1_out == hamiltonian_re_out || term_abs_l1_out == hamiltonian_im_out ||
                            term_abs_l1_out == h_re || term_abs_l1_out == h_im ||
                            (g_re && (term_abs_l1_out == g_re || term_abs_l1_out == g_im)))) return AIM_ERR_ARG;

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
        if (term_abs_l1_out) memset(term_abs_l1_out, 0, nd2 * sizeof(double));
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
                    const double term_re = sign * h_re[hpq], term_im = sign * h_im[hpq];
                    hamiltonian_re_out[hb] += term_re;
                    hamiltonian_im_out[hb] += term_im;
                    if (term_abs_l1_out)
                        term_abs_l1_out[hb] = aim_kr_positive_upper_add(
                            term_abs_l1_out[hb],
                            aim_kr_positive_upper_add(fabs(term_re), fabs(term_im)));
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
                            const double term_re = sign * g_re[gprqs], term_im = sign * g_im[gprqs];
                            hamiltonian_re_out[hb] += term_re;
                            hamiltonian_im_out[hb] += term_im;
                            if (term_abs_l1_out)
                                term_abs_l1_out[hb] = aim_kr_positive_upper_add(
                                    term_abs_l1_out[hb],
                                    aim_kr_positive_upper_add(fabs(term_re), fabs(term_im)));
                        }
                    }
                }
            }
        }
        if (!aim_kr_complex_arrays_finite(nd2, hamiltonian_re_out, hamiltonian_im_out)) rc = AIM_ERR_PRECISION;
        if (term_abs_l1_out && !aim_all_finite(term_abs_l1_out, nd2)) rc = AIM_ERR_PRECISION;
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
    return aim_kr_ci_build_hamiltonian_impl(
        n_spinors, n_determinants, determinants, h_re, h_im, g_re, g_im,
        tolerance, hamiltonian_re_out, hamiltonian_im_out, NULL);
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
        if (partner_index < 0 || model_weights[m] != model_weights[partner_index]) {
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
                if (other_model < 0 || model_weights[m] != model_weights[other_model] ||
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

static void aim_kr_ci_time_reverse_project(
    int32_t dimension,
    int32_t n_states,
    const int32_t *det_partner,
    const double *det_phase_re,
    const double *det_phase_im,
    const int32_t *root_partner,
    const double *root_phase_re,
    const double *root_phase_im,
    const double *source_re,
    const double *source_im,
    double *projected_re,
    double *projected_im)
{
    /* T acts on the determinant and root indices with complex conjugation;
     * the root partner phase enters through its inverse. */
    const size_t nr = (size_t)n_states;
    for (int32_t row = 0; row < dimension; ++row)
        for (int32_t root = 0; root < n_states; ++root) {
            const int32_t br = det_partner[row];
            const int32_t bi = root_partner[root];
            const size_t target = (size_t)row * nr + (size_t)root;
            const size_t source = (size_t)br * nr + (size_t)bi;
            const double phase_re = det_phase_re[br] * root_phase_re[bi] +
                                    det_phase_im[br] * root_phase_im[bi];
            const double phase_im = det_phase_im[br] * root_phase_re[bi] -
                                    det_phase_re[br] * root_phase_im[bi];
            const double tr_re = phase_re * source_re[source] + phase_im * source_im[source];
            const double tr_im = phase_im * source_re[source] - phase_re * source_im[source];
            projected_re[target] = 0.5 * (source_re[target] + tr_re);
            projected_im[target] = 0.5 * (source_im[target] + tr_im);
        }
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

static int32_t aim_kr_joint_newton_core(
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
    const double *gradient_override,
    int32_t exact_response_mode,
    double *orbital_step_out,
    double *ci_step_re_out,
    double *ci_step_im_out,
    double *gradient_norm_out,
    double *predicted_reduction_out,
    double *regularization_shift_out,
    double *linear_residual_out,
    aim_gasscf_kr_model_report *model_report_out)
{
    if (dimension < 1 || n_states < 1 || n_states > dimension || n_orbital_coordinates < 0 || n_ci_tangents < 0 ||
        (time_reversal_square != -1 && time_reversal_square != 1) || !det_time_reverse_partner ||
        !det_time_reverse_phase_re || !det_time_reverse_phase_im || !root_time_reverse_partner ||
        !root_time_reverse_phase_re || !root_time_reverse_phase_im || !hamiltonian_re || !hamiltonian_im ||
        (n_orbital_coordinates > 0 && (!orbital_h1_re || !orbital_h1_im || !orbital_hessian_fixed)) ||
        !ci_re || !ci_im || !weights ||
        (n_ci_tangents > 0 && (!ci_tangent_re || !ci_tangent_im || !ci_step_re_out || !ci_step_im_out ||
                               ci_step_re_out == ci_step_im_out)) ||
        (n_ci_tangents == 0 && (ci_step_re_out || ci_step_im_out)) ||
        (n_orbital_coordinates > 0 && !orbital_step_out) ||
        !gradient_norm_out || !predicted_reduction_out || !regularization_shift_out ||
        !isfinite(degeneracy_tolerance) || !(degeneracy_tolerance > 0.0) || !isfinite(tolerance) || !(tolerance > 0.0) ||
        !isfinite(trust_radius) || !(trust_radius > 0.0) ||
        (exact_response_mode != 0 && exact_response_mode != 1) ||
        (exact_response_mode && (!gradient_override || !linear_residual_out)) ||
        (!exact_response_mode && (gradient_override || linear_residual_out))) return AIM_ERR_ARG;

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
    if (n_coord_s == 0u) return AIM_ERR_ARG;
    if (n_coord_s > (size_t)INT32_MAX || n_coord_s > SIZE_MAX / n_coord_s / sizeof(double)) return AIM_ERR_RANGE;
    const int32_t n_coord = (int32_t)n_coord_s;
    const size_t n_coord2 = n_coord_s * n_coord_s;
    if (n_orb > SIZE_MAX / nd2 || n_ci > SIZE_MAX / nvec) return AIM_ERR_RANGE;
    const size_t h1_count = n_orb * nd2;
    const size_t ci_basis_count = n_ci * nvec;
    if (model_report_out) {
        model_report_out->linear_term = 0.0;
        model_report_out->quadratic_term = 0.0;
        model_report_out->roundoff_bound = 0.0;
    }

    if (!aim_kr_complex_arrays_finite(nd2, hamiltonian_re, hamiltonian_im) ||
        (n_orb > 0u && !aim_kr_complex_arrays_finite(h1_count, orbital_h1_re, orbital_h1_im)) ||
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
            weights[root] != weights[partner]) {
            AIM_KR_JOINT_DIAG("stage=root_tr_pair root=%d partner=%d n_states=%d square=%d "
                              "phase_norm=%.17g weight=%.17g partner_weight=%.17g tol=%.3g\n",
                              root, partner, n_states, time_reversal_square, phase_norm,
                              weights[root], (partner >= 0 && partner < n_states) ? weights[partner] : NAN,
                              tolerance);
            return AIM_ERR_UNSUPPORTED;
        }
        const double square_re = root_time_reverse_phase_re[root] * root_time_reverse_phase_re[partner] +
                                 root_time_reverse_phase_im[root] * root_time_reverse_phase_im[partner];
        const double square_im = root_time_reverse_phase_re[root] * root_time_reverse_phase_im[partner] -
                                 root_time_reverse_phase_im[root] * root_time_reverse_phase_re[partner];
        if (fabs(square_re - (double)time_reversal_square) > tolerance || fabs(square_im) > tolerance) {
            AIM_KR_JOINT_DIAG("stage=root_tr_square root=%d partner=%d square_re=%.17g square_im=%.17g "
                              "expected=%d tol=%.3g\n", root, partner, square_re, square_im,
                              time_reversal_square, tolerance);
            return AIM_ERR_UNSUPPORTED;
        }
    }
    if (fabs(weight_sum - 1.0) > tolerance) return AIM_ERR_ARG;

    for (int32_t det = 0; det < dimension; ++det) {
        const int32_t partner = det_time_reverse_partner[det];
        if (partner < 0 || partner >= dimension || det_time_reverse_partner[partner] != det ||
            !isfinite(det_time_reverse_phase_re[det]) || !isfinite(det_time_reverse_phase_im[det]) ||
            fabs(hypot(det_time_reverse_phase_re[det], det_time_reverse_phase_im[det]) - 1.0) > tolerance) {
            AIM_KR_JOINT_DIAG("stage=det_tr_pair det=%d partner=%d dimension=%d tol=%.3g\n",
                              det, partner, dimension, tolerance);
            return AIM_ERR_UNSUPPORTED;
        }
        const double square_re = det_time_reverse_phase_re[det] * det_time_reverse_phase_re[partner] +
                                 det_time_reverse_phase_im[det] * det_time_reverse_phase_im[partner];
        const double square_im = det_time_reverse_phase_re[det] * det_time_reverse_phase_im[partner] -
                                 det_time_reverse_phase_im[det] * det_time_reverse_phase_re[partner];
        if (fabs(square_re - (double)time_reversal_square) > tolerance || fabs(square_im) > tolerance) {
            AIM_KR_JOINT_DIAG("stage=det_tr_square det=%d partner=%d square_re=%.17g square_im=%.17g "
                              "expected=%d tol=%.3g\n", det, partner, square_re, square_im,
                              time_reversal_square, tolerance);
            return AIM_ERR_UNSUPPORTED;
        }
    }
    const double h_scale = fmax(1.0, aim_kr_max_abs(nd2, hamiltonian_re, hamiltonian_im));
    const double h_tr_defect = aim_kr_ci_hamiltonian_tr_defect(
        dimension, hamiltonian_re, hamiltonian_im, det_time_reverse_partner,
        det_time_reverse_phase_re, det_time_reverse_phase_im);
    const double ci_tr_defect = aim_kr_ci_time_reverse_defect(
        dimension, n_states, ci_re, ci_im, det_time_reverse_partner, det_time_reverse_phase_re,
        det_time_reverse_phase_im, root_time_reverse_partner, root_time_reverse_phase_re,
        root_time_reverse_phase_im);
    if (h_tr_defect > tolerance * h_scale || ci_tr_defect > tolerance) {
        AIM_KR_JOINT_DIAG("stage=ci_frame_tr dimension=%d n_states=%d h_defect=%.17g h_limit=%.17g "
                          "ci_defect=%.17g ci_limit=%.17g\n", dimension, n_states, h_tr_defect,
                          tolerance * h_scale, ci_tr_defect, tolerance);
        return AIM_ERR_UNSUPPORTED;
    }

    for (int32_t orbital = 0; orbital < n_orbital_coordinates; ++orbital) {
        const size_t offset = (size_t)orbital * nd2;
        const double scale = fmax(1.0, aim_kr_max_abs(nd2, orbital_h1_re + offset, orbital_h1_im + offset));
        const double hermitian_defect = aim_kr_hermitian_defect_1(
            dimension, orbital_h1_re + offset, orbital_h1_im + offset);
        const double tr_defect = aim_kr_ci_hamiltonian_tr_defect(
            dimension, orbital_h1_re + offset, orbital_h1_im + offset, det_time_reverse_partner,
            det_time_reverse_phase_re, det_time_reverse_phase_im);
        if (hermitian_defect > tolerance * scale || tr_defect > tolerance * scale) {
            AIM_KR_JOINT_DIAG("stage=orbital_h1_check coordinate=%d n_orb=%d hermitian=%.17g tr=%.17g "
                              "limit=%.17g scale=%.17g\n", orbital, n_orbital_coordinates,
                              hermitian_defect, tr_defect, tolerance * scale, scale);
            return AIM_ERR_UNSUPPORTED;
        }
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
                weights[i] != weights[j]) {
                AIM_KR_JOINT_DIAG("stage=degenerate_root_weights root_i=%d root_j=%d energy_i=%.17g "
                                  "energy_j=%.17g weight_i=%.17g weight_j=%.17g gap=%.17g "
                                  "degeneracy_tol=%.3g\n", i, j,
                                  lambda_re[(size_t)i * nr + (size_t)i],
                                  lambda_re[(size_t)j * nr + (size_t)j], weights[i], weights[j],
                                  fabs(lambda_re[(size_t)i * nr + (size_t)i] -
                                       lambda_re[(size_t)j * nr + (size_t)j]), degeneracy_tolerance);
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
        const double tangent_tr_defect = aim_kr_ci_time_reverse_defect(
            dimension, n_states, ci_tangent_re + d_off, ci_tangent_im + d_off,
            det_time_reverse_partner, det_time_reverse_phase_re, det_time_reverse_phase_im,
            root_time_reverse_partner, root_time_reverse_phase_re, root_time_reverse_phase_im);
        if (tangent_defect > tolerance || tangent_tr_defect > tolerance) {
            AIM_KR_JOINT_DIAG("stage=ci_tangent tangent=%d n_ci=%d n_states=%d stiefel=%.17g tr=%.17g "
                              "limit=%.17g\n", tangent, n_ci_tangents, n_states,
                              tangent_defect, tangent_tr_defect, tolerance);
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

    if (exact_response_mode) {
        for (int32_t ix = 0; ix < n_coord; ++ix)
            if (!isfinite(gradient_override[ix])) {
                free(hc_re); free(hc_im); free(hd_re); free(hd_im); free(lambda_re); free(lambda_im);
                free(gradient); free(hessian); free(eigval); free(eigvec); free(step);
                return AIM_ERR_ARG;
            }
        memcpy(gradient, gradient_override, (size_t)n_coord * sizeof(double));
        *linear_residual_out = INFINITY;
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
    /* Only optimization may stop on a small gradient. In response mode the
     * Hessian must be invertible even for a homogeneous right-hand side,
     * and a soft mode can amplify a small perturbation. */
    if (!exact_response_mode && gnorm <= tolerance) {
        if (n_orb > 0u) memset(orbital_step_out, 0, n_orb * sizeof(double));
        if (n_ci > 0u) {
            memset(ci_step_re_out, 0, nvec * sizeof(double));
            memset(ci_step_im_out, 0, nvec * sizeof(double));
        }
        *gradient_norm_out = gnorm;
        *predicted_reduction_out = 0.0;
        *regularization_shift_out = 0.0;
        AIM_KR_JOINT_DIAG("stage=joint_newton_small_gradient dimension=%d n_orb=%d n_ci=%d "
                          "gradient=%.17g tolerance=%.17g prediction=0\n",
                          n_coord, n_orbital_coordinates, n_ci_tangents, gnorm, tolerance);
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
    double shift = 0.0, step_norm = 0.0;
    if (exact_response_mode) {
        memset(step, 0, (size_t)n_coord * sizeof(double));
        for (int32_t k = 0; k < n_coord; ++k) {
            if (fabs(eigval[k]) <= tolerance * eig_scale) { rc = AIM_ERR_PRECISION; break; }
            double projection = 0.0;
            for (int32_t j = 0; j < n_coord; ++j)
                projection += eigvec[(size_t)j * (size_t)n_coord + (size_t)k] * gradient[j];
            const double coefficient = -projection / eigval[k];
            for (int32_t j = 0; j < n_coord; ++j)
                step[j] += eigvec[(size_t)j * (size_t)n_coord + (size_t)k] * coefficient;
        }
        double residual2 = 0.0, norm2 = 0.0;
        for (int32_t i = 0; i < n_coord; ++i) {
            double value = gradient[i];
            for (int32_t j = 0; j < n_coord; ++j)
                value += hessian[(size_t)i * n_coord_s + (size_t)j] * step[j];
            residual2 += value * value;
            norm2 += step[i] * step[i];
        }
        step_norm = sqrt(norm2);
        *linear_residual_out = sqrt(residual2);
        if (!isfinite(step_norm) || !isfinite(*linear_residual_out) ||
            *linear_residual_out > tolerance * fmax(1.0, gnorm) * (double)(n_coord + 1)) rc = AIM_ERR_PRECISION;
    } else {
        shift = fmax(0.0, 1e-10 * eig_scale - eigval[0]);
        step_norm = aim_kr_joint_spectral_step(n_coord, eigval, eigvec, gradient, shift, step);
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
    }
    double predicted = 0.0;
    double model_linear = 0.0, model_quadratic = 0.0, model_roundoff = 0.0;
    if (rc == AIM_OK && !exact_response_mode) {
        double linear = 0.0, linear_correction = 0.0;
        double quadratic = 0.0, quadratic_correction = 0.0;
        double absolute_sum = 0.0, absolute_correction = 0.0;
        for (int32_t i = 0; i < n_coord; ++i) {
            const double linear_term = gradient[i] * step[i];
            aim_kr_compensated_add(linear_term, &linear, &linear_correction);
            aim_kr_compensated_add(fabs(linear_term), &absolute_sum, &absolute_correction);
            for (int32_t j = 0; j < n_coord; ++j) {
                const double quadratic_term =
                    0.5 * step[i] * hessian[(size_t)i * n_coord_s + (size_t)j] * step[j];
                aim_kr_compensated_add(quadratic_term, &quadratic, &quadratic_correction);
                aim_kr_compensated_add(fabs(quadratic_term), &absolute_sum, &absolute_correction);
            }
        }
        model_linear = linear + linear_correction;
        model_quadratic = quadratic + quadratic_correction;
        const double absolute_scale = aim_kr_positive_upper_add(absolute_sum, fabs(absolute_correction));
        const double operation_count = 1.0 + (double)n_coord + (double)n_coord * (double)n_coord;
        model_roundoff = aim_kr_positive_upper_add(
            aim_kr_positive_upper_product(64.0 * DBL_EPSILON, absolute_scale),
            aim_kr_positive_upper_product(64.0 * AIM_KR_TRUE_MIN, operation_count));
        double prediction_sum = 0.0, prediction_correction = 0.0;
        aim_kr_compensated_add(-model_linear, &prediction_sum, &prediction_correction);
        aim_kr_compensated_add(-model_quadratic, &prediction_sum, &prediction_correction);
        predicted = prediction_sum + prediction_correction;
        if (!isfinite(predicted) || !isfinite(model_roundoff) || predicted < -model_roundoff) rc = AIM_ERR_PRECISION;
        else if (predicted < 0.0) predicted = 0.0;
    }
    if (rc == AIM_OK) {
        if (n_orb > 0u) memcpy(orbital_step_out, step, n_orb * sizeof(double));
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
        if (model_report_out) {
            model_report_out->linear_term = model_linear;
            model_report_out->quadratic_term = model_quadratic;
            model_report_out->roundoff_bound = model_roundoff;
        }
        AIM_KR_JOINT_DIAG("stage=joint_newton_model dimension=%d n_orb=%d n_ci=%d "
                          "gradient=%.17g step=%.17g prediction=%.17g model_roundoff=%.17g "
                          "linear=%.17g quadratic=%.17g shift=%.17g "
                          "eig_min=%.17g eig_max=%.17g eig_scale=%.17g trust=%.17g\n",
                          n_coord, n_orbital_coordinates, n_ci_tangents, gnorm, step_norm,
                          predicted, model_roundoff, model_linear, model_quadratic, shift,
                          eigval[0], eigval[n_coord - 1], eig_scale, trust_radius);
    }

    free(hc_re); free(hc_im); free(hd_re); free(hd_im); free(lambda_re); free(lambda_im);
    free(gradient); free(hessian); free(eigval); free(eigvec); free(step);
    return rc;
}

int32_t aim_gasscf_kr_joint_newton_step(
    int32_t dimension, int32_t n_states, int32_t n_orbital_coordinates, int32_t n_ci_tangents,
    int32_t time_reversal_square, const int32_t *det_time_reverse_partner,
    const double *det_time_reverse_phase_re, const double *det_time_reverse_phase_im,
    const int32_t *root_time_reverse_partner, const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im, const double *hamiltonian_re,
    const double *hamiltonian_im, const double *orbital_h1_re, const double *orbital_h1_im,
    const double *orbital_hessian_fixed, const double *ci_re, const double *ci_im,
    const double *weights, const double *ci_tangent_re, const double *ci_tangent_im,
    double degeneracy_tolerance, double tolerance, double trust_radius,
    double *orbital_step_out, double *ci_step_re_out, double *ci_step_im_out,
    double *gradient_norm_out, double *predicted_reduction_out, double *regularization_shift_out)
{
    return aim_kr_joint_newton_core(
        dimension, n_states, n_orbital_coordinates, n_ci_tangents, time_reversal_square,
        det_time_reverse_partner, det_time_reverse_phase_re, det_time_reverse_phase_im,
        root_time_reverse_partner, root_time_reverse_phase_re, root_time_reverse_phase_im,
        hamiltonian_re, hamiltonian_im, orbital_h1_re, orbital_h1_im, orbital_hessian_fixed,
        ci_re, ci_im, weights, ci_tangent_re, ci_tangent_im, degeneracy_tolerance, tolerance,
        trust_radius, NULL, 0, orbital_step_out, ci_step_re_out, ci_step_im_out,
        gradient_norm_out, predicted_reduction_out, regularization_shift_out, NULL, NULL);
}

int32_t aim_gasscf_kr_joint_response_step(
    int32_t dimension, int32_t n_states, int32_t n_orbital_coordinates, int32_t n_ci_tangents,
    int32_t time_reversal_square, const int32_t *det_time_reverse_partner,
    const double *det_time_reverse_phase_re, const double *det_time_reverse_phase_im,
    const int32_t *root_time_reverse_partner, const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im, const double *hamiltonian_re,
    const double *hamiltonian_im, const double *orbital_h1_re, const double *orbital_h1_im,
    const double *orbital_hessian_fixed, const double *ci_re, const double *ci_im,
    const double *weights, const double *ci_tangent_re, const double *ci_tangent_im,
    const double *gradient_rhs, double degeneracy_tolerance, double tolerance,
    double *orbital_response_out, double *ci_response_re_out, double *ci_response_im_out,
    double *rhs_norm_out, double *linear_residual_out)
{
    if (!rhs_norm_out || !linear_residual_out) return AIM_ERR_ARG;
    double prediction = 0.0, shift = 0.0;
    return aim_kr_joint_newton_core(
        dimension, n_states, n_orbital_coordinates, n_ci_tangents, time_reversal_square,
        det_time_reverse_partner, det_time_reverse_phase_re, det_time_reverse_phase_im,
        root_time_reverse_partner, root_time_reverse_phase_re, root_time_reverse_phase_im,
        hamiltonian_re, hamiltonian_im, orbital_h1_re, orbital_h1_im, orbital_hessian_fixed,
        ci_re, ci_im, weights, ci_tangent_re, ci_tangent_im, degeneracy_tolerance, tolerance,
        1.0, gradient_rhs, 1, orbital_response_out, ci_response_re_out, ci_response_im_out,
        rhs_norm_out, &prediction, &shift, linear_residual_out, NULL);
}

/* For an orthonormal CI frame C and a Stiefel tangent D, K = C^dagger D
 * is skew-Hermitian. Retain C K_unequal + (I-C C^dagger) D P_positive.
 * A positive column loses only its equal-weight rotations. A zero column
 * keeps just the rotations against positive roots. Its external response
 * is supplied independently by the projected eigen-equation. */
static void aim_kr_ci_weighted_tangent(
    int32_t dimension, int32_t n_states, const double *ci_re, const double *ci_im,
    const double *weights, double *d_re, double *d_im, double *k_re, double *k_im)
{
    const size_t nr = (size_t)n_states;
    for (int32_t i = 0; i < n_states; ++i)
        for (int32_t j = 0; j < n_states; ++j) {
            const size_t ij = (size_t)i * nr + (size_t)j;
            aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, i, d_re, d_im, j, &k_re[ij], &k_im[ij]);
        }
    for (int32_t row = 0; row < dimension; ++row)
        for (int32_t j = 0; j < n_states; ++j) {
            const size_t out = (size_t)row * nr + (size_t)j;
            const int positive = weights[j] > 0.0;
            double rr = 0.0, ri = 0.0;
            for (int32_t i = 0; i < n_states; ++i) {
                if (positive ? weights[i] != weights[j] : weights[i] == 0.0) continue;
                const size_t ix = (size_t)row * nr + (size_t)i;
                const size_t ij = (size_t)i * nr + (size_t)j;
                aim_kr_zadd_product(ci_re[ix], ci_im[ix], k_re[ij], k_im[ij], &rr, &ri);
            }
            d_re[out] = positive ? d_re[out] - rr : rr;
            d_im[out] = positive ? d_im[out] - ri : ri;
        }
}

static int32_t aim_kr_ci_tangent_basis_impl(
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
    const double *weights,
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
    if (weights)
        for (int32_t root = 0; root < n_states; ++root)
            if (!isfinite(weights[root]) || weights[root] < 0.0) return AIM_ERR_ARG;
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
    if (weights)
        for (int32_t root = 0; root < n_states; ++root)
            if (weights[root] != weights[root_time_reverse_partner[root]]) return AIM_ERR_UNSUPPORTED;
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
            aim_kr_ci_time_reverse_project(
                dimension, n_states, det_time_reverse_partner, det_time_reverse_phase_re,
                det_time_reverse_phase_im, root_time_reverse_partner, root_time_reverse_phase_re,
                root_time_reverse_phase_im, seed_re, seed_im, projected_re, projected_im);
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
            if (weights) {
                aim_kr_ci_weighted_tangent(dimension, n_states, ci_re, ci_im, weights,
                                           candidate_re, candidate_im, a_re, a_im);
                double total_norm2 = 0.0;
                double positive_norm2 = 0.0;
                for (int32_t row = 0; row < dimension; ++row)
                    for (int32_t root = 0; root < n_states; ++root) {
                        const size_t ix = (size_t)row * nr + (size_t)root;
                        const double term = candidate_re[ix] * candidate_re[ix] +
                                            candidate_im[ix] * candidate_im[ix];
                        total_norm2 += term;
                        if (weights[root] > 0.0) positive_norm2 += term;
                    }
                if (positive_norm2 <= tolerance * tolerance * fmax(1.0, total_norm2)) continue;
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
    return aim_kr_ci_tangent_basis_impl(
        dimension, n_states, time_reversal_square,
        det_time_reverse_partner, det_time_reverse_phase_re, det_time_reverse_phase_im,
        root_time_reverse_partner, root_time_reverse_phase_re, root_time_reverse_phase_im,
        ci_re, ci_im, NULL, max_tangents, tolerance,
        tangent_re_out, tangent_im_out, n_tangents_out);
}

int32_t aim_kr_group_ci_root_representations(
    int32_t dimension, int32_t n_states, int32_t n_elements,
    const double *det_action_re, const double *det_action_im,
    const double *ci_re, const double *ci_im, const double *weights, double tolerance,
    double *root_rep_re_out, double *root_rep_im_out)
{
    if (dimension < 1 || n_states < 1 || n_states > dimension || n_elements < 1 ||
        !det_action_re || !det_action_im || !ci_re || !ci_im || !weights ||
        !root_rep_re_out || !root_rep_im_out || !isfinite(tolerance) || !(tolerance > 0.0)) return AIM_ERR_ARG;
    const size_t nd = (size_t)dimension, nr = (size_t)n_states, nvec = nd * nr, nr2 = nr * nr;
    double *rotated_re = (double *)malloc(nvec * sizeof(double));
    double *rotated_im = (double *)malloc(nvec * sizeof(double));
    if (!rotated_re || !rotated_im) { free(rotated_re); free(rotated_im); return AIM_ERR_NOMEM; }
    for (int32_t g = 0; g < n_elements; ++g) {
        const size_t goff = (size_t)g * nd * nd;
        const size_t roff = (size_t)g * nr2;
        for (int32_t row = 0; row < dimension; ++row)
            for (int32_t root = 0; root < n_states; ++root) {
                double rr = 0.0, ri = 0.0;
                for (int32_t k = 0; k < dimension; ++k)
                    aim_kr_zadd_product(det_action_re[goff + (size_t)row * nd + (size_t)k],
                                        det_action_im[goff + (size_t)row * nd + (size_t)k],
                                        ci_re[(size_t)k * nr + (size_t)root],
                                        ci_im[(size_t)k * nr + (size_t)root], &rr, &ri);
                rotated_re[(size_t)row * nr + (size_t)root] = rr;
                rotated_im[(size_t)row * nr + (size_t)root] = ri;
            }
        for (int32_t i = 0; i < n_states; ++i)
            for (int32_t j = 0; j < n_states; ++j) {
                double rr = 0.0, ri = 0.0;
                for (int32_t row = 0; row < dimension; ++row)
                    aim_kr_zadd_product(ci_re[(size_t)row * nr + (size_t)i],
                                        -ci_im[(size_t)row * nr + (size_t)i],
                                        rotated_re[(size_t)row * nr + (size_t)j],
                                        rotated_im[(size_t)row * nr + (size_t)j], &rr, &ri);
                root_rep_re_out[roff + (size_t)i * nr + (size_t)j] = rr;
                root_rep_im_out[roff + (size_t)i * nr + (size_t)j] = ri;
            }
        /* Require the selected root bundle and its weighted ensemble density to
         * be invariant under every supplied finite group element. */
        double closure2 = 0.0;
        for (int32_t row = 0; row < dimension; ++row)
            for (int32_t root = 0; root < n_states; ++root) {
                double projr = 0.0, proje = 0.0;
                for (int32_t j = 0; j < n_states; ++j)
                    aim_kr_zadd_product(ci_re[(size_t)row * nr + (size_t)j],
                                        ci_im[(size_t)row * nr + (size_t)j],
                                        root_rep_re_out[roff + (size_t)j * nr + (size_t)root],
                                        root_rep_im_out[roff + (size_t)j * nr + (size_t)root], &projr, &proje);
                const double d = hypot(rotated_re[(size_t)row * nr + (size_t)root] - projr,
                                       rotated_im[(size_t)row * nr + (size_t)root] - proje);
                closure2 += d * d;
            }
        if (sqrt(closure2) > tolerance * (double)(dimension + n_states + 1)) {
            free(rotated_re); free(rotated_im); return AIM_ERR_UNSUPPORTED;
        }
        for (int32_t i = 0; i < n_states; ++i)
            for (int32_t j = 0; j < n_states; ++j) {
                const size_t ij = (size_t)i * nr + (size_t)j;
                if (weights[i] != weights[j] &&
                    hypot(root_rep_re_out[roff + ij], root_rep_im_out[roff + ij]) > tolerance)
                    { free(rotated_re); free(rotated_im); return AIM_ERR_UNSUPPORTED; }
            }
    }
    free(rotated_re); free(rotated_im);
    return AIM_OK;
}

int32_t aim_kr_group_ci_tangent_basis(
    int32_t dimension, int32_t n_states, int32_t time_reversal_square,
    const int32_t *det_partner, const double *det_phase_re, const double *det_phase_im,
    const int32_t *root_partner, const double *root_phase_re, const double *root_phase_im,
    int32_t n_elements, const double *det_action_re, const double *det_action_im,
    const double *weights, const double *ci_re, const double *ci_im, int32_t max_tangents,
    double tolerance, double *tangent_re_out, double *tangent_im_out, int32_t *n_tangents_out)
{
    if (!weights || !n_tangents_out || n_elements < 1 || !det_action_re || !det_action_im) return AIM_ERR_ARG;
    int32_t n_tangents = 0;
    int32_t rc = aim_kr_ci_tangent_basis_impl(
        dimension, n_states, time_reversal_square, det_partner, det_phase_re, det_phase_im,
        root_partner, root_phase_re, root_phase_im, ci_re, ci_im, weights, max_tangents,
        tolerance, tangent_re_out, tangent_im_out, &n_tangents);
    if (rc != AIM_OK || n_tangents == 0) { *n_tangents_out = n_tangents; return rc; }
    AIM_KR_JOINT_DIAG("stage=ci_tangent_seed_basis n_seed=%d n_states=%d n_det=%d tolerance=%.3g\n",
                      n_tangents, n_states, dimension, tolerance);
    const size_t nd = (size_t)dimension, nr = (size_t)n_states, nvec = nd * nr;
    const size_t nr2 = nr * nr;
    if ((size_t)n_elements > SIZE_MAX / nr2 / sizeof(double)) return AIM_ERR_RANGE;
    const size_t work = (size_t)n_elements * (size_t)n_tangents * nr * nd * nd;
    if (work > 120000000u) return AIM_ERR_UNSUPPORTED;
    double *root_rep_re = (double *)calloc((size_t)n_elements * nr2, sizeof(double));
    double *root_rep_im = (double *)calloc((size_t)n_elements * nr2, sizeof(double));
    double *temporary_re = (double *)malloc(nvec * sizeof(double));
    double *temporary_im = (double *)malloc(nvec * sizeof(double));
    double *projected_re = (double *)calloc(nvec, sizeof(double));
    double *projected_im = (double *)calloc(nvec, sizeof(double));
    double *matrix_re = (double *)malloc(nr2 * sizeof(double));
    double *matrix_im = (double *)malloc(nr2 * sizeof(double));
    if (!root_rep_re || !root_rep_im || !temporary_re || !temporary_im || !projected_re || !projected_im ||
        !matrix_re || !matrix_im) {
        free(root_rep_re); free(root_rep_im); free(temporary_re); free(temporary_im);
        free(projected_re); free(projected_im); free(matrix_re); free(matrix_im);
        return AIM_ERR_NOMEM;
    }
    rc = aim_kr_group_ci_root_representations(dimension, n_states, n_elements, det_action_re, det_action_im,
                                               ci_re, ci_im, weights, tolerance, root_rep_re, root_rep_im);
    if (rc != AIM_OK) goto group_ci_tangent_cleanup;
    int32_t kept = 0;
    for (int32_t tangent = 0; tangent < n_tangents; ++tangent) {
        const size_t candidate_off = (size_t)tangent * nvec;
        const double seed_tr_defect = aim_kr_ci_time_reverse_defect(
            dimension, n_states, tangent_re_out + candidate_off, tangent_im_out + candidate_off,
            det_partner, det_phase_re, det_phase_im, root_partner, root_phase_re, root_phase_im);
        (void)seed_tr_defect;
        memset(projected_re, 0, nvec * sizeof(double));
        memset(projected_im, 0, nvec * sizeof(double));
        for (int32_t g = 0; g < n_elements; ++g) {
            const size_t goff = (size_t)g * nd * nd;
            const size_t roff = (size_t)g * nr2;
            for (int32_t row = 0; row < dimension; ++row)
                for (int32_t root = 0; root < n_states; ++root) {
                    double rr = 0.0, ri = 0.0;
                    for (int32_t k = 0; k < dimension; ++k)
                        aim_kr_zadd_product(det_action_re[goff + (size_t)k * nd + (size_t)row],
                                            -det_action_im[goff + (size_t)k * nd + (size_t)row],
                                            tangent_re_out[candidate_off + (size_t)k * nr + (size_t)root],
                                            tangent_im_out[candidate_off + (size_t)k * nr + (size_t)root], &rr, &ri);
                    temporary_re[(size_t)row * nr + (size_t)root] = rr;
                    temporary_im[(size_t)row * nr + (size_t)root] = ri;
                }
            for (int32_t row = 0; row < dimension; ++row)
                for (int32_t root = 0; root < n_states; ++root) {
                    double rr = 0.0, ri = 0.0;
                    for (int32_t k = 0; k < n_states; ++k)
                        aim_kr_zadd_product(temporary_re[(size_t)row * nr + (size_t)k],
                                            temporary_im[(size_t)row * nr + (size_t)k],
                                            root_rep_re[roff + (size_t)k * nr + (size_t)root],
                                            root_rep_im[roff + (size_t)k * nr + (size_t)root], &rr, &ri);
                    const size_t ix = (size_t)row * nr + (size_t)root;
                    projected_re[ix] += rr / (double)n_elements;
                    projected_im[ix] += ri / (double)n_elements;
                }
        }
        /* Reapply the exact complex Stiefel tangent projector. The group
         * average commutes with it because the current CI bundle is closed. */
        for (int32_t i = 0; i < n_states; ++i)
            for (int32_t j = 0; j < n_states; ++j) {
                double rr = 0.0, ri = 0.0;
                for (int32_t row = 0; row < dimension; ++row) {
                    const size_t ci = (size_t)row * nr + (size_t)i;
                    const size_t xj = (size_t)row * nr + (size_t)j;
                    aim_kr_zadd_product(ci_re[ci], -ci_im[ci], projected_re[xj], projected_im[xj], &rr, &ri);
                    aim_kr_zadd_product(projected_re[ci], -projected_im[ci], ci_re[xj], ci_im[xj], &rr, &ri);
                }
                matrix_re[(size_t)i * nr + (size_t)j] = 0.5 * rr;
                matrix_im[(size_t)i * nr + (size_t)j] = 0.5 * ri;
            }
        for (int32_t row = 0; row < dimension; ++row)
            for (int32_t root = 0; root < n_states; ++root) {
                double rr = 0.0, ri = 0.0;
                for (int32_t k = 0; k < n_states; ++k)
                    aim_kr_zadd_product(ci_re[(size_t)row * nr + (size_t)k],
                                        ci_im[(size_t)row * nr + (size_t)k],
                                        matrix_re[(size_t)k * nr + (size_t)root],
                                        matrix_im[(size_t)k * nr + (size_t)root], &rr, &ri);
                const size_t ix = (size_t)row * nr + (size_t)root;
                projected_re[ix] -= rr;
                projected_im[ix] -= ri;
            }
        aim_kr_ci_weighted_tangent(dimension, n_states, ci_re, ci_im, weights,
                                   projected_re, projected_im, matrix_re, matrix_im);
        for (int cycle = 0; cycle < 2; ++cycle) {
            aim_kr_ci_time_reverse_project(
                dimension, n_states, det_partner, det_phase_re, det_phase_im,
                root_partner, root_phase_re, root_phase_im,
                projected_re, projected_im, temporary_re, temporary_im);
            memcpy(projected_re, temporary_re, nvec * sizeof(double));
            memcpy(projected_im, temporary_im, nvec * sizeof(double));
            for (int pass = 0; pass < 2; ++pass)
                for (int32_t prior = 0; prior < kept; ++prior) {
                    const size_t prior_off = (size_t)prior * nvec;
                    double dot = 0.0;
                    for (size_t ix = 0; ix < nvec; ++ix)
                        dot += projected_re[ix] * tangent_re_out[prior_off + ix] +
                               projected_im[ix] * tangent_im_out[prior_off + ix];
                    for (size_t ix = 0; ix < nvec; ++ix) {
                        projected_re[ix] -= dot * tangent_re_out[prior_off + ix];
                        projected_im[ix] -= dot * tangent_im_out[prior_off + ix];
                    }
                }
        }
        double norm2 = 0.0;
        double positive_norm2 = 0.0;
        for (int32_t row = 0; row < dimension; ++row)
            for (int32_t root = 0; root < n_states; ++root) {
                const size_t ix = (size_t)row * nr + (size_t)root;
                const double term = projected_re[ix] * projected_re[ix] + projected_im[ix] * projected_im[ix];
                norm2 += term;
                if (weights[root] > 0.0) positive_norm2 += term;
            }
        if (positive_norm2 <= tolerance * tolerance * fmax(1.0, norm2)) {
            AIM_KR_JOINT_DIAG("stage=ci_tangent_rank_discard seed=%d reason=zero_positive_weight_norm "
                              "positive_norm=%.17g total_norm=%.17g limit=%.17g\n",
                              tangent, sqrt(positive_norm2), sqrt(norm2), tolerance);
            continue;
        }
        const double norm = sqrt(norm2);
        if (norm <= tolerance) {
            AIM_KR_JOINT_DIAG("stage=ci_tangent_rank_discard seed=%d reason=numerical_null "
                              "norm=%.17g limit=%.17g\n", tangent, norm, tolerance);
            continue;
        }
        const size_t kept_off = (size_t)kept * nvec;
        for (size_t ix = 0; ix < nvec; ++ix) {
            tangent_re_out[kept_off + ix] = projected_re[ix] / norm;
            tangent_im_out[kept_off + ix] = projected_im[ix] / norm;
        }
        const double tangent_tr_defect = aim_kr_ci_time_reverse_defect(
            dimension, n_states, tangent_re_out + kept_off, tangent_im_out + kept_off,
            det_partner, det_phase_re, det_phase_im, root_partner, root_phase_re, root_phase_im);
        AIM_KR_JOINT_DIAG("stage=ci_tangent_rank_candidate seed=%d kept=%d seed_tr=%.17g "
                          "projected_norm=%.17g positive_norm=%.17g normalized_tr=%.17g\n",
                          tangent, kept, seed_tr_defect, norm, sqrt(positive_norm2), tangent_tr_defect);
        if (tangent_tr_defect > tolerance) {
            rc = AIM_ERR_UNSUPPORTED;
            goto group_ci_tangent_cleanup;
        }
        ++kept;
    }
    n_tangents = kept;
    *n_tangents_out = kept;
group_ci_tangent_cleanup:
    free(root_rep_re); free(root_rep_im); free(temporary_re); free(temporary_im);
    free(projected_re); free(projected_im); free(matrix_re); free(matrix_im);
    return rc;
}

static int32_t aim_kr_joint_operator_core(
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
    const double *perturbation_h_re,
    const double *perturbation_h_im,
    const double *perturbation_g_re,
    const double *perturbation_g_im,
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
    const aim_gasscf_kr_group_action *group,
    int32_t response_mode,
    double *orbital_step_out,
    double *ci_step_re_out,
    double *ci_step_im_out,
    double *gradient_norm_out,
    double *predicted_reduction_out,
    double *regularization_shift_out,
    double *linear_residual_out,
    aim_gasscf_kr_model_report *model_report_out)
{
    if (n_spinors < 2 || n_spinors > 64 || (n_spinors & 1) != 0 || n_determinants < 1 || n_states < 1 ||
        n_states > n_determinants || n_orbital_coordinates < 0 || n_ci_tangents < 0 ||
        !spinor_time_reverse_partner || !spinor_time_reverse_phase_re || !spinor_time_reverse_phase_im ||
        !determinants || !h_re || !h_im || (n_orbital_coordinates > 0 && (!orbital_basis_re || !orbital_basis_im)) ||
        !root_time_reverse_partner || !root_time_reverse_phase_re || !root_time_reverse_phase_im ||
        !ci_re || !ci_im || !weights || (n_ci_tangents > 0 && (!ci_tangent_re || !ci_tangent_im)) ||
        (n_orbital_coordinates > 0 && !orbital_step_out) || !gradient_norm_out || !predicted_reduction_out || !regularization_shift_out ||
        (n_ci_tangents > 0 && (!ci_step_re_out || !ci_step_im_out)) ||
        (n_ci_tangents == 0 && (ci_step_re_out || ci_step_im_out)) ||
        !isfinite(degeneracy_tolerance) || !(degeneracy_tolerance > 0.0) ||
        !isfinite(tolerance) || !(tolerance > 0.0) || !isfinite(trust_radius) || !(trust_radius > 0.0))
        return AIM_ERR_ARG;
    if ((response_mode != 0 && response_mode != 1) ||
        (response_mode && (!perturbation_h_re || !perturbation_h_im || !group || !linear_residual_out)) ||
        (!response_mode && (perturbation_h_re || perturbation_h_im || perturbation_g_re || perturbation_g_im || group || linear_residual_out)) ||
        ((perturbation_g_re == NULL) != (perturbation_g_im == NULL)) ||
        (response_mode && ((g_re == NULL) != (perturbation_g_re == NULL)))) return AIM_ERR_ARG;
    AIM_KR_JOINT_DIAG("stage=operator_enter mode=%d n_spinors=%d n_determinants=%d n_states=%d "
                      "n_orbital=%d n_ci=%d two_body=%d group_order=%d tolerance=%.3g\n",
                      response_mode, n_spinors, n_determinants, n_states,
                      n_orbital_coordinates, n_ci_tangents, g_re != NULL,
                      group ? group->n_elements : 0, tolerance);
    if (response_mode && (n_spinors > 32 || n_determinants > 128 ||
        (size_t)n_orbital_coordinates + (size_t)n_ci_tangents > (size_t)INT32_MAX)) {
        AIM_KR_JOINT_DIAG("stage=operator_response_dimension_cap n_spinors=%d n_determinants=%d "
                          "n_orbital=%d n_ci=%d\n", n_spinors, n_determinants,
                          n_orbital_coordinates, n_ci_tangents);
        return AIM_ERR_UNSUPPORTED;
    }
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
    const size_t n_coordinates = n_orb + n_ci;
    if (n_orb > SIZE_MAX / n2 / sizeof(double) || n_orb > SIZE_MAX / nd2 / sizeof(double) ||
        (n_orb > 0u && n_orb > SIZE_MAX / n_orb / sizeof(double)) || n_ci > SIZE_MAX / nvec / sizeof(double) ||
        nr > SIZE_MAX / n2 / sizeof(double) || (g_re && nr > SIZE_MAX / n4 / sizeof(double)))
        return AIM_ERR_RANGE;
    const size_t h1_count = n_orb * nd2;
    const size_t fixed_hessian_count = n_orb * n_orb;
    const size_t gamma1_count = nr * n2;
    const size_t gamma2_count = g_re ? nr * n4 : 0u;
    const int32_t electron_count = aim_kr_popcount64(determinants[0]);
    const int32_t time_reversal_square = (electron_count & 1) ? -1 : 1;
    if (n_orb > 0u && !aim_kr_complex_arrays_finite(n_orb * n2, orbital_basis_re, orbital_basis_im)) return AIM_ERR_ARG;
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
    double *h1_re = n_orb > 0u ? (double *)malloc(h1_count * sizeof(double)) : NULL;
    double *h1_im = n_orb > 0u ? (double *)malloc(h1_count * sizeof(double)) : NULL;
    double *fixed_hessian = n_orb > 0u ? (double *)malloc(fixed_hessian_count * sizeof(double)) : NULL;
    double *dh_re = (double *)malloc(n2 * sizeof(double));
    double *dh_im = (double *)malloc(n2 * sizeof(double));
    double *dg_re = g_re ? (double *)malloc(n4 * sizeof(double)) : NULL;
    double *dg_im = g_re ? (double *)malloc(n4 * sizeof(double)) : NULL;
    double *field_hamiltonian_re = response_mode ? (double *)malloc(nd2 * sizeof(double)) : NULL;
    double *field_hamiltonian_im = response_mode ? (double *)malloc(nd2 * sizeof(double)) : NULL;
    double *field_hc_re = response_mode ? (double *)malloc(nvec * sizeof(double)) : NULL;
    double *field_hc_im = response_mode ? (double *)malloc(nvec * sizeof(double)) : NULL;
    double *gradient_rhs = response_mode ? (double *)calloc(n_coordinates, sizeof(double)) : NULL;
    double *det_group_re = NULL, *det_group_im = NULL;
    double *root_group_re = NULL, *root_group_im = NULL;
    int32_t rc = AIM_ERR_NOMEM;
    if (!det_partner || !det_phase_re || !det_phase_im || !hamiltonian_re || !hamiltonian_im ||
        !root_vec_re || !root_vec_im || !gamma1_by_state_re || !gamma1_by_state_im ||
        (g_re && (!gamma2_by_state_re || !gamma2_by_state_im || !gamma2_re || !gamma2_im || !dg_re || !dg_im)) ||
        !gamma1_re || !gamma1_im || (n_orb > 0u && (!h1_re || !h1_im || !fixed_hessian)) || !dh_re || !dh_im ||
        (response_mode && (!field_hamiltonian_re || !field_hamiltonian_im || !field_hc_re || !field_hc_im || !gradient_rhs))) goto cleanup;

    rc = aim_gasscf_kr_ci_build_time_reverse_map(n_spinors, n_determinants, determinants,
                                                  spinor_time_reverse_partner, spinor_time_reverse_phase_re,
                                                  spinor_time_reverse_phase_im, det_partner, det_phase_re, det_phase_im);
    if (rc != AIM_OK) {
        AIM_KR_JOINT_DIAG("stage=build_determinant_tr_map rc=%d n_spinors=%d n_determinants=%d\n",
                          rc, n_spinors, n_determinants);
        goto cleanup;
    }
    rc = aim_gasscf_kr_ci_build_hamiltonian(n_spinors, n_determinants, determinants, h_re, h_im,
                                             g_re, g_im, tolerance, hamiltonian_re, hamiltonian_im);
    if (rc != AIM_OK) {
        AIM_KR_JOINT_DIAG("stage=build_ci_hamiltonian rc=%d n_spinors=%d n_determinants=%d two_body=%d\n",
                          rc, n_spinors, n_determinants, g_re != NULL);
        goto cleanup;
    }
    if (response_mode) {
        const double dh_scale = fmax(1.0, aim_kr_max_abs(n2, perturbation_h_re, perturbation_h_im));
        if (!aim_kr_complex_arrays_finite(n2, perturbation_h_re, perturbation_h_im) ||
            aim_kr_hermitian_defect_1(n_spinors, perturbation_h_re, perturbation_h_im) > tolerance * dh_scale ||
            aim_kr_tr_defect_1_map(n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re,
                                   spinor_time_reverse_phase_im, perturbation_h_re, perturbation_h_im) > tolerance * dh_scale) {
            AIM_KR_JOINT_DIAG("stage=perturbation_h_check finite=%d hermitian=%.17g tr=%.17g "
                              "limit=%.17g scale=%.17g\n",
                              aim_kr_complex_arrays_finite(n2, perturbation_h_re, perturbation_h_im),
                              aim_kr_hermitian_defect_1(n_spinors, perturbation_h_re, perturbation_h_im),
                              aim_kr_tr_defect_1_map(n_spinors, spinor_time_reverse_partner,
                                  spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
                                  perturbation_h_re, perturbation_h_im), tolerance * dh_scale, dh_scale);
            rc = AIM_ERR_UNSUPPORTED;
            goto cleanup;
        }
        if (g_re) {
            const double dg_scale = fmax(1.0, aim_kr_max_abs(n4, perturbation_g_re, perturbation_g_im));
            if (!aim_kr_complex_arrays_finite(n4, perturbation_g_re, perturbation_g_im) ||
                aim_kr_hermitian_defect_2(n_spinors, perturbation_g_re, perturbation_g_im) > tolerance * dg_scale ||
                aim_kr_antisymmetry_defect_2(n_spinors, perturbation_g_re, perturbation_g_im) > tolerance * dg_scale ||
                aim_kr_tr_defect_2_map(n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re,
                                       spinor_time_reverse_phase_im, perturbation_g_re, perturbation_g_im) > tolerance * dg_scale) {
                AIM_KR_JOINT_DIAG("stage=perturbation_g_check finite=%d hermitian=%.17g antisymmetry=%.17g "
                                  "tr=%.17g limit=%.17g scale=%.17g\n",
                                  aim_kr_complex_arrays_finite(n4, perturbation_g_re, perturbation_g_im),
                                  aim_kr_hermitian_defect_2(n_spinors, perturbation_g_re, perturbation_g_im),
                                  aim_kr_antisymmetry_defect_2(n_spinors, perturbation_g_re, perturbation_g_im),
                                  aim_kr_tr_defect_2_map(n_spinors, spinor_time_reverse_partner,
                                      spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
                                      perturbation_g_re, perturbation_g_im), tolerance * dg_scale, dg_scale);
                rc = AIM_ERR_UNSUPPORTED;
                goto cleanup;
            }
        }
        int32_t group_space_by_spinor[64] = {0};
        rc = aim_kr_group_validate_spinor(n_spinors, spinor_time_reverse_partner,
                                          spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
                                          group_space_by_spinor, group, tolerance);
        if (rc != AIM_OK) {
            AIM_KR_JOINT_DIAG("stage=group_spinor_validation rc=%d n_spinors=%d n_group=%d tolerance=%.3g\n",
                              rc, n_spinors, group->n_elements, tolerance);
            goto cleanup;
        }
        rc = aim_kr_group_build_determinant_actions(n_spinors, n_determinants, determinants, group,
                                                     electron_count, tolerance,
                                                     &det_group_re, &det_group_im);
        if (rc != AIM_OK) {
            AIM_KR_JOINT_DIAG("stage=group_determinant_actions rc=%d n_spinors=%d n_determinants=%d "
                              "n_group=%d nelec=%d tolerance=%.3g\n", rc, n_spinors,
                              n_determinants, group->n_elements, electron_count, tolerance);
            goto cleanup;
        }
        const size_t group_ci_work = (size_t)group->n_elements * nd * nd * nd;
        if (group_ci_work > 100000000u ||
            (size_t)group->n_elements > SIZE_MAX / nr / nr / sizeof(double)) {
            AIM_KR_JOINT_DIAG("stage=group_ci_work_cap work=%zu limit=%u n_group=%d n_determinants=%d "
                              "n_states=%d\n", group_ci_work, 100000000u, group->n_elements,
                              n_determinants, n_states);
            rc = AIM_ERR_UNSUPPORTED;
            goto cleanup;
        }
        const double group_h_defect = aim_kr_group_hamiltonian_defect(
            n_determinants, group->n_elements, det_group_re, det_group_im, hamiltonian_re, hamiltonian_im);
        const double group_h_limit = tolerance * fmax(1.0, aim_kr_max_abs(nd2, hamiltonian_re, hamiltonian_im)) *
                                     (double)(n_determinants + 1);
        if (group_h_defect > group_h_limit) {
            AIM_KR_JOINT_DIAG("stage=group_hamiltonian_covariance defect=%.17g limit=%.17g "
                              "n_group=%d n_determinants=%d\n", group_h_defect, group_h_limit,
                              group->n_elements, n_determinants);
            rc = AIM_ERR_UNSUPPORTED;
            goto cleanup;
        }
        rc = aim_gasscf_kr_ci_build_hamiltonian(n_spinors, n_determinants, determinants,
                                                 perturbation_h_re, perturbation_h_im,
                                                 perturbation_g_re, perturbation_g_im,
                                                 tolerance, field_hamiltonian_re, field_hamiltonian_im);
        if (rc != AIM_OK) goto cleanup;
        const double field_defect = aim_kr_group_hamiltonian_defect(
            n_determinants, group->n_elements, det_group_re, det_group_im,
            field_hamiltonian_re, field_hamiltonian_im);
        const double field_limit = tolerance * fmax(1.0, aim_kr_max_abs(nd2, field_hamiltonian_re,
                                                                        field_hamiltonian_im)) *
                                   (double)(n_determinants + 1);
        if (field_defect > field_limit) {
            AIM_KR_JOINT_DIAG("stage=field_hamiltonian_covariance defect=%.17g limit=%.17g "
                              "n_group=%d n_determinants=%d\n", field_defect, field_limit,
                              group->n_elements, n_determinants);
            rc = AIM_ERR_UNSUPPORTED;
            goto cleanup;
        }
        root_group_re = (double *)malloc((size_t)group->n_elements * nr * nr * sizeof(double));
        root_group_im = (double *)malloc((size_t)group->n_elements * nr * nr * sizeof(double));
        if (!root_group_re || !root_group_im) { rc = AIM_ERR_NOMEM; goto cleanup; }
        rc = aim_kr_group_ci_root_representations(n_determinants, n_states, group->n_elements,
                                                   det_group_re, det_group_im, ci_re, ci_im, weights,
                                                   tolerance, root_group_re, root_group_im);
        if (rc != AIM_OK) {
            AIM_KR_JOINT_DIAG("stage=group_root_representation rc=%d n_states=%d n_group=%d\n",
                              rc, n_states, group->n_elements);
            goto cleanup;
        }
        for (int32_t orbital = 0; orbital < n_orbital_coordinates; ++orbital) {
            const double commutator_defect = aim_kr_group_commutator_defect(
                n_spinors, group->n_elements, group->matrix_re, group->matrix_im,
                orbital_basis_re + (size_t)orbital * n2, orbital_basis_im + (size_t)orbital * n2);
            if (commutator_defect > tolerance * 16.0) {
                AIM_KR_JOINT_DIAG("stage=orbital_group_commutator coordinate=%d defect=%.17g limit=%.17g "
                                  "n_group=%d\n", orbital, commutator_defect, tolerance * 16.0,
                                  group->n_elements);
                rc = AIM_ERR_UNSUPPORTED;
                goto cleanup;
            }
        }
        /* Every supplied CI direction must intertwine the current determinant
         * and root representations, so the linear response stays in the full
         * certified finite-group sector. */
        for (int32_t tangent = 0; tangent < n_ci_tangents; ++tangent) {
            const size_t xoff = (size_t)tangent * nvec;
            for (int32_t g = 0; g < group->n_elements; ++g) {
                const size_t goff = (size_t)g * nd2, roff = (size_t)g * nr * nr;
                for (int32_t row = 0; row < n_determinants; ++row)
                    for (int32_t root = 0; root < n_states; ++root) {
                        double left_re = 0.0, left_im = 0.0, right_re = 0.0, right_im = 0.0;
                        for (int32_t k = 0; k < n_determinants; ++k)
                            aim_kr_zadd_product(det_group_re[goff + (size_t)row * nd + (size_t)k],
                                                det_group_im[goff + (size_t)row * nd + (size_t)k],
                                                ci_tangent_re[xoff + (size_t)k * nr + (size_t)root],
                                                ci_tangent_im[xoff + (size_t)k * nr + (size_t)root], &left_re, &left_im);
                        for (int32_t k = 0; k < n_states; ++k)
                            aim_kr_zadd_product(ci_tangent_re[xoff + (size_t)row * nr + (size_t)k],
                                                ci_tangent_im[xoff + (size_t)row * nr + (size_t)k],
                                                root_group_re[roff + (size_t)k * nr + (size_t)root],
                                                root_group_im[roff + (size_t)k * nr + (size_t)root], &right_re, &right_im);
                        const double intertwiner_defect = hypot(left_re - right_re, left_im - right_im);
                        const double intertwiner_limit = tolerance * (double)(n_determinants + 1);
                        if (intertwiner_defect > intertwiner_limit) {
                            AIM_KR_JOINT_DIAG("stage=ci_tangent_group_intertwiner tangent=%d group=%d "
                                              "det=%d root=%d defect=%.17g limit=%.17g n_group=%d\n",
                                              tangent, g, row, root, intertwiner_defect,
                                              intertwiner_limit, group->n_elements);
                            rc = AIM_ERR_UNSUPPORTED;
                            goto cleanup;
                        }
                    }
            }
        }
    }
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
        if (rc != AIM_OK) {
            AIM_KR_JOINT_DIAG("stage=state_rdm1 root=%d rc=%d n_determinants=%d\n",
                              root, rc, n_determinants);
            goto cleanup;
        }
        if (g_re) {
            const size_t off2 = (size_t)root * n4;
            rc = aim_gasscf_kr_ci_transition_rdm2(
                n_spinors, n_determinants, determinants, root_vec_re + (size_t)root * nd,
                root_vec_im + (size_t)root * nd, root_vec_re + (size_t)root * nd,
                root_vec_im + (size_t)root * nd, gamma2_by_state_re + off2, gamma2_by_state_im + off2);
            if (rc != AIM_OK) {
                AIM_KR_JOINT_DIAG("stage=state_rdm2 root=%d rc=%d n_determinants=%d\n",
                                  root, rc, n_determinants);
                goto cleanup;
            }
        }
    }
    double tr_defect = 0.0;
    rc = aim_gasscf_kr_average_rdms(
        n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
        n_states, weights, gamma1_by_state_re, gamma1_by_state_im, gamma2_by_state_re, gamma2_by_state_im,
        gamma1_re, gamma1_im, gamma2_re, gamma2_im, tolerance, &tr_defect);
    if (rc != AIM_OK) {
        AIM_KR_JOINT_DIAG("stage=ensemble_rdm_average rc=%d tr_defect=%.17g n_states=%d\n",
                          rc, tr_defect, n_states);
        goto cleanup;
    }

    for (int32_t orbital = 0; orbital < n_orbital_coordinates; ++orbital) {
        const size_t basis_offset = (size_t)orbital * n2;
        const size_t h1_offset = (size_t)orbital * nd2;
        rc = aim_gasscf_kr_operator_direction(
            n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
            h_re, h_im, g_re, g_im, orbital_basis_re + basis_offset, orbital_basis_im + basis_offset,
            tolerance, dh_re, dh_im, dg_re, dg_im);
        if (rc != AIM_OK) {
            AIM_KR_JOINT_DIAG("stage=orbital_operator_direction coordinate=%d rc=%d n_spinors=%d\n",
                              orbital, rc, n_spinors);
            goto cleanup;
        }
        rc = aim_gasscf_kr_ci_build_hamiltonian(
            n_spinors, n_determinants, determinants, dh_re, dh_im, dg_re, dg_im,
            tolerance, h1_re + h1_offset, h1_im + h1_offset);
        if (rc != AIM_OK) {
            AIM_KR_JOINT_DIAG("stage=orbital_ci_direction coordinate=%d rc=%d n_determinants=%d\n",
                              orbital, rc, n_determinants);
            goto cleanup;
        }
        if (response_mode) {
            double response_energy = 0.0, response_first = 0.0, response_second = 0.0;
            rc = aim_gasscf_kr_rdm_directional_hessian(
                n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re,
                spinor_time_reverse_phase_im, perturbation_h_re, perturbation_h_im,
                perturbation_g_re, perturbation_g_im, gamma1_re, gamma1_im, gamma2_re, gamma2_im,
                orbital_basis_re + basis_offset, orbital_basis_im + basis_offset,
                tolerance, &response_energy, &response_first, &response_second);
            if (rc != AIM_OK) {
                AIM_KR_JOINT_DIAG("stage=orbital_response_hessian coordinate=%d rc=%d\n", orbital, rc);
                goto cleanup;
            }
            gradient_rhs[orbital] = response_first;
        }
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
            if (rc != AIM_OK) {
                AIM_KR_JOINT_DIAG("stage=orbital_mixed_hessian coordinate_a=%d coordinate_b=%d rc=%d\n",
                                  a, b, rc);
                goto cleanup;
            }
            fixed_hessian[(size_t)a * n_orb + (size_t)b] = value;
            fixed_hessian[(size_t)b * n_orb + (size_t)a] = value;
        }
    if (response_mode) {
        aim_kr_ci_apply(n_determinants, n_states, field_hamiltonian_re, field_hamiltonian_im,
                        ci_re, ci_im, field_hc_re, field_hc_im);
        for (int32_t tangent = 0; tangent < n_ci_tangents; ++tangent) {
            const size_t tangent_offset = (size_t)tangent * nvec;
            double rhs = 0.0;
            for (int32_t root = 0; root < n_states; ++root)
                rhs += 2.0 * weights[root] * aim_kr_ci_real_inner(
                    n_determinants, n_states, ci_tangent_re + tangent_offset,
                    ci_tangent_im + tangent_offset, root, field_hc_re, field_hc_im, root);
            gradient_rhs[n_orb + (size_t)tangent] = rhs;
        }
        rc = aim_kr_joint_newton_core(
            n_determinants, n_states, n_orbital_coordinates, n_ci_tangents, time_reversal_square,
            det_partner, det_phase_re, det_phase_im, root_time_reverse_partner,
            root_time_reverse_phase_re, root_time_reverse_phase_im, hamiltonian_re, hamiltonian_im,
            h1_re, h1_im, fixed_hessian, ci_re, ci_im, weights, ci_tangent_re, ci_tangent_im,
            degeneracy_tolerance, tolerance, trust_radius, gradient_rhs, 1,
            orbital_step_out, ci_step_re_out, ci_step_im_out, gradient_norm_out,
            predicted_reduction_out, regularization_shift_out, linear_residual_out, model_report_out);
    } else {
        rc = aim_kr_joint_newton_core(
            n_determinants, n_states, n_orbital_coordinates, n_ci_tangents, time_reversal_square,
            det_partner, det_phase_re, det_phase_im, root_time_reverse_partner,
            root_time_reverse_phase_re, root_time_reverse_phase_im, hamiltonian_re, hamiltonian_im,
            h1_re, h1_im, fixed_hessian, ci_re, ci_im, weights, ci_tangent_re, ci_tangent_im,
            degeneracy_tolerance, tolerance, trust_radius, NULL, 0,
            orbital_step_out, ci_step_re_out, ci_step_im_out, gradient_norm_out,
            predicted_reduction_out, regularization_shift_out, NULL, model_report_out);
    }
    if (rc != AIM_OK) {
        AIM_KR_JOINT_DIAG("stage=joint_newton_core rc=%d mode=%d n_det=%d n_states=%d "
                          "n_orbital=%d n_ci=%d\n", rc, response_mode, n_determinants,
                          n_states, n_orbital_coordinates, n_ci_tangents);
    }

cleanup:
    free(det_partner); free(det_phase_re); free(det_phase_im); free(hamiltonian_re); free(hamiltonian_im);
    free(root_vec_re); free(root_vec_im); free(gamma1_by_state_re); free(gamma1_by_state_im);
    free(gamma2_by_state_re); free(gamma2_by_state_im); free(gamma1_re); free(gamma1_im);
    free(gamma2_re); free(gamma2_im); free(h1_re); free(h1_im); free(fixed_hessian);
    free(dh_re); free(dh_im); free(dg_re); free(dg_im);
    free(field_hamiltonian_re); free(field_hamiltonian_im); free(field_hc_re); free(field_hc_im);
    free(gradient_rhs); free(det_group_re); free(det_group_im); free(root_group_re); free(root_group_im);
    return rc;
}

int32_t aim_gasscf_kr_joint_step_from_operator(
    int32_t n_spinors, int32_t n_determinants, int32_t n_states,
    int32_t n_orbital_coordinates, int32_t n_ci_tangents,
    const int32_t *spinor_time_reverse_partner, const double *spinor_time_reverse_phase_re,
    const double *spinor_time_reverse_phase_im, const uint64_t *determinants,
    const double *h_re, const double *h_im, const double *g_re, const double *g_im,
    const double *orbital_basis_re, const double *orbital_basis_im,
    const int32_t *root_time_reverse_partner, const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im, const double *ci_re, const double *ci_im,
    const double *weights, const double *ci_tangent_re, const double *ci_tangent_im,
    double degeneracy_tolerance, double tolerance, double trust_radius,
    double *orbital_step_out, double *ci_step_re_out, double *ci_step_im_out,
    double *gradient_norm_out, double *predicted_reduction_out, double *regularization_shift_out,
    aim_gasscf_kr_model_report *model_report_out)
{
    return aim_kr_joint_operator_core(
        n_spinors, n_determinants, n_states, n_orbital_coordinates, n_ci_tangents,
        spinor_time_reverse_partner, spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
        determinants, h_re, h_im, g_re, g_im, NULL, NULL, NULL, NULL,
        orbital_basis_re, orbital_basis_im, root_time_reverse_partner,
        root_time_reverse_phase_re, root_time_reverse_phase_im, ci_re, ci_im, weights,
        ci_tangent_re, ci_tangent_im, degeneracy_tolerance, tolerance, trust_radius,
        NULL, 0, orbital_step_out, ci_step_re_out, ci_step_im_out, gradient_norm_out,
        predicted_reduction_out, regularization_shift_out, NULL, model_report_out);
}

int32_t aim_gasscf_kr_joint_response_from_operator(
    int32_t n_spinors, int32_t n_determinants, int32_t n_states,
    int32_t n_orbital_coordinates, int32_t n_ci_tangents,
    const int32_t *spinor_time_reverse_partner, const double *spinor_time_reverse_phase_re,
    const double *spinor_time_reverse_phase_im, const uint64_t *determinants,
    const double *h_re, const double *h_im, const double *g_re, const double *g_im,
    const double *perturbation_h_re, const double *perturbation_h_im,
    const double *perturbation_g_re, const double *perturbation_g_im,
    const double *orbital_basis_re, const double *orbital_basis_im,
    const int32_t *root_time_reverse_partner, const double *root_time_reverse_phase_re,
    const double *root_time_reverse_phase_im, const double *ci_re, const double *ci_im,
    const double *weights, const double *ci_tangent_re, const double *ci_tangent_im,
    const aim_gasscf_kr_group_action *group, double degeneracy_tolerance, double tolerance,
    double *orbital_response_out, double *ci_response_re_out, double *ci_response_im_out,
    double *rhs_norm_out, double *linear_residual_out)
{
    if (!rhs_norm_out || !linear_residual_out) return AIM_ERR_ARG;
    double predicted = 0.0, shift = 0.0;
    return aim_kr_joint_operator_core(
        n_spinors, n_determinants, n_states, n_orbital_coordinates, n_ci_tangents,
        spinor_time_reverse_partner, spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
        determinants, h_re, h_im, g_re, g_im,
        perturbation_h_re, perturbation_h_im, perturbation_g_re, perturbation_g_im,
        orbital_basis_re, orbital_basis_im, root_time_reverse_partner,
        root_time_reverse_phase_re, root_time_reverse_phase_im, ci_re, ci_im, weights,
        ci_tangent_re, ci_tangent_im, degeneracy_tolerance, tolerance, 1.0, group, 1,
        orbital_response_out, ci_response_re_out, ci_response_im_out, rhs_norm_out,
        &predicted, &shift, linear_residual_out, NULL);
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

/* The two time-reversal-even combinations of a unit vector v and its image Tv when T^2 = +1: v + Tv (which = 0) and
 * -i (v - Tv) (which = 1). Their squared norms sum to four, so one of them is a vector (norm of at least sqrt(2)). The other is a
 * vector only when v is not an eigenvector of T: for an eigenvector, Tv = exp(i theta) v, and it is the cancellation residue of
 * v with its own image, whose size is the error of v. The error of an eigenvector of a cluster of levels 1e-6 apart is 5e-9
 * (the dense solver's residual is 1e-15, but its direction within the cluster is not), and a tolerance of 1e-9 on the norm
 * takes that residue for a vector: normalised, it is an arbitrary mixture of the cluster, and the root it makes has a residual
 * of the splitting (1.5e-6 for the H4(2+) split-GAS fixture of c_kr_gasscf_pair_reference, at two BLAS threads and not at one
 * or eight). A combination is a vector when its norm is at least AIM_KR_CI_COMBINATION_FLOOR; the residue of a cluster is a
 * million times below it. */
#define AIM_KR_CI_COMBINATION_FLOOR 0.1

static void aim_kr_ci_even_combination(
    int32_t dimension, const double *candidate_re, const double *candidate_im,
    const double *reverse_re, const double *reverse_im, int32_t which,
    double *out_re, double *out_im)
{
    for (int32_t row = 0; row < dimension; ++row) {
        if (which == 0) {
            out_re[row] = candidate_re[row] + reverse_re[row];
            out_im[row] = candidate_im[row] + reverse_im[row];
        } else {
            out_re[row] = -candidate_im[row] + reverse_im[row];
            out_im[row] = candidate_re[row] - reverse_re[row];
        }
    }
}

static double aim_kr_ci_even_combination_norm(
    int32_t dimension, const double *candidate_re, const double *candidate_im,
    const double *reverse_re, const double *reverse_im, int32_t which)
{
    double sum = 0.0;
    for (int32_t row = 0; row < dimension; ++row) {
        const double re = which == 0 ? candidate_re[row] + reverse_re[row] : -candidate_im[row] + reverse_im[row];
        const double im = which == 0 ? candidate_im[row] + reverse_im[row] : candidate_re[row] - reverse_re[row];
        sum += re * re + im * im;
    }
    return sqrt(sum);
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

int32_t aim_gasscf_kr_ci_lowest_bundle(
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
    double *root_phase_im_out,
    double *root_energy_out,
    double *root_residual_norm_out,
    double *cutoff_gap_out)
{
    if (dimension < 1 || n_states < 1 || n_states > dimension ||
        (time_reversal_square != 1 && time_reversal_square != -1) || !det_partner || !det_phase_re ||
        !det_phase_im || !hamiltonian_re || !hamiltonian_im || !weights || !ci_re_out || !ci_im_out ||
        !root_partner_out || !root_phase_re_out || !root_phase_im_out ||
        (time_reversal_square == -1 && (n_states & 1) != 0)) return AIM_ERR_ARG;
    if (cutoff_gap_out) *cutoff_gap_out = NAN;
    if (root_energy_out)
        for (int32_t root = 0; root < n_states; ++root) root_energy_out[root] = NAN;
    if (root_residual_norm_out)
        for (int32_t root = 0; root < n_states; ++root) root_residual_norm_out[root] = NAN;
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
        if (cutoff_gap_out && dimension > n_states)
            *cutoff_gap_out = eigenvalues[n_states] - eigenvalues[n_states - 1];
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
                if (selected + 1 >= n_states || weights[selected] != weights[selected + 1]) {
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
                /* v + Tv first, unless it is the cancellation residue of an eigenvector of T with its own image */
                const double sum_norm = aim_kr_ci_even_combination_norm(
                    dimension, candidate_re, candidate_im, reverse_re, reverse_im, 0);
                const double difference_norm = aim_kr_ci_even_combination_norm(
                    dimension, candidate_re, candidate_im, reverse_re, reverse_im, 1);
                const int32_t first_combination = sum_norm >= AIM_KR_CI_COMBINATION_FLOOR ? 0 : 1;
                const double second_norm = first_combination == 0 ? difference_norm : sum_norm;
                aim_kr_ci_even_combination(dimension, candidate_re, candidate_im, reverse_re, reverse_im,
                                           first_combination, alternate_re, alternate_im);
                int32_t even_rc = aim_kr_ci_orthogonalize_vector(
                    dimension, n_states, ci_re_out, ci_im_out, selected, NULL, NULL,
                    alternate_re, alternate_im, tolerance);
                if (even_rc != AIM_OK && even_rc != AIM_ERR_CONVERGE) { rc = even_rc; break; }
                if (even_rc == AIM_ERR_CONVERGE && second_norm >= AIM_KR_CI_COMBINATION_FLOOR) {
                    aim_kr_ci_even_combination(dimension, candidate_re, candidate_im, reverse_re, reverse_im,
                                               1 - first_combination, alternate_re, alternate_im);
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
                    if (!isfinite(rr) || !isfinite(ri) ||
                        fabs(ri) > 100.0 * tolerance * fmax(1.0, fabs(rr))) {
                        rc = AIM_ERR_PRECISION;
                        break;
                    }
                    root_energy[root] = rr;
                    if (root_energy_out) root_energy_out[root] = rr;
                    if (root_residual_norm_out) {
                        double residual2 = 0.0;
                        for (int32_t row = 0; row < dimension; ++row) {
                            const size_t ix = (size_t)row * nr + (size_t)root;
                            const double dr = hc_re[ix] - rr * ci_re_out[ix];
                            const double di = hc_im[ix] - rr * ci_im_out[ix];
                            residual2 += dr * dr + di * di;
                        }
                        root_residual_norm_out[root] = sqrt(residual2);
                    }
                }
                for (int32_t i = 0; i < n_states && rc == AIM_OK; ++i)
                    for (int32_t j = i + 1; j < n_states; ++j)
                        if (aim_kr_ci_degenerate(root_energy[i], root_energy[j], degeneracy_tolerance) &&
                            weights[i] != weights[j]) {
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

static int32_t aim_kr_corepresentation_state_count(
    int32_t real_dimension, int32_t schur_dimension, int32_t time_reversal_square, int32_t *count_out)
{
    if (!count_out || real_dimension < 1 || real_dimension > 32 ||
        (schur_dimension != 1 && schur_dimension != 2 && schur_dimension != 4) ||
        (time_reversal_square != 1 && time_reversal_square != -1)) return AIM_ERR_ARG;
    int32_t count = real_dimension;
    if (schur_dimension == 1 && time_reversal_square == -1) {
        if (real_dimension > INT32_MAX / 2) return AIM_ERR_RANGE;
        count = 2 * real_dimension;
    } else if (schur_dimension == 4 && time_reversal_square == -1) {
        if ((real_dimension & 1) != 0) return AIM_ERR_UNSUPPORTED;
        count = real_dimension / 2;
    }
    if (count < 1 || (time_reversal_square == -1 && (count & 1) != 0)) return AIM_ERR_UNSUPPORTED;
    *count_out = count;
    return AIM_OK;
}

/* Select one complete T-compatible corepresentation bundle from the exact
 * central-isotypic determinant space. A root block is accepted only when its
 * energy cluster has exactly the advertised corepresentation dimension;
 * accidental multiple-copy degeneracies are refused because an ordinal alone
 * cannot pick a gauge-independent copy inside them. */
int32_t aim_gasscf_kr_ci_corepresentation_bundle(
    int32_t n_determinants, int32_t n_total_states, int32_t first_state, int32_t state_count,
    int64_t multiplet_ordinal, int32_t time_reversal_square,
    const aim_sym_rep *rep, int32_t irrep, const aim_gasscf_kr_group_action *group,
    const double *det_action_re, const double *det_action_im,
    const int32_t *det_partner, const double *det_phase_re, const double *det_phase_im,
    const double *hamiltonian_re, const double *hamiltonian_im,
    double tolerance, double degeneracy_tolerance,
    double *ci_re_out, double *ci_im_out, int32_t *root_partner_out,
    double *root_phase_re_out, double *root_phase_im_out,
    double *root_energy_out, double *root_residual_norm_out, double *cutoff_gap_out)
{
    if (n_determinants < 1 || n_determinants > 128 || n_total_states < 1 ||
        first_state < 0 || state_count < 1 || state_count > n_total_states - first_state ||
        multiplet_ordinal < 0 || (time_reversal_square != 1 && time_reversal_square != -1) ||
        (time_reversal_square == -1 && (state_count & 1) != 0) || !rep || !group ||
        group->n_elements != aim_sym_rep_n_ops(rep) || !group->product || !det_action_re || !det_action_im ||
        !det_partner || !det_phase_re || !det_phase_im || !hamiltonian_re || !hamiltonian_im ||
        !ci_re_out || !ci_im_out || !root_partner_out || !root_phase_re_out || !root_phase_im_out ||
        !isfinite(tolerance) || !(tolerance > 0.0) ||
        !isfinite(degeneracy_tolerance) || !(degeneracy_tolerance > 0.0)) return AIM_ERR_ARG;
    const int32_t real_dimension = aim_sym_rep_irrep_dim(rep, irrep);
    const int32_t schur_dimension = aim_sym_rep_irrep_schur_dim(rep, irrep);
    int32_t expected_count = 0;
    int32_t rc = aim_kr_corepresentation_state_count(real_dimension, schur_dimension,
        time_reversal_square, &expected_count);
    if (rc != AIM_OK) return rc;
    if (state_count != expected_count) return AIM_ERR_UNSUPPORTED;
    const size_t nd = (size_t)n_determinants, ng = (size_t)group->n_elements;
    if (nd > SIZE_MAX / nd / sizeof(double) || nd > SIZE_MAX / (size_t)state_count / sizeof(double))
        return AIM_ERR_RANGE;
    const size_t nd2 = nd * nd;
    const size_t bundle_count = nd * (size_t)state_count;
    double *identity_re = (double *)calloc(nd2, sizeof(double));
    double *identity_im = (double *)calloc(nd2, sizeof(double));
    double *projected_re = (double *)malloc(nd2 * sizeof(double));
    double *projected_im = (double *)malloc(nd2 * sizeof(double));
    if (!identity_re || !identity_im || !projected_re || !projected_im) {
        free(identity_re); free(identity_im); free(projected_re); free(projected_im);
        return AIM_ERR_NOMEM;
    }
    for (int32_t vector = 0; vector < n_determinants; ++vector)
        identity_re[(size_t)vector * nd + (size_t)vector] = 1.0;
    int32_t projector_rank = 0;
    double projector_defect = INFINITY;
    rc = aim_gasscf_kr_group_irrep_projector_apply(
        rep, irrep, n_determinants, group->product, det_action_re, det_action_im,
        time_reversal_square, det_partner, det_phase_re, det_phase_im, n_determinants,
        identity_re, identity_im, projected_re, projected_im,
        &projector_rank, tolerance, &projector_defect);
    free(identity_re); free(identity_im);
    identity_re = NULL; identity_im = NULL;
    if (rc != AIM_OK) { free(projected_re); free(projected_im); return rc; }
    if (projector_rank < state_count) {
        free(projected_re); free(projected_im);
        return AIM_ERR_UNSUPPORTED;
    }
    if (projector_rank > n_determinants || (projector_rank % state_count) != 0 ||
        !isfinite(projector_defect)) {
        free(projected_re); free(projected_im);
        return AIM_ERR_PRECISION;
    }
    if ((size_t)projector_rank > SIZE_MAX / nd / sizeof(double) ||
        (size_t)projector_rank > SIZE_MAX / (size_t)projector_rank / sizeof(double)) {
        free(projected_re); free(projected_im);
        return AIM_ERR_RANGE;
    }
    const size_t basis_count = nd * (size_t)projector_rank;
    const size_t reduced_count = (size_t)projector_rank * (size_t)projector_rank;
    double *basis_re = (double *)calloc(basis_count, sizeof(double));
    double *basis_im = (double *)calloc(basis_count, sizeof(double));
    double *candidate_re = (double *)malloc(nd * sizeof(double));
    double *candidate_im = (double *)malloc(nd * sizeof(double));
    double *reverse_re = (double *)malloc(nd * sizeof(double));
    double *reverse_im = (double *)malloc(nd * sizeof(double));
    double *alternate_re = (double *)malloc(nd * sizeof(double));
    double *alternate_im = (double *)malloc(nd * sizeof(double));
    double *reduced_re = (double *)calloc(reduced_count, sizeof(double));
    double *reduced_im = (double *)calloc(reduced_count, sizeof(double));
    double *eigenvalues = (double *)malloc((size_t)projector_rank * sizeof(double));
    double *eigen_re = (double *)malloc(reduced_count * sizeof(double));
    double *eigen_im = (double *)malloc(reduced_count * sizeof(double));
    double *cluster_re = (double *)calloc(bundle_count, sizeof(double));
    double *cluster_im = (double *)calloc(bundle_count, sizeof(double));
    double *bundle_re = (double *)calloc(bundle_count, sizeof(double));
    double *bundle_im = (double *)calloc(bundle_count, sizeof(double));
    if (!basis_re || !basis_im || !candidate_re || !candidate_im || !reverse_re || !reverse_im ||
        !alternate_re || !alternate_im || !reduced_re || !reduced_im || !eigenvalues || !eigen_re ||
        !eigen_im || !cluster_re || !cluster_im || !bundle_re || !bundle_im) {
        rc = AIM_ERR_NOMEM;
        goto corep_cleanup;
    }
    int32_t basis_rank = 0;
    for (int32_t column = 0; column < n_determinants && basis_rank < projector_rank && rc == AIM_OK; ++column) {
        for (int32_t row = 0; row < n_determinants; ++row) {
            candidate_re[row] = projected_re[(size_t)column * nd + (size_t)row];
            candidate_im[row] = projected_im[(size_t)column * nd + (size_t)row];
        }
        rc = aim_kr_ci_orthogonalize_vector(n_determinants, projector_rank, basis_re, basis_im,
            basis_rank, NULL, NULL, candidate_re, candidate_im, tolerance);
        if (rc == AIM_ERR_CONVERGE) { rc = AIM_OK; continue; }
        if (rc != AIM_OK) break;
        for (int32_t row = 0; row < n_determinants; ++row) {
            const size_t ix = (size_t)row * (size_t)projector_rank + (size_t)basis_rank;
            basis_re[ix] = candidate_re[row];
            basis_im[ix] = candidate_im[row];
        }
        ++basis_rank;
    }
    free(projected_re); free(projected_im);
    projected_re = NULL; projected_im = NULL;
    if (rc == AIM_OK && basis_rank != projector_rank) rc = AIM_ERR_PRECISION;
    for (int32_t row = 0; row < projector_rank && rc == AIM_OK; ++row)
        for (int32_t col = 0; col < projector_rank; ++col) {
            double rr = 0.0, ri = 0.0;
            for (int32_t p = 0; p < n_determinants; ++p) {
                double hr = 0.0, hi = 0.0;
                for (int32_t q = 0; q < n_determinants; ++q) {
                    const size_t hix = (size_t)p * nd + (size_t)q;
                    const size_t bix = (size_t)q * (size_t)projector_rank + (size_t)col;
                    aim_kr_zadd_product(hamiltonian_re[hix], hamiltonian_im[hix],
                        basis_re[bix], basis_im[bix], &hr, &hi);
                }
                const size_t aix = (size_t)p * (size_t)projector_rank + (size_t)row;
                rr += basis_re[aix] * hr + basis_im[aix] * hi;
                ri += basis_re[aix] * hi - basis_im[aix] * hr;
            }
            reduced_re[(size_t)row * (size_t)projector_rank + (size_t)col] = rr;
            reduced_im[(size_t)row * (size_t)projector_rank + (size_t)col] = ri;
        }
    if (rc == AIM_OK) rc = aim_hermitian_eig(projector_rank, reduced_re, reduced_im,
        eigenvalues, eigen_re, eigen_im);
    int32_t cluster_begin = -1, cluster_end = -1;
    int64_t isolated_bundle = 0;
    for (int32_t begin = 0; begin < projector_rank && rc == AIM_OK;) {
        int32_t end = begin + 1;
        while (end < projector_rank && aim_kr_ci_degenerate(eigenvalues[begin], eigenvalues[end],
                                                              degeneracy_tolerance)) ++end;
        const int32_t cluster_size = end - begin;
        if (cluster_size % state_count != 0) { rc = AIM_ERR_PRECISION; break; }
        if (cluster_size == state_count) {
            if (isolated_bundle == multiplet_ordinal) { cluster_begin = begin; cluster_end = end; break; }
            ++isolated_bundle;
        }
        begin = end;
    }
    if (rc == AIM_OK && cluster_begin < 0) rc = AIM_ERR_RANGE;
    if (rc == AIM_OK) {
        for (int32_t row = 0; row < n_determinants; ++row)
            for (int32_t root = 0; root < state_count; ++root) {
                double rr = 0.0, ri = 0.0;
                const int32_t eigen = cluster_begin + root;
                for (int32_t coordinate = 0; coordinate < projector_rank; ++coordinate) {
                    const size_t bix = (size_t)row * (size_t)projector_rank + (size_t)coordinate;
                    const size_t eix = (size_t)coordinate * (size_t)projector_rank + (size_t)eigen;
                    aim_kr_zadd_product(basis_re[bix], basis_im[bix], eigen_re[eix], eigen_im[eix], &rr, &ri);
                }
                const size_t ix = (size_t)row * (size_t)state_count + (size_t)root;
                cluster_re[ix] = rr;
                cluster_im[ix] = ri;
            }
    }
    int32_t selected = 0;
    for (int32_t determinant = 0; determinant < n_determinants && selected < state_count && rc == AIM_OK; ++determinant) {
        /* Project a deterministic determinant basis vector into the selected
         * energy cluster, then choose a T-adapted basis inside that exact
         * degenerate eigenspace. */
        for (int32_t row = 0; row < n_determinants; ++row) {
            double rr = 0.0, ri = 0.0;
            for (int32_t root = 0; root < state_count; ++root) {
                const size_t left = (size_t)row * (size_t)state_count + (size_t)root;
                const size_t right = (size_t)determinant * (size_t)state_count + (size_t)root;
                aim_kr_zadd_product(cluster_re[left], cluster_im[left], cluster_re[right],
                    -cluster_im[right], &rr, &ri);
            }
            candidate_re[row] = rr;
            candidate_im[row] = ri;
        }
        rc = aim_kr_ci_orthogonalize_vector(n_determinants, state_count, bundle_re, bundle_im,
            selected, NULL, NULL, candidate_re, candidate_im, tolerance);
        if (rc == AIM_ERR_CONVERGE) { rc = AIM_OK; continue; }
        if (rc != AIM_OK) break;
        aim_kr_ci_vector_time_reverse(n_determinants, det_partner, det_phase_re, det_phase_im,
            candidate_re, candidate_im, reverse_re, reverse_im);
        if (time_reversal_square == -1) {
            rc = aim_kr_ci_orthogonalize_vector(n_determinants, state_count, bundle_re, bundle_im,
                selected, candidate_re, candidate_im, reverse_re, reverse_im, tolerance);
            if (rc == AIM_ERR_CONVERGE) { rc = AIM_OK; continue; }
            if (rc != AIM_OK) break;
            if (selected + 1 >= state_count) { rc = AIM_ERR_PRECISION; break; }
            for (int32_t row = 0; row < n_determinants; ++row) {
                const size_t a = (size_t)row * (size_t)state_count + (size_t)selected;
                bundle_re[a] = candidate_re[row];
                bundle_im[a] = candidate_im[row];
                bundle_re[a + 1u] = reverse_re[row];
                bundle_im[a + 1u] = reverse_im[row];
            }
            root_partner_out[first_state + selected] = first_state + selected + 1;
            root_partner_out[first_state + selected + 1] = first_state + selected;
            root_phase_re_out[first_state + selected] = 1.0;
            root_phase_im_out[first_state + selected] = 0.0;
            root_phase_re_out[first_state + selected + 1] = -1.0;
            root_phase_im_out[first_state + selected + 1] = 0.0;
            selected += 2;
        } else {
            const double sum_norm = aim_kr_ci_even_combination_norm(
                n_determinants, candidate_re, candidate_im, reverse_re, reverse_im, 0);
            const double difference_norm = aim_kr_ci_even_combination_norm(
                n_determinants, candidate_re, candidate_im, reverse_re, reverse_im, 1);
            const int32_t first_combination = sum_norm >= AIM_KR_CI_COMBINATION_FLOOR ? 0 : 1;
            const double second_norm = first_combination == 0 ? difference_norm : sum_norm;
            aim_kr_ci_even_combination(n_determinants, candidate_re, candidate_im, reverse_re, reverse_im,
                                       first_combination, alternate_re, alternate_im);
            int32_t real_rc = aim_kr_ci_orthogonalize_vector(n_determinants, state_count,
                bundle_re, bundle_im, selected, NULL, NULL, alternate_re, alternate_im, tolerance);
            if (real_rc == AIM_ERR_CONVERGE && second_norm >= AIM_KR_CI_COMBINATION_FLOOR) {
                aim_kr_ci_even_combination(n_determinants, candidate_re, candidate_im, reverse_re, reverse_im,
                                           1 - first_combination, alternate_re, alternate_im);
                real_rc = aim_kr_ci_orthogonalize_vector(n_determinants, state_count,
                    bundle_re, bundle_im, selected, NULL, NULL, alternate_re, alternate_im, tolerance);
            }
            if (real_rc == AIM_ERR_CONVERGE) continue;
            if (real_rc != AIM_OK) { rc = real_rc; break; }
            for (int32_t row = 0; row < n_determinants; ++row) {
                const size_t ix = (size_t)row * (size_t)state_count + (size_t)selected;
                bundle_re[ix] = alternate_re[row];
                bundle_im[ix] = alternate_im[row];
            }
            root_partner_out[first_state + selected] = first_state + selected;
            root_phase_re_out[first_state + selected] = 1.0;
            root_phase_im_out[first_state + selected] = 0.0;
            ++selected;
        }
    }
    if (rc == AIM_OK && selected != state_count) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK && aim_kr_ci_time_reverse_defect(
        n_determinants, state_count, bundle_re, bundle_im, det_partner, det_phase_re, det_phase_im,
        root_partner_out + first_state, root_phase_re_out + first_state,
        root_phase_im_out + first_state) > 20.0 * tolerance) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) {
        const double work = (double)ng * (double)n_determinants * (double)n_determinants *
                            (double)state_count * (double)state_count;
        if (work > 100000000.0 || (size_t)state_count > SIZE_MAX / (size_t)state_count / sizeof(double) ||
            nd > SIZE_MAX / (size_t)state_count / sizeof(double)) {
            rc = work > 100000000.0 ? AIM_ERR_UNSUPPORTED : AIM_ERR_RANGE;
        } else {
            const size_t m = (size_t)state_count;
            const size_t action_count = m * m;
            const size_t bundle_vector_count = nd * m;
            double *root_action_re = (double *)malloc(action_count * sizeof(double));
            double *root_action_im = (double *)malloc(action_count * sizeof(double));
            double *group_bundle_re = (double *)malloc(bundle_vector_count * sizeof(double));
            double *group_bundle_im = (double *)malloc(bundle_vector_count * sizeof(double));
            if (!root_action_re || !root_action_im || !group_bundle_re || !group_bundle_im) {
                rc = AIM_ERR_NOMEM;
            }
            double character_factor = 1.0;
            if (schur_dimension == 1 && time_reversal_square == -1) character_factor = 2.0;
            if (schur_dimension == 4 && time_reversal_square == -1) character_factor = 0.5;
            const double action_tolerance = tolerance * (double)(n_determinants + state_count + 1) * 32.0;
            for (int32_t element = 0; element < group->n_elements && rc == AIM_OK; ++element) {
                const double *dr = det_action_re + (size_t)element * nd * nd;
                const double *di = det_action_im + (size_t)element * nd * nd;
                for (int32_t row = 0; row < n_determinants; ++row)
                    for (int32_t root = 0; root < state_count; ++root) {
                        double rr = 0.0, ri = 0.0;
                        for (int32_t col = 0; col < n_determinants; ++col) {
                            const size_t dix = (size_t)row * nd + (size_t)col;
                            const size_t bix = (size_t)col * m + (size_t)root;
                            aim_kr_zadd_product(dr[dix], di[dix], bundle_re[bix], bundle_im[bix], &rr, &ri);
                        }
                        const size_t ix = (size_t)row * m + (size_t)root;
                        group_bundle_re[ix] = rr;
                        group_bundle_im[ix] = ri;
                    }
                for (int32_t left = 0; left < state_count; ++left)
                    for (int32_t right = 0; right < state_count; ++right) {
                        double rr = 0.0, ri = 0.0;
                        for (int32_t row = 0; row < n_determinants; ++row) {
                            const size_t bix = (size_t)row * m + (size_t)left;
                            const size_t gix = (size_t)row * m + (size_t)right;
                            aim_kr_zadd_product(bundle_re[bix], -bundle_im[bix],
                                group_bundle_re[gix], group_bundle_im[gix], &rr, &ri);
                        }
                        const size_t ix = (size_t)left * m + (size_t)right;
                        root_action_re[ix] = rr;
                        root_action_im[ix] = ri;
                    }
                double character = NAN;
                if (aim_sym_rep_character(rep, irrep, element, &character) != AIM_OK || !isfinite(character)) {
                    rc = AIM_ERR_PRECISION;
                    break;
                }
                double trace_re = 0.0, trace_im = 0.0;
                for (int32_t root = 0; root < state_count; ++root) {
                    const size_t ix = (size_t)root * m + (size_t)root;
                    trace_re += root_action_re[ix];
                    trace_im += root_action_im[ix];
                }
                const double trace_defect = hypot(trace_re - character_factor * character, trace_im);
                if (!isfinite(trace_defect) || trace_defect > action_tolerance) {
                    rc = AIM_ERR_PRECISION;
                    break;
                }
                for (int32_t left = 0; left < state_count && rc == AIM_OK; ++left)
                    for (int32_t right = 0; right < state_count; ++right) {
                        double ur = 0.0, ui = 0.0;
                        for (int32_t k = 0; k < state_count; ++k)
                            aim_kr_zadd_product(root_action_re[(size_t)k * m + (size_t)left],
                                -root_action_im[(size_t)k * m + (size_t)left],
                                root_action_re[(size_t)k * m + (size_t)right],
                                root_action_im[(size_t)k * m + (size_t)right], &ur, &ui);
                        const double unitary_defect = hypot(ur - (left == right ? 1.0 : 0.0), ui);
                        if (!isfinite(unitary_defect) || unitary_defect > action_tolerance) {
                            rc = AIM_ERR_PRECISION;
                            break;
                        }
                    }
                for (int32_t row = 0; row < n_determinants && rc == AIM_OK; ++row)
                    for (int32_t root = 0; root < state_count; ++root) {
                        double rr = group_bundle_re[(size_t)row * m + (size_t)root];
                        double ri = group_bundle_im[(size_t)row * m + (size_t)root];
                        for (int32_t k = 0; k < state_count; ++k) {
                            const size_t bix = (size_t)row * m + (size_t)k;
                            const size_t rix = (size_t)k * m + (size_t)root;
                            rr -= bundle_re[bix] * root_action_re[rix] - bundle_im[bix] * root_action_im[rix];
                            ri -= bundle_re[bix] * root_action_im[rix] + bundle_im[bix] * root_action_re[rix];
                        }
                        if (!isfinite(rr) || !isfinite(ri) || hypot(rr, ri) > action_tolerance) {
                            rc = AIM_ERR_PRECISION;
                            break;
                        }
                    }
            }
            free(root_action_re); free(root_action_im); free(group_bundle_re); free(group_bundle_im);
        }
    }
    if (rc == AIM_OK) {
        for (int32_t member = 0; member < state_count; ++member) {
            double energy = 0.0, energy_im = 0.0, residual2 = 0.0;
            for (int32_t row = 0; row < n_determinants; ++row) {
                double hr = 0.0, hi = 0.0;
                for (int32_t col = 0; col < n_determinants; ++col) {
                    const size_t hix = (size_t)row * nd + (size_t)col;
                    const size_t cix = (size_t)col * (size_t)state_count + (size_t)member;
                    aim_kr_zadd_product(hamiltonian_re[hix], hamiltonian_im[hix],
                        bundle_re[cix], bundle_im[cix], &hr, &hi);
                }
                const size_t cix = (size_t)row * (size_t)state_count + (size_t)member;
                energy += bundle_re[cix] * hr + bundle_im[cix] * hi;
                energy_im += bundle_re[cix] * hi - bundle_im[cix] * hr;
                const double dr = hr - eigenvalues[cluster_begin] * bundle_re[cix];
                const double di = hi - eigenvalues[cluster_begin] * bundle_im[cix];
                residual2 += dr * dr + di * di;
            }
            if (!isfinite(energy) || !isfinite(energy_im) ||
                fabs(energy_im) > 100.0 * tolerance * fmax(1.0, fabs(energy)) ||
                fabs(energy - eigenvalues[cluster_begin]) >
                    20.0 * degeneracy_tolerance * fmax(1.0, fabs(eigenvalues[cluster_begin]))) {
                rc = AIM_ERR_PRECISION;
                break;
            }
            if (root_energy_out) root_energy_out[first_state + member] = energy;
            if (root_residual_norm_out) root_residual_norm_out[first_state + member] = sqrt(residual2);
            for (int32_t row = 0; row < n_determinants; ++row) {
                const size_t source = (size_t)row * (size_t)state_count + (size_t)member;
                const size_t target = (size_t)row * (size_t)n_total_states + (size_t)(first_state + member);
                ci_re_out[target] = bundle_re[source];
                ci_im_out[target] = bundle_im[source];
            }
        }
        if (cutoff_gap_out) {
            if (cluster_end < projector_rank)
                *cutoff_gap_out = eigenvalues[cluster_end] - eigenvalues[cluster_end - 1];
            else *cutoff_gap_out = NAN;
        }
    }
corep_cleanup:
    free(identity_re); free(identity_im); free(projected_re); free(projected_im);
    free(basis_re); free(basis_im); free(candidate_re); free(candidate_im); free(reverse_re); free(reverse_im);
    free(alternate_re); free(alternate_im); free(reduced_re); free(reduced_im); free(eigenvalues);
    free(eigen_re); free(eigen_im); free(cluster_re); free(cluster_im); free(bundle_re); free(bundle_im);
    (void)ng;
    return rc;
}

int32_t aim_gasscf_kr_ci_bundle_gauge_check(
    int32_t dimension,
    int32_t n_states,
    const double *weights,
    const double *reference_ci_re,
    const double *reference_ci_im,
    const double *candidate_ci_re,
    const double *candidate_ci_im,
    double tolerance,
    double *weighted_projector_defect_out,
    double *cross_weight_overlap_norm_out)
{
    if (dimension < 1 || n_states < 1 || n_states > dimension || !weights || !reference_ci_re ||
        !reference_ci_im || !candidate_ci_re || !candidate_ci_im ||
        !isfinite(tolerance) || !(tolerance > 0.0) || !weighted_projector_defect_out ||
        !cross_weight_overlap_norm_out || weighted_projector_defect_out == cross_weight_overlap_norm_out ||
        (size_t)dimension > SIZE_MAX / (size_t)n_states / sizeof(double))
        return AIM_ERR_ARG;
    const size_t nd = (size_t)dimension, nr = (size_t)n_states, nvec = nd * nr;
    if (!aim_kr_complex_arrays_finite(nvec, reference_ci_re, reference_ci_im) ||
        !aim_kr_complex_arrays_finite(nvec, candidate_ci_re, candidate_ci_im)) return AIM_ERR_ARG;
    for (int32_t root = 0; root < n_states; ++root)
        if (!isfinite(weights[root]) || weights[root] < 0.0) return AIM_ERR_ARG;
    double projector_difference2 = 0.0, projector_reference2 = 0.0;
    double cross_weight_overlap2 = 0.0;
    for (int32_t left = 0; left < dimension; ++left)
        for (int32_t right = 0; right < dimension; ++right) {
            double reference_re = 0.0, reference_im = 0.0;
            double candidate_re = 0.0, candidate_im = 0.0;
            for (int32_t root = 0; root < n_states; ++root) {
                const size_t li = (size_t)left * nr + (size_t)root;
                const size_t ri = (size_t)right * nr + (size_t)root;
                reference_re += weights[root] * (reference_ci_re[li] * reference_ci_re[ri] +
                                                   reference_ci_im[li] * reference_ci_im[ri]);
                reference_im += weights[root] * (reference_ci_im[li] * reference_ci_re[ri] -
                                                   reference_ci_re[li] * reference_ci_im[ri]);
                candidate_re += weights[root] * (candidate_ci_re[li] * candidate_ci_re[ri] +
                                                   candidate_ci_im[li] * candidate_ci_im[ri]);
                candidate_im += weights[root] * (candidate_ci_im[li] * candidate_ci_re[ri] -
                                                   candidate_ci_re[li] * candidate_ci_im[ri]);
            }
            const double dr = reference_re - candidate_re, di = reference_im - candidate_im;
            projector_difference2 += dr * dr + di * di;
            projector_reference2 += reference_re * reference_re + reference_im * reference_im;
        }
    for (int32_t reference_root = 0; reference_root < n_states; ++reference_root)
        for (int32_t candidate_root = 0; candidate_root < n_states; ++candidate_root) {
            if (weights[reference_root] == weights[candidate_root]) continue;
            double overlap_re = 0.0, overlap_im = 0.0;
            for (int32_t det = 0; det < dimension; ++det) {
                const size_t reference_ix = (size_t)det * nr + (size_t)reference_root;
                const size_t candidate_ix = (size_t)det * nr + (size_t)candidate_root;
                overlap_re += reference_ci_re[reference_ix] * candidate_ci_re[candidate_ix] +
                              reference_ci_im[reference_ix] * candidate_ci_im[candidate_ix];
                overlap_im += reference_ci_re[reference_ix] * candidate_ci_im[candidate_ix] -
                              reference_ci_im[reference_ix] * candidate_ci_re[candidate_ix];
            }
            cross_weight_overlap2 += overlap_re * overlap_re + overlap_im * overlap_im;
        }
    const double projector_defect = sqrt(projector_difference2) / fmax(1.0, sqrt(projector_reference2));
    const double cross_weight_norm = sqrt(cross_weight_overlap2);
    *weighted_projector_defect_out = projector_defect;
    *cross_weight_overlap_norm_out = cross_weight_norm;
    if (!isfinite(projector_defect) || !isfinite(cross_weight_norm) ||
        projector_defect > tolerance || cross_weight_norm > tolerance * (double)(n_states + 1))
        return AIM_ERR_UNSUPPORTED;
    return AIM_OK;
}

static double aim_kr_real_triple(
    double left_re, double left_im,
    double h_re, double h_im,
    double right_re, double right_im)
{
    const double hr = h_re * right_re - h_im * right_im;
    const double hi = h_re * right_im + h_im * right_re;
    return left_re * hr + left_im * hi;
}

static int32_t aim_kr_ci_frame_normalization_energy_bound(
    int32_t dimension,
    int32_t n_states,
    const double *hamiltonian_re,
    const double *hamiltonian_im,
    const double *ci_re,
    const double *ci_im,
    const double *weights,
    double *bound_out)
{
    if (dimension < 1 || n_states < 1 || n_states > dimension || !hamiltonian_re ||
        !hamiltonian_im || !ci_re || !ci_im || !weights || !bound_out ||
        (size_t)dimension > SIZE_MAX / (size_t)dimension / sizeof(double) ||
        (size_t)dimension > SIZE_MAX / (size_t)n_states / sizeof(double)) return AIM_ERR_ARG;
    const size_t nd = (size_t)dimension, nr = (size_t)n_states, nd2 = nd * nd, nvec = nd * nr;
    if (!aim_kr_complex_arrays_finite(nd2, hamiltonian_re, hamiltonian_im) ||
        !aim_kr_complex_arrays_finite(nvec, ci_re, ci_im)) return AIM_ERR_PRECISION;

    const double dot_count_eps = (32.0 * (double)dimension + 16.0) * DBL_EPSILON;
    if (!isfinite(dot_count_eps) || dot_count_eps >= 0.5) return AIM_ERR_PRECISION;
    const double dot_gamma = nextafter(dot_count_eps / (1.0 - dot_count_eps), INFINITY);
    double eta = 0.0, weight_l1 = 0.0, hamiltonian_l1 = 0.0;
    for (int32_t root = 0; root < n_states; ++root) {
        if (!isfinite(weights[root])) return AIM_ERR_ARG;
        weight_l1 = aim_kr_positive_upper_add(weight_l1, fabs(weights[root]));
    }
    for (size_t ix = 0u; ix < nd2; ++ix)
        hamiltonian_l1 = aim_kr_positive_upper_add(
            hamiltonian_l1,
            aim_kr_positive_upper_add(fabs(hamiltonian_re[ix]), fabs(hamiltonian_im[ix])));

    /* The max absolute row sum of the Hermitian Gram defect bounds its
     * spectral norm. Add a dot-product error estimate before using it as eta. */
    for (int32_t left = 0; left < n_states; ++left) {
        double row_sum = 0.0;
        for (int32_t right = 0; right < n_states; ++right) {
            double sum_re = 0.0, correction_re = 0.0;
            double sum_im = 0.0, correction_im = 0.0;
            double product_scale = 0.0;
            for (int32_t det = 0; det < dimension; ++det) {
                const size_t li = (size_t)det * nr + (size_t)left;
                const size_t ri = (size_t)det * nr + (size_t)right;
                const double ar = ci_re[li], ai = ci_im[li];
                const double br = ci_re[ri], bi = ci_im[ri];
                aim_kr_compensated_add(ar * br + ai * bi, &sum_re, &correction_re);
                aim_kr_compensated_add(ar * bi - ai * br, &sum_im, &correction_im);
                const double a_l1 = aim_kr_positive_upper_add(fabs(ar), fabs(ai));
                const double b_l1 = aim_kr_positive_upper_add(fabs(br), fabs(bi));
                product_scale = aim_kr_positive_upper_add(
                    product_scale, aim_kr_positive_upper_product(a_l1, b_l1));
            }
            sum_re += correction_re;
            sum_im += correction_im;
            const double target_re = left == right ? 1.0 : 0.0;
            const double entry_defect = aim_kr_positive_upper_add(
                fabs(sum_re - target_re), fabs(sum_im));
            const double dot_error = aim_kr_positive_upper_add(
                aim_kr_positive_upper_product(dot_gamma, product_scale),
                aim_kr_positive_upper_product(
                    32.0 * AIM_KR_TRUE_MIN, 1.0 + (double)dimension));
            const double residual_error = aim_kr_positive_upper_product(
                16.0 * DBL_EPSILON,
                aim_kr_positive_upper_add(aim_kr_positive_upper_add(fabs(sum_re), fabs(sum_im)), target_re));
            row_sum = aim_kr_positive_upper_add(
                row_sum, aim_kr_positive_upper_add(entry_defect,
                    aim_kr_positive_upper_add(dot_error, residual_error)));
        }
        if (row_sum > eta) eta = row_sum;
    }
    if (!isfinite(eta) || eta >= 1.0 || !isfinite(weight_l1) || !isfinite(hamiltonian_l1))
        return AIM_ERR_PRECISION;

    const double sqrt_lower = nextafter(sqrt(1.0 - eta), 0.0);
    const double denominator = nextafter(1.0 + sqrt_lower, 0.0);
    const double sqrt_upper = nextafter(sqrt(1.0 + eta), INFINITY);
    if (!(denominator > 0.0) || !isfinite(sqrt_upper)) return AIM_ERR_PRECISION;
    const double polar_distance = nextafter(eta / denominator, INFINITY);
    const double frame_factor = aim_kr_positive_upper_add(1.0, sqrt_upper);
    const double bound = aim_kr_positive_upper_product(
        aim_kr_positive_upper_product(weight_l1, hamiltonian_l1),
        aim_kr_positive_upper_product(frame_factor, polar_distance));
    if (!isfinite(bound)) return AIM_ERR_PRECISION;
    *bound_out = bound;
    return AIM_OK;
}

static int32_t aim_kr_ci_hamiltonian_build_roundoff_bound(
    int32_t n_spinors,
    int32_t n_electrons,
    int32_t n_determinants,
    int32_t n_states,
    const double *term_abs_l1,
    const double *ci_re,
    const double *ci_im,
    const double *weights,
    double *roundoff_bound_out)
{
    if (n_spinors < 2 || n_electrons < 0 || n_electrons > n_spinors ||
        n_determinants < 1 || n_states < 1 || n_states > n_determinants ||
        !term_abs_l1 || !ci_re || !ci_im || !weights || !roundoff_bound_out ||
        (size_t)n_determinants > SIZE_MAX / (size_t)n_determinants / sizeof(double))
        return AIM_ERR_ARG;
    const size_t nd = (size_t)n_determinants, nr = (size_t)n_states;
    const size_t nd2 = nd * nd, nvec = nd * nr;
    if (!aim_all_finite(term_abs_l1, nd2) || !aim_kr_complex_arrays_finite(nvec, ci_re, ci_im))
        return AIM_ERR_PRECISION;
    const double term_count = (double)n_electrons +
        2.0 * (double)n_electrons * (double)(n_electrons > 0 ? n_electrons - 1 : 0);
    const double count_eps = term_count * DBL_EPSILON;
    if (!isfinite(count_eps) || count_eps >= 0.5) return AIM_ERR_PRECISION;
    const double gamma = nextafter(count_eps / (1.0 - count_eps), INFINITY);
    double weighted_absolute_sum = 0.0, weighted_absolute_correction = 0.0;
    for (int32_t root = 0; root < n_states; ++root) {
        if (!isfinite(weights[root])) return AIM_ERR_ARG;
        const double weight_abs = fabs(weights[root]);
        for (int32_t i = 0; i < n_determinants; ++i) {
            const size_t ci = (size_t)i * nr + (size_t)root;
            const double left_l1 = aim_kr_positive_upper_add(fabs(ci_re[ci]), fabs(ci_im[ci]));
            for (int32_t j = 0; j < n_determinants; ++j) {
                const size_t cj = (size_t)j * nr + (size_t)root;
                const size_t hij = (size_t)i * nd + (size_t)j;
                const double right_l1 = aim_kr_positive_upper_add(fabs(ci_re[cj]), fabs(ci_im[cj]));
                const double term = aim_kr_positive_upper_product(
                    aim_kr_positive_upper_product(
                        aim_kr_positive_upper_product(weight_abs, left_l1), right_l1), term_abs_l1[hij]);
                if (!isfinite(term)) return AIM_ERR_PRECISION;
                aim_kr_compensated_add(term, &weighted_absolute_sum, &weighted_absolute_correction);
            }
        }
    }
    weighted_absolute_sum = aim_kr_positive_upper_add(
        weighted_absolute_sum, fabs(weighted_absolute_correction));
    const double operation_count = 1.0 + term_count * (double)nd2 * (double)nr;
    const double bound = aim_kr_positive_upper_add(
        aim_kr_positive_upper_product(gamma, weighted_absolute_sum),
        aim_kr_positive_upper_product(64.0 * AIM_KR_TRUE_MIN, operation_count));
    if (!isfinite(bound)) return AIM_ERR_PRECISION;
    *roundoff_bound_out = bound;
    return AIM_OK;
}

static int32_t aim_kr_ci_orbital_transform_roundoff_bound(
    int32_t n_spinors,
    int32_t n_electrons,
    int32_t n_determinants,
    int32_t n_states,
    const double *source_h_re,
    const double *source_h_im,
    const double *source_g_re,
    const double *source_g_im,
    const double *unitary_re,
    const double *unitary_im,
    const double *ci_re,
    const double *ci_im,
    const double *weights,
    double *roundoff_bound_out)
{
    if (n_spinors < 2 || n_electrons < 0 || n_electrons > n_spinors ||
        n_determinants < 1 || n_states < 1 || n_states > n_determinants ||
        !source_h_re || !source_h_im || !unitary_re || !unitary_im || !ci_re || !ci_im ||
        !weights || !roundoff_bound_out || ((source_g_re == NULL) != (source_g_im == NULL)))
        return AIM_ERR_ARG;
    const size_t ns = (size_t)n_spinors, nd = (size_t)n_determinants, nr = (size_t)n_states;
    if (ns > SIZE_MAX / ns / sizeof(double) || nd > SIZE_MAX / nr / sizeof(double) ||
        nd > SIZE_MAX / nd / sizeof(double)) return AIM_ERR_RANGE;
    const size_t ns2 = ns * ns, nd2 = nd * nd, nvec = nd * nr;
    if (ns2 > SIZE_MAX / ns2 / sizeof(double)) return AIM_ERR_RANGE;
    const size_t ns4 = ns2 * ns2;
    if (!aim_kr_complex_arrays_finite(ns2, source_h_re, source_h_im) ||
        !aim_kr_complex_arrays_finite(ns2, unitary_re, unitary_im) ||
        (source_g_re && !aim_kr_complex_arrays_finite(ns4, source_g_re, source_g_im)) ||
        !aim_kr_complex_arrays_finite(nvec, ci_re, ci_im)) return AIM_ERR_PRECISION;

    double max_column_l1 = 0.0, max_h_l1 = 0.0, max_g_l1 = 0.0;
    for (int32_t column = 0; column < n_spinors; ++column) {
        double column_l1 = 0.0, correction = 0.0;
        for (int32_t row = 0; row < n_spinors; ++row) {
            const size_t ix = (size_t)row * ns + (size_t)column;
            aim_kr_compensated_add(aim_kr_positive_upper_add(fabs(unitary_re[ix]), fabs(unitary_im[ix])),
                                   &column_l1, &correction);
        }
        column_l1 = aim_kr_positive_upper_add(column_l1, fabs(correction));
        if (!isfinite(column_l1)) return AIM_ERR_PRECISION;
        if (column_l1 > max_column_l1) max_column_l1 = column_l1;
    }
    for (size_t ix = 0u; ix < ns2; ++ix) {
        const double value = aim_kr_positive_upper_add(fabs(source_h_re[ix]), fabs(source_h_im[ix]));
        if (value > max_h_l1) max_h_l1 = value;
    }
    if (source_g_re)
        for (size_t ix = 0u; ix < ns4; ++ix) {
            const double value = aim_kr_positive_upper_add(fabs(source_g_re[ix]), fabs(source_g_im[ix]));
            if (value > max_g_l1) max_g_l1 = value;
        }

    /* Bound only roundoff in transforming the represented source h/g by this
     * stored finite unitary. This does not estimate error relative to the
     * original AO operator or replace the actual trial-energy check below.
     * The implemented one-body transform directly contracts n^2 terms; the
     * four sequential two-body index transforms each contract n terms. */
    const double h_count_eps = ((double)n_spinors * (double)n_spinors + 8.0) * DBL_EPSILON;
    const double g_count_eps = (4.0 * (double)n_spinors + 16.0) * DBL_EPSILON;
    if (h_count_eps >= 0.5 || g_count_eps >= 0.5) return AIM_ERR_PRECISION;
    const double h_gamma = nextafter(h_count_eps / (1.0 - h_count_eps), INFINITY);
    const double g_gamma = nextafter(g_count_eps / (1.0 - g_count_eps), INFINITY);
    const double column_l1_square = nextafter(max_column_l1 * max_column_l1, INFINITY);
    const double column_l1_fourth = nextafter(column_l1_square * column_l1_square, INFINITY);
    const double h_transform_error = nextafter(h_gamma * column_l1_square * max_h_l1, INFINITY);
    const double g_transform_error = nextafter(g_gamma * column_l1_fourth * max_g_l1, INFINITY);
    const double one_body_terms = (double)n_electrons;
    const double two_body_terms = 2.0 * (double)n_electrons *
        (double)(n_electrons > 0 ? n_electrons - 1 : 0);
    const double h_entry_error = aim_kr_positive_upper_add(
        aim_kr_positive_upper_product(one_body_terms, h_transform_error),
        aim_kr_positive_upper_product(0.25 * two_body_terms, g_transform_error));

    double weighted_ci_l1_square = 0.0, weighted_ci_correction = 0.0;
    for (int32_t root = 0; root < n_states; ++root) {
        if (!isfinite(weights[root])) return AIM_ERR_ARG;
        double ci_l1 = 0.0, ci_correction = 0.0;
        for (int32_t det = 0; det < n_determinants; ++det) {
            const size_t ix = (size_t)det * nr + (size_t)root;
            aim_kr_compensated_add(
                aim_kr_positive_upper_add(fabs(ci_re[ix]), fabs(ci_im[ix])), &ci_l1, &ci_correction);
        }
        ci_l1 = aim_kr_positive_upper_add(ci_l1, fabs(ci_correction));
        const double weighted_square = aim_kr_positive_upper_product(
            aim_kr_positive_upper_product(fabs(weights[root]), ci_l1), ci_l1);
        if (!isfinite(weighted_square)) return AIM_ERR_PRECISION;
        aim_kr_compensated_add(weighted_square, &weighted_ci_l1_square, &weighted_ci_correction);
    }
    weighted_ci_l1_square = aim_kr_positive_upper_add(
        weighted_ci_l1_square, fabs(weighted_ci_correction));
    const double bound = aim_kr_positive_upper_add(
        aim_kr_positive_upper_product(h_entry_error, weighted_ci_l1_square),
        aim_kr_positive_upper_product(64.0 * AIM_KR_TRUE_MIN, 1.0 + (double)nd2 * (double)nr));
    if (!isfinite(bound)) return AIM_ERR_PRECISION;
    *roundoff_bound_out = bound;
    return AIM_OK;
}

int32_t aim_gasscf_kr_ci_energy_change(
    int32_t dimension,
    int32_t n_states,
    const double *hamiltonian_base_re,
    const double *hamiltonian_base_im,
    const double *hamiltonian_trial_re,
    const double *hamiltonian_trial_im,
    const double *ci_base_re,
    const double *ci_base_im,
    const double *ci_trial_re,
    const double *ci_trial_im,
    const double *weights,
    double *delta_energy_out,
    double *roundoff_bound_out)
{
    if (dimension < 1 || n_states < 1 || n_states > dimension ||
        !hamiltonian_base_re || !hamiltonian_base_im || !hamiltonian_trial_re || !hamiltonian_trial_im ||
        !ci_base_re || !ci_base_im || !ci_trial_re || !ci_trial_im || !weights ||
        !delta_energy_out || !roundoff_bound_out || delta_energy_out == roundoff_bound_out)
        return AIM_ERR_ARG;
    const size_t nd = (size_t)dimension, nr = (size_t)n_states;
    if (nd > SIZE_MAX / nd || nd * nd > SIZE_MAX / nr / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nd2 = nd * nd, nvec = nd * nr;
    if (!aim_kr_complex_arrays_finite(nd2, hamiltonian_base_re, hamiltonian_base_im) ||
        !aim_kr_complex_arrays_finite(nd2, hamiltonian_trial_re, hamiltonian_trial_im) ||
        !aim_kr_complex_arrays_finite(nvec, ci_base_re, ci_base_im) ||
        !aim_kr_complex_arrays_finite(nvec, ci_trial_re, ci_trial_im)) return AIM_ERR_PRECISION;
    for (int32_t root = 0; root < n_states; ++root)
        if (!isfinite(weights[root])) return AIM_ERR_ARG;

    double delta = 0.0, delta_correction = 0.0;
    double input_scale = 0.0, input_scale_correction = 0.0;
    double base_normalization_bound = 0.0, trial_normalization_bound = 0.0;
    int32_t rc = aim_kr_ci_frame_normalization_energy_bound(
        dimension, n_states, hamiltonian_base_re, hamiltonian_base_im,
        ci_base_re, ci_base_im, weights, &base_normalization_bound);
    if (rc == AIM_OK)
        rc = aim_kr_ci_frame_normalization_energy_bound(
            dimension, n_states, hamiltonian_trial_re, hamiltonian_trial_im,
            ci_trial_re, ci_trial_im, weights, &trial_normalization_bound);
    if (rc != AIM_OK) return rc;

    for (int32_t root = 0; root < n_states; ++root) {
        const double weight = weights[root];
        const double weight_abs = fabs(weight);
        for (int32_t i = 0; i < dimension; ++i) {
            const size_t ci = (size_t)i * nr + (size_t)root;
            const double c0ir = ci_base_re[ci], c0ii = ci_base_im[ci];
            const double c1ir = ci_trial_re[ci], c1ii = ci_trial_im[ci];
            const double dc_ir = c1ir - c0ir, dc_ii = c1ii - c0ii;
            if (!isfinite(dc_ir) || !isfinite(dc_ii)) return AIM_ERR_PRECISION;
            for (int32_t j = 0; j < dimension; ++j) {
                const size_t cj = (size_t)j * nr + (size_t)root;
                const size_t hij = (size_t)i * nd + (size_t)j;
                const double c0jr = ci_base_re[cj], c0ji = ci_base_im[cj];
                const double c1jr = ci_trial_re[cj], c1ji = ci_trial_im[cj];
                const double dc_jr = c1jr - c0jr, dc_ji = c1ji - c0ji;
                const double h0r = hamiltonian_base_re[hij], h0i = hamiltonian_base_im[hij];
                const double h1r = hamiltonian_trial_re[hij], h1i = hamiltonian_trial_im[hij];
                const double dhr = h1r - h0r, dhi = h1i - h0i;
                if (!isfinite(dc_jr) || !isfinite(dc_ji) || !isfinite(dhr) || !isfinite(dhi))
                    return AIM_ERR_PRECISION;

                /* E1-E0 = c0^dag H0 dc + dc^dag H0 c0 + dc^dag H0 dc
                 *         + c1^dag (H1-H0) c1, evaluated root by root. */
                const double terms[4] = {
                    aim_kr_real_triple(c0ir, c0ii, h0r, h0i, dc_jr, dc_ji),
                    aim_kr_real_triple(dc_ir, dc_ii, h0r, h0i, c0jr, c0ji),
                    aim_kr_real_triple(dc_ir, dc_ii, h0r, h0i, dc_jr, dc_ji),
                    aim_kr_real_triple(c1ir, c1ii, dhr, dhi, c1jr, c1ji)
                };
                for (size_t k = 0u; k < 4u; ++k) {
                    const double term = weight * terms[k];
                    if (!isfinite(term)) return AIM_ERR_PRECISION;
                    aim_kr_compensated_add(term, &delta, &delta_correction);
                }

                /* L1 products upper-bound the complex triple-product work. The
                 * base/trial magnitudes also cover rounding in the two subtractions. */
                const double ci_i_l1 = aim_kr_positive_upper_add(
                    aim_kr_positive_upper_add(fabs(c0ir), fabs(c0ii)),
                    aim_kr_positive_upper_add(fabs(c1ir), fabs(c1ii)));
                const double ci_j_l1 = aim_kr_positive_upper_add(
                    aim_kr_positive_upper_add(fabs(c0jr), fabs(c0ji)),
                    aim_kr_positive_upper_add(fabs(c1jr), fabs(c1ji)));
                const double h_l1 = aim_kr_positive_upper_add(
                    aim_kr_positive_upper_add(fabs(h0r), fabs(h0i)),
                    aim_kr_positive_upper_add(fabs(h1r), fabs(h1i)));
                const double scale_term = aim_kr_positive_upper_product(
                    aim_kr_positive_upper_product(
                        aim_kr_positive_upper_product(weight_abs, ci_i_l1), h_l1), ci_j_l1);
                if (!isfinite(scale_term)) return AIM_ERR_PRECISION;
                aim_kr_compensated_add(scale_term, &input_scale, &input_scale_correction);
            }
        }
    }
    delta += delta_correction;
    input_scale = aim_kr_positive_upper_add(input_scale, fabs(input_scale_correction));
    const double operation_count = 1.0 + (double)nd2 * (double)nr;
    const double arithmetic_bound = aim_kr_positive_upper_add(
        aim_kr_positive_upper_product(64.0 * DBL_EPSILON, input_scale),
        aim_kr_positive_upper_product(64.0 * AIM_KR_TRUE_MIN, operation_count));
    const double roundoff_bound = aim_kr_positive_upper_add(
        arithmetic_bound, aim_kr_positive_upper_add(base_normalization_bound, trial_normalization_bound));
    if (!isfinite(delta) || !isfinite(roundoff_bound)) return AIM_ERR_PRECISION;
    *delta_energy_out = delta;
    *roundoff_bound_out = roundoff_bound;
    return AIM_OK;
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

static int32_t aim_kr_dense_complex_solve(
    int32_t dimension,
    double *matrix_re,
    double *matrix_im,
    double *rhs_re,
    double *rhs_im,
    double tolerance)
{
    if (dimension < 1 || !matrix_re || !matrix_im || !rhs_re || !rhs_im ||
        !isfinite(tolerance) || !(tolerance > 0.0)) return AIM_ERR_ARG;
    const size_t n = (size_t)dimension;
    if (n > SIZE_MAX / n / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n2 = n * n;
    double *original_re = (double *)malloc(n2 * sizeof(double));
    double *original_im = (double *)malloc(n2 * sizeof(double));
    double *original_rhs_re = (double *)malloc(n * sizeof(double));
    double *original_rhs_im = (double *)malloc(n * sizeof(double));
    if (!original_re || !original_im || !original_rhs_re || !original_rhs_im) {
        free(original_re); free(original_im); free(original_rhs_re); free(original_rhs_im);
        return AIM_ERR_NOMEM;
    }
    memcpy(original_re, matrix_re, n2 * sizeof(double));
    memcpy(original_im, matrix_im, n2 * sizeof(double));
    memcpy(original_rhs_re, rhs_re, n * sizeof(double));
    memcpy(original_rhs_im, rhs_im, n * sizeof(double));
    double matrix_scale = 0.0;
    double rhs_norm2 = 0.0;
    for (size_t ix = 0u; ix < n2; ++ix)
        if (hypot(matrix_re[ix], matrix_im[ix]) > matrix_scale)
            matrix_scale = hypot(matrix_re[ix], matrix_im[ix]);
    for (size_t i = 0u; i < n; ++i) rhs_norm2 += rhs_re[i] * rhs_re[i] + rhs_im[i] * rhs_im[i];
    if (!aim_kr_complex_arrays_finite(n2, matrix_re, matrix_im) ||
        !aim_kr_complex_arrays_finite(n, rhs_re, rhs_im) || !isfinite(matrix_scale) ||
        !isfinite(rhs_norm2)) {
        free(original_re); free(original_im); free(original_rhs_re); free(original_rhs_im);
        return AIM_ERR_PRECISION;
    }
    const double pivot_tolerance = tolerance * fmax(1.0, matrix_scale) * fmax(1.0, (double)dimension);
    int32_t rc = AIM_OK;
    for (int32_t column = 0; column < dimension && rc == AIM_OK; ++column) {
        int32_t pivot = column;
        double pivot_size = 0.0;
        for (int32_t row = column; row < dimension; ++row) {
            const size_t ix = (size_t)row * n + (size_t)column;
            const double size = hypot(matrix_re[ix], matrix_im[ix]);
            if (size > pivot_size) { pivot_size = size; pivot = row; }
        }
        if (!(pivot_size > pivot_tolerance)) { rc = AIM_ERR_UNSUPPORTED; break; }
        if (pivot != column) {
            for (int32_t j = 0; j < dimension; ++j) {
                const size_t a = (size_t)column * n + (size_t)j;
                const size_t b = (size_t)pivot * n + (size_t)j;
                const double tr = matrix_re[a], ti = matrix_im[a];
                matrix_re[a] = matrix_re[b]; matrix_im[a] = matrix_im[b];
                matrix_re[b] = tr; matrix_im[b] = ti;
            }
            const double tr = rhs_re[column], ti = rhs_im[column];
            rhs_re[column] = rhs_re[pivot]; rhs_im[column] = rhs_im[pivot];
            rhs_re[pivot] = tr; rhs_im[pivot] = ti;
        }
        const size_t diagonal = (size_t)column * n + (size_t)column;
        const double dr = matrix_re[diagonal], di = matrix_im[diagonal];
        const double denominator = dr * dr + di * di;
        if (!(denominator > 0.0) || !isfinite(denominator)) { rc = AIM_ERR_UNSUPPORTED; break; }
        for (int32_t row = column + 1; row < dimension; ++row) {
            const size_t first = (size_t)row * n + (size_t)column;
            const double ar = matrix_re[first], ai = matrix_im[first];
            const double fr = (ar * dr + ai * di) / denominator;
            const double fi = (ai * dr - ar * di) / denominator;
            matrix_re[first] = 0.0;
            matrix_im[first] = 0.0;
            for (int32_t j = column + 1; j < dimension; ++j) {
                const size_t ix = (size_t)row * n + (size_t)j;
                const size_t px = (size_t)column * n + (size_t)j;
                matrix_re[ix] -= fr * matrix_re[px] - fi * matrix_im[px];
                matrix_im[ix] -= fr * matrix_im[px] + fi * matrix_re[px];
            }
            rhs_re[row] -= fr * rhs_re[column] - fi * rhs_im[column];
            rhs_im[row] -= fr * rhs_im[column] + fi * rhs_re[column];
        }
    }
    if (rc == AIM_OK) {
        for (int32_t row = dimension - 1; row >= 0; --row) {
            double rr = rhs_re[row], ri = rhs_im[row];
            for (int32_t column = row + 1; column < dimension; ++column) {
                const size_t ix = (size_t)row * n + (size_t)column;
                rr -= matrix_re[ix] * rhs_re[column] - matrix_im[ix] * rhs_im[column];
                ri -= matrix_re[ix] * rhs_im[column] + matrix_im[ix] * rhs_re[column];
            }
            const size_t diagonal = (size_t)row * n + (size_t)row;
            const double ar = matrix_re[diagonal], ai = matrix_im[diagonal];
            const double denominator = ar * ar + ai * ai;
            if (!(denominator > pivot_tolerance * pivot_tolerance) || !isfinite(denominator)) {
                rc = AIM_ERR_UNSUPPORTED;
                break;
            }
            rhs_re[row] = (rr * ar + ri * ai) / denominator;
            rhs_im[row] = (ri * ar - rr * ai) / denominator;
        }
    }
    if (rc == AIM_OK) {
        double solution_norm2 = 0.0, residual_norm2 = 0.0;
        for (size_t column = 0u; column < n; ++column)
            solution_norm2 += rhs_re[column] * rhs_re[column] + rhs_im[column] * rhs_im[column];
        for (size_t row = 0u; row < n; ++row) {
            double rr = -original_rhs_re[row], ri = -original_rhs_im[row];
            for (size_t column = 0u; column < n; ++column) {
                const size_t ix = row * n + column;
                rr += original_re[ix] * rhs_re[column] - original_im[ix] * rhs_im[column];
                ri += original_re[ix] * rhs_im[column] + original_im[ix] * rhs_re[column];
            }
            residual_norm2 += rr * rr + ri * ri;
        }
        const double bound = tolerance * fmax(1.0, sqrt(rhs_norm2) + matrix_scale * sqrt(solution_norm2)) *
                             fmax(1.0, (double)dimension);
        if (!isfinite(solution_norm2) || !isfinite(residual_norm2) || sqrt(residual_norm2) > bound)
            rc = AIM_ERR_PRECISION;
    }
    free(original_re); free(original_im); free(original_rhs_re); free(original_rhs_im);
    return rc;
}

static void aim_kr_ci_matrix_vector(
    int32_t dimension,
    const double *matrix_re,
    const double *matrix_im,
    const double *vector_re,
    const double *vector_im,
    double *product_re,
    double *product_im)
{
    for (int32_t row = 0; row < dimension; ++row) {
        double rr = 0.0, ri = 0.0;
        for (int32_t column = 0; column < dimension; ++column) {
            const size_t ix = (size_t)row * (size_t)dimension + (size_t)column;
            aim_kr_zadd_product(matrix_re[ix], matrix_im[ix], vector_re[column], vector_im[column], &rr, &ri);
        }
        product_re[row] = rr;
        product_im[row] = ri;
    }
}

static int32_t aim_kr_ci_zero_weight_residual(
    int32_t dimension,
    int32_t n_states,
    const double *hamiltonian_re,
    const double *hamiltonian_im,
    const double *ci_re,
    const double *ci_im,
    const double *weights,
    double *residual_max_out)
{
    if (dimension < 1 || n_states < 1 || n_states > dimension || !hamiltonian_re || !hamiltonian_im ||
        !ci_re || !ci_im || !weights || !residual_max_out ||
        (size_t)dimension > SIZE_MAX / (size_t)n_states / sizeof(double)) return AIM_ERR_ARG;
    const size_t nd = (size_t)dimension, nr = (size_t)n_states, nvec = nd * nr;
    double *hc_re = (double *)malloc(nvec * sizeof(double));
    double *hc_im = (double *)malloc(nvec * sizeof(double));
    if (!hc_re || !hc_im) { free(hc_re); free(hc_im); return AIM_ERR_NOMEM; }
    aim_kr_ci_apply(dimension, n_states, hamiltonian_re, hamiltonian_im, ci_re, ci_im, hc_re, hc_im);
    double maximum = 0.0;
    int32_t rc = AIM_OK;
    for (int32_t root = 0; root < n_states; ++root) {
        if (!isfinite(weights[root]) || weights[root] < 0.0) { rc = AIM_ERR_ARG; break; }
        if (weights[root] != 0.0) continue;
        double energy_re = 0.0, energy_im = 0.0, residual2 = 0.0;
        aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, root, hc_re, hc_im, root,
                      &energy_re, &energy_im);
        if (!isfinite(energy_re) || !isfinite(energy_im) || fabs(energy_im) > 1e-9 * fmax(1.0, fabs(energy_re))) {
            rc = AIM_ERR_PRECISION;
            break;
        }
        for (int32_t row = 0; row < dimension; ++row) {
            const size_t ix = (size_t)row * nr + (size_t)root;
            const double rr = hc_re[ix] - energy_re * ci_re[ix];
            const double ri = hc_im[ix] - energy_re * ci_im[ix];
            residual2 += rr * rr + ri * ri;
        }
        const double residual = sqrt(residual2);
        if (!isfinite(residual)) { rc = AIM_ERR_PRECISION; break; }
        if (residual > maximum) maximum = residual;
    }
    if (rc == AIM_OK) *residual_max_out = maximum;
    free(hc_re); free(hc_im);
    return rc;
}

int32_t aim_gasscf_kr_ci_zero_weight_cp(
    int32_t dimension,
    int32_t n_states,
    const double *hamiltonian_re,
    const double *hamiltonian_im,
    const double *perturbation_re,
    const double *perturbation_im,
    const double *ci_re,
    const double *ci_im,
    const double *ci_bundle_response_re,
    const double *ci_bundle_response_im,
    const double *weights,
    double degeneracy_tolerance,
    double tolerance,
    double *zero_response_re_out,
    double *zero_response_im_out,
    double *linearized_residual_max_out)
{
    if (dimension < 1 || n_states < 1 || n_states > dimension || !hamiltonian_re || !hamiltonian_im ||
        !perturbation_re || !perturbation_im || !ci_re || !ci_im || !ci_bundle_response_re ||
        !ci_bundle_response_im || !weights || !zero_response_re_out || !zero_response_im_out ||
        zero_response_re_out == zero_response_im_out || !linearized_residual_max_out ||
        !isfinite(degeneracy_tolerance) || !(degeneracy_tolerance > 0.0) ||
        !isfinite(tolerance) || !(tolerance > 0.0)) return AIM_ERR_ARG;
    if ((size_t)dimension > SIZE_MAX / (size_t)dimension / sizeof(double) ||
        (size_t)dimension > SIZE_MAX / (size_t)n_states / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nd = (size_t)dimension, nr = (size_t)n_states, nd2 = nd * nd, nvec = nd * nr;
    if (!aim_kr_complex_arrays_finite(nd2, hamiltonian_re, hamiltonian_im) ||
        !aim_kr_complex_arrays_finite(nd2, perturbation_re, perturbation_im) ||
        !aim_kr_complex_arrays_finite(nvec, ci_re, ci_im) ||
        !aim_kr_complex_arrays_finite(nvec, ci_bundle_response_re, ci_bundle_response_im)) return AIM_ERR_ARG;
    int32_t n_zero = 0;
    for (int32_t root = 0; root < n_states; ++root) {
        if (!isfinite(weights[root]) || weights[root] < 0.0) return AIM_ERR_ARG;
        if (weights[root] == 0.0) ++n_zero;
    }
    memset(zero_response_re_out, 0, nvec * sizeof(double));
    memset(zero_response_im_out, 0, nvec * sizeof(double));
    *linearized_residual_max_out = 0.0;
    if (n_zero == 0) return AIM_OK;
    if (aim_kr_hermitian_defect_1(dimension, hamiltonian_re, hamiltonian_im) >
            tolerance * fmax(1.0, aim_kr_max_abs(nd2, hamiltonian_re, hamiltonian_im)) ||
        aim_kr_hermitian_defect_1(dimension, perturbation_re, perturbation_im) >
            tolerance * fmax(1.0, aim_kr_max_abs(nd2, perturbation_re, perturbation_im))) return AIM_ERR_PRECISION;
    for (int32_t i = 0; i < n_states; ++i)
        for (int32_t j = 0; j < n_states; ++j) {
            double rr = 0.0, ri = 0.0;
            aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, i, ci_re, ci_im, j, &rr, &ri);
            if (hypot(rr - (i == j ? 1.0 : 0.0), ri) > tolerance) return AIM_ERR_PRECISION;
        }
    double *hc_re = (double *)malloc(nvec * sizeof(double));
    double *hc_im = (double *)malloc(nvec * sizeof(double));
    double *hdc_re = (double *)malloc(nvec * sizeof(double));
    double *hdc_im = (double *)malloc(nvec * sizeof(double));
    double *dhc_re = (double *)malloc(nvec * sizeof(double));
    double *dhc_im = (double *)malloc(nvec * sizeof(double));
    double *energies = (double *)malloc(nr * sizeof(double));
    double *q_re = (double *)calloc(nd * nd, sizeof(double));
    double *q_im = (double *)calloc(nd * nd, sizeof(double));
    double *candidate_re = (double *)malloc(nd * sizeof(double));
    double *candidate_im = (double *)malloc(nd * sizeof(double));
    double *f_re = (double *)malloc(nd * sizeof(double));
    double *f_im = (double *)malloc(nd * sizeof(double));
    double *basis_re = (double *)malloc(nd * nd * sizeof(double));
    double *basis_im = (double *)malloc(nd * nd * sizeof(double));
    double *basis_h_re = (double *)malloc(nd * nd * sizeof(double));
    double *basis_h_im = (double *)malloc(nd * nd * sizeof(double));
    double *matrix_re = (double *)malloc(nd * nd * sizeof(double));
    double *matrix_im = (double *)malloc(nd * nd * sizeof(double));
    double *rhs_re = (double *)malloc(nd * sizeof(double));
    double *rhs_im = (double *)malloc(nd * sizeof(double));
    double *root_residual_re = (double *)malloc(nd * sizeof(double));
    double *root_residual_im = (double *)malloc(nd * sizeof(double));
    if (!hc_re || !hc_im || !hdc_re || !hdc_im || !dhc_re || !dhc_im || !energies || !q_re || !q_im ||
        !candidate_re || !candidate_im || !f_re || !f_im || !basis_re || !basis_im || !basis_h_re ||
        !basis_h_im || !matrix_re || !matrix_im || !rhs_re || !rhs_im || !root_residual_re || !root_residual_im) {
        free(hc_re); free(hc_im); free(hdc_re); free(hdc_im); free(dhc_re); free(dhc_im); free(energies);
        free(q_re); free(q_im); free(candidate_re); free(candidate_im); free(f_re); free(f_im);
        free(basis_re); free(basis_im); free(basis_h_re); free(basis_h_im); free(matrix_re); free(matrix_im);
        free(rhs_re); free(rhs_im); free(root_residual_re); free(root_residual_im);
        return AIM_ERR_NOMEM;
    }
    aim_kr_ci_apply(dimension, n_states, hamiltonian_re, hamiltonian_im, ci_re, ci_im, hc_re, hc_im);
    aim_kr_ci_apply(dimension, n_states, hamiltonian_re, hamiltonian_im,
                    ci_bundle_response_re, ci_bundle_response_im, hdc_re, hdc_im);
    aim_kr_ci_apply(dimension, n_states, perturbation_re, perturbation_im, ci_re, ci_im, dhc_re, dhc_im);
    int32_t rc = AIM_OK;
    for (int32_t root = 0; root < n_states; ++root) {
        double er = 0.0, ei = 0.0;
        aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, root, hc_re, hc_im, root, &er, &ei);
        if (!isfinite(er) || !isfinite(ei) || fabs(ei) > tolerance * fmax(1.0, fabs(er))) {
            rc = AIM_ERR_PRECISION;
            break;
        }
        energies[root] = er;
    }
    int32_t n_external = 0;
    for (int32_t seed = 0; seed < dimension && rc == AIM_OK && n_external < dimension - n_states; ++seed) {
        memset(candidate_re, 0, nd * sizeof(double));
        memset(candidate_im, 0, nd * sizeof(double));
        candidate_re[seed] = 1.0;
        for (int pass = 0; pass < 2; ++pass) {
            for (int32_t root = 0; root < n_states; ++root) {
                double rr = 0.0, ri = 0.0;
                for (int32_t row = 0; row < dimension; ++row) {
                    const size_t ix = (size_t)row * nr + (size_t)root;
                    rr += ci_re[ix] * candidate_re[row] + ci_im[ix] * candidate_im[row];
                    ri += ci_re[ix] * candidate_im[row] - ci_im[ix] * candidate_re[row];
                }
                for (int32_t row = 0; row < dimension; ++row) {
                    const size_t ix = (size_t)row * nr + (size_t)root;
                    candidate_re[row] -= ci_re[ix] * rr - ci_im[ix] * ri;
                    candidate_im[row] -= ci_re[ix] * ri + ci_im[ix] * rr;
                }
            }
            for (int32_t prior = 0; prior < n_external; ++prior) {
                double rr = 0.0, ri = 0.0;
                for (int32_t row = 0; row < dimension; ++row) {
                    const size_t ix = (size_t)row * nd + (size_t)prior;
                    rr += q_re[ix] * candidate_re[row] + q_im[ix] * candidate_im[row];
                    ri += q_re[ix] * candidate_im[row] - q_im[ix] * candidate_re[row];
                }
                for (int32_t row = 0; row < dimension; ++row) {
                    const size_t ix = (size_t)row * nd + (size_t)prior;
                    candidate_re[row] -= q_re[ix] * rr - q_im[ix] * ri;
                    candidate_im[row] -= q_re[ix] * ri + q_im[ix] * rr;
                }
            }
        }
        double norm2 = 0.0;
        for (size_t row = 0u; row < nd; ++row)
            norm2 += candidate_re[row] * candidate_re[row] + candidate_im[row] * candidate_im[row];
        const double norm = sqrt(norm2);
        if (norm <= tolerance) continue;
        for (int32_t row = 0; row < dimension; ++row) {
            const size_t ix = (size_t)row * nd + (size_t)n_external;
            q_re[ix] = candidate_re[row] / norm;
            q_im[ix] = candidate_im[row] / norm;
        }
        ++n_external;
    }
    if (rc == AIM_OK && n_external != dimension - n_states) rc = AIM_ERR_PRECISION;
    for (int32_t root = 0; root < n_states && rc == AIM_OK; ++root) {
        if (weights[root] != 0.0) continue;
        const double energy = energies[root];
        for (int32_t row = 0; row < dimension; ++row) {
            const size_t ix = (size_t)row * nr + (size_t)root;
            f_re[row] = hc_re[ix] - energy * ci_re[ix] + dhc_re[ix] + hdc_re[ix] - energy * ci_bundle_response_re[ix];
            f_im[row] = hc_im[ix] - energy * ci_im[ix] + dhc_im[ix] + hdc_im[ix] - energy * ci_bundle_response_im[ix];
        }
        int32_t n_zero_basis = 0;
        for (int32_t other = 0; other < n_states; ++other) {
            if (other == root || weights[other] != 0.0) continue;
            const double gap_scale = fmax(1.0, fmax(fabs(energy), fabs(energies[other])));
            if (fabs(energy - energies[other]) <= degeneracy_tolerance * gap_scale) {
                double rr = 0.0, ri = 0.0;
                for (int32_t row = 0; row < dimension; ++row) {
                    const size_t ix = (size_t)row * nr + (size_t)other;
                    rr += ci_re[ix] * f_re[row] + ci_im[ix] * f_im[row];
                    ri += ci_re[ix] * f_im[row] - ci_im[ix] * f_re[row];
                }
                const double fscale = fmax(1.0, aim_kr_vector_norm(dimension, f_re, f_im));
                if (hypot(rr, ri) > tolerance * fscale) { rc = AIM_ERR_UNSUPPORTED; break; }
                continue;
            }
            for (int32_t row = 0; row < dimension; ++row) {
                const size_t ix = (size_t)row * nr + (size_t)other;
                const size_t bx = (size_t)row * nd + (size_t)n_zero_basis;
                basis_re[bx] = ci_re[ix];
                basis_im[bx] = ci_im[ix];
            }
            ++n_zero_basis;
        }
        if (rc != AIM_OK) break;
        const int32_t n_basis = n_zero_basis + n_external;
        for (int32_t basis = 0; basis < n_external; ++basis)
            for (int32_t row = 0; row < dimension; ++row) {
                const size_t source = (size_t)row * nd + (size_t)basis;
                const size_t target = (size_t)row * nd + (size_t)(n_zero_basis + basis);
                basis_re[target] = q_re[source];
                basis_im[target] = q_im[source];
            }
        for (int32_t basis = 0; basis < n_basis; ++basis) {
            const double *br = basis_re + (size_t)basis;
            const double *bi = basis_im + (size_t)basis;
            for (int32_t row = 0; row < dimension; ++row) {
                candidate_re[row] = br[(size_t)row * nd];
                candidate_im[row] = bi[(size_t)row * nd];
            }
            aim_kr_ci_matrix_vector(dimension, hamiltonian_re, hamiltonian_im,
                                    candidate_re, candidate_im, root_residual_re, root_residual_im);
            for (int32_t row = 0; row < dimension; ++row) {
                const size_t ix = (size_t)row * nd + (size_t)basis;
                basis_h_re[ix] = root_residual_re[row] - energy * candidate_re[row];
                basis_h_im[ix] = root_residual_im[row] - energy * candidate_im[row];
            }
        }
        if (n_basis > 0) {
            memset(matrix_re, 0, nd * nd * sizeof(double));
            memset(matrix_im, 0, nd * nd * sizeof(double));
            for (int32_t a = 0; a < n_basis; ++a) {
                const double *ba_re = basis_re + (size_t)a;
                const double *ba_im = basis_im + (size_t)a;
                double rr = 0.0, ri = 0.0;
                for (int32_t row = 0; row < dimension; ++row) {
                    rr += ba_re[(size_t)row * nd] * f_re[row] + ba_im[(size_t)row * nd] * f_im[row];
                    ri += ba_re[(size_t)row * nd] * f_im[row] - ba_im[(size_t)row * nd] * f_re[row];
                    for (int32_t b = 0; b < n_basis; ++b) {
                        const size_t hix = (size_t)row * nd + (size_t)b;
                        const size_t mix = (size_t)a * (size_t)n_basis + (size_t)b;
                        matrix_re[mix] += ba_re[(size_t)row * nd] * basis_h_re[hix] +
                                          ba_im[(size_t)row * nd] * basis_h_im[hix];
                        matrix_im[mix] += ba_re[(size_t)row * nd] * basis_h_im[hix] -
                                          ba_im[(size_t)row * nd] * basis_h_re[hix];
                    }
                }
                rhs_re[a] = -rr;
                rhs_im[a] = -ri;
            }
            rc = aim_kr_dense_complex_solve(n_basis, matrix_re, matrix_im, rhs_re, rhs_im,
                                            fmax(tolerance, degeneracy_tolerance));
            if (rc != AIM_OK) break;
            for (int32_t row = 0; row < dimension; ++row) {
                double rr = 0.0, ri = 0.0;
                for (int32_t basis = 0; basis < n_basis; ++basis) {
                    const size_t ix = (size_t)row * nd + (size_t)basis;
                    aim_kr_zadd_product(basis_re[ix], basis_im[ix], rhs_re[basis], rhs_im[basis], &rr, &ri);
                }
                const size_t out = (size_t)row * nr + (size_t)root;
                zero_response_re_out[out] = rr;
                zero_response_im_out[out] = ri;
            }
        }
    }
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < n_states; ++i) {
            if (weights[i] != 0.0) continue;
            for (int32_t j = i + 1; j < n_states; ++j) {
                if (weights[j] != 0.0) continue;
                const double scale = fmax(1.0, fmax(fabs(energies[i]), fabs(energies[j])));
                if (fabs(energies[i] - energies[j]) <= degeneracy_tolerance * scale) continue;
                double a_re = 0.0, a_im = 0.0, b_re = 0.0, b_im = 0.0;
                aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, j,
                              zero_response_re_out, zero_response_im_out, i, &a_re, &a_im);
                aim_kr_ci_dot(dimension, n_states, ci_re, ci_im, i,
                              zero_response_re_out, zero_response_im_out, j, &b_re, &b_im);
                const double target_re = 0.5 * (a_re - b_re);
                const double target_im = 0.5 * (a_im + b_im);
                const double delta_a_re = target_re - a_re;
                const double delta_a_im = target_im - a_im;
                const double delta_b_re = -target_re - b_re;
                const double delta_b_im = target_im - b_im;
                for (int32_t row = 0; row < dimension; ++row) {
                    const size_t ir = (size_t)row * nr + (size_t)i;
                    const size_t jr = (size_t)row * nr + (size_t)j;
                    const size_t jci = (size_t)row * nr + (size_t)j;
                    const size_t ici = (size_t)row * nr + (size_t)i;
                    zero_response_re_out[ir] += ci_re[jci] * delta_a_re - ci_im[jci] * delta_a_im;
                    zero_response_im_out[ir] += ci_re[jci] * delta_a_im + ci_im[jci] * delta_a_re;
                    zero_response_re_out[jr] += ci_re[ici] * delta_b_re - ci_im[ici] * delta_b_im;
                    zero_response_im_out[jr] += ci_re[ici] * delta_b_im + ci_im[ici] * delta_b_re;
                }
            }
        }
        double residual_max = 0.0;
        for (int32_t root = 0; root < n_states; ++root) {
            if (weights[root] != 0.0) continue;
            const double energy = energies[root];
            for (int32_t row = 0; row < dimension; ++row) {
                const size_t ix = (size_t)row * nr + (size_t)root;
                candidate_re[row] = ci_bundle_response_re[ix] + zero_response_re_out[ix];
                candidate_im[row] = ci_bundle_response_im[ix] + zero_response_im_out[ix];
            }
            aim_kr_ci_matrix_vector(dimension, hamiltonian_re, hamiltonian_im,
                                    candidate_re, candidate_im, root_residual_re, root_residual_im);
            double derivative_re = 0.0, derivative_im = 0.0;
            for (int32_t row = 0; row < dimension; ++row) {
                const size_t ix = (size_t)row * nr + (size_t)root;
                root_residual_re[row] += hc_re[ix] - energy * ci_re[ix] + dhc_re[ix] - energy * candidate_re[row];
                root_residual_im[row] += hc_im[ix] - energy * ci_im[ix] + dhc_im[ix] - energy * candidate_im[row];
                derivative_re += ci_re[ix] * root_residual_re[row] + ci_im[ix] * root_residual_im[row];
                derivative_im += ci_re[ix] * root_residual_im[row] - ci_im[ix] * root_residual_re[row];
            }
            double residual2 = 0.0;
            for (int32_t row = 0; row < dimension; ++row) {
                const size_t ix = (size_t)row * nr + (size_t)root;
                const double rr = root_residual_re[row] - ci_re[ix] * derivative_re + ci_im[ix] * derivative_im;
                const double ri = root_residual_im[row] - ci_re[ix] * derivative_im - ci_im[ix] * derivative_re;
                residual2 += rr * rr + ri * ri;
            }
            const double residual = sqrt(residual2);
            if (!isfinite(residual)) { rc = AIM_ERR_PRECISION; break; }
            if (residual > residual_max) residual_max = residual;
        }
        if (rc == AIM_OK) *linearized_residual_max_out = residual_max;
    }
    free(hc_re); free(hc_im); free(hdc_re); free(hdc_im); free(dhc_re); free(dhc_im); free(energies);
    free(q_re); free(q_im); free(candidate_re); free(candidate_im); free(f_re); free(f_im);
    free(basis_re); free(basis_im); free(basis_h_re); free(basis_h_im); free(matrix_re); free(matrix_im);
    free(rhs_re); free(rhs_im); free(root_residual_re); free(root_residual_im);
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
        spec->max_determinants < 1 || spec->max_determinants > 128 ||
        spec->n_corepresentations < 0 || spec->n_corepresentations > spec->n_states) return AIM_ERR_ARG;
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
        if (!isfinite(weights[state]) || weights[state] < 0.0) return AIM_ERR_ARG;
        weight_sum += weights[state];
    }
    if (!isfinite(weight_sum) || !(weight_sum > 0.0) || fabs(weight_sum - 1.0) > numerical_tol) return AIM_ERR_ARG;
    if (spec->n_corepresentations == 0) {
        if (spec->corepresentation_rep || spec->corepresentation_irrep || spec->corepresentation_first_root ||
            spec->corepresentation_state_count || spec->corepresentation_ordinal) return AIM_ERR_ARG;
    } else {
        if (!spec->corepresentation_rep || !spec->corepresentation_irrep ||
            !spec->corepresentation_first_root || !spec->corepresentation_state_count ||
            !spec->corepresentation_ordinal || aim_sym_rep_n_ops(spec->corepresentation_rep) < 1)
            return AIM_ERR_ARG;
        int32_t next_root = 0;
        for (int32_t bundle = 0; bundle < spec->n_corepresentations; ++bundle) {
            const int32_t irrep = spec->corepresentation_irrep[bundle];
            const int32_t state_count = spec->corepresentation_state_count[bundle];
            const int32_t dimension = aim_sym_rep_irrep_dim(spec->corepresentation_rep, irrep);
            const int32_t schur = aim_sym_rep_irrep_schur_dim(spec->corepresentation_rep, irrep);
            int32_t expected_count = 0;
            if (spec->corepresentation_first_root[bundle] != next_root ||
                spec->corepresentation_ordinal[bundle] < 0 ||
                aim_kr_corepresentation_state_count(dimension, schur,
                    (spec->n_electrons & 1) ? -1 : 1, &expected_count) != AIM_OK ||
                state_count != expected_count || state_count > spec->n_states - next_root)
                return AIM_ERR_UNSUPPORTED;
            for (int32_t root = 1; root < state_count; ++root)
                if (fabs(weights[next_root + root] - weights[next_root]) > numerical_tol) return AIM_ERR_UNSUPPORTED;
            next_root += state_count;
        }
        if (next_root != spec->n_states) return AIM_ERR_UNSUPPORTED;
    }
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

static int32_t aim_kr_solve_operator_group_impl(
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
    const aim_gasscf_kr_group_action *group,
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
        !pair_first_spinor || !pair_second_spinor || !pair_space || !group || !h_re || !h_im || !g_re || !g_im ||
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
    int32_t pair_seen[32] = {0};
    for (int32_t pair = 0; pair < n_kramers_pairs; ++pair) {
        const int32_t first = pair_first_spinor[pair], second = pair_second_spinor[pair];
        if (first < 0 || first >= n_spinors || second < 0 || second >= n_spinors || first == second ||
            spinor_time_reverse_partner[first] != second || spinor_time_reverse_partner[second] != first ||
            pair_space[pair] < -1 || pair_space[pair] > spec->n_gas || pair_seen[first] || pair_seen[second]) {
            report_out->status = AIM_ERR_UNSUPPORTED;
            snprintf(report_out->detail, sizeof(report_out->detail), "%s", "GAS assignment must close complete certified Kramers pairs");
            return AIM_ERR_UNSUPPORTED;
        }
        pair_seen[first] = pair_seen[second] = 1;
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
    double *hamiltonian_term_abs_l1 = (double *)malloc(nd2s * sizeof(double));
    double *trial_hamiltonian_term_abs_l1 = (double *)malloc(nd2s * sizeof(double));
    const size_t ci_capacity = (size_t)max_determinants * (size_t)spec->n_states;
    double *ci_re = (double *)malloc(ci_capacity * sizeof(double));
    double *ci_im = (double *)malloc(ci_capacity * sizeof(double));
    double *trial_ci_re = (double *)malloc(ci_capacity * sizeof(double));
    double *trial_ci_im = (double *)malloc(ci_capacity * sizeof(double));
    double *ci_step_re = (double *)malloc(ci_capacity * sizeof(double));
    double *ci_step_im = (double *)malloc(ci_capacity * sizeof(double));
    double *zero_response_re = (double *)malloc(ci_capacity * sizeof(double));
    double *zero_response_im = (double *)malloc(ci_capacity * sizeof(double));
    double *orbital_dh_re = (double *)malloc(n2 * sizeof(double));
    double *orbital_dh_im = (double *)malloc(n2 * sizeof(double));
    double *orbital_dg_re = (double *)malloc(n4 * sizeof(double));
    double *orbital_dg_im = (double *)malloc(n4 * sizeof(double));
    double *orbital_delta_hamiltonian_re = (double *)malloc(nd2s * sizeof(double));
    double *orbital_delta_hamiltonian_im = (double *)malloc(nd2s * sizeof(double));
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
    double *det_group_re = NULL, *det_group_im = NULL;
    double *root_group_re = NULL, *root_group_im = NULL;
    double *orbital_space_basis_re = NULL, *orbital_space_basis_im = NULL;
    double *ci_tangent_re = NULL, *ci_tangent_im = NULL;
    int32_t n_orbital = 0, n_ci_tangents = 0;
    int32_t time_reversal_square = (spec->n_electrons & 1) ? -1 : 1;
    if (!space_by_spinor || !det_partner || !det_phase_re || !det_phase_im ||
        !current_h_re || !current_h_im || !trial_h_re || !trial_h_im || !current_g_re || !current_g_im ||
        !trial_g_re || !trial_g_im || !hamiltonian_re || !hamiltonian_im || !trial_hamiltonian_re ||
        !trial_hamiltonian_im || !hamiltonian_term_abs_l1 || !trial_hamiltonian_term_abs_l1 ||
        !ci_re || !ci_im || !trial_ci_re || !trial_ci_im || !ci_step_re || !ci_step_im ||
        !zero_response_re || !zero_response_im || !orbital_dh_re || !orbital_dh_im || !orbital_dg_re ||
        !orbital_dg_im || !orbital_delta_hamiltonian_re || !orbital_delta_hamiltonian_im ||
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
    for (int32_t p = 0; p < n_spinors; ++p)
        if (!pair_seen[p]) { rc = AIM_ERR_UNSUPPORTED; goto solve_done; }
    rc = aim_kr_group_validate_spinor(n_spinors, spinor_time_reverse_partner,
                                      spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
                                      space_by_spinor, group, numerical_tol);
    if (rc != AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "finite spatial double-group action is not a certified T-compatible GAS-preserving representation");
        goto solve_done;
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
    rc = aim_kr_group_build_determinant_actions(n_spinors, n_determinants, determinants, group,
                                                 spec->n_electrons, numerical_tol,
                                                 &det_group_re, &det_group_im);
    if (rc != AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "full finite-group exterior action is not closed or exceeds the bounded determinant slice");
        goto solve_done;
    }
    memcpy(current_h_re, h_re, n2 * sizeof(double));
    memcpy(current_h_im, h_im, n2 * sizeof(double));
    memcpy(current_g_re, g_re, n4 * sizeof(double));
    memcpy(current_g_im, g_im, n4 * sizeof(double));
    for (int32_t i = 0; i < n_spinors; ++i) unitary_total_re[aim_kr_i2(ns, (size_t)i, (size_t)i)] = 1.0;
    rc = aim_kr_ci_build_hamiltonian_impl(
        n_spinors, n_determinants, determinants, current_h_re, current_h_im, current_g_re, current_g_im,
        numerical_tol, hamiltonian_re, hamiltonian_im, hamiltonian_term_abs_l1);
    if (rc != AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "positive-span CI Hamiltonian violates Hermitian or time-reversal contract");
        goto solve_done;
    }
    const size_t group_h_work = (size_t)group->n_elements * (size_t)n_determinants *
                                (size_t)n_determinants * (size_t)n_determinants;
    const double group_h_scale = fmax(1.0, aim_kr_max_abs(nd2, hamiltonian_re, hamiltonian_im));
    if (group_h_work > 100000000u ||
        aim_kr_group_hamiltonian_defect(n_determinants, group->n_elements, det_group_re, det_group_im,
                                        hamiltonian_re, hamiltonian_im) > numerical_tol * group_h_scale *
                                        (double)(n_determinants + 1)) {
        rc = group_h_work > 100000000u ? AIM_ERR_UNSUPPORTED : AIM_ERR_PRECISION;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "spinor Hamiltonian does not preserve the complete supplied spatial group sector");
        goto solve_done;
    }
    const double ci_h_scale = fmax(1.0, aim_kr_max_abs(nd2, hamiltonian_re, hamiltonian_im));
    if (aim_kr_ci_hamiltonian_tr_defect(n_determinants, hamiltonian_re, hamiltonian_im,
                                        det_partner, det_phase_re, det_phase_im) > numerical_tol * ci_h_scale) {
        rc = AIM_ERR_UNSUPPORTED;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "CI Hamiltonian is not time-reversal stationary");
        goto solve_done;
    }
    if (spec->n_corepresentations == 0) {
        rc = aim_gasscf_kr_ci_lowest_bundle(n_determinants, spec->n_states, time_reversal_square,
                                            det_partner, det_phase_re, det_phase_im,
                                            hamiltonian_re, hamiltonian_im, numerical_tol,
                                            degeneracy_tol, weights, ci_re, ci_im,
                                            root_partner, root_phase_re, root_phase_im,
                                            NULL, NULL, NULL);
    } else {
        if (aim_sym_rep_n_ops(spec->corepresentation_rep) != group->n_elements) rc = AIM_ERR_UNSUPPORTED;
        for (int32_t a = 0; a < group->n_elements && rc == AIM_OK; ++a)
            for (int32_t b = 0; b < group->n_elements; ++b)
                if (group->product[(size_t)a * (size_t)group->n_elements + (size_t)b] !=
                    aim_sym_rep_product(spec->corepresentation_rep, a, b)) {
                    rc = AIM_ERR_UNSUPPORTED;
                    break;
                }
        for (int32_t bundle = 0; bundle < spec->n_corepresentations && rc == AIM_OK; ++bundle) {
            const int32_t first = spec->corepresentation_first_root[bundle];
            const int32_t count = spec->corepresentation_state_count[bundle];
            rc = aim_gasscf_kr_ci_corepresentation_bundle(
                n_determinants, spec->n_states, first, count, spec->corepresentation_ordinal[bundle],
                time_reversal_square, spec->corepresentation_rep, spec->corepresentation_irrep[bundle],
                group, det_group_re, det_group_im, det_partner, det_phase_re, det_phase_im,
                hamiltonian_re, hamiltonian_im, numerical_tol, degeneracy_tol,
                ci_re, ci_im, root_partner, root_phase_re, root_phase_im, NULL, NULL, NULL);
        }
    }
    if (rc != AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s",
            spec->n_corepresentations > 0
                ? "fixed-span named double-group corepresentation selection failed exact projector, T, character, or energy-isolation checks"
                : "fixed-span Hermitian eigensolve could not form a time-reversal-closed root bundle");
        goto solve_done;
    }
    const size_t root_group_count = (size_t)group->n_elements * (size_t)spec->n_states * (size_t)spec->n_states;
    if (root_group_count > SIZE_MAX / sizeof(double)) { rc = AIM_ERR_RANGE; goto solve_done; }
    root_group_re = (double *)malloc(root_group_count * sizeof(double));
    root_group_im = (double *)malloc(root_group_count * sizeof(double));
    if (!root_group_re || !root_group_im) { rc = AIM_ERR_NOMEM; goto solve_done; }
    rc = aim_kr_group_ci_root_representations(n_determinants, spec->n_states, group->n_elements,
                                               det_group_re, det_group_im, ci_re, ci_im, weights,
                                               numerical_tol, root_group_re, root_group_im);
    if (rc != AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "selected CI roots do not form a complete equal-weight finite-group sector");
        goto solve_done;
    }
    double initial_electronic_energy = 0.0, current_energy = 0.0, current_residual = 0.0;
    double current_zero_residual = 0.0;
    rc = aim_kr_ci_energy_residual(n_determinants, spec->n_states, hamiltonian_re, hamiltonian_im,
                                    ci_re, ci_im, weights, numerical_tol,
                                    &current_energy, &current_residual);
    if (rc == AIM_OK)
        rc = aim_kr_ci_zero_weight_residual(n_determinants, spec->n_states, hamiltonian_re,
                                            hamiltonian_im, ci_re, ci_im, weights,
                                            &current_zero_residual);
    if (rc != AIM_OK) goto solve_done;
    state_ready = 1;
    initial_electronic_energy = current_energy;
    report_out->n_spinors = n_spinors;
    report_out->n_kramers_pairs = n_kramers_pairs;
    report_out->n_determinants = n_determinants;
    report_out->n_states = spec->n_states;
    report_out->n_group_elements = group->n_elements;
    report_out->operator_kind = operator_kind;
    report_out->spin_label_valid = 0;
    report_out->kinetic_balance = kinetic_balance;
    report_out->normalization_verified = normalization_verified;
    report_out->overlap_defect = overlap_defect;
    report_out->normalization_tolerance = normalization_tolerance;
    report_out->initial_weighted_energy_ha = initial_electronic_energy + nuclear_repulsion_ha;
    report_out->weighted_energy_ha = report_out->initial_weighted_energy_ha;
    report_out->ci_stiefel_residual_norm = current_residual;
    report_out->zero_weight_root_residual_norm = current_zero_residual;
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
    int32_t n_group_orbital = 0;
    rc = aim_kr_group_project_orbital_basis(
        n_spinors, group, n_orbital, orbital_space_basis_re, orbital_space_basis_im,
        n2 > INT32_MAX ? INT32_MAX : (int32_t)n2,
        spinor_time_reverse_partner, spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
        numerical_tol, orbital_space_basis_re, orbital_space_basis_im, &n_group_orbital);
    if (rc != AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "finite-group commutant orbital tangent projection is unsupported or failed");
        goto solve_done;
    }
    n_orbital = n_group_orbital;
    if (n_orbital >= 512) {
        rc = AIM_ERR_UNSUPPORTED;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "positive span has too many supported cross-space Kramers orbital tangents");
        goto solve_done;
    }
    orbital_step = n_orbital > 0 ? (double *)malloc((size_t)n_orbital * sizeof(double)) : NULL;
    if (n_orbital > 0 && !orbital_step) { rc = AIM_ERR_NOMEM; goto solve_done; }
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
    rc = aim_kr_group_ci_tangent_basis(
        n_determinants, spec->n_states, time_reversal_square, det_partner, det_phase_re, det_phase_im,
        root_partner, root_phase_re, root_phase_im, group->n_elements, det_group_re, det_group_im,
        weights, ci_re, ci_im, max_ci_tangents, numerical_tol,
        ci_tangent_re, ci_tangent_im, &n_ci_tangents);
    if (rc != AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "state-bundle Stiefel/Kramers tangent construction failed");
        goto solve_done;
    }
    report_out->n_spinors = n_spinors;
    report_out->n_kramers_pairs = n_kramers_pairs;
    report_out->n_determinants = n_determinants;
    report_out->n_states = spec->n_states;
    report_out->n_group_elements = group->n_elements;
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
        rc = aim_kr_group_ci_tangent_basis(
            n_determinants, spec->n_states, time_reversal_square, det_partner, det_phase_re, det_phase_im,
            root_partner, root_phase_re, root_phase_im, group->n_elements, det_group_re, det_group_im,
            weights, ci_re, ci_im, max_ci_tangents, numerical_tol,
            ci_tangent_re, ci_tangent_im, &n_ci_tangents);
        if (rc != AIM_OK) {
            snprintf(report_out->detail, sizeof(report_out->detail), "%s", "current CI bundle tangent reconstruction failed");
            goto solve_done;
        }
        report_out->n_ci_tangents = n_ci_tangents;
        if (n_ci_tangents == 0) {
            memset(ci_step_re, 0, nvec * sizeof(double));
            memset(ci_step_im, 0, nvec * sizeof(double));
        }
        if (n_orbital == 0 && n_ci_tangents == 0) {
            report_out->joint_gradient_norm = 0.0;
            report_out->ci_stiefel_residual_norm = current_residual;
            if (current_residual <= residual_tol && current_zero_residual <= residual_tol) {
                report_out->converged = 1;
                report_out->status = AIM_OK;
                report_out->weighted_energy_ha = current_energy + nuclear_repulsion_ha;
                report_out->energy_change_ha = report_out->weighted_energy_ha - report_out->initial_weighted_energy_ha;
                report_out->accepted_trust_radius = trust;
                snprintf(report_out->detail, sizeof(report_out->detail), "%s", "finite-group-restricted KR stationary bundle has no remaining variational coordinates");
                rc = AIM_OK;
                goto solve_done;
            }
            if (current_residual > residual_tol || current_zero_residual <= residual_tol) {
                rc = AIM_ERR_UNSUPPORTED;
                snprintf(report_out->detail, sizeof(report_out->detail), "%s", "finite-group-restricted CI bundle has a residual but no allowed orbital or CI tangent");
                goto solve_done;
            }
            memset(ci_step_re, 0, nvec * sizeof(double));
            memset(ci_step_im, 0, nvec * sizeof(double));
            memset(orbital_delta_hamiltonian_re, 0, nd2 * sizeof(double));
            memset(orbital_delta_hamiltonian_im, 0, nd2 * sizeof(double));
            double zero_linear_residual = 0.0;
            rc = aim_gasscf_kr_ci_zero_weight_cp(
                n_determinants, spec->n_states, hamiltonian_re, hamiltonian_im,
                orbital_delta_hamiltonian_re, orbital_delta_hamiltonian_im,
                ci_re, ci_im, ci_step_re, ci_step_im, weights, degeneracy_tol, numerical_tol,
                zero_response_re, zero_response_im, &zero_linear_residual);
            if (rc != AIM_OK || !isfinite(zero_linear_residual)) {
                if (rc == AIM_OK) rc = AIM_ERR_PRECISION;
                snprintf(report_out->detail, sizeof(report_out->detail), "%s", "zero-weight root correction has a singular or unresolved eigen-residual constraint");
                goto solve_done;
            }
            double zero_step_norm2 = 0.0;
            for (size_t ix = 0u; ix < nvec; ++ix)
                zero_step_norm2 += zero_response_re[ix] * zero_response_re[ix] + zero_response_im[ix] * zero_response_im[ix];
            int32_t correction_accepted = 0;
            for (int32_t backtrack = 0; backtrack <= max_backtracks; ++backtrack) {
                const double alpha = ldexp(1.0, -backtrack);
                rc = aim_gasscf_kr_ci_stiefel_retract(
                    n_determinants, spec->n_states, time_reversal_square, det_partner, det_phase_re, det_phase_im,
                    root_partner, root_phase_re, root_phase_im, ci_re, ci_im,
                    zero_response_re, zero_response_im, alpha, numerical_tol,
                    trial_ci_re, trial_ci_im);
                if (rc != AIM_OK) continue;
                if (aim_kr_group_ci_root_representations(
                        n_determinants, spec->n_states, group->n_elements, det_group_re, det_group_im,
                        trial_ci_re, trial_ci_im, weights, numerical_tol, root_group_re, root_group_im) != AIM_OK)
                    continue;
                double trial_energy = 0.0, trial_residual = 0.0, trial_zero_residual = 0.0;
                rc = aim_kr_ci_energy_residual(
                    n_determinants, spec->n_states, hamiltonian_re, hamiltonian_im,
                    trial_ci_re, trial_ci_im, weights, numerical_tol, &trial_energy, &trial_residual);
                if (rc == AIM_OK)
                    rc = aim_kr_ci_zero_weight_residual(
                        n_determinants, spec->n_states, hamiltonian_re, hamiltonian_im,
                        trial_ci_re, trial_ci_im, weights, &trial_zero_residual);
                double trial_energy_change = NAN, trial_energy_roundoff = INFINITY;
                if (rc == AIM_OK)
                    rc = aim_gasscf_kr_ci_energy_change(
                        n_determinants, spec->n_states, hamiltonian_re, hamiltonian_im,
                        hamiltonian_re, hamiltonian_im, ci_re, ci_im, trial_ci_re, trial_ci_im,
                        weights, &trial_energy_change, &trial_energy_roundoff);
                if (rc != AIM_OK) continue;
                AIM_KR_JOINT_DIAG("stage=zero_root_trial iteration=%d backtrack=%d alpha=%.17g "
                                  "raw_difference=%.17g stable_delta=%.17g delta_bound=%.17g "
                                  "weighted_residual=%.17g zero_residual=%.17g\n",
                                  iteration, backtrack, alpha, current_energy - trial_energy,
                                  trial_energy_change, trial_energy_roundoff, trial_residual, trial_zero_residual);
                if (trial_energy_change > trial_energy_roundoff ||
                    trial_residual > current_residual + residual_tol ||
                    trial_zero_residual >= current_zero_residual - numerical_tol * fmax(1.0, current_zero_residual))
                    continue;
                memcpy(ci_re, trial_ci_re, nvec * sizeof(double));
                memcpy(ci_im, trial_ci_im, nvec * sizeof(double));
                current_energy = trial_energy;
                current_residual = trial_residual;
                current_zero_residual = trial_zero_residual;
                report_out->ci_stiefel_residual_norm = current_residual;
                report_out->zero_weight_root_residual_norm = current_zero_residual;
                report_out->weighted_energy_ha = current_energy + nuclear_repulsion_ha;
                report_out->energy_change_ha = report_out->weighted_energy_ha - report_out->initial_weighted_energy_ha;
                report_out->last_ci_step_norm = alpha * sqrt(zero_step_norm2);
                report_out->accepted_trust_radius = trust;
                report_out->iterations = ++accepted;
                correction_accepted = 1;
                break;
            }
            if (!correction_accepted) {
                rc = AIM_ERR_CONVERGE;
                snprintf(report_out->detail, sizeof(report_out->detail), "%s", "zero-weight root residual correction failed the exact stationary trial checks");
                goto solve_done;
            }
            if (current_residual <= residual_tol && current_zero_residual <= residual_tol) {
                report_out->converged = 1;
                report_out->status = AIM_OK;
                report_out->joint_gradient_norm = 0.0;
                snprintf(report_out->detail, sizeof(report_out->detail), "%s", "zero-weight root residual correction completed the finite-group-restricted stationary bundle");
                rc = AIM_OK;
                goto solve_done;
            }
            if (iteration == max_iterations) {
                rc = AIM_ERR_CONVERGE;
                snprintf(report_out->detail, sizeof(report_out->detail), "%s", "zero-weight root residual correction reached the macroiteration limit");
                goto solve_done;
            }
            continue;
        }
        double gradient_norm = INFINITY, predicted_reduction = 0.0, regularization_shift = 0.0;
        aim_gasscf_kr_model_report model_report = {0.0, 0.0, 0.0};
        rc = aim_gasscf_kr_joint_step_from_operator(
            n_spinors, n_determinants, spec->n_states, n_orbital, n_ci_tangents,
            spinor_time_reverse_partner, spinor_time_reverse_phase_re, spinor_time_reverse_phase_im,
            determinants, current_h_re, current_h_im, current_g_re, current_g_im,
            orbital_space_basis_re, orbital_space_basis_im, root_partner, root_phase_re, root_phase_im,
            ci_re, ci_im, weights, ci_tangent_re, ci_tangent_im, degeneracy_tol, numerical_tol,
            trust, orbital_step, n_ci_tangents > 0 ? ci_step_re : NULL,
            n_ci_tangents > 0 ? ci_step_im : NULL, &gradient_norm,
            &predicted_reduction, &regularization_shift, &model_report);
        if (rc != AIM_OK) {
            snprintf(report_out->detail, sizeof(report_out->detail), "%s", "analytic coupled orbital/CI Newton system failed");
            goto solve_done;
        }
        report_out->joint_gradient_norm = gradient_norm;
        report_out->regularization_shift = regularization_shift;
        report_out->ci_stiefel_residual_norm = current_residual;
        if (gradient_norm <= grad_tol && current_residual <= residual_tol && current_zero_residual <= residual_tol) {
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
        const int zero_root_correction_only = gradient_norm <= grad_tol && current_residual <= residual_tol &&
                                              current_zero_residual > residual_tol;
        if (zero_root_correction_only) {
            /* This branch repairs only omitted zero-weight eigen-residuals.
             * Discard any numerically small weighted Newton proposal so the
             * positive-root projector and orbital Hamiltonian stay fixed. */
            if (n_orbital > 0)
                memset(orbital_step, 0, (size_t)n_orbital * sizeof(double));
            memset(ci_step_re, 0, nvec * sizeof(double));
            memset(ci_step_im, 0, nvec * sizeof(double));
        }
        if (!(predicted_reduction > model_report.roundoff_bound) && !zero_root_correction_only) {
            AIM_KR_JOINT_DIAG("stage=solver_no_positive_reduction iteration=%d gradient=%.17g "
                              "gradient_tol=%.17g prediction=%.17g model_roundoff=%.17g "
                              "linear=%.17g quadratic=%.17g shift=%.17g "
                              "trust=%.17g residual=%.17g residual_tol=%.17g zero_residual=%.17g "
                              "initial_energy=%.17g current_energy=%.17g energy_change=%.17g "
                              "accepted=%d rejected=%d last_orbital_step=%.17g last_ci_step=%.17g\n",
                              iteration, gradient_norm, grad_tol, predicted_reduction,
                              model_report.roundoff_bound, model_report.linear_term,
                              model_report.quadratic_term, regularization_shift, trust,
                              current_residual, residual_tol,
                              current_zero_residual, initial_electronic_energy, current_energy,
                              current_energy - initial_electronic_energy, accepted,
                              report_out->rejected_trials, report_out->last_orbital_step_norm,
                              report_out->last_ci_step_norm);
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
        /* Zero-weight roots do not enter the weighted objective Hessian.
         * Their exact linearized eigen-equations form a dependent CP block:
         * back-substitute against this same orbital/bundle proposal before
         * the single Stiefel retraction. The reported quadratic prediction is
         * scoped to the weighted tangent; the full retracted trial is gated
         * below by its independently evaluated stable energy delta/residual. */
        double zero_linear_residual = 0.0;
        rc = aim_gasscf_kr_operator_direction(
            n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re,
            spinor_time_reverse_phase_im, current_h_re, current_h_im, current_g_re, current_g_im,
            generator_re, generator_im, numerical_tol, orbital_dh_re, orbital_dh_im,
            orbital_dg_re, orbital_dg_im);
        if (rc == AIM_OK)
            rc = aim_gasscf_kr_ci_build_hamiltonian(
                n_spinors, n_determinants, determinants, orbital_dh_re, orbital_dh_im,
                orbital_dg_re, orbital_dg_im, numerical_tol,
                orbital_delta_hamiltonian_re, orbital_delta_hamiltonian_im);
        if (rc == AIM_OK)
            rc = aim_gasscf_kr_ci_zero_weight_cp(
                n_determinants, spec->n_states, hamiltonian_re, hamiltonian_im,
                orbital_delta_hamiltonian_re, orbital_delta_hamiltonian_im,
                ci_re, ci_im, ci_step_re, ci_step_im, weights, degeneracy_tol, numerical_tol,
                zero_response_re, zero_response_im, &zero_linear_residual);
        if (rc != AIM_OK || !isfinite(zero_linear_residual)) {
            if (rc == AIM_OK) rc = AIM_ERR_UNSUPPORTED;
            snprintf(report_out->detail, sizeof(report_out->detail), "%s", "analytic zero-weight external-root CP solve is singular or violates the resolved root gauge");
            goto solve_done;
        }
        for (size_t ix = 0u; ix < nvec; ++ix) {
            ci_step_re[ix] += zero_response_re[ix];
            ci_step_im[ix] += zero_response_im[ix];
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
            if (zero_root_correction_only) {
                memset(unitary_step_re, 0, n2 * sizeof(double));
                memset(unitary_step_im, 0, n2 * sizeof(double));
                for (int32_t i = 0; i < n_spinors; ++i)
                    unitary_step_re[aim_kr_i2(ns, (size_t)i, (size_t)i)] = 1.0;
                memcpy(trial_h_re, current_h_re, n2 * sizeof(double));
                memcpy(trial_h_im, current_h_im, n2 * sizeof(double));
                memcpy(trial_g_re, current_g_re, n4 * sizeof(double));
                memcpy(trial_g_im, current_g_im, n4 * sizeof(double));
                memcpy(trial_hamiltonian_re, hamiltonian_re, nd2 * sizeof(double));
                memcpy(trial_hamiltonian_im, hamiltonian_im, nd2 * sizeof(double));
                memcpy(trial_hamiltonian_term_abs_l1, hamiltonian_term_abs_l1, nd2 * sizeof(double));
            } else {
                rc = aim_gasscf_kr_orbital_retract_transform(
                    n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re,
                    spinor_time_reverse_phase_im, generator_re, generator_im,
                    current_h_re, current_h_im, current_g_re, current_g_im, numerical_tol,
                    unitary_step_re, unitary_step_im, trial_h_re, trial_h_im, trial_g_re, trial_g_im);
                if (rc != AIM_OK) {
                    if (rc == AIM_ERR_PRECISION || rc == AIM_ERR_CONVERGE) { ++report_out->rejected_trials; continue; }
                    goto solve_done;
                }
                if (aim_kr_group_commutator_defect(n_spinors, group->n_elements,
                                                    group->matrix_re, group->matrix_im,
                                                    unitary_step_re, unitary_step_im) > numerical_tol * 16.0) {
                    ++report_out->rejected_trials;
                    continue;
                }
            }
            rc = aim_gasscf_kr_ci_stiefel_retract(
                n_determinants, spec->n_states, time_reversal_square, det_partner, det_phase_re, det_phase_im,
                root_partner, root_phase_re, root_phase_im, ci_re, ci_im, ci_step_re, ci_step_im,
                alpha, numerical_tol, trial_ci_re, trial_ci_im);
            if (rc != AIM_OK) {
                ++report_out->rejected_trials;
                continue;
            }
            if (!zero_root_correction_only) {
                rc = aim_kr_ci_build_hamiltonian_impl(
                    n_spinors, n_determinants, determinants, trial_h_re, trial_h_im,
                    trial_g_re, trial_g_im, numerical_tol, trial_hamiltonian_re, trial_hamiltonian_im,
                    trial_hamiltonian_term_abs_l1);
                if (rc != AIM_OK) {
                    ++report_out->rejected_trials;
                    continue;
                }
            }
            if (aim_kr_group_hamiltonian_defect(n_determinants, group->n_elements,
                                                det_group_re, det_group_im,
                                                trial_hamiltonian_re, trial_hamiltonian_im) >
                numerical_tol * group_h_scale * (double)(n_determinants + 1) ||
                aim_kr_group_ci_root_representations(n_determinants, spec->n_states,
                                                      group->n_elements, det_group_re, det_group_im,
                                                      trial_ci_re, trial_ci_im, weights, numerical_tol,
                                                      root_group_re, root_group_im) != AIM_OK) {
                ++report_out->rejected_trials;
                continue;
            }
            double trial_electronic_energy = 0.0, trial_residual = 0.0, trial_zero_residual = 0.0;
            rc = aim_kr_ci_energy_residual(n_determinants, spec->n_states,
                                            trial_hamiltonian_re, trial_hamiltonian_im,
                                            trial_ci_re, trial_ci_im, weights, numerical_tol,
                                            &trial_electronic_energy, &trial_residual);
            if (rc == AIM_OK)
                rc = aim_kr_ci_zero_weight_residual(n_determinants, spec->n_states,
                                                    trial_hamiltonian_re, trial_hamiltonian_im,
                                                    trial_ci_re, trial_ci_im, weights,
                                                    &trial_zero_residual);
            if (rc != AIM_OK) { ++report_out->rejected_trials; continue; }
            double trial_energy_change = NAN, trial_energy_roundoff = INFINITY;
            rc = aim_gasscf_kr_ci_energy_change(
                n_determinants, spec->n_states, hamiltonian_re, hamiltonian_im,
                trial_hamiltonian_re, trial_hamiltonian_im, ci_re, ci_im,
                trial_ci_re, trial_ci_im, weights, &trial_energy_change, &trial_energy_roundoff);
            double base_build_roundoff = 0.0, trial_build_roundoff = 0.0;
            double trial_transform_roundoff = 0.0;
            if (rc == AIM_OK && !zero_root_correction_only)
                rc = aim_kr_ci_hamiltonian_build_roundoff_bound(
                    n_spinors, spec->n_electrons, n_determinants, spec->n_states,
                    hamiltonian_term_abs_l1, ci_re, ci_im, weights, &base_build_roundoff);
            if (rc == AIM_OK && !zero_root_correction_only)
                rc = aim_kr_ci_hamiltonian_build_roundoff_bound(
                    n_spinors, spec->n_electrons, n_determinants, spec->n_states,
                    trial_hamiltonian_term_abs_l1, trial_ci_re, trial_ci_im,
                    weights, &trial_build_roundoff);
            if (rc == AIM_OK && !zero_root_correction_only)
                rc = aim_kr_ci_orbital_transform_roundoff_bound(
                    n_spinors, spec->n_electrons, n_determinants, spec->n_states,
                    current_h_re, current_h_im, current_g_re, current_g_im,
                    unitary_step_re, unitary_step_im, trial_ci_re, trial_ci_im,
                    weights, &trial_transform_roundoff);
            if (rc == AIM_OK) {
                trial_energy_roundoff = aim_kr_positive_upper_add(
                    trial_energy_roundoff,
                    aim_kr_positive_upper_add(
                        aim_kr_positive_upper_add(base_build_roundoff, trial_build_roundoff),
                        trial_transform_roundoff));
                if (!isfinite(trial_energy_roundoff)) rc = AIM_ERR_PRECISION;
            }
            double scaled_prediction = NAN, scaled_prediction_roundoff = INFINITY;
            if (rc == AIM_OK && zero_root_correction_only) {
                scaled_prediction = 0.0;
                scaled_prediction_roundoff = 0.0;
            } else if (rc == AIM_OK)
                rc = aim_gasscf_kr_model_scaled_prediction(
                    model_report.linear_term, model_report.quadratic_term,
                    model_report.roundoff_bound, alpha,
                    &scaled_prediction, &scaled_prediction_roundoff);
            if (rc != AIM_OK) { ++report_out->rejected_trials; continue; }
            const double actual_reduction = -trial_energy_change;
            const double rho = scaled_prediction > 0.0 ? actual_reduction / scaled_prediction : -INFINITY;
            const double rho_lower =
                actual_reduction > trial_energy_roundoff && scaled_prediction + scaled_prediction_roundoff > 0.0
                ? (actual_reduction - trial_energy_roundoff) /
                  (scaled_prediction + scaled_prediction_roundoff) : -INFINITY;
            const double hnorm = aim_kr_max_abs(nd2, hamiltonian_re, hamiltonian_im) * sqrt((double)nd2);
            const double trial_hnorm = aim_kr_max_abs(nd2, trial_hamiltonian_re, trial_hamiltonian_im) * sqrt((double)nd2);
            const double delta_h_norm = aim_kr_complex_difference_norm(
                nd2, hamiltonian_re, hamiltonian_im, trial_hamiltonian_re, trial_hamiltonian_im);
            const double delta_ci_norm = aim_kr_complex_difference_norm(
                nvec, ci_re, ci_im, trial_ci_re, trial_ci_im);
            const double residual_allowance = 2.0 * delta_h_norm +
                4.0 * fmax(hnorm, trial_hnorm) * delta_ci_norm + numerical_tol;
            const int energy_step_accepted = zero_root_correction_only
                ? (trial_energy_change <= trial_energy_roundoff &&
                   trial_zero_residual < current_zero_residual - numerical_tol * fmax(1.0, current_zero_residual))
                : (actual_reduction > trial_energy_roundoff &&
                   scaled_prediction > scaled_prediction_roundoff && rho_lower >= 0.05);
            AIM_KR_JOINT_DIAG("stage=trial_energy_change iteration=%d backtrack=%d alpha=%.17g "
                              "raw_difference=%.17g stable_delta=%.17g delta_bound=%.17g "
                              "base_build_bound=%.17g trial_build_bound=%.17g transform_bound=%.17g "
                              "reduction=%.17g model_prediction=%.17g model_bound=%.17g "
                              "model_scope=weighted_tangent rho=%.17g rho_lower=%.17g zero_only=%d\n",
                              iteration, backtrack, alpha, current_energy - trial_electronic_energy,
                              trial_energy_change, trial_energy_roundoff, base_build_roundoff,
                              trial_build_roundoff, trial_transform_roundoff, actual_reduction,
                              scaled_prediction, scaled_prediction_roundoff, rho, rho_lower,
                              zero_root_correction_only);
            if (!energy_step_accepted || trial_residual > current_residual + residual_allowance ||
                trial_zero_residual > current_zero_residual + residual_allowance) {
                ++report_out->rejected_trials;
                continue;
            }
            if (!zero_root_correction_only) {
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
                memcpy(hamiltonian_term_abs_l1, trial_hamiltonian_term_abs_l1, nd2 * sizeof(double));
            }
            memcpy(ci_re, trial_ci_re, nvec * sizeof(double));
            memcpy(ci_im, trial_ci_im, nvec * sizeof(double));
            current_energy = trial_electronic_energy;
            current_residual = trial_residual;
            current_zero_residual = trial_zero_residual;
            report_out->joint_gradient_norm = gradient_norm;
            report_out->ci_stiefel_residual_norm = current_residual;
            report_out->zero_weight_root_residual_norm = current_zero_residual;
            report_out->weighted_energy_ha = current_energy + nuclear_repulsion_ha;
            report_out->energy_change_ha = report_out->weighted_energy_ha - report_out->initial_weighted_energy_ha;
            report_out->accepted_trust_radius = trust;
            report_out->last_orbital_step_norm = alpha * sqrt(orbital_coordinate_norm2);
            report_out->last_ci_step_norm = alpha * sqrt(ci_step_norm2);
            report_out->iterations = ++accepted;
            if (zero_root_correction_only) {
                if (alpha < 1.0) trust = fmax(1e-8, 0.5 * trust);
            } else if (rho < 0.25) trust = fmax(1e-8, 0.5 * trust);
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
    free(hamiltonian_term_abs_l1); free(trial_hamiltonian_term_abs_l1);
    free(ci_re); free(ci_im); free(trial_ci_re); free(trial_ci_im); free(ci_step_re); free(ci_step_im);
    free(zero_response_re); free(zero_response_im);
    free(orbital_dh_re); free(orbital_dh_im); free(orbital_dg_re); free(orbital_dg_im);
    free(orbital_delta_hamiltonian_re); free(orbital_delta_hamiltonian_im);
    free(unitary_step_re); free(unitary_step_im); free(unitary_total_re); free(unitary_total_im);
    free(unitary_next_re); free(unitary_next_im); free(generator_re); free(generator_im);
    free(orbital_step);
    free(root_partner); free(root_phase_re); free(root_phase_im);
    free(det_group_re); free(det_group_im); free(root_group_re); free(root_group_im);
    free(orbital_space_basis_re); free(orbital_space_basis_im); free(ci_tangent_re); free(ci_tangent_im);
    free(determinants);
    return rc;
}

int32_t aim_gasscf_kr_solve_operator_group(
    int32_t operator_kind, int32_t positive_energy_asserted, int32_t fixed_projector_rank,
    int32_t kinetic_balance, int32_t normalization_verified, double overlap_defect,
    double normalization_tolerance, double nuclear_repulsion_ha, int32_t n_spinors,
    const int32_t *spinor_time_reverse_partner, const double *spinor_time_reverse_phase_re,
    const double *spinor_time_reverse_phase_im, int32_t n_kramers_pairs,
    const int32_t *pair_first_spinor, const int32_t *pair_second_spinor, const int32_t *pair_space,
    const aim_gasscf_kr_group_action *group, const double *h_re, const double *h_im,
    const double *g_re, const double *g_im, const aim_gasscf_kr_operator_spec *spec,
    const double *weights, uint64_t *determinants_out, double *orbital_unitary_re_out,
    double *orbital_unitary_im_out, double *ci_re_out, double *ci_im_out,
    int32_t *root_time_reverse_partner_out, double *root_time_reverse_phase_re_out,
    double *root_time_reverse_phase_im_out, aim_gasscf_kr_operator_report *report_out)
{
    return aim_kr_solve_operator_group_impl(
        operator_kind, positive_energy_asserted, fixed_projector_rank, kinetic_balance,
        normalization_verified, overlap_defect, normalization_tolerance, nuclear_repulsion_ha,
        n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re,
        spinor_time_reverse_phase_im, n_kramers_pairs, pair_first_spinor, pair_second_spinor,
        pair_space, group, h_re, h_im, g_re, g_im, spec, weights, determinants_out,
        orbital_unitary_re_out, orbital_unitary_im_out, ci_re_out, ci_im_out,
        root_time_reverse_partner_out, root_time_reverse_phase_re_out,
        root_time_reverse_phase_im_out, report_out);
}

int32_t aim_gasscf_kr_solve_operator(
    int32_t operator_kind, int32_t positive_energy_asserted, int32_t fixed_projector_rank,
    int32_t kinetic_balance, int32_t normalization_verified, double overlap_defect,
    double normalization_tolerance, double nuclear_repulsion_ha, int32_t n_spinors,
    const int32_t *spinor_time_reverse_partner, const double *spinor_time_reverse_phase_re,
    const double *spinor_time_reverse_phase_im, int32_t n_kramers_pairs,
    const int32_t *pair_first_spinor, const int32_t *pair_second_spinor, const int32_t *pair_space,
    const double *h_re, const double *h_im, const double *g_re, const double *g_im,
    const aim_gasscf_kr_operator_spec *spec, const double *weights, uint64_t *determinants_out,
    double *orbital_unitary_re_out, double *orbital_unitary_im_out, double *ci_re_out, double *ci_im_out,
    int32_t *root_time_reverse_partner_out, double *root_time_reverse_phase_re_out,
    double *root_time_reverse_phase_im_out, aim_gasscf_kr_operator_report *report_out)
{
    if (n_spinors < 2 || n_spinors > 32)
        return aim_kr_solve_report_error(report_out, AIM_ERR_ARG, "C1 KR adapter supports 2 through 32 spinors");
    double compact_re[32 * 32] = {0.0}, compact_im[32 * 32] = {0.0};
    for (int32_t i = 0; i < n_spinors && i < 32; ++i)
        compact_re[(size_t)i * (size_t)n_spinors + (size_t)i] = 1.0;
    const int32_t product[1] = {0};
    const aim_gasscf_kr_group_action group = {1, product, compact_re, compact_im};
    return aim_gasscf_kr_solve_operator_group(
        operator_kind, positive_energy_asserted, fixed_projector_rank, kinetic_balance,
        normalization_verified, overlap_defect, normalization_tolerance, nuclear_repulsion_ha,
        n_spinors, spinor_time_reverse_partner, spinor_time_reverse_phase_re,
        spinor_time_reverse_phase_im, n_kramers_pairs, pair_first_spinor, pair_second_spinor,
        pair_space, &group, h_re, h_im, g_re, g_im, spec, weights, determinants_out,
        orbital_unitary_re_out, orbital_unitary_im_out, ci_re_out, ci_im_out,
        root_time_reverse_partner_out, root_time_reverse_phase_re_out,
        root_time_reverse_phase_im_out, report_out);
}

static double aim_kr_native_nuclear_repulsion(const aim_wfn *molecule)
{
    if (!molecule || molecule->n_atoms < 1 || !molecule->atomic_Z || !molecule->atom_xyz) return NAN;
    double energy = 0.0;
    for (int32_t a = 0; a < molecule->n_atoms; ++a)
        for (int32_t b = 0; b < a; ++b) {
            const double dx = molecule->atom_xyz[3 * a] - molecule->atom_xyz[3 * b];
            const double dy = molecule->atom_xyz[3 * a + 1] - molecule->atom_xyz[3 * b + 1];
            const double dz = molecule->atom_xyz[3 * a + 2] - molecule->atom_xyz[3 * b + 2];
            const double r = sqrt(dx * dx + dy * dy + dz * dz);
            if (!(r > 0.0) || !isfinite(r)) return NAN;
            const double za = aim_wfn_nuclear_zeta(molecule, a);
            const double zb = aim_wfn_nuclear_zeta(molecule, b);
            double zeff = 0.0;
            if (za > 0.0 && zb > 0.0) zeff = za * zb / (za + zb);
            else if (za > 0.0) zeff = za;
            else if (zb > 0.0) zeff = zb;
            const double radial = zeff > 0.0 ? erf(sqrt(zeff) * r) / r : 1.0 / r;
            energy += molecule->atomic_Z[a] * molecule->atomic_Z[b] * radial;
        }
    return isfinite(energy) ? energy : NAN;
}

static int32_t aim_kr_native_span_output_is_empty(const aim_4c_native_span *span)
{
    if (!span) return 0;
    return span->molecule == NULL && span->terms == NULL && span->coefficient_re == NULL &&
           span->coefficient_im == NULL && span->orbital_energies_ha == NULL &&
           span->time_reverse_partner == NULL && span->time_reverse_phase_re == NULL &&
           span->time_reverse_phase_im == NULL && span->spatial_group.ops == NULL &&
           span->spatial_group.atom_perm_buf == NULL && span->double_group.spatial_product == NULL &&
           span->double_group.lift_cocycle == NULL && span->double_group.product == NULL &&
           span->double_group.inverse == NULL && span->double_group.spatial_index == NULL &&
           span->double_group.central_sign == NULL && span->double_group.matrix_re == NULL &&
           span->double_group.matrix_im == NULL && span->span.terms == NULL &&
           span->span.coefficient_re == NULL && span->span.coefficient_im == NULL &&
           span->span.time_reverse_partner == NULL && span->span.time_reverse_phase_re == NULL &&
           span->span.time_reverse_phase_im == NULL && span->span.source_spinor_index == NULL &&
           span->span.span_source == NULL && span->molecule == NULL && span->spatial_group.n_ops == 0 &&
           span->double_group.n_elements == 0;
}

static int32_t aim_kr_spinor_integrals_output_is_empty(const aim_4c_spinor_integrals *integrals)
{
    if (!integrals) return 0;
    return integrals->atomic_Z == NULL && integrals->atom_xyz == NULL && integrals->nuclear_zeta == NULL &&
           integrals->time_reverse_partner == NULL && integrals->time_reverse_phase_re == NULL &&
           integrals->time_reverse_phase_im == NULL && integrals->source_spinor_index == NULL &&
           integrals->h_re == NULL && integrals->h_im == NULL && integrals->g_re == NULL &&
           integrals->g_im == NULL;
}

int32_t aim_gasscf_kr_native_group_check(const aim_4c_native_span *span)
{
    if (!span) return AIM_ERR_ARG;
    const aim_4c_native_span_certificate *cert = &span->certificate;
    const int32_t n = cert->n_geometry_operations;
    /* The span retains a subset of geometry operations. Equality of the
     * cardinalities therefore requires every detected operation to survive.
     * A manufactured identity after a failed detection has count zero. */
    if (n < 1 || n > AIM_SYM_MAX_OPS || cert->n_certified_spatial_operations != n ||
        cert->n_spatial_operations != n || span->spatial_group.n_ops != n ||
        !span->spatial_group.ops || !isfinite(cert->symmetry_leakage) ||
        span->double_group.n_spatial != n || span->double_group.n_elements != 2 * n ||
        cert->n_double_group_elements != 2 * n || !span->double_group.product ||
        !span->double_group.spatial_index || !span->double_group.central_sign)
        return AIM_ERR_UNSUPPORTED;
    return AIM_OK;
}

typedef struct aim_kr_native_corep_plan {
    aim_sym_rep *rep;
    int32_t *irrep;
    int32_t *first_root;
    int32_t *state_count;
    int64_t *ordinal;
} aim_kr_native_corep_plan;

static void aim_kr_native_corep_plan_free(aim_kr_native_corep_plan *plan)
{
    if (!plan) return;
    aim_sym_rep_destroy(plan->rep);
    free(plan->irrep);
    free(plan->first_root);
    free(plan->state_count);
    free(plan->ordinal);
    memset(plan, 0, sizeof(*plan));
}

static int32_t aim_kr_native_corep_plan_create(
    const aim_4c_native_span *native, const aim_gasscf_ensemble_spec *states,
    const aim_gasscf_kr_operator_spec *operator_spec, double tolerance,
    aim_kr_native_corep_plan *plan_out)
{
    if (!native || !states || !operator_spec || !plan_out || !isfinite(tolerance) || !(tolerance > 0.0))
        return AIM_ERR_ARG;
    memset(plan_out, 0, sizeof(*plan_out));
    const size_t count = aim_gasscf_ensemble_spec_corepresentation_count_internal(states);
    if (count == 0u) return AIM_OK;
    if (count > (size_t)INT32_MAX || count > SIZE_MAX / sizeof(int32_t) ||
        aim_gasscf_ensemble_spec_state_count(states) != (size_t)operator_spec->n_states)
        return AIM_ERR_UNSUPPORTED;
    int32_t rc = aim_sym_double_group_real_irreps(&native->double_group, tolerance, &plan_out->rep);
    if (rc != AIM_OK) { aim_kr_native_corep_plan_free(plan_out); return rc; }
    plan_out->irrep = (int32_t *)malloc(count * sizeof(*plan_out->irrep));
    plan_out->first_root = (int32_t *)malloc(count * sizeof(*plan_out->first_root));
    plan_out->state_count = (int32_t *)malloc(count * sizeof(*plan_out->state_count));
    plan_out->ordinal = (int64_t *)malloc(count * sizeof(*plan_out->ordinal));
    if (!plan_out->irrep || !plan_out->first_root || !plan_out->state_count || !plan_out->ordinal) {
        aim_kr_native_corep_plan_free(plan_out);
        return AIM_ERR_NOMEM;
    }
    char group_identity[32];
    const int group_chars = snprintf(group_identity, sizeof(group_identity), "AIM-double:%s",
                                     native->spatial_group.schoenflies);
    if (group_chars < 0 || (size_t)group_chars >= sizeof(group_identity)) {
        aim_kr_native_corep_plan_free(plan_out);
        return AIM_ERR_RANGE;
    }
    const int32_t expected_t2 = (operator_spec->n_electrons & 1) ? -1 : 1;
    int32_t next_root = 0;
    for (size_t bundle = 0u; bundle < count && rc == AIM_OK; ++bundle) {
        aim_gasscf_corep_request_internal request;
        size_t first = 0u, state_count = 0u;
        rc = aim_gasscf_ensemble_spec_corepresentation_request_internal(states, bundle, &request);
        if (rc == AIM_OK) rc = aim_gasscf_ensemble_spec_corepresentation_state_range_internal(
            states, bundle, &first, &state_count);
        if (rc != AIM_OK) break;
        if (!request.double_group || !request.symmetry_fingerprint || !request.corepresentation ||
            strcmp(request.double_group, group_identity) != 0 || first != (size_t)next_root ||
            state_count != (size_t)request.state_count || request.time_reversal_square != expected_t2 ||
            request.central_character != expected_t2 || request.multiplet_ordinal < 0 ||
            state_count > (size_t)(operator_spec->n_states - next_root)) {
            rc = AIM_ERR_UNSUPPORTED;
            break;
        }
        int32_t irrep = -1;
        rc = aim_sym_rep_resolve_identity(plan_out->rep, request.symmetry_fingerprint,
            request.corepresentation, request.real_irrep_dimension, request.real_irrep_dimension, &irrep);
        if (rc != AIM_OK) { rc = AIM_ERR_UNSUPPORTED; break; }
        const int32_t dimension = aim_sym_rep_irrep_dim(plan_out->rep, irrep);
        const int32_t schur = aim_sym_rep_irrep_schur_dim(plan_out->rep, irrep);
        double central_character = NAN;
        rc = aim_sym_rep_character(plan_out->rep, irrep, native->double_group.central_element, &central_character);
        int32_t expected_state_count = 0;
        if (rc == AIM_OK) rc = aim_kr_corepresentation_state_count(dimension, schur, expected_t2,
                                                                    &expected_state_count);
        if (rc != AIM_OK || dimension != request.real_irrep_dimension || schur != request.schur_dimension ||
            !isfinite(central_character) ||
            fabs(central_character / (double)dimension - (double)expected_t2) > 100.0 * tolerance ||
            request.state_count != expected_state_count) {
            rc = AIM_ERR_UNSUPPORTED;
            break;
        }
        plan_out->irrep[bundle] = irrep;
        plan_out->first_root[bundle] = next_root;
        plan_out->state_count[bundle] = expected_state_count;
        plan_out->ordinal[bundle] = request.multiplet_ordinal;
        const double first_weight = aim_gasscf_ensemble_spec_normalized_weight(states, first);
        for (size_t member = 0u; member < state_count; ++member) {
            if (aim_gasscf_ensemble_spec_state_corepresentation_index_internal(states, first + member) !=
                    (int32_t)bundle ||
                fabs(aim_gasscf_ensemble_spec_normalized_weight(states, first + member) - first_weight) > tolerance) {
                rc = AIM_ERR_UNSUPPORTED;
                break;
            }
        }
        next_root += expected_state_count;
    }
    if (rc == AIM_OK && next_root != operator_spec->n_states) rc = AIM_ERR_UNSUPPORTED;
    if (rc != AIM_OK) { aim_kr_native_corep_plan_free(plan_out); return rc; }
    return AIM_OK;
}

int32_t aim_gasscf_kr_native_solve(
    const aim_ctx *ctx, int32_t n_atoms, const double *nuclear_charges,
    const double *atom_xyz_bohr, const aim_4c_native_span_options *span_options,
    int32_t operator_kind, int32_t pair_space_count, const int32_t *pair_space,
    const aim_gasscf_kr_operator_spec *spec, const aim_gasscf_ensemble_spec *states,
    const double *weights,
    uint64_t *determinants_out, double *orbital_unitary_re_out,
    double *orbital_unitary_im_out, double *ci_re_out, double *ci_im_out,
    int32_t *root_time_reverse_partner_out, double *root_time_reverse_phase_re_out,
    double *root_time_reverse_phase_im_out, aim_4c_native_span_certificate *certificate_out,
    aim_4c_native_span *native_span_out, aim_4c_spinor_integrals *integrals_out,
    aim_gasscf_kr_operator_report *report_out)
{
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (certificate_out) memset(certificate_out, 0, sizeof(*certificate_out));
    if (!report_out || !spec || !weights || pair_space_count < 1 || !pair_space || !determinants_out ||
        !orbital_unitary_re_out || !orbital_unitary_im_out || !ci_re_out || !ci_im_out ||
        !root_time_reverse_partner_out || !root_time_reverse_phase_re_out || !root_time_reverse_phase_im_out ||
        !aim_kr_native_span_output_is_empty(native_span_out) ||
        !aim_kr_spinor_integrals_output_is_empty(integrals_out))
        return aim_kr_solve_report_error(report_out, AIM_ERR_ARG, "invalid native KR-SA-GASSCF request");
    aim_4c_native_span native;
    aim_4c_spinor_integrals integrals;
    memset(&native, 0, sizeof(native));
    memset(&integrals, 0, sizeof(integrals));
    int32_t *pair_first = NULL, *pair_second = NULL;
    double *group_re = NULL, *group_im = NULL;
    aim_kr_native_corep_plan corep_plan;
    memset(&corep_plan, 0, sizeof(corep_plan));
    int32_t rc = aim_4c_native_span_build(ctx, n_atoms, nuclear_charges, atom_xyz_bohr,
                                          span_options, &native);
    if (rc != AIM_OK) {
        aim_kr_solve_report_error(report_out, rc, "native RKB positive-energy span construction failed");
        goto native_cleanup;
    }
    if (certificate_out) *certificate_out = native.certificate;
    if (native.certificate.n_spinors < 2 || native.certificate.n_kramers_pairs != native.certificate.n_spinors / 2 ||
        !native.time_reverse_partner || !native.time_reverse_phase_re || !native.time_reverse_phase_im ||
        aim_gasscf_kr_native_group_check(&native) != AIM_OK) {
        rc = AIM_ERR_UNSUPPORTED;
        aim_kr_solve_report_error(report_out, rc, "native RKB owner lacks a complete finite double-group/Kramers certificate");
        goto native_cleanup;
    }
    if (spec->max_determinants < 1 || spec->max_determinants > 128 || native.certificate.n_spinors > 32) {
        rc = AIM_ERR_UNSUPPORTED;
        aim_kr_solve_report_error(report_out, rc, "native positive span exceeds the bounded coupled KR determinant slice");
        goto native_cleanup;
    }
    const int32_t npair = native.certificate.n_kramers_pairs;
    if (pair_space_count != npair) {
        rc = AIM_ERR_ARG;
        aim_kr_solve_report_error(report_out, rc, "pair-space length does not match the native Kramers pair count");
        goto native_cleanup;
    }
    rc = aim_4c_spinor_integrals_build(native.molecule, &native.span, operator_kind, &integrals);
    if (rc != AIM_OK) {
        aim_kr_solve_report_error(report_out, rc, "exact no-pair DC/DCG/DCB spinor integral construction failed");
        goto native_cleanup;
    }
    const int32_t n = integrals.n_spinors;
    const int32_t ng = native.double_group.n_elements;
    const size_t n2 = (size_t)n * (size_t)n;
    if (n != native.certificate.n_spinors || integrals.fixed_projector_rank != n ||
        integrals.positive_energy_asserted != 1 || integrals.kinetic_balance != AIM_4C_KB_RKB ||
        integrals.normalization_verified != 1 || integrals.n_kramers_pairs != npair ||
        native.certificate.kinetic_balance != AIM_4C_KB_RKB || native.certificate.normalization_verified != 1 ||
        (size_t)ng > SIZE_MAX / n2 / sizeof(double)) {
        rc = AIM_ERR_UNSUPPORTED;
        aim_kr_solve_report_error(report_out, rc, "native no-pair operator failed the RKB positive-span certificate");
        goto native_cleanup;
    }
    pair_first = (int32_t *)malloc((size_t)npair * sizeof(int32_t));
    pair_second = (int32_t *)malloc((size_t)npair * sizeof(int32_t));
    group_re = (double *)malloc((size_t)ng * n2 * sizeof(double));
    group_im = (double *)malloc((size_t)ng * n2 * sizeof(double));
    if (!pair_first || !pair_second || !group_re || !group_im) {
        rc = AIM_ERR_NOMEM;
        aim_kr_solve_report_error(report_out, rc, "native KR group action allocation failed");
        goto native_cleanup;
    }
    int32_t pair = 0;
    for (int32_t p = 0; p < n; ++p) {
        const int32_t q = native.time_reverse_partner[p];
        if (q < 0 || q >= n || native.time_reverse_partner[q] != p || q == p) {
            rc = AIM_ERR_UNSUPPORTED;
            aim_kr_solve_report_error(report_out, rc, "native span Kramers partner map is not a complete involution");
            goto native_cleanup;
        }
        if (q > p) {
            if (pair >= npair) {
                rc = AIM_ERR_PRECISION;
                goto native_cleanup;
            }
            pair_first[pair] = p;
            pair_second[pair] = q;
            ++pair;
        }
    }
    if (pair != npair) {
        rc = AIM_ERR_PRECISION;
        aim_kr_solve_report_error(report_out, rc, "native span does not provide exactly one representative per Kramers pair");
        goto native_cleanup;
    }
    for (int32_t g = 0; g < ng; ++g) {
        double leakage = INFINITY;
        rc = aim_4c_native_span_double_group_matrix(
            &native, g, group_re + (size_t)g * n2, group_im + (size_t)g * n2, &leakage);
        if (rc != AIM_OK || !isfinite(leakage) || leakage > integrals.normalization_tolerance * 16.0) {
            rc = rc == AIM_OK ? AIM_ERR_UNSUPPORTED : rc;
            aim_kr_solve_report_error(report_out, rc, "native positive-span double-group action leakage exceeds its certificate");
            goto native_cleanup;
        }
        native.certificate.symmetry_leakage = fmax(native.certificate.symmetry_leakage, leakage);
    }
    const aim_gasscf_kr_group_action group = {
        ng, native.double_group.product, group_re, group_im
    };
    const double symmetry_tolerance = fmax(1e-12, fmin(1e-8,
        spec->numerical_tolerance > 0.0 ? spec->numerical_tolerance : 1e-9));
    rc = aim_kr_native_corep_plan_create(&native, states, spec, symmetry_tolerance, &corep_plan);
    if (rc != AIM_OK) {
        aim_kr_solve_report_error(report_out, rc,
            "requested KR corepresentation identity does not match the exact native double-group representation");
        goto native_cleanup;
    }
    aim_gasscf_kr_operator_spec resolved_spec = *spec;
    if (corep_plan.rep) {
        resolved_spec.n_corepresentations = (int32_t)aim_gasscf_ensemble_spec_corepresentation_count_internal(states);
        resolved_spec.corepresentation_rep = corep_plan.rep;
        resolved_spec.corepresentation_irrep = corep_plan.irrep;
        resolved_spec.corepresentation_first_root = corep_plan.first_root;
        resolved_spec.corepresentation_state_count = corep_plan.state_count;
        resolved_spec.corepresentation_ordinal = corep_plan.ordinal;
    }
    const double nuclear_repulsion = aim_kr_native_nuclear_repulsion(native.molecule);
    if (!isfinite(nuclear_repulsion) || nuclear_repulsion < 0.0) {
        rc = AIM_ERR_PRECISION;
        aim_kr_solve_report_error(report_out, rc, "native nuclear charge model has no finite pair repulsion");
        goto native_cleanup;
    }
    rc = aim_gasscf_kr_solve_operator_group(
        integrals.operator_kind, integrals.positive_energy_asserted, integrals.fixed_projector_rank,
        integrals.kinetic_balance, integrals.normalization_verified, integrals.overlap_defect,
        integrals.normalization_tolerance, nuclear_repulsion, n,
        integrals.time_reverse_partner, integrals.time_reverse_phase_re, integrals.time_reverse_phase_im,
        npair, pair_first, pair_second, pair_space, &group, integrals.h_re, integrals.h_im,
        integrals.g_re, integrals.g_im, &resolved_spec, weights, determinants_out, orbital_unitary_re_out,
        orbital_unitary_im_out, ci_re_out, ci_im_out, root_time_reverse_partner_out,
        root_time_reverse_phase_re_out, root_time_reverse_phase_im_out, report_out);
    if (certificate_out) *certificate_out = native.certificate;
    if ((rc == AIM_OK || rc == AIM_ERR_CONVERGE) && report_out->n_determinants > 0) {
        *native_span_out = native;
        memset(&native, 0, sizeof(native));
        *integrals_out = integrals;
        memset(&integrals, 0, sizeof(integrals));
    }
native_cleanup:
    free(pair_first); free(pair_second); free(group_re); free(group_im);
    aim_kr_native_corep_plan_free(&corep_plan);
    aim_4c_spinor_integrals_free(&integrals);
    aim_4c_native_span_free(&native);
    return rc;
}
