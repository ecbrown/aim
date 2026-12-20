/*
 * aim_eto_mixed_jet.c — order-reduced stationary nonlinear-pencil response
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_eto_mixed_jet.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

int32_t aim_eto_mixed_partial_index(int32_t r_order, int32_t e_order, int32_t f_order)
{
    if (r_order < 0 || e_order < 0 || f_order < 0 ||
        r_order > 4 || e_order > 4 || f_order > 4 ||
        r_order + e_order + f_order > 4) return -1;
    int32_t index = 0;
    for (int32_t degree = 0; degree <= 4; ++degree) {
        for (int32_t r = 0; r <= degree; ++r) {
            for (int32_t e = 0; e <= degree - r; ++e) {
                const int32_t f = degree - r - e;
                if (r == r_order && e == e_order && f == f_order) return index;
                ++index;
            }
        }
    }
    return -1;
}

int32_t aim_eto_mixed_bivar_index(int32_t r_order, int32_t f_order)
{
    if (r_order < 0 || f_order < 0 || r_order > 4 || f_order > 4 ||
        r_order + f_order > 4) return -1;
    int32_t index = 0;
    for (int32_t degree = 0; degree <= 4; ++degree) {
        for (int32_t r = 0; r <= degree; ++r) {
            const int32_t f = degree - r;
            if (r == r_order && f == f_order) return index;
            ++index;
        }
    }
    return -1;
}

static int32_t aim_eto_mixed_decode_partial(
    int32_t index, int32_t *r_out, int32_t *e_out, int32_t *f_out)
{
    if (index < 0 || index >= AIM_ETO_MIXED_PARTIAL_COUNT || !r_out || !e_out || !f_out)
        return AIM_ERR_ARG;
    int32_t cursor = 0;
    for (int32_t degree = 0; degree <= 4; ++degree) {
        for (int32_t r = 0; r <= degree; ++r) {
            for (int32_t e = 0; e <= degree - r; ++e) {
                const int32_t f = degree - r - e;
                if (cursor == index) {
                    *r_out = r;
                    *e_out = e;
                    *f_out = f;
                    return AIM_OK;
                }
                ++cursor;
            }
        }
    }
    return AIM_ERR_RANGE;
}

static void aim_eto_mixed_decode_bivar(int32_t index, int32_t *r_out, int32_t *f_out)
{
    int32_t cursor = 0;
    for (int32_t degree = 0; degree <= 4; ++degree) {
        for (int32_t r = 0; r <= degree; ++r) {
            const int32_t f = degree - r;
            if (cursor == index) {
                *r_out = r;
                *f_out = f;
                return;
            }
            ++cursor;
        }
    }
    *r_out = *f_out = -1;
}

static void aim_eto_mixed_poly_mul(const double a[ AIM_ETO_MIXED_BIVAR_COUNT ],
                                   const double b[ AIM_ETO_MIXED_BIVAR_COUNT ],
                                   double out[ AIM_ETO_MIXED_BIVAR_COUNT ])
{
    memset(out, 0, (size_t)AIM_ETO_MIXED_BIVAR_COUNT * sizeof(double));
    for (int32_t ia = 0; ia < AIM_ETO_MIXED_BIVAR_COUNT; ++ia) {
        if (a[ia] == 0.0) continue;
        int32_t ar = 0, af = 0;
        aim_eto_mixed_decode_bivar(ia, &ar, &af);
        for (int32_t ib = 0; ib < AIM_ETO_MIXED_BIVAR_COUNT; ++ib) {
            if (b[ib] == 0.0) continue;
            int32_t br = 0, bf = 0;
            aim_eto_mixed_decode_bivar(ib, &br, &bf);
            if (ar + af + br + bf > 4) continue;
            const int32_t dst = aim_eto_mixed_bivar_index(ar + br, af + bf);
            if (dst >= 0) out[dst] += a[ia] * b[ib];
        }
    }
}

static void aim_eto_mixed_factor(
    int32_t r_order, int32_t f_order, const double e_power[AIM_ETO_MIXED_BIVAR_COUNT],
    double out[AIM_ETO_MIXED_BIVAR_COUNT])
{
    memset(out, 0, (size_t)AIM_ETO_MIXED_BIVAR_COUNT * sizeof(double));
    for (int32_t i = 0; i < AIM_ETO_MIXED_BIVAR_COUNT; ++i) {
        if (e_power[i] == 0.0) continue;
        int32_t er = 0, ef = 0;
        aim_eto_mixed_decode_bivar(i, &er, &ef);
        if (r_order + f_order + er + ef > 4) continue;
        const int32_t dst = aim_eto_mixed_bivar_index(r_order + er, f_order + ef);
        if (dst >= 0) out[dst] += e_power[i];
    }
}

static int32_t aim_eto_mixed_compose_pencil(
    int32_t n, const double *partial, const double e_poly[AIM_ETO_MIXED_BIVAR_COUNT],
    double *p_comp, double *pe_comp)
{
    const size_t n2 = (size_t)n * (size_t)n;
    const size_t bmat = (size_t)AIM_ETO_MIXED_BIVAR_COUNT * n2;
    memset(p_comp, 0, bmat * sizeof(double));
    memset(pe_comp, 0, bmat * sizeof(double));

    double e_power[5][AIM_ETO_MIXED_BIVAR_COUNT];
    memset(e_power, 0, sizeof(e_power));
    e_power[0][aim_eto_mixed_bivar_index(0, 0)] = 1.0;
    for (int32_t e = 1; e <= 4; ++e)
        aim_eto_mixed_poly_mul(e_power[e - 1], e_poly, e_power[e]);

    for (int32_t ip = 0; ip < AIM_ETO_MIXED_PARTIAL_COUNT; ++ip) {
        int32_t r = 0, e = 0, f = 0;
        const int32_t rc = aim_eto_mixed_decode_partial(ip, &r, &e, &f);
        if (rc != AIM_OK) return rc;
        const double *pmat = partial + (size_t)ip * n2;
        double factor[AIM_ETO_MIXED_BIVAR_COUNT];
        aim_eto_mixed_factor(r, f, e_power[e], factor);
        for (int32_t ib = 0; ib < AIM_ETO_MIXED_BIVAR_COUNT; ++ib) {
            const double scale = factor[ib];
            if (scale == 0.0) continue;
            double *dst = p_comp + (size_t)ib * n2;
            for (size_t ab = 0; ab < n2; ++ab) dst[ab] += scale * pmat[ab];
        }
        if (e > 0) {
            aim_eto_mixed_factor(r, f, e_power[e - 1], factor);
            for (int32_t ib = 0; ib < AIM_ETO_MIXED_BIVAR_COUNT; ++ib) {
                const double scale = (double)e * factor[ib];
                if (scale == 0.0) continue;
                double *dst = pe_comp + (size_t)ib * n2;
                for (size_t ab = 0; ab < n2; ++ab) dst[ab] += scale * pmat[ab];
            }
        }
    }
    return AIM_OK;
}

static void aim_eto_mixed_matrix_vector(int32_t n, const double *a, const double *x, double *y)
{
    for (int32_t i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int32_t j = 0; j < n; ++j)
            sum += a[(size_t)i * (size_t)n + (size_t)j] * x[j];
        y[i] = sum;
    }
}

static double aim_eto_mixed_dot(int32_t n, const double *x, const double *y)
{
    double sum = 0.0;
    for (int32_t i = 0; i < n; ++i) sum += x[i] * y[i];
    return sum;
}

static int32_t aim_eto_mixed_validate_root(
    int32_t n, const double *partial, double *c0, double *p0_out, double *pe_out, double *pee_out)
{
    const size_t n2 = (size_t)n * (size_t)n;
    const int32_t i_p0 = aim_eto_mixed_partial_index(0, 0, 0);
    const int32_t i_pe = aim_eto_mixed_partial_index(0, 1, 0);
    const int32_t i_pee = aim_eto_mixed_partial_index(0, 2, 0);
    const double *p0 = partial + (size_t)i_p0 * n2;
    const double *pe = partial + (size_t)i_pe * n2;
    const double *pee = partial + (size_t)i_pee * n2;
    double matrix_scale = 0.0;
    for (int32_t ip = 0; ip < AIM_ETO_MIXED_PARTIAL_COUNT; ++ip) {
        const double *block = partial + (size_t)ip * n2;
        for (size_t ab = 0; ab < n2; ++ab) {
            if (!isfinite(block[ab])) return AIM_ERR_RANGE;
            const int32_t i = (int32_t)(ab / (size_t)n);
            const int32_t j = (int32_t)(ab % (size_t)n);
            const double scale = 1.0 + fmax(fabs(block[ab]), fabs(block[(size_t)j * (size_t)n + (size_t)i]));
            if (fabs(block[ab] - block[(size_t)j * (size_t)n + (size_t)i]) > 1e-11 * scale)
                return AIM_ERR_PRECISION;
        }
    }
    for (size_t ab = 0; ab < n2; ++ab) {
        if (fabs(p0[ab]) > matrix_scale) matrix_scale = fabs(p0[ab]);
        p0_out[ab] = p0[ab];
        pe_out[ab] = pe[ab];
        pee_out[ab] = 2.0 * pee[ab];
    }

    double *pe_c = (double *)calloc((size_t)n, sizeof(double));
    double *p0_c = (double *)calloc((size_t)n, sizeof(double));
    double *eig = (double *)calloc((size_t)n, sizeof(double));
    double *p0_copy = (double *)malloc(n2 * sizeof(double));
    if (!pe_c || !p0_c || !eig || !p0_copy) {
        free(pe_c); free(p0_c); free(eig); free(p0_copy);
        return AIM_ERR_NOMEM;
    }
    aim_eto_mixed_matrix_vector(n, pe_out, c0, pe_c);
    const double d = -aim_eto_mixed_dot(n, c0, pe_c);
    if (!(d > 0.0) || !isfinite(d)) {
        free(pe_c); free(p0_c); free(eig); free(p0_copy);
        return AIM_ERR_PRECISION;
    }
    const double scale = 1.0 / sqrt(d);
    for (int32_t i = 0; i < n; ++i) c0[i] *= scale;
    aim_eto_mixed_matrix_vector(n, pe_out, c0, pe_c);
    if (fabs(-aim_eto_mixed_dot(n, c0, pe_c) - 1.0) > 1e-10) {
        free(pe_c); free(p0_c); free(eig); free(p0_copy);
        return AIM_ERR_PRECISION;
    }

    aim_eto_mixed_matrix_vector(n, p0_out, c0, p0_c);
    const double c_norm = sqrt(aim_eto_mixed_dot(n, c0, c0));
    const double residual = sqrt(aim_eto_mixed_dot(n, p0_c, p0_c));
    if (!isfinite(c_norm) || !(c_norm > 0.0) || !isfinite(residual) ||
        residual > 1e-8 * fmax(matrix_scale, DBL_MIN) * c_norm) {
        free(pe_c); free(p0_c); free(eig); free(p0_copy);
        return AIM_ERR_PRECISION;
    }

    memcpy(p0_copy, p0_out, n2 * sizeof(double));
    aim_jacobi_sym(n, p0_copy, eig, NULL);
    double eig_scale = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        if (!isfinite(eig[i])) {
            free(pe_c); free(p0_c); free(eig); free(p0_copy);
            return AIM_ERR_PRECISION;
        }
        if (fabs(eig[i]) > eig_scale) eig_scale = fabs(eig[i]);
    }
    const double zero_tol = 1e-10 * fmax(eig_scale, DBL_MIN);
    int32_t n_zero = 0;
    for (int32_t i = 0; i < n; ++i) if (fabs(eig[i]) <= zero_tol) ++n_zero;
    free(pe_c); free(p0_c); free(eig); free(p0_copy);
    return n_zero == 1 ? AIM_OK : AIM_ERR_PRECISION;
}

static double aim_eto_mixed_known_norm_coefficient(
    int32_t n, int32_t target_r, int32_t target_f,
    const double *c_poly, const double *pe_comp, double *work)
{
    double value = 0.0;
    for (int32_t ia = 0; ia < AIM_ETO_MIXED_BIVAR_COUNT; ++ia) {
        int32_t ar = 0, af = 0;
        aim_eto_mixed_decode_bivar(ia, &ar, &af);
        if (ar + af > target_r + target_f || ar > target_r || af > target_f) continue;
        for (int32_t ib = 0; ib < AIM_ETO_MIXED_BIVAR_COUNT; ++ib) {
            int32_t br = 0, bf = 0;
            aim_eto_mixed_decode_bivar(ib, &br, &bf);
            const int32_t cr = target_r - ar - br;
            const int32_t cf = target_f - af - bf;
            if (cr < 0 || cf < 0) continue;
            const int32_t ic = aim_eto_mixed_bivar_index(cr, cf);
            const int32_t iq = aim_eto_mixed_bivar_index(br, bf);
            if (ic < 0 || iq < 0) continue;
            const double *left = c_poly + (size_t)ia * (size_t)n;
            const double *right = c_poly + (size_t)ic * (size_t)n;
            const double *matrix = pe_comp + (size_t)iq * (size_t)n * (size_t)n;
            aim_eto_mixed_matrix_vector(n, matrix, right, work);
            value += aim_eto_mixed_dot(n, left, work);
        }
    }
    return value;
}

static void aim_eto_mixed_known_stationarity_coefficient(
    int32_t n, int32_t target_r, int32_t target_f,
    const double *c_poly, const double *p_comp, double *out)
{
    memset(out, 0, (size_t)n * sizeof(double));
    for (int32_t ip = 0; ip < AIM_ETO_MIXED_BIVAR_COUNT; ++ip) {
        int32_t pr = 0, pf = 0;
        aim_eto_mixed_decode_bivar(ip, &pr, &pf);
        const int32_t cr = target_r - pr;
        const int32_t cf = target_f - pf;
        if (cr < 0 || cf < 0) continue;
        const int32_t ic = aim_eto_mixed_bivar_index(cr, cf);
        if (ic < 0) continue;
        const double *matrix = p_comp + (size_t)ip * (size_t)n * (size_t)n;
        const double *vector = c_poly + (size_t)ic * (size_t)n;
        for (int32_t i = 0; i < n; ++i) {
            double sum = 0.0;
            for (int32_t j = 0; j < n; ++j)
                sum += matrix[(size_t)i * (size_t)n + (size_t)j] * vector[j];
            out[i] += sum;
        }
    }
}

static int32_t aim_eto_mixed_energy_lagrangian_coefficient(
    int32_t n, int32_t target_r, int32_t target_f, const double *c_poly,
    const double *e_poly, const double *p_comp, double *work, double *out)
{
    const int32_t target = aim_eto_mixed_bivar_index(target_r, target_f);
    if (target < 0) return AIM_ERR_ARG;
    *out = e_poly[target];
    for (int32_t ia = 0; ia < AIM_ETO_MIXED_BIVAR_COUNT; ++ia) {
        int32_t ar = 0, af = 0;
        aim_eto_mixed_decode_bivar(ia, &ar, &af);
        if (ar > target_r || af > target_f) continue;
        const double *left = c_poly + (size_t)ia * (size_t)n;
        for (int32_t ip = 0; ip < AIM_ETO_MIXED_BIVAR_COUNT; ++ip) {
            int32_t pr = 0, pf = 0;
            aim_eto_mixed_decode_bivar(ip, &pr, &pf);
            if (ar + pr > target_r || af + pf > target_f) continue;
            const int32_t cr = target_r - ar - pr;
            const int32_t cf = target_f - af - pf;
            const int32_t ic = aim_eto_mixed_bivar_index(cr, cf);
            if (ic < 0) continue;
            const double *right = c_poly + (size_t)ic * (size_t)n;
            const double *matrix = p_comp + (size_t)ip * (size_t)n * (size_t)n;
            aim_eto_mixed_matrix_vector(n, matrix, right, work);
            *out += aim_eto_mixed_dot(n, left, work);
        }
    }
    return isfinite(*out) ? AIM_OK : AIM_ERR_RANGE;
}

int32_t aim_eto_stationary_pencil_jet_rrff(
    int32_t n, const double *partial_taylor, const double *c0_in,
    double *c_taylor_out, double *e_taylor_out, double *d4E_dR2dF2_out)
{
    if (n <= 0 || n > AIM_ETO_MIXED_MAX_DIM || !partial_taylor || !c0_in || !d4E_dR2dF2_out)
        return AIM_ERR_ARG;
    const size_t n2 = (size_t)n * (size_t)n;
    if ((size_t)AIM_ETO_MIXED_PARTIAL_COUNT > SIZE_MAX / n2 ||
        (size_t)AIM_ETO_MIXED_PARTIAL_COUNT * n2 > SIZE_MAX / sizeof(double) ||
        (size_t)AIM_ETO_MIXED_BIVAR_COUNT > SIZE_MAX / n2 ||
        (size_t)AIM_ETO_MIXED_BIVAR_COUNT * n2 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    for (int32_t i = 0; i < n; ++i) if (!isfinite(c0_in[i])) return AIM_ERR_ARG;

    const size_t bmat = (size_t)AIM_ETO_MIXED_BIVAR_COUNT * n2;
    const size_t cmat = (size_t)AIM_ETO_MIXED_BIVAR_COUNT * (size_t)n;
    double *c0 = (double *)malloc((size_t)n * sizeof(double));
    double *p0 = (double *)calloc(n2, sizeof(double));
    double *pe = (double *)calloc(n2, sizeof(double));
    double *pee = (double *)calloc(n2, sizeof(double));
    double *p_comp = (double *)calloc(bmat, sizeof(double));
    double *pe_comp = (double *)calloc(bmat, sizeof(double));
    double *c_poly = (double *)calloc(cmat, sizeof(double));
    double *e_poly = (double *)calloc((size_t)AIM_ETO_MIXED_BIVAR_COUNT, sizeof(double));
    double *border = (double *)calloc((size_t)(n + 1) * (size_t)(n + 1), sizeof(double));
    int32_t *pivots = (int32_t *)calloc((size_t)(n + 1), sizeof(int32_t));
    double *rhs = (double *)calloc((size_t)(n + 1), sizeof(double));
    double *work = (double *)calloc((size_t)n, sizeof(double));
    double *response = (double *)calloc((size_t)n + 1u, sizeof(double));
    if (!c0 || !p0 || !pe || !pee || !p_comp || !pe_comp || !c_poly || !e_poly ||
        !border || !pivots || !rhs || !work || !response) {
        free(c0); free(p0); free(pe); free(pee); free(p_comp); free(pe_comp); free(c_poly); free(e_poly);
        free(border); free(pivots); free(rhs); free(work); free(response);
        return AIM_ERR_NOMEM;
    }
    memcpy(c0, c0_in, (size_t)n * sizeof(double));
    int32_t rc = aim_eto_mixed_validate_root(n, partial_taylor, c0, p0, pe, pee);
    if (rc != AIM_OK) goto cleanup;

    const int32_t i00 = aim_eto_mixed_bivar_index(0, 0);
    c_poly[(size_t)i00 * (size_t)n] = c0[0];
    for (int32_t i = 1; i < n; ++i) c_poly[(size_t)i00 * (size_t)n + (size_t)i] = c0[i];

    /* The physical normalization and P c=0 form one bordered response solve.
     * Its nonsingularity is the local simple-root criterion. */
    const int32_t nborder = n + 1;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j)
            border[(size_t)i * (size_t)nborder + (size_t)j] = p0[(size_t)i * (size_t)n + (size_t)j];
        double pe_c = 0.0, c_pe = 0.0;
        for (int32_t j = 0; j < n; ++j) {
            pe_c += pe[(size_t)i * (size_t)n + (size_t)j] * c0[j];
            c_pe += c0[j] * pe[(size_t)j * (size_t)n + (size_t)i];
        }
        border[(size_t)i * (size_t)nborder + (size_t)n] = pe_c;
        border[(size_t)n * (size_t)nborder + (size_t)i] = 2.0 * c_pe;
    }
    aim_eto_mixed_matrix_vector(n, pee, c0, work);
    border[(size_t)n * (size_t)nborder + (size_t)n] = aim_eto_mixed_dot(n, c0, work);
    rc = aim_dgetrf(nborder, border, pivots, NULL);
    if (rc != AIM_OK) {
        rc = AIM_ERR_PRECISION;
        goto cleanup;
    }
    for (int32_t i = 0; i < nborder; ++i) {
        if (!isfinite(border[(size_t)i * (size_t)nborder + (size_t)i]) ||
            fabs(border[(size_t)i * (size_t)nborder + (size_t)i]) <= DBL_MIN) {
            rc = AIM_ERR_PRECISION;
            goto cleanup;
        }
    }

    /* Response coefficients of total degree one and two. Taylor coefficients
     * avoid ad-hoc mixed-factorial conventions in the convolution. */
    for (int32_t degree = 1; degree <= 2 && rc == AIM_OK; ++degree) {
        for (int32_t r_order = 0; r_order <= degree && rc == AIM_OK; ++r_order) {
            const int32_t f_order = degree - r_order;
            const int32_t target = aim_eto_mixed_bivar_index(r_order, f_order);
            rc = aim_eto_mixed_compose_pencil(n, partial_taylor, e_poly, p_comp, pe_comp);
            if (rc != AIM_OK) break;
            aim_eto_mixed_known_stationarity_coefficient(
                n, r_order, f_order, c_poly, p_comp, rhs);
            const double norm_residual = aim_eto_mixed_known_norm_coefficient(
                n, r_order, f_order, c_poly, pe_comp, work);
            for (int32_t i = 0; i <= n; ++i) response[i] = 0.0;
            for (int32_t i = 0; i < n; ++i) response[i] = -rhs[i];
            response[n] = -norm_residual;
            rc = aim_dgetrs(nborder, 1, border, pivots, response, response);
            if (rc != AIM_OK) {
                rc = AIM_ERR_PRECISION;
                break;
            }
            for (int32_t i = 0; i < n; ++i) {
                if (!isfinite(response[i])) { rc = AIM_ERR_RANGE; break; }
                c_poly[(size_t)target * (size_t)n + (size_t)i] = response[i];
            }
            if (rc == AIM_OK) {
                if (!isfinite(response[n])) rc = AIM_ERR_RANGE;
                else e_poly[target] = response[n];
            }
        }
    }
    if (rc != AIM_OK) goto cleanup;

    rc = aim_eto_mixed_compose_pencil(n, partial_taylor, e_poly, p_comp, pe_comp);
    if (rc != AIM_OK) goto cleanup;
    double lagrangian = 0.0;
    for (int32_t degree = 1; degree <= 2 && rc == AIM_OK; ++degree) {
        for (int32_t r_order = 0; r_order <= degree; ++r_order) {
            const int32_t f_order = degree - r_order;
            rc = aim_eto_mixed_energy_lagrangian_coefficient(
                n, r_order, f_order, c_poly, e_poly, p_comp, work, &lagrangian);
            if (rc != AIM_OK) break;
            const int32_t idx = aim_eto_mixed_bivar_index(r_order, f_order);
            if (fabs(lagrangian - e_poly[idx]) > 2e-8 * (1.0 + fabs(e_poly[idx]))) {
                rc = AIM_ERR_PRECISION;
                break;
            }
        }
    }
    if (rc == AIM_OK)
        rc = aim_eto_mixed_energy_lagrangian_coefficient(n, 2, 2, c_poly, e_poly, p_comp, work, &lagrangian);
    if (rc != AIM_OK) goto cleanup;
    const double d4 = 4.0 * lagrangian;
    if (!isfinite(d4)) {
        rc = AIM_ERR_RANGE;
        goto cleanup;
    }
    if (c_taylor_out) memcpy(c_taylor_out, c_poly, cmat * sizeof(double));
    if (e_taylor_out) memcpy(e_taylor_out, e_poly,
                             (size_t)AIM_ETO_MIXED_BIVAR_COUNT * sizeof(double));
    *d4E_dR2dF2_out = d4;

cleanup:
    free(c0); free(p0); free(pe); free(pee); free(p_comp); free(pe_comp); free(c_poly); free(e_poly);
    free(border); free(pivots); free(rhs); free(work); free(response);
    return rc;
}
