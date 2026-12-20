/*
 * aim_wfx_4c_pair_modes.c — Real transition modes for four-component pair fields
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define AIM_4C_PAIR_E_CAP ((AIM_MAX_PRIM_L + 1) * (AIM_MAX_PRIM_L + 1) * (2 * AIM_MAX_PRIM_L + 2))
#define AIM_4C_PAIR_MODE_MAX_DENSE_BYTES (64u * 1024u * 1024u)

typedef struct aim_4c_pair_kernel {
    double coulomb;
    double coulomb_source_derivative[3];
    double distance_source_hessian[3][3];
    double product_at_point;
} aim_4c_pair_kernel;

static aim_4c_pair_complex aim_4c_pair_complex_mul(aim_4c_pair_complex a, aim_4c_pair_complex b)
{
    aim_4c_pair_complex r = {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
    return r;
}

static aim_4c_pair_complex aim_4c_pair_complex_add(aim_4c_pair_complex a, aim_4c_pair_complex b)
{
    aim_4c_pair_complex r = {a.re + b.re, a.im + b.im};
    return r;
}

static aim_4c_pair_complex aim_4c_pair_complex_sub(aim_4c_pair_complex a, aim_4c_pair_complex b)
{
    aim_4c_pair_complex r = {a.re - b.re, a.im - b.im};
    return r;
}

static aim_4c_pair_complex aim_4c_pair_density_get(
    const double *d_re, const double *d_im, int32_t n, int32_t p, int32_t q)
{
    const size_t i = (size_t)p * (size_t)n + (size_t)q;
    aim_4c_pair_complex r = {d_re[i], d_im[i]};
    return r;
}

static aim_4c_pair_complex aim_4c_pair_gamma_get(
    const aim_wfx_4c_density *d, const double *d_re, const double *d_im,
    const int32_t *ai_to_k2, int32_t p, int32_t q, int32_t r, int32_t s)
{
    const aim_4c_pair_complex dpq = aim_4c_pair_density_get(d_re, d_im, d->n_active_spinors, p, q);
    const aim_4c_pair_complex drs = aim_4c_pair_density_get(d_re, d_im, d->n_active_spinors, r, s);
    const aim_4c_pair_complex dps = aim_4c_pair_density_get(d_re, d_im, d->n_active_spinors, p, s);
    const aim_4c_pair_complex drq = aim_4c_pair_density_get(d_re, d_im, d->n_active_spinors, r, q);
    aim_4c_pair_complex gamma = aim_4c_pair_complex_sub(
        aim_4c_pair_complex_mul(dpq, drs), aim_4c_pair_complex_mul(dps, drq));
    if (ai_to_k2 && ai_to_k2[p] >= 0 && ai_to_k2[q] >= 0 && ai_to_k2[r] >= 0 && ai_to_k2[s] >= 0) {
        const size_t nk = (size_t)d->n_k2_act;
        const size_t i = (((size_t)ai_to_k2[p] * nk + (size_t)ai_to_k2[q]) * nk +
                          (size_t)ai_to_k2[r]) * nk + (size_t)ai_to_k2[s];
        gamma.re += d->k2_cum_re[i];
        gamma.im += d->k2_cum_im[i];
    }
    return gamma;
}

static int aim_4c_pair_mode_add_transition(
    aim_4c_pair_mode_transition *mode, int32_t p, int32_t q,
    double re, double im, double source_re, double source_im)
{
    if (mode->n_terms >= 2u) return 0;
    const size_t k = (size_t)mode->n_terms++;
    mode->p[k] = p;
    mode->q[k] = q;
    mode->coefficient_re[k] = re;
    mode->coefficient_im[k] = im;
    mode->source_coefficient_re[k] = source_re;
    mode->source_coefficient_im[k] = source_im;
    return 1;
}

static int32_t aim_4c_pair_mode_transitions_build(
    int32_t n_spinors, size_t n_modes, aim_4c_pair_mode_transition *modes)
{
    if (n_spinors <= 0 || !modes) return AIM_ERR_ARG;
    size_t pos = 0u;
    for (int32_t p = 0; p < n_spinors; ++p) {
        if (pos >= n_modes || !aim_4c_pair_mode_add_transition(&modes[pos], p, p, 1.0, 0.0, 1.0, 0.0))
            return AIM_ERR_RANGE;
        ++pos;
    }
    for (int32_t p = 0; p < n_spinors; ++p) {
        for (int32_t q = p + 1; q < n_spinors; ++q) {
            if (pos + 1u >= n_modes ||
                !aim_4c_pair_mode_add_transition(&modes[pos], p, q, 1.0, 0.0, 0.5, 0.0) ||
                !aim_4c_pair_mode_add_transition(&modes[pos], q, p, 1.0, 0.0, 0.5, 0.0)) return AIM_ERR_RANGE;
            ++pos;
            if (!aim_4c_pair_mode_add_transition(&modes[pos], p, q, 0.0, 1.0, 0.0, -0.5) ||
                !aim_4c_pair_mode_add_transition(&modes[pos], q, p, 0.0, -1.0, 0.0, 0.5)) return AIM_ERR_RANGE;
            ++pos;
        }
    }
    return pos == n_modes ? AIM_OK : AIM_ERR_RANGE;
}

static void aim_4c_pair_bilinear_kahan_add(
    aim_4c_pair_complex value, aim_4c_pair_complex *sum, aim_4c_pair_complex *correction)
{
    const double yr = value.re - correction->re;
    const double tr = sum->re + yr;
    correction->re = (tr - sum->re) - yr;
    sum->re = tr;
    const double yi = value.im - correction->im;
    const double ti = sum->im + yi;
    correction->im = (ti - sum->im) - yi;
    sum->im = ti;
}

/* Contract transition matrices directly with the state pair density. Unlike the small reference
 * mode matrix, this uses O(n^2) workspace: D's determinant term is a pair of traces plus two
 * matrix contractions for exchange, and the active cumulant is streamed from the engine's list. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_density_bilinear(
    const aim_4c_bie_engine *eng,
    const aim_4c_pair_complex *left,
    const aim_4c_pair_complex *right,
    aim_4c_pair_complex *out)
{
    if (!eng || !eng->d || !left || !right || !out) return AIM_ERR_ARG;
    const aim_wfx_4c_density *d = eng->d;
    if (d->pair_unavailable || d->xc_tier == AIM_XC_UNAVAILABLE) return AIM_ERR_UNSUPPORTED;
    if (d->n_active_spinors <= 0 || !isfinite(d->electron_count) || d->electron_count < 0.0 ||
        !eng->d_dense_re || !eng->d_dense_im) return AIM_ERR_RANGE;
    if ((d->has_active_2rdm && d->xc_tier != AIM_XC_EXACT_2RDM) ||
        (!d->has_active_2rdm && d->xc_tier != AIM_XC_NONE && d->xc_tier != AIM_XC_HF_EXCHANGE))
        return AIM_ERR_UNSUPPORTED;
    if (!d->has_active_2rdm && d->xc_tier == AIM_XC_NONE && d->electron_count > 1.0 + 1e-12)
        return AIM_ERR_UNSUPPORTED;

    const size_t n = (size_t)d->n_active_spinors;
    if (n > SIZE_MAX / n) return AIM_ERR_RANGE;
    const size_t n2 = n * n;
    if (n2 > SIZE_MAX / sizeof(aim_4c_pair_complex)) return AIM_ERR_RANGE;

    if (d->has_active_2rdm) {
        if (d->n_k2_act <= 0 || d->n_k2_act > (int32_t)UINT16_MAX + 1 ||
            !d->k2_act_spinors || !d->k2_cum_re || !d->k2_cum_im ||
            eng->n_k2_act != d->n_k2_act || (eng->n_k2_nz > 0u && !eng->k2_nz)) return AIM_ERR_PARSE;
        for (int32_t u = 0; u < d->n_k2_act; ++u) {
            const int32_t p = d->k2_act_spinors[u];
            if (p < 0 || p >= d->n_active_spinors) return AIM_ERR_PARSE;
            for (int32_t v = 0; v < u; ++v) {
                if (d->k2_act_spinors[v] == p) return AIM_ERR_PARSE;
            }
        }
    } else if (d->n_k2_act != 0 || d->k2_act_spinors != NULL || d->k2_cum_re != NULL ||
               d->k2_cum_im != NULL || eng->n_k2_act != 0 || eng->n_k2_nz != 0u || eng->k2_nz != NULL) {
        return AIM_ERR_PARSE;
    }

    for (size_t p = 0; p < n; ++p) {
        for (size_t q = 0; q < n; ++q) {
            const size_t pq = p * n + q;
            const size_t qp = q * n + p;
            const double dr = eng->d_dense_re[pq];
            const double di = eng->d_dense_im[pq];
            const double tr = eng->d_dense_re[qp];
            const double ti = eng->d_dense_im[qp];
            if (!isfinite(dr) || !isfinite(di) || !isfinite(tr) || !isfinite(ti) ||
                !isfinite(left[pq].re) || !isfinite(left[pq].im) ||
                !isfinite(right[pq].re) || !isfinite(right[pq].im)) return AIM_ERR_RANGE;
            const double scale = fmax(1.0, fmax(fmax(fabs(dr), fabs(di)), fmax(fabs(tr), fabs(ti))));
            if (fabs(dr - tr) > 128.0 * DBL_EPSILON * scale ||
                fabs(di + ti) > 128.0 * DBL_EPSILON * scale) return AIM_ERR_PARSE;
        }
    }

    /* A validated fixed one-electron state has no ordered pair, so avoid numerical D wedge D
     * cancellation and preserve the exact zero pair channel. */
    if (d->fixed_number_zero_pair || (!d->has_active_2rdm && d->xc_tier == AIM_XC_NONE &&
                                     fabs(d->electron_count - 1.0) <= 1e-12)) {
        const aim_4c_pair_complex zero = {0.0, 0.0};
        *out = zero;
        return AIM_OK;
    }

    aim_4c_pair_complex *left_density = (aim_4c_pair_complex *)malloc(n2 * sizeof(*left_density));
    if (!left_density) return AIM_ERR_NOMEM;

    aim_4c_pair_complex sum_left = {0.0, 0.0}, corr_left = {0.0, 0.0};
    aim_4c_pair_complex sum_right = {0.0, 0.0}, corr_right = {0.0, 0.0};
    for (size_t pq = 0; pq < n2; ++pq) {
        const aim_4c_pair_complex density = {eng->d_dense_re[pq], eng->d_dense_im[pq]};
        aim_4c_pair_bilinear_kahan_add(aim_4c_pair_complex_mul(density, left[pq]),
                                       &sum_left, &corr_left);
        aim_4c_pair_bilinear_kahan_add(aim_4c_pair_complex_mul(density, right[pq]),
                                       &sum_right, &corr_right);
    }

    /* left_density[s,q] = sum_p D[p,s] A[p,q] = (D^T A)[s,q]. */
    for (size_t s = 0; s < n; ++s) {
        for (size_t q = 0; q < n; ++q) {
            aim_4c_pair_complex sum = {0.0, 0.0}, correction = {0.0, 0.0};
            for (size_t p = 0; p < n; ++p) {
                const size_t ps = p * n + s;
                const size_t pq = p * n + q;
                const aim_4c_pair_complex density = {eng->d_dense_re[ps], eng->d_dense_im[ps]};
                aim_4c_pair_bilinear_kahan_add(aim_4c_pair_complex_mul(density, left[pq]),
                                               &sum, &correction);
            }
            left_density[s * n + q] = sum;
        }
    }

    aim_4c_pair_complex exchange = {0.0, 0.0}, corr_exchange = {0.0, 0.0};
    for (size_t s = 0; s < n; ++s) {
        for (size_t r = 0; r < n; ++r) {
            aim_4c_pair_complex x = {0.0, 0.0}, corr_x = {0.0, 0.0};
            for (size_t q = 0; q < n; ++q) {
                const size_t rq = r * n + q;
                const aim_4c_pair_complex density = {eng->d_dense_re[rq], eng->d_dense_im[rq]};
                aim_4c_pair_bilinear_kahan_add(aim_4c_pair_complex_mul(left_density[s * n + q], density),
                                               &x, &corr_x);
            }
            aim_4c_pair_bilinear_kahan_add(
                aim_4c_pair_complex_mul(x, right[r * n + s]), &exchange, &corr_exchange);
        }
    }

    aim_4c_pair_complex cumulant = {0.0, 0.0}, corr_cumulant = {0.0, 0.0};
    for (size_t nz = 0; nz < eng->n_k2_nz; ++nz) {
        const aim_4c_k2_nz *knz = &eng->k2_nz[nz];
        if ((size_t)knz->u >= (size_t)d->n_k2_act || (size_t)knz->v >= (size_t)d->n_k2_act ||
            (size_t)knz->x >= (size_t)d->n_k2_act || (size_t)knz->y >= (size_t)d->n_k2_act ||
            !isfinite(knz->lr) || !isfinite(knz->li)) {
            free(left_density);
            return AIM_ERR_PARSE;
        }
        const size_t p = (size_t)d->k2_act_spinors[knz->u];
        const size_t q = (size_t)d->k2_act_spinors[knz->v];
        const size_t r = (size_t)d->k2_act_spinors[knz->x];
        const size_t s = (size_t)d->k2_act_spinors[knz->y];
        const aim_4c_pair_complex kappa = {knz->lr, knz->li};
        const aim_4c_pair_complex term = aim_4c_pair_complex_mul(
            kappa, aim_4c_pair_complex_mul(left[p * n + q], right[r * n + s]));
        aim_4c_pair_bilinear_kahan_add(term, &cumulant, &corr_cumulant);
    }

    free(left_density);
    const aim_4c_pair_complex result = aim_4c_pair_complex_add(
        aim_4c_pair_complex_sub(aim_4c_pair_complex_mul(sum_left, sum_right), exchange), cumulant);
    if (!isfinite(result.re) || !isfinite(result.im)) return AIM_ERR_RANGE;
    *out = result;
    return AIM_OK;
}

static void aim_4c_pair_mode_kahan_add(double value, double *sum, double *correction)
{
    const double y = value - *correction;
    const double t = *sum + y;
    *correction = (t - *sum) - y;
    *sum = t;
}

static size_t aim_4c_pair_coef_index(int32_t n_spinors, int32_t primitive, int32_t component, int32_t spinor)
{
    return (((size_t)primitive * 4u + (size_t)component) * (size_t)n_spinors + (size_t)spinor);
}

static aim_4c_pair_complex aim_4c_pair_spinor_coef(
    const aim_4c_pair_mode_basis *basis, int32_t primitive, int32_t component, int32_t spinor)
{
    const size_t i = aim_4c_pair_coef_index(basis->n_spinors, primitive, component, spinor);
    aim_4c_pair_complex c = {basis->coef_re[i], basis->coef_im[i]};
    return c;
}

static aim_4c_pair_complex aim_4c_pair_primitive_transition(
    const aim_4c_pair_mode_basis *basis, int32_t primitive_a, int32_t primitive_b,
    int32_t p, int32_t q, int32_t operator_kind)
{
    /* operator_kind: 0 = electron charge -I, 1..3 = current -alpha_x/y/z. */
    aim_4c_pair_complex total = {0.0, 0.0};
    if (operator_kind == 0) {
        for (int32_t c = 0; c < 4; ++c) {
            aim_4c_pair_complex ca = aim_4c_pair_spinor_coef(basis, primitive_a, c, p);
            aim_4c_pair_complex cb = aim_4c_pair_spinor_coef(basis, primitive_b, c, q);
            ca.im = -ca.im;
            total = aim_4c_pair_complex_sub(total, aim_4c_pair_complex_mul(ca, cb));
        }
        return total;
    }

    static const int32_t alpha_row[3][4] = {
        {3, 2, 1, 0},
        {3, 2, 1, 0},
        {2, 3, 0, 1}
    };
    static const int8_t alpha_factor_re[3][4] = {
        {1, 1, 1, 1},
        {0, 0, 0, 0},
        {1, -1, 1, -1}
    };
    static const int8_t alpha_factor_im[3][4] = {
        {0, 0, 0, 0},
        {-1, 1, -1, 1},
        {0, 0, 0, 0}
    };
    const size_t axis = (size_t)(operator_kind - 1);
    for (int32_t c = 0; c < 4; ++c) {
        const int32_t d = alpha_row[axis][c];
        aim_4c_pair_complex ca = aim_4c_pair_spinor_coef(basis, primitive_a, c, p);
        aim_4c_pair_complex cb = aim_4c_pair_spinor_coef(basis, primitive_b, d, q);
        ca.im = -ca.im;
        aim_4c_pair_complex value = aim_4c_pair_complex_mul(ca, cb);
        aim_4c_pair_complex alpha = {(double)alpha_factor_re[axis][c], (double)alpha_factor_im[axis][c]};
        value = aim_4c_pair_complex_mul(value, alpha);
        total = aim_4c_pair_complex_sub(total, value);
    }
    return total;
}

static double aim_4c_pair_mode_primitive_coefficient(
    const aim_4c_pair_mode_basis *basis, const aim_4c_pair_mode_transition *mode,
    int32_t primitive_a, int32_t primitive_b, int32_t operator_kind)
{
    aim_4c_pair_complex value = {0.0, 0.0};
    for (size_t k = 0; k < (size_t)mode->n_terms; ++k) {
        aim_4c_pair_complex transition = aim_4c_pair_primitive_transition(
            basis, primitive_a, primitive_b, mode->p[k], mode->q[k], operator_kind);
        aim_4c_pair_complex u = {mode->source_coefficient_re[k], mode->source_coefficient_im[k]};
        value = aim_4c_pair_complex_add(value, aim_4c_pair_complex_mul(u, transition));
    }
    return value.re;
}

typedef struct aim_4c_pair_weight_term {
    size_t key_lo;
    size_t key_hi;
    aim_4c_pair_complex value;
} aim_4c_pair_weight_term;

static void aim_4c_pair_weight_entry(
    const aim_wfx_4c_density *d, const double *d_re, const double *d_im,
    const int32_t *ai_to_k2, size_t n_spinors,
    const aim_4c_pair_mode_transition *a, const aim_4c_pair_mode_transition *b,
    aim_4c_pair_complex *sum_out, double *abs_sum_out)
{
    aim_4c_pair_weight_term terms[4];
    size_t n_terms = 0u;
    for (size_t i = 0; i < (size_t)a->n_terms; ++i) {
        const size_t ia = (size_t)a->p[i] * n_spinors + (size_t)a->q[i];
        const aim_4c_pair_complex ua = {a->coefficient_re[i], a->coefficient_im[i]};
        for (size_t j = 0; j < (size_t)b->n_terms; ++j) {
            const size_t ib = (size_t)b->p[j] * n_spinors + (size_t)b->q[j];
            const size_t lo = ia < ib ? ia : ib;
            const size_t hi = ia < ib ? ib : ia;
            const aim_4c_pair_complex ub = {b->coefficient_re[j], b->coefficient_im[j]};
            const aim_4c_pair_complex gamma = aim_4c_pair_gamma_get(
                d, d_re, d_im, ai_to_k2, a->p[i], a->q[i], b->p[j], b->q[j]);
            aim_4c_pair_weight_term term = {lo, hi, aim_4c_pair_complex_mul(aim_4c_pair_complex_mul(ua, gamma), ub)};
            size_t pos = n_terms;
            while (pos > 0u && (terms[pos - 1u].key_lo > term.key_lo ||
                                (terms[pos - 1u].key_lo == term.key_lo && terms[pos - 1u].key_hi > term.key_hi))) {
                terms[pos] = terms[pos - 1u];
                --pos;
            }
            terms[pos] = term;
            ++n_terms;
        }
    }
    aim_4c_pair_complex sum = {0.0, 0.0};
    double abs_sum = 0.0;
    for (size_t k = 0; k < n_terms; ++k) {
        sum = aim_4c_pair_complex_add(sum, terms[k].value);
        abs_sum += hypot(terms[k].value.re, terms[k].value.im);
    }
    *sum_out = sum;
    *abs_sum_out = abs_sum;
}

static double aim_4c_pair_primitive_value(const aim_prim_term *term, const double xyz[3])
{
    double value = exp(-term->alpha * ((xyz[0] - term->center[0]) * (xyz[0] - term->center[0]) +
                                       (xyz[1] - term->center[1]) * (xyz[1] - term->center[1]) +
                                       (xyz[2] - term->center[2]) * (xyz[2] - term->center[2])));
    for (int k = 0; k < 3; ++k) {
        const int32_t power = term->exp_xyz[k];
        const double x = xyz[k] - term->center[k];
        for (int32_t p = 0; p < power; ++p) value *= x;
    }
    return value;
}

static size_t aim_4c_pair_kernel_e_offset(int32_t la, int32_t lb, int32_t t)
{
    const size_t nt = (size_t)la + (size_t)lb + 2u;
    return ((size_t)la * ((size_t)lb + 1u) + (size_t)lb) * nt + (size_t)t;
}

static int32_t aim_4c_pair_primitive_kernel(
    const aim_prim_term *ta, const aim_prim_term *tb, const double xyz[3],
    double ex[3][AIM_4C_PAIR_E_CAP], aim_4c_pair_kernel *out)
{
    if (!ta || !tb || !xyz || !out) return AIM_ERR_ARG;
    if (!isfinite(ta->alpha) || !isfinite(tb->alpha) || ta->alpha <= 0.0 || tb->alpha <= 0.0 ||
        !aim_coords_ok(ta->center, 3) || !aim_coords_ok(tb->center, 3)) return AIM_ERR_RANGE;
    const double p = ta->alpha + tb->alpha;
    if (!(p > 0.0) || !isfinite(p)) return AIM_ERR_RANGE;
    double reduced = ta->alpha * tb->alpha / p;
    double ab2 = 0.0;
    double P[3], X[3];
    for (int k = 0; k < 3; ++k) {
        const double ab = ta->center[k] - tb->center[k];
        ab2 += ab * ab;
        P[k] = (ta->alpha * ta->center[k] + tb->alpha * tb->center[k]) / p;
        X[k] = P[k] - xyz[k];
    }
    const double kab = exp(-reduced * ab2);
    const double T = p * (X[0] * X[0] + X[1] * X[1] + X[2] * X[2]);
    if (!isfinite(kab) || !isfinite(T)) return AIM_ERR_RANGE;

    int32_t la[3], lb[3];
    int32_t lpair = 0;
    for (int k = 0; k < 3; ++k) {
        la[k] = ta->exp_xyz[k];
        lb[k] = tb->exp_xyz[k];
        if (la[k] < 0 || lb[k] < 0 || la[k] > AIM_MAX_PRIM_L || lb[k] > AIM_MAX_PRIM_L) return AIM_ERR_RANGE;
        lpair += la[k] + lb[k];
        const size_t need = ((size_t)la[k] + 1u) * ((size_t)lb[k] + 1u) * ((size_t)la[k] + (size_t)lb[k] + 2u);
        if (need > AIM_4C_PAIR_E_CAP) return AIM_ERR_RANGE;
        aim_md_1d_gen_dyn(la[k], lb[k], p, P[k] - ta->center[k], P[k] - tb->center[k], k == 0 ? kab : 1.0, ex[k]);
    }
    if (lpair + 2 > AIM_MAX_LPAIR + 1) return AIM_ERR_RANGE;

    const int32_t l_c = lpair + 1;
    const int32_t l_r = lpair + 2;
    double boys[AIM_MAX_LPAIR + 3] = {0.0};
    double seed_c[AIM_MAX_LPAIR + 3];
    double seed_r[AIM_MAX_LPAIR + 3];
    double rc[AIM_NTUV_MAX];
    double rk[AIM_NTUV_MAX];
    aim_boys_vec(l_r, T, boys);
    double m2p = 1.0;
    const double pref_c = AIM_TWO_PI / p;
    for (int32_t n = 0; n <= l_c; ++n) {
        seed_c[n] = pref_c * m2p * boys[n];
        m2p *= -2.0 * p;
    }
    const double pref_r = -AIM_PI / (p * p);
    seed_r[0] = pref_r * (-((2.0 * T + 1.0) * boys[0] + exp(-T)));
    double m2pk = -2.0 * p;
    for (int32_t n = 1; n <= l_r; ++n) {
        seed_r[n] = pref_r * m2pk * (boys[n - 1] - boys[n]);
        m2pk *= -2.0 * p;
    }
    aim_hermite_seeded_R(l_c, X[0], X[1], X[2], seed_c, rc);
    aim_hermite_seeded_R(l_r, X[0], X[1], X[2], seed_r, rk);

    memset(out, 0, sizeof(*out));
    out->product_at_point = aim_4c_pair_primitive_value(ta, xyz) * aim_4c_pair_primitive_value(tb, xyz);
    for (int32_t t = 0; t <= la[0] + lb[0]; ++t) {
        const double e_x = ex[0][aim_4c_pair_kernel_e_offset(la[0], lb[0], t)];
        if (e_x == 0.0) continue;
        for (int32_t u = 0; u <= la[1] + lb[1]; ++u) {
            const double exy = e_x * ex[1][aim_4c_pair_kernel_e_offset(la[1], lb[1], u)];
            if (exy == 0.0) continue;
            for (int32_t v = 0; v <= la[2] + lb[2]; ++v) {
                const double e = exy * ex[2][aim_4c_pair_kernel_e_offset(la[2], lb[2], v)];
                if (e == 0.0) continue;
                out->coulomb += e * rc[aim_tuv_idx(t, u, v)];
                out->coulomb_source_derivative[0] -= e * rc[aim_tuv_idx(t + 1, u, v)];
                out->coulomb_source_derivative[1] -= e * rc[aim_tuv_idx(t, u + 1, v)];
                out->coulomb_source_derivative[2] -= e * rc[aim_tuv_idx(t, u, v + 1)];
                out->distance_source_hessian[0][0] += e * rk[aim_tuv_idx(t + 2, u, v)];
                out->distance_source_hessian[0][1] += e * rk[aim_tuv_idx(t + 1, u + 1, v)];
                out->distance_source_hessian[0][2] += e * rk[aim_tuv_idx(t + 1, u, v + 1)];
                out->distance_source_hessian[1][1] += e * rk[aim_tuv_idx(t, u + 2, v)];
                out->distance_source_hessian[1][2] += e * rk[aim_tuv_idx(t, u + 1, v + 1)];
                out->distance_source_hessian[2][2] += e * rk[aim_tuv_idx(t, u, v + 2)];
            }
        }
    }
    out->distance_source_hessian[1][0] = out->distance_source_hessian[0][1];
    out->distance_source_hessian[2][0] = out->distance_source_hessian[0][2];
    out->distance_source_hessian[2][1] = out->distance_source_hessian[1][2];
    if (!isfinite(out->product_at_point) || !isfinite(out->coulomb)) return AIM_ERR_RANGE;
    for (int k = 0; k < 3; ++k) {
        if (!isfinite(out->coulomb_source_derivative[k])) return AIM_ERR_RANGE;
        for (int j = 0; j < 3; ++j) {
            if (!isfinite(out->distance_source_hessian[k][j])) return AIM_ERR_RANGE;
        }
    }
    return AIM_OK;
}

static int32_t aim_4c_pair_coefficients_build(
    const aim_wfx_4c_density *d, aim_4c_pair_mode_basis *basis)
{
    const size_t n = (size_t)d->n_active_spinors;
    const size_t p = (size_t)d->n_prims;
    if (p > SIZE_MAX / 4u || p * 4u > SIZE_MAX / n || p * 4u * n > SIZE_MAX / sizeof(double))
        return AIM_ERR_RANGE;
    const size_t count = p * 4u * n;
    basis->coef_re = (double *)calloc(count > 0u ? count : 1u, sizeof(double));
    basis->coef_im = (double *)calloc(count > 0u ? count : 1u, sizeof(double));
    if (!basis->coef_re || !basis->coef_im) return AIM_ERR_NOMEM;
    if (d->n_prims <= 0) return AIM_OK;
    if (!d->nz_c_off || !d->prim_comp_base ||
        (d->nz_c_off[(size_t)d->n_prims * 2u] > 0u && (!d->nz_c_ai || !d->nz_c_re || !d->nz_c_im)))
        return AIM_ERR_PARSE;
    const size_t n_channels = (size_t)d->n_prims * 2u;
    const size_t total = d->nz_c_off[n_channels];
    size_t expected_begin = 0u;
    for (size_t ch = 0; ch < n_channels; ++ch) {
        const int32_t primitive = (int32_t)(ch / 2u);
        const int32_t base = (int32_t)d->prim_comp_base[primitive];
        if (base != 0 && base != 2) return AIM_ERR_PARSE;
        const int32_t component = base + (int32_t)(ch % 2u);
        if (component < 0 || component >= 4) return AIM_ERR_PARSE;
        const size_t begin = d->nz_c_off[ch], end = d->nz_c_off[ch + 1u];
        if (begin != expected_begin || end < begin || end > total) return AIM_ERR_PARSE;
        expected_begin = end;
        for (size_t k = begin; k < end; ++k) {
            const int32_t ai = d->nz_c_ai[k];
            if (ai < 0 || ai >= d->n_active_spinors || !isfinite(d->nz_c_re[k]) || !isfinite(d->nz_c_im[k]))
                return AIM_ERR_PARSE;
            const size_t i = aim_4c_pair_coef_index(d->n_active_spinors, primitive, component, ai);
            if (basis->coef_re[i] != 0.0 || basis->coef_im[i] != 0.0) return AIM_ERR_PARSE;
            basis->coef_re[i] = d->nz_c_re[k];
            basis->coef_im[i] = d->nz_c_im[k];
        }
    }
    if (expected_begin != total) return AIM_ERR_PARSE;
    return AIM_OK;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_mode_basis_build(
    const aim_wfx_4c_density *d, aim_4c_pair_mode_basis *basis_out)
{
    if (!d || !basis_out) return AIM_ERR_ARG;
    if (d->pair_unavailable || d->xc_tier == AIM_XC_UNAVAILABLE) return AIM_ERR_UNSUPPORTED;
    if (d->n_active_spinors <= 0 || d->n_prims <= 0 || !d->terms || !isfinite(d->electron_count) ||
        d->electron_count < 0.0)
        return AIM_ERR_RANGE;
    const size_t n = (size_t)d->n_active_spinors;
    if (n > SIZE_MAX / n) return AIM_ERR_RANGE;
    const size_t n_modes = n * n;
    if (n_modes > SIZE_MAX / sizeof(aim_4c_pair_mode_transition)) return AIM_ERR_RANGE;
    if (n_modes > SIZE_MAX / n_modes || n_modes * n_modes > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (n_modes * n_modes > (size_t)AIM_4C_PAIR_MODE_MAX_DENSE_BYTES / sizeof(double)) return AIM_ERR_RANGE;
    if (n_modes > (size_t)INT64_MAX) return AIM_ERR_RANGE;

    aim_4c_pair_mode_basis basis;
    memset(&basis, 0, sizeof(basis));
    basis.n_spinors = d->n_active_spinors;
    basis.n_prims = d->n_prims;
    basis.n_modes = n_modes;
    basis.transitions = (aim_4c_pair_mode_transition *)calloc(n_modes, sizeof(*basis.transitions));
    basis.ordered_pair_weights = (double *)calloc(n_modes * n_modes, sizeof(double));
    if (!basis.transitions || !basis.ordered_pair_weights) {
        aim_4c_pair_mode_basis_free(&basis);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_4c_pair_mode_transitions_build(d->n_active_spinors, n_modes, basis.transitions);
    if (rc != AIM_OK) { aim_4c_pair_mode_basis_free(&basis); return rc; }

    rc = aim_4c_pair_coefficients_build(d, &basis);
    if (rc != AIM_OK) { aim_4c_pair_mode_basis_free(&basis); return rc; }

    /* For an exactly known fixed-number one-electron state every ordered pair mode is absent.
     * Do not leave cancellation residue from D D - D D in the signed field contraction. */
    if (d->fixed_number_zero_pair || (!d->has_active_2rdm && d->xc_tier == AIM_XC_NONE &&
                                     fabs(d->electron_count - 1.0) <= 1e-12)) {
        *basis_out = basis;
        return AIM_OK;
    }

    if (!d->n_nz || !d->nz_ai_p || !d->nz_ai_q || !d->nz_re || !d->nz_im) {
        aim_4c_pair_mode_basis_free(&basis);
        return AIM_ERR_PARSE;
    }
    const size_t n2 = n * n;
    if (n2 > SIZE_MAX / sizeof(double)) { aim_4c_pair_mode_basis_free(&basis); return AIM_ERR_RANGE; }
    double *d_re = (double *)calloc(n2, sizeof(double));
    double *d_im = (double *)calloc(n2, sizeof(double));
    uint8_t *d_seen = (uint8_t *)calloc(n2, sizeof(uint8_t));
    int32_t *ai_to_k2 = NULL;
    if (!d_re || !d_im || !d_seen) {
        free(d_re); free(d_im); free(d_seen); aim_4c_pair_mode_basis_free(&basis);
        return AIM_ERR_NOMEM;
    }
    for (size_t k = 0; k < d->n_nz; ++k) {
        const int32_t p = d->nz_ai_p[k], q = d->nz_ai_q[k];
        if (p < 0 || q < 0 || p >= d->n_active_spinors || q >= d->n_active_spinors ||
            !isfinite(d->nz_re[k]) || !isfinite(d->nz_im[k])) {
            rc = AIM_ERR_PARSE; goto fail_density;
        }
        const size_t i = (size_t)p * n + (size_t)q;
        if (d_seen[i]) { rc = AIM_ERR_PARSE; goto fail_density; }
        d_seen[i] = 1u;
        d_re[i] = d->nz_re[k];
        d_im[i] = d->nz_im[k];
    }
    for (size_t p = 0; p < n; ++p) {
        for (size_t q = 0; q < n; ++q) {
            const size_t i = p * n + q, j = q * n + p;
            if (d_re[i] != d_re[j] || d_im[i] != -d_im[j]) { rc = AIM_ERR_PARSE; goto fail_density; }
        }
    }
    if (d->has_active_2rdm) {
        if (d->n_k2_act <= 0 || !d->k2_act_spinors || !d->k2_cum_re || !d->k2_cum_im) {
            rc = AIM_ERR_PARSE; goto fail_density;
        }
        const size_t nk = (size_t)d->n_k2_act;
        if (nk > SIZE_MAX / nk || nk * nk > SIZE_MAX / (nk * nk)) { rc = AIM_ERR_RANGE; goto fail_density; }
        const size_t nk4 = nk * nk * nk * nk;
        if (nk4 > SIZE_MAX / sizeof(double)) { rc = AIM_ERR_RANGE; goto fail_density; }
        ai_to_k2 = (int32_t *)malloc(n * sizeof(int32_t));
        if (!ai_to_k2) { rc = AIM_ERR_NOMEM; goto fail_density; }
        for (size_t p = 0; p < n; ++p) ai_to_k2[p] = -1;
        for (int32_t k = 0; k < d->n_k2_act; ++k) {
            const int32_t ai = d->k2_act_spinors[k];
            if (ai < 0 || ai >= d->n_active_spinors || ai_to_k2[ai] >= 0) { rc = AIM_ERR_PARSE; goto fail_density; }
            ai_to_k2[ai] = k;
        }
        for (size_t k = 0; k < nk4; ++k) {
            if (!isfinite(d->k2_cum_re[k]) || !isfinite(d->k2_cum_im[k])) { rc = AIM_ERR_PARSE; goto fail_density; }
        }
    }
    for (size_t a = 0; a < n_modes; ++a) {
        for (size_t b = 0; b < n_modes; ++b) {
            aim_4c_pair_complex sum;
            double abs_sum;
            const aim_4c_pair_mode_transition *ma = &basis.transitions[a];
            const aim_4c_pair_mode_transition *mb = &basis.transitions[b];
            aim_4c_pair_weight_entry(d, d_re, d_im, ai_to_k2, n, ma, mb, &sum, &abs_sum);
            if (!isfinite(sum.re) || !isfinite(sum.im) || !isfinite(abs_sum)) { rc = AIM_ERR_RANGE; goto fail_density; }
            const double tolerance = 128.0 * DBL_EPSILON * fmax(1.0, abs_sum);
            if (fabs(sum.im) > tolerance) { rc = AIM_ERR_PARSE; goto fail_density; }
            basis.ordered_pair_weights[a * n_modes + b] = sum.re;
        }
    }
    for (size_t a = 0; a < n_modes; ++a) {
        for (size_t b = 0; b < a; ++b) {
            if (basis.ordered_pair_weights[a * n_modes + b] != basis.ordered_pair_weights[b * n_modes + a]) {
                rc = AIM_ERR_PARSE; goto fail_density;
            }
        }
    }
    free(ai_to_k2); free(d_re); free(d_im); free(d_seen);
    *basis_out = basis;
    return AIM_OK;

fail_density:
    free(ai_to_k2); free(d_re); free(d_im); free(d_seen);
    aim_4c_pair_mode_basis_free(&basis);
    return rc;
}

AIM_INTERNAL AIM_MAYBE_UNUSED void aim_4c_pair_mode_basis_free(aim_4c_pair_mode_basis *basis)
{
    if (!basis) return;
    free(basis->transitions);
    free(basis->ordered_pair_weights);
    free(basis->coef_re);
    free(basis->coef_im);
    memset(basis, 0, sizeof(*basis));
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_mode_fields_at(
    const aim_wfx_4c_density *d, const aim_4c_pair_mode_basis *basis,
    const double xyz[3], aim_int mode_capacity, aim_4c_pair_field_mode *modes_out)
{
    if (!d || !basis || !xyz || !modes_out || mode_capacity < 0) return AIM_ERR_ARG;
    if (!aim_coords_ok(xyz, 3) || d->n_active_spinors <= 0 || d->n_prims <= 0 || !d->terms)
        return AIM_ERR_RANGE;
    if (basis->n_spinors != d->n_active_spinors || basis->n_prims != d->n_prims ||
        basis->n_modes != (size_t)d->n_active_spinors * (size_t)d->n_active_spinors ||
        !basis->transitions || !basis->ordered_pair_weights || !basis->coef_re || !basis->coef_im ||
        (uint64_t)mode_capacity < basis->n_modes)
        return AIM_ERR_ARG;
    const size_t n_modes = basis->n_modes;
    if (n_modes > SIZE_MAX / sizeof(aim_4c_pair_field_mode) || n_modes > SIZE_MAX / (4u * sizeof(double)))
        return AIM_ERR_RANGE;
    aim_4c_pair_field_mode *modes = (aim_4c_pair_field_mode *)calloc(n_modes, sizeof(*modes));
    aim_4c_pair_field_mode *corr = (aim_4c_pair_field_mode *)calloc(n_modes, sizeof(*corr));
    double *source_recon = (double *)calloc(n_modes * 4u, sizeof(double));
    double *source_corr = (double *)calloc(n_modes * 4u, sizeof(double));
    double e[3][AIM_4C_PAIR_E_CAP];
    if (!modes || !corr || !source_recon || !source_corr) {
        free(modes); free(corr); free(source_recon); free(source_corr);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_OK;
    for (int32_t mu = 0; mu < d->n_prims; ++mu) {
        for (int32_t nu = 0; nu < d->n_prims; ++nu) {
            aim_4c_pair_kernel kernel;
            rc = aim_4c_pair_primitive_kernel(&d->terms[mu], &d->terms[nu], xyz, e, &kernel);
            if (rc != AIM_OK) goto done;
            for (size_t mode = 0; mode < n_modes; ++mode) {
                const aim_4c_pair_mode_transition *tr = &basis->transitions[mode];
                const double charge = aim_4c_pair_mode_primitive_coefficient(basis, tr, mu, nu, 0);
                const double current[3] = {
                    aim_4c_pair_mode_primitive_coefficient(basis, tr, mu, nu, 1),
                    aim_4c_pair_mode_primitive_coefficient(basis, tr, mu, nu, 2),
                    aim_4c_pair_mode_primitive_coefficient(basis, tr, mu, nu, 3)
                };
                const size_t off = mode * 4u;
                aim_4c_pair_field_mode *m = &modes[mode];
                aim_4c_pair_field_mode *c = &corr[mode];
                aim_4c_pair_mode_kahan_add(charge * kernel.product_at_point, &source_recon[off], &source_corr[off]);
                aim_4c_pair_mode_kahan_add(charge * kernel.coulomb, &m->charge_potential, &c->charge_potential);
                for (int32_t axis = 0; axis < 3; ++axis) {
                    aim_4c_pair_mode_kahan_add(-charge * kernel.coulomb_source_derivative[axis],
                                               &m->electric_field[axis], &c->electric_field[axis]);
                }
                for (int32_t axis = 0; axis < 3; ++axis) {
                    aim_4c_pair_mode_kahan_add(current[axis] * kernel.product_at_point,
                                               &source_recon[off + (size_t)axis + 1u],
                                               &source_corr[off + (size_t)axis + 1u]);
                    aim_4c_pair_mode_kahan_add(current[axis] * kernel.coulomb, &m->current_potential[axis],
                                               &c->current_potential[axis]);
                    aim_4c_pair_mode_kahan_add(current[axis] * kernel.coulomb_source_derivative[axis],
                                               &m->current_divergence, &c->current_divergence);
                }
                aim_4c_pair_mode_kahan_add(current[2] * kernel.coulomb_source_derivative[1] -
                                           current[1] * kernel.coulomb_source_derivative[2],
                                           &m->current_curl[0], &c->current_curl[0]);
                aim_4c_pair_mode_kahan_add(current[0] * kernel.coulomb_source_derivative[2] -
                                           current[2] * kernel.coulomb_source_derivative[0],
                                           &m->current_curl[1], &c->current_curl[1]);
                aim_4c_pair_mode_kahan_add(current[1] * kernel.coulomb_source_derivative[0] -
                                           current[0] * kernel.coulomb_source_derivative[1],
                                           &m->current_curl[2], &c->current_curl[2]);
                for (int32_t axis = 0; axis < 3; ++axis) {
                    for (int32_t component = 0; component < 3; ++component) {
                        aim_4c_pair_mode_kahan_add(0.5 * current[component] *
                                                   kernel.distance_source_hessian[axis][component],
                                                   &m->retardation_potential[axis], &c->retardation_potential[axis]);
                    }
                }
            }
        }
    }
    for (size_t mode = 0; mode < n_modes; ++mode) {
        for (int32_t op = 0; op < 4; ++op) {
            const double val = source_recon[mode * 4u + (size_t)op];
            if (!isfinite(val)) { rc = AIM_ERR_RANGE; goto done; }
            if (op == 0) modes[mode].charge_source = val;
            else modes[mode].current_source_over_c[op - 1] = val;
        }
        if (!isfinite(modes[mode].charge_potential) || !isfinite(modes[mode].current_divergence)) {
            rc = AIM_ERR_RANGE; goto done;
        }
        for (int32_t k = 0; k < 3; ++k) {
            if (!isfinite(modes[mode].electric_field[k]) || !isfinite(modes[mode].current_potential[k]) ||
                !isfinite(modes[mode].current_curl[k]) || !isfinite(modes[mode].retardation_potential[k])) {
                rc = AIM_ERR_RANGE; goto done;
            }
        }
    }
    memcpy(modes_out, modes, n_modes * sizeof(*modes));

done:
    free(modes); free(corr); free(source_recon); free(source_corr);
    return rc;
}
