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
#define AIM_4C_PAIR_PREPARE_MAX_BYTES (32u * 1024u * 1024u)
/* Optional point-specific storage is private to each worker; larger bases use the direct path. */
#define AIM_4C_PAIR_RADIAL_WORKSPACE_MAX_BYTES (1024u * 1024u)

/* The direct path borrows the last three MD rows from generator scratch. A
 * prepared pair owns a compact copy of those same rows, with the same order. */
typedef struct aim_4c_pair_product {
    double p, center[3];
    int32_t degree[3], lpair;
    const double *axis[3];
} aim_4c_pair_product;

typedef struct aim_4c_pair_saved_product {
    aim_4c_pair_product product;
    double rows[AIM_MAX_LPAIR + 2]; /* sum(degree) + 3, lpair <= AIM_MAX_LPAIR - 1 */
} aim_4c_pair_saved_product;

typedef struct aim_4c_pair_flat_term {
    double e;
    uint16_t i000, i100, i010;
    uint16_t i200, i110, i020;
    uint32_t pad;
} aim_4c_pair_flat_term;

typedef struct aim_4c_pair_chg_op {
    uint32_t val_c_off;
    uint32_t beg;
    uint32_t end;
    uint8_t grp_a;
    uint8_t grp_b;
    double w;
} aim_4c_pair_chg_op;

typedef struct aim_4c_pair_cur_op {
    uint32_t val_c_off;
    uint32_t val_r_off;
    uint32_t beg;
    uint32_t end;
    uint16_t dst_off;
    double w;
} aim_4c_pair_cur_op;

typedef struct aim_4c_pair_preparation {
    const aim_wfx_4c_density *density;
    const aim_prim_term *terms;
    aim_4c_pair_saved_product *products; /* [mu,nu] */
    uint32_t *flat_off;                  /* [m * m + 1] */
    aim_4c_pair_flat_term *flat_terms;
    aim_4c_pair_chg_op *ll_ops;
    aim_4c_pair_chg_op *ss_ops;
    aim_4c_pair_cur_op *sl_ops;
    size_t n_ll_ops;
    size_t n_ss_ops;
    size_t n_sl_ops;
    size_t radial_pair_count;
    size_t radial_value_count;
    uint8_t radial_layout_ready;
} aim_4c_pair_preparation;

typedef struct aim_4c_pair_kernel {
    double coulomb;
    double coulomb_source_derivative[3];
    double distance_source_hessian[3][3];
    double product_at_point;
} aim_4c_pair_kernel;

struct aim_4c_pair_radial_entry {
    double p, center[3], T;
    int32_t degree[3], lpair, layout_lpair;
    size_t rep_pair;
    size_t value_offset;
    size_t radial_c_count, radial_r_count;
    int32_t valid;
    uint8_t need_rk;
};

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
static int32_t aim_4c_pair_density_bilinear_work(
    const aim_4c_bie_engine *eng, aim_4c_pair_complex *scratch,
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

    aim_4c_pair_complex *left_density = scratch ? scratch :
        (aim_4c_pair_complex *)malloc(n2 * sizeof(*left_density));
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
            if (!scratch) free(left_density);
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

    if (!scratch) free(left_density);
    const aim_4c_pair_complex result = aim_4c_pair_complex_add(
        aim_4c_pair_complex_sub(aim_4c_pair_complex_mul(sum_left, sum_right), exchange), cumulant);
    if (!isfinite(result.re) || !isfinite(result.im)) return AIM_ERR_RANGE;
    *out = result;
    return AIM_OK;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_density_bilinear(
    const aim_4c_bie_engine *eng, const aim_4c_pair_complex *left,
    const aim_4c_pair_complex *right, aim_4c_pair_complex *out)
{
    return aim_4c_pair_density_bilinear_work(eng, NULL, left, right, out);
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

static int32_t aim_4c_pair_product_build(
    const aim_prim_term *ta, const aim_prim_term *tb, double ex[3][AIM_4C_PAIR_E_CAP],
    aim_4c_pair_product *product)
{
    if (!isfinite(ta->alpha) || !isfinite(tb->alpha) || ta->alpha <= 0.0 || tb->alpha <= 0.0 ||
        !aim_coords_ok(ta->center, 3) || !aim_coords_ok(tb->center, 3)) return AIM_ERR_RANGE;
    const double p = ta->alpha + tb->alpha;
    if (!(p > 0.0) || !isfinite(p)) return AIM_ERR_RANGE;
    product->p = p;
    double reduced = ta->alpha * tb->alpha / p;
    double ab2 = 0.0;
    double *P = product->center;
    for (int k = 0; k < 3; ++k) {
        const double ab = ta->center[k] - tb->center[k];
        ab2 += ab * ab;
        P[k] = (ta->alpha * ta->center[k] + tb->alpha * tb->center[k]) / p;
        if (!isfinite(P[k])) return AIM_ERR_RANGE;
    }
    const double kab = exp(-reduced * ab2);
    if (!isfinite(kab)) return AIM_ERR_RANGE;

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
        product->degree[k] = la[k] + lb[k];
        product->axis[k] = ex[k] + aim_4c_pair_kernel_e_offset(la[k], lb[k], 0);
    }
    if (lpair + 2 > AIM_MAX_LPAIR + 1) return AIM_ERR_RANGE;
    product->lpair = lpair;
    return AIM_OK;
}

static int32_t aim_4c_pair_radial_argument(
    const aim_4c_pair_product *product, const double xyz[3], double X[3], double *T_out)
{
    if (!product || !xyz || !T_out) return AIM_ERR_ARG;
    const double p = product->p;
    double local_X[3];
    double *vec = X ? X : local_X;
    for (int k = 0; k < 3; ++k) vec[k] = product->center[k] - xyz[k];
    const double T = p * (vec[0] * vec[0] + vec[1] * vec[1] + vec[2] * vec[2]);
    if (!isfinite(T)) return AIM_ERR_RANGE;
    *T_out = T;
    return AIM_OK;
}

static int32_t aim_4c_pair_primitive_radial_ext(
    const aim_4c_pair_product *product, const double xyz[3],
    double *rc, double *rk, int need_rk, double *T_out)
{
    if (!product || !xyz || !rc || (need_rk && !rk)) return AIM_ERR_ARG;
    const double p = product->p;
    const int32_t lpair = product->lpair;
    if (lpair < 0 || lpair >= AIM_MAX_LPAIR) return AIM_ERR_RANGE;
    double X[3], T;
    int32_t rc_status = aim_4c_pair_radial_argument(product, xyz, X, &T);
    if (rc_status != AIM_OK) return rc_status;
    if (T_out) *T_out = T;

    const int32_t l_c = lpair + 1;
    const int32_t l_r = lpair + 2;
    double boys[AIM_MAX_LPAIR + 3];
    double seed_c[AIM_MAX_LPAIR + 3];
    aim_boys_vec(l_r, T, boys);
    double m2p = 1.0;
    const double pref_c = AIM_TWO_PI / p;
    for (int32_t n = 0; n <= l_c; ++n) {
        seed_c[n] = pref_c * m2p * boys[n];
        m2p *= -2.0 * p;
    }
    aim_hermite_seeded_R(l_c, X[0], X[1], X[2], seed_c, rc);
    if (need_rk) {
        double seed_r[AIM_MAX_LPAIR + 3];
        const double pref_r = -AIM_PI / (p * p);
        seed_r[0] = pref_r * (-((2.0 * T + 1.0) * boys[0] + exp(-T)));
        double m2pk = -2.0 * p;
        for (int32_t n = 1; n <= l_r; ++n) {
            seed_r[n] = pref_r * m2pk * (boys[n - 1] - boys[n]);
            m2pk *= -2.0 * p;
        }
        aim_hermite_seeded_R(l_r, X[0], X[1], X[2], seed_r, rk);
    }

    return AIM_OK;
}

static int32_t aim_4c_pair_primitive_radial(
    const aim_4c_pair_product *product, const double xyz[3], double *rc, double *rk, double *T_out)
{
    return aim_4c_pair_primitive_radial_ext(product, xyz, rc, rk, 1, T_out);
}

static int32_t aim_4c_pair_primitive_kernel_apply(
    const aim_4c_pair_product *product, const double *rc, const double *rk,
    double product_at_point, int need_charge, int need_current, aim_4c_pair_kernel *out)
{
    if (!product || !rc || !rk || !out) return AIM_ERR_ARG;

    memset(out, 0, sizeof(*out));
    out->product_at_point = product_at_point;
    if (product->lpair == 0) {
        const double e = product->axis[0][0] * product->axis[1][0] * product->axis[2][0];
        if (e != 0.0) {
            if (need_charge || need_current) {
                out->coulomb = e * rc[0];
                out->coulomb_source_derivative[0] = -e * rc[aim_tuv_idx(1, 0, 0)];
                out->coulomb_source_derivative[1] = -e * rc[aim_tuv_idx(0, 1, 0)];
                out->coulomb_source_derivative[2] = -e * rc[aim_tuv_idx(0, 0, 1)];
            }
            if (need_current) {
                out->distance_source_hessian[0][0] = e * rk[aim_tuv_idx(2, 0, 0)];
                out->distance_source_hessian[0][1] = e * rk[aim_tuv_idx(1, 1, 0)];
                out->distance_source_hessian[0][2] = e * rk[aim_tuv_idx(1, 0, 1)];
                out->distance_source_hessian[1][1] = e * rk[aim_tuv_idx(0, 2, 0)];
                out->distance_source_hessian[1][2] = e * rk[aim_tuv_idx(0, 1, 1)];
                out->distance_source_hessian[2][2] = e * rk[aim_tuv_idx(0, 0, 2)];
                out->distance_source_hessian[1][0] = out->distance_source_hessian[0][1];
                out->distance_source_hessian[2][0] = out->distance_source_hessian[0][2];
                out->distance_source_hessian[2][1] = out->distance_source_hessian[1][2];
            }
        }
    } else if (need_current) {
        for (int32_t t = 0; t <= product->degree[0]; ++t) {
            const double e_x = product->axis[0][t];
            if (e_x == 0.0) continue;
            for (int32_t u = 0; u <= product->degree[1]; ++u) {
                const double exy = e_x * product->axis[1][u];
                if (exy == 0.0) continue;
                for (int32_t v = 0; v <= product->degree[2]; ++v) {
                    const double e = exy * product->axis[2][v];
                    if (e == 0.0) continue;
                    const int rem = u + v;
                    const int s = t + rem;
                    const int d1 = ((s + 1) * (s + 2)) >> 1;
                    const int d2 = ((s + 2) * (s + 3)) >> 1;
                    const int i000 = aim_tuv_idx(t, u, v);
                    const int i100 = i000 + d1;
                    const int i010 = i100 + rem + 1;
                    const int i001 = i010 + 1;
                    const int i200 = i100 + d2;
                    const int i110 = i010 + d2;
                    const int i101 = i001 + d2;
                    const int i020 = i110 + rem + 2;
                    const int i011 = i020 + 1;
                    const int i002 = i020 + 2;
                    out->coulomb += e * rc[i000];
                    out->coulomb_source_derivative[0] -= e * rc[i100];
                    out->coulomb_source_derivative[1] -= e * rc[i010];
                    out->coulomb_source_derivative[2] -= e * rc[i001];
                    out->distance_source_hessian[0][0] += e * rk[i200];
                    out->distance_source_hessian[0][1] += e * rk[i110];
                    out->distance_source_hessian[0][2] += e * rk[i101];
                    out->distance_source_hessian[1][1] += e * rk[i020];
                    out->distance_source_hessian[1][2] += e * rk[i011];
                    out->distance_source_hessian[2][2] += e * rk[i002];
                }
            }
        }
        out->distance_source_hessian[1][0] = out->distance_source_hessian[0][1];
        out->distance_source_hessian[2][0] = out->distance_source_hessian[0][2];
        out->distance_source_hessian[2][1] = out->distance_source_hessian[1][2];
    } else if (need_charge) {
        for (int32_t t = 0; t <= product->degree[0]; ++t) {
            const double e_x = product->axis[0][t];
            if (e_x == 0.0) continue;
            for (int32_t u = 0; u <= product->degree[1]; ++u) {
                const double exy = e_x * product->axis[1][u];
                if (exy == 0.0) continue;
                for (int32_t v = 0; v <= product->degree[2]; ++v) {
                    const double e = exy * product->axis[2][v];
                    if (e == 0.0) continue;
                    const int rem = u + v;
                    const int s = t + rem;
                    const int d1 = ((s + 1) * (s + 2)) >> 1;
                    const int i000 = aim_tuv_idx(t, u, v);
                    const int i100 = i000 + d1;
                    const int i010 = i100 + rem + 1;
                    const int i001 = i010 + 1;
                    out->coulomb += e * rc[i000];
                    out->coulomb_source_derivative[0] -= e * rc[i100];
                    out->coulomb_source_derivative[1] -= e * rc[i010];
                    out->coulomb_source_derivative[2] -= e * rc[i001];
                }
            }
        }
    }
    if (!isfinite(out->product_at_point) || !isfinite(out->coulomb)) return AIM_ERR_RANGE;
    for (int k = 0; k < 3; ++k) {
        if (!isfinite(out->coulomb_source_derivative[k])) return AIM_ERR_RANGE;
        if (need_current) {
            for (int j = 0; j < 3; ++j) {
                if (!isfinite(out->distance_source_hessian[k][j])) return AIM_ERR_RANGE;
            }
        }
    }
    return AIM_OK;
}

static int32_t aim_4c_pair_primitive_kernel(
    const aim_prim_term *ta, const aim_prim_term *tb, const double xyz[3],
    double ex[3][AIM_4C_PAIR_E_CAP], const aim_4c_pair_product *product,
    double product_at_point, int need_charge, int need_current, aim_4c_pair_kernel *out)
{
    if (!ta || !tb || !xyz || !out) return AIM_ERR_ARG;
    aim_4c_pair_product direct;
    if (!product) {
        const int32_t rc = aim_4c_pair_product_build(ta, tb, ex, &direct);
        if (rc != AIM_OK) return rc;
        product = &direct;
    }
    double rc[AIM_NTUV_MAX];
    double rk[AIM_NTUV_MAX];
    int32_t status = aim_4c_pair_primitive_radial(product, xyz, rc, rk, NULL);
    if (status != AIM_OK) return status;
    return aim_4c_pair_primitive_kernel_apply(
        product, rc, rk, product_at_point, need_charge, need_current, out);
}

static int32_t aim_4c_pair_coefficients_build(
    const aim_wfx_4c_density *d, int32_t n_spinors, int32_t n_prims,
    double **coef_re_out, double **coef_im_out)
{
    if (!d || !coef_re_out || !coef_im_out || n_spinors <= 0 || n_prims <= 0 ||
        n_spinors != d->n_active_spinors || n_prims != d->n_prims) return AIM_ERR_ARG;
    *coef_re_out = NULL;
    *coef_im_out = NULL;
    const size_t n = (size_t)n_spinors;
    const size_t p = (size_t)n_prims;
    if (p > SIZE_MAX / 4u || p * 4u > SIZE_MAX / n || p * 4u * n > SIZE_MAX / sizeof(double))
        return AIM_ERR_RANGE;
    const size_t count = p * 4u * n;
    double *coef_re = (double *)calloc(count, sizeof(double));
    double *coef_im = (double *)calloc(count, sizeof(double));
    if (!coef_re || !coef_im) { free(coef_re); free(coef_im); return AIM_ERR_NOMEM; }
    if (!d->nz_c_off || !d->prim_comp_base ||
        (d->nz_c_off[p * 2u] > 0u && (!d->nz_c_ai || !d->nz_c_re || !d->nz_c_im))) {
        free(coef_re); free(coef_im); return AIM_ERR_PARSE;
    }
    const size_t n_channels = p * 2u;
    const size_t total = d->nz_c_off[n_channels];
    size_t expected_begin = 0u;
    for (size_t ch = 0; ch < n_channels; ++ch) {
        const int32_t primitive = (int32_t)(ch / 2u);
        const int32_t base = (int32_t)d->prim_comp_base[primitive];
        if (base != 0 && base != 2) goto malformed;
        const int32_t component = base + (int32_t)(ch % 2u);
        if (component < 0 || component >= 4) goto malformed;
        const size_t begin = d->nz_c_off[ch], end = d->nz_c_off[ch + 1u];
        if (begin != expected_begin || end < begin || end > total) goto malformed;
        expected_begin = end;
        for (size_t k = begin; k < end; ++k) {
            const int32_t ai = d->nz_c_ai[k];
            if (ai < 0 || ai >= n_spinors || !isfinite(d->nz_c_re[k]) || !isfinite(d->nz_c_im[k]))
                goto malformed;
            const size_t i = aim_4c_pair_coef_index(n_spinors, primitive, component, ai);
            if (coef_re[i] != 0.0 || coef_im[i] != 0.0) goto malformed;
            coef_re[i] = d->nz_c_re[k];
            coef_im[i] = d->nz_c_im[k];
        }
    }
    if (expected_begin != total) goto malformed;
    *coef_re_out = coef_re;
    *coef_im_out = coef_im;
    return AIM_OK;

malformed:
    free(coef_re);
    free(coef_im);
    return AIM_ERR_PARSE;
}

static int32_t aim_4c_pair_transition_state_validate(const aim_wfx_4c_density *d)
{
    if (!d) return AIM_ERR_ARG;
    if (d->pair_unavailable || d->xc_tier == AIM_XC_UNAVAILABLE) return AIM_ERR_UNSUPPORTED;
    if (d->n_active_spinors <= 0 || d->n_prims <= 0 || !d->terms ||
        !isfinite(d->electron_count) || d->electron_count < 0.0) return AIM_ERR_RANGE;
    if ((d->has_active_2rdm && d->xc_tier != AIM_XC_EXACT_2RDM) ||
        (!d->has_active_2rdm && d->xc_tier != AIM_XC_NONE && d->xc_tier != AIM_XC_HF_EXCHANGE) ||
        (!d->has_active_2rdm && d->xc_tier == AIM_XC_NONE && d->electron_count > 1.0 + 1e-12))
        return AIM_ERR_UNSUPPORTED;
    return AIM_OK;
}

static int32_t aim_4c_pair_build_row_groups(
    int32_t n_act_prim, size_t n_full_cols, const double *dense_full,
    int32_t *n_grp_out, int32_t **prim_grp_out, double **prim_w_out, int32_t **grp_rep_out)
{
    *n_grp_out = 0;
    *prim_grp_out = NULL;
    *prim_w_out = NULL;
    *grp_rep_out = NULL;
    if (n_act_prim <= 0) return AIM_OK;
    const size_t nr = (size_t)n_act_prim;
    int32_t *prim_grp = (int32_t *)malloc(nr * sizeof(*prim_grp));
    double *prim_w = (double *)malloc(nr * sizeof(*prim_w));
    int32_t *grp_rep = (int32_t *)malloc(nr * sizeof(*grp_rep));
    size_t *cmax = (size_t *)calloc(nr, sizeof(*cmax));
    double *rmax = (double *)calloc(nr, sizeof(*rmax));
    if (!prim_grp || !prim_w || !grp_rep || !cmax || !rmax) {
        free(prim_grp); free(prim_w); free(grp_rep); free(cmax); free(rmax);
        return AIM_ERR_NOMEM;
    }
    for (size_t r = 0u; r < nr; ++r) {
        prim_grp[r] = -1;
        prim_w[r] = 0.0;
        const double *row = dense_full + r * n_full_cols;
        size_t best_c = 0u;
        double best_v = 0.0;
        for (size_t c = 0u; c < n_full_cols; ++c) {
            const double av = fabs(row[c]);
            if (av > best_v) { best_v = av; best_c = c; }
        }
        cmax[r] = best_c;
        rmax[r] = best_v;
    }
    int32_t n_grp = 0;
    for (;;) {
        int32_t rep = -1;
        double best_rmax = -1.0;
        for (size_t r = 0u; r < nr; ++r) {
            if (prim_grp[r] >= 0) continue;
            if (rmax[r] > best_rmax) { best_rmax = rmax[r]; rep = (int32_t)r; }
        }
        if (rep < 0) break;
        const int32_t g = n_grp++;
        grp_rep[g] = rep;
        prim_grp[rep] = g;
        prim_w[rep] = 1.0;
        if (rmax[rep] > 0.0) {
            const size_t cm = cmax[rep];
            const double *row_rep = dense_full + (size_t)rep * n_full_cols;
            const double denom = row_rep[cm];
            const double tol = 16.0 * DBL_EPSILON * rmax[rep];
            for (size_t r = 0u; r < nr; ++r) {
                if (prim_grp[r] >= 0) continue;
                const double *row_r = dense_full + r * n_full_cols;
                const double ratio = row_r[cm] / denom;
                if (!isfinite(ratio) || ratio == 0.0) continue;
                int match = 1;
                for (size_t c = 0u; c < n_full_cols; ++c) {
                    if (row_rep[c] == 0.0) {
                        if (row_r[c] != 0.0) { match = 0; break; }
                    } else if (fabs(row_r[c] - ratio * row_rep[c]) > tol) {
                        match = 0;
                        break;
                    }
                }
                if (match) {
                    prim_grp[r] = g;
                    prim_w[r] = ratio;
                }
            }
        }
    }
    free(cmax);
    free(rmax);
    *n_grp_out = n_grp;
    *prim_grp_out = prim_grp;
    *prim_w_out = prim_w;
    *grp_rep_out = grp_rep;
    return AIM_OK;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_transition_basis_build(
    const aim_wfx_4c_density *d, aim_4c_pair_transition_basis *basis_out)
{
    if (!d || !basis_out || basis_out->density || basis_out->coef_re || basis_out->coef_im ||
        basis_out->prim_comp_mask || basis_out->chan_nz_off || basis_out->chan_nz_q ||
        basis_out->chan_nz_re || basis_out->chan_nz_im || basis_out->prim_l_idx ||
        basis_out->prim_s_idx || basis_out->dense_cl || basis_out->dense_cs ||
        basis_out->prim_l_grp || basis_out->prim_s_grp || basis_out->prim_l_w ||
        basis_out->prim_s_w || basis_out->dense_cl_grp || basis_out->dense_cs_grp ||
        basis_out->dense_cl_tilde ||
        basis_out->dense_clh_grp[0] || basis_out->dense_clh_grp[1] ||
        basis_out->dense_csh_grp[0] || basis_out->dense_csh_grp[1] ||
        basis_out->prepared) return AIM_ERR_ARG;
    int32_t rc = aim_4c_pair_transition_state_validate(d);
    if (rc != AIM_OK) return rc;
    aim_4c_pair_transition_basis basis;
    memset(&basis, 0, sizeof(basis));
    basis.density = d;
    basis.n_spinors = d->n_active_spinors;
    basis.n_prims = d->n_prims;
    rc = aim_4c_pair_coefficients_build(d, basis.n_spinors, basis.n_prims,
                                        &basis.coef_re, &basis.coef_im);
    if (rc != AIM_OK) { aim_4c_pair_transition_basis_free(&basis); return rc; }
    basis.prim_comp_mask = (uint8_t *)calloc((size_t)basis.n_prims, sizeof(*basis.prim_comp_mask));
    const size_t n_chan = 4u * (size_t)basis.n_prims;
    basis.chan_nz_off = (size_t *)calloc(n_chan + 1u, sizeof(*basis.chan_nz_off));
    if (!basis.prim_comp_mask || !basis.chan_nz_off) {
        aim_4c_pair_transition_basis_free(&basis);
        return AIM_ERR_NOMEM;
    }
    size_t total_nz = 0u;
    for (int32_t mu = 0; mu < basis.n_prims; ++mu) {
        uint8_t mask = 0u;
        for (int32_t c = 0; c < 4; ++c) {
            const uint8_t bit = c < 2 ? 1u : 2u;
            basis.chan_nz_off[(size_t)mu * 4u + (size_t)c] = total_nz;
            for (int32_t p = 0; p < basis.n_spinors; ++p) {
                const size_t idx = aim_4c_pair_coef_index(basis.n_spinors, mu, c, p);
                if (basis.coef_re[idx] != 0.0 || basis.coef_im[idx] != 0.0) {
                    mask |= bit;
                    ++total_nz;
                }
            }
        }
        basis.prim_comp_mask[mu] = mask;
    }
    basis.chan_nz_off[n_chan] = total_nz;
    const size_t alloc_nz = total_nz ? total_nz : 1u;
    basis.chan_nz_q = (int32_t *)malloc(alloc_nz * sizeof(*basis.chan_nz_q));
    basis.chan_nz_re = (double *)malloc(alloc_nz * sizeof(*basis.chan_nz_re));
    basis.chan_nz_im = (double *)malloc(alloc_nz * sizeof(*basis.chan_nz_im));
    if (!basis.chan_nz_q || !basis.chan_nz_re || !basis.chan_nz_im) {
        aim_4c_pair_transition_basis_free(&basis);
        return AIM_ERR_NOMEM;
    }
    size_t pos = 0u;
    for (int32_t mu = 0; mu < basis.n_prims; ++mu) {
        for (int32_t c = 0; c < 4; ++c) {
            for (int32_t p = 0; p < basis.n_spinors; ++p) {
                const size_t idx = aim_4c_pair_coef_index(basis.n_spinors, mu, c, p);
                if (basis.coef_re[idx] != 0.0 || basis.coef_im[idx] != 0.0) {
                    basis.chan_nz_q[pos] = p;
                    basis.chan_nz_re[pos] = basis.coef_re[idx];
                    basis.chan_nz_im[pos] = basis.coef_im[idx];
                    ++pos;
                }
            }
        }
    }
    {
        int32_t nl = 0, ns = 0;
        for (int32_t mu = 0; mu < basis.n_prims; ++mu) {
            if (basis.prim_comp_mask[mu] & 1u) ++nl;
            if (basis.prim_comp_mask[mu] & 2u) ++ns;
        }
        const size_t n = (size_t)basis.n_spinors;
        if (n > SIZE_MAX / 4u || (size_t)nl > SIZE_MAX / (4u * n) ||
            (size_t)ns > SIZE_MAX / (4u * n) ||
            (size_t)nl * 4u * n > SIZE_MAX / sizeof(double) ||
            (size_t)ns * 4u * n > SIZE_MAX / sizeof(double)) {
            aim_4c_pair_transition_basis_free(&basis);
            return AIM_ERR_RANGE;
        }
        basis.n_prim_l_act = nl;
        basis.n_prim_s_act = ns;
        basis.prim_l_idx = (int32_t *)malloc((nl > 0 ? (size_t)nl : 1u) * sizeof(*basis.prim_l_idx));
        basis.prim_s_idx = (int32_t *)malloc((ns > 0 ? (size_t)ns : 1u) * sizeof(*basis.prim_s_idx));
        basis.dense_cl = (double *)calloc(nl > 0 ? (size_t)nl * 4u * n : 1u, sizeof(*basis.dense_cl));
        basis.dense_cs = (double *)calloc(ns > 0 ? (size_t)ns * 4u * n : 1u, sizeof(*basis.dense_cs));
        basis.dense_cl_half = (double *)calloc(nl > 0 ? (size_t)nl * 4u * n : 1u, sizeof(*basis.dense_cl_half));
        basis.dense_cs_half = (double *)calloc(ns > 0 ? (size_t)ns * 4u * n : 1u, sizeof(*basis.dense_cs_half));
        if (!basis.prim_l_idx || !basis.prim_s_idx || !basis.dense_cl || !basis.dense_cs ||
            !basis.dense_cl_half || !basis.dense_cs_half) {
            aim_4c_pair_transition_basis_free(&basis);
            return AIM_ERR_NOMEM;
        }
        const size_t n2c = 2u * n;
        int32_t il = 0, is = 0;
        for (int32_t mu = 0; mu < basis.n_prims; ++mu) {
            if (basis.prim_comp_mask[mu] & 1u) {
                basis.prim_l_idx[il] = mu;
                double *row = basis.dense_cl + (size_t)il * 4u * n;
                double *row_h0 = basis.dense_cl_half + (size_t)il * n2c;
                double *row_h1 = basis.dense_cl_half + ((size_t)nl + (size_t)il) * n2c;
                for (int32_t q = 0; q < basis.n_spinors; ++q) {
                    const size_t i0 = aim_4c_pair_coef_index(basis.n_spinors, mu, 0, q);
                    const size_t i1 = aim_4c_pair_coef_index(basis.n_spinors, mu, 1, q);
                    row[0u * n + (size_t)q] = basis.coef_re[i0];
                    row[1u * n + (size_t)q] = basis.coef_im[i0];
                    row[2u * n + (size_t)q] = basis.coef_re[i1];
                    row[3u * n + (size_t)q] = basis.coef_im[i1];
                    row_h0[(size_t)q] = basis.coef_re[i0];
                    row_h0[n + (size_t)q] = basis.coef_im[i0];
                    row_h1[(size_t)q] = basis.coef_re[i1];
                    row_h1[n + (size_t)q] = basis.coef_im[i1];
                }
                ++il;
            }
            if (basis.prim_comp_mask[mu] & 2u) {
                basis.prim_s_idx[is] = mu;
                double *row = basis.dense_cs + (size_t)is * 4u * n;
                double *row_h0 = basis.dense_cs_half + (size_t)is * n2c;
                double *row_h1 = basis.dense_cs_half + ((size_t)ns + (size_t)is) * n2c;
                for (int32_t q = 0; q < basis.n_spinors; ++q) {
                    const size_t i2 = aim_4c_pair_coef_index(basis.n_spinors, mu, 2, q);
                    const size_t i3 = aim_4c_pair_coef_index(basis.n_spinors, mu, 3, q);
                    row[0u * n + (size_t)q] = basis.coef_re[i2];
                    row[1u * n + (size_t)q] = basis.coef_im[i2];
                    row[2u * n + (size_t)q] = basis.coef_re[i3];
                    row[3u * n + (size_t)q] = basis.coef_im[i3];
                    row_h0[(size_t)q] = basis.coef_re[i2];
                    row_h0[n + (size_t)q] = basis.coef_im[i2];
                    row_h1[(size_t)q] = basis.coef_re[i3];
                    row_h1[n + (size_t)q] = basis.coef_im[i3];
                }
                ++is;
            }
        }
        basis.n_cl_cols = 0;
        basis.n_cs_cols = 0;
        basis.cl_col_idx = (int32_t *)malloc(4u * n * sizeof(int32_t));
        basis.cs_col_idx = (int32_t *)malloc(4u * n * sizeof(int32_t));
        for (int half = 0; half < 2; ++half) {
            basis.n_clh_cols[half] = 0;
            basis.n_csh_cols[half] = 0;
            basis.clh_col_idx[half] = (int32_t *)malloc(n2c * sizeof(int32_t));
            basis.csh_col_idx[half] = (int32_t *)malloc(n2c * sizeof(int32_t));
        }
        if (!basis.cl_col_idx || !basis.cs_col_idx ||
            !basis.clh_col_idx[0] || !basis.clh_col_idx[1] ||
            !basis.csh_col_idx[0] || !basis.csh_col_idx[1]) {
            aim_4c_pair_transition_basis_free(&basis);
            return AIM_ERR_NOMEM;
        }
        for (size_t c = 0u; c < 4u * n; ++c) {
            int nz_l = 0, nz_s = 0;
            for (int32_t r = 0; r < nl; ++r)
                if (basis.dense_cl[(size_t)r * 4u * n + c] != 0.0) { nz_l = 1; break; }
            for (int32_t r = 0; r < ns; ++r)
                if (basis.dense_cs[(size_t)r * 4u * n + c] != 0.0) { nz_s = 1; break; }
            if (nz_l) basis.cl_col_idx[basis.n_cl_cols++] = (int32_t)c;
            if (nz_s) basis.cs_col_idx[basis.n_cs_cols++] = (int32_t)c;
        }
        for (int half = 0; half < 2; ++half) {
            const double *clh = basis.dense_cl_half + (size_t)half * (size_t)nl * n2c;
            const double *csh = basis.dense_cs_half + (size_t)half * (size_t)ns * n2c;
            for (size_t c = 0u; c < n2c; ++c) {
                int nz_l = 0, nz_s = 0;
                for (int32_t r = 0; r < nl; ++r)
                    if (clh[(size_t)r * n2c + c] != 0.0) { nz_l = 1; break; }
                for (int32_t r = 0; r < ns; ++r)
                    if (csh[(size_t)r * n2c + c] != 0.0) { nz_s = 1; break; }
                if (nz_l) basis.clh_col_idx[half][basis.n_clh_cols[half]++] = (int32_t)c;
                if (nz_s) basis.csh_col_idx[half][basis.n_csh_cols[half]++] = (int32_t)c;
            }
        }
        const size_t ncl = (size_t)basis.n_cl_cols;
        const size_t ncs = (size_t)basis.n_cs_cols;
        basis.dense_cl_act = (double *)malloc((nl > 0 && ncl > 0 ? (size_t)nl * ncl : 1u) * sizeof(double));
        basis.dense_cs_act = (double *)malloc((ns > 0 && ncs > 0 ? (size_t)ns * ncs : 1u) * sizeof(double));
        for (int half = 0; half < 2; ++half) {
            const size_t nclh = (size_t)basis.n_clh_cols[half];
            const size_t ncsh = (size_t)basis.n_csh_cols[half];
            basis.dense_cl_half_act[half] = (double *)malloc(
                (nl > 0 && nclh > 0 ? (size_t)nl * nclh : 1u) * sizeof(double));
            basis.dense_cs_half_act[half] = (double *)malloc(
                (ns > 0 && ncsh > 0 ? (size_t)ns * ncsh : 1u) * sizeof(double));
        }
        if (!basis.dense_cl_act || !basis.dense_cs_act ||
            !basis.dense_cl_half_act[0] || !basis.dense_cl_half_act[1] ||
            !basis.dense_cs_half_act[0] || !basis.dense_cs_half_act[1]) {
            aim_4c_pair_transition_basis_free(&basis);
            return AIM_ERR_NOMEM;
        }
        for (int32_t r = 0; r < nl; ++r) {
            for (size_t ci = 0u; ci < ncl; ++ci)
                basis.dense_cl_act[(size_t)r * ncl + ci] =
                    basis.dense_cl[(size_t)r * 4u * n + (size_t)basis.cl_col_idx[ci]];
        }
        for (int32_t r = 0; r < ns; ++r) {
            for (size_t ci = 0u; ci < ncs; ++ci)
                basis.dense_cs_act[(size_t)r * ncs + ci] =
                    basis.dense_cs[(size_t)r * 4u * n + (size_t)basis.cs_col_idx[ci]];
        }
        for (int half = 0; half < 2; ++half) {
            const double *clh = basis.dense_cl_half + (size_t)half * (size_t)nl * n2c;
            const double *csh = basis.dense_cs_half + (size_t)half * (size_t)ns * n2c;
            const size_t nclh = (size_t)basis.n_clh_cols[half];
            const size_t ncsh = (size_t)basis.n_csh_cols[half];
            for (int32_t r = 0; r < nl; ++r) {
                for (size_t ci = 0u; ci < nclh; ++ci)
                    basis.dense_cl_half_act[half][(size_t)r * nclh + ci] =
                        clh[(size_t)r * n2c + (size_t)basis.clh_col_idx[half][ci]];
            }
            for (int32_t r = 0; r < ns; ++r) {
                for (size_t ci = 0u; ci < ncsh; ++ci)
                    basis.dense_cs_half_act[half][(size_t)r * ncsh + ci] =
                        csh[(size_t)r * n2c + (size_t)basis.csh_col_idx[half][ci]];
            }
        }
        int32_t *grp_rep_l = NULL, *grp_rep_s = NULL;
        rc = aim_4c_pair_build_row_groups(
            nl, 4u * n, basis.dense_cl,
            &basis.n_grp_l, &basis.prim_l_grp, &basis.prim_l_w, &grp_rep_l);
        if (rc == AIM_OK) {
            rc = aim_4c_pair_build_row_groups(
                ns, 4u * n, basis.dense_cs,
                &basis.n_grp_s, &basis.prim_s_grp, &basis.prim_s_w, &grp_rep_s);
        }
        if (rc != AIM_OK) {
            free(grp_rep_l);
            free(grp_rep_s);
            aim_4c_pair_transition_basis_free(&basis);
            return rc;
        }
        const size_t ngl = (size_t)basis.n_grp_l;
        const size_t ngs = (size_t)basis.n_grp_s;
        basis.dense_cl_grp = (double *)malloc((ngl > 0u && ncl > 0u ? ngl * ncl : 1u) * sizeof(double));
        basis.dense_cs_grp = (double *)malloc((ngs > 0u && ncs > 0u ? ngs * ncs : 1u) * sizeof(double));
        basis.dense_cl_tilde = (double *)calloc(
            (ngl > 0u ? 4u * ngl * 2u * n : 1u), sizeof(double));
        for (int half = 0; half < 2; ++half) {
            const size_t nclh = (size_t)basis.n_clh_cols[half];
            const size_t ncsh = (size_t)basis.n_csh_cols[half];
            basis.dense_clh_grp[half] = (double *)malloc(
                (ngl > 0u && nclh > 0u ? ngl * nclh : 1u) * sizeof(double));
            basis.dense_csh_grp[half] = (double *)malloc(
                (ngs > 0u && ncsh > 0u ? ngs * ncsh : 1u) * sizeof(double));
        }
        if (!basis.dense_cl_grp || !basis.dense_cs_grp || !basis.dense_cl_tilde ||
            !basis.dense_clh_grp[0] || !basis.dense_clh_grp[1] ||
            !basis.dense_csh_grp[0] || !basis.dense_csh_grp[1]) {
            free(grp_rep_l);
            free(grp_rep_s);
            aim_4c_pair_transition_basis_free(&basis);
            return AIM_ERR_NOMEM;
        }
        double cl_row_stack[1024];
        double *cl_row = (4u * n <= 1024u) ? cl_row_stack : (double *)malloc(4u * n * sizeof(double));
        if (!cl_row) {
            free(grp_rep_l);
            free(grp_rep_s);
            aim_4c_pair_transition_basis_free(&basis);
            return AIM_ERR_NOMEM;
        }
        for (size_t I = 0u; I < ngl; ++I) {
            const size_t rep = (size_t)grp_rep_l[I];
            if (ncl > 0u)
                memcpy(basis.dense_cl_grp + I * ncl, basis.dense_cl_act + rep * ncl, ncl * sizeof(double));
            memset(cl_row, 0, 4u * n * sizeof(double));
            for (size_t ci = 0u; ci < ncl; ++ci)
                cl_row[(size_t)basis.cl_col_idx[ci]] = basis.dense_cl_grp[I * ncl + ci];
            double *t0 = basis.dense_cl_tilde + (4u * I + 0u) * n2c;
            double *t1 = basis.dense_cl_tilde + (4u * I + 1u) * n2c;
            double *t2 = basis.dense_cl_tilde + (4u * I + 2u) * n2c;
            double *t3 = basis.dense_cl_tilde + (4u * I + 3u) * n2c;
            for (size_t q = 0u; q < n; ++q) {
                const double l0r = cl_row[0u * n + q];
                const double l0i = cl_row[1u * n + q];
                const double l1r = cl_row[2u * n + q];
                const double l1i = cl_row[3u * n + q];
                t0[2u * q] = l0r;  t0[2u * q + 1u] = l0i;
                t1[2u * q] = l0i;  t1[2u * q + 1u] = -l0r;
                t2[2u * q] = l1r;  t2[2u * q + 1u] = l1i;
                t3[2u * q] = l1i;  t3[2u * q + 1u] = -l1r;
            }
            for (int half = 0; half < 2; ++half) {
                const size_t nclh = (size_t)basis.n_clh_cols[half];
                if (nclh > 0u)
                    memcpy(basis.dense_clh_grp[half] + I * nclh,
                           basis.dense_cl_half_act[half] + rep * nclh, nclh * sizeof(double));
            }
        }
        if (cl_row != cl_row_stack) free(cl_row);
        for (size_t A = 0u; A < ngs; ++A) {
            const size_t rep = (size_t)grp_rep_s[A];
            if (ncs > 0u)
                memcpy(basis.dense_cs_grp + A * ncs, basis.dense_cs_act + rep * ncs, ncs * sizeof(double));
            for (int half = 0; half < 2; ++half) {
                const size_t ncsh = (size_t)basis.n_csh_cols[half];
                if (ncsh > 0u)
                    memcpy(basis.dense_csh_grp[half] + A * ncsh,
                           basis.dense_cs_half_act[half] + rep * ncsh, ncsh * sizeof(double));
            }
        }
        free(grp_rep_l);
        free(grp_rep_s);
    }
    *basis_out = basis;
    return AIM_OK;
}

static void aim_4c_pair_preparation_free(aim_4c_pair_preparation *cache)
{
    if (!cache) return;
    free(cache->ll_ops);
    free(cache->ss_ops);
    free(cache->sl_ops);
    free(cache->flat_terms);
    free(cache->flat_off);
    free(cache->products);
    free(cache);
}

static int aim_4c_pair_build_radial_layout(
    const aim_wfx_4c_density *density, size_t *pair_count_out, size_t *value_count_out,
    int32_t **slot_map_out, struct aim_4c_pair_radial_entry **pairs_out);

/* Only a fixed, run-owned field plan opts in. Products depend solely on the
 * Gaussian primitive pair (no spinor coefficients, density contraction, point
 * value, Boys function, or observation-point derivative). An unavailable cache
 * leaves the direct product builder responsible for both values and errors. */
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_4c_pair_transition_basis_prepare(
    aim_4c_pair_transition_basis *basis, size_t max_bytes)
{
    if (!basis || basis->prepared || !basis->density || !basis->coef_re || !basis->coef_im ||
        basis->n_prims <= 0 || basis->n_spinors <= 0) return;
    const aim_wfx_4c_density *d = basis->density;
    if (!d->terms || basis->n_prims != d->n_prims || basis->n_spinors != d->n_active_spinors) return;
    const size_t m = (size_t)basis->n_prims;
    const size_t scratch = 3u * AIM_4C_PAIR_E_CAP * sizeof(double);
    const size_t fixed = sizeof(aim_4c_pair_preparation) + scratch;
    if (max_bytes > AIM_4C_PAIR_PREPARE_MAX_BYTES) max_bytes = AIM_4C_PAIR_PREPARE_MAX_BYTES;
    if (max_bytes < fixed || m > (max_bytes - fixed) / sizeof(aim_4c_pair_saved_product) / m) return;
    const size_t pairs = m * m;
    aim_4c_pair_preparation *cache = calloc(1, sizeof(*cache));
    if (!cache) return;
    cache->density = d;
    cache->terms = d->terms;
    cache->products = malloc(pairs * sizeof(*cache->products));
    double (*ex)[AIM_4C_PAIR_E_CAP] = malloc(scratch);
    if (!cache->products || !ex) goto fallback;
    for (int32_t mu = 0; mu < d->n_prims; ++mu) {
        for (int32_t nu = 0; nu < d->n_prims; ++nu) {
            const size_t pair = (size_t)mu * m + (size_t)nu;
            aim_4c_pair_saved_product *saved = &cache->products[pair];
            aim_4c_pair_product *product = &saved->product;
            if (aim_4c_pair_product_build(&d->terms[mu], &d->terms[nu], ex, product) != AIM_OK)
                goto fallback;
            size_t offset = 0;
            for (int k = 0; k < 3; ++k) {
                const size_t length = (size_t)product->degree[k] + 1u;
                memcpy(saved->rows + offset, product->axis[k], length * sizeof(double));
                product->axis[k] = saved->rows + offset;
                offset += length;
            }
        }
    }
    free(ex);
    {
        size_t total_flat = 0u;
        int flat_ok = 1;
        for (size_t pair = 0u; pair < pairs && flat_ok; ++pair) {
            const aim_4c_pair_product *product = &cache->products[pair].product;
            for (int32_t t = 0; t <= product->degree[0]; ++t) {
                const double e_x = product->axis[0][t];
                if (e_x == 0.0) continue;
                for (int32_t u = 0; u <= product->degree[1]; ++u) {
                    const double exy = e_x * product->axis[1][u];
                    if (exy == 0.0) continue;
                    for (int32_t v = 0; v <= product->degree[2]; ++v) {
                        const double ev = exy * product->axis[2][v];
                        if (ev == 0.0) continue;
                        const int rem = u + v;
                        const int s = t + rem;
                        const int d1 = ((s + 1) * (s + 2)) >> 1;
                        const int d2 = ((s + 2) * (s + 3)) >> 1;
                        const int i000 = aim_tuv_idx(t, u, v);
                        const int i100 = i000 + d1;
                        const int i010 = i100 + rem + 1;
                        const int i110 = i010 + d2;
                        const int i020 = i110 + rem + 2;
                        const int i002 = i020 + 2;
                        if (i002 < 0 || (uint32_t)i002 > UINT16_MAX || total_flat >= (size_t)UINT32_MAX) {
                            flat_ok = 0;
                            break;
                        }
                        ++total_flat;
                    }
                    if (!flat_ok) break;
                }
                if (!flat_ok) break;
            }
        }
        const size_t base_bytes = fixed + pairs * sizeof(*cache->products);
        const size_t off_bytes = (pairs <= SIZE_MAX - 1u &&
                                  pairs + 1u <= SIZE_MAX / sizeof(uint32_t))
            ? (pairs + 1u) * sizeof(uint32_t) : SIZE_MAX;
        const size_t term_bytes = total_flat <= SIZE_MAX / sizeof(aim_4c_pair_flat_term)
            ? total_flat * sizeof(aim_4c_pair_flat_term) : SIZE_MAX;
        if (flat_ok && off_bytes != SIZE_MAX && term_bytes != SIZE_MAX &&
            base_bytes <= max_bytes && off_bytes <= max_bytes - base_bytes &&
            term_bytes <= max_bytes - base_bytes - off_bytes) {
            uint32_t *flat_off = (uint32_t *)malloc(off_bytes);
            aim_4c_pair_flat_term *flat_terms = (aim_4c_pair_flat_term *)malloc(
                total_flat > 0u ? term_bytes : sizeof(aim_4c_pair_flat_term));
            if (flat_off && flat_terms) {
                uint32_t cursor = 0u;
                for (size_t pair = 0u; pair < pairs; ++pair) {
                    flat_off[pair] = cursor;
                    const aim_4c_pair_product *product = &cache->products[pair].product;
                    for (int32_t t = 0; t <= product->degree[0]; ++t) {
                        const double e_x = product->axis[0][t];
                        if (e_x == 0.0) continue;
                        for (int32_t u = 0; u <= product->degree[1]; ++u) {
                            const double exy = e_x * product->axis[1][u];
                            if (exy == 0.0) continue;
                            for (int32_t v = 0; v <= product->degree[2]; ++v) {
                                const double ev = exy * product->axis[2][v];
                                if (ev == 0.0) continue;
                                const int rem = u + v;
                                const int s = t + rem;
                                const int d1 = ((s + 1) * (s + 2)) >> 1;
                                const int d2 = ((s + 2) * (s + 3)) >> 1;
                                const int i000 = aim_tuv_idx(t, u, v);
                                const int i100 = i000 + d1;
                                const int i010 = i100 + rem + 1;
                                const int i200 = i100 + d2;
                                const int i110 = i010 + d2;
                                const int i020 = i110 + rem + 2;
                                aim_4c_pair_flat_term *ft = &flat_terms[cursor++];
                                ft->e = ev;
                                ft->i000 = (uint16_t)i000;
                                ft->i100 = (uint16_t)i100;
                                ft->i010 = (uint16_t)i010;
                                ft->i200 = (uint16_t)i200;
                                ft->i110 = (uint16_t)i110;
                                ft->i020 = (uint16_t)i020;
                                ft->pad = 0u;
                            }
                        }
                    }
                }
                flat_off[pairs] = cursor;
                cache->flat_off = flat_off;
                cache->flat_terms = flat_terms;
                const size_t used_bytes = base_bytes + off_bytes + term_bytes;
                if (basis->n_prim_l_act >= 0 && basis->n_prim_s_act >= 0 &&
                    basis->n_grp_l >= 0 && basis->n_grp_l <= 255 &&
                    basis->n_grp_s >= 0 && basis->n_grp_s <= 255 &&
                    basis->prim_l_idx && basis->prim_s_idx &&
                    basis->prim_l_grp && basis->prim_s_grp &&
                    basis->prim_l_w && basis->prim_s_w) {
                    const size_t nl = (size_t)basis->n_prim_l_act;
                    const size_t ns = (size_t)basis->n_prim_s_act;
                    const size_t ngl = (size_t)basis->n_grp_l;
                    const size_t ngs = (size_t)basis->n_grp_s;
                    const int use_k_ls = (ngs >= ngl);
                    const size_t n_ll = (nl <= (SIZE_MAX - 1u) / (nl > 0u ? nl : 1u)) ? (nl * (nl + 1u)) / 2u : SIZE_MAX;
                    const size_t n_ss = (ns <= (SIZE_MAX - 1u) / (ns > 0u ? ns : 1u)) ? (ns * (ns + 1u)) / 2u : SIZE_MAX;
                    const size_t n_sl = (ns == 0u || nl <= SIZE_MAX / ns) ? (ns * nl) : SIZE_MAX;
                    if (n_ll != SIZE_MAX && n_ss != SIZE_MAX && n_sl != SIZE_MAX &&
                        n_ll <= SIZE_MAX / sizeof(aim_4c_pair_chg_op) &&
                        n_ss <= SIZE_MAX / sizeof(aim_4c_pair_chg_op) &&
                        n_sl <= SIZE_MAX / sizeof(aim_4c_pair_cur_op)) {
                        const size_t ll_b = n_ll * sizeof(aim_4c_pair_chg_op);
                        const size_t ss_b = n_ss * sizeof(aim_4c_pair_chg_op);
                        const size_t sl_b = n_sl * sizeof(aim_4c_pair_cur_op);
                        if (used_bytes <= max_bytes &&
                            ll_b <= max_bytes - used_bytes &&
                            ss_b <= max_bytes - used_bytes - ll_b &&
                            sl_b <= max_bytes - used_bytes - ll_b - ss_b) {
                            aim_4c_pair_chg_op *ll_ops = (aim_4c_pair_chg_op *)malloc(ll_b > 0u ? ll_b : sizeof(*ll_ops));
                            aim_4c_pair_chg_op *ss_ops = (aim_4c_pair_chg_op *)malloc(ss_b > 0u ? ss_b : sizeof(*ss_ops));
                            aim_4c_pair_cur_op *sl_ops = (aim_4c_pair_cur_op *)malloc(sl_b > 0u ? sl_b : sizeof(*sl_ops));
                            size_t rad_pair_count = 0u, rad_value_count = 0u;
                            int32_t *rad_slot_map = NULL;
                            struct aim_4c_pair_radial_entry *rad_pairs = NULL;
                            int rad_ok = aim_4c_pair_build_radial_layout(
                                d, &rad_pair_count, &rad_value_count, &rad_slot_map, &rad_pairs);
                            if (ll_ops && ss_ops && sl_ops && rad_ok) {
                                size_t pos = 0u;
                                for (size_t i = 0u; i < nl && rad_ok; ++i) {
                                    const int32_t mu = basis->prim_l_idx[i];
                                    const size_t row_mu = (size_t)mu * m;
                                    const int32_t I = basis->prim_l_grp[i];
                                    const double wi = basis->prim_l_w[i];
                                    for (size_t j = i; j < nl; ++j) {
                                        const int32_t nu = basis->prim_l_idx[j];
                                        const size_t pair = mu <= nu ? (row_mu + (size_t)nu) : ((size_t)nu * m + (size_t)mu);
                                        const int32_t slot = rad_slot_map[pair];
                                        if (slot < 0 || (size_t)slot >= rad_pair_count ||
                                            rad_pairs[slot].value_offset > (size_t)UINT32_MAX) {
                                            rad_ok = 0;
                                            break;
                                        }
                                        const int32_t J = basis->prim_l_grp[j];
                                        const double wij = wi * basis->prim_l_w[j];
                                        aim_4c_pair_chg_op *op = &ll_ops[pos++];
                                        op->val_c_off = (uint32_t)rad_pairs[slot].value_offset;
                                        op->beg = flat_off[pair];
                                        op->end = flat_off[pair + 1u];
                                        op->w = (I == J && i != j) ? (2.0 * wij) : wij;
                                        op->grp_a = (uint8_t)I;
                                        op->grp_b = (uint8_t)J;
                                    }
                                }
                                pos = 0u;
                                for (size_t a = 0u; a < ns && rad_ok; ++a) {
                                    const int32_t mu = basis->prim_s_idx[a];
                                    const size_t row_mu = (size_t)mu * m;
                                    const int32_t A = basis->prim_s_grp[a];
                                    const double wa = basis->prim_s_w[a];
                                    for (size_t b = a; b < ns; ++b) {
                                        const int32_t nu = basis->prim_s_idx[b];
                                        const size_t pair = mu <= nu ? (row_mu + (size_t)nu) : ((size_t)nu * m + (size_t)mu);
                                        const int32_t slot = rad_slot_map[pair];
                                        if (slot < 0 || (size_t)slot >= rad_pair_count ||
                                            rad_pairs[slot].value_offset > (size_t)UINT32_MAX) {
                                            rad_ok = 0;
                                            break;
                                        }
                                        const int32_t B = basis->prim_s_grp[b];
                                        const double wab = wa * basis->prim_s_w[b];
                                        aim_4c_pair_chg_op *op = &ss_ops[pos++];
                                        op->val_c_off = (uint32_t)rad_pairs[slot].value_offset;
                                        op->beg = flat_off[pair];
                                        op->end = flat_off[pair + 1u];
                                        op->w = (A == B && a != b) ? (2.0 * wab) : wab;
                                        op->grp_a = (uint8_t)A;
                                        op->grp_b = (uint8_t)B;
                                    }
                                }
                                pos = 0u;
                                for (size_t a = 0u; a < ns && rad_ok; ++a) {
                                    const int32_t mu = basis->prim_s_idx[a];
                                    const size_t row_mu = (size_t)mu * m;
                                    const size_t A = (size_t)basis->prim_s_grp[a];
                                    const double wa = basis->prim_s_w[a];
                                    for (size_t j = 0u; j < nl; ++j) {
                                        const int32_t nu = basis->prim_l_idx[j];
                                        const size_t pair = mu <= nu ? (row_mu + (size_t)nu) : ((size_t)nu * m + (size_t)mu);
                                        const int32_t slot = rad_slot_map[pair];
                                        if (slot < 0 || (size_t)slot >= rad_pair_count ||
                                            rad_pairs[slot].value_offset > (size_t)UINT32_MAX ||
                                            rad_pairs[slot].radial_c_count > (size_t)UINT32_MAX - rad_pairs[slot].value_offset) {
                                            rad_ok = 0;
                                            break;
                                        }
                                        const size_t J = (size_t)basis->prim_l_grp[j];
                                        aim_4c_pair_cur_op *op = &sl_ops[pos++];
                                        op->val_c_off = (uint32_t)rad_pairs[slot].value_offset;
                                        op->val_r_off = (uint32_t)(rad_pairs[slot].value_offset + rad_pairs[slot].radial_c_count);
                                        op->beg = flat_off[pair];
                                        op->end = flat_off[pair + 1u];
                                        op->w = wa * basis->prim_l_w[j];
                                        op->dst_off = (uint16_t)(use_k_ls ? (J * ngs + A) : (A * ngl + J));
                                    }
                                }
                                    if (rad_ok) {
                                        /* Stably bucket ops by destination cell while preserving exact (i,j)/(a,b)/(a,j) order. */
                                        const size_t ll_keys = ngl * ngl;
                                        const size_t ss_keys = ngs * ngs;
                                        const size_t sl_keys = ngs * ngl;
                                        size_t max_keys = ll_keys;
                                        if (ss_keys > max_keys) max_keys = ss_keys;
                                        if (sl_keys > max_keys) max_keys = sl_keys;
                                        size_t max_ops = n_ll;
                                        if (n_ss > max_ops) max_ops = n_ss;
                                        if (n_sl > max_ops) max_ops = n_sl;
                                        size_t *cnt = max_keys > 0u ? (size_t *)malloc((max_keys + 1u) * sizeof(*cnt)) : NULL;
                                        aim_4c_pair_chg_op *chg_tmp = (n_ll > 0u || n_ss > 0u)
                                            ? (aim_4c_pair_chg_op *)malloc(((n_ll > n_ss ? n_ll : n_ss) > 0u ? (n_ll > n_ss ? n_ll : n_ss) : 1u) * sizeof(*chg_tmp)) : NULL;
                                        aim_4c_pair_cur_op *cur_tmp = n_sl > 0u
                                            ? (aim_4c_pair_cur_op *)malloc(n_sl * sizeof(*cur_tmp)) : NULL;
                                        if (cnt && (max_ops == 0u || ((n_ll == 0u && n_ss == 0u) || chg_tmp)) && (n_sl == 0u || cur_tmp)) {
                                            if (n_ll > 1u && ll_keys > 0u) {
                                                memset(cnt, 0, (ll_keys + 1u) * sizeof(*cnt));
                                                for (size_t k = 0u; k < n_ll; ++k) {
                                                    if (ll_ops[k].grp_a > ll_ops[k].grp_b) {
                                                        const uint8_t t = ll_ops[k].grp_a;
                                                        ll_ops[k].grp_a = ll_ops[k].grp_b;
                                                        ll_ops[k].grp_b = t;
                                                    }
                                                    ++cnt[(size_t)ll_ops[k].grp_a * ngl + (size_t)ll_ops[k].grp_b + 1u];
                                                }
                                                for (size_t k = 1u; k <= ll_keys; ++k) cnt[k] += cnt[k - 1u];
                                                for (size_t k = 0u; k < n_ll; ++k) {
                                                    const size_t key = (size_t)ll_ops[k].grp_a * ngl + (size_t)ll_ops[k].grp_b;
                                                    chg_tmp[cnt[key]++] = ll_ops[k];
                                                }
                                                memcpy(ll_ops, chg_tmp, n_ll * sizeof(*ll_ops));
                                            }
                                            if (n_ss > 1u && ss_keys > 0u) {
                                                memset(cnt, 0, (ss_keys + 1u) * sizeof(*cnt));
                                                for (size_t k = 0u; k < n_ss; ++k) {
                                                    if (ss_ops[k].grp_a > ss_ops[k].grp_b) {
                                                        const uint8_t t = ss_ops[k].grp_a;
                                                        ss_ops[k].grp_a = ss_ops[k].grp_b;
                                                        ss_ops[k].grp_b = t;
                                                    }
                                                    ++cnt[(size_t)ss_ops[k].grp_a * ngs + (size_t)ss_ops[k].grp_b + 1u];
                                                }
                                                for (size_t k = 1u; k <= ss_keys; ++k) cnt[k] += cnt[k - 1u];
                                                for (size_t k = 0u; k < n_ss; ++k) {
                                                    const size_t key = (size_t)ss_ops[k].grp_a * ngs + (size_t)ss_ops[k].grp_b;
                                                    chg_tmp[cnt[key]++] = ss_ops[k];
                                                }
                                                memcpy(ss_ops, chg_tmp, n_ss * sizeof(*ss_ops));
                                            }
                                            if (n_sl > 1u && sl_keys > 0u) {
                                                memset(cnt, 0, (sl_keys + 1u) * sizeof(*cnt));
                                                for (size_t k = 0u; k < n_sl; ++k)
                                                    ++cnt[(size_t)sl_ops[k].dst_off + 1u];
                                                for (size_t k = 1u; k <= sl_keys; ++k) cnt[k] += cnt[k - 1u];
                                                for (size_t k = 0u; k < n_sl; ++k)
                                                    cur_tmp[cnt[(size_t)sl_ops[k].dst_off]++] = sl_ops[k];
                                                memcpy(sl_ops, cur_tmp, n_sl * sizeof(*sl_ops));
                                            }
                                        }
                                        free(cnt);
                                        free(chg_tmp);
                                        free(cur_tmp);
                                        cache->ll_ops = ll_ops;
                                        cache->ss_ops = ss_ops;
                                        cache->sl_ops = sl_ops;
                                        cache->n_ll_ops = n_ll;
                                        cache->n_ss_ops = n_ss;
                                        cache->n_sl_ops = n_sl;
                                        cache->radial_pair_count = rad_pair_count;
                                        cache->radial_value_count = rad_value_count;
                                        cache->radial_layout_ready = 1u;
                                    } else {
                                    free(ll_ops);
                                    free(ss_ops);
                                    free(sl_ops);
                                }
                            } else {
                                free(ll_ops);
                                free(ss_ops);
                                free(sl_ops);
                            }
                            free(rad_slot_map);
                            free(rad_pairs);
                        }
                    }
                }
            } else {
                free(flat_off);
                free(flat_terms);
            }
        }
    }
    basis->prepared = cache;
    return;

fallback:
    free(ex);
    aim_4c_pair_preparation_free(cache);
}

AIM_INTERNAL AIM_MAYBE_UNUSED void aim_4c_pair_transition_basis_free(
    aim_4c_pair_transition_basis *basis)
{
    if (!basis) return;
    aim_4c_pair_preparation_free(basis->prepared);
    aim_4c_fast_plan_free(basis->fast);
    free(basis->prim_comp_mask);
    free(basis->chan_nz_off);
    free(basis->chan_nz_q);
    free(basis->chan_nz_re);
    free(basis->chan_nz_im);
    free(basis->prim_l_idx);
    free(basis->prim_s_idx);
    free(basis->dense_cl);
    free(basis->dense_cs);
    free(basis->dense_cl_half);
    free(basis->dense_cs_half);
    free(basis->cl_col_idx);
    free(basis->cs_col_idx);
    free(basis->clh_col_idx[0]);
    free(basis->clh_col_idx[1]);
    free(basis->csh_col_idx[0]);
    free(basis->csh_col_idx[1]);
    free(basis->dense_cl_act);
    free(basis->dense_cs_act);
    free(basis->dense_cl_half_act[0]);
    free(basis->dense_cl_half_act[1]);
    free(basis->dense_cs_half_act[0]);
    free(basis->dense_cs_half_act[1]);
    free(basis->prim_l_grp);
    free(basis->prim_s_grp);
    free(basis->prim_l_w);
    free(basis->prim_s_w);
    free(basis->dense_cl_grp);
    free(basis->dense_cs_grp);
    free(basis->dense_cl_tilde);
    free(basis->dense_clh_grp[0]);
    free(basis->dense_clh_grp[1]);
    free(basis->dense_csh_grp[0]);
    free(basis->dense_csh_grp[1]);
    free(basis->coef_re);
    free(basis->coef_im);
    memset(basis, 0, sizeof(*basis));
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

    rc = aim_4c_pair_coefficients_build(d, basis.n_spinors, basis.n_prims,
                                        &basis.coef_re, &basis.coef_im);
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
            const double prod_val = aim_4c_pair_primitive_value(&d->terms[mu], xyz) *
                                    aim_4c_pair_primitive_value(&d->terms[nu], xyz);
            rc = aim_4c_pair_primitive_kernel(&d->terms[mu], &d->terms[nu], xyz, e, NULL, prod_val, 1, 1, &kernel);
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

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_transition_fields_init(
    int32_t n_spinors, aim_4c_pair_transition_fields *fields_out)
{
    if (!fields_out || n_spinors <= 0) return AIM_ERR_ARG;
    if (fields_out->n_spinors != 0 || fields_out->values || fields_out->correction ||
        fields_out->row_work || fields_out->row_corr || fields_out->dgemm_work ||
        fields_out->dgemm_work_count != 0u || fields_out->density ||
        fields_out->radial_density || fields_out->radial_pairs || fields_out->radial_values ||
        fields_out->radial_slot_map || fields_out->radial_pair_count != 0u ||
        fields_out->radial_value_count != 0u || fields_out->radial_slot_map_count != 0u)
        return AIM_ERR_ARG;
    const size_t n = (size_t)n_spinors;
    if (n > SIZE_MAX / n || n > SIZE_MAX / 64u) return AIM_ERR_RANGE;
    const size_t n2 = n * n;
    if (n2 > SIZE_MAX / (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT) return AIM_ERR_RANGE;
    const size_t count = n2 * (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT;
    const size_t row_count = 64u * n;
    if (count > SIZE_MAX / sizeof(aim_4c_pair_complex) ||
        row_count > SIZE_MAX / sizeof(aim_4c_pair_complex)) return AIM_ERR_RANGE;
    aim_4c_pair_complex *values = (aim_4c_pair_complex *)calloc(count, sizeof(*values));
    aim_4c_pair_complex *correction = (aim_4c_pair_complex *)calloc(count, sizeof(*correction));
    aim_4c_pair_complex *row_work = (aim_4c_pair_complex *)calloc(row_count, sizeof(*row_work));
    aim_4c_pair_complex *row_corr = (aim_4c_pair_complex *)calloc(row_count, sizeof(*row_corr));
    if (!values || !correction || !row_work || !row_corr) {
        free(values); free(correction); free(row_work); free(row_corr);
        return AIM_ERR_NOMEM;
    }
    fields_out->n_spinors = n_spinors;
    fields_out->values = values;
    fields_out->correction = correction;
    fields_out->row_work = row_work;
    fields_out->row_corr = row_corr;
    return AIM_OK;
}

static size_t aim_4c_pair_radial_tuv_count(int32_t order)
{
    const size_t a = (size_t)order + 1u;
    const size_t b = (size_t)order + 2u;
    const size_t c = (size_t)order + 3u;
    return a * b * c / 6u;
}

static size_t aim_4c_pair_radial_index(size_t mu, size_t nu, size_t n_prims)
{
    /* Row mu starts after mu*n - mu*(mu-1)/2 entries; divide before multiplying. */
    size_t a = mu;
    size_t b = 2u * n_prims - mu + 1u;
    if ((a & 1u) == 0u) a /= 2u;
    else b /= 2u;
    return a * b + (nu - mu);
}

static int aim_4c_pair_radial_pair_count(size_t n_prims, size_t *count_out)
{
    if (!count_out || n_prims == SIZE_MAX) return 0;
    size_t a = n_prims, b = n_prims + 1u;
    if ((a & 1u) == 0u) a /= 2u;
    else b /= 2u;
    if (b == 0u || a > SIZE_MAX / b) return 0;
    *count_out = a * b;
    return 1;
}

static int aim_4c_pair_build_radial_layout(
    const aim_wfx_4c_density *density, size_t *pair_count_out, size_t *value_count_out,
    int32_t **slot_map_out, struct aim_4c_pair_radial_entry **pairs_out)
{
    *pair_count_out = 0u;
    *value_count_out = 0u;
    *slot_map_out = NULL;
    *pairs_out = NULL;
    if (!density || density->n_prims <= 1 || !density->terms) return 0;
    const size_t n = (size_t)density->n_prims;
    if (n > SIZE_MAX / n) return 0;
    const size_t slot_map_count = n * n;
    if (slot_map_count > SIZE_MAX / sizeof(int32_t)) return 0;
    const size_t slot_map_bytes = slot_map_count * sizeof(int32_t);
    if (slot_map_bytes >= AIM_4C_PAIR_RADIAL_WORKSPACE_MAX_BYTES) return 0;

    int32_t *prim_rg = (int32_t *)malloc(n * sizeof(*prim_rg));
    int32_t *prim_l = (int32_t *)malloc(n * sizeof(*prim_l));
    int32_t *rg_rep = (int32_t *)malloc(n * sizeof(*rg_rep));
    int32_t *slot_map = (int32_t *)malloc(slot_map_bytes);
    int32_t *rg_lpair_slot = NULL;
    struct aim_4c_pair_radial_entry *pairs = NULL;
    if (!prim_rg || !prim_l || !rg_rep || !slot_map) goto cleanup;

    size_t n_rg = 0u;
    for (int32_t mu = 0; mu < density->n_prims; ++mu) {
        const aim_prim_term *t = &density->terms[mu];
        int32_t l_mu = 0;
        for (int32_t axis = 0; axis < 3; ++axis) {
            if (t->exp_xyz[axis] < 0 || t->exp_xyz[axis] > AIM_MAX_PRIM_L) goto cleanup;
            l_mu += t->exp_xyz[axis];
        }
        prim_l[mu] = l_mu;
        size_t found = n_rg;
        for (size_t g = 0u; g < n_rg; ++g) {
            const aim_prim_term *s = &density->terms[rg_rep[g]];
            if (memcmp(&s->alpha, &t->alpha, sizeof(t->alpha)) == 0 &&
                memcmp(s->center, t->center, sizeof(t->center)) == 0) {
                found = g;
                break;
            }
        }
        if (found == n_rg) rg_rep[n_rg++] = mu;
        prim_rg[mu] = (int32_t)found;
    }

    size_t rg_pair_count = 0u;
    if (!aim_4c_pair_radial_pair_count(n_rg, &rg_pair_count)) goto cleanup;
    const size_t lpair_span = (size_t)AIM_MAX_LPAIR;
    if (lpair_span == 0u || rg_pair_count > SIZE_MAX / lpair_span) goto cleanup;
    const size_t lookup_count = rg_pair_count * lpair_span;
    if (lookup_count > AIM_4C_PAIR_RADIAL_WORKSPACE_MAX_BYTES / sizeof(*rg_lpair_slot)) goto cleanup;
    rg_lpair_slot = (int32_t *)malloc(lookup_count * sizeof(*rg_lpair_slot));
    if (!rg_lpair_slot) goto cleanup;
    for (size_t i = 0u; i < lookup_count; ++i) rg_lpair_slot[i] = -1;

    size_t pair_count = 0u;
    int32_t *slot_lpair = (int32_t *)malloc(lookup_count * sizeof(*slot_lpair));
    uint8_t *slot_need_rk = (uint8_t *)calloc(lookup_count, sizeof(*slot_need_rk));
    if (!slot_lpair || !slot_need_rk) {
        free(slot_lpair);
        free(slot_need_rk);
        goto cleanup;
    }
    for (int32_t mu = 0; mu < density->n_prims; ++mu) {
        for (int32_t nu = 0; nu < density->n_prims; ++nu) {
            const int32_t lpair = prim_l[mu] + prim_l[nu];
            if (lpair < 0 || (size_t)lpair >= lpair_span || lpair + 2 > AIM_MAX_LPAIR + 1) {
                free(slot_lpair);
                free(slot_need_rk);
                goto cleanup;
            }
            const size_t ra = (size_t)(prim_rg[mu] <= prim_rg[nu] ? prim_rg[mu] : prim_rg[nu]);
            const size_t rb = (size_t)(prim_rg[mu] <= prim_rg[nu] ? prim_rg[nu] : prim_rg[mu]);
            const size_t key = aim_4c_pair_radial_index(ra, rb, n_rg) * lpair_span + (size_t)lpair;
            int32_t slot = rg_lpair_slot[key];
            if (slot < 0) {
                if (pair_count >= (size_t)INT32_MAX) {
                    free(slot_lpair);
                    free(slot_need_rk);
                    goto cleanup;
                }
                slot = (int32_t)pair_count++;
                rg_lpair_slot[key] = slot;
                slot_lpair[slot] = lpair;
            }
            if (!density->prim_comp_base || density->prim_comp_base[mu] != density->prim_comp_base[nu])
                slot_need_rk[slot] = 1u;
            slot_map[(size_t)mu * n + (size_t)nu] = slot;
        }
    }
    size_t value_count = 0u;
    for (size_t s = 0u; s < pair_count; ++s) {
        const int32_t lpair = slot_lpair[s];
        const size_t pair_values = aim_4c_pair_radial_tuv_count(lpair + 1) +
            (slot_need_rk[s] ? aim_4c_pair_radial_tuv_count(lpair + 2) : 0u);
        if (value_count > SIZE_MAX - pair_values) {
            free(slot_lpair);
            free(slot_need_rk);
            goto cleanup;
        }
        value_count += pair_values;
    }
    free(slot_lpair);
    free(slot_need_rk);
    if (pair_count == 0u || value_count == 0u ||
        pair_count > SIZE_MAX / sizeof(*pairs) || value_count > SIZE_MAX / sizeof(double)) goto cleanup;
    const size_t pair_bytes = pair_count * sizeof(*pairs);
    const size_t value_bytes = value_count * sizeof(double);
    if (pair_bytes > AIM_4C_PAIR_RADIAL_WORKSPACE_MAX_BYTES - slot_map_bytes ||
        value_bytes > AIM_4C_PAIR_RADIAL_WORKSPACE_MAX_BYTES - slot_map_bytes - pair_bytes) goto cleanup;

    pairs = (struct aim_4c_pair_radial_entry *)calloc(pair_count, sizeof(*pairs));
    if (!pairs) goto cleanup;

    for (int32_t mu = 0; mu < density->n_prims; ++mu) {
        for (int32_t nu = 0; nu < density->n_prims; ++nu) {
            const int32_t slot = slot_map[(size_t)mu * n + (size_t)nu];
            struct aim_4c_pair_radial_entry *entry = &pairs[slot];
            if (!density->prim_comp_base || density->prim_comp_base[mu] != density->prim_comp_base[nu])
                entry->need_rk = 1u;
        }
    }
    size_t offset = 0u;
    for (int32_t mu = 0; mu < density->n_prims; ++mu) {
        for (int32_t nu = 0; nu < density->n_prims; ++nu) {
            const int32_t slot = slot_map[(size_t)mu * n + (size_t)nu];
            struct aim_4c_pair_radial_entry *entry = &pairs[slot];
            if (entry->radial_c_count != 0u) continue;
            const int32_t lpair = prim_l[mu] + prim_l[nu];
            entry->rep_pair = (size_t)mu * n + (size_t)nu;
            entry->value_offset = offset;
            entry->layout_lpair = lpair;
            entry->radial_c_count = aim_4c_pair_radial_tuv_count(lpair + 1);
            entry->radial_r_count = entry->need_rk ? aim_4c_pair_radial_tuv_count(lpair + 2) : 0u;
            offset += entry->radial_c_count + entry->radial_r_count;
        }
    }
    free(prim_rg);
    free(prim_l);
    free(rg_rep);
    free(rg_lpair_slot);
    *pair_count_out = pair_count;
    *value_count_out = value_count;
    *slot_map_out = slot_map;
    *pairs_out = pairs;
    return 1;

cleanup:
    free(prim_rg);
    free(prim_l);
    free(rg_rep);
    free(rg_lpair_slot);
    free(slot_map);
    free(pairs);
    return 0;
}

/* The Boys seeds and their Coulomb/Hessian R tables depend only on the radial Gaussian product
 * (alpha_a + alpha_b, P_ab, lpair = l_a + l_b), independent of how lpair splits across x, y, z.
 * Group primitives by exact (center, alpha) and allocate one entry per distinct (rg_lo, rg_hi, lpair)
 * tuple in each worker; exceeding the byte cap leaves the exact direct evaluator in use. */
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_4c_pair_transition_fields_prepare_radial(
    aim_4c_pair_transition_fields *fields, const aim_wfx_4c_density *density)
{
    if (!fields || !density || fields->n_spinors != density->n_active_spinors ||
        !fields->values || !fields->correction || fields->radial_density || fields->radial_pairs ||
        fields->radial_values || fields->radial_slot_map || density->n_prims <= 1 || !density->terms) return;
    size_t pair_count = 0u;
    size_t value_count = 0u;
    int32_t *slot_map = NULL;
    struct aim_4c_pair_radial_entry *pairs = NULL;
    if (!aim_4c_pair_build_radial_layout(density, &pair_count, &value_count, &slot_map, &pairs)) return;
    double *values = (double *)malloc(value_count * sizeof(*values));
    if (!values) {
        free(slot_map);
        free(pairs);
        return;
    }
    const size_t n = (size_t)density->n_prims;
    fields->radial_density = density;
    fields->radial_pairs = pairs;
    fields->radial_values = values;
    fields->radial_slot_map = slot_map;
    fields->radial_pair_count = pair_count;
    fields->radial_value_count = value_count;
    fields->radial_slot_map_count = n * n;
}

AIM_INTERNAL AIM_MAYBE_UNUSED void aim_4c_pair_transition_fields_free(
    aim_4c_pair_transition_fields *fields)
{
    if (!fields) return;
    free(fields->values);
    free(fields->correction);
    free(fields->row_work);
    free(fields->row_corr);
    free(fields->dgemm_work);
    free(fields->radial_pairs);
    free(fields->radial_values);
    free(fields->radial_slot_map);
    aim_4c_fast_work_free(fields->fast_work);
    memset(fields, 0, sizeof(*fields));
}

static int32_t aim_4c_pair_transition_matrix_hermitian(
    const aim_4c_pair_complex *matrix, size_t n)
{
    for (size_t p = 0; p < n; ++p) {
        for (size_t q = 0; q < n; ++q) {
            const aim_4c_pair_complex a = matrix[p * n + q];
            const aim_4c_pair_complex b = matrix[q * n + p];
            if (!isfinite(a.re) || !isfinite(a.im) || !isfinite(b.re) || !isfinite(b.im))
                return AIM_ERR_RANGE;
            const double scale = fmax(1.0, fmax(fmax(fabs(a.re), fabs(a.im)),
                                                fmax(fabs(b.re), fabs(b.im))));
            if (fabs(a.re - b.re) > 256.0 * DBL_EPSILON * scale ||
                fabs(a.im + b.im) > 256.0 * DBL_EPSILON * scale) return AIM_ERR_PARSE;
        }
    }
    return AIM_OK;
}

static void aim_4c_pair_radial_signature_set(
    struct aim_4c_pair_radial_entry *entry, const aim_4c_pair_product *product, double T)
{
    memcpy(&entry->p, &product->p, sizeof(entry->p));
    memcpy(entry->center, product->center, sizeof(entry->center));
    memcpy(&entry->T, &T, sizeof(entry->T));
    memcpy(entry->degree, product->degree, sizeof(entry->degree));
    entry->lpair = product->lpair;
}

static int aim_4c_pair_radial_signature_matches(
    const struct aim_4c_pair_radial_entry *entry, const aim_4c_pair_product *product)
{
    return entry->valid && entry->lpair == product->lpair &&
        entry->p == product->p &&
        entry->center[0] == product->center[0] &&
        entry->center[1] == product->center[1] &&
        entry->center[2] == product->center[2];
}

static int32_t aim_4c_pair_eval_kernel_sym(
    const aim_wfx_4c_density *d, const aim_4c_pair_preparation *cache,
    aim_4c_pair_transition_fields *fields, int radial_cache, const double xyz[3],
    double e[3][AIM_4C_PAIR_E_CAP], const double *prim_val,
    int32_t mu, int32_t nu, int need_charge, int need_current, aim_4c_pair_kernel *kernel)
{
    const int32_t lo = mu <= nu ? mu : nu;
    const int32_t hi = mu <= nu ? nu : mu;
    const size_t m = (size_t)d->n_prims;
    const size_t pair = (size_t)lo * m + (size_t)hi;
    const aim_4c_pair_product *product = cache ? &cache->products[pair].product : NULL;
    const double prod_val = prim_val[lo] * prim_val[hi];
    if (radial_cache) {
        aim_4c_pair_product direct_product;
        if (!product) {
            const int32_t prc = aim_4c_pair_product_build(&d->terms[lo], &d->terms[hi], e, &direct_product);
            if (prc != AIM_OK) return prc;
            product = &direct_product;
        }
        const int32_t slot = fields->radial_slot_map[pair];
        if (slot >= 0 && (size_t)slot < fields->radial_pair_count) {
            struct aim_4c_pair_radial_entry *entry = &fields->radial_pairs[slot];
            const size_t radial_c_count = aim_4c_pair_radial_tuv_count(product->lpair + 1);
            const size_t radial_r_count = entry->need_rk ? aim_4c_pair_radial_tuv_count(product->lpair + 2) : 0u;
            const int radial_layout_ok = entry->layout_lpair == product->lpair &&
                entry->radial_c_count == radial_c_count && entry->radial_r_count == radial_r_count &&
                (!need_current || entry->need_rk) &&
                entry->value_offset <= fields->radial_value_count &&
                radial_c_count <= fields->radial_value_count - entry->value_offset &&
                radial_r_count <= fields->radial_value_count - entry->value_offset - radial_c_count;
            if (radial_layout_ok && !entry->valid) {
                double *radial_c = fields->radial_values + entry->value_offset;
                double *radial_r = entry->need_rk ? (radial_c + radial_c_count) : NULL;
                double T = 0.0;
                const int32_t rrc = aim_4c_pair_primitive_radial_ext(
                    product, xyz, radial_c, radial_r, (int)entry->need_rk, &T);
                if (rrc == AIM_OK) {
                    aim_4c_pair_radial_signature_set(entry, product, T);
                    entry->valid = 1;
                    return aim_4c_pair_primitive_kernel_apply(
                        product, radial_c, radial_r ? radial_r : radial_c, prod_val,
                        need_charge, need_current, kernel);
                }
                return aim_4c_pair_primitive_kernel(
                    &d->terms[lo], &d->terms[hi], xyz, e, product, prod_val,
                    need_charge, need_current, kernel);
            }
            if (radial_layout_ok && aim_4c_pair_radial_signature_matches(entry, product)) {
                double *radial_c = fields->radial_values + entry->value_offset;
                double *radial_r = entry->need_rk ? (radial_c + radial_c_count) : radial_c;
                return aim_4c_pair_primitive_kernel_apply(
                    product, radial_c, radial_r, prod_val, need_charge, need_current, kernel);
            }
        }
    }
    return aim_4c_pair_primitive_kernel(
        &d->terms[lo], &d->terms[hi], xyz, e, product, prod_val, need_charge, need_current, kernel);
}

static int32_t aim_4c_pair_dgemm_reserve(aim_4c_pair_transition_fields *fields, size_t need)
{
    if (fields->dgemm_work_count >= need && fields->dgemm_work) return AIM_OK;
    if (need > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *buf = (double *)realloc(fields->dgemm_work, need * sizeof(double));
    if (!buf) return AIM_ERR_NOMEM;
    fields->dgemm_work = buf;
    fields->dgemm_work_count = need;
    return AIM_OK;
}

static int32_t aim_4c_pair_eval_charge_kc5(
    const aim_wfx_4c_density *d, const aim_4c_pair_preparation *cache,
    aim_4c_pair_transition_fields *fields, int radial_cache, const double xyz[3],
    double e[3][AIM_4C_PAIR_E_CAP], const double *prim_val,
    int32_t mu, int32_t nu, double kc[5])
{
    const int32_t lo = mu <= nu ? mu : nu;
    const int32_t hi = mu <= nu ? nu : mu;
    const size_t m = (size_t)d->n_prims;
    const size_t pair = (size_t)lo * m + (size_t)hi;
    if (radial_cache && cache && cache->flat_terms && cache->flat_off) {
        const aim_4c_pair_product *product = &cache->products[pair].product;
        const int32_t slot = fields->radial_slot_map[pair];
        if (slot >= 0 && (size_t)slot < fields->radial_pair_count) {
            struct aim_4c_pair_radial_entry *entry = &fields->radial_pairs[slot];
            const size_t rc_cnt = entry->radial_c_count;
            const size_t rr_cnt = entry->radial_r_count;
            const int layout_ok = entry->layout_lpair == product->lpair &&
                entry->value_offset <= fields->radial_value_count &&
                rc_cnt <= fields->radial_value_count - entry->value_offset &&
                rr_cnt <= fields->radial_value_count - entry->value_offset - rc_cnt;
            if (layout_ok) {
                double *radial_c = fields->radial_values + entry->value_offset;
                double *radial_r = entry->need_rk ? (radial_c + rc_cnt) : NULL;
                int ready = aim_4c_pair_radial_signature_matches(entry, product);
                if (!entry->valid) {
                    double T = 0.0;
                    if (aim_4c_pair_primitive_radial_ext(
                            product, xyz, radial_c, radial_r, (int)entry->need_rk, &T) == AIM_OK) {
                        aim_4c_pair_radial_signature_set(entry, product, T);
                        entry->valid = 1;
                        ready = 1;
                    }
                }
                if (ready) {
                    const double pv = prim_val[lo] * prim_val[hi];
                    const uint32_t beg = cache->flat_off[pair];
                    const uint32_t end = cache->flat_off[pair + 1u];
                    double c0 = 0.0, d0 = 0.0, d1 = 0.0, d2 = 0.0;
                    for (uint32_t idx = beg; idx < end; ++idx) {
                        const aim_4c_pair_flat_term * restrict ft = &cache->flat_terms[idx];
                        const double ev = ft->e;
                        c0 += ev * radial_c[ft->i000];
                        d0 += ev * radial_c[ft->i100];
                        d1 += ev * radial_c[ft->i010];
                        d2 += ev * radial_c[ft->i010 + 1u];
                    }
                    if (!isfinite(pv) || !isfinite(c0) || !isfinite(d0) || !isfinite(d1) || !isfinite(d2))
                        return AIM_ERR_RANGE;
                    kc[0] = pv;
                    kc[1] = c0;
                    kc[2] = d0;
                    kc[3] = d1;
                    kc[4] = d2;
                    return AIM_OK;
                }
            }
        }
    }
    aim_4c_pair_kernel kernel;
    const int32_t rc = aim_4c_pair_eval_kernel_sym(
        d, cache, fields, radial_cache, xyz, e, prim_val, mu, nu, 1, 0, &kernel);
    if (rc != AIM_OK) return rc;
    kc[0] = kernel.product_at_point;
    kc[1] = kernel.coulomb;
    kc[2] = -kernel.coulomb_source_derivative[0];
    kc[3] = -kernel.coulomb_source_derivative[1];
    kc[4] = -kernel.coulomb_source_derivative[2];
    return AIM_OK;
}

static int32_t aim_4c_pair_eval_current_ku11(
    const aim_wfx_4c_density *d, const aim_4c_pair_preparation *cache,
    aim_4c_pair_transition_fields *fields, int radial_cache, const double xyz[3],
    double e[3][AIM_4C_PAIR_E_CAP], const double *prim_val,
    int32_t mu, int32_t nu, double ku[11])
{
    const int32_t lo = mu <= nu ? mu : nu;
    const int32_t hi = mu <= nu ? nu : mu;
    const size_t m = (size_t)d->n_prims;
    const size_t pair = (size_t)lo * m + (size_t)hi;
    if (radial_cache && cache && cache->flat_terms && cache->flat_off) {
        const aim_4c_pair_product *product = &cache->products[pair].product;
        const int32_t slot = fields->radial_slot_map[pair];
        if (slot >= 0 && (size_t)slot < fields->radial_pair_count) {
            struct aim_4c_pair_radial_entry *entry = &fields->radial_pairs[slot];
            const size_t rc_cnt = entry->radial_c_count;
            const size_t rr_cnt = entry->radial_r_count;
            const int layout_ok = entry->layout_lpair == product->lpair &&
                entry->value_offset <= fields->radial_value_count &&
                rc_cnt <= fields->radial_value_count - entry->value_offset &&
                rr_cnt <= fields->radial_value_count - entry->value_offset - rc_cnt;
            if (layout_ok) {
                double *radial_c = fields->radial_values + entry->value_offset;
                double *radial_r = radial_c + rc_cnt;
                int ready = aim_4c_pair_radial_signature_matches(entry, product);
                if (!entry->valid) {
                    double T = 0.0;
                    if (aim_4c_pair_primitive_radial(product, xyz, radial_c, radial_r, &T) == AIM_OK) {
                        aim_4c_pair_radial_signature_set(entry, product, T);
                        entry->valid = 1;
                        ready = 1;
                    }
                }
                if (ready) {
                    const double pv = prim_val[lo] * prim_val[hi];
                    const uint32_t beg = cache->flat_off[pair];
                    const uint32_t end = cache->flat_off[pair + 1u];
                    double c0 = 0.0, d0 = 0.0, d1 = 0.0, d2 = 0.0;
                    double h00 = 0.0, h01 = 0.0, h02 = 0.0, h11 = 0.0, h12 = 0.0, h22 = 0.0;
                    for (uint32_t idx = beg; idx < end; ++idx) {
                        const aim_4c_pair_flat_term * restrict ft = &cache->flat_terms[idx];
                        const double ev = ft->e;
                        c0  += ev * radial_c[ft->i000];
                        d0  -= ev * radial_c[ft->i100];
                        d1  -= ev * radial_c[ft->i010];
                        d2  -= ev * radial_c[ft->i010 + 1u];
                        h00 += ev * radial_r[ft->i200];
                        h01 += ev * radial_r[ft->i110];
                        h02 += ev * radial_r[ft->i110 + 1u];
                        h11 += ev * radial_r[ft->i020];
                        h12 += ev * radial_r[ft->i020 + 1u];
                        h22 += ev * radial_r[ft->i020 + 2u];
                    }
                    ku[0] = pv;
                    ku[1] = c0;
                    ku[2] = d0;
                    ku[3] = d1;
                    ku[4] = d2;
                    ku[5] = 0.5 * h00;
                    ku[6] = 0.5 * h01;
                    ku[7] = 0.5 * h02;
                    ku[8] = 0.5 * h11;
                    ku[9] = 0.5 * h12;
                    ku[10] = 0.5 * h22;
                    if (!aim_all_finite(ku, 11u)) return AIM_ERR_RANGE;
                    return AIM_OK;
                }
            }
        }
    }
    aim_4c_pair_kernel kernel;
    const int32_t rc = aim_4c_pair_eval_kernel_sym(
        d, cache, fields, radial_cache, xyz, e, prim_val, mu, nu, 0, 1, &kernel);
    if (rc != AIM_OK) return rc;
    ku[0] = kernel.product_at_point;
    ku[1] = kernel.coulomb;
    ku[2] = kernel.coulomb_source_derivative[0];
    ku[3] = kernel.coulomb_source_derivative[1];
    ku[4] = kernel.coulomb_source_derivative[2];
    ku[5] = 0.5 * kernel.distance_source_hessian[0][0];
    ku[6] = 0.5 * kernel.distance_source_hessian[0][1];
    ku[7] = 0.5 * kernel.distance_source_hessian[0][2];
    ku[8] = 0.5 * kernel.distance_source_hessian[1][1];
    ku[9] = 0.5 * kernel.distance_source_hessian[1][2];
    ku[10] = 0.5 * kernel.distance_source_hessian[2][2];
    return AIM_OK;
}

static inline void aim_4c_pair_pauli_accum(
    double dst[4], double sign, int axis,
    double s2r, double s2i, double s3r, double s3i)
{
    if (axis == 0) {
        dst[0] -= sign * s3r; dst[1] -= sign * s3i;
        dst[2] -= sign * s2r; dst[3] -= sign * s2i;
    } else if (axis == 1) {
        dst[0] -= sign * s3i; dst[1] += sign * s3r;
        dst[2] += sign * s2i; dst[3] -= sign * s2r;
    } else {
        dst[0] -= sign * s2r; dst[1] -= sign * s2i;
        dst[2] += sign * s3r; dst[3] += sign * s3i;
    }
}

static inline void aim_4c_pair_add_sym_block(
    aim_4c_pair_complex *mat, size_t n, size_t p, size_t q, double re, double im, double sign)
{
    const size_t pq = p * n + q;
    const size_t qp = q * n + p;
    mat[pq].re += sign * re;
    mat[pq].im += sign * im;
    mat[qp].re += sign * re;
    mat[qp].im -= sign * im;
}

static void aim_4c_pair_gemm_nn(
    int32_t m, int32_t n, int32_t k, const double * restrict A, const double * restrict B,
    double beta, double * restrict C)
{
    const size_t ns = (size_t)n;
    const size_t ks = (size_t)k;
#if defined(AIM_HAVE_X86_SSE2)
    const __m128d betav = _mm_set1_pd(beta);
    int32_t i = 0;
    for (; i + 3 < m; i += 4) {
        double * restrict c_row0 = C + (size_t)i * ns;
        double * restrict c_row1 = c_row0 + ns;
        double * restrict c_row2 = c_row1 + ns;
        double * restrict c_row3 = c_row2 + ns;
        const double * restrict a_row0 = A + (size_t)i * ks;
        const double * restrict a_row1 = a_row0 + ks;
        const double * restrict a_row2 = a_row1 + ks;
        const double * restrict a_row3 = a_row2 + ks;
        int32_t j = 0;
        for (; j + 3 < n; j += 4) {
            __m128d c00, c01, c10, c11, c20, c21, c30, c31;
            if (beta == 0.0) {
                c00 = _mm_setzero_pd(); c01 = _mm_setzero_pd();
                c10 = _mm_setzero_pd(); c11 = _mm_setzero_pd();
                c20 = _mm_setzero_pd(); c21 = _mm_setzero_pd();
                c30 = _mm_setzero_pd(); c31 = _mm_setzero_pd();
            } else if (beta == 1.0) {
                c00 = _mm_loadu_pd(c_row0 + j); c01 = _mm_loadu_pd(c_row0 + j + 2);
                c10 = _mm_loadu_pd(c_row1 + j); c11 = _mm_loadu_pd(c_row1 + j + 2);
                c20 = _mm_loadu_pd(c_row2 + j); c21 = _mm_loadu_pd(c_row2 + j + 2);
                c30 = _mm_loadu_pd(c_row3 + j); c31 = _mm_loadu_pd(c_row3 + j + 2);
            } else {
                c00 = _mm_mul_pd(_mm_loadu_pd(c_row0 + j), betav);
                c01 = _mm_mul_pd(_mm_loadu_pd(c_row0 + j + 2), betav);
                c10 = _mm_mul_pd(_mm_loadu_pd(c_row1 + j), betav);
                c11 = _mm_mul_pd(_mm_loadu_pd(c_row1 + j + 2), betav);
                c20 = _mm_mul_pd(_mm_loadu_pd(c_row2 + j), betav);
                c21 = _mm_mul_pd(_mm_loadu_pd(c_row2 + j + 2), betav);
                c30 = _mm_mul_pd(_mm_loadu_pd(c_row3 + j), betav);
                c31 = _mm_mul_pd(_mm_loadu_pd(c_row3 + j + 2), betav);
            }
            for (int32_t p = 0; p < k; ++p) {
                const double * restrict b_row = B + (size_t)p * ns + (size_t)j;
                const __m128d b0 = _mm_loadu_pd(b_row);
                const __m128d b1 = _mm_loadu_pd(b_row + 2);
                const __m128d a0 = _mm_set1_pd(a_row0[p]);
                const __m128d a1 = _mm_set1_pd(a_row1[p]);
                const __m128d a2 = _mm_set1_pd(a_row2[p]);
                const __m128d a3 = _mm_set1_pd(a_row3[p]);
                c00 = _mm_add_pd(c00, _mm_mul_pd(a0, b0));
                c01 = _mm_add_pd(c01, _mm_mul_pd(a0, b1));
                c10 = _mm_add_pd(c10, _mm_mul_pd(a1, b0));
                c11 = _mm_add_pd(c11, _mm_mul_pd(a1, b1));
                c20 = _mm_add_pd(c20, _mm_mul_pd(a2, b0));
                c21 = _mm_add_pd(c21, _mm_mul_pd(a2, b1));
                c30 = _mm_add_pd(c30, _mm_mul_pd(a3, b0));
                c31 = _mm_add_pd(c31, _mm_mul_pd(a3, b1));
            }
            _mm_storeu_pd(c_row0 + j, c00); _mm_storeu_pd(c_row0 + j + 2, c01);
            _mm_storeu_pd(c_row1 + j, c10); _mm_storeu_pd(c_row1 + j + 2, c11);
            _mm_storeu_pd(c_row2 + j, c20); _mm_storeu_pd(c_row2 + j + 2, c21);
            _mm_storeu_pd(c_row3 + j, c30); _mm_storeu_pd(c_row3 + j + 2, c31);
        }
        for (; j + 1 < n; j += 2) {
            __m128d c0, c1, c2, c3;
            if (beta == 0.0) {
                c0 = _mm_setzero_pd(); c1 = _mm_setzero_pd();
                c2 = _mm_setzero_pd(); c3 = _mm_setzero_pd();
            } else if (beta == 1.0) {
                c0 = _mm_loadu_pd(c_row0 + j); c1 = _mm_loadu_pd(c_row1 + j);
                c2 = _mm_loadu_pd(c_row2 + j); c3 = _mm_loadu_pd(c_row3 + j);
            } else {
                c0 = _mm_mul_pd(_mm_loadu_pd(c_row0 + j), betav);
                c1 = _mm_mul_pd(_mm_loadu_pd(c_row1 + j), betav);
                c2 = _mm_mul_pd(_mm_loadu_pd(c_row2 + j), betav);
                c3 = _mm_mul_pd(_mm_loadu_pd(c_row3 + j), betav);
            }
            for (int32_t p = 0; p < k; ++p) {
                const __m128d b0 = _mm_loadu_pd(B + (size_t)p * ns + (size_t)j);
                c0 = _mm_add_pd(c0, _mm_mul_pd(_mm_set1_pd(a_row0[p]), b0));
                c1 = _mm_add_pd(c1, _mm_mul_pd(_mm_set1_pd(a_row1[p]), b0));
                c2 = _mm_add_pd(c2, _mm_mul_pd(_mm_set1_pd(a_row2[p]), b0));
                c3 = _mm_add_pd(c3, _mm_mul_pd(_mm_set1_pd(a_row3[p]), b0));
            }
            _mm_storeu_pd(c_row0 + j, c0); _mm_storeu_pd(c_row1 + j, c1);
            _mm_storeu_pd(c_row2 + j, c2); _mm_storeu_pd(c_row3 + j, c3);
        }
        if (j < n) {
            double c0 = (beta == 0.0) ? 0.0 : (beta == 1.0 ? c_row0[j] : c_row0[j] * beta);
            double c1 = (beta == 0.0) ? 0.0 : (beta == 1.0 ? c_row1[j] : c_row1[j] * beta);
            double c2 = (beta == 0.0) ? 0.0 : (beta == 1.0 ? c_row2[j] : c_row2[j] * beta);
            double c3 = (beta == 0.0) ? 0.0 : (beta == 1.0 ? c_row3[j] : c_row3[j] * beta);
            for (int32_t p = 0; p < k; ++p) {
                const double bp = B[(size_t)p * ns + (size_t)j];
                c0 += a_row0[p] * bp;
                c1 += a_row1[p] * bp;
                c2 += a_row2[p] * bp;
                c3 += a_row3[p] * bp;
            }
            c_row0[j] = c0; c_row1[j] = c1; c_row2[j] = c2; c_row3[j] = c3;
        }
    }
    for (; i < m; ++i) {
        double * restrict c_row = C + (size_t)i * ns;
        const double * restrict a_row = A + (size_t)i * ks;
        int32_t j = 0;
        for (; j + 3 < n; j += 4) {
            __m128d c0, c1;
            if (beta == 0.0) {
                c0 = _mm_setzero_pd(); c1 = _mm_setzero_pd();
            } else if (beta == 1.0) {
                c0 = _mm_loadu_pd(c_row + j); c1 = _mm_loadu_pd(c_row + j + 2);
            } else {
                c0 = _mm_mul_pd(_mm_loadu_pd(c_row + j), betav);
                c1 = _mm_mul_pd(_mm_loadu_pd(c_row + j + 2), betav);
            }
            for (int32_t p = 0; p < k; ++p) {
                const double * restrict b_row = B + (size_t)p * ns + (size_t)j;
                const __m128d av = _mm_set1_pd(a_row[p]);
                c0 = _mm_add_pd(c0, _mm_mul_pd(av, _mm_loadu_pd(b_row)));
                c1 = _mm_add_pd(c1, _mm_mul_pd(av, _mm_loadu_pd(b_row + 2)));
            }
            _mm_storeu_pd(c_row + j, c0);
            _mm_storeu_pd(c_row + j + 2, c1);
        }
        for (; j + 1 < n; j += 2) {
            __m128d c0;
            if (beta == 0.0) c0 = _mm_setzero_pd();
            else if (beta == 1.0) c0 = _mm_loadu_pd(c_row + j);
            else c0 = _mm_mul_pd(_mm_loadu_pd(c_row + j), betav);
            for (int32_t p = 0; p < k; ++p) {
                c0 = _mm_add_pd(c0, _mm_mul_pd(_mm_set1_pd(a_row[p]), _mm_loadu_pd(B + (size_t)p * ns + (size_t)j)));
            }
            _mm_storeu_pd(c_row + j, c0);
        }
        if (j < n) {
            double c0 = (beta == 0.0) ? 0.0 : (beta == 1.0 ? c_row[j] : c_row[j] * beta);
            for (int32_t p = 0; p < k; ++p) {
                c0 += a_row[p] * B[(size_t)p * ns + (size_t)j];
            }
            c_row[j] = c0;
        }
    }
#else
    for (int32_t i = 0; i < m; ++i) {
        double * restrict c_row = C + (size_t)i * ns;
        if (beta == 0.0) {
            memset(c_row, 0, ns * sizeof(double));
        } else if (beta != 1.0) {
            for (int32_t j = 0; j < n; ++j) c_row[j] *= beta;
        }
        const double * restrict a_row = A + (size_t)i * ks;
        for (int32_t p = 0; p < k; ++p) {
            const double aip = a_row[p];
            if (aip == 0.0) continue;
            const double * restrict b_row = B + (size_t)p * ns;
            for (int32_t j = 0; j < n; ++j) c_row[j] += aip * b_row[j];
        }
    }
#endif
}

static void aim_4c_pair_gemm_tn(
    int32_t m, int32_t n, int32_t k, const double * restrict A, const double * restrict B,
    double beta, double * restrict C)
{
    const size_t ms = (size_t)m;
    const size_t ns = (size_t)n;
#if defined(AIM_HAVE_X86_SSE2)
    const __m128d betav = _mm_set1_pd(beta);
    int32_t i = 0;
    for (; i + 3 < m; i += 4) {
        double * restrict c_row0 = C + (size_t)i * ns;
        double * restrict c_row1 = c_row0 + ns;
        double * restrict c_row2 = c_row1 + ns;
        double * restrict c_row3 = c_row2 + ns;
        int32_t j = 0;
        for (; j + 3 < n; j += 4) {
            __m128d c00, c01, c10, c11, c20, c21, c30, c31;
            if (beta == 0.0) {
                c00 = _mm_setzero_pd(); c01 = _mm_setzero_pd();
                c10 = _mm_setzero_pd(); c11 = _mm_setzero_pd();
                c20 = _mm_setzero_pd(); c21 = _mm_setzero_pd();
                c30 = _mm_setzero_pd(); c31 = _mm_setzero_pd();
            } else if (beta == 1.0) {
                c00 = _mm_loadu_pd(c_row0 + j); c01 = _mm_loadu_pd(c_row0 + j + 2);
                c10 = _mm_loadu_pd(c_row1 + j); c11 = _mm_loadu_pd(c_row1 + j + 2);
                c20 = _mm_loadu_pd(c_row2 + j); c21 = _mm_loadu_pd(c_row2 + j + 2);
                c30 = _mm_loadu_pd(c_row3 + j); c31 = _mm_loadu_pd(c_row3 + j + 2);
            } else {
                c00 = _mm_mul_pd(_mm_loadu_pd(c_row0 + j), betav);
                c01 = _mm_mul_pd(_mm_loadu_pd(c_row0 + j + 2), betav);
                c10 = _mm_mul_pd(_mm_loadu_pd(c_row1 + j), betav);
                c11 = _mm_mul_pd(_mm_loadu_pd(c_row1 + j + 2), betav);
                c20 = _mm_mul_pd(_mm_loadu_pd(c_row2 + j), betav);
                c21 = _mm_mul_pd(_mm_loadu_pd(c_row2 + j + 2), betav);
                c30 = _mm_mul_pd(_mm_loadu_pd(c_row3 + j), betav);
                c31 = _mm_mul_pd(_mm_loadu_pd(c_row3 + j + 2), betav);
            }
            for (int32_t p = 0; p < k; ++p) {
                const double * restrict a_col = A + (size_t)p * ms + (size_t)i;
                const double * restrict b_row = B + (size_t)p * ns + (size_t)j;
                const __m128d b0 = _mm_loadu_pd(b_row);
                const __m128d b1 = _mm_loadu_pd(b_row + 2);
                const __m128d a0 = _mm_set1_pd(a_col[0]);
                const __m128d a1 = _mm_set1_pd(a_col[1]);
                const __m128d a2 = _mm_set1_pd(a_col[2]);
                const __m128d a3 = _mm_set1_pd(a_col[3]);
                c00 = _mm_add_pd(c00, _mm_mul_pd(a0, b0));
                c01 = _mm_add_pd(c01, _mm_mul_pd(a0, b1));
                c10 = _mm_add_pd(c10, _mm_mul_pd(a1, b0));
                c11 = _mm_add_pd(c11, _mm_mul_pd(a1, b1));
                c20 = _mm_add_pd(c20, _mm_mul_pd(a2, b0));
                c21 = _mm_add_pd(c21, _mm_mul_pd(a2, b1));
                c30 = _mm_add_pd(c30, _mm_mul_pd(a3, b0));
                c31 = _mm_add_pd(c31, _mm_mul_pd(a3, b1));
            }
            _mm_storeu_pd(c_row0 + j, c00); _mm_storeu_pd(c_row0 + j + 2, c01);
            _mm_storeu_pd(c_row1 + j, c10); _mm_storeu_pd(c_row1 + j + 2, c11);
            _mm_storeu_pd(c_row2 + j, c20); _mm_storeu_pd(c_row2 + j + 2, c21);
            _mm_storeu_pd(c_row3 + j, c30); _mm_storeu_pd(c_row3 + j + 2, c31);
        }
        for (; j + 1 < n; j += 2) {
            __m128d c0, c1, c2, c3;
            if (beta == 0.0) {
                c0 = _mm_setzero_pd(); c1 = _mm_setzero_pd();
                c2 = _mm_setzero_pd(); c3 = _mm_setzero_pd();
            } else if (beta == 1.0) {
                c0 = _mm_loadu_pd(c_row0 + j); c1 = _mm_loadu_pd(c_row1 + j);
                c2 = _mm_loadu_pd(c_row2 + j); c3 = _mm_loadu_pd(c_row3 + j);
            } else {
                c0 = _mm_mul_pd(_mm_loadu_pd(c_row0 + j), betav);
                c1 = _mm_mul_pd(_mm_loadu_pd(c_row1 + j), betav);
                c2 = _mm_mul_pd(_mm_loadu_pd(c_row2 + j), betav);
                c3 = _mm_mul_pd(_mm_loadu_pd(c_row3 + j), betav);
            }
            for (int32_t p = 0; p < k; ++p) {
                const double * restrict a_col = A + (size_t)p * ms + (size_t)i;
                const __m128d b0 = _mm_loadu_pd(B + (size_t)p * ns + (size_t)j);
                c0 = _mm_add_pd(c0, _mm_mul_pd(_mm_set1_pd(a_col[0]), b0));
                c1 = _mm_add_pd(c1, _mm_mul_pd(_mm_set1_pd(a_col[1]), b0));
                c2 = _mm_add_pd(c2, _mm_mul_pd(_mm_set1_pd(a_col[2]), b0));
                c3 = _mm_add_pd(c3, _mm_mul_pd(_mm_set1_pd(a_col[3]), b0));
            }
            _mm_storeu_pd(c_row0 + j, c0); _mm_storeu_pd(c_row1 + j, c1);
            _mm_storeu_pd(c_row2 + j, c2); _mm_storeu_pd(c_row3 + j, c3);
        }
        if (j < n) {
            double c0 = (beta == 0.0) ? 0.0 : (beta == 1.0 ? c_row0[j] : c_row0[j] * beta);
            double c1 = (beta == 0.0) ? 0.0 : (beta == 1.0 ? c_row1[j] : c_row1[j] * beta);
            double c2 = (beta == 0.0) ? 0.0 : (beta == 1.0 ? c_row2[j] : c_row2[j] * beta);
            double c3 = (beta == 0.0) ? 0.0 : (beta == 1.0 ? c_row3[j] : c_row3[j] * beta);
            for (int32_t p = 0; p < k; ++p) {
                const double * restrict a_col = A + (size_t)p * ms + (size_t)i;
                const double bp = B[(size_t)p * ns + (size_t)j];
                c0 += a_col[0] * bp;
                c1 += a_col[1] * bp;
                c2 += a_col[2] * bp;
                c3 += a_col[3] * bp;
            }
            c_row0[j] = c0; c_row1[j] = c1; c_row2[j] = c2; c_row3[j] = c3;
        }
    }
    for (; i < m; ++i) {
        double * restrict c_row = C + (size_t)i * ns;
        int32_t j = 0;
        for (; j + 3 < n; j += 4) {
            __m128d c0, c1;
            if (beta == 0.0) {
                c0 = _mm_setzero_pd(); c1 = _mm_setzero_pd();
            } else if (beta == 1.0) {
                c0 = _mm_loadu_pd(c_row + j); c1 = _mm_loadu_pd(c_row + j + 2);
            } else {
                c0 = _mm_mul_pd(_mm_loadu_pd(c_row + j), betav);
                c1 = _mm_mul_pd(_mm_loadu_pd(c_row + j + 2), betav);
            }
            for (int32_t p = 0; p < k; ++p) {
                const double * restrict b_row = B + (size_t)p * ns + (size_t)j;
                const __m128d av = _mm_set1_pd(A[(size_t)p * ms + (size_t)i]);
                c0 = _mm_add_pd(c0, _mm_mul_pd(av, _mm_loadu_pd(b_row)));
                c1 = _mm_add_pd(c1, _mm_mul_pd(av, _mm_loadu_pd(b_row + 2)));
            }
            _mm_storeu_pd(c_row + j, c0);
            _mm_storeu_pd(c_row + j + 2, c1);
        }
        for (; j + 1 < n; j += 2) {
            __m128d c0;
            if (beta == 0.0) c0 = _mm_setzero_pd();
            else if (beta == 1.0) c0 = _mm_loadu_pd(c_row + j);
            else c0 = _mm_mul_pd(_mm_loadu_pd(c_row + j), betav);
            for (int32_t p = 0; p < k; ++p) {
                c0 = _mm_add_pd(c0, _mm_mul_pd(_mm_set1_pd(A[(size_t)p * ms + (size_t)i]),
                                               _mm_loadu_pd(B + (size_t)p * ns + (size_t)j)));
            }
            _mm_storeu_pd(c_row + j, c0);
        }
        if (j < n) {
            double c0 = (beta == 0.0) ? 0.0 : (beta == 1.0 ? c_row[j] : c_row[j] * beta);
            for (int32_t p = 0; p < k; ++p) {
                c0 += A[(size_t)p * ms + (size_t)i] * B[(size_t)p * ns + (size_t)j];
            }
            c_row[j] = c0;
        }
    }
#else
    for (int32_t i = 0; i < m; ++i) {
        double * restrict c_row = C + (size_t)i * ns;
        if (beta == 0.0) {
            memset(c_row, 0, ns * sizeof(double));
        } else if (beta != 1.0) {
            for (int32_t j = 0; j < n; ++j) c_row[j] *= beta;
        }
        for (int32_t p = 0; p < k; ++p) {
            const double aip = A[(size_t)p * ms + (size_t)i];
            if (aip == 0.0) continue;
            const double * restrict b_row = B + (size_t)p * ns;
            for (int32_t j = 0; j < n; ++j) c_row[j] += aip * b_row[j];
        }
    }
#endif
}

/* Complete a matrix set whose upper triangles are final: copy each upper triangle into the lower one, conjugated, and apply
 * the Hermiticity gate to every matrix. The generic path and the fast engine end the same way. */
static int32_t aim_4c_pair_mirror_and_check(aim_4c_pair_complex *values, size_t n)
{
    const size_t n2 = n * n;
    for (size_t field = 0; field < (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT; ++field) {
        aim_4c_pair_complex *mat = values + field * n2;
        for (size_t p = 0; p < n; ++p) {
            for (size_t q = p + 1u; q < n; ++q) {
                const size_t pq = p * n + q;
                const size_t qp = q * n + p;
                mat[qp].re = mat[pq].re;
                mat[qp].im = -mat[pq].im;
            }
        }
        const int32_t rc = aim_4c_pair_transition_matrix_hermitian(mat, n);
        if (rc != AIM_OK) return rc;
    }
    return AIM_OK;
}

/* The same 18 matrices by the fast exact engine of aim_wfx_4c_fast.c: its upper triangles, mirrored and gated as the
 * generic path does. Used as the primary engine of a large basis and as the named retry of the legacy engine. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_transition_fields_fast_at(
    const aim_wfx_4c_density *d, const aim_4c_pair_transition_basis *basis,
    const double xyz[3], aim_4c_pair_transition_fields *fields)
{
    if (!d || !basis || !xyz || !fields || !basis->fast || !fields->fast_work || basis->density != d ||
        fields->n_spinors != d->n_active_spinors || !fields->values) return AIM_ERR_ARG;
    int32_t rc = aim_4c_pair_transition_state_validate(d);
    if (rc != AIM_OK) return rc;
    if (!aim_coords_ok(xyz, 3)) return AIM_ERR_RANGE;
    fields->density = NULL;
    rc = aim_4c_fast_fields_policy_at(basis->fast, fields->fast_work, xyz, fields->values);
    if (rc != AIM_OK) return rc;
    rc = aim_4c_pair_mirror_and_check(fields->values, (size_t)d->n_active_spinors);
    if (rc != AIM_OK) return rc;
    fields->density = d;
    return AIM_OK;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_transition_fields_at(
    const aim_wfx_4c_density *d, const aim_4c_pair_transition_basis *basis,
    const double xyz[3], aim_4c_pair_transition_fields *fields)
{
    if (!d || !basis || !xyz || !fields) return AIM_ERR_ARG;
    if (basis->density != d || basis->n_spinors != d->n_active_spinors ||
        basis->n_prims != d->n_prims || !basis->coef_re || !basis->coef_im ||
        !basis->chan_nz_off || !basis->chan_nz_q || !basis->chan_nz_re || !basis->chan_nz_im ||
        fields->n_spinors != d->n_active_spinors || !fields->values || !fields->correction ||
        !fields->row_work || !fields->row_corr)
        return AIM_ERR_ARG;
    const aim_4c_pair_preparation *cache = basis->prepared;
    if (cache && (cache->density != d || cache->terms != d->terms)) return AIM_ERR_ARG;
    int32_t rc = aim_4c_pair_transition_state_validate(d);
    if (rc != AIM_OK) return rc;
    if (!aim_coords_ok(xyz, 3)) return AIM_ERR_RANGE;
    if (basis->fast && basis->fast_primary && fields->fast_work)
        return aim_4c_pair_transition_fields_fast_at(d, basis, xyz, fields);

    const size_t n = (size_t)d->n_active_spinors;
    const size_t n2 = n * n;
    if (n2 > SIZE_MAX / (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT ||
        n2 * (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT > SIZE_MAX / sizeof(aim_4c_pair_complex) ||
        n > SIZE_MAX / 64u || 64u * n > SIZE_MAX / sizeof(aim_4c_pair_complex))
        return AIM_ERR_RANGE;
    const size_t count = n2 * (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT;
    const size_t row_count = 64u * n;
    const size_t m = (size_t)d->n_prims;
    double prim_val_stack[256];
    double *prim_val = m <= 256u ? prim_val_stack : (double *)malloc(m * sizeof(*prim_val));
    if (!prim_val) return AIM_ERR_NOMEM;
    if (d->shell_off && d->n_shells > 0) {
        int have_prev_env = 0;
        double prev_cx = 0.0, prev_cy = 0.0, prev_cz = 0.0, prev_a = 0.0;
        double prev_dx = 0.0, prev_dy = 0.0, prev_dz = 0.0, prev_env = 0.0;
        for (int32_t sh = 0; sh < d->n_shells; ++sh) {
            const size_t sb = d->shell_off[sh];
            const size_t se = d->shell_off[sh + 1u];
            if (sb >= se) continue;
            const aim_prim_term *rep = &d->terms[sb];
            double dx, dy, dz, e_env;
            if (have_prev_env && rep->alpha == prev_a &&
                rep->center[0] == prev_cx && rep->center[1] == prev_cy &&
                rep->center[2] == prev_cz) {
                dx = prev_dx; dy = prev_dy; dz = prev_dz; e_env = prev_env;
            } else {
                dx = xyz[0] - rep->center[0];
                dy = xyz[1] - rep->center[1];
                dz = xyz[2] - rep->center[2];
                const double r2 = dx * dx + dy * dy + dz * dz;
                e_env = exp(-rep->alpha * r2);
                prev_cx = rep->center[0]; prev_cy = rep->center[1]; prev_cz = rep->center[2];
                prev_a = rep->alpha;
                prev_dx = dx; prev_dy = dy; prev_dz = dz; prev_env = e_env;
                have_prev_env = 1;
            }
            for (size_t mu = sb; mu < se; ++mu) {
                const aim_prim_term *term = &d->terms[mu];
                double pv;
                if (term->alpha == rep->alpha && term->center[0] == rep->center[0] &&
                    term->center[1] == rep->center[1] && term->center[2] == rep->center[2]) {
                    pv = e_env;
                    for (int32_t p = 0; p < term->exp_xyz[0]; ++p) pv *= dx;
                    for (int32_t p = 0; p < term->exp_xyz[1]; ++p) pv *= dy;
                    for (int32_t p = 0; p < term->exp_xyz[2]; ++p) pv *= dz;
                } else {
                    pv = aim_4c_pair_primitive_value(term, xyz);
                }
                if (!isfinite(pv)) {
                    if (prim_val != prim_val_stack) free(prim_val);
                    return AIM_ERR_RANGE;
                }
                prim_val[mu] = pv;
            }
        }
    } else {
        for (int32_t mu = 0; mu < d->n_prims; ++mu) {
            const double pv = aim_4c_pair_primitive_value(&d->terms[mu], xyz);
            if (!isfinite(pv)) {
                if (prim_val != prim_val_stack) free(prim_val);
                return AIM_ERR_RANGE;
            }
            prim_val[mu] = pv;
        }
    }
    const int radial_cache = m <= SIZE_MAX / m &&
        fields->radial_density == d && fields->radial_pairs && fields->radial_values &&
        fields->radial_slot_map && fields->radial_pair_count != 0u &&
        fields->radial_value_count != 0u && fields->radial_slot_map_count == m * m;
    const int full_radial_overwrite = radial_cache && cache && cache->radial_layout_ready &&
        fields->radial_pair_count == cache->radial_pair_count &&
        fields->radial_value_count == cache->radial_value_count;
    if (radial_cache && !full_radial_overwrite) {
        for (size_t i = 0u; i < fields->radial_pair_count; ++i) fields->radial_pairs[i].valid = 0;
    }
    const int dense_grp_ok = m <= 512u && n <= 256u && basis->dense_cl && basis->dense_cs &&
        basis->dense_cl_half && basis->dense_cs_half &&
        basis->dense_cl_act && basis->dense_cs_act &&
        basis->dense_cl_half_act[0] && basis->dense_cl_half_act[1] &&
        basis->dense_cs_half_act[0] && basis->dense_cs_half_act[1] &&
        basis->dense_cl_grp && basis->dense_cs_grp &&
        basis->dense_clh_grp[0] && basis->dense_clh_grp[1] &&
        basis->dense_csh_grp[0] && basis->dense_csh_grp[1] &&
        (basis->n_prim_l_act <= 0 || (basis->n_grp_l > 0 && basis->prim_l_grp && basis->prim_l_w)) &&
        (basis->n_prim_s_act <= 0 || (basis->n_grp_s > 0 && basis->prim_s_grp && basis->prim_s_w)) &&
        basis->prim_l_idx && basis->prim_s_idx;
    const int dense_fast_overwrite = dense_grp_ok &&
        basis->n_grp_s > 0 && basis->n_grp_l > 0 &&
        basis->n_cs_cols > 0 && basis->n_cl_cols > 0 &&
        basis->n_grp_l <= 32 && basis->n_grp_s <= 32 &&
        basis->n_grp_s >= basis->n_grp_l && basis->dense_cl_tilde != NULL;
    if (!dense_fast_overwrite)
        memset(fields->values, 0, count * sizeof(*fields->values));
    fields->density = NULL;

    static const int32_t hess_idx[3][3] = {
        {5, 6, 7},
        {6, 8, 9},
        {7, 9, 10}
    };
    double e[3][AIM_4C_PAIR_E_CAP];

    if (dense_grp_ok) {
        const size_t nl = (size_t)basis->n_prim_l_act;
        const size_t ns = (size_t)basis->n_prim_s_act;
        const size_t ngl = (size_t)basis->n_grp_l;
        const size_t ngs = (size_t)basis->n_grp_s;
        const int use_k_ls = (ngs >= ngl);
        int all_l_zero = 1, all_s_zero = 1;
        for (size_t i = 0u; i < nl; ++i)
            if (prim_val[basis->prim_l_idx[i]] != 0.0) { all_l_zero = 0; break; }
        for (size_t a = 0u; a < ns; ++a)
            if (prim_val[basis->prim_s_idx[a]] != 0.0) { all_s_zero = 0; break; }
        const size_t n2c = 2u * n;
        const size_t n4 = 4u * n;
        const size_t ncl = (size_t)basis->n_cl_cols;
        const size_t ncs = (size_t)basis->n_cs_cols;
        const size_t kll_cnt = 4u * ngl * ngl;
        const size_t kss_cnt = 4u * ngs * ngs;
        const size_t ksl_cnt = 10u * ngs * ngl;
        const size_t phi_grp_cnt = ngl + ngs + 2u * n4;
        size_t t_rows = 4u * ngl;
        if (4u * ngs > t_rows) t_rows = 4u * ngs;
        if (use_k_ls) {
            if (10u * ngl > t_rows) t_rows = 10u * ngl;
        } else {
            if (10u * ngs > t_rows) t_rows = 10u * ngs;
        }
        const size_t t_cnt = t_rows * n4;
        const size_t m_chg_cnt = 8u * n2c * n2c;
        const size_t m_cur_one_cnt = 16u * n2;
        const int cur_small_pre = (ngl <= 32u && ngs <= 32u);
        const int cur_full_pre = (ncl == n4 && ncs == n4) && !cur_small_pre;
        const size_t m_cnt = cur_full_pre ? (10u * m_cur_one_cnt)
            : (m_chg_cnt > m_cur_one_cnt ? m_chg_cnt : m_cur_one_cnt);
        size_t c_tmp_cnt = 10u * ncs * ncl;
        for (int half = 0; half < 2; ++half) {
            const size_t lh = (size_t)basis->n_clh_cols[half];
            const size_t sh = (size_t)basis->n_csh_cols[half];
            if (4u * lh * lh > c_tmp_cnt) c_tmp_cnt = 4u * lh * lh;
            if (4u * sh * sh > c_tmp_cnt) c_tmp_cnt = 4u * sh * sh;
        }
        const size_t t_full_cnt = (use_k_ls && cur_small_pre && ncs < n4) ? (10u * ngl * n4) : 0u;
        const size_t u_cur_cnt = (use_k_ls && cur_small_pre && basis->dense_cl_tilde) ? (40u * n * ngl) : 0u;
        const size_t w_cur_cnt = (use_k_ls && cur_small_pre && basis->dense_cl_tilde) ? (20u * n2) : 0u;
        const size_t pauli_cnt = t_full_cnt + u_cur_cnt + w_cur_cnt;
        const size_t m_c_need = (m_cnt + c_tmp_cnt) > pauli_cnt ? (m_cnt + c_tmp_cnt) : pauli_cnt;
        const size_t need = kll_cnt + kss_cnt + ksl_cnt + phi_grp_cnt + t_cnt + m_c_need;
        rc = aim_4c_pair_dgemm_reserve(fields, need);
        if (rc != AIM_OK) goto fail;

        double *k_ll = fields->dgemm_work;
        double *k_ss = k_ll + kll_cnt;
        double *k_sl = k_ss + kss_cnt;
        double *phi_l_grp = k_sl + ksl_cnt;
        double *phi_s_grp = phi_l_grp + ngl;
        double *v_l = phi_s_grp + ngs;
        double *v_s = v_l + n4;
        double *t_work = v_s + n4;
        double *m_work = t_work + t_cnt;
        double *c_tmp = m_work + m_cnt;
        double *pauli_buf = m_work;
        const size_t ngl2 = ngl * ngl;
        const size_t ngs2 = ngs * ngs;
        const size_t ngsl = ngs * ngl;
        if (kll_cnt > 0u) memset(k_ll, 0, kll_cnt * sizeof(double));
        if (kss_cnt > 0u) memset(k_ss, 0, kss_cnt * sizeof(double));
        if (ksl_cnt > 0u) memset(k_sl, 0, ksl_cnt * sizeof(double));
        memset(phi_l_grp, 0, phi_grp_cnt * sizeof(double));

        /* Exact rank-1 k = 0 endpoint planes (CHARGE_SOURCE and CURRENT_SOURCE). */
        if (dense_fast_overwrite) {
            if (all_l_zero && all_s_zero)
                memset(fields->values, 0, n2 * sizeof(*fields->values));
            memset(fields->values + (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_SOURCE_X * n2,
                   0, 3u * n2 * sizeof(*fields->values));
        }
        if (!all_l_zero || !all_s_zero) {
            if (!all_l_zero && ngl > 0u && ncl > 0u) {
                const int32_t * restrict lgrp = basis->prim_l_grp;
                const double * restrict lw = basis->prim_l_w;
                for (size_t i = 0u; i < nl; ++i)
                    phi_l_grp[lgrp[i]] += lw[i] * prim_val[basis->prim_l_idx[i]];
                const int32_t *cidx = basis->cl_col_idx;
                for (size_t ci = 0u; ci < ncl; ++ci) {
                    double acc = 0.0;
                    for (size_t I = 0u; I < ngl; ++I)
                        acc += basis->dense_cl_grp[I * ncl + ci] * phi_l_grp[I];
                    v_l[(size_t)cidx[ci]] = acc;
                }
            }
            if (!all_s_zero && ngs > 0u && ncs > 0u) {
                const int32_t * restrict sgrp = basis->prim_s_grp;
                const double * restrict sw = basis->prim_s_w;
                for (size_t a = 0u; a < ns; ++a)
                    phi_s_grp[sgrp[a]] += sw[a] * prim_val[basis->prim_s_idx[a]];
                const int32_t *ridx = basis->cs_col_idx;
                for (size_t ci = 0u; ci < ncs; ++ci) {
                    double acc = 0.0;
                    for (size_t A = 0u; A < ngs; ++A)
                        acc += basis->dense_cs_grp[A * ncs + ci] * phi_s_grp[A];
                    v_s[(size_t)ridx[ci]] = acc;
                }
            }
            aim_4c_pair_complex *mat_chg = fields->values;
            for (size_t p = 0u; p < n; ++p) {
                const double l0rp = v_l[0u * n + p], l0ip = v_l[1u * n + p];
                const double l1rp = v_l[2u * n + p], l1ip = v_l[3u * n + p];
                const double s2rp = v_s[0u * n + p], s2ip = v_s[1u * n + p];
                const double s3rp = v_s[2u * n + p], s3ip = v_s[3u * n + p];
                aim_4c_pair_complex *drow = mat_chg + p * n;
                for (size_t q = 0u; q < n; ++q) {
                    const double l0rq = v_l[0u * n + q], l0iq = v_l[1u * n + q];
                    const double l1rq = v_l[2u * n + q], l1iq = v_l[3u * n + q];
                    const double s2rq = v_s[0u * n + q], s2iq = v_s[1u * n + q];
                    const double s3rq = v_s[2u * n + q], s3iq = v_s[3u * n + q];
                    drow[q].re = -((l0rp * l0rq + l0ip * l0iq + l1rp * l1rq + l1ip * l1iq) +
                                   (s2rp * s2rq + s2ip * s2iq + s3rp * s3rq + s3ip * s3iq));
                    drow[q].im = -((l0rp * l0iq - l0ip * l0rq + l1rp * l1iq - l1ip * l1rq) +
                                   (s2rp * s2iq - s2ip * s2rq + s3rp * s3iq - s3ip * s3rq));
                }
            }
            if (!all_l_zero && !all_s_zero && ns > 0u && nl > 0u && ncs > 0u && ncl > 0u) {
                aim_4c_pair_complex *mat_src = fields->values +
                    (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_SOURCE_X * n2;
                for (size_t p = 0u; p < n; ++p) {
                    const double s2rp = v_s[0u * n + p], s2ip = v_s[1u * n + p];
                    const double s3rp = v_s[2u * n + p], s3ip = v_s[3u * n + p];
                    for (size_t q = 0u; q < n; ++q) {
                        const double l0rq = v_l[0u * n + q], l0iq = v_l[1u * n + q];
                        const double l1rq = v_l[2u * n + q], l1iq = v_l[3u * n + q];
                        const double z00r = -(s2rp * l0rq + s2ip * l0iq);
                        const double z00i = -(s2rp * l0iq - s2ip * l0rq);
                        const double z01r = -(s2rp * l1rq + s2ip * l1iq);
                        const double z01i = -(s2rp * l1iq - s2ip * l1rq);
                        const double z10r = -(s3rp * l0rq + s3ip * l0iq);
                        const double z10i = -(s3rp * l0iq - s3ip * l0rq);
                        const double z11r = -(s3rp * l1rq + s3ip * l1iq);
                        const double z11i = -(s3rp * l1iq - s3ip * l1rq);
                        aim_4c_pair_add_sym_block(mat_src + 0u * n2, n, p, q, z01r + z10r, z01i + z10i, 1.0);
                        aim_4c_pair_add_sym_block(mat_src + 1u * n2, n, p, q, z01i - z10i, -z01r + z10r, 1.0);
                        aim_4c_pair_add_sym_block(mat_src + 2u * n2, n, p, q, z00r - z11r, z00i - z11i, 1.0);
                    }
                }
            }
        }

        int fast_radial_ready = 0;
        if (radial_cache && cache && cache->products && cache->flat_terms && cache->flat_off) {
            fast_radial_ready = 1;
            for (size_t slot = 0u; slot < fields->radial_pair_count; ++slot) {
                struct aim_4c_pair_radial_entry *entry = &fields->radial_pairs[slot];
                double *radial_c = fields->radial_values + entry->value_offset;
                double *radial_r = radial_c + entry->radial_c_count;
                if (aim_4c_pair_primitive_radial_ext(&cache->products[entry->rep_pair].product,
                                                       xyz, radial_c, entry->need_rk ? radial_r : NULL,
                                                       (int)entry->need_rk, NULL) != AIM_OK) {
                    for (size_t rem = slot; rem < fields->radial_pair_count; ++rem)
                        fields->radial_pairs[rem].valid = 0;
                    fast_radial_ready = 0;
                    break;
                }
                entry->valid = 1;
            }
            if (fast_radial_ready && !aim_all_finite(fields->radial_values, fields->radial_value_count)) {
                rc = AIM_ERR_RANGE;
                goto fail;
            }
        }

        if (fast_radial_ready && cache->ll_ops && cache->ss_ops && cache->sl_ops &&
            cache->radial_layout_ready &&
            fields->radial_pair_count == cache->radial_pair_count &&
            fields->radial_value_count == cache->radial_value_count) {
            const aim_4c_pair_flat_term * restrict flat_terms = cache->flat_terms;
            const double * restrict rvals = fields->radial_values;
            const aim_4c_pair_chg_op * restrict ll_ops = cache->ll_ops;
            const size_t n_ll_ops = cache->n_ll_ops;
            for (size_t idx_op = 0u; idx_op < n_ll_ops; ) {
                const uint8_t gI = ll_ops[idx_op].grp_a;
                const uint8_t gJ = ll_ops[idx_op].grp_b;
#if defined(AIM_HAVE_X86_SSE2)
                __m128d acc_cd01 = _mm_setzero_pd();
                __m128d acc_d12 = _mm_setzero_pd();
                do {
                    const aim_4c_pair_chg_op * restrict op = &ll_ops[idx_op++];
                    const double * restrict radial_c = rvals + op->val_c_off;
                    const uint32_t beg = op->beg;
                    const uint32_t end = op->end;
                    const uint32_t n_ft = end - beg;
                    __m128d v_cd01, v_d12;
                    if (n_ft == 1u) {
                        const aim_4c_pair_flat_term * restrict ft = &flat_terms[beg];
                        const __m128d ev = _mm_set1_pd(ft->e);
                        const __m128d rc01 = (ft->i000 == 0u)
                            ? _mm_loadu_pd(radial_c)
                            : _mm_set_pd(radial_c[ft->i100], radial_c[ft->i000]);
                        const __m128d rc23 = (ft->i000 == 0u)
                            ? _mm_loadu_pd(radial_c + 2)
                            : _mm_loadu_pd(&radial_c[ft->i010]);
                        v_cd01 = _mm_mul_pd(ev, rc01);
                        v_d12  = _mm_mul_pd(ev, rc23);
                    } else if (n_ft == 2u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const __m128d e0 = _mm_set1_pd(f0->e);
                        const __m128d e1 = _mm_set1_pd(f1->e);
                        const __m128d c0_01 = (f0->i000 == 0u)
                            ? _mm_loadu_pd(radial_c)
                            : _mm_set_pd(radial_c[f0->i100], radial_c[f0->i000]);
                        const __m128d c0_23 = (f0->i000 == 0u)
                            ? _mm_loadu_pd(radial_c + 2)
                            : _mm_loadu_pd(&radial_c[f0->i010]);
                        const __m128d c1_01 = _mm_set_pd(radial_c[f1->i100], radial_c[f1->i000]);
                        const __m128d c1_23 = _mm_loadu_pd(&radial_c[f1->i010]);
                        v_cd01 = _mm_add_pd(_mm_mul_pd(e0, c0_01), _mm_mul_pd(e1, c1_01));
                        v_d12  = _mm_add_pd(_mm_mul_pd(e0, c0_23), _mm_mul_pd(e1, c1_23));
                    } else if (n_ft == 3u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const aim_4c_pair_flat_term * restrict f2 = &flat_terms[beg + 2u];
                        const __m128d e0 = _mm_set1_pd(f0->e);
                        const __m128d e1 = _mm_set1_pd(f1->e);
                        const __m128d e2 = _mm_set1_pd(f2->e);
                        v_cd01 = _mm_add_pd(
                            _mm_add_pd(_mm_mul_pd(e0, _mm_set_pd(radial_c[f0->i100], radial_c[f0->i000])),
                                       _mm_mul_pd(e1, _mm_set_pd(radial_c[f1->i100], radial_c[f1->i000]))),
                            _mm_mul_pd(e2, _mm_set_pd(radial_c[f2->i100], radial_c[f2->i000])));
                        v_d12 = _mm_add_pd(
                            _mm_add_pd(_mm_mul_pd(e0, _mm_loadu_pd(&radial_c[f0->i010])),
                                       _mm_mul_pd(e1, _mm_loadu_pd(&radial_c[f1->i010]))),
                            _mm_mul_pd(e2, _mm_loadu_pd(&radial_c[f2->i010])));
                    } else {
                        v_cd01 = _mm_setzero_pd();
                        v_d12 = _mm_setzero_pd();
                        for (uint32_t idx = beg; idx < end; ++idx) {
                            const aim_4c_pair_flat_term * restrict ft = &flat_terms[idx];
                            const __m128d ev = _mm_set1_pd(ft->e);
                            v_cd01 = _mm_add_pd(v_cd01, _mm_mul_pd(ev, _mm_set_pd(radial_c[ft->i100], radial_c[ft->i000])));
                            v_d12  = _mm_add_pd(v_d12,  _mm_mul_pd(ev, _mm_loadu_pd(&radial_c[ft->i010])));
                        }
                    }
                    const __m128d vw = _mm_set1_pd(op->w);
                    acc_cd01 = _mm_add_pd(acc_cd01, _mm_mul_pd(vw, v_cd01));
                    acc_d12  = _mm_add_pd(acc_d12,  _mm_mul_pd(vw, v_d12));
                } while (idx_op < n_ll_ops && ll_ops[idx_op].grp_a == gI && ll_ops[idx_op].grp_b == gJ);
                double cd01_s[2], d12_s[2];
                _mm_storeu_pd(cd01_s, acc_cd01);
                _mm_storeu_pd(d12_s, acc_d12);
                const size_t I = (size_t)gI;
                const size_t J = (size_t)gJ;
                if (I == J) {
                    const size_t ii = I * ngl + I;
                    k_ll[0u * ngl2 + ii] = cd01_s[0];
                    k_ll[1u * ngl2 + ii] = cd01_s[1];
                    k_ll[2u * ngl2 + ii] = d12_s[0];
                    k_ll[3u * ngl2 + ii] = d12_s[1];
                } else {
                    const size_t ij = I * ngl + J;
                    const size_t ji = J * ngl + I;
                    k_ll[0u * ngl2 + ij] = cd01_s[0]; k_ll[0u * ngl2 + ji] = cd01_s[0];
                    k_ll[1u * ngl2 + ij] = cd01_s[1]; k_ll[1u * ngl2 + ji] = cd01_s[1];
                    k_ll[2u * ngl2 + ij] = d12_s[0];  k_ll[2u * ngl2 + ji] = d12_s[0];
                    k_ll[3u * ngl2 + ij] = d12_s[1];  k_ll[3u * ngl2 + ji] = d12_s[1];
                }
#else
                double acc_c0 = 0.0, acc_d0 = 0.0, acc_d1 = 0.0, acc_d2 = 0.0;
                do {
                    const aim_4c_pair_chg_op * restrict op = &ll_ops[idx_op++];
                    const double * restrict radial_c = rvals + op->val_c_off;
                    const uint32_t beg = op->beg;
                    const uint32_t end = op->end;
                    const uint32_t n_ft = end - beg;
                    double c0 = 0.0, d0 = 0.0, d1 = 0.0, d2 = 0.0;
                    if (n_ft == 1u) {
                        const aim_4c_pair_flat_term * restrict ft = &flat_terms[beg];
                        const double ev = ft->e;
                        c0 = ev * radial_c[ft->i000];
                        d0 = ev * radial_c[ft->i100];
                        d1 = ev * radial_c[ft->i010];
                        d2 = ev * radial_c[ft->i010 + 1u];
                    } else if (n_ft == 2u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const double e0 = f0->e, e1 = f1->e;
                        c0 = e0 * radial_c[f0->i000] + e1 * radial_c[f1->i000];
                        d0 = e0 * radial_c[f0->i100] + e1 * radial_c[f1->i100];
                        d1 = e0 * radial_c[f0->i010] + e1 * radial_c[f1->i010];
                        d2 = e0 * radial_c[f0->i010 + 1u] + e1 * radial_c[f1->i010 + 1u];
                    } else if (n_ft == 3u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const aim_4c_pair_flat_term * restrict f2 = &flat_terms[beg + 2u];
                        const double e0 = f0->e, e1 = f1->e, e2 = f2->e;
                        c0 = (e0 * radial_c[f0->i000] + e1 * radial_c[f1->i000]) + e2 * radial_c[f2->i000];
                        d0 = (e0 * radial_c[f0->i100] + e1 * radial_c[f1->i100]) + e2 * radial_c[f2->i100];
                        d1 = (e0 * radial_c[f0->i010] + e1 * radial_c[f1->i010]) + e2 * radial_c[f2->i010];
                        d2 = (e0 * radial_c[f0->i010 + 1u] + e1 * radial_c[f1->i010 + 1u]) + e2 * radial_c[f2->i010 + 1u];
                    } else {
                        for (uint32_t idx = beg; idx < end; ++idx) {
                            const aim_4c_pair_flat_term * restrict ft = &flat_terms[idx];
                            const double ev = ft->e;
                            c0 += ev * radial_c[ft->i000];
                            d0 += ev * radial_c[ft->i100];
                            d1 += ev * radial_c[ft->i010];
                            d2 += ev * radial_c[ft->i010 + 1u];
                        }
                    }
                    acc_c0 += op->w * c0;
                    acc_d0 += op->w * d0;
                    acc_d1 += op->w * d1;
                    acc_d2 += op->w * d2;
                } while (idx_op < n_ll_ops && ll_ops[idx_op].grp_a == gI && ll_ops[idx_op].grp_b == gJ);
                const size_t I = (size_t)gI;
                const size_t J = (size_t)gJ;
                if (I == J) {
                    const size_t ii = I * ngl + I;
                    k_ll[0u * ngl2 + ii] = acc_c0;
                    k_ll[1u * ngl2 + ii] = acc_d0;
                    k_ll[2u * ngl2 + ii] = acc_d1;
                    k_ll[3u * ngl2 + ii] = acc_d2;
                } else {
                    const size_t ij = I * ngl + J;
                    const size_t ji = J * ngl + I;
                    k_ll[0u * ngl2 + ij] = acc_c0; k_ll[0u * ngl2 + ji] = acc_c0;
                    k_ll[1u * ngl2 + ij] = acc_d0; k_ll[1u * ngl2 + ji] = acc_d0;
                    k_ll[2u * ngl2 + ij] = acc_d1; k_ll[2u * ngl2 + ji] = acc_d1;
                    k_ll[3u * ngl2 + ij] = acc_d2; k_ll[3u * ngl2 + ji] = acc_d2;
                }
#endif
            }
            const aim_4c_pair_chg_op * restrict ss_ops = cache->ss_ops;
            const size_t n_ss_ops = cache->n_ss_ops;
            for (size_t idx_op = 0u; idx_op < n_ss_ops; ) {
                const uint8_t gA = ss_ops[idx_op].grp_a;
                const uint8_t gB = ss_ops[idx_op].grp_b;
#if defined(AIM_HAVE_X86_SSE2)
                __m128d acc_cd01 = _mm_setzero_pd();
                __m128d acc_d12 = _mm_setzero_pd();
                do {
                    const aim_4c_pair_chg_op * restrict op = &ss_ops[idx_op++];
                    const double * restrict radial_c = rvals + op->val_c_off;
                    const uint32_t beg = op->beg;
                    const uint32_t end = op->end;
                    const uint32_t n_ft = end - beg;
                    __m128d v_cd01, v_d12;
                    if (n_ft == 1u) {
                        const aim_4c_pair_flat_term * restrict ft = &flat_terms[beg];
                        const __m128d ev = _mm_set1_pd(ft->e);
                        const __m128d rc01 = (ft->i000 == 0u)
                            ? _mm_loadu_pd(radial_c)
                            : _mm_set_pd(radial_c[ft->i100], radial_c[ft->i000]);
                        const __m128d rc23 = (ft->i000 == 0u)
                            ? _mm_loadu_pd(radial_c + 2)
                            : _mm_loadu_pd(&radial_c[ft->i010]);
                        v_cd01 = _mm_mul_pd(ev, rc01);
                        v_d12  = _mm_mul_pd(ev, rc23);
                    } else if (n_ft == 2u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const __m128d e0 = _mm_set1_pd(f0->e);
                        const __m128d e1 = _mm_set1_pd(f1->e);
                        const __m128d c0_01 = (f0->i000 == 0u)
                            ? _mm_loadu_pd(radial_c)
                            : _mm_set_pd(radial_c[f0->i100], radial_c[f0->i000]);
                        const __m128d c0_23 = (f0->i000 == 0u)
                            ? _mm_loadu_pd(radial_c + 2)
                            : _mm_loadu_pd(&radial_c[f0->i010]);
                        const __m128d c1_01 = _mm_set_pd(radial_c[f1->i100], radial_c[f1->i000]);
                        const __m128d c1_23 = _mm_loadu_pd(&radial_c[f1->i010]);
                        v_cd01 = _mm_add_pd(_mm_mul_pd(e0, c0_01), _mm_mul_pd(e1, c1_01));
                        v_d12  = _mm_add_pd(_mm_mul_pd(e0, c0_23), _mm_mul_pd(e1, c1_23));
                    } else if (n_ft == 3u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const aim_4c_pair_flat_term * restrict f2 = &flat_terms[beg + 2u];
                        const __m128d e0 = _mm_set1_pd(f0->e);
                        const __m128d e1 = _mm_set1_pd(f1->e);
                        const __m128d e2 = _mm_set1_pd(f2->e);
                        v_cd01 = _mm_add_pd(
                            _mm_add_pd(_mm_mul_pd(e0, _mm_set_pd(radial_c[f0->i100], radial_c[f0->i000])),
                                       _mm_mul_pd(e1, _mm_set_pd(radial_c[f1->i100], radial_c[f1->i000]))),
                            _mm_mul_pd(e2, _mm_set_pd(radial_c[f2->i100], radial_c[f2->i000])));
                        v_d12 = _mm_add_pd(
                            _mm_add_pd(_mm_mul_pd(e0, _mm_loadu_pd(&radial_c[f0->i010])),
                                       _mm_mul_pd(e1, _mm_loadu_pd(&radial_c[f1->i010]))),
                            _mm_mul_pd(e2, _mm_loadu_pd(&radial_c[f2->i010])));
                    } else {
                        v_cd01 = _mm_setzero_pd();
                        v_d12 = _mm_setzero_pd();
                        for (uint32_t idx = beg; idx < end; ++idx) {
                            const aim_4c_pair_flat_term * restrict ft = &flat_terms[idx];
                            const __m128d ev = _mm_set1_pd(ft->e);
                            v_cd01 = _mm_add_pd(v_cd01, _mm_mul_pd(ev, _mm_set_pd(radial_c[ft->i100], radial_c[ft->i000])));
                            v_d12  = _mm_add_pd(v_d12,  _mm_mul_pd(ev, _mm_loadu_pd(&radial_c[ft->i010])));
                        }
                    }
                    const __m128d vw = _mm_set1_pd(op->w);
                    acc_cd01 = _mm_add_pd(acc_cd01, _mm_mul_pd(vw, v_cd01));
                    acc_d12  = _mm_add_pd(acc_d12,  _mm_mul_pd(vw, v_d12));
                } while (idx_op < n_ss_ops && ss_ops[idx_op].grp_a == gA && ss_ops[idx_op].grp_b == gB);
                double cd01_s[2], d12_s[2];
                _mm_storeu_pd(cd01_s, acc_cd01);
                _mm_storeu_pd(d12_s, acc_d12);
                const size_t A = (size_t)gA;
                const size_t B = (size_t)gB;
                if (A == B) {
                    const size_t aa = A * ngs + A;
                    k_ss[0u * ngs2 + aa] = cd01_s[0];
                    k_ss[1u * ngs2 + aa] = cd01_s[1];
                    k_ss[2u * ngs2 + aa] = d12_s[0];
                    k_ss[3u * ngs2 + aa] = d12_s[1];
                } else {
                    const size_t ab = A * ngs + B;
                    const size_t ba = B * ngs + A;
                    k_ss[0u * ngs2 + ab] = cd01_s[0]; k_ss[0u * ngs2 + ba] = cd01_s[0];
                    k_ss[1u * ngs2 + ab] = cd01_s[1]; k_ss[1u * ngs2 + ba] = cd01_s[1];
                    k_ss[2u * ngs2 + ab] = d12_s[0];  k_ss[2u * ngs2 + ba] = d12_s[0];
                    k_ss[3u * ngs2 + ab] = d12_s[1];  k_ss[3u * ngs2 + ba] = d12_s[1];
                }
#else
                double acc_c0 = 0.0, acc_d0 = 0.0, acc_d1 = 0.0, acc_d2 = 0.0;
                do {
                    const aim_4c_pair_chg_op * restrict op = &ss_ops[idx_op++];
                    const double * restrict radial_c = rvals + op->val_c_off;
                    const uint32_t beg = op->beg;
                    const uint32_t end = op->end;
                    const uint32_t n_ft = end - beg;
                    double c0 = 0.0, d0 = 0.0, d1 = 0.0, d2 = 0.0;
                    if (n_ft == 1u) {
                        const aim_4c_pair_flat_term * restrict ft = &flat_terms[beg];
                        const double ev = ft->e;
                        c0 = ev * radial_c[ft->i000];
                        d0 = ev * radial_c[ft->i100];
                        d1 = ev * radial_c[ft->i010];
                        d2 = ev * radial_c[ft->i010 + 1u];
                    } else if (n_ft == 2u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const double e0 = f0->e, e1 = f1->e;
                        c0 = e0 * radial_c[f0->i000] + e1 * radial_c[f1->i000];
                        d0 = e0 * radial_c[f0->i100] + e1 * radial_c[f1->i100];
                        d1 = e0 * radial_c[f0->i010] + e1 * radial_c[f1->i010];
                        d2 = e0 * radial_c[f0->i010 + 1u] + e1 * radial_c[f1->i010 + 1u];
                    } else if (n_ft == 3u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const aim_4c_pair_flat_term * restrict f2 = &flat_terms[beg + 2u];
                        const double e0 = f0->e, e1 = f1->e, e2 = f2->e;
                        c0 = (e0 * radial_c[f0->i000] + e1 * radial_c[f1->i000]) + e2 * radial_c[f2->i000];
                        d0 = (e0 * radial_c[f0->i100] + e1 * radial_c[f1->i100]) + e2 * radial_c[f2->i100];
                        d1 = (e0 * radial_c[f0->i010] + e1 * radial_c[f1->i010]) + e2 * radial_c[f2->i010];
                        d2 = (e0 * radial_c[f0->i010 + 1u] + e1 * radial_c[f1->i010 + 1u]) + e2 * radial_c[f2->i010 + 1u];
                    } else {
                        for (uint32_t idx = beg; idx < end; ++idx) {
                            const aim_4c_pair_flat_term * restrict ft = &flat_terms[idx];
                            const double ev = ft->e;
                            c0 += ev * radial_c[ft->i000];
                            d0 += ev * radial_c[ft->i100];
                            d1 += ev * radial_c[ft->i010];
                            d2 += ev * radial_c[ft->i010 + 1u];
                        }
                    }
                    acc_c0 += op->w * c0;
                    acc_d0 += op->w * d0;
                    acc_d1 += op->w * d1;
                    acc_d2 += op->w * d2;
                } while (idx_op < n_ss_ops && ss_ops[idx_op].grp_a == gA && ss_ops[idx_op].grp_b == gB);
                const size_t A = (size_t)gA;
                const size_t B = (size_t)gB;
                if (A == B) {
                    const size_t aa = A * ngs + A;
                    k_ss[0u * ngs2 + aa] = acc_c0;
                    k_ss[1u * ngs2 + aa] = acc_d0;
                    k_ss[2u * ngs2 + aa] = acc_d1;
                    k_ss[3u * ngs2 + aa] = acc_d2;
                } else {
                    const size_t ab = A * ngs + B;
                    const size_t ba = B * ngs + A;
                    k_ss[0u * ngs2 + ab] = acc_c0; k_ss[0u * ngs2 + ba] = acc_c0;
                    k_ss[1u * ngs2 + ab] = acc_d0; k_ss[1u * ngs2 + ba] = acc_d0;
                    k_ss[2u * ngs2 + ab] = acc_d1; k_ss[2u * ngs2 + ba] = acc_d1;
                    k_ss[3u * ngs2 + ab] = acc_d2; k_ss[3u * ngs2 + ba] = acc_d2;
                }
#endif
            }
            const aim_4c_pair_cur_op * restrict sl_ops = cache->sl_ops;
            const size_t n_sl_ops = cache->n_sl_ops;
            for (size_t idx_op = 0u; idx_op < n_sl_ops; ) {
                const uint16_t dst_u16 = sl_ops[idx_op].dst_off;
                const size_t dst_off = (size_t)dst_u16;
#if defined(AIM_HAVE_X86_SSE2)
                const __m128d vhalf = _mm_set1_pd(0.5);
                __m128d acc_cd01 = _mm_setzero_pd();
                __m128d acc_d12 = _mm_setzero_pd();
                __m128d acc_h00_22 = _mm_setzero_pd();
                __m128d acc_h012 = _mm_setzero_pd();
                __m128d acc_h112 = _mm_setzero_pd();
                do {
                    const aim_4c_pair_cur_op * restrict op = &sl_ops[idx_op++];
                    const double * restrict radial_c = rvals + op->val_c_off;
                    const double * restrict radial_r = rvals + op->val_r_off;
                    const uint32_t beg = op->beg;
                    const uint32_t end = op->end;
                    const uint32_t n_ft = end - beg;
                    __m128d v_cd01, v_d12, v_h00_22, v_h012, v_h112;
                    if (n_ft == 1u) {
                        const aim_4c_pair_flat_term * restrict ft = &flat_terms[beg];
                        const double ev = ft->e;
                        const __m128d ev_pos = _mm_set1_pd(ev);
                        const __m128d ev_neg = _mm_set1_pd(-ev);
                        const __m128d ev_pn = _mm_set_pd(-ev, ev);
                        if (ft->i000 == 0u) {
                            v_cd01   = _mm_mul_pd(ev_pn,  _mm_loadu_pd(radial_c));
                            v_d12    = _mm_mul_pd(ev_neg, _mm_loadu_pd(radial_c + 2));
                            v_h00_22 = _mm_mul_pd(ev_pos, _mm_set_pd(radial_r[9], radial_r[4]));
                            v_h012   = _mm_mul_pd(ev_pos, _mm_loadu_pd(radial_r + 5));
                            v_h112   = _mm_mul_pd(ev_pos, _mm_loadu_pd(radial_r + 7));
                        } else {
                            v_cd01   = _mm_mul_pd(ev_pn,  _mm_set_pd(radial_c[ft->i100], radial_c[ft->i000]));
                            v_d12    = _mm_mul_pd(ev_neg, _mm_loadu_pd(&radial_c[ft->i010]));
                            v_h00_22 = _mm_mul_pd(ev_pos, _mm_set_pd(radial_r[ft->i020 + 2u], radial_r[ft->i200]));
                            v_h012   = _mm_mul_pd(ev_pos, _mm_loadu_pd(&radial_r[ft->i110]));
                            v_h112   = _mm_mul_pd(ev_pos, _mm_loadu_pd(&radial_r[ft->i020]));
                        }
                    } else if (n_ft == 2u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const double e0 = f0->e, e1 = f1->e;
                        const __m128d e0_pos = _mm_set1_pd(e0), e1_pos = _mm_set1_pd(e1);
                        const __m128d e0_neg = _mm_set1_pd(-e0);
                        const __m128d e0_pn  = _mm_set_pd(-e0, e0);
                        const __m128d e1_pn  = _mm_set_pd(e1, -e1);
                        const __m128d c0_01 = (f0->i000 == 0u) ? _mm_loadu_pd(radial_c) : _mm_set_pd(radial_c[f0->i100], radial_c[f0->i000]);
                        const __m128d c0_23 = (f0->i000 == 0u) ? _mm_loadu_pd(radial_c + 2) : _mm_loadu_pd(&radial_c[f0->i010]);
                        const __m128d r0_02 = (f0->i000 == 0u) ? _mm_set_pd(radial_r[9], radial_r[4]) : _mm_set_pd(radial_r[f0->i020 + 2u], radial_r[f0->i200]);
                        const __m128d r0_01 = (f0->i000 == 0u) ? _mm_loadu_pd(radial_r + 5) : _mm_loadu_pd(&radial_r[f0->i110]);
                        const __m128d r0_11 = (f0->i000 == 0u) ? _mm_loadu_pd(radial_r + 7) : _mm_loadu_pd(&radial_r[f0->i020]);
                        v_cd01   = _mm_add_pd(_mm_mul_pd(e0_pn,  c0_01), _mm_mul_pd(_mm_set_pd(-e1, e1), _mm_set_pd(radial_c[f1->i100], radial_c[f1->i000])));
                        (void)e1_pn;
                        v_d12    = _mm_sub_pd(_mm_mul_pd(e0_neg, c0_23), _mm_mul_pd(e1_pos, _mm_loadu_pd(&radial_c[f1->i010])));
                        v_h00_22 = _mm_add_pd(_mm_mul_pd(e0_pos, r0_02), _mm_mul_pd(e1_pos, _mm_set_pd(radial_r[f1->i020 + 2u], radial_r[f1->i200])));
                        v_h012   = _mm_add_pd(_mm_mul_pd(e0_pos, r0_01), _mm_mul_pd(e1_pos, _mm_loadu_pd(&radial_r[f1->i110])));
                        v_h112   = _mm_add_pd(_mm_mul_pd(e0_pos, r0_11), _mm_mul_pd(e1_pos, _mm_loadu_pd(&radial_r[f1->i020])));
                    } else if (n_ft == 3u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const aim_4c_pair_flat_term * restrict f2 = &flat_terms[beg + 2u];
                        const double e0 = f0->e, e1 = f1->e, e2 = f2->e;
                        const __m128d e0_pos = _mm_set1_pd(e0), e1_pos = _mm_set1_pd(e1), e2_pos = _mm_set1_pd(e2);
                        v_cd01 = _mm_add_pd(
                            _mm_add_pd(_mm_mul_pd(_mm_set_pd(-e0, e0), _mm_set_pd(radial_c[f0->i100], radial_c[f0->i000])),
                                       _mm_mul_pd(_mm_set_pd(-e1, e1), _mm_set_pd(radial_c[f1->i100], radial_c[f1->i000]))),
                            _mm_mul_pd(_mm_set_pd(-e2, e2), _mm_set_pd(radial_c[f2->i100], radial_c[f2->i000])));
                        v_d12 = _mm_sub_pd(
                            _mm_sub_pd(_mm_mul_pd(_mm_set1_pd(-e0), _mm_loadu_pd(&radial_c[f0->i010])),
                                       _mm_mul_pd(e1_pos, _mm_loadu_pd(&radial_c[f1->i010]))),
                            _mm_mul_pd(e2_pos, _mm_loadu_pd(&radial_c[f2->i010])));
                        v_h00_22 = _mm_add_pd(
                            _mm_add_pd(_mm_mul_pd(e0_pos, _mm_set_pd(radial_r[f0->i020 + 2u], radial_r[f0->i200])),
                                       _mm_mul_pd(e1_pos, _mm_set_pd(radial_r[f1->i020 + 2u], radial_r[f1->i200]))),
                            _mm_mul_pd(e2_pos, _mm_set_pd(radial_r[f2->i020 + 2u], radial_r[f2->i200])));
                        v_h012 = _mm_add_pd(
                            _mm_add_pd(_mm_mul_pd(e0_pos, _mm_loadu_pd(&radial_r[f0->i110])),
                                       _mm_mul_pd(e1_pos, _mm_loadu_pd(&radial_r[f1->i110]))),
                            _mm_mul_pd(e2_pos, _mm_loadu_pd(&radial_r[f2->i110])));
                        v_h112 = _mm_add_pd(
                            _mm_add_pd(_mm_mul_pd(e0_pos, _mm_loadu_pd(&radial_r[f0->i020])),
                                       _mm_mul_pd(e1_pos, _mm_loadu_pd(&radial_r[f1->i020]))),
                            _mm_mul_pd(e2_pos, _mm_loadu_pd(&radial_r[f2->i020])));
                    } else {
                        v_cd01 = _mm_setzero_pd();
                        v_d12 = _mm_setzero_pd();
                        v_h00_22 = _mm_setzero_pd();
                        v_h012 = _mm_setzero_pd();
                        v_h112 = _mm_setzero_pd();
                        for (uint32_t idx = beg; idx < end; ++idx) {
                            const aim_4c_pair_flat_term * restrict ft = &flat_terms[idx];
                            const double ev = ft->e;
                            const __m128d ev_pos = _mm_set1_pd(ev);
                            v_cd01   = _mm_add_pd(v_cd01,   _mm_mul_pd(_mm_set_pd(-ev, ev), _mm_set_pd(radial_c[ft->i100], radial_c[ft->i000])));
                            v_d12    = _mm_sub_pd(v_d12,    _mm_mul_pd(ev_pos, _mm_loadu_pd(&radial_c[ft->i010])));
                            v_h00_22 = _mm_add_pd(v_h00_22, _mm_mul_pd(ev_pos, _mm_set_pd(radial_r[ft->i020 + 2u], radial_r[ft->i200])));
                            v_h012   = _mm_add_pd(v_h012,   _mm_mul_pd(ev_pos, _mm_loadu_pd(&radial_r[ft->i110])));
                            v_h112   = _mm_add_pd(v_h112,   _mm_mul_pd(ev_pos, _mm_loadu_pd(&radial_r[ft->i020])));
                        }
                    }
                    const __m128d vw = _mm_set1_pd(op->w);
                    acc_cd01   = _mm_add_pd(acc_cd01,   _mm_mul_pd(vw, v_cd01));
                    acc_d12    = _mm_add_pd(acc_d12,    _mm_mul_pd(vw, v_d12));
                    acc_h00_22 = _mm_add_pd(acc_h00_22, _mm_mul_pd(vw, _mm_mul_pd(vhalf, v_h00_22)));
                    acc_h012   = _mm_add_pd(acc_h012,   _mm_mul_pd(vw, _mm_mul_pd(vhalf, v_h012)));
                    acc_h112   = _mm_add_pd(acc_h112,   _mm_mul_pd(vw, _mm_mul_pd(vhalf, v_h112)));
                } while (idx_op < n_sl_ops && sl_ops[idx_op].dst_off == dst_u16);
                double tmp2[2];
                _mm_storeu_pd(tmp2, acc_cd01);   k_sl[0u * ngsl + dst_off] = tmp2[0]; k_sl[1u * ngsl + dst_off] = tmp2[1];
                _mm_storeu_pd(tmp2, acc_d12);    k_sl[2u * ngsl + dst_off] = tmp2[0]; k_sl[3u * ngsl + dst_off] = tmp2[1];
                _mm_storeu_pd(tmp2, acc_h00_22); k_sl[4u * ngsl + dst_off] = tmp2[0]; k_sl[9u * ngsl + dst_off] = tmp2[1];
                _mm_storeu_pd(tmp2, acc_h012);   k_sl[5u * ngsl + dst_off] = tmp2[0]; k_sl[6u * ngsl + dst_off] = tmp2[1];
                _mm_storeu_pd(tmp2, acc_h112);   k_sl[7u * ngsl + dst_off] = tmp2[0]; k_sl[8u * ngsl + dst_off] = tmp2[1];
#else
                double acc_c0 = 0.0, acc_d0 = 0.0, acc_d1 = 0.0, acc_d2 = 0.0;
                double acc_h00 = 0.0, acc_h01 = 0.0, acc_h02 = 0.0, acc_h11 = 0.0, acc_h12 = 0.0, acc_h22 = 0.0;
                do {
                    const aim_4c_pair_cur_op * restrict op = &sl_ops[idx_op++];
                    const double * restrict radial_c = rvals + op->val_c_off;
                    const double * restrict radial_r = rvals + op->val_r_off;
                    const uint32_t beg = op->beg;
                    const uint32_t end = op->end;
                    const uint32_t n_ft = end - beg;
                    double c0 = 0.0, d0 = 0.0, d1 = 0.0, d2 = 0.0;
                    double h00 = 0.0, h01 = 0.0, h02 = 0.0, h11 = 0.0, h12 = 0.0, h22 = 0.0;
                    if (n_ft == 1u) {
                        const aim_4c_pair_flat_term * restrict ft = &flat_terms[beg];
                        const double ev = ft->e;
                        c0  = ev * radial_c[ft->i000];
                        d0  = -ev * radial_c[ft->i100];
                        d1  = -ev * radial_c[ft->i010];
                        d2  = -ev * radial_c[ft->i010 + 1u];
                        h00 = ev * radial_r[ft->i200];
                        h01 = ev * radial_r[ft->i110];
                        h02 = ev * radial_r[ft->i110 + 1u];
                        h11 = ev * radial_r[ft->i020];
                        h12 = ev * radial_r[ft->i020 + 1u];
                        h22 = ev * radial_r[ft->i020 + 2u];
                    } else if (n_ft == 2u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const double e0 = f0->e, e1 = f1->e;
                        c0  = e0 * radial_c[f0->i000] + e1 * radial_c[f1->i000];
                        d0  = (-e0 * radial_c[f0->i100]) - e1 * radial_c[f1->i100];
                        d1  = (-e0 * radial_c[f0->i010]) - e1 * radial_c[f1->i010];
                        d2  = (-e0 * radial_c[f0->i010 + 1u]) - e1 * radial_c[f1->i010 + 1u];
                        h00 = e0 * radial_r[f0->i200] + e1 * radial_r[f1->i200];
                        h01 = e0 * radial_r[f0->i110] + e1 * radial_r[f1->i110];
                        h02 = e0 * radial_r[f0->i110 + 1u] + e1 * radial_r[f1->i110 + 1u];
                        h11 = e0 * radial_r[f0->i020] + e1 * radial_r[f1->i020];
                        h12 = e0 * radial_r[f0->i020 + 1u] + e1 * radial_r[f1->i020 + 1u];
                        h22 = e0 * radial_r[f0->i020 + 2u] + e1 * radial_r[f1->i020 + 2u];
                    } else if (n_ft == 3u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const aim_4c_pair_flat_term * restrict f2 = &flat_terms[beg + 2u];
                        const double e0 = f0->e, e1 = f1->e, e2 = f2->e;
                        c0  = (e0 * radial_c[f0->i000] + e1 * radial_c[f1->i000]) + e2 * radial_c[f2->i000];
                        d0  = ((-e0 * radial_c[f0->i100]) - e1 * radial_c[f1->i100]) - e2 * radial_c[f2->i100];
                        d1  = ((-e0 * radial_c[f0->i010]) - e1 * radial_c[f1->i010]) - e2 * radial_c[f2->i010];
                        d2  = ((-e0 * radial_c[f0->i010 + 1u]) - e1 * radial_c[f1->i010 + 1u]) - e2 * radial_c[f2->i010 + 1u];
                        h00 = (e0 * radial_r[f0->i200] + e1 * radial_r[f1->i200]) + e2 * radial_r[f2->i200];
                        h01 = (e0 * radial_r[f0->i110] + e1 * radial_r[f1->i110]) + e2 * radial_r[f2->i110];
                        h02 = (e0 * radial_r[f0->i110 + 1u] + e1 * radial_r[f1->i110 + 1u]) + e2 * radial_r[f2->i110 + 1u];
                        h11 = (e0 * radial_r[f0->i020] + e1 * radial_r[f1->i020]) + e2 * radial_r[f2->i020];
                        h12 = (e0 * radial_r[f0->i020 + 1u] + e1 * radial_r[f1->i020 + 1u]) + e2 * radial_r[f2->i020 + 1u];
                        h22 = (e0 * radial_r[f0->i020 + 2u] + e1 * radial_r[f1->i020 + 2u]) + e2 * radial_r[f2->i020 + 2u];
                    } else {
                        for (uint32_t idx = beg; idx < end; ++idx) {
                            const aim_4c_pair_flat_term * restrict ft = &flat_terms[idx];
                            const double ev = ft->e;
                            c0  += ev * radial_c[ft->i000];
                            d0  -= ev * radial_c[ft->i100];
                            d1  -= ev * radial_c[ft->i010];
                            d2  -= ev * radial_c[ft->i010 + 1u];
                            h00 += ev * radial_r[ft->i200];
                            h01 += ev * radial_r[ft->i110];
                            h02 += ev * radial_r[ft->i110 + 1u];
                            h11 += ev * radial_r[ft->i020];
                            h12 += ev * radial_r[ft->i020 + 1u];
                            h22 += ev * radial_r[ft->i020 + 2u];
                        }
                    }
                    const double waj = op->w;
                    acc_c0  += waj * c0;
                    acc_d0  += waj * d0;
                    acc_d1  += waj * d1;
                    acc_d2  += waj * d2;
                    acc_h00 += waj * (0.5 * h00);
                    acc_h01 += waj * (0.5 * h01);
                    acc_h02 += waj * (0.5 * h02);
                    acc_h11 += waj * (0.5 * h11);
                    acc_h12 += waj * (0.5 * h12);
                    acc_h22 += waj * (0.5 * h22);
                } while (idx_op < n_sl_ops && sl_ops[idx_op].dst_off == dst_u16);
                k_sl[0u * ngsl + dst_off] = acc_c0;
                k_sl[1u * ngsl + dst_off] = acc_d0;
                k_sl[2u * ngsl + dst_off] = acc_d1;
                k_sl[3u * ngsl + dst_off] = acc_d2;
                k_sl[4u * ngsl + dst_off] = acc_h00;
                k_sl[5u * ngsl + dst_off] = acc_h01;
                k_sl[6u * ngsl + dst_off] = acc_h02;
                k_sl[7u * ngsl + dst_off] = acc_h11;
                k_sl[8u * ngsl + dst_off] = acc_h12;
                k_sl[9u * ngsl + dst_off] = acc_h22;
#endif
            }
        } else if (fast_radial_ready) {
            const uint32_t * restrict flat_off = cache->flat_off;
            const aim_4c_pair_flat_term * restrict flat_terms = cache->flat_terms;
            const int32_t * restrict slot_map = fields->radial_slot_map;
            const struct aim_4c_pair_radial_entry * restrict rpairs = fields->radial_pairs;
            const double * restrict rvals = fields->radial_values;
            const int32_t * restrict lgrp = basis->prim_l_grp;
            const double * restrict lw = basis->prim_l_w;
            const int32_t * restrict sgrp = basis->prim_s_grp;
            const double * restrict sw = basis->prim_s_w;
            for (size_t i = 0u; i < nl; ++i) {
                const int32_t mu = basis->prim_l_idx[i];
                const size_t row_mu = (size_t)mu * m;
                const size_t I = (size_t)lgrp[i];
                const double wi = lw[i];
                for (size_t j = i; j < nl; ++j) {
                    const int32_t nu = basis->prim_l_idx[j];
                    const size_t pair = mu <= nu ? (row_mu + (size_t)nu) : ((size_t)nu * m + (size_t)mu);
                    const double * restrict radial_c = rvals + rpairs[slot_map[pair]].value_offset;
                    const uint32_t beg = flat_off[pair];
                    const uint32_t end = flat_off[pair + 1u];
                    const uint32_t n_ft = end - beg;
                    double c0 = 0.0, d0 = 0.0, d1 = 0.0, d2 = 0.0;
                    if (n_ft == 1u) {
                        const aim_4c_pair_flat_term * restrict ft = &flat_terms[beg];
                        const double ev = ft->e;
                        c0 = ev * radial_c[ft->i000];
                        d0 = ev * radial_c[ft->i100];
                        d1 = ev * radial_c[ft->i010];
                        d2 = ev * radial_c[ft->i010 + 1u];
                    } else if (n_ft == 2u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const double e0 = f0->e, e1 = f1->e;
                        c0 = e0 * radial_c[f0->i000] + e1 * radial_c[f1->i000];
                        d0 = e0 * radial_c[f0->i100] + e1 * radial_c[f1->i100];
                        d1 = e0 * radial_c[f0->i010] + e1 * radial_c[f1->i010];
                        d2 = e0 * radial_c[f0->i010 + 1u] + e1 * radial_c[f1->i010 + 1u];
                    } else if (n_ft == 3u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const aim_4c_pair_flat_term * restrict f2 = &flat_terms[beg + 2u];
                        const double e0 = f0->e, e1 = f1->e, e2 = f2->e;
                        c0 = (e0 * radial_c[f0->i000] + e1 * radial_c[f1->i000]) + e2 * radial_c[f2->i000];
                        d0 = (e0 * radial_c[f0->i100] + e1 * radial_c[f1->i100]) + e2 * radial_c[f2->i100];
                        d1 = (e0 * radial_c[f0->i010] + e1 * radial_c[f1->i010]) + e2 * radial_c[f2->i010];
                        d2 = (e0 * radial_c[f0->i010 + 1u] + e1 * radial_c[f1->i010 + 1u]) + e2 * radial_c[f2->i010 + 1u];
                    } else {
                        for (uint32_t idx = beg; idx < end; ++idx) {
                            const aim_4c_pair_flat_term * restrict ft = &flat_terms[idx];
                            const double ev = ft->e;
                            c0 += ev * radial_c[ft->i000];
                            d0 += ev * radial_c[ft->i100];
                            d1 += ev * radial_c[ft->i010];
                            d2 += ev * radial_c[ft->i010 + 1u];
                        }
                    }
                    const size_t J = (size_t)lgrp[j];
                    const double wij = wi * lw[j];
                    if (I == J) {
                        const double sc = (i == j) ? wij : (2.0 * wij);
                        const size_t ii = I * ngl + I;
                        k_ll[0u * ngl2 + ii] += sc * c0;
                        k_ll[1u * ngl2 + ii] += sc * d0;
                        k_ll[2u * ngl2 + ii] += sc * d1;
                        k_ll[3u * ngl2 + ii] += sc * d2;
                    } else {
                        const size_t ij = I * ngl + J;
                        const size_t ji = J * ngl + I;
                        const double wc = wij * c0, wd0 = wij * d0, wd1 = wij * d1, wd2 = wij * d2;
                        k_ll[0u * ngl2 + ij] += wc;  k_ll[0u * ngl2 + ji] += wc;
                        k_ll[1u * ngl2 + ij] += wd0; k_ll[1u * ngl2 + ji] += wd0;
                        k_ll[2u * ngl2 + ij] += wd1; k_ll[2u * ngl2 + ji] += wd1;
                        k_ll[3u * ngl2 + ij] += wd2; k_ll[3u * ngl2 + ji] += wd2;
                    }
                }
            }
            for (size_t a = 0u; a < ns; ++a) {
                const int32_t mu = basis->prim_s_idx[a];
                const size_t row_mu = (size_t)mu * m;
                const size_t A = (size_t)sgrp[a];
                const double wa = sw[a];
                for (size_t b = a; b < ns; ++b) {
                    const int32_t nu = basis->prim_s_idx[b];
                    const size_t pair = mu <= nu ? (row_mu + (size_t)nu) : ((size_t)nu * m + (size_t)mu);
                    const double * restrict radial_c = rvals + rpairs[slot_map[pair]].value_offset;
                    const uint32_t beg = flat_off[pair];
                    const uint32_t end = flat_off[pair + 1u];
                    const uint32_t n_ft = end - beg;
                    double c0 = 0.0, d0 = 0.0, d1 = 0.0, d2 = 0.0;
                    if (n_ft == 1u) {
                        const aim_4c_pair_flat_term * restrict ft = &flat_terms[beg];
                        const double ev = ft->e;
                        c0 = ev * radial_c[ft->i000];
                        d0 = ev * radial_c[ft->i100];
                        d1 = ev * radial_c[ft->i010];
                        d2 = ev * radial_c[ft->i010 + 1u];
                    } else if (n_ft == 2u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const double e0 = f0->e, e1 = f1->e;
                        c0 = e0 * radial_c[f0->i000] + e1 * radial_c[f1->i000];
                        d0 = e0 * radial_c[f0->i100] + e1 * radial_c[f1->i100];
                        d1 = e0 * radial_c[f0->i010] + e1 * radial_c[f1->i010];
                        d2 = e0 * radial_c[f0->i010 + 1u] + e1 * radial_c[f1->i010 + 1u];
                    } else if (n_ft == 3u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const aim_4c_pair_flat_term * restrict f2 = &flat_terms[beg + 2u];
                        const double e0 = f0->e, e1 = f1->e, e2 = f2->e;
                        c0 = (e0 * radial_c[f0->i000] + e1 * radial_c[f1->i000]) + e2 * radial_c[f2->i000];
                        d0 = (e0 * radial_c[f0->i100] + e1 * radial_c[f1->i100]) + e2 * radial_c[f2->i100];
                        d1 = (e0 * radial_c[f0->i010] + e1 * radial_c[f1->i010]) + e2 * radial_c[f2->i010];
                        d2 = (e0 * radial_c[f0->i010 + 1u] + e1 * radial_c[f1->i010 + 1u]) + e2 * radial_c[f2->i010 + 1u];
                    } else {
                        for (uint32_t idx = beg; idx < end; ++idx) {
                            const aim_4c_pair_flat_term * restrict ft = &flat_terms[idx];
                            const double ev = ft->e;
                            c0 += ev * radial_c[ft->i000];
                            d0 += ev * radial_c[ft->i100];
                            d1 += ev * radial_c[ft->i010];
                            d2 += ev * radial_c[ft->i010 + 1u];
                        }
                    }
                    const size_t B = (size_t)sgrp[b];
                    const double wab = wa * sw[b];
                    if (A == B) {
                        const double sc = (a == b) ? wab : (2.0 * wab);
                        const size_t aa = A * ngs + A;
                        k_ss[0u * ngs2 + aa] += sc * c0;
                        k_ss[1u * ngs2 + aa] += sc * d0;
                        k_ss[2u * ngs2 + aa] += sc * d1;
                        k_ss[3u * ngs2 + aa] += sc * d2;
                    } else {
                        const size_t ab = A * ngs + B;
                        const size_t ba = B * ngs + A;
                        const double wc = wab * c0, wd0 = wab * d0, wd1 = wab * d1, wd2 = wab * d2;
                        k_ss[0u * ngs2 + ab] += wc;  k_ss[0u * ngs2 + ba] += wc;
                        k_ss[1u * ngs2 + ab] += wd0; k_ss[1u * ngs2 + ba] += wd0;
                        k_ss[2u * ngs2 + ab] += wd1; k_ss[2u * ngs2 + ba] += wd1;
                        k_ss[3u * ngs2 + ab] += wd2; k_ss[3u * ngs2 + ba] += wd2;
                    }
                }
            }
            for (size_t a = 0u; a < ns; ++a) {
                const int32_t mu = basis->prim_s_idx[a];
                const size_t row_mu = (size_t)mu * m;
                const size_t A = (size_t)sgrp[a];
                const double wa = sw[a];
                for (size_t j = 0u; j < nl; ++j) {
                    const int32_t nu = basis->prim_l_idx[j];
                    const size_t pair = mu <= nu ? (row_mu + (size_t)nu) : ((size_t)nu * m + (size_t)mu);
                    const struct aim_4c_pair_radial_entry * restrict entry = &rpairs[slot_map[pair]];
                    const double * restrict radial_c = rvals + entry->value_offset;
                    const double * restrict radial_r = radial_c + entry->radial_c_count;
                    const uint32_t beg = flat_off[pair];
                    const uint32_t end = flat_off[pair + 1u];
                    const uint32_t n_ft = end - beg;
                    double c0 = 0.0, d0 = 0.0, d1 = 0.0, d2 = 0.0;
                    double h00 = 0.0, h01 = 0.0, h02 = 0.0, h11 = 0.0, h12 = 0.0, h22 = 0.0;
                    if (n_ft == 1u) {
                        const aim_4c_pair_flat_term * restrict ft = &flat_terms[beg];
                        const double ev = ft->e;
                        c0  = ev * radial_c[ft->i000];
                        d0  = -ev * radial_c[ft->i100];
                        d1  = -ev * radial_c[ft->i010];
                        d2  = -ev * radial_c[ft->i010 + 1u];
                        h00 = ev * radial_r[ft->i200];
                        h01 = ev * radial_r[ft->i110];
                        h02 = ev * radial_r[ft->i110 + 1u];
                        h11 = ev * radial_r[ft->i020];
                        h12 = ev * radial_r[ft->i020 + 1u];
                        h22 = ev * radial_r[ft->i020 + 2u];
                    } else if (n_ft == 2u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const double e0 = f0->e, e1 = f1->e;
                        c0  = e0 * radial_c[f0->i000] + e1 * radial_c[f1->i000];
                        d0  = (-e0 * radial_c[f0->i100]) - e1 * radial_c[f1->i100];
                        d1  = (-e0 * radial_c[f0->i010]) - e1 * radial_c[f1->i010];
                        d2  = (-e0 * radial_c[f0->i010 + 1u]) - e1 * radial_c[f1->i010 + 1u];
                        h00 = e0 * radial_r[f0->i200] + e1 * radial_r[f1->i200];
                        h01 = e0 * radial_r[f0->i110] + e1 * radial_r[f1->i110];
                        h02 = e0 * radial_r[f0->i110 + 1u] + e1 * radial_r[f1->i110 + 1u];
                        h11 = e0 * radial_r[f0->i020] + e1 * radial_r[f1->i020];
                        h12 = e0 * radial_r[f0->i020 + 1u] + e1 * radial_r[f1->i020 + 1u];
                        h22 = e0 * radial_r[f0->i020 + 2u] + e1 * radial_r[f1->i020 + 2u];
                    } else if (n_ft == 3u) {
                        const aim_4c_pair_flat_term * restrict f0 = &flat_terms[beg];
                        const aim_4c_pair_flat_term * restrict f1 = &flat_terms[beg + 1u];
                        const aim_4c_pair_flat_term * restrict f2 = &flat_terms[beg + 2u];
                        const double e0 = f0->e, e1 = f1->e, e2 = f2->e;
                        c0  = (e0 * radial_c[f0->i000] + e1 * radial_c[f1->i000]) + e2 * radial_c[f2->i000];
                        d0  = ((-e0 * radial_c[f0->i100]) - e1 * radial_c[f1->i100]) - e2 * radial_c[f2->i100];
                        d1  = ((-e0 * radial_c[f0->i010]) - e1 * radial_c[f1->i010]) - e2 * radial_c[f2->i010];
                        d2  = ((-e0 * radial_c[f0->i010 + 1u]) - e1 * radial_c[f1->i010 + 1u]) - e2 * radial_c[f2->i010 + 1u];
                        h00 = (e0 * radial_r[f0->i200] + e1 * radial_r[f1->i200]) + e2 * radial_r[f2->i200];
                        h01 = (e0 * radial_r[f0->i110] + e1 * radial_r[f1->i110]) + e2 * radial_r[f2->i110];
                        h02 = (e0 * radial_r[f0->i110 + 1u] + e1 * radial_r[f1->i110 + 1u]) + e2 * radial_r[f2->i110 + 1u];
                        h11 = (e0 * radial_r[f0->i020] + e1 * radial_r[f1->i020]) + e2 * radial_r[f2->i020];
                        h12 = (e0 * radial_r[f0->i020 + 1u] + e1 * radial_r[f1->i020 + 1u]) + e2 * radial_r[f2->i020 + 1u];
                        h22 = (e0 * radial_r[f0->i020 + 2u] + e1 * radial_r[f1->i020 + 2u]) + e2 * radial_r[f2->i020 + 2u];
                    } else {
                        for (uint32_t idx = beg; idx < end; ++idx) {
                            const aim_4c_pair_flat_term * restrict ft = &flat_terms[idx];
                            const double ev = ft->e;
                            c0  += ev * radial_c[ft->i000];
                            d0  -= ev * radial_c[ft->i100];
                            d1  -= ev * radial_c[ft->i010];
                            d2  -= ev * radial_c[ft->i010 + 1u];
                            h00 += ev * radial_r[ft->i200];
                            h01 += ev * radial_r[ft->i110];
                            h02 += ev * radial_r[ft->i110 + 1u];
                            h11 += ev * radial_r[ft->i020];
                            h12 += ev * radial_r[ft->i020 + 1u];
                            h22 += ev * radial_r[ft->i020 + 2u];
                        }
                    }
                    const size_t J = (size_t)lgrp[j];
                    const double waj = wa * lw[j];
                    const size_t dst_off = use_k_ls ? (J * ngs + A) : (A * ngl + J);
                    k_sl[0u * ngsl + dst_off] += waj * c0;
                    k_sl[1u * ngsl + dst_off] += waj * d0;
                    k_sl[2u * ngsl + dst_off] += waj * d1;
                    k_sl[3u * ngsl + dst_off] += waj * d2;
                    k_sl[4u * ngsl + dst_off] += waj * (0.5 * h00);
                    k_sl[5u * ngsl + dst_off] += waj * (0.5 * h01);
                    k_sl[6u * ngsl + dst_off] += waj * (0.5 * h02);
                    k_sl[7u * ngsl + dst_off] += waj * (0.5 * h11);
                    k_sl[8u * ngsl + dst_off] += waj * (0.5 * h12);
                    k_sl[9u * ngsl + dst_off] += waj * (0.5 * h22);
                }
            }
        } else {
            const int32_t * restrict lgrp = basis->prim_l_grp;
            const double * restrict lw = basis->prim_l_w;
            const int32_t * restrict sgrp = basis->prim_s_grp;
            const double * restrict sw = basis->prim_s_w;
            for (size_t i = 0u; i < nl; ++i) {
                const int32_t mu = basis->prim_l_idx[i];
                const size_t I = (size_t)lgrp[i];
                const double wi = lw[i];
                for (size_t j = i; j < nl; ++j) {
                    const int32_t nu = basis->prim_l_idx[j];
                    double kc[5];
                    rc = aim_4c_pair_eval_charge_kc5(
                        d, cache, fields, radial_cache, xyz, e, prim_val, mu, nu, kc);
                    if (rc != AIM_OK) goto fail;
                    const size_t J = (size_t)lgrp[j];
                    const double wij = wi * lw[j];
                    if (I == J) {
                        const double sc = (i == j) ? wij : (2.0 * wij);
                        const size_t ii = I * ngl + I;
                        for (size_t p = 0u; p < 4u; ++p)
                            k_ll[p * ngl2 + ii] += sc * kc[p + 1u];
                    } else {
                        const size_t ij = I * ngl + J;
                        const size_t ji = J * ngl + I;
                        for (size_t p = 0u; p < 4u; ++p) {
                            const double wk = wij * kc[p + 1u];
                            k_ll[p * ngl2 + ij] += wk;
                            k_ll[p * ngl2 + ji] += wk;
                        }
                    }
                }
            }
            for (size_t a = 0u; a < ns; ++a) {
                const int32_t mu = basis->prim_s_idx[a];
                const size_t A = (size_t)sgrp[a];
                const double wa = sw[a];
                for (size_t b = a; b < ns; ++b) {
                    const int32_t nu = basis->prim_s_idx[b];
                    double kc[5];
                    rc = aim_4c_pair_eval_charge_kc5(
                        d, cache, fields, radial_cache, xyz, e, prim_val, mu, nu, kc);
                    if (rc != AIM_OK) goto fail;
                    const size_t B = (size_t)sgrp[b];
                    const double wab = wa * sw[b];
                    if (A == B) {
                        const double sc = (a == b) ? wab : (2.0 * wab);
                        const size_t aa = A * ngs + A;
                        for (size_t p = 0u; p < 4u; ++p)
                            k_ss[p * ngs2 + aa] += sc * kc[p + 1u];
                    } else {
                        const size_t ab = A * ngs + B;
                        const size_t ba = B * ngs + A;
                        for (size_t p = 0u; p < 4u; ++p) {
                            const double wk = wab * kc[p + 1u];
                            k_ss[p * ngs2 + ab] += wk;
                            k_ss[p * ngs2 + ba] += wk;
                        }
                    }
                }
            }
            for (size_t a = 0u; a < ns; ++a) {
                const int32_t mu = basis->prim_s_idx[a];
                const size_t A = (size_t)sgrp[a];
                const double wa = sw[a];
                for (size_t j = 0u; j < nl; ++j) {
                    const int32_t nu = basis->prim_l_idx[j];
                    double ku[11];
                    rc = aim_4c_pair_eval_current_ku11(
                        d, cache, fields, radial_cache, xyz, e, prim_val, mu, nu, ku);
                    if (rc != AIM_OK) goto fail;
                    const size_t J = (size_t)lgrp[j];
                    const double waj = wa * lw[j];
                    const size_t dst_off = use_k_ls ? (J * ngs + A) : (A * ngl + J);
                    for (size_t p = 0u; p < 10u; ++p)
                        k_sl[p * ngsl + dst_off] += waj * ku[p + 1u];
                }
            }
        }

        const int32_t ngl_i = (int32_t)ngl;
        const int32_t ngs_i = (int32_t)ngs;
        const size_t blk = n2c * n2c;
        double *m_chg = m_work;
        memset(m_chg, 0, 8u * blk * sizeof(double));
        if (ngl > 0u) {
            for (size_t half = 0u; half < 2u; ++half) {
                const int32_t nh_i = basis->n_clh_cols[half];
                if (nh_i <= 0) continue;
                const size_t nh = (size_t)nh_i;
                const double *cl_half = basis->dense_clh_grp[half];
                const double beta_c = (nh == n2c) ? 1.0 : 0.0;
                if (ngl_i <= 32) {
                    aim_4c_pair_gemm_nn(4 * ngl_i, nh_i, ngl_i, k_ll, cl_half, 0.0, t_work);
                    for (size_t p = 0u; p < 4u; ++p) {
                        double *cp = (nh == n2c) ? (m_chg + (2u * p + half) * blk) : (c_tmp + p * nh * nh);
                        aim_4c_pair_gemm_tn(nh_i, nh_i, ngl_i, cl_half, t_work + p * ngl * nh, beta_c, cp);
                    }
                } else {
                    rc = aim_dgemm(0, 0, 4 * ngl_i, nh_i, ngl_i, 1.0, k_ll, cl_half, 0.0, t_work);
                    if (rc != AIM_OK) goto fail;
                    const double *a_ptrs[4];
                    const double *b_ptrs[4];
                    double *c_ptrs[4];
                    for (size_t p = 0u; p < 4u; ++p) {
                        a_ptrs[p] = cl_half;
                        b_ptrs[p] = t_work + p * ngl * nh;
                        c_ptrs[p] = (nh == n2c) ? (m_chg + (2u * p + half) * blk) : (c_tmp + p * nh * nh);
                    }
                    rc = aim_dgemm_batch(1, 0, nh_i, nh_i, ngl_i, 4, 1.0, a_ptrs, b_ptrs, beta_c, c_ptrs);
                    if (rc != AIM_OK) goto fail;
                }
                if (nh != n2c) {
                    const int32_t *cidx = basis->clh_col_idx[half];
                    for (size_t p = 0u; p < 4u; ++p) {
                        const double *src = c_tmp + p * nh * nh;
                        double *dst = m_chg + (2u * p + half) * blk;
                        for (size_t ia = 0u; ia < nh; ++ia) {
                            double *drow = dst + (size_t)cidx[ia] * n2c;
                            const double *srow = src + ia * nh;
                            for (size_t ib = 0u; ib < nh; ++ib)
                                drow[(size_t)cidx[ib]] += srow[ib];
                        }
                    }
                }
            }
        }
        if (ngs > 0u) {
            for (size_t half = 0u; half < 2u; ++half) {
                const int32_t nh_i = basis->n_csh_cols[half];
                if (nh_i <= 0) continue;
                const size_t nh = (size_t)nh_i;
                const double *cs_half = basis->dense_csh_grp[half];
                const double beta_c = (nh == n2c) ? 1.0 : 0.0;
                if (ngs_i <= 32) {
                    aim_4c_pair_gemm_nn(4 * ngs_i, nh_i, ngs_i, k_ss, cs_half, 0.0, t_work);
                    for (size_t p = 0u; p < 4u; ++p) {
                        double *cp = (nh == n2c) ? (m_chg + (2u * p + half) * blk) : (c_tmp + p * nh * nh);
                        aim_4c_pair_gemm_tn(nh_i, nh_i, ngs_i, cs_half, t_work + p * ngs * nh, beta_c, cp);
                    }
                } else {
                    rc = aim_dgemm(0, 0, 4 * ngs_i, nh_i, ngs_i, 1.0, k_ss, cs_half, 0.0, t_work);
                    if (rc != AIM_OK) goto fail;
                    const double *a_ptrs[4];
                    const double *b_ptrs[4];
                    double *c_ptrs[4];
                    for (size_t p = 0u; p < 4u; ++p) {
                        a_ptrs[p] = cs_half;
                        b_ptrs[p] = t_work + p * ngs * nh;
                        c_ptrs[p] = (nh == n2c) ? (m_chg + (2u * p + half) * blk) : (c_tmp + p * nh * nh);
                    }
                    rc = aim_dgemm_batch(1, 0, nh_i, nh_i, ngs_i, 4, 1.0, a_ptrs, b_ptrs, beta_c, c_ptrs);
                    if (rc != AIM_OK) goto fail;
                }
                if (nh != n2c) {
                    const int32_t *cidx = basis->csh_col_idx[half];
                    for (size_t p = 0u; p < 4u; ++p) {
                        const double *src = c_tmp + p * nh * nh;
                        double *dst = m_chg + (2u * p + half) * blk;
                        for (size_t ia = 0u; ia < nh; ++ia) {
                            double *drow = dst + (size_t)cidx[ia] * n2c;
                            const double *srow = src + ia * nh;
                            for (size_t ib = 0u; ib < nh; ++ib)
                                drow[(size_t)cidx[ib]] += srow[ib];
                        }
                    }
                }
            }
        }
        for (size_t p_idx = 0u; p_idx < 4u; ++p_idx) {
            const size_t k = p_idx + 1u;
            const double *m0 = m_chg + (2u * p_idx) * blk;
            const double *m1 = m0 + blk;
            aim_4c_pair_complex *dst = fields->values + k * n2;
            for (size_t p = 0u; p < n; ++p) {
                const double *r0 = m0 + p * n2c;
                const double *r1 = m0 + (n + p) * n2c;
                const double *r2 = m1 + p * n2c;
                const double *r3 = m1 + (n + p) * n2c;
                aim_4c_pair_complex *drow = dst + p * n;
                for (size_t q = 0u; q < n; ++q) {
                    drow[q].re = -(r0[q] + r1[n + q] + r2[q] + r3[n + q]);
                    drow[q].im = -(r0[n + q] - r1[q] + r2[n + q] - r3[q]);
                }
            }
        }

        if (ngs > 0u && ngl > 0u && ncs > 0u && ncl > 0u) {
            double *m_cur_all = m_work;
            const int32_t ncl_i = (int32_t)ncl;
            const int32_t ncs_i = (int32_t)ncs;
            const int cur_small_gemm = (ngl_i <= 32 && ngs_i <= 32);
            const int cur_full = (ncl == n4 && ncs == n4);
            aim_4c_pair_complex *mat_pot = fields->values + (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_POTENTIAL_X * n2;
            aim_4c_pair_complex *mat_div = fields->values + (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_DIVERGENCE * n2;
            aim_4c_pair_complex *mat_curl = fields->values + (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_CURL_X * n2;
            aim_4c_pair_complex *mat_ret = fields->values + (size_t)AIM_4C_PAIR_TRANSITION_RETARDATION_X * n2;
            const int32_t *ridx = basis->cs_col_idx;
            const int32_t *cidx = basis->cl_col_idx;
            if (cur_small_gemm && use_k_ls && basis->dense_cl_tilde) {
                aim_4c_pair_gemm_nn(10 * ngl_i, ncs_i, ngs_i, k_sl, basis->dense_cs_grp, 0.0, t_work);
                const double *t_full = t_work;
                double *u_cur = pauli_buf;
                if (ncs < n4) {
                    double *t_mut = pauli_buf;
                    memset(t_mut, 0, 10u * ngl * n4 * sizeof(double));
                    for (size_t row = 0u; row < 10u * ngl; ++row) {
                        double *drow = t_mut + row * n4;
                        const double *srow = t_work + row * ncs;
                        for (size_t ci = 0u; ci < ncs; ++ci)
                            drow[(size_t)ridx[ci]] = srow[ci];
                    }
                    t_full = t_mut;
                    u_cur = t_mut + 10u * ngl * n4;
                }
                double *w_cur = u_cur + 40u * n * ngl;
                const size_t ngl4 = 4u * ngl;
                for (size_t p = 0u; p < n; ++p) {
                    for (size_t I = 0u; I < ngl; ++I) {
                        const double *T0 = t_full + (0u * ngl + I) * n4;
                        const double *T1 = t_full + (1u * ngl + I) * n4;
                        const double *T2 = t_full + (2u * ngl + I) * n4;
                        const double *T3 = t_full + (3u * ngl + I) * n4;
                        const double *T4 = t_full + (4u * ngl + I) * n4;
                        const double *T5 = t_full + (5u * ngl + I) * n4;
                        const double *T6 = t_full + (6u * ngl + I) * n4;
                        const double *T7 = t_full + (7u * ngl + I) * n4;
                        const double *T8 = t_full + (8u * ngl + I) * n4;
                        const double *T9 = t_full + (9u * ngl + I) * n4;
                        const size_t col = 4u * I;
                        double u0[4] = {0}, u1[4] = {0}, u2[4] = {0}, u3[4] = {0}, u4[4] = {0};
                        double u5[4] = {0}, u6[4] = {0}, u7[4] = {0}, u8[4] = {0}, u9[4] = {0};
                        aim_4c_pair_pauli_accum(u0,  1.0, 0, T0[p], T0[n + p], T0[2u * n + p], T0[3u * n + p]);
                        aim_4c_pair_pauli_accum(u1,  1.0, 1, T0[p], T0[n + p], T0[2u * n + p], T0[3u * n + p]);
                        aim_4c_pair_pauli_accum(u2,  1.0, 2, T0[p], T0[n + p], T0[2u * n + p], T0[3u * n + p]);
                        aim_4c_pair_pauli_accum(u3,  1.0, 0, T1[p], T1[n + p], T1[2u * n + p], T1[3u * n + p]);
                        aim_4c_pair_pauli_accum(u3,  1.0, 1, T2[p], T2[n + p], T2[2u * n + p], T2[3u * n + p]);
                        aim_4c_pair_pauli_accum(u3,  1.0, 2, T3[p], T3[n + p], T3[2u * n + p], T3[3u * n + p]);
                        aim_4c_pair_pauli_accum(u4,  1.0, 2, T2[p], T2[n + p], T2[2u * n + p], T2[3u * n + p]);
                        aim_4c_pair_pauli_accum(u4, -1.0, 1, T3[p], T3[n + p], T3[2u * n + p], T3[3u * n + p]);
                        aim_4c_pair_pauli_accum(u5, -1.0, 2, T1[p], T1[n + p], T1[2u * n + p], T1[3u * n + p]);
                        aim_4c_pair_pauli_accum(u5,  1.0, 0, T3[p], T3[n + p], T3[2u * n + p], T3[3u * n + p]);
                        aim_4c_pair_pauli_accum(u6,  1.0, 1, T1[p], T1[n + p], T1[2u * n + p], T1[3u * n + p]);
                        aim_4c_pair_pauli_accum(u6, -1.0, 0, T2[p], T2[n + p], T2[2u * n + p], T2[3u * n + p]);
                        aim_4c_pair_pauli_accum(u7,  1.0, 0, T4[p], T4[n + p], T4[2u * n + p], T4[3u * n + p]);
                        aim_4c_pair_pauli_accum(u7,  1.0, 1, T5[p], T5[n + p], T5[2u * n + p], T5[3u * n + p]);
                        aim_4c_pair_pauli_accum(u7,  1.0, 2, T6[p], T6[n + p], T6[2u * n + p], T6[3u * n + p]);
                        aim_4c_pair_pauli_accum(u8,  1.0, 0, T5[p], T5[n + p], T5[2u * n + p], T5[3u * n + p]);
                        aim_4c_pair_pauli_accum(u8,  1.0, 1, T7[p], T7[n + p], T7[2u * n + p], T7[3u * n + p]);
                        aim_4c_pair_pauli_accum(u8,  1.0, 2, T8[p], T8[n + p], T8[2u * n + p], T8[3u * n + p]);
                        aim_4c_pair_pauli_accum(u9,  1.0, 0, T6[p], T6[n + p], T6[2u * n + p], T6[3u * n + p]);
                        aim_4c_pair_pauli_accum(u9,  1.0, 1, T8[p], T8[n + p], T8[2u * n + p], T8[3u * n + p]);
                        aim_4c_pair_pauli_accum(u9,  1.0, 2, T9[p], T9[n + p], T9[2u * n + p], T9[3u * n + p]);
                        memcpy(u_cur + (0u * n + p) * ngl4 + col, u0, sizeof(u0));
                        memcpy(u_cur + (1u * n + p) * ngl4 + col, u1, sizeof(u1));
                        memcpy(u_cur + (2u * n + p) * ngl4 + col, u2, sizeof(u2));
                        memcpy(u_cur + (3u * n + p) * ngl4 + col, u3, sizeof(u3));
                        memcpy(u_cur + (4u * n + p) * ngl4 + col, u4, sizeof(u4));
                        memcpy(u_cur + (5u * n + p) * ngl4 + col, u5, sizeof(u5));
                        memcpy(u_cur + (6u * n + p) * ngl4 + col, u6, sizeof(u6));
                        memcpy(u_cur + (7u * n + p) * ngl4 + col, u7, sizeof(u7));
                        memcpy(u_cur + (8u * n + p) * ngl4 + col, u8, sizeof(u8));
                        memcpy(u_cur + (9u * n + p) * ngl4 + col, u9, sizeof(u9));
                    }
                }
                aim_4c_pair_gemm_nn(10 * (int32_t)n, (int32_t)n2c, (int32_t)ngl4,
                                    u_cur, basis->dense_cl_tilde, 0.0, w_cur);
                aim_4c_pair_complex *dsts[10] = {
                    mat_pot + 0u * n2, mat_pot + 1u * n2, mat_pot + 2u * n2,
                    mat_div,
                    mat_curl + 0u * n2, mat_curl + 1u * n2, mat_curl + 2u * n2,
                    mat_ret + 0u * n2, mat_ret + 1u * n2, mat_ret + 2u * n2
                };
                for (size_t f = 0u; f < 10u; ++f) {
                    const aim_4c_pair_complex *wf = (const aim_4c_pair_complex *)w_cur + f * n2;
                    aim_4c_pair_complex *dst = dsts[f];
                    for (size_t p = 0u; p < n; ++p) {
                        const aim_4c_pair_complex d0 = wf[p * n + p];
                        dst[p * n + p].re = d0.re + d0.re;
                        dst[p * n + p].im = d0.im - d0.im;
                        for (size_t q = p + 1u; q < n; ++q) {
                            const aim_4c_pair_complex a = wf[p * n + q];
                            const aim_4c_pair_complex b = wf[q * n + p];
                            const double re = a.re + b.re;
                            const double im = a.im - b.im;
                            dst[p * n + q].re = re;
                            dst[p * n + q].im = im;
                            dst[q * n + p].re = re;
                            dst[q * n + p].im = -im;
                        }
                    }
                }
            } else {
            const double *a_cur[10];
            const double *b_cur[10];
            double *c_cur[10];
            if (use_k_ls) {
                if (cur_small_gemm) {
                    aim_4c_pair_gemm_nn(10 * ngl_i, ncs_i, ngs_i, k_sl, basis->dense_cs_grp, 0.0, t_work);
                } else {
                    rc = aim_dgemm(0, 0, 10 * ngl_i, ncs_i, ngs_i, 1.0,
                                   k_sl, basis->dense_cs_grp, 0.0, t_work);
                    if (rc != AIM_OK) goto fail;
                    for (size_t p_idx = 0u; p_idx < 10u; ++p_idx) {
                        a_cur[p_idx] = t_work + p_idx * ngl * ncs;
                        b_cur[p_idx] = basis->dense_cl_grp;
                        c_cur[p_idx] = cur_full ? (m_cur_all + p_idx * 16u * n2) : (c_tmp + p_idx * ncs * ncl);
                    }
                    rc = aim_dgemm_batch(1, 0, ncs_i, ncl_i, ngl_i, 10, 1.0, a_cur, b_cur, 0.0, c_cur);
                    if (rc != AIM_OK) goto fail;
                }
            } else {
                if (cur_small_gemm) {
                    aim_4c_pair_gemm_nn(10 * ngs_i, ncl_i, ngl_i, k_sl, basis->dense_cl_grp, 0.0, t_work);
                } else {
                    rc = aim_dgemm(0, 0, 10 * ngs_i, ncl_i, ngl_i, 1.0,
                                   k_sl, basis->dense_cl_grp, 0.0, t_work);
                    if (rc != AIM_OK) goto fail;
                    for (size_t p_idx = 0u; p_idx < 10u; ++p_idx) {
                        a_cur[p_idx] = basis->dense_cs_grp;
                        b_cur[p_idx] = t_work + p_idx * ngs * ncl;
                        c_cur[p_idx] = cur_full ? (m_cur_all + p_idx * 16u * n2) : (c_tmp + p_idx * ncs * ncl);
                    }
                    rc = aim_dgemm_batch(1, 0, ncs_i, ncl_i, ngs_i, 10, 1.0, a_cur, b_cur, 0.0, c_cur);
                    if (rc != AIM_OK) goto fail;
                }
            }
            for (size_t p_idx = 0u; p_idx < 10u; ++p_idx) {
                const size_t k = p_idx + 1u;
                const double *m_cur = m_cur_all + p_idx * 16u * n2;
                if (cur_small_gemm) {
                    double *cp = cur_full ? m_work : c_tmp;
                    if (use_k_ls) {
                        aim_4c_pair_gemm_tn(ncs_i, ncl_i, ngl_i, t_work + p_idx * ngl * ncs,
                                            basis->dense_cl_grp, 0.0, cp);
                    } else {
                        aim_4c_pair_gemm_tn(ncs_i, ncl_i, ngs_i, basis->dense_cs_grp,
                                            t_work + p_idx * ngs * ncl, 0.0, cp);
                    }
                    if (!cur_full) {
                        double *m_cur_one = m_work;
                        memset(m_cur_one, 0, 16u * n2 * sizeof(double));
                        for (size_t ia = 0u; ia < ncs; ++ia) {
                            double *drow = m_cur_one + (size_t)ridx[ia] * n4;
                            const double *srow = cp + ia * ncl;
                            for (size_t ib = 0u; ib < ncl; ++ib)
                                drow[(size_t)cidx[ib]] = srow[ib];
                        }
                    }
                    m_cur = m_work;
                } else if (!cur_full) {
                    double *m_cur_one = m_work;
                    memset(m_cur_one, 0, 16u * n2 * sizeof(double));
                    const double *src = c_tmp + p_idx * ncs * ncl;
                    for (size_t ia = 0u; ia < ncs; ++ia) {
                        double *drow = m_cur_one + (size_t)ridx[ia] * n4;
                        const double *srow = src + ia * ncl;
                        for (size_t ib = 0u; ib < ncl; ++ib)
                            drow[(size_t)cidx[ib]] = srow[ib];
                    }
                    m_cur = m_cur_one;
                }
                int n_hpair = 0, hp_axis[2] = {0, 0}, hp_raxis[2] = {0, 0};
                if (k >= 5u) {
                    for (int axis = 0; axis < 3; ++axis) {
                        for (int r_axis = 0; r_axis < 3; ++r_axis) {
                            if (hess_idx[r_axis][axis] == (int32_t)k && n_hpair < 2) {
                                hp_axis[n_hpair] = axis;
                                hp_raxis[n_hpair] = r_axis;
                                ++n_hpair;
                            }
                        }
                    }
                }
                for (size_t p = 0u; p < n; ++p) {
                    const double *r0 = m_cur + (0u * n + p) * n4;
                    const double *r1 = m_cur + (1u * n + p) * n4;
                    const double *r2 = m_cur + (2u * n + p) * n4;
                    const double *r3 = m_cur + (3u * n + p) * n4;
                    if (k == 1u) {
                        for (size_t q = 0u; q < n; ++q) {
                            const double z00r = -(r0[0u * n + q] + r1[1u * n + q]);
                            const double z00i = -(r0[1u * n + q] - r1[0u * n + q]);
                            const double z01r = -(r0[2u * n + q] + r1[3u * n + q]);
                            const double z01i = -(r0[3u * n + q] - r1[2u * n + q]);
                            const double z10r = -(r2[0u * n + q] + r3[1u * n + q]);
                            const double z10i = -(r2[1u * n + q] - r3[0u * n + q]);
                            const double z11r = -(r2[2u * n + q] + r3[3u * n + q]);
                            const double z11i = -(r2[3u * n + q] - r3[2u * n + q]);
                            aim_4c_pair_add_sym_block(mat_pot + 0u * n2, n, p, q, z01r + z10r, z01i + z10i, 1.0);
                            aim_4c_pair_add_sym_block(mat_pot + 1u * n2, n, p, q, z01i - z10i, -z01r + z10r, 1.0);
                            aim_4c_pair_add_sym_block(mat_pot + 2u * n2, n, p, q, z00r - z11r, z00i - z11i, 1.0);
                        }
                    } else if (k == 2u) {
                        for (size_t q = 0u; q < n; ++q) {
                            const double z00r = -(r0[0u * n + q] + r1[1u * n + q]);
                            const double z00i = -(r0[1u * n + q] - r1[0u * n + q]);
                            const double z01r = -(r0[2u * n + q] + r1[3u * n + q]);
                            const double z01i = -(r0[3u * n + q] - r1[2u * n + q]);
                            const double z10r = -(r2[0u * n + q] + r3[1u * n + q]);
                            const double z10i = -(r2[1u * n + q] - r3[0u * n + q]);
                            const double z11r = -(r2[2u * n + q] + r3[3u * n + q]);
                            const double z11i = -(r2[3u * n + q] - r3[2u * n + q]);
                            aim_4c_pair_add_sym_block(mat_div, n, p, q, z01r + z10r, z01i + z10i, 1.0);
                            aim_4c_pair_add_sym_block(mat_curl + 2u * n2, n, p, q, z01i - z10i, -z01r + z10r, 1.0);
                            aim_4c_pair_add_sym_block(mat_curl + 1u * n2, n, p, q, z00r - z11r, z00i - z11i, -1.0);
                        }
                    } else if (k == 3u) {
                        for (size_t q = 0u; q < n; ++q) {
                            const double z00r = -(r0[0u * n + q] + r1[1u * n + q]);
                            const double z00i = -(r0[1u * n + q] - r1[0u * n + q]);
                            const double z01r = -(r0[2u * n + q] + r1[3u * n + q]);
                            const double z01i = -(r0[3u * n + q] - r1[2u * n + q]);
                            const double z10r = -(r2[0u * n + q] + r3[1u * n + q]);
                            const double z10i = -(r2[1u * n + q] - r3[0u * n + q]);
                            const double z11r = -(r2[2u * n + q] + r3[3u * n + q]);
                            const double z11i = -(r2[3u * n + q] - r3[2u * n + q]);
                            aim_4c_pair_add_sym_block(mat_curl + 2u * n2, n, p, q, z01r + z10r, z01i + z10i, -1.0);
                            aim_4c_pair_add_sym_block(mat_div, n, p, q, z01i - z10i, -z01r + z10r, 1.0);
                            aim_4c_pair_add_sym_block(mat_curl + 0u * n2, n, p, q, z00r - z11r, z00i - z11i, 1.0);
                        }
                    } else if (k == 4u) {
                        for (size_t q = 0u; q < n; ++q) {
                            const double z00r = -(r0[0u * n + q] + r1[1u * n + q]);
                            const double z00i = -(r0[1u * n + q] - r1[0u * n + q]);
                            const double z01r = -(r0[2u * n + q] + r1[3u * n + q]);
                            const double z01i = -(r0[3u * n + q] - r1[2u * n + q]);
                            const double z10r = -(r2[0u * n + q] + r3[1u * n + q]);
                            const double z10i = -(r2[1u * n + q] - r3[0u * n + q]);
                            const double z11r = -(r2[2u * n + q] + r3[3u * n + q]);
                            const double z11i = -(r2[3u * n + q] - r3[2u * n + q]);
                            aim_4c_pair_add_sym_block(mat_curl + 1u * n2, n, p, q, z01r + z10r, z01i + z10i, 1.0);
                            aim_4c_pair_add_sym_block(mat_curl + 0u * n2, n, p, q, z01i - z10i, -z01r + z10r, -1.0);
                            aim_4c_pair_add_sym_block(mat_div, n, p, q, z00r - z11r, z00i - z11i, 1.0);
                        }
                    } else {
                        for (size_t q = 0u; q < n; ++q) {
                            const double z00r = -(r0[0u * n + q] + r1[1u * n + q]);
                            const double z00i = -(r0[1u * n + q] - r1[0u * n + q]);
                            const double z01r = -(r0[2u * n + q] + r1[3u * n + q]);
                            const double z01i = -(r0[3u * n + q] - r1[2u * n + q]);
                            const double z10r = -(r2[0u * n + q] + r3[1u * n + q]);
                            const double z10i = -(r2[1u * n + q] - r3[0u * n + q]);
                            const double z11r = -(r2[2u * n + q] + r3[3u * n + q]);
                            const double z11i = -(r2[3u * n + q] - r3[2u * n + q]);
                            const double wr[3] = {z01r + z10r, z01i - z10i, z00r - z11r};
                            const double wi[3] = {z01i + z10i, -z01r + z10r, z00i - z11i};
                            for (int hi = 0; hi < n_hpair; ++hi) {
                                const int axis = hp_axis[hi];
                                const int r_axis = hp_raxis[hi];
                                aim_4c_pair_add_sym_block(
                                    mat_ret + (size_t)r_axis * n2, n, p, q, wr[axis], wi[axis], 1.0);
                            }
                        }
                    }
                }
            }
            }
        }
        if (prim_val != prim_val_stack) free(prim_val);
        if (!aim_all_finite((const double *)fields->values, 2u * count)) return AIM_ERR_RANGE;
        for (size_t field = 0; field < (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT; ++field) {
            const aim_4c_pair_complex *mat = fields->values + field * n2;
            for (size_t p = 0; p < n; ++p) {
                const aim_4c_pair_complex diag = mat[p * n + p];
                const double scale = fmax(1.0, fmax(fabs(diag.re), fabs(diag.im)));
                if (fabs(diag.im) > 256.0 * DBL_EPSILON * scale) return AIM_ERR_PARSE;
            }
        }
        fields->density = d;
        return AIM_OK;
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
    /* Contiguous double layout fitting inside 64 * n complex entries (128 * n doubles):
     * rw_chg[(comp * n + q) * 10 + (0..4 re, 5..9 im)]
     * rw_cur[(comp * n + q) * 22 + (0..10 re, 11..21 im)] */
    double *rw_chg = (double *)fields->row_work;
    double *rw_cur = rw_chg + 40u * n;
    for (int32_t mu = 0; mu < d->n_prims; ++mu) {
        const uint8_t mask_mu = basis->prim_comp_mask ? basis->prim_comp_mask[mu] : 3u;
        if (mask_mu == 0u) continue;
        memset(fields->row_work, 0, row_count * sizeof(*fields->row_work));
        int mu_chg_blk[2] = {0, 0};
        int mu_cur_blk[2] = {0, 0};
        const double pv_mu = prim_val[mu];
        for (int32_t nu = 0; nu < d->n_prims; ++nu) {
            const uint8_t mask_nu = basis->prim_comp_mask ? basis->prim_comp_mask[nu] : 3u;
            if (mask_nu == 0u) continue;
            const int chg_l = (mask_mu & 1u) && (mask_nu & 1u);
            const int chg_s = (mask_mu & 2u) && (mask_nu & 2u);
            const int cur_l = (mask_mu & 2u) && (mask_nu & 1u);
            const int cur_s = (mask_mu & 1u) && (mask_nu & 2u);
            const int pair_has_charge = chg_l || chg_s;
            const int pair_has_current = cur_l || cur_s;
            if (!pair_has_charge && !pair_has_current) continue;

            aim_4c_pair_kernel kernel = {0};
            const size_t pair = (size_t)mu * m + (size_t)nu;
            const aim_4c_pair_product *product = cache ? &cache->products[pair].product : NULL;
            const double prod_val = pv_mu * prim_val[nu];
            if (radial_cache) {
                aim_4c_pair_product direct_product;
                if (!product) {
                    rc = aim_4c_pair_product_build(&d->terms[mu], &d->terms[nu], e, &direct_product);
                    if (rc != AIM_OK) goto fail;
                    product = &direct_product;
                }
                const int32_t slot = fields->radial_slot_map[pair];
                if (slot >= 0 && (size_t)slot < fields->radial_pair_count) {
                    struct aim_4c_pair_radial_entry *entry = &fields->radial_pairs[slot];
                    const size_t radial_c_count = aim_4c_pair_radial_tuv_count(product->lpair + 1);
                    const size_t radial_r_count = aim_4c_pair_radial_tuv_count(product->lpair + 2);
                    const int radial_layout_ok = entry->layout_lpair == product->lpair &&
                        entry->radial_c_count == radial_c_count && entry->radial_r_count == radial_r_count &&
                        entry->value_offset <= fields->radial_value_count &&
                        radial_c_count <= fields->radial_value_count - entry->value_offset &&
                        radial_r_count <= fields->radial_value_count - entry->value_offset - radial_c_count;
                    if (radial_layout_ok && !entry->valid) {
                        double *radial_c = fields->radial_values + entry->value_offset;
                        double *radial_r = radial_c + radial_c_count;
                        double T = 0.0;
                        rc = aim_4c_pair_primitive_radial(product, xyz, radial_c, radial_r, &T);
                        if (rc == AIM_OK) {
                            aim_4c_pair_radial_signature_set(entry, product, T);
                            entry->valid = 1;
                            rc = aim_4c_pair_primitive_kernel_apply(
                                product, radial_c, radial_r, prod_val,
                                pair_has_charge, pair_has_current, &kernel);
                        }
                    } else if (radial_layout_ok && aim_4c_pair_radial_signature_matches(entry, product)) {
                        double *radial_c = fields->radial_values + entry->value_offset;
                        double *radial_r = radial_c + radial_c_count;
                        rc = aim_4c_pair_primitive_kernel_apply(
                            product, radial_c, radial_r, prod_val,
                            pair_has_charge, pair_has_current, &kernel);
                    } else {
                        rc = aim_4c_pair_primitive_kernel(
                            &d->terms[mu], &d->terms[nu], xyz, e, product, prod_val,
                            pair_has_charge, pair_has_current, &kernel);
                    }
                } else {
                    rc = aim_4c_pair_primitive_kernel(
                        &d->terms[mu], &d->terms[nu], xyz, e, product, prod_val,
                        pair_has_charge, pair_has_current, &kernel);
                }
            } else {
                rc = aim_4c_pair_primitive_kernel(
                    &d->terms[mu], &d->terms[nu], xyz, e, product, prod_val,
                    pair_has_charge, pair_has_current, &kernel);
            }
            if (rc != AIM_OK) goto fail;

            /* Stage 1: sparse vectorizable T_{mu,k,d,q} = sum_nu K_{mu,nu,k} C_{nu,d,q}. Runs
             * identically on direct and prepared bases to preserve bitwise matrix parity. */
            if (pair_has_charge) {
                const double k_chg[5] = {
                    kernel.product_at_point,
                    kernel.coulomb,
                    -kernel.coulomb_source_derivative[0],
                    -kernel.coulomb_source_derivative[1],
                    -kernel.coulomb_source_derivative[2]
                };
                if (chg_l) mu_chg_blk[0] = 1;
                if (chg_s) mu_chg_blk[1] = 1;
                const int32_t d_lo = chg_l ? 0 : 2;
                const int32_t d_hi = chg_s ? 4 : 2;
                for (int32_t comp = d_lo; comp < d_hi; ++comp) {
                    const size_t ch = (size_t)nu * 4u + (size_t)comp;
                    const size_t nz_beg = basis->chan_nz_off[ch];
                    const size_t nz_end = basis->chan_nz_off[ch + 1u];
                    double *comp_dst = rw_chg + (size_t)comp * n * 10u;
                    for (size_t idx = nz_beg; idx < nz_end; ++idx) {
                        const double cr = basis->chan_nz_re[idx];
                        const double ci = basis->chan_nz_im[idx];
                        double *dst = comp_dst + (size_t)basis->chan_nz_q[idx] * 10u;
                        for (size_t k = 0u; k < 5u; ++k) {
                            dst[k] += cr * k_chg[k];
                            dst[5u + k] += ci * k_chg[k];
                        }
                    }
                }
            }
            if (pair_has_current) {
                const double k_cur[11] = {
                    kernel.product_at_point,
                    kernel.coulomb,
                    kernel.coulomb_source_derivative[0],
                    kernel.coulomb_source_derivative[1],
                    kernel.coulomb_source_derivative[2],
                    0.5 * kernel.distance_source_hessian[0][0],
                    0.5 * kernel.distance_source_hessian[0][1],
                    0.5 * kernel.distance_source_hessian[0][2],
                    0.5 * kernel.distance_source_hessian[1][1],
                    0.5 * kernel.distance_source_hessian[1][2],
                    0.5 * kernel.distance_source_hessian[2][2]
                };
                if (cur_l) mu_cur_blk[0] = 1;
                if (cur_s) mu_cur_blk[1] = 1;
                const int32_t d_lo = cur_l ? 0 : 2;
                const int32_t d_hi = cur_s ? 4 : 2;
                for (int32_t comp = d_lo; comp < d_hi; ++comp) {
                    const size_t ch = (size_t)nu * 4u + (size_t)comp;
                    const size_t nz_beg = basis->chan_nz_off[ch];
                    const size_t nz_end = basis->chan_nz_off[ch + 1u];
                    double *comp_dst = rw_cur + (size_t)comp * n * 22u;
                    for (size_t idx = nz_beg; idx < nz_end; ++idx) {
                        const double cr = basis->chan_nz_re[idx];
                        const double ci = basis->chan_nz_im[idx];
                        double *dst = comp_dst + (size_t)basis->chan_nz_q[idx] * 22u;
                        for (size_t k = 0u; k < 11u; ++k) {
                            dst[k] += cr * k_cur[k];
                            dst[11u + k] += ci * k_cur[k];
                        }
                    }
                }
            }
        }

        /* Stage 2: sparse -conj(C_{mu,c,p}) (and alpha_axis) over upper triangle p <= q. */
        if (mu_chg_blk[0] || mu_chg_blk[1]) {
            for (int32_t comp = 0; comp < 4; ++comp) {
                if (!mu_chg_blk[comp < 2 ? 0 : 1]) continue;
                const size_t ch = (size_t)mu * 4u + (size_t)comp;
                const size_t nz_beg = basis->chan_nz_off[ch];
                const size_t nz_end = basis->chan_nz_off[ch + 1u];
                const double *comp_src = rw_chg + (size_t)comp * n * 10u;
                for (size_t idx = nz_beg; idx < nz_end; ++idx) {
                    const int32_t p = basis->chan_nz_q[idx];
                    const double lr = -basis->chan_nz_re[idx];
                    const double li = basis->chan_nz_im[idx];
                    const size_t prow = (size_t)p * n;
                    for (int32_t q = p; q < d->n_active_spinors; ++q) {
                        const double *src = comp_src + (size_t)q * 10u;
                        const size_t pq = prow + (size_t)q;
                        for (size_t k = 0u; k < 5u; ++k) {
                            aim_4c_pair_complex *vk = &fields->values[k * n2 + pq];
                            vk->re += lr * src[k] - li * src[5u + k];
                            vk->im += lr * src[5u + k] + li * src[k];
                        }
                    }
                }
            }
        }
        if (mu_cur_blk[0] || mu_cur_blk[1]) {
            for (int32_t comp = 0; comp < 4; ++comp) {
                if (!mu_cur_blk[comp < 2 ? 1 : 0]) continue;
                const size_t ch = (size_t)mu * 4u + (size_t)comp;
                const size_t nz_beg = basis->chan_nz_off[ch];
                const size_t nz_end = basis->chan_nz_off[ch + 1u];
                for (size_t idx = nz_beg; idx < nz_end; ++idx) {
                    const int32_t p = basis->chan_nz_q[idx];
                    const double lr = -basis->chan_nz_re[idx];
                    const double li = basis->chan_nz_im[idx];
                    const size_t prow = (size_t)p * n;
                    for (int32_t axis = 0; axis < 3; ++axis) {
                        const int32_t dcomp = alpha_row[axis][comp];
                        const double ar = (double)alpha_factor_re[axis][comp];
                        const double ai = (double)alpha_factor_im[axis][comp];
                        const double acr = lr * ar - li * ai;
                        const double aci = lr * ai + li * ar;
                        const double *comp_src = rw_cur + (size_t)dcomp * n * 22u;
                        const size_t f_src = ((size_t)AIM_4C_PAIR_TRANSITION_CURRENT_SOURCE_X + (size_t)axis) * n2 + prow;
                        const size_t f_pot = ((size_t)AIM_4C_PAIR_TRANSITION_CURRENT_POTENTIAL_X + (size_t)axis) * n2 + prow;
                        const size_t f_div = (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_DIVERGENCE * n2 + prow;
                        const size_t f_cx  = (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_CURL_X * n2 + prow;
                        const size_t f_cy  = ((size_t)AIM_4C_PAIR_TRANSITION_CURRENT_CURL_X + 1u) * n2 + prow;
                        const size_t f_cz  = ((size_t)AIM_4C_PAIR_TRANSITION_CURRENT_CURL_X + 2u) * n2 + prow;
                        const size_t f_r0  = (size_t)AIM_4C_PAIR_TRANSITION_RETARDATION_X * n2 + prow;
                        const size_t f_r1  = ((size_t)AIM_4C_PAIR_TRANSITION_RETARDATION_X + 1u) * n2 + prow;
                        const size_t f_r2  = ((size_t)AIM_4C_PAIR_TRANSITION_RETARDATION_X + 2u) * n2 + prow;
                        const size_t h0 = (size_t)hess_idx[0][axis];
                        const size_t h1 = (size_t)hess_idx[1][axis];
                        const size_t h2 = (size_t)hess_idx[2][axis];
                        for (int32_t q = p; q < d->n_active_spinors; ++q) {
                            const size_t qi = (size_t)q;
                            const double *src = comp_src + qi * 22u;
                            fields->values[f_src + qi].re += acr * src[0] - aci * src[11];
                            fields->values[f_src + qi].im += acr * src[11] + aci * src[0];
                            fields->values[f_pot + qi].re += acr * src[1] - aci * src[12];
                            fields->values[f_pot + qi].im += acr * src[12] + aci * src[1];
                            const double d0r = acr * src[2] - aci * src[13];
                            const double d0i = acr * src[13] + aci * src[2];
                            const double d1r = acr * src[3] - aci * src[14];
                            const double d1i = acr * src[14] + aci * src[3];
                            const double d2r = acr * src[4] - aci * src[15];
                            const double d2i = acr * src[15] + aci * src[4];
                            if (axis == 0) {
                                fields->values[f_div + qi].re += d0r;
                                fields->values[f_div + qi].im += d0i;
                                fields->values[f_cy + qi].re += d2r;
                                fields->values[f_cy + qi].im += d2i;
                                fields->values[f_cz + qi].re -= d1r;
                                fields->values[f_cz + qi].im -= d1i;
                            } else if (axis == 1) {
                                fields->values[f_div + qi].re += d1r;
                                fields->values[f_div + qi].im += d1i;
                                fields->values[f_cx + qi].re -= d2r;
                                fields->values[f_cx + qi].im -= d2i;
                                fields->values[f_cz + qi].re += d0r;
                                fields->values[f_cz + qi].im += d0i;
                            } else {
                                fields->values[f_div + qi].re += d2r;
                                fields->values[f_div + qi].im += d2i;
                                fields->values[f_cx + qi].re += d1r;
                                fields->values[f_cx + qi].im += d1i;
                                fields->values[f_cy + qi].re -= d0r;
                                fields->values[f_cy + qi].im -= d0i;
                            }
                            fields->values[f_r0 + qi].re += acr * src[h0] - aci * src[11u + h0];
                            fields->values[f_r0 + qi].im += acr * src[11u + h0] + aci * src[h0];
                            fields->values[f_r1 + qi].re += acr * src[h1] - aci * src[11u + h1];
                            fields->values[f_r1 + qi].im += acr * src[11u + h1] + aci * src[h1];
                            fields->values[f_r2 + qi].re += acr * src[h2] - aci * src[11u + h2];
                            fields->values[f_r2 + qi].im += acr * src[11u + h2] + aci * src[h2];
                        }
                    }
                }
            }
        }
    }
    if (prim_val != prim_val_stack) free(prim_val);
    rc = aim_4c_pair_mirror_and_check(fields->values, n);
    if (rc != AIM_OK) return rc;
    fields->density = d;
    return AIM_OK;

fail:
    if (prim_val != prim_val_stack) free(prim_val);
    return rc;
}

static int32_t aim_4c_pair_contract_fast(
    const aim_wfx_4c_density *d, const aim_4c_bie_engine *eng,
    const aim_4c_pair_complex *values, const aim_4c_pair_complex *tilde,
    const aim_4c_pair_complex *trace, size_t n,
    size_t fa, size_t fb, int32_t sub_fb, double *value_out)
{
    const size_t n2 = n * n;
    const aim_4c_pair_complex sum_left = trace[fa];
    const aim_4c_pair_complex sum_right = (sub_fb >= 0)
        ? aim_4c_pair_complex_sub(trace[fb], trace[(size_t)sub_fb])
        : trace[fb];
    const aim_4c_pair_complex *ta = tilde + fa * n2;
    const aim_4c_pair_complex *tb = tilde + fb * n2;
    const aim_4c_pair_complex *ts = (sub_fb >= 0) ? (tilde + (size_t)sub_fb * n2) : NULL;
    double ex_re = 0.0, ex_im = 0.0;
    if (ts) {
        for (size_t s = 0u; s < n; ++s) {
            const size_t srow = s * n;
            for (size_t q = 0u; q < n; ++q) {
                const aim_4c_pair_complex a = ta[srow + q];
                const size_t qs = q * n + s;
                const double br = tb[qs].re - ts[qs].re;
                const double bi = tb[qs].im - ts[qs].im;
                ex_re += a.re * br - a.im * bi;
                ex_im += a.re * bi + a.im * br;
            }
        }
    } else {
        for (size_t s = 0u; s < n; ++s) {
            const size_t srow = s * n;
            for (size_t q = 0u; q < n; ++q) {
                const aim_4c_pair_complex a = ta[srow + q];
                const aim_4c_pair_complex b = tb[q * n + s];
                ex_re += a.re * b.re - a.im * b.im;
                ex_im += a.re * b.im + a.im * b.re;
            }
        }
    }
    aim_4c_pair_complex cumulant = {0.0, 0.0}, corr_cumulant = {0.0, 0.0};
    if (eng->n_k2_nz > 0u) {
        const aim_4c_pair_complex *ma = values + fa * n2;
        const aim_4c_pair_complex *mb = values + fb * n2;
        const aim_4c_pair_complex *ms = (sub_fb >= 0) ? (values + (size_t)sub_fb * n2) : NULL;
        for (size_t nz = 0u; nz < eng->n_k2_nz; ++nz) {
            const aim_4c_k2_nz *knz = &eng->k2_nz[nz];
            const size_t p = (size_t)d->k2_act_spinors[knz->u];
            const size_t q = (size_t)d->k2_act_spinors[knz->v];
            const size_t r = (size_t)d->k2_act_spinors[knz->x];
            const size_t s = (size_t)d->k2_act_spinors[knz->y];
            const size_t rs = r * n + s;
            const aim_4c_pair_complex rv = ms
                ? aim_4c_pair_complex_sub(mb[rs], ms[rs])
                : mb[rs];
            const aim_4c_pair_complex kappa = {knz->lr, knz->li};
            aim_4c_pair_bilinear_kahan_add(
                aim_4c_pair_complex_mul(kappa, aim_4c_pair_complex_mul(ma[p * n + q], rv)),
                &cumulant, &corr_cumulant);
        }
    }
    const aim_4c_pair_complex exchange = {ex_re, ex_im};
    const aim_4c_pair_complex result = aim_4c_pair_complex_add(
        aim_4c_pair_complex_sub(aim_4c_pair_complex_mul(sum_left, sum_right), exchange), cumulant);
    if (!isfinite(result.re) || !isfinite(result.im)) return AIM_ERR_RANGE;
    const double tolerance = 512.0 * DBL_EPSILON * fmax(1.0, fabs(result.re));
    if (fabs(result.im) > tolerance) return AIM_ERR_PARSE;
    *value_out = result.re;
    return AIM_OK;
}

/* Apply the same signed C/G/R/B endpoint, field-volume, and optional Green-flux forms as the
 * bounded ordered-mode reference using pre-contracted T_f = D^T M_f tables. The Breit endpoint
 * and flux contract w = u - ell via sub_fb to avoid longitudinal cancellation. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_transition_field_contract_ext(
    const aim_4c_bie_engine *eng, const aim_4c_pair_transition_fields *fields,
    int need_flux, aim_4c_pair_field_result *out)
{
    if (!eng || !eng->d || !fields || !out) return AIM_ERR_ARG;
    const aim_wfx_4c_density *d = eng->d;
    if (fields->density != d || fields->n_spinors <= 0 || fields->n_spinors != d->n_active_spinors ||
        !fields->values || !fields->correction) return AIM_ERR_ARG;
    if (d->pair_unavailable || d->xc_tier == AIM_XC_UNAVAILABLE) return AIM_ERR_UNSUPPORTED;
    if (d->n_active_spinors <= 0 || !isfinite(d->electron_count) || d->electron_count < 0.0 ||
        !eng->d_dense_re || !eng->d_dense_im) return AIM_ERR_RANGE;
    if ((d->has_active_2rdm && d->xc_tier != AIM_XC_EXACT_2RDM) ||
        (!d->has_active_2rdm && d->xc_tier != AIM_XC_NONE && d->xc_tier != AIM_XC_HF_EXCHANGE))
        return AIM_ERR_UNSUPPORTED;
    if (!d->has_active_2rdm && d->xc_tier == AIM_XC_NONE && d->electron_count > 1.0 + 1e-12)
        return AIM_ERR_UNSUPPORTED;

    const size_t n = (size_t)fields->n_spinors;
    if (n > SIZE_MAX / n) return AIM_ERR_RANGE;
    const size_t n2 = n * n;
    if (n2 > SIZE_MAX / (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT ||
        n2 * (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT > SIZE_MAX / sizeof(aim_4c_pair_complex))
        return AIM_ERR_RANGE;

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
        for (size_t nz = 0u; nz < eng->n_k2_nz; ++nz) {
            const aim_4c_k2_nz *knz = &eng->k2_nz[nz];
            if ((size_t)knz->u >= (size_t)d->n_k2_act || (size_t)knz->v >= (size_t)d->n_k2_act ||
                (size_t)knz->x >= (size_t)d->n_k2_act || (size_t)knz->y >= (size_t)d->n_k2_act ||
                !isfinite(knz->lr) || !isfinite(knz->li)) return AIM_ERR_PARSE;
        }
    } else if (d->n_k2_act != 0 || d->k2_act_spinors != NULL || d->k2_cum_re != NULL ||
               d->k2_cum_im != NULL || eng->n_k2_act != 0 || eng->n_k2_nz != 0u || eng->k2_nz != NULL) {
        return AIM_ERR_PARSE;
    }

    int d_is_identity = 1;
    if (eng->d_checked) {
        d_is_identity = (int)eng->d_is_identity;
    } else {
        for (size_t p = 0u; p < n; ++p) {
            for (size_t q = 0u; q < n; ++q) {
                const size_t pq = p * n + q;
                const size_t qp = q * n + p;
                const double dr = eng->d_dense_re[pq];
                const double di = eng->d_dense_im[pq];
                const double tr = eng->d_dense_re[qp];
                const double ti = eng->d_dense_im[qp];
                if (!isfinite(dr) || !isfinite(di) || !isfinite(tr) || !isfinite(ti)) return AIM_ERR_RANGE;
                if (dr != (p == q ? 1.0 : 0.0) || di != 0.0) d_is_identity = 0;
                const double scale = fmax(1.0, fmax(fmax(fabs(dr), fabs(di)), fmax(fabs(tr), fabs(ti))));
                if (fabs(dr - tr) > 128.0 * DBL_EPSILON * scale ||
                    fabs(di + ti) > 128.0 * DBL_EPSILON * scale) return AIM_ERR_PARSE;
            }
        }
    }
    const size_t total_entries = (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT * n2;
    if (!aim_all_finite((const double *)fields->values, 2u * total_entries)) return AIM_ERR_RANGE;

    if (d->fixed_number_zero_pair || (!d->has_active_2rdm && d->xc_tier == AIM_XC_NONE &&
                                     fabs(d->electron_count - 1.0) <= 1e-12)) {
        memset(out, 0, sizeof(*out));
        return AIM_OK;
    }

    /* Precompute tilde[f][s, q] = sum_p D[p, s] M_f[p, q] once across all 18 channels. */
    const aim_4c_pair_complex *tilde;
    if (d_is_identity) {
        tilde = fields->values;
    } else {
        aim_4c_pair_complex *tilde_mut = fields->correction;
        memset(tilde_mut, 0, total_entries * sizeof(*tilde_mut));
        for (size_t p = 0u; p < n; ++p) {
            const size_t prow = p * n;
            for (size_t s = 0u; s < n; ++s) {
                const size_t ps = prow + s;
                const double dr = eng->d_dense_re[ps];
                const double di = eng->d_dense_im[ps];
                if (dr == 0.0 && di == 0.0) continue;
                const size_t srow = s * n;
                for (size_t f = 0u; f < (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT; ++f) {
                    const aim_4c_pair_complex *mf = fields->values + f * n2 + prow;
                    aim_4c_pair_complex *tf = tilde_mut + f * n2 + srow;
                    for (size_t q = 0u; q < n; ++q) {
                        tf[q].re += dr * mf[q].re - di * mf[q].im;
                        tf[q].im += dr * mf[q].im + di * mf[q].re;
                    }
                }
            }
        }
        tilde = tilde_mut;
    }
    aim_4c_pair_complex trace[AIM_4C_PAIR_TRANSITION_FIELD_COUNT];
    for (size_t f = 0u; f < (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT; ++f) {
        const aim_4c_pair_complex *tf = tilde + f * n2;
        double tr = 0.0, ti = 0.0;
        for (size_t s = 0u; s < n; ++s) {
            tr += tf[s * n + s].re;
            ti += tf[s * n + s].im;
        }
        trace[f].re = tr;
        trace[f].im = ti;
    }

    const aim_4c_pair_complex *vals = fields->values;
    double totals[4][5] = {{0.0}};
    double corrections[4][5] = {{0.0}};
    double value = 0.0;
    int32_t rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n,
        AIM_4C_PAIR_TRANSITION_CHARGE_SOURCE, AIM_4C_PAIR_TRANSITION_CHARGE_POTENTIAL, -1, &value);
    if (rc != AIM_OK) goto contract_done;
    aim_4c_pair_mode_kahan_add(0.5 * value, &totals[0][0], &corrections[0][0]);
    for (int32_t axis = 0; axis < 3; ++axis) {
        const size_t e_f = (size_t)AIM_4C_PAIR_TRANSITION_ELECTRIC_X + (size_t)axis;
        rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, e_f, e_f, -1, &value);
        if (rc != AIM_OK) goto contract_done;
        aim_4c_pair_mode_kahan_add(value / (8.0 * AIM_PI), &totals[0][1], &corrections[0][1]);
        if (need_flux) {
            rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n,
                AIM_4C_PAIR_TRANSITION_CHARGE_POTENTIAL, e_f, -1, &value);
            if (rc != AIM_OK) goto contract_done;
            aim_4c_pair_mode_kahan_add(value, &totals[0][2 + axis], &corrections[0][2 + axis]);
        }
    }

    double sum_gu = 0.0, corr_gu = 0.0;
    double sum_bb = 0.0, corr_bb = 0.0;
    double sum_sell = 0.0, corr_sell = 0.0;
    double sum_w = 0.0, corr_w = 0.0;
    for (int32_t axis = 0; axis < 3; ++axis) {
        const size_t s_f = (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_SOURCE_X + (size_t)axis;
        const size_t u_f = (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_POTENTIAL_X + (size_t)axis;
        const size_t c_f = (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_CURL_X + (size_t)axis;
        const size_t r_f = (size_t)AIM_4C_PAIR_TRANSITION_RETARDATION_X + (size_t)axis;
        rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, s_f, u_f, -1, &value);
        if (rc != AIM_OK) goto contract_done;
        aim_4c_pair_mode_kahan_add(value, &sum_gu, &corr_gu);
        rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, c_f, c_f, -1, &value);
        if (rc != AIM_OK) goto contract_done;
        aim_4c_pair_mode_kahan_add(value, &sum_bb, &corr_bb);
        rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, s_f, r_f, -1, &value);
        if (rc != AIM_OK) goto contract_done;
        aim_4c_pair_mode_kahan_add(value, &sum_sell, &corr_sell);
        rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, s_f, u_f, (int32_t)r_f, &value);
        if (rc != AIM_OK) goto contract_done;
        aim_4c_pair_mode_kahan_add(value, &sum_w, &corr_w);
    }
    rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n,
        AIM_4C_PAIR_TRANSITION_CURRENT_DIVERGENCE, AIM_4C_PAIR_TRANSITION_CURRENT_DIVERGENCE, -1, &value);
    if (rc != AIM_OK) goto contract_done;
    const double div2 = value;
    aim_4c_pair_mode_kahan_add(-0.5 * sum_gu, &totals[1][0], &corrections[1][0]);
    aim_4c_pair_mode_kahan_add(-(sum_bb + div2) / (8.0 * AIM_PI), &totals[1][1], &corrections[1][1]);
    aim_4c_pair_mode_kahan_add(0.5 * sum_sell, &totals[2][0], &corrections[2][0]);
    aim_4c_pair_mode_kahan_add(div2 / (8.0 * AIM_PI), &totals[2][1], &corrections[2][1]);
    aim_4c_pair_mode_kahan_add(-0.5 * sum_w, &totals[3][0], &corrections[3][0]);
    aim_4c_pair_mode_kahan_add(-sum_bb / (8.0 * AIM_PI), &totals[3][1], &corrections[3][1]);

    if (need_flux) {
        const size_t div_f = (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_DIVERGENCE;
        for (int32_t axis = 0; axis < 3; ++axis) {
            const int32_t y = (axis + 1) % 3;
            const int32_t z = (axis + 2) % 3;
            const size_t u_x = (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_POTENTIAL_X + (size_t)axis;
            const size_t u_y = (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_POTENTIAL_X + (size_t)y;
            const size_t u_z = (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_POTENTIAL_X + (size_t)z;
            const size_t r_x = (size_t)AIM_4C_PAIR_TRANSITION_RETARDATION_X + (size_t)axis;
            const size_t r_y = (size_t)AIM_4C_PAIR_TRANSITION_RETARDATION_X + (size_t)y;
            const size_t r_z = (size_t)AIM_4C_PAIR_TRANSITION_RETARDATION_X + (size_t)z;
            const size_t c_y = (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_CURL_X + (size_t)y;
            const size_t c_z = (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_CURL_X + (size_t)z;
            double g_cross_a = 0.0, g_cross_b = 0.0;
            rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, c_z, u_y, -1, &g_cross_a);
            if (rc != AIM_OK) goto contract_done;
            rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, c_y, u_z, -1, &g_cross_b);
            if (rc != AIM_OK) goto contract_done;
            rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, div_f, u_x, -1, &value);
            if (rc != AIM_OK) goto contract_done;
            aim_4c_pair_mode_kahan_add(value + g_cross_a - g_cross_b,
                                      &totals[1][2 + axis], &corrections[1][2 + axis]);

            double r_cross_a = 0.0, r_cross_b = 0.0;
            rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, c_z, r_y, -1, &r_cross_a);
            if (rc != AIM_OK) goto contract_done;
            rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, c_y, r_z, -1, &r_cross_b);
            if (rc != AIM_OK) goto contract_done;
            rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, div_f, r_x, -1, &value);
            if (rc != AIM_OK) goto contract_done;
            aim_4c_pair_mode_kahan_add(-value - r_cross_a + r_cross_b,
                                      &totals[2][2 + axis], &corrections[2][2 + axis]);

            double b_cross_a = 0.0, b_cross_b = 0.0;
            rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, c_z, u_y, (int32_t)r_y, &b_cross_a);
            if (rc != AIM_OK) goto contract_done;
            rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, c_y, u_z, (int32_t)r_z, &b_cross_b);
            if (rc != AIM_OK) goto contract_done;
            rc = aim_4c_pair_contract_fast(d, eng, vals, tilde, trace, n, div_f, u_x, (int32_t)r_x, &value);
            if (rc != AIM_OK) goto contract_done;
            aim_4c_pair_mode_kahan_add(value + b_cross_a - b_cross_b,
                                      &totals[3][2 + axis], &corrections[3][2 + axis]);
        }
    }

    for (int32_t channel = 0; channel < 4; ++channel) {
        for (int32_t component = 0; component < 5; ++component) {
            if (!isfinite(totals[channel][component])) {
                rc = AIM_ERR_RANGE;
                goto contract_done;
            }
        }
    }
    aim_4c_pair_field_result result;
    memset(&result, 0, sizeof(result));
    result.coulomb.endpoint = totals[0][0];
    result.coulomb.volume = totals[0][1];
    result.gaunt.endpoint = totals[1][0];
    result.gaunt.volume = totals[1][1];
    result.retardation.endpoint = totals[2][0];
    result.retardation.volume = totals[2][1];
    result.breit.endpoint = totals[3][0];
    result.breit.volume = totals[3][1];
    for (int32_t axis = 0; axis < 3; ++axis) {
        result.coulomb.flux[axis] = totals[0][2 + axis];
        result.gaunt.flux[axis] = totals[1][2 + axis];
        result.retardation.flux[axis] = totals[2][2 + axis];
        result.breit.flux[axis] = totals[3][2 + axis];
    }
    *out = result;
    rc = AIM_OK;

contract_done:
    if (!d_is_identity)
        memset(fields->correction, 0, total_entries * sizeof(*fields->correction));
    return rc;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_4c_pair_transition_field_contract(
    const aim_4c_bie_engine *eng, const aim_4c_pair_transition_fields *fields,
    aim_4c_pair_field_result *out)
{
    return aim_4c_pair_transition_field_contract_ext(eng, fields, 1, out);
}
