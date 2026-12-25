/*
 * aim_sym_det_action.c -- factored matrix-free induced action of a real orbital operation on CI determinants
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_sym_det_action.h"

#include <stdio.h>
#include <stdint.h>

typedef struct aim_sym_det_givens {
    int32_t p;
    int32_t q;
    double c;
    double s;
} aim_sym_det_givens;

typedef struct aim_sym_det_givens_cache {
    int32_t spin;
    int32_t n_pairs;
    int32_t *i_idx;
    int32_t *j_idx;
    double *phase;
} aim_sym_det_givens_cache;

struct aim_sym_det_action_plan {
    int32_t n_orb;
    int32_t n_det;
    int32_t n_givens;
    size_t hash_cap;
    double tol;
    aim_sym_det_givens *givens; /* elimination order; U = H_0^T ... H_(n-1)^T D */
    double *diag;               /* final QR diagonal, each entry exactly +1 or -1 */
    double *det_phase;          /* precomputed determinant sign from diag [n_det] */
    aim_sym_det_givens_cache *pair_cache; /* [2 * n_givens]: [2*f + spin] */
    uint32_t *det_a;
    uint32_t *det_b;
    uint64_t *hash_key;
    int32_t *hash_value;        /* -1 in a free slot, otherwise the caller's determinant index */
};

static uint32_t aim_sym_det_popcount(uint32_t x)
{
    uint32_t n = 0;
    while (x != 0u) {
        x &= x - 1u;
        ++n;
    }
    return n;
}

static uint64_t aim_sym_det_hash(uint64_t x)
{
    x ^= x >> 30;
    x *= UINT64_C(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x *= UINT64_C(0x94d049bb133111eb);
    x ^= x >> 31;
    return x;
}

static uint64_t aim_sym_det_key(uint32_t det_a, uint32_t det_b)
{
    return ((uint64_t)det_a << 32) | (uint64_t)det_b;
}

static int32_t aim_sym_det_lookup(const aim_sym_det_action_plan *plan, uint32_t det_a, uint32_t det_b)
{
    const uint64_t key = aim_sym_det_key(det_a, det_b);
    const size_t mask = plan->hash_cap - 1u;
    size_t slot = (size_t)(aim_sym_det_hash(key) & (uint64_t)mask);
    while (plan->hash_value[slot] >= 0) {
        if (plan->hash_key[slot] == key) return plan->hash_value[slot];
        slot = (slot + 1u) & mask;
    }
    return -1;
}

static int32_t aim_sym_det_hash_insert(aim_sym_det_action_plan *plan, uint32_t det_a, uint32_t det_b, int32_t index)
{
    const uint64_t key = aim_sym_det_key(det_a, det_b);
    const size_t mask = plan->hash_cap - 1u;
    size_t slot = (size_t)(aim_sym_det_hash(key) & (uint64_t)mask);
    while (plan->hash_value[slot] >= 0) {
        if (plan->hash_key[slot] == key) return AIM_ERR_PARSE;
        slot = (slot + 1u) & mask;
    }
    plan->hash_key[slot] = key;
    plan->hash_value[slot] = index;
    return AIM_OK;
}

static int32_t aim_sym_det_make_hash(aim_sym_det_action_plan *plan)
{
    size_t cap = 1u;
    if ((size_t)plan->n_det > SIZE_MAX / 2u) return AIM_ERR_RANGE;
    const size_t needed = (size_t)plan->n_det * 2u;
    while (cap < needed) {
        if (cap > SIZE_MAX / 2u) return AIM_ERR_RANGE;
        cap <<= 1;
    }
    if (cap > SIZE_MAX / sizeof(uint64_t) || cap > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    plan->hash_key = (uint64_t *)malloc(cap * sizeof(uint64_t));
    plan->hash_value = (int32_t *)malloc(cap * sizeof(int32_t));
    if (!plan->hash_key || !plan->hash_value) return AIM_ERR_NOMEM;
    plan->hash_cap = cap;
    for (size_t k = 0; k < cap; ++k) plan->hash_value[k] = -1;
    for (int32_t i = 0; i < plan->n_det; ++i) {
        int32_t rc = aim_sym_det_hash_insert(plan, plan->det_a[i], plan->det_b[i], i);
        if (rc != AIM_OK) return rc;
    }
    return AIM_OK;
}

static uint32_t aim_sym_det_valid_mask(int32_t n_orb)
{
    return (n_orb == 32) ? UINT32_MAX : ((UINT32_C(1) << (uint32_t)n_orb) - UINT32_C(1));
}

static int32_t aim_sym_det_validate_inputs(
    int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const int32_t *orb_space, const double *U, double tol, char *reason, size_t reason_cap)
{
    if (n_orb < 1 || n_det < 1 || !det_a || !det_b || !U || !isfinite(tol) || tol <= 0.0 || tol > 1e-6) {
        return AIM_ERR_ARG;
    }
    if (n_orb > 32) return AIM_ERR_RANGE;
    if ((size_t)n_det > SIZE_MAX / sizeof(uint32_t)) return AIM_ERR_RANGE;

    const uint32_t valid = aim_sym_det_valid_mask(n_orb);
    for (int32_t i = 0; i < n_det; ++i) {
        if ((det_a[i] & ~valid) != 0u || (det_b[i] & ~valid) != 0u) return AIM_ERR_RANGE;
    }

    for (int32_t r = 0; r < n_orb; ++r) {
        for (int32_t c = 0; c < n_orb; ++c) {
            const double x = U[(size_t)r * (size_t)n_orb + (size_t)c];
            if (!isfinite(x)) return AIM_ERR_ARG;
            if (orb_space && orb_space[r] != orb_space[c] && fabs(x) > tol) {
                if (reason && reason_cap) snprintf(reason, reason_cap,
                    "cross-space U[%d,%d]=%.3e exceeds %.3e", (int)r, (int)c, x, tol);
                return AIM_ERR_UNSUPPORTED;
            }
        }
    }

    for (int32_t r = 0; r < n_orb; ++r) {
        for (int32_t c = 0; c < n_orb; ++c) {
            double dot_col = 0.0;
            double dot_row = 0.0;
            for (int32_t k = 0; k < n_orb; ++k) {
                dot_col += U[(size_t)k * (size_t)n_orb + (size_t)r] *
                           U[(size_t)k * (size_t)n_orb + (size_t)c];
                dot_row += U[(size_t)r * (size_t)n_orb + (size_t)k] *
                           U[(size_t)c * (size_t)n_orb + (size_t)k];
            }
            const double want = (r == c) ? 1.0 : 0.0;
            if (!isfinite(dot_col) || !isfinite(dot_row) || fabs(dot_col - want) > tol || fabs(dot_row - want) > tol) {
                if (reason && reason_cap) snprintf(reason, reason_cap,
                    "U orthogonality [%d,%d] row %.3e col %.3e tol %.3e",
                    (int)r, (int)c, dot_row - want, dot_col - want, tol);
                return AIM_ERR_UNSUPPORTED;
            }
        }
    }
    return AIM_OK;
}

static int32_t aim_sym_det_factorize(
    aim_sym_det_action_plan *plan, const int32_t *orb_space, const double *U,
    char *reason, size_t reason_cap)
{
    const int32_t n = plan->n_orb;
    const size_t nn = (size_t)n * (size_t)n;
    double *work = (double *)malloc(nn * sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    memcpy(work, U, nn * sizeof(double));

    const size_t cap = ((size_t)n * (size_t)(n - 1)) / 2u;
    if (cap > 0u) {
        if (cap > SIZE_MAX / sizeof(aim_sym_det_givens)) { free(work); return AIM_ERR_RANGE; }
        plan->givens = (aim_sym_det_givens *)malloc(cap * sizeof(aim_sym_det_givens));
        if (!plan->givens) { free(work); return AIM_ERR_NOMEM; }
    }

    for (int32_t col = 0; col < n; ++col) {
        for (int32_t row = n - 1; row > col; --row) {
            if (orb_space && orb_space[row] != orb_space[col]) continue;
            const double x = work[(size_t)col * (size_t)n + (size_t)col];
            const double y = work[(size_t)row * (size_t)n + (size_t)col];
            if (fabs(y) <= plan->tol) continue;
            const double r = hypot(x, y);
            if (!isfinite(r) || r <= DBL_MIN) {
                if (reason && reason_cap) snprintf(reason, reason_cap,
                    "Givens pivot (%d,%d) x %.3e y %.3e", (int)col, (int)row, x, y);
                free(work);
                return AIM_ERR_UNSUPPORTED;
            }
            const double c = x / r;
            const double s = y / r;
            aim_sym_det_givens *g = &plan->givens[plan->n_givens++];
            g->p = col;
            g->q = row;
            g->c = c;
            g->s = s;
            for (int32_t k = 0; k < n; ++k) {
                const size_t a = (size_t)col * (size_t)n + (size_t)k;
                const size_t b = (size_t)row * (size_t)n + (size_t)k;
                const double v0 = work[a];
                const double v1 = work[b];
                work[a] = c * v0 + s * v1;
                work[b] = -s * v0 + c * v1;
            }
        }
    }

    const double residual_limit = plan->tol * (double)(n + 2);
    for (int32_t r = 0; r < n; ++r) {
        for (int32_t c = 0; c < n; ++c) {
            if (r != c && fabs(work[(size_t)r * (size_t)n + (size_t)c]) > residual_limit) {
                if (reason && reason_cap) snprintf(reason, reason_cap,
                    "QR residual [%d,%d]=%.3e exceeds %.3e", (int)r, (int)c,
                    work[(size_t)r * (size_t)n + (size_t)c], residual_limit);
                free(work);
                return AIM_ERR_UNSUPPORTED;
            }
        }
    }

    plan->diag = (double *)malloc((size_t)n * sizeof(double));
    if (!plan->diag) { free(work); return AIM_ERR_NOMEM; }
    for (int32_t p = 0; p < n; ++p) {
        const double d = work[(size_t)p * (size_t)n + (size_t)p];
        if (!isfinite(d) || fabs(fabs(d) - 1.0) > residual_limit) {
            if (reason && reason_cap) snprintf(reason, reason_cap,
                "QR diagonal %d %.3e exceeds %.3e", (int)p, d, residual_limit);
            free(work);
            return AIM_ERR_UNSUPPORTED;
        }
        plan->diag[p] = (d < 0.0) ? -1.0 : 1.0;
    }
    free(work);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_det_action_check_pair(
    const aim_sym_det_action_plan *plan, int32_t p, int32_t q)
{
    if (!plan || p < 0 || p >= q || q >= plan->n_orb) return AIM_ERR_ARG;
    const uint32_t bp = UINT32_C(1) << (uint32_t)p;
    const uint32_t bq = UINT32_C(1) << (uint32_t)q;
    for (int32_t i = 0; i < plan->n_det; ++i) {
        const uint32_t a = plan->det_a[i], b = plan->det_b[i];
        if (((a & bp) != 0u) != ((a & bq) != 0u) &&
            aim_sym_det_lookup(plan, a ^ bp ^ bq, b) < 0) return AIM_ERR_UNSUPPORTED;
        if (((b & bp) != 0u) != ((b & bq) != 0u) &&
            aim_sym_det_lookup(plan, a, b ^ bp ^ bq) < 0) return AIM_ERR_UNSUPPORTED;
    }
    return AIM_OK;
}

static int32_t aim_sym_det_validate_partners(
    const aim_sym_det_action_plan *plan, char *reason, size_t reason_cap)
{
    for (int32_t f = 0; f < plan->n_givens; ++f) {
        const aim_sym_det_givens *g = &plan->givens[f];
        int32_t rc = aim_sym_det_action_check_pair(plan, g->p, g->q);
        if (rc != AIM_OK) {
            if (reason && reason_cap) snprintf(reason, reason_cap,
                "determinant missing Givens partner (%d,%d)", (int)g->p, (int)g->q);
            return rc;
        }
    }
    return AIM_OK;
}

static uint32_t aim_sym_det_between_mask(int32_t p, int32_t q)
{
    if (q <= p + 1) return 0u;
    const uint32_t high = (UINT32_C(1) << (uint32_t)q) - UINT32_C(1);
    const uint32_t low = (UINT32_C(1) << (uint32_t)(p + 1)) - UINT32_C(1);
    return high & ~low;
}

static int32_t aim_sym_det_build_caches(aim_sym_det_action_plan *plan)
{
    const size_t n_det = (size_t)plan->n_det;
    if (n_det > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    plan->det_phase = (double *)malloc(n_det * sizeof(double));
    if (!plan->det_phase) return AIM_ERR_NOMEM;
    for (int32_t i = 0; i < plan->n_det; ++i) {
        double phase = 1.0;
        uint32_t a = plan->det_a[i];
        uint32_t b = plan->det_b[i];
        while (a != 0u) {
            const uint32_t bit = a & (uint32_t)(0u - a);
            const int32_t p = (int32_t)aim_sym_det_popcount(bit - 1u);
            phase *= plan->diag[p];
            a &= a - 1u;
        }
        while (b != 0u) {
            const uint32_t bit = b & (uint32_t)(0u - b);
            const int32_t p = (int32_t)aim_sym_det_popcount(bit - 1u);
            phase *= plan->diag[p];
            b &= b - 1u;
        }
        plan->det_phase[i] = phase;
    }
    if (plan->n_givens <= 0) return AIM_OK;
    if ((size_t)plan->n_givens > SIZE_MAX / 2u / sizeof(aim_sym_det_givens_cache)) return AIM_ERR_RANGE;
    plan->pair_cache = (aim_sym_det_givens_cache *)calloc(2u * (size_t)plan->n_givens, sizeof(*plan->pair_cache));
    if (!plan->pair_cache) return AIM_ERR_NOMEM;
    for (int32_t f = 0; f < plan->n_givens; ++f) {
        const aim_sym_det_givens *g = &plan->givens[f];
        const uint32_t bp = UINT32_C(1) << (uint32_t)g->p;
        const uint32_t bq = UINT32_C(1) << (uint32_t)g->q;
        const uint32_t between = aim_sym_det_between_mask(g->p, g->q);
        for (int32_t spin = 0; spin < 2; ++spin) {
            aim_sym_det_givens_cache *pc = &plan->pair_cache[(size_t)f * 2u + (size_t)spin];
            pc->spin = spin;
            int32_t count = 0;
            for (int32_t i = 0; i < plan->n_det; ++i) {
                const uint32_t occ = (spin == 0) ? plan->det_a[i] : plan->det_b[i];
                if ((occ & bp) != 0u && (occ & bq) == 0u) ++count;
            }
            pc->n_pairs = count;
            if (count == 0) continue;
            pc->i_idx = (int32_t *)malloc((size_t)count * sizeof(int32_t));
            pc->j_idx = (int32_t *)malloc((size_t)count * sizeof(int32_t));
            pc->phase = (double *)malloc((size_t)count * sizeof(double));
            if (!pc->i_idx || !pc->j_idx || !pc->phase) return AIM_ERR_NOMEM;
            int32_t k = 0;
            for (int32_t i = 0; i < plan->n_det; ++i) {
                const uint32_t a = plan->det_a[i];
                const uint32_t b = plan->det_b[i];
                const uint32_t occ = (spin == 0) ? a : b;
                if ((occ & bp) != 0u && (occ & bq) == 0u) {
                    const int32_t j = (spin == 0) ? aim_sym_det_lookup(plan, a ^ bp ^ bq, b)
                                                  : aim_sym_det_lookup(plan, a, b ^ bp ^ bq);
                    if (j < 0) return AIM_ERR_UNSUPPORTED;
                    pc->i_idx[k] = i;
                    pc->j_idx[k] = j;
                    pc->phase[k] = (aim_sym_det_popcount(occ & between) & 1u) ? -1.0 : 1.0;
                    ++k;
                }
            }
        }
    }
    return AIM_OK;
}

static int32_t aim_sym_det_action_plan_create_impl(
    int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const int32_t *orb_space, const double *U, double tol, aim_sym_det_action_plan **plan_out,
    char *reason_out, size_t reason_cap)
{
    if (!plan_out) return AIM_ERR_ARG;
    *plan_out = NULL;
    if (reason_out && reason_cap) reason_out[0] = '\0';
    int32_t rc = aim_sym_det_validate_inputs(n_orb, n_det, det_a, det_b, orb_space, U, tol,
        reason_out, reason_cap);
    if (rc != AIM_OK) return rc;

    aim_sym_det_action_plan *plan = (aim_sym_det_action_plan *)calloc(1u, sizeof(*plan));
    if (!plan) return AIM_ERR_NOMEM;
    plan->n_orb = n_orb;
    plan->n_det = n_det;
    plan->tol = tol;
    plan->det_a = (uint32_t *)malloc((size_t)n_det * sizeof(uint32_t));
    plan->det_b = (uint32_t *)malloc((size_t)n_det * sizeof(uint32_t));
    if (!plan->det_a || !plan->det_b) {
        aim_sym_det_action_plan_destroy(plan);
        return AIM_ERR_NOMEM;
    }
    memcpy(plan->det_a, det_a, (size_t)n_det * sizeof(uint32_t));
    memcpy(plan->det_b, det_b, (size_t)n_det * sizeof(uint32_t));

    rc = aim_sym_det_make_hash(plan);
    if (rc == AIM_OK) rc = aim_sym_det_factorize(plan, orb_space, U, reason_out, reason_cap);
    if (rc == AIM_OK) rc = aim_sym_det_validate_partners(plan, reason_out, reason_cap);
    if (rc == AIM_OK) rc = aim_sym_det_build_caches(plan);
    if (rc != AIM_OK) {
        aim_sym_det_action_plan_destroy(plan);
        return rc;
    }
    *plan_out = plan;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_det_action_plan_create(
    int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const int32_t *orb_space, const double *U, double tol, aim_sym_det_action_plan **plan_out)
{
    return aim_sym_det_action_plan_create_impl(n_orb, n_det, det_a, det_b,
        orb_space, U, tol, plan_out, NULL, 0u);
}

AIM_INTERNAL int32_t aim_sym_det_action_plan_create_diagnostic(
    int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const int32_t *orb_space, const double *U, double tol, aim_sym_det_action_plan **plan_out,
    char *reason_out, size_t reason_cap)
{
    if (!reason_out || reason_cap == 0u) return AIM_ERR_ARG;
    return aim_sym_det_action_plan_create_impl(n_orb, n_det, det_a, det_b,
        orb_space, U, tol, plan_out, reason_out, reason_cap);
}

AIM_INTERNAL int32_t aim_sym_det_action_circular_pair(
    const aim_sym_det_action_plan *plan, int32_t p, int32_t q, int32_t inverse,
    int32_t n_vec, double *re, double *im)
{
    if (!plan || !re || !im || p < 0 || p >= q || q >= plan->n_orb ||
        n_vec <= 0 || (inverse != 0 && inverse != 1)) return AIM_ERR_ARG;
    if ((size_t)n_vec > SIZE_MAX / sizeof(double) / (size_t)plan->n_det) return AIM_ERR_RANGE;
    const uint32_t bp = UINT32_C(1) << (uint32_t)p;
    const uint32_t bq = UINT32_C(1) << (uint32_t)q;
    const uint32_t between = aim_sym_det_between_mask(p, q);
    const double c = sqrt(0.5);
    for (int32_t spin = 0; spin < 2; ++spin) {
        for (int32_t i = 0; i < plan->n_det; ++i) {
            const uint32_t a = plan->det_a[i], b = plan->det_b[i], occ = spin ? b : a;
            if (!(occ & bp)) continue;
            if (occ & bq) {
                /* Both modes occupied. det(U) = -i for U = [+, -]. */
                for (int32_t v = 0; v < n_vec; ++v) {
                    const size_t r = (size_t)v * (size_t)plan->n_det + (size_t)i;
                    const double x = re[r];
                    re[r] = inverse ? im[r] : -im[r];
                    im[r] = inverse ? -x : x;
                }
                continue;
            }
            const int32_t j = spin ? aim_sym_det_lookup(plan, a, b ^ bp ^ bq)
                                   : aim_sym_det_lookup(plan, a ^ bp ^ bq, b);
            if (j < 0) return AIM_ERR_UNSUPPORTED;
            const double s = (aim_sym_det_popcount(occ & between) & 1u) ? -1.0 : 1.0;
            for (int32_t v = 0; v < n_vec; ++v) {
                const size_t r = (size_t)v * (size_t)plan->n_det + (size_t)i;
                const size_t t = (size_t)v * (size_t)plan->n_det + (size_t)j;
                const double xr = re[r], xi = im[r], yr = re[t], yi = im[t];
                if (inverse) {
                    re[r] = c * (xr + s * yr);
                    im[r] = c * (xi + s * yi);
                    re[t] = c * (yi - s * xi);
                    im[t] = c * (s * xr - yr);
                } else {
                    re[r] = c * (xr + s * yi);
                    im[r] = c * (xi - s * yr);
                    re[t] = c * (s * xr - yi);
                    im[t] = c * (s * xi + yr);
                }
            }
        }
    }
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_det_action_plan_apply(
    const aim_sym_det_action_plan *plan, int32_t n_vec, const double *in_root_major, double *out_root_major)
{
    if (!plan || n_vec < 1 || !in_root_major || !out_root_major || !plan->det_phase) return AIM_ERR_ARG;
    const size_t n_det = (size_t)plan->n_det;
    if ((size_t)n_vec > SIZE_MAX / n_det) return AIM_ERR_RANGE;
    const size_t n_values = (size_t)n_vec * n_det;
    if (n_values > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    memmove(out_root_major, in_root_major, n_values * sizeof(double));

    for (int32_t root = 0; root < n_vec; ++root) {
        double *dst = out_root_major + (size_t)root * n_det;
        for (size_t i = 0u; i < n_det; ++i) dst[i] *= plan->det_phase[i];
    }

    /* The elimination list is stored in left-multiplication order. U = H_0^T ... H_(m-1)^T D, so a vector sees
     * D first, then the transposed Givens factors in reverse elimination order. */
    for (int32_t f = plan->n_givens - 1; f >= 0; --f) {
        const aim_sym_det_givens *g = &plan->givens[f];
        const double c = g->c, s = g->s;
        for (int32_t spin = 0; spin < 2; ++spin) {
            const aim_sym_det_givens_cache *pc = &plan->pair_cache[(size_t)f * 2u + (size_t)spin];
            for (int32_t k = 0; k < pc->n_pairs; ++k) {
                const size_t i = (size_t)pc->i_idx[k];
                const size_t j = (size_t)pc->j_idx[k];
                const double sp = s * pc->phase[k];
                for (int32_t root = 0; root < n_vec; ++root) {
                    double *dst = out_root_major + (size_t)root * n_det;
                    const double x = dst[i]; /* p occupied, q empty */
                    const double y = dst[j]; /* p empty, q occupied */
                    dst[i] = c * x - sp * y;
                    dst[j] = sp * x + c * y;
                }
            }
        }
    }
    return AIM_OK;
}

AIM_INTERNAL void aim_sym_det_action_plan_destroy(aim_sym_det_action_plan *plan)
{
    if (!plan) return;
    if (plan->pair_cache) {
        for (int32_t k = 0; k < 2 * plan->n_givens; ++k) {
            free(plan->pair_cache[k].i_idx);
            free(plan->pair_cache[k].j_idx);
            free(plan->pair_cache[k].phase);
        }
        free(plan->pair_cache);
    }
    free(plan->det_phase);
    free(plan->givens);
    free(plan->diag);
    free(plan->det_a);
    free(plan->det_b);
    free(plan->hash_key);
    free(plan->hash_value);
    free(plan);
}
