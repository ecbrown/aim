/*
 * aim_gasscf_spin_projector.c -- exact total-spin projector for a closed scalar GAS-CI sector
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_spin_projector.h"

#include <float.h>
#include <stdint.h>

#define AIM_GAS_SPIN_MAX_ORBITALS 12
#define AIM_GAS_SPIN_MAX_LEVELS   13

typedef struct aim_gas_spin_flip {
    int32_t i;
    int32_t j;
    int8_t phase;
} aim_gas_spin_flip;

struct aim_gas_spin_projector {
    int32_t n_orb;
    int32_t n_det;
    int32_t n_alpha;
    int32_t n_beta;
    int32_t n_levels;
    int32_t degree;
    int32_t target_two_spin_S;
    int32_t target_level;
    int32_t rank;
    int32_t spin_two_s[AIM_GAS_SPIN_MAX_LEVELS];
    size_t hash_cap;
    size_t n_flip;
    double tolerance;
    double lambda_max;
    double target_lambda;
    double *coefficient; /* Chebyshev coefficients on 2*S2/lambda_max - I */
    double *s2_diag;
    aim_gas_spin_flip *flip;
    uint32_t *det_a;
    uint32_t *det_b;
    uint64_t *hash_key;
    int32_t *hash_value;
};

static uint32_t aim_gas_spin_popcount(uint32_t x)
{
    uint32_t count = 0u;
    while (x != 0u) {
        x &= x - 1u;
        ++count;
    }
    return count;
}

static int32_t aim_gas_spin_ctz(uint32_t x)
{
    int32_t bit = 0;
    while (x != 0u && (x & 1u) == 0u) {
        x >>= 1;
        ++bit;
    }
    return bit;
}

static uint32_t aim_gas_spin_valid_mask(int32_t n_orb)
{
    return (n_orb == 32) ? UINT32_MAX : ((UINT32_C(1) << (uint32_t)n_orb) - UINT32_C(1));
}

static uint64_t aim_gas_spin_hash(uint64_t x)
{
    x ^= x >> 30;
    x *= UINT64_C(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x *= UINT64_C(0x94d049bb133111eb);
    x ^= x >> 31;
    return x;
}

static uint64_t aim_gas_spin_key(uint32_t alpha, uint32_t beta)
{
    return ((uint64_t)alpha << 32) | (uint64_t)beta;
}

static int32_t aim_gas_spin_find(const aim_gas_spin_projector *projector, uint32_t alpha, uint32_t beta)
{
    const uint64_t key = aim_gas_spin_key(alpha, beta);
    const size_t mask = projector->hash_cap - 1u;
    size_t slot = (size_t)(aim_gas_spin_hash(key) & (uint64_t)mask);
    while (projector->hash_value[slot] >= 0) {
        if (projector->hash_key[slot] == key) return projector->hash_value[slot];
        slot = (slot + 1u) & mask;
    }
    return -1;
}

static int32_t aim_gas_spin_hash_build(aim_gas_spin_projector *projector)
{
    size_t cap = 1u;
    if ((size_t)projector->n_det > SIZE_MAX / 2u) return AIM_ERR_RANGE;
    const size_t needed = 2u * (size_t)projector->n_det;
    while (cap < needed) {
        if (cap > SIZE_MAX / 2u) return AIM_ERR_RANGE;
        cap <<= 1;
    }
    if (cap > SIZE_MAX / sizeof(uint64_t) || cap > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    projector->hash_key = (uint64_t *)malloc(cap * sizeof(uint64_t));
    projector->hash_value = (int32_t *)malloc(cap * sizeof(int32_t));
    if (!projector->hash_key || !projector->hash_value) return AIM_ERR_NOMEM;
    projector->hash_cap = cap;
    for (size_t i = 0; i < cap; ++i) projector->hash_value[i] = -1;

    const size_t mask = cap - 1u;
    for (int32_t i = 0; i < projector->n_det; ++i) {
        const uint64_t key = aim_gas_spin_key(projector->det_a[i], projector->det_b[i]);
        size_t slot = (size_t)(aim_gas_spin_hash(key) & (uint64_t)mask);
        while (projector->hash_value[slot] >= 0) {
            if (projector->hash_key[slot] == key) return AIM_ERR_PARSE;
            slot = (slot + 1u) & mask;
        }
        projector->hash_key[slot] = key;
        projector->hash_value[slot] = i;
    }
    return AIM_OK;
}

static uint64_t aim_gas_spin_choose(int32_t n, int32_t k)
{
    if (n < 0 || k < 0 || k > n) return 0u;
    if (k > n - k) k = n - k;
    uint64_t value = 1u;
    for (int32_t i = 1; i <= k; ++i) {
        uint64_t num = (uint64_t)(n - k + i);
        uint64_t den = (uint64_t)i;
        uint64_t a = num, b = den;
        while (b != 0u) { const uint64_t r = a % b; a = b; b = r; }
        num /= a;
        den /= a;
        a = value; b = den;
        while (b != 0u) { const uint64_t r = a % b; a = b; b = r; }
        value /= a;
        den /= a;
        if (den != 1u || (num != 0u && value > UINT64_MAX / num)) return UINT64_MAX;
        value *= num;
    }
    return value;
}

static int32_t aim_gas_spin_u64_cmp(const void *a_ptr, const void *b_ptr)
{
    const uint64_t a = *(const uint64_t *)a_ptr;
    const uint64_t b = *(const uint64_t *)b_ptr;
    return (a > b) - (a < b);
}

static int32_t aim_gas_spin_ranks(
    const aim_gas_spin_projector *projector, int32_t *rank_out)
{
    const int32_t n_total = projector->n_alpha + projector->n_beta;
    const int32_t min_two_spin = abs(projector->n_alpha - projector->n_beta);
    const int32_t n_possible = (n_total - min_two_spin) / 2 + 1;
    if (n_possible < 1 || n_possible > AIM_GAS_SPIN_MAX_LEVELS) return AIM_ERR_RANGE;
    if ((size_t)projector->n_det > SIZE_MAX / sizeof(uint64_t)) return AIM_ERR_RANGE;
    uint64_t *patterns = (uint64_t *)malloc((size_t)projector->n_det * sizeof(uint64_t));
    if (!patterns) return AIM_ERR_NOMEM;
    for (int32_t i = 0; i < projector->n_det; ++i) {
        const uint32_t both = projector->det_a[i] & projector->det_b[i];
        const uint32_t any = projector->det_a[i] | projector->det_b[i];
        patterns[i] = ((uint64_t)any << 32) | (uint64_t)both;
    }
    qsort(patterns, (size_t)projector->n_det, sizeof(uint64_t), aim_gas_spin_u64_cmp);

    uint64_t ranks[AIM_GAS_SPIN_MAX_LEVELS] = {0u};
    uint64_t last = UINT64_MAX;
    for (int32_t i = 0; i < projector->n_det; ++i) {
        const uint64_t key = patterns[i];
        if (i > 0 && key == last) continue;
        last = key;
        const int32_t n_double = (int32_t)aim_gas_spin_popcount((uint32_t)key);
        const int32_t n_single = n_total - 2 * n_double;
        if (n_single < 0) { free(patterns); return AIM_ERR_PARSE; }
        for (int32_t level = 0; level < n_possible; ++level) {
            const int32_t two_spin = min_two_spin + 2 * level;
            const int32_t r = (n_single - two_spin) / 2;
            uint64_t copies = 0u;
            if (n_single >= two_spin && ((n_single - two_spin) & 1) == 0) {
                const uint64_t high = aim_gas_spin_choose(n_single, r);
                const uint64_t low = aim_gas_spin_choose(n_single, r - 1);
                if (high < low) { free(patterns); return AIM_ERR_PRECISION; }
                copies = high - low;
            }
            if (copies > (uint64_t)projector->n_det - ranks[level]) {
                free(patterns);
                return AIM_ERR_PRECISION;
            }
            ranks[level] += copies;
        }
    }
    free(patterns);

    uint64_t total = 0u;
    for (int32_t level = 0; level < n_possible; ++level) total += ranks[level];
    if (total != (uint64_t)projector->n_det) return AIM_ERR_PRECISION;
    projector->n_levels = 0;
    projector->target_level = -1;
    for (int32_t level = 0; level < n_possible; ++level) {
        if (ranks[level] == 0u) continue;
        if (ranks[level] > (uint64_t)INT32_MAX) return AIM_ERR_RANGE;
        projector->spin_two_s[projector->n_levels] = min_two_spin + 2 * level;
        if (projector->spin_two_s[projector->n_levels] == projector->target_two_spin_S) {
            projector->target_level = projector->n_levels;
            *rank_out = (int32_t)ranks[level];
        }
        ++projector->n_levels;
    }
    if (projector->target_level < 0 || projector->n_levels < 1) return AIM_ERR_UNSUPPORTED;
    return AIM_OK;
}

static void aim_gas_spin_cheb_values(double x, int32_t n, double *values)
{
    values[0] = 1.0;
    if (n < 2) return;
    values[1] = x;
    for (int32_t k = 2; k < n; ++k) values[k] = 2.0 * x * values[k - 1] - values[k - 2];
}

static double aim_gas_spin_cheb_eval(const double *coefficient, int32_t degree, double x)
{
    double b_next = 0.0, b_next2 = 0.0;
    for (int32_t k = degree; k >= 1; --k) {
        const double b = coefficient[k] + 2.0 * x * b_next - b_next2;
        b_next2 = b_next;
        b_next = b;
    }
    return coefficient[0] + x * b_next - b_next2;
}

static int32_t aim_gas_spin_coefficients(aim_gas_spin_projector *projector)
{
    const int32_t n = projector->n_levels;
    projector->degree = n - 1;
    projector->coefficient = (double *)calloc((size_t)n, sizeof(double));
    if (!projector->coefficient) return AIM_ERR_NOMEM;
    if (n == 1) {
        projector->coefficient[0] = 1.0;
        return AIM_OK;
    }

    double aug[AIM_GAS_SPIN_MAX_LEVELS][AIM_GAS_SPIN_MAX_LEVELS + 1];
    memset(aug, 0, sizeof(aug));
    for (int32_t level = 0; level < n; ++level) {
        const double spin = 0.5 * (double)projector->spin_two_s[level];
        const double lambda = spin * (spin + 1.0);
        const double x = 2.0 * lambda / projector->lambda_max - 1.0;
        double values[AIM_GAS_SPIN_MAX_LEVELS];
        aim_gas_spin_cheb_values(x, n, values);
        for (int32_t k = 0; k < n; ++k) aug[level][k] = values[k];
        aug[level][n] = (level == projector->target_level) ? 1.0 : 0.0;
    }

    for (int32_t k = 0; k < n; ++k) {
        int32_t pivot = k;
        double best = fabs(aug[k][k]);
        for (int32_t r = k + 1; r < n; ++r) {
            const double x = fabs(aug[r][k]);
            if (x > best) { best = x; pivot = r; }
        }
        if (!isfinite(best) || best < 1e-14) return AIM_ERR_PRECISION;
        if (pivot != k) {
            for (int32_t c = k; c <= n; ++c) {
                const double tmp = aug[k][c];
                aug[k][c] = aug[pivot][c];
                aug[pivot][c] = tmp;
            }
        }
        const double diag = aug[k][k];
        for (int32_t c = k; c <= n; ++c) aug[k][c] /= diag;
        for (int32_t r = 0; r < n; ++r) {
            if (r == k) continue;
            const double factor = aug[r][k];
            for (int32_t c = k; c <= n; ++c) aug[r][c] -= factor * aug[k][c];
        }
    }
    for (int32_t k = 0; k < n; ++k) {
        projector->coefficient[k] = aug[k][n];
        if (!isfinite(projector->coefficient[k])) return AIM_ERR_PRECISION;
    }

    const double spectral_tol = fmax(1e-12, 10.0 * projector->tolerance);
    for (int32_t level = 0; level < n; ++level) {
        const double spin = 0.5 * (double)projector->spin_two_s[level];
        const double lambda = spin * (spin + 1.0);
        const double x = 2.0 * lambda / projector->lambda_max - 1.0;
        const double value = aim_gas_spin_cheb_eval(projector->coefficient, projector->degree, x);
        const double want = (level == projector->target_level) ? 1.0 : 0.0;
        if (!isfinite(value) || fabs(value - want) > spectral_tol || fabs(value * value - value) > spectral_tol) {
            return AIM_ERR_PRECISION;
        }
    }
    return AIM_OK;
}

static int32_t aim_gas_spin_phase_before(uint32_t det, int32_t orbital)
{
    const uint32_t mask = (orbital > 0) ? ((UINT32_C(1) << (uint32_t)orbital) - UINT32_C(1)) : 0u;
    return (aim_gas_spin_popcount(det & mask) & 1u) ? -1 : 1;
}

static int32_t aim_gas_spin_substitution_phase(uint32_t det, int32_t remove, int32_t add)
{
    int32_t phase = aim_gas_spin_phase_before(det, remove);
    const uint32_t after_remove = det & ~(UINT32_C(1) << (uint32_t)remove);
    phase *= aim_gas_spin_phase_before(after_remove, add);
    return phase;
}

static int32_t aim_gas_spin_flip_count(const aim_gas_spin_projector *projector, size_t *count_out)
{
    size_t count = 0u;
    for (int32_t i = 0; i < projector->n_det; ++i) {
        const uint32_t alpha_only = projector->det_a[i] & ~projector->det_b[i];
        const uint32_t beta_only = projector->det_b[i] & ~projector->det_a[i];
        for (uint32_t a = alpha_only; a != 0u; a &= a - 1u) {
            const int32_t p = aim_gas_spin_ctz(a);
            const uint32_t bp = UINT32_C(1) << (uint32_t)p;
            for (uint32_t b = beta_only; b != 0u; b &= b - 1u) {
                const int32_t q = aim_gas_spin_ctz(b);
                const uint32_t bq = UINT32_C(1) << (uint32_t)q;
                const int32_t j = aim_gas_spin_find(projector,
                    projector->det_a[i] ^ bp ^ bq, projector->det_b[i] ^ bp ^ bq);
                if (j < 0) return AIM_ERR_UNSUPPORTED;
                if (j > i) {
                    if (count == SIZE_MAX) return AIM_ERR_RANGE;
                    ++count;
                }
            }
        }
    }
    *count_out = count;
    return AIM_OK;
}

static int32_t aim_gas_spin_flips_build(aim_gas_spin_projector *projector)
{
    size_t count = 0u;
    int32_t rc = aim_gas_spin_flip_count(projector, &count);
    if (rc != AIM_OK) return rc;
    if (count > SIZE_MAX / sizeof(aim_gas_spin_flip)) return AIM_ERR_RANGE;
    projector->flip = count ? (aim_gas_spin_flip *)malloc(count * sizeof(aim_gas_spin_flip)) : NULL;
    if (count && !projector->flip) return AIM_ERR_NOMEM;
    projector->n_flip = count;

    size_t pos = 0u;
    for (int32_t i = 0; i < projector->n_det; ++i) {
        const uint32_t alpha_only = projector->det_a[i] & ~projector->det_b[i];
        const uint32_t beta_only = projector->det_b[i] & ~projector->det_a[i];
        for (uint32_t a = alpha_only; a != 0u; a &= a - 1u) {
            const int32_t p = aim_gas_spin_ctz(a);
            const uint32_t bp = UINT32_C(1) << (uint32_t)p;
            for (uint32_t b = beta_only; b != 0u; b &= b - 1u) {
                const int32_t q = aim_gas_spin_ctz(b);
                const uint32_t bq = UINT32_C(1) << (uint32_t)q;
                const int32_t j = aim_gas_spin_find(projector,
                    projector->det_a[i] ^ bp ^ bq, projector->det_b[i] ^ bp ^ bq);
                if (j < 0) return AIM_ERR_UNSUPPORTED;
                if (j > i) {
                    const int32_t pha = aim_gas_spin_substitution_phase(projector->det_a[i], p, q);
                    const int32_t phb = aim_gas_spin_substitution_phase(projector->det_b[i], q, p);
                    if (pos >= count) return AIM_ERR_PRECISION;
                    projector->flip[pos++] = (aim_gas_spin_flip){i, j, (int8_t)(-pha * phb)};
                }
            }
        }
    }
    return pos == count ? AIM_OK : AIM_ERR_PRECISION;
}

static void aim_gas_spin_apply_s2(
    const aim_gas_spin_projector *projector, int32_t n_vec, const double *in, double *out)
{
    const size_t nd = (size_t)projector->n_det;
    for (int32_t root = 0; root < n_vec; ++root) {
        const size_t base = (size_t)root * nd;
        for (int32_t i = 0; i < projector->n_det; ++i) {
            out[base + (size_t)i] = projector->s2_diag[i] * in[base + (size_t)i];
        }
    }
    for (size_t k = 0; k < projector->n_flip; ++k) {
        const aim_gas_spin_flip *f = &projector->flip[k];
        const double phase = (double)f->phase;
        for (int32_t root = 0; root < n_vec; ++root) {
            const size_t base = (size_t)root * nd;
            out[base + (size_t)f->j] += phase * in[base + (size_t)f->i];
            out[base + (size_t)f->i] += phase * in[base + (size_t)f->j];
        }
    }
}

static void aim_gas_spin_apply_x(
    const aim_gas_spin_projector *projector, int32_t n_vec, const double *in, double *out)
{
    aim_gas_spin_apply_s2(projector, n_vec, in, out);
    const size_t count = (size_t)n_vec * (size_t)projector->n_det;
    const double scale = 2.0 / projector->lambda_max;
    for (size_t i = 0; i < count; ++i) out[i] = scale * out[i] - in[i];
}

static double aim_gas_spin_norm(size_t n, const double *x)
{
    double scale = 0.0, sumsq = 1.0;
    for (size_t i = 0u; i < n; ++i) {
        const double value = fabs(x[i]);
        if (value == 0.0) continue;
        if (!isfinite(value)) return NAN;
        if (scale < value) {
            const double ratio = scale / value;
            sumsq = 1.0 + sumsq * ratio * ratio;
            scale = value;
        } else {
            const double ratio = value / scale;
            sumsq += ratio * ratio;
        }
    }
    return scale > 0.0 ? scale * sqrt(sumsq) : 0.0;
}

AIM_INTERNAL int32_t aim_gas_spin_projector_create(
    int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    int32_t n_alpha, int32_t n_beta, int32_t target_two_spin_S, double tolerance,
    aim_gas_spin_projector **projector_out)
{
    if (!projector_out) return AIM_ERR_ARG;
    *projector_out = NULL;
    if (n_orb < 1 || n_det < 1 || !det_a || !det_b || n_alpha < 0 || n_beta < 0 ||
        n_alpha > n_orb || n_beta > n_orb || target_two_spin_S < 0 || !isfinite(tolerance)) return AIM_ERR_ARG;
    if (n_orb > AIM_GAS_SPIN_MAX_ORBITALS || (size_t)n_det > SIZE_MAX / sizeof(uint32_t) ||
        (size_t)n_det > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (tolerance == 0.0) tolerance = 1e-10;
    if (tolerance <= 0.0 || tolerance > 1e-6) return AIM_ERR_ARG;

    const int32_t n_total = n_alpha + n_beta;
    const int32_t min_two_spin = abs(n_alpha - n_beta);
    if (target_two_spin_S < min_two_spin || target_two_spin_S > n_total ||
        ((target_two_spin_S - min_two_spin) & 1) != 0) return AIM_ERR_UNSUPPORTED;

    aim_gas_spin_projector *projector = (aim_gas_spin_projector *)calloc(1u, sizeof(*projector));
    if (!projector) return AIM_ERR_NOMEM;
    projector->n_orb = n_orb;
    projector->n_det = n_det;
    projector->n_alpha = n_alpha;
    projector->n_beta = n_beta;
    projector->target_two_spin_S = target_two_spin_S;
    projector->target_level = -1;
    projector->n_levels = 0;
    projector->degree = 0;
    projector->tolerance = tolerance;
    const double target_spin = 0.5 * (double)target_two_spin_S;
    projector->target_lambda = target_spin * (target_spin + 1.0);
    projector->det_a = (uint32_t *)malloc((size_t)n_det * sizeof(uint32_t));
    projector->det_b = (uint32_t *)malloc((size_t)n_det * sizeof(uint32_t));
    projector->s2_diag = (double *)malloc((size_t)n_det * sizeof(double));
    if (!projector->det_a || !projector->det_b || !projector->s2_diag) {
        aim_gas_spin_projector_destroy(projector);
        return AIM_ERR_NOMEM;
    }
    memcpy(projector->det_a, det_a, (size_t)n_det * sizeof(uint32_t));
    memcpy(projector->det_b, det_b, (size_t)n_det * sizeof(uint32_t));

    const uint32_t valid = aim_gas_spin_valid_mask(n_orb);
    const double m = 0.5 * (double)(n_alpha - n_beta);
    for (int32_t i = 0; i < n_det; ++i) {
        if ((det_a[i] & ~valid) != 0u || (det_b[i] & ~valid) != 0u) {
            aim_gas_spin_projector_destroy(projector);
            return AIM_ERR_RANGE;
        }
        if ((int32_t)aim_gas_spin_popcount(det_a[i]) != n_alpha ||
            (int32_t)aim_gas_spin_popcount(det_b[i]) != n_beta) {
            aim_gas_spin_projector_destroy(projector);
            return AIM_ERR_PARSE;
        }
        const int32_t n_double = (int32_t)aim_gas_spin_popcount(det_a[i] & det_b[i]);
        projector->s2_diag[i] = m * m + 0.5 * (double)n_total - (double)n_double;
    }

    int32_t rc = aim_gas_spin_hash_build(projector);
    if (rc == AIM_OK) rc = aim_gas_spin_flips_build(projector);
    if (rc == AIM_OK) rc = aim_gas_spin_ranks(projector, &projector->rank);
    if (rc == AIM_OK) {
        const double max_spin = 0.5 * (double)projector->spin_two_s[projector->n_levels - 1];
        projector->lambda_max = max_spin * (max_spin + 1.0);
        rc = aim_gas_spin_coefficients(projector);
    }
    if (rc != AIM_OK) {
        aim_gas_spin_projector_destroy(projector);
        return rc;
    }
    *projector_out = projector;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_gas_spin_projector_apply(
    void *context, int32_t n_det, int32_t n_vec, const double *in_root_major, double *out_root_major)
{
    const aim_gas_spin_projector *projector = (const aim_gas_spin_projector *)context;
    if (!projector || n_det != projector->n_det || n_vec < 1 || !in_root_major || !out_root_major) return AIM_ERR_ARG;
    if ((size_t)n_vec > SIZE_MAX / (size_t)n_det) return AIM_ERR_RANGE;
    const size_t count = (size_t)n_vec * (size_t)n_det;
    if (count > SIZE_MAX / sizeof(double) || count > SIZE_MAX / (3u * sizeof(double))) return AIM_ERR_RANGE;
    for (size_t i = 0u; i < count; ++i) if (!isfinite(in_root_major[i])) return AIM_ERR_RANGE;

    double *storage = (double *)malloc(3u * count * sizeof(double));
    if (!storage) return AIM_ERR_NOMEM;
    double *b_next = storage;
    double *b_next2 = storage + count;
    double *b_cur = storage + 2u * count;
    memset(b_next, 0, count * sizeof(double));
    memset(b_next2, 0, count * sizeof(double));

    if (projector->degree == 0) {
        const double coefficient = projector->coefficient[0];
        for (size_t i = 0u; i < count; ++i) out_root_major[i] = coefficient * in_root_major[i];
    } else {
        for (int32_t k = projector->degree; k >= 1; --k) {
            aim_gas_spin_apply_x(projector, n_vec, b_next, b_cur);
            for (size_t i = 0u; i < count; ++i) {
                b_cur[i] = 2.0 * b_cur[i] - b_next2[i] + projector->coefficient[k] * in_root_major[i];
            }
            double *tmp = b_next2;
            b_next2 = b_next;
            b_next = b_cur;
            b_cur = tmp;
        }
        aim_gas_spin_apply_x(projector, n_vec, b_next, b_cur);
        for (size_t i = 0u; i < count; ++i) {
            out_root_major[i] = b_cur[i] - b_next2[i] + projector->coefficient[0] * in_root_major[i];
        }
    }

    aim_gas_spin_apply_s2(projector, n_vec, out_root_major, b_cur);
    const double residual_tol = fmax(1e-12, 10.0 * projector->tolerance);
    for (int32_t root = 0; root < n_vec; ++root) {
        const size_t base = (size_t)root * (size_t)n_det;
        for (int32_t i = 0; i < n_det; ++i) {
            b_cur[base + (size_t)i] -= projector->target_lambda * out_root_major[base + (size_t)i];
        }
        const double residual = aim_gas_spin_norm((size_t)n_det, b_cur + base);
        const double norm = aim_gas_spin_norm((size_t)n_det, out_root_major + base);
        if (!isfinite(residual) || !isfinite(norm) || residual > residual_tol * fmax(1.0, norm)) {
            free(storage);
            return AIM_ERR_PRECISION;
        }
    }
    free(storage);
    return AIM_OK;
}

AIM_INTERNAL void aim_gas_spin_projector_destroy(aim_gas_spin_projector *projector)
{
    if (!projector) return;
    free(projector->coefficient);
    free(projector->s2_diag);
    free(projector->flip);
    free(projector->det_a);
    free(projector->det_b);
    free(projector->hash_key);
    free(projector->hash_value);
    free(projector);
}

AIM_INTERNAL int32_t aim_gas_spin_projector_rank(const aim_gas_spin_projector *projector)
{
    return projector ? projector->rank : -1;
}

AIM_INTERNAL int32_t aim_gas_spin_projector_target_two_spin_S(const aim_gas_spin_projector *projector)
{
    return projector ? projector->target_two_spin_S : -1;
}
