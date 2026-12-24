/*
 * aim_sym_rep.c -- complete real irreducible representations of finite molecular point groups
 *
 * A certified finite point group is supplied by its exact multiplication table and its faithful real action on
 * Cartesian vectors. The real irreps are generated from tensor powers of that faithful representation. Each tensor
 * power is decomposed with the symmetric commutant: Reynolds averages of symmetric matrices commute with every group
 * operation, and a generic symmetric commutant element separates irreducible partner spaces without splitting their
 * multidimensional rows. The character norm records the real Schur dimension (1, 2 or 4), so realifications of complex
 * irreps retain their full partner dimension and use the correct central-projector normalization.
 *
 * This is the geometry/spin-free finite-group seam. Continuous axial groups use the finite certified representation
 * supplied by their current sampler and must preserve their axial m labels in the caller. Spinor double groups and
 * Kramers projectors are not represented here.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_sym_det_action.h"

#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum {
    SYM_REP_MAX_DIM = 32,
    /* The 2I x inversion Ih catalog needs 12 x 4 real tensor intermediates. */
    SYM_REP_MAX_TENSOR_DIM = 48,
    SYM_REP_CI_MAX_DET = 256,
    /* The multiplet bundle check takes the determinant lists of the GAS solver: its cap (AIM_GAS_MAX_DETS in aim_gasscf.c). */
    SYM_REP_CI_BUNDLE_MAX_DET = 8192,
    SYM_REP_MAX_SPLIT_TRIALS = 48
};

typedef struct aim_sym_irrep_data {
    int32_t dim;
    int32_t schur_dim;
    double *gamma; /* [n_ops][dim][dim], real orthogonal partner matrices */
    double *chi;   /* [n_ops], the real character */
} aim_sym_irrep_data;

struct aim_sym_rep {
    int32_t n_ops;
    int32_t n_irrep;
    int32_t *mul; /* [n_ops][n_ops] */
    double tol;
    uint64_t fingerprint_hi;
    uint64_t fingerprint_lo;
    aim_sym_irrep_data *irrep;
};

struct aim_sym_rep_ci_projector_plan {
    int32_t n_ops;
    int32_t n_det;
    double *coefficient; /* [n_ops], includes the character and central-projector normalization */
    aim_sym_det_action_plan **action; /* generator actions certify closure; nonzero-character actions are applied */
};

typedef struct sym_rep_piece_list {
    int32_t n_ops;
    int32_t n_piece;
    int32_t cap;
    int32_t *dim;
    double **gamma;
} sym_rep_piece_list;

static int sym_rep_size_mul(size_t a, size_t b, size_t *out)
{
    if (!out || (a != 0u && b > SIZE_MAX / a)) return 0;
    *out = a * b;
    return 1;
}

static int32_t sym_rep_fingerprint_make(
    int32_t n_ops, const int32_t *mul, const double *R, uint64_t *hi_out, uint64_t *lo_out)
{
    if (!mul || !R || !hi_out || !lo_out) return AIM_ERR_ARG;
    if (sizeof(double) != sizeof(uint64_t)) return AIM_ERR_UNSUPPORTED;
    uint64_t hi = UINT64_C(14695981039346656037);
    uint64_t lo = UINT64_C(0x6a09e667f3bcc909);
    static const uint8_t schema[] = "AIM-REAL-IRREP-ID-v1";
    for (size_t i = 0; i + 1u < sizeof(schema); ++i) aim_sym_fingerprint_byte(&hi, &lo, schema[i]);
    const uint32_t count = (uint32_t)n_ops;
    for (int32_t b = 0; b < 4; ++b) aim_sym_fingerprint_byte(&hi, &lo, (uint8_t)(count >> (8u * (uint32_t)b)));
    for (size_t i = 0; i < (size_t)n_ops * (size_t)n_ops; ++i)
        aim_sym_fingerprint_byte(&hi, &lo, (uint8_t)mul[i]);
    for (size_t i = 0; i < 9u * (size_t)n_ops; ++i) {
        double value = R[i];
        if (value == 0.0) value = 0.0; /* canonicalize negative zero */
        uint64_t bits = 0;
        memcpy(&bits, &value, sizeof(bits));
        for (int32_t b = 0; b < 8; ++b) aim_sym_fingerprint_byte(&hi, &lo, (uint8_t)(bits >> (8u * (uint32_t)b)));
    }
    *hi_out = hi;
    *lo_out = lo;
    return AIM_OK;
}

static int32_t sym_rep_fingerprint_text(const aim_sym_rep *rep, char *out, size_t cap)
{
    if (!rep || !out || cap < (size_t)AIM_SYM_REP_FINGERPRINT_CAP) return AIM_ERR_ARG;
    const int n = snprintf(out, cap, "%016" PRIx64 "%016" PRIx64, rep->fingerprint_hi, rep->fingerprint_lo);
    if (n < 0 || (size_t)n >= cap) { out[0] = '\0'; return AIM_ERR_RANGE; }
    return AIM_OK;
}

static double sym_rep_max_abs(const double *a, size_t n)
{
    double m = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double v = fabs(a[i]);
        if (v > m) m = v;
    }
    return m;
}

static double sym_rep_frob(const double *a, size_t n)
{
    double s = 0.0;
    for (size_t i = 0; i < n; ++i) s += a[i] * a[i];
    return sqrt(s);
}

static void sym_rep_matmul(int32_t n, const double *a, const double *b, double *c)
{
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double s = 0.0;
            for (int32_t k = 0; k < n; ++k) s += a[(size_t)i * (size_t)n + (size_t)k] * b[(size_t)k * (size_t)n + (size_t)j];
            c[(size_t)i * (size_t)n + (size_t)j] = s;
        }
    }
}

static double sym_rep_mat_error(int32_t n, const double *a, const double *b)
{
    double e = 0.0;
    for (int32_t i = 0; i < n * n; ++i) {
        double d = fabs(a[i] - b[i]);
        if (d > e) e = d;
    }
    return e;
}

static int32_t sym_rep_table_validate(int32_t n_ops, const int32_t *mul)
{
    if (n_ops < 1 || n_ops > AIM_SYM_MAX_OPS || !mul) return AIM_ERR_ARG;
    for (int32_t g = 0; g < n_ops; ++g) {
        if (mul[g] != g || mul[(size_t)g * (size_t)n_ops] != g) return AIM_ERR_UNSUPPORTED;
    }
    for (size_t k = 0; k < (size_t)n_ops * (size_t)n_ops; ++k) {
        if (mul[k] < 0 || mul[k] >= n_ops) return AIM_ERR_UNSUPPORTED;
    }
    for (int32_t g = 0; g < n_ops; ++g) {
        int32_t n_inv = 0;
        for (int32_t h = 0; h < n_ops; ++h) {
            n_inv += (mul[(size_t)g * (size_t)n_ops + (size_t)h] == 0 &&
                      mul[(size_t)h * (size_t)n_ops + (size_t)g] == 0) ? 1 : 0;
        }
        if (n_inv != 1) return AIM_ERR_UNSUPPORTED;
    }
    for (int32_t g = 0; g < n_ops; ++g) {
        for (int32_t h = 0; h < n_ops; ++h) {
            const int32_t gh = mul[(size_t)g * (size_t)n_ops + (size_t)h];
            for (int32_t k = 0; k < n_ops; ++k) {
                const int32_t hk = mul[(size_t)h * (size_t)n_ops + (size_t)k];
                if (mul[(size_t)gh * (size_t)n_ops + (size_t)k] != mul[(size_t)g * (size_t)n_ops + (size_t)hk]) {
                    return AIM_ERR_UNSUPPORTED;
                }
            }
        }
    }
    return AIM_OK;
}

static int32_t sym_rep_table_generators(int32_t n_ops, const int32_t *mul, int32_t *generator, int32_t *n_generator_out)
{
    if (!mul || !generator || !n_generator_out || n_ops < 1 || n_ops > AIM_SYM_MAX_OPS) return AIM_ERR_ARG;
    *n_generator_out = 0;
    uint8_t *known = (uint8_t *)calloc((size_t)n_ops, sizeof(uint8_t));
    if (!known) return AIM_ERR_NOMEM;
    int32_t n_known = 1;
    known[0] = 1u;
    while (n_known < n_ops) {
        int32_t g = 1;
        while (g < n_ops && known[g]) ++g;
        if (g >= n_ops) break;
        generator[(*n_generator_out)++] = g;
        known[g] = 1u;
        ++n_known;
        int changed = 1;
        while (changed) {
            changed = 0;
            for (int32_t a = 0; a < n_ops; ++a) {
                if (!known[a]) continue;
                for (int32_t b = 0; b < n_ops; ++b) {
                    if (!known[b]) continue;
                    const int32_t ab = mul[(size_t)a * (size_t)n_ops + (size_t)b];
                    if (!known[ab]) { known[ab] = 1u; ++n_known; changed = 1; }
                }
            }
        }
    }
    free(known);
    return n_known == n_ops ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

static int32_t sym_rep_gamma_validate(int32_t n_ops, const int32_t *mul, int32_t n, const double *G, double tol)
{
    if (!mul || !G || n < 1 || n > SYM_REP_MAX_DIM) return AIM_ERR_ARG;
    const size_t nn = (size_t)n * (size_t)n;
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = 0; j < n; ++j)
            if (fabs(G[(size_t)i * (size_t)n + (size_t)j] - (i == j ? 1.0 : 0.0)) > tol) return AIM_ERR_PRECISION;
    for (int32_t g = 0; g < n_ops; ++g) {
        const double *Gg = G + (size_t)g * nn;
        for (int32_t i = 0; i < n; ++i)
            for (int32_t j = 0; j < n; ++j) {
                double s = 0.0;
                for (int32_t k = 0; k < n; ++k) s += Gg[(size_t)k * (size_t)n + (size_t)i] * Gg[(size_t)k * (size_t)n + (size_t)j];
                if (!isfinite(s) || fabs(s - (i == j ? 1.0 : 0.0)) > tol) return AIM_ERR_PRECISION;
            }
    }
    int32_t generator[AIM_SYM_MAX_OPS], n_generator = 0;
    int32_t rc = sym_rep_table_generators(n_ops, mul, generator, &n_generator);
    if (rc != AIM_OK) return rc;
    double *work = (double *)calloc(nn, sizeof(double));
    uint8_t *seen = (uint8_t *)calloc((size_t)n_ops, sizeof(uint8_t));
    int32_t *queue = (int32_t *)calloc((size_t)n_ops, sizeof(int32_t));
    if (!work || !seen || !queue) { free(work); free(seen); free(queue); return AIM_ERR_NOMEM; }
    int32_t head = 0, tail = 0;
    seen[0] = 1u; queue[tail++] = 0;
    while (head < tail && rc == AIM_OK) {
        const int32_t h = queue[head++];
        const double *Gh = G + (size_t)h * nn;
        for (int32_t j = 0; j < n_generator; ++j) {
            const int32_t s = generator[j];
            const int32_t hs = mul[(size_t)h * (size_t)n_ops + (size_t)s];
            sym_rep_matmul(n, Gh, G + (size_t)s * nn, work);
            if (sym_rep_mat_error(n, work, G + (size_t)hs * nn) > tol) { rc = AIM_ERR_PRECISION; break; }
            if (!seen[hs]) { seen[hs] = 1u; queue[tail++] = hs; }
        }
    }
    if (rc == AIM_OK && tail != n_ops) rc = AIM_ERR_UNSUPPORTED;
    free(work); free(seen); free(queue);
    return rc;
}

static int32_t sym_rep_spatial_validate(int32_t n_ops, const int32_t *mul, const double *R, double tol)
{
    if (!R || !(tol > 0.0) || !isfinite(tol)) return AIM_ERR_ARG;
    double work[9];
    for (int32_t g = 0; g < n_ops; ++g) {
        const double *Rg = R + 9u * (size_t)g;
        for (int32_t k = 0; k < 9; ++k) if (!isfinite(Rg[k])) return AIM_ERR_ARG;
        for (int32_t i = 0; i < 3; ++i) {
            for (int32_t j = 0; j < 3; ++j) {
                double s = 0.0;
                for (int32_t k = 0; k < 3; ++k) s += Rg[3 * k + i] * Rg[3 * k + j];
                if (fabs(s - (i == j ? 1.0 : 0.0)) > tol) return AIM_ERR_PRECISION;
            }
        }
    }
    static const double I[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    if (sym_rep_mat_error(3, R, I) > tol) return AIM_ERR_PRECISION;
    for (int32_t g = 0; g < n_ops; ++g) {
        for (int32_t h = 0; h < n_ops; ++h) {
            sym_rep_matmul(3, R + 9u * (size_t)g, R + 9u * (size_t)h, work);
            const int32_t gh = mul[(size_t)g * (size_t)n_ops + (size_t)h];
            if (sym_rep_mat_error(3, work, R + 9u * (size_t)gh) > tol) return AIM_ERR_PRECISION;
        }
    }
    return AIM_OK;
}

static int32_t sym_rep_faithful_validate(
    int32_t n_ops, const int32_t *mul, int32_t dimension, const double *V, double tol)
{
    if (!V || dimension < 1 || dimension > SYM_REP_MAX_DIM || !(tol > 0.0) || !isfinite(tol))
        return AIM_ERR_ARG;
    const size_t nn = (size_t)dimension * (size_t)dimension;
    double *work = (double *)malloc(nn * sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    for (int32_t g = 0; g < n_ops; ++g) {
        const double *Vg = V + (size_t)g * nn;
        for (size_t k = 0u; k < nn; ++k) if (!isfinite(Vg[k])) { free(work); return AIM_ERR_ARG; }
        for (int32_t i = 0; i < dimension; ++i)
            for (int32_t j = 0; j < dimension; ++j) {
                double dot = 0.0;
                for (int32_t k = 0; k < dimension; ++k)
                    dot += Vg[(size_t)k * (size_t)dimension + (size_t)i] *
                           Vg[(size_t)k * (size_t)dimension + (size_t)j];
                if (fabs(dot - (i == j ? 1.0 : 0.0)) > tol) { free(work); return AIM_ERR_PRECISION; }
            }
    }
    for (int32_t i = 0; i < dimension; ++i)
        for (int32_t j = 0; j < dimension; ++j)
            if (fabs(V[(size_t)i * (size_t)dimension + (size_t)j] - (i == j ? 1.0 : 0.0)) > tol) {
                free(work);
                return AIM_ERR_PRECISION;
            }
    for (int32_t g = 0; g < n_ops; ++g)
        for (int32_t h = 0; h < n_ops; ++h) {
            sym_rep_matmul(dimension, V + (size_t)g * nn, V + (size_t)h * nn, work);
            const int32_t gh = mul[(size_t)g * (size_t)n_ops + (size_t)h];
            if (sym_rep_mat_error(dimension, work, V + (size_t)gh * nn) > tol) {
                free(work);
                return AIM_ERR_PRECISION;
            }
        }
    free(work);
    return AIM_OK;
}

static int32_t sym_rep_fingerprint_make_faithful(
    int32_t n_ops, const int32_t *mul, int32_t dimension, const double *V,
    uint64_t *hi_out, uint64_t *lo_out)
{
    if (!mul || dimension < 1 || !V || !hi_out || !lo_out || sizeof(double) != sizeof(uint64_t))
        return AIM_ERR_ARG;
    uint64_t hi = UINT64_C(14695981039346656037);
    uint64_t lo = UINT64_C(0x6a09e667f3bcc909);
    static const uint8_t schema[] = "AIM-REAL-FAITHFUL-IRREP-v1";
    for (size_t i = 0u; i + 1u < sizeof(schema); ++i) aim_sym_fingerprint_byte(&hi, &lo, schema[i]);
    const uint32_t count = (uint32_t)n_ops, dim = (uint32_t)dimension;
    for (int32_t b = 0; b < 4; ++b) aim_sym_fingerprint_byte(&hi, &lo, (uint8_t)(count >> (8u * (uint32_t)b)));
    for (int32_t b = 0; b < 4; ++b) aim_sym_fingerprint_byte(&hi, &lo, (uint8_t)(dim >> (8u * (uint32_t)b)));
    for (size_t k = 0u; k < (size_t)n_ops * (size_t)n_ops; ++k)
        aim_sym_fingerprint_byte(&hi, &lo, (uint8_t)mul[k]);
    const size_t matrix_count = (size_t)n_ops * (size_t)dimension * (size_t)dimension;
    for (size_t k = 0u; k < matrix_count; ++k) {
        double value = V[k];
        if (value == 0.0) value = 0.0;
        uint64_t bits = 0u;
        memcpy(&bits, &value, sizeof(bits));
        for (int32_t b = 0; b < 8; ++b) aim_sym_fingerprint_byte(&hi, &lo, (uint8_t)(bits >> (8u * (uint32_t)b)));
    }
    *hi_out = hi;
    *lo_out = lo;
    return AIM_OK;
}

static void sym_rep_pieces_free(sym_rep_piece_list *p)
{
    if (!p) return;
    for (int32_t i = 0; i < p->n_piece; ++i) free(p->gamma[i]);
    free(p->gamma);
    free(p->dim);
    memset(p, 0, sizeof(*p));
}

static int32_t sym_rep_piece_add(sym_rep_piece_list *p, int32_t dim, const double *gamma)
{
    if (!p || dim < 1 || dim > SYM_REP_MAX_DIM || !gamma || p->n_piece >= p->cap) return AIM_ERR_UNSUPPORTED;
    size_t count = 0;
    if (!sym_rep_size_mul((size_t)p->n_ops, (size_t)dim * (size_t)dim, &count)) return AIM_ERR_ARG;
    double *copy = (double *)malloc(count * sizeof(double));
    if (!copy) return AIM_ERR_NOMEM;
    memcpy(copy, gamma, count * sizeof(double));
    p->dim[p->n_piece] = dim;
    p->gamma[p->n_piece] = copy;
    ++p->n_piece;
    return AIM_OK;
}

static int32_t sym_rep_commutant_basis(
    int32_t n_ops, int32_t n, const double *V, double tol, double **basis_out, int32_t *count_out)
{
    *basis_out = NULL;
    *count_out = 0;
    if (n < 1 || n > SYM_REP_MAX_TENSOR_DIM) return AIM_ERR_UNSUPPORTED;
    const size_t nn = (size_t)n * (size_t)n;
    const int32_t max_basis = n * (n + 1) / 2;
    size_t all_count = 0;
    if (!sym_rep_size_mul((size_t)max_basis, nn, &all_count)) return AIM_ERR_ARG;
    double *basis = (double *)calloc(all_count, sizeof(double));
    double *avg = (double *)calloc(nn, sizeof(double));
    if (!basis || !avg) {
        free(basis); free(avg);
        return AIM_ERR_NOMEM;
    }
    int32_t n_basis = 0;
    /* For X=E_ii or X=E_ij+E_ji, Q X Q^T is a one-term or two-term
     * column product. Accumulate in group order with the existing average. */
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = i; j < n; ++j) {
            memset(avg, 0, nn * sizeof(double));
            for (int32_t g = 0; g < n_ops; ++g) {
                const double *Qg = V + (size_t)g * nn;
                for (int32_t k = 0; k < n; ++k) {
                    const double q_ki = Qg[(size_t)k * (size_t)n + (size_t)i];
                    const double q_kj = Qg[(size_t)k * (size_t)n + (size_t)j];
                    for (int32_t l = 0; l < n; ++l) {
                        double value = 0.0;
                        if (i == j) {
                            value += q_ki * Qg[(size_t)l * (size_t)n + (size_t)i];
                        } else {
                            value += q_kj * Qg[(size_t)l * (size_t)n + (size_t)i];
                            value += q_ki * Qg[(size_t)l * (size_t)n + (size_t)j];
                        }
                        avg[(size_t)k * (size_t)n + (size_t)l] += value / (double)n_ops;
                    }
                }
            }
            for (int32_t b = 0; b < n_basis; ++b) {
                const double *q = basis + (size_t)b * nn;
                double dot = 0.0;
                for (size_t k = 0; k < nn; ++k) dot += avg[k] * q[k];
                for (size_t k = 0; k < nn; ++k) avg[k] -= dot * q[k];
            }
            double norm = sym_rep_frob(avg, nn);
            if (norm > 100.0 * tol) {
                for (size_t k = 0; k < nn; ++k) basis[(size_t)n_basis * nn + k] = avg[k] / norm;
                ++n_basis;
            }
        }
    }
    free(avg);
    if (n_basis < 1) { free(basis); return AIM_ERR_PRECISION; }
    *basis_out = basis;
    *count_out = n_basis;
    return AIM_OK;
}

static uint32_t sym_rep_hash(uint32_t x)
{
    x ^= x >> 16;
    x *= UINT32_C(0x7feb352d);
    x ^= x >> 15;
    x *= UINT32_C(0x846ca68b);
    x ^= x >> 16;
    return x;
}

static double sym_rep_probe_coefficient(int32_t trial, int32_t index)
{
    uint32_t x = UINT32_C(0x9e3779b9) ^ ((uint32_t)trial + UINT32_C(1)) * UINT32_C(0x85ebca6b);
    x ^= ((uint32_t)index + UINT32_C(1)) * UINT32_C(0xc2b2ae35);
    x = sym_rep_hash(x);
    return ((double)(x & UINT32_C(0x00ffffff)) / 8388607.5) - 1.0;
}

static int32_t sym_rep_decompose_rec(
    int32_t n_ops, int32_t n, const double *V, double tol, int32_t depth, sym_rep_piece_list *pieces)
{
    if (depth > SYM_REP_MAX_TENSOR_DIM || n < 1 || n > SYM_REP_MAX_TENSOR_DIM)
        return AIM_ERR_UNSUPPORTED;
    double *comm = NULL;
    int32_t n_comm = 0;
    int32_t rc = sym_rep_commutant_basis(n_ops, n, V, tol, &comm, &n_comm);
    if (rc != AIM_OK) return rc;
    if (n_comm == 1) {
        rc = sym_rep_piece_add(pieces, n, V);
        free(comm);
        return rc;
    }
    const size_t nn = (size_t)n * (size_t)n;
    double *A = (double *)calloc(nn, sizeof(double));
    double *eval = (double *)calloc((size_t)n, sizeof(double));
    double *evec = (double *)calloc(nn, sizeof(double));
    double *B = (double *)calloc(nn, sizeof(double));
    if (!A || !eval || !evec || !B) {
        free(comm); free(A); free(eval); free(evec); free(B);
        return AIM_ERR_NOMEM;
    }
    int32_t n_cluster = 1;
    int found = 0;
    for (int32_t trial = 0; trial < SYM_REP_MAX_SPLIT_TRIALS && !found; ++trial) {
        memset(A, 0, nn * sizeof(double));
        for (int32_t b = 0; b < n_comm; ++b) {
            double c = sym_rep_probe_coefficient(trial, b);
            const double *C = comm + (size_t)b * nn;
            for (size_t k = 0; k < nn; ++k) A[k] += c * C[k];
        }
        aim_jacobi_sym(n, A, eval, evec);
        int finite = 1;
        for (int32_t k = 0; k < n; ++k) finite = finite && isfinite(eval[k]);
        for (size_t k = 0; k < nn; ++k) finite = finite && isfinite(evec[k]);
        if (!finite) continue;
        double scale = sym_rep_max_abs(eval, (size_t)n);
        if (!(scale > 0.0)) continue;
        const double split_tol = fmax(100.0 * tol * scale, 1e-12 * scale);
        n_cluster = 1;
        for (int32_t k = 1; k < n; ++k) if (fabs(eval[k] - eval[k - 1]) > split_tol) ++n_cluster;
        found = n_cluster > 1;
    }
    if (!found) {
        free(comm); free(A); free(eval); free(evec); free(B);
        return AIM_ERR_CONVERGE;
    }
    int32_t begin = 0;
    while (begin < n && rc == AIM_OK) {
        int32_t end = begin + 1;
        const double scale = fmax(sym_rep_max_abs(eval, (size_t)n), 1e-300);
        const double split_tol = fmax(100.0 * tol * scale, 1e-12 * scale);
        while (end < n && fabs(eval[end] - eval[end - 1]) <= split_tol) ++end;
        const int32_t k = end - begin;
        for (int32_t i = 0; i < n; ++i)
            for (int32_t j = 0; j < k; ++j)
                B[(size_t)i * (size_t)k + (size_t)j] = evec[(size_t)i * (size_t)n + (size_t)(begin + j)];
        size_t block_count = 0;
        if (!sym_rep_size_mul((size_t)n_ops, (size_t)k * (size_t)k, &block_count)) { rc = AIM_ERR_ARG; break; }
        double *Vb = (double *)calloc(block_count, sizeof(double));
        if (!Vb) { rc = AIM_ERR_NOMEM; break; }
        for (int32_t g = 0; g < n_ops; ++g) {
            const double *Vg = V + (size_t)g * nn;
            double *Vbg = Vb + (size_t)g * (size_t)k * (size_t)k;
            for (int32_t i = 0; i < k; ++i) {
                for (int32_t j = 0; j < k; ++j) {
                    double s = 0.0;
                    for (int32_t p = 0; p < n; ++p)
                        for (int32_t q = 0; q < n; ++q)
                            s += B[(size_t)p * (size_t)k + (size_t)i] * Vg[(size_t)p * (size_t)n + (size_t)q] *
                                 B[(size_t)q * (size_t)k + (size_t)j];
                    Vbg[(size_t)i * (size_t)k + (size_t)j] = s;
                }
            }
        }
        rc = sym_rep_decompose_rec(n_ops, k, Vb, tol, depth + 1, pieces);
        free(Vb);
        begin = end;
    }
    free(comm); free(A); free(eval); free(evec); free(B);
    return rc;
}

static double sym_rep_character_norm(int32_t n_ops, int32_t dim, const double *gamma, double *chi)
{
    double norm = 0.0;
    for (int32_t g = 0; g < n_ops; ++g) {
        const double *G = gamma + (size_t)g * (size_t)dim * (size_t)dim;
        double tr = 0.0;
        for (int32_t i = 0; i < dim; ++i) tr += G[(size_t)i * (size_t)dim + (size_t)i];
        chi[g] = tr;
        norm += tr * tr;
    }
    return norm / (double)n_ops;
}

static int32_t sym_rep_schur_dim(double norm, double tol)
{
    const int32_t choices[3] = {1, 2, 4};
    for (int32_t i = 0; i < 3; ++i) if (fabs(norm - (double)choices[i]) <= 1000.0 * tol) return choices[i];
    return 0;
}

static int32_t sym_rep_add_irrep(aim_sym_rep *rep, int32_t dim, const double *gamma)
{
    if (!rep || dim < 1 || dim > SYM_REP_MAX_DIM || !gamma) return AIM_ERR_UNSUPPORTED;
    int32_t rc = sym_rep_gamma_validate(rep->n_ops, rep->mul, dim, gamma, 100.0 * rep->tol);
    if (rc != AIM_OK) return rc;
    double *chi = (double *)calloc((size_t)rep->n_ops, sizeof(double));
    if (!chi) return AIM_ERR_NOMEM;
    const double norm = sym_rep_character_norm(rep->n_ops, dim, gamma, chi);
    const int32_t nu = sym_rep_schur_dim(norm, rep->tol);
    if (nu == 0) { free(chi); return AIM_ERR_PRECISION; }
    for (int32_t a = 0; a < rep->n_irrep; ++a) {
        double e = 0.0;
        for (int32_t g = 0; g < rep->n_ops; ++g) e = fmax(e, fabs(chi[g] - rep->irrep[a].chi[g]));
        if (dim == rep->irrep[a].dim && e <= 1000.0 * rep->tol) { free(chi); return AIM_OK; }
    }
    /* The generated spatial representation may contain a known irrep even
     * after the complete irrep set has been collected. Check duplicates first. */
    if (rep->n_irrep >= rep->n_ops) { free(chi); return AIM_ERR_UNSUPPORTED; }
    for (int32_t a = 0; a < rep->n_irrep; ++a) {
        double dot = 0.0;
        for (int32_t g = 0; g < rep->n_ops; ++g) dot += chi[g] * rep->irrep[a].chi[g] / (double)rep->n_ops;
        if (fabs(dot) > 1000.0 * rep->tol) { free(chi); return AIM_ERR_PRECISION; }
    }
    size_t count = 0;
    if (!sym_rep_size_mul((size_t)rep->n_ops, (size_t)dim * (size_t)dim, &count)) { free(chi); return AIM_ERR_ARG; }
    double *copy = (double *)malloc(count * sizeof(double));
    if (!copy) { free(chi); return AIM_ERR_NOMEM; }
    memcpy(copy, gamma, count * sizeof(double));
    aim_sym_irrep_data *d = &rep->irrep[rep->n_irrep++];
    d->dim = dim;
    d->schur_dim = nu;
    d->gamma = copy;
    d->chi = chi;
    return AIM_OK;
}

static int32_t sym_rep_pieces_from_rep(int32_t n_ops, int32_t n, const double *V, double tol, sym_rep_piece_list *out)
{
    memset(out, 0, sizeof(*out));
    out->n_ops = n_ops;
    out->cap = n;
    out->dim = (int32_t *)calloc((size_t)n, sizeof(int32_t));
    out->gamma = (double **)calloc((size_t)n, sizeof(double *));
    if (!out->dim || !out->gamma) { sym_rep_pieces_free(out); return AIM_ERR_NOMEM; }
    int32_t rc = sym_rep_decompose_rec(n_ops, n, V, tol, 0, out);
    if (rc != AIM_OK) sym_rep_pieces_free(out);
    return rc;
}

static double sym_rep_irrep_coverage(const aim_sym_rep *rep)
{
    double sum = 0.0;
    for (int32_t i = 0; i < rep->n_irrep; ++i) {
        const double d = (double)rep->irrep[i].dim;
        sum += d * d / (double)rep->irrep[i].schur_dim;
    }
    return sum;
}

static int32_t sym_rep_complete(const aim_sym_rep *rep)
{
    const double sum = sym_rep_irrep_coverage(rep);
    return fabs(sum - (double)rep->n_ops) <= 1000.0 * rep->tol * (double)rep->n_ops;
}

static int32_t sym_rep_tensor_vector(
    int32_t n_ops, int32_t dim, const double *gamma, const double *R, double **out)
{
    *out = NULL;
    const int32_t n = 3 * dim;
    if (n > SYM_REP_MAX_DIM) return AIM_ERR_UNSUPPORTED;
    size_t count = 0;
    if (!sym_rep_size_mul((size_t)n_ops, (size_t)n * (size_t)n, &count)) return AIM_ERR_ARG;
    double *T = (double *)calloc(count, sizeof(double));
    if (!T) return AIM_ERR_NOMEM;
    for (int32_t g = 0; g < n_ops; ++g) {
        const double *G = gamma + (size_t)g * (size_t)dim * (size_t)dim;
        const double *Rg = R + 9u * (size_t)g;
        double *Tg = T + (size_t)g * (size_t)n * (size_t)n;
        for (int32_t i = 0; i < dim; ++i)
            for (int32_t a = 0; a < 3; ++a)
                for (int32_t j = 0; j < dim; ++j)
                    for (int32_t b = 0; b < 3; ++b)
                        Tg[(size_t)(3 * i + a) * (size_t)n + (size_t)(3 * j + b)] =
                            G[(size_t)i * (size_t)dim + (size_t)j] * Rg[3 * a + b];
    }
    *out = T;
    return AIM_OK;
}

static int32_t sym_rep_tensor_real(
    int32_t n_ops, int32_t dim_a, const double *gamma_a, int32_t dim_b,
    const double *gamma_b, double **out)
{
    *out = NULL;
    if (dim_a < 1 || dim_b < 1 || dim_a > SYM_REP_MAX_TENSOR_DIM / dim_b || !gamma_a || !gamma_b)
        return AIM_ERR_UNSUPPORTED;
    const int32_t n = dim_a * dim_b;
    size_t count = 0u;
    if (!sym_rep_size_mul((size_t)n_ops, (size_t)n * (size_t)n, &count)) return AIM_ERR_RANGE;
    double *tensor = (double *)calloc(count, sizeof(double));
    if (!tensor) return AIM_ERR_NOMEM;
    const size_t nb = (size_t)dim_b;
    const size_t nb2 = nb * nb;
    for (int32_t g = 0; g < n_ops; ++g) {
        const double *A = gamma_a + (size_t)g * (size_t)dim_a * (size_t)dim_a;
        const double *B = gamma_b + (size_t)g * nb2;
        double *Tg = tensor + (size_t)g * (size_t)n * (size_t)n;
        for (int32_t i = 0; i < dim_a; ++i)
            for (int32_t a = 0; a < dim_b; ++a)
                for (int32_t j = 0; j < dim_a; ++j)
                    for (int32_t b = 0; b < dim_b; ++b)
                        Tg[(size_t)(dim_b * i + a) * (size_t)n + (size_t)(dim_b * j + b)] =
                            A[(size_t)i * (size_t)dim_a + (size_t)j] * B[(size_t)a * nb + (size_t)b];
    }
    *out = tensor;
    return AIM_OK;
}

static int32_t sym_rep_find_irrep(const aim_sym_rep *rep, int32_t dim, const double *gamma)
{
    if (!rep || dim < 1 || !gamma) return -1;
    double chi[AIM_SYM_MAX_OPS];
    for (int32_t g = 0; g < rep->n_ops; ++g) {
        const double *G = gamma + (size_t)g * (size_t)dim * (size_t)dim;
        double trace = 0.0;
        for (int32_t i = 0; i < dim; ++i) trace += G[(size_t)i * (size_t)dim + (size_t)i];
        chi[g] = trace;
    }
    for (int32_t i = 0; i < rep->n_irrep; ++i) {
        if (rep->irrep[i].dim != dim) continue;
        double defect = 0.0;
        for (int32_t g = 0; g < rep->n_ops; ++g)
            defect = fmax(defect, fabs(chi[g] - rep->irrep[i].chi[g]));
        if (defect <= 1000.0 * rep->tol) return i;
    }
    return -1;
}

AIM_INTERNAL int32_t aim_sym_rep_create(int32_t n_ops, const int32_t *mul, const double *R, double tol, aim_sym_rep **out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!(tol > 0.0) || !isfinite(tol)) return AIM_ERR_ARG;
    int32_t rc = sym_rep_table_validate(n_ops, mul);
    if (rc != AIM_OK) return rc;
    rc = sym_rep_spatial_validate(n_ops, mul, R, tol);
    if (rc != AIM_OK) return rc;
    aim_sym_rep *rep = (aim_sym_rep *)calloc(1u, sizeof(*rep));
    if (!rep) return AIM_ERR_NOMEM;
    rep->n_ops = n_ops;
    rep->tol = tol;
    rep->mul = (int32_t *)malloc((size_t)n_ops * (size_t)n_ops * sizeof(int32_t));
    rep->irrep = (aim_sym_irrep_data *)calloc((size_t)n_ops, sizeof(aim_sym_irrep_data));
    if (!rep->mul || !rep->irrep) { aim_sym_rep_destroy(rep); return AIM_ERR_NOMEM; }
    memcpy(rep->mul, mul, (size_t)n_ops * (size_t)n_ops * sizeof(int32_t));
    rc = sym_rep_fingerprint_make(n_ops, rep->mul, R, &rep->fingerprint_hi, &rep->fingerprint_lo);
    if (rc != AIM_OK) { aim_sym_rep_destroy(rep); return rc; }
    /* The identity representation is always the first real irrep. */
    double *trivial = (double *)calloc((size_t)n_ops, sizeof(double));
    if (!trivial) { aim_sym_rep_destroy(rep); return AIM_ERR_NOMEM; }
    for (int32_t g = 0; g < n_ops; ++g) trivial[g] = 1.0;
    rc = sym_rep_add_irrep(rep, 1, trivial);
    free(trivial);
    if (rc != AIM_OK) { aim_sym_rep_destroy(rep); return rc; }
    sym_rep_piece_list pieces;
    rc = sym_rep_pieces_from_rep(n_ops, 3, R, tol, &pieces);
    if (rc != AIM_OK) { aim_sym_rep_destroy(rep); return rc; }
    for (int32_t p = 0; p < pieces.n_piece && rc == AIM_OK; ++p) rc = sym_rep_add_irrep(rep, pieces.dim[p], pieces.gamma[p]);
    sym_rep_pieces_free(&pieces);
    if (rc != AIM_OK) { aim_sym_rep_destroy(rep); return rc; }
    for (int32_t next = 0; next < rep->n_irrep && !sym_rep_complete(rep); ++next) {
        const int32_t dim = rep->irrep[next].dim;
        double *tensor = NULL;
        rc = sym_rep_tensor_vector(n_ops, dim, rep->irrep[next].gamma, R, &tensor);
        if (rc != AIM_OK) break;
        sym_rep_piece_list product;
        rc = sym_rep_pieces_from_rep(n_ops, 3 * dim, tensor, tol, &product);
        free(tensor);
        if (rc != AIM_OK) break;
        const int32_t before = rep->n_irrep;
        for (int32_t p = 0; p < product.n_piece && rc == AIM_OK; ++p)
            rc = sym_rep_add_irrep(rep, product.dim[p], product.gamma[p]);
        sym_rep_pieces_free(&product);
        if (rc != AIM_OK) break;
        if (rep->n_irrep == before && next + 1 >= rep->n_irrep && !sym_rep_complete(rep)) rc = AIM_ERR_UNSUPPORTED;
    }
    if (rc == AIM_OK && !sym_rep_complete(rep)) rc = AIM_ERR_UNSUPPORTED;
    if (rc != AIM_OK) { aim_sym_rep_destroy(rep); return rc; }
    *out = rep;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_rep_create_faithful(
    int32_t n_ops, const int32_t *mul, int32_t faithful_dimension,
    const double *faithful_action, double tol, aim_sym_rep **out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!(tol > 0.0) || !isfinite(tol) || faithful_dimension < 1 || faithful_dimension > SYM_REP_MAX_DIM)
        return AIM_ERR_ARG;
    int32_t rc = sym_rep_table_validate(n_ops, mul);
    if (rc != AIM_OK) {
        aim_error_detail_set("finite faithful irrep catalog: invalid group table for %d elements (status %d)",
            (int)n_ops, (int)rc);
        return rc;
    }
    rc = sym_rep_faithful_validate(n_ops, mul, faithful_dimension, faithful_action, tol);
    if (rc != AIM_OK) {
        aim_error_detail_set("finite faithful irrep catalog: %d-dimensional real action failed validation "
            "for %d elements (status %d)", (int)faithful_dimension, (int)n_ops, (int)rc);
        return rc;
    }
    aim_sym_rep *rep = (aim_sym_rep *)calloc(1u, sizeof(*rep));
    if (!rep) return AIM_ERR_NOMEM;
    rep->n_ops = n_ops;
    rep->tol = tol;
    rep->mul = (int32_t *)malloc((size_t)n_ops * (size_t)n_ops * sizeof(int32_t));
    rep->irrep = (aim_sym_irrep_data *)calloc((size_t)n_ops, sizeof(aim_sym_irrep_data));
    if (!rep->mul || !rep->irrep) { aim_sym_rep_destroy(rep); return AIM_ERR_NOMEM; }
    memcpy(rep->mul, mul, (size_t)n_ops * (size_t)n_ops * sizeof(int32_t));
    rc = sym_rep_fingerprint_make_faithful(n_ops, rep->mul, faithful_dimension, faithful_action,
        &rep->fingerprint_hi, &rep->fingerprint_lo);
    if (rc != AIM_OK) {
        aim_error_detail_set("finite faithful irrep catalog: fingerprint failed (status %d)", (int)rc);
        aim_sym_rep_destroy(rep);
        return rc;
    }
    double *trivial = (double *)calloc((size_t)n_ops, sizeof(double));
    if (!trivial) { aim_sym_rep_destroy(rep); return AIM_ERR_NOMEM; }
    for (int32_t g = 0; g < n_ops; ++g) trivial[g] = 1.0;
    rc = sym_rep_add_irrep(rep, 1, trivial);
    free(trivial);
    if (rc != AIM_OK) {
        aim_error_detail_set("finite faithful irrep catalog: trivial irrep insertion failed (status %d)", (int)rc);
        aim_sym_rep_destroy(rep);
        return rc;
    }
    sym_rep_piece_list pieces;
    rc = sym_rep_pieces_from_rep(n_ops, faithful_dimension, faithful_action, tol, &pieces);
    if (rc != AIM_OK) {
        aim_error_detail_set("finite faithful irrep catalog: initial decomposition failed for dimension %d "
            "and %d elements (status %d)", (int)faithful_dimension, (int)n_ops, (int)rc);
        aim_sym_rep_destroy(rep);
        return rc;
    }
    int32_t generator[SYM_REP_MAX_DIM];
    int32_t n_generator = 0;
    for (int32_t p = 0; p < pieces.n_piece && rc == AIM_OK; ++p) {
        rc = sym_rep_add_irrep(rep, pieces.dim[p], pieces.gamma[p]);
        if (rc != AIM_OK) {
            aim_error_detail_set("finite faithful irrep catalog: initial irrep %d of dimension %d "
                "failed insertion (status %d)", (int)p, (int)pieces.dim[p], (int)rc);
            break;
        }
        const int32_t generator_index = sym_rep_find_irrep(rep, pieces.dim[p], pieces.gamma[p]);
        if (generator_index < 0 || n_generator >= SYM_REP_MAX_DIM) {
            rc = AIM_ERR_PRECISION;
            aim_error_detail_set("finite faithful irrep catalog: initial faithful constituent %d of dimension %d "
                "could not be retained as a tensor generator", (int)p, (int)pieces.dim[p]);
            break;
        }
        int duplicate = 0;
        for (int32_t q = 0; q < n_generator; ++q) duplicate |= generator[q] == generator_index;
        if (!duplicate) generator[n_generator++] = generator_index;
    }
    sym_rep_pieces_free(&pieces);
    if (rc != AIM_OK) { aim_sym_rep_destroy(rep); return rc; }
    for (int32_t next = 0; next < rep->n_irrep && !sym_rep_complete(rep); ++next) {
        for (int32_t source = 0; source < n_generator && !sym_rep_complete(rep); ++source) {
            const int32_t source_index = generator[source];
            const int32_t source_dim = rep->irrep[source_index].dim;
            const int32_t target_dim = rep->irrep[next].dim;
            if (target_dim > SYM_REP_MAX_TENSOR_DIM / source_dim) continue;
            double *tensor = NULL;
            rc = sym_rep_tensor_real(n_ops, target_dim, rep->irrep[next].gamma,
                source_dim, rep->irrep[source_index].gamma, &tensor);
            if (rc != AIM_OK) {
                aim_error_detail_set("finite faithful irrep catalog: tensor with generated irrep %d "
                    "dimension %d and initial constituent %d dimension %d failed (status %d)",
                    (int)next, (int)target_dim, (int)source_index, (int)source_dim, (int)rc);
                break;
            }
            const int32_t product_dimension = target_dim * source_dim;
            sym_rep_piece_list product;
            rc = sym_rep_pieces_from_rep(n_ops, product_dimension, tensor, tol, &product);
            free(tensor);
            if (rc != AIM_OK) {
                aim_error_detail_set("finite faithful irrep catalog: decomposition of tensor dimension %d "
                    "from generated irrep %d and initial constituent %d failed (status %d)",
                    (int)product_dimension, (int)next, (int)source_index, (int)rc);
                break;
            }
            for (int32_t p = 0; p < product.n_piece && rc == AIM_OK; ++p) {
                rc = sym_rep_add_irrep(rep, product.dim[p], product.gamma[p]);
                if (rc != AIM_OK)
                    aim_error_detail_set("finite faithful irrep catalog: product irrep %d of dimension %d "
                        "from generated irrep %d and initial constituent %d failed insertion (status %d)",
                        (int)p, (int)product.dim[p], (int)next, (int)source_index, (int)rc);
            }
            sym_rep_pieces_free(&product);
        }
        if (rc != AIM_OK) break;
    }
    if (rc == AIM_OK && !sym_rep_complete(rep)) {
        rc = AIM_ERR_UNSUPPORTED;
        char detail[512] = {0};
        int written = snprintf(detail, sizeof(detail),
            "finite faithful irrep catalog: incomplete regular real-character coverage %.17g of %d from %d irreps [",
            sym_rep_irrep_coverage(rep), (int)n_ops, (int)rep->n_irrep);
        size_t used = written > 0 ? (size_t)written : 0u;
        if (used >= sizeof(detail)) used = sizeof(detail) - 1u;
        for (int32_t i = 0; i < rep->n_irrep && used < sizeof(detail) - 1u; ++i) {
            written = snprintf(detail + used, sizeof(detail) - used, "%s%d/%d",
                               i == 0 ? "" : ",", (int)rep->irrep[i].dim, (int)rep->irrep[i].schur_dim);
            if (written < 0 || (size_t)written >= sizeof(detail) - used) {
                used = sizeof(detail) - 1u;
                break;
            }
            used += (size_t)written;
        }
        if (used < sizeof(detail) - 1u) (void)snprintf(detail + used, sizeof(detail) - used, "]");
        aim_error_detail_set("%s", detail);
    }
    if (rc != AIM_OK) { aim_sym_rep_destroy(rep); return rc; }
    *out = rep;
    return AIM_OK;
}

AIM_INTERNAL void aim_sym_rep_destroy(aim_sym_rep *rep)
{
    if (!rep) return;
    for (int32_t i = 0; i < rep->n_irrep; ++i) { free(rep->irrep[i].gamma); free(rep->irrep[i].chi); }
    free(rep->irrep); free(rep->mul); free(rep);
}

AIM_INTERNAL int32_t aim_sym_rep_n_irrep(const aim_sym_rep *rep) { return rep ? rep->n_irrep : 0; }
AIM_INTERNAL int32_t aim_sym_rep_n_ops(const aim_sym_rep *rep) { return rep ? rep->n_ops : 0; }
AIM_INTERNAL int32_t aim_sym_rep_product(const aim_sym_rep *rep, int32_t left, int32_t right)
{
    if (!rep || left < 0 || right < 0 || left >= rep->n_ops || right >= rep->n_ops) return -1;
    return rep->mul[(size_t)left * (size_t)rep->n_ops + (size_t)right];
}

AIM_INTERNAL int32_t aim_sym_rep_irrep_dim(const aim_sym_rep *rep, int32_t irrep)
{
    return rep && irrep >= 0 && irrep < rep->n_irrep ? rep->irrep[irrep].dim : 0;
}

AIM_INTERNAL int32_t aim_sym_rep_irrep_schur_dim(const aim_sym_rep *rep, int32_t irrep)
{
    return rep && irrep >= 0 && irrep < rep->n_irrep ? rep->irrep[irrep].schur_dim : 0;
}

AIM_INTERNAL int32_t aim_sym_rep_character(const aim_sym_rep *rep, int32_t irrep, int32_t op, double *out)
{
    if (!rep || !out || irrep < 0 || irrep >= rep->n_irrep || op < 0 || op >= rep->n_ops) return AIM_ERR_ARG;
    *out = rep->irrep[irrep].chi[op];
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_rep_irrep_matrix(const aim_sym_rep *rep, int32_t irrep, int32_t op, double *out)
{
    if (!rep || !out || irrep < 0 || irrep >= rep->n_irrep || op < 0 || op >= rep->n_ops) return AIM_ERR_ARG;
    const size_t d = (size_t)rep->irrep[irrep].dim;
    memcpy(out, rep->irrep[irrep].gamma + (size_t)op * d * d, d * d * sizeof(double));
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_rep_identity(
    const aim_sym_rep *rep, int32_t irrep, char *fingerprint, size_t fingerprint_cap,
    char *token, size_t token_cap, int32_t *dimension_out, int32_t *partner_count_out)
{
    if (!rep || irrep < 0 || irrep >= rep->n_irrep || !fingerprint || !token ||
        !dimension_out || !partner_count_out) return AIM_ERR_ARG;
    if (fingerprint_cap > 0u) fingerprint[0] = '\0';
    if (token_cap > 0u) token[0] = '\0';
    if (fingerprint_cap < (size_t)AIM_SYM_REP_FINGERPRINT_CAP || token_cap < 1u) return AIM_ERR_RANGE;
    int32_t rc = sym_rep_fingerprint_text(rep, fingerprint, fingerprint_cap);
    if (rc != AIM_OK) return rc;
    const int32_t d = rep->irrep[irrep].dim;
    const int n = snprintf(token, token_cap, "aim.real.irrep.v1:%s:%d:%d:%d",
                           fingerprint, (int)irrep, (int)d, (int)rep->irrep[irrep].schur_dim);
    if (n < 0 || (size_t)n >= token_cap) {
        token[0] = '\0';
        return AIM_ERR_RANGE;
    }
    *dimension_out = d;
    *partner_count_out = d;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_rep_resolve_identity(
    const aim_sym_rep *rep, const char *fingerprint, const char *token,
    int32_t requested_dimension, int32_t requested_partner_count, int32_t *irrep_out)
{
    if (irrep_out) *irrep_out = -1;
    if (!rep || !fingerprint || !token || !irrep_out || requested_dimension < 0 || requested_partner_count < 0)
        return AIM_ERR_ARG;
    char own_fingerprint[AIM_SYM_REP_FINGERPRINT_CAP];
    int32_t rc = sym_rep_fingerprint_text(rep, own_fingerprint, sizeof(own_fingerprint));
    if (rc != AIM_OK) return rc;
    if (strcmp(fingerprint, own_fingerprint) != 0) return AIM_ERR_UNSUPPORTED;
    int32_t found = -1;
    for (int32_t ir = 0; ir < rep->n_irrep; ++ir) {
        char expected_fingerprint[AIM_SYM_REP_FINGERPRINT_CAP];
        char expected_token[AIM_SYM_REP_IDENTITY_CAP];
        int32_t dimension = 0, partner_count = 0;
        rc = aim_sym_rep_identity(rep, ir, expected_fingerprint, sizeof(expected_fingerprint),
                                  expected_token, sizeof(expected_token), &dimension, &partner_count);
        if (rc != AIM_OK) return rc;
        if (strcmp(token, expected_token) != 0) continue;
        if ((requested_dimension > 0 && dimension != requested_dimension) ||
            (requested_partner_count > 0 && partner_count != requested_partner_count) || found >= 0)
            return AIM_ERR_UNSUPPORTED;
        found = ir;
    }
    if (found < 0) return AIM_ERR_UNSUPPORTED;
    *irrep_out = found;
    return AIM_OK;
}

static int32_t sym_rep_generators(const aim_sym_rep *rep, int32_t *generator, int32_t *n_generator_out)
{
    if (!rep) return AIM_ERR_ARG;
    return sym_rep_table_generators(rep->n_ops, rep->mul, generator, n_generator_out);
}

static int32_t sym_rep_action_check(const aim_sym_rep *rep, int32_t n, const double *U)
{
    if (!rep || !U || n < 1 || n > 256) return AIM_ERR_ARG;
    size_t nn = 0, count = 0;
    if (!sym_rep_size_mul((size_t)n, (size_t)n, &nn) || !sym_rep_size_mul((size_t)rep->n_ops, nn, &count)) return AIM_ERR_ARG;
    (void)count;
    double *work = (double *)calloc(nn, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    const double *U0 = U;
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = 0; j < n; ++j)
            if (!isfinite(U0[(size_t)i * (size_t)n + (size_t)j]) ||
                fabs(U0[(size_t)i * (size_t)n + (size_t)j] - (i == j ? 1.0 : 0.0)) > rep->tol) {
                free(work); return AIM_ERR_PRECISION;
            }
    for (int32_t g = 0; g < rep->n_ops; ++g) {
        const double *Ug = U + (size_t)g * nn;
        for (int32_t i = 0; i < n; ++i) {
            for (int32_t j = 0; j < n; ++j) {
                double s = 0.0;
                for (int32_t k = 0; k < n; ++k) s += Ug[(size_t)k * (size_t)n + (size_t)i] * Ug[(size_t)k * (size_t)n + (size_t)j];
                if (!isfinite(s) || fabs(s - (i == j ? 1.0 : 0.0)) > rep->tol) { free(work); return AIM_ERR_PRECISION; }
            }
        }
    }
    int32_t generators[AIM_SYM_MAX_OPS], n_generator = 0;
    int32_t rc = sym_rep_generators(rep, generators, &n_generator);
    if (rc != AIM_OK) { free(work); return rc; }
    uint8_t *seen = (uint8_t *)calloc((size_t)rep->n_ops, sizeof(uint8_t));
    int32_t *queue = (int32_t *)calloc((size_t)rep->n_ops, sizeof(int32_t));
    if (!seen || !queue) { free(work); free(seen); free(queue); return AIM_ERR_NOMEM; }
    int32_t head = 0, tail = 0;
    seen[0] = 1u; queue[tail++] = 0;
    while (head < tail && rc == AIM_OK) {
        const int32_t h = queue[head++];
        const double *Uh = U + (size_t)h * nn;
        for (int32_t s = 0; s < n_generator; ++s) {
            const int32_t g = generators[s];
            const int32_t hg = rep->mul[(size_t)h * (size_t)rep->n_ops + (size_t)g];
            sym_rep_matmul(n, Uh, U + (size_t)g * nn, work);
            if (sym_rep_mat_error(n, work, U + (size_t)hg * nn) > rep->tol) { rc = AIM_ERR_PRECISION; break; }
            if (!seen[hg]) { seen[hg] = 1u; queue[tail++] = hg; }
        }
    }
    if (rc == AIM_OK && tail != rep->n_ops) rc = AIM_ERR_UNSUPPORTED;
    free(work); free(seen); free(queue);
    return rc;
}

static int32_t sym_rep_projector_matrix(const aim_sym_rep *rep, int32_t irrep, int32_t n, const double *U, double *P)
{
    if (!rep || !P || irrep < 0 || irrep >= rep->n_irrep || n < 1) return AIM_ERR_ARG;
    const size_t nn = (size_t)n * (size_t)n;
    const double factor = (double)rep->irrep[irrep].dim /
                          ((double)rep->n_ops * (double)rep->irrep[irrep].schur_dim);
    memset(P, 0, nn * sizeof(double));
    for (int32_t g = 0; g < rep->n_ops; ++g) {
        const double c = factor * rep->irrep[irrep].chi[g];
        const double *Ug = U + (size_t)g * nn;
        for (size_t k = 0; k < nn; ++k) P[k] += c * Ug[k];
    }
    return AIM_OK;
}

static int32_t sym_rep_projector_check(int32_t n, const double *P, double tol, double *defect_out)
{
    const size_t nn = (size_t)n * (size_t)n;
    double *P2 = (double *)calloc(nn, sizeof(double));
    if (!P2) return AIM_ERR_NOMEM;
    sym_rep_matmul(n, P, P, P2);
    double defect = 0.0;
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = 0; j < n; ++j) {
            defect = fmax(defect, fabs(P[(size_t)i * (size_t)n + (size_t)j] - P[(size_t)j * (size_t)n + (size_t)i]));
            defect = fmax(defect, fabs(P2[(size_t)i * (size_t)n + (size_t)j] - P[(size_t)i * (size_t)n + (size_t)j]));
        }
    free(P2);
    if (defect_out) *defect_out = defect;
    return defect <= 1000.0 * tol ? AIM_OK : AIM_ERR_PRECISION;
}

AIM_INTERNAL int32_t aim_sym_rep_project(
    const aim_sym_rep *rep, int32_t irrep, int32_t n, const double *U, const double *x, double *y)
{
    if (!rep || !x || !y || !U || x == y || n < 1 || n > 256 || irrep < 0 || irrep >= rep->n_irrep) return AIM_ERR_ARG;
    for (int32_t i = 0; i < n; ++i) if (!isfinite(x[i])) return AIM_ERR_ARG;
    int32_t rc = sym_rep_action_check(rep, n, U);
    if (rc != AIM_OK) return rc;
    size_t nn = 0;
    if (!sym_rep_size_mul((size_t)n, (size_t)n, &nn)) return AIM_ERR_ARG;
    double *P = (double *)calloc(nn, sizeof(double));
    if (!P) return AIM_ERR_NOMEM;
    rc = sym_rep_projector_matrix(rep, irrep, n, U, P);
    if (rc == AIM_OK) rc = sym_rep_projector_check(n, P, rep->tol, NULL);
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < n; ++i) {
            double s = 0.0;
            for (int32_t j = 0; j < n; ++j) s += P[(size_t)i * (size_t)n + (size_t)j] * x[j];
            y[i] = s;
        }
    }
    free(P);
    return rc;
}

static void sym_rep_orthogonalize(int32_t n, double *v, const double *basis, int32_t n_basis)
{
    for (int32_t b = 0; b < n_basis; ++b) {
        const double *q = basis + (size_t)b * (size_t)n;
        double dot = 0.0;
        for (int32_t i = 0; i < n; ++i) dot += q[i] * v[i];
        for (int32_t i = 0; i < n; ++i) v[i] -= dot * q[i];
    }
}

AIM_INTERNAL int32_t aim_sym_rep_partner_bases(
    const aim_sym_rep *rep, int32_t irrep, int32_t n, const double *U, int32_t max_copies,
    double *basis, int32_t *n_copies_out, double *residual_out)
{
    if (n_copies_out) *n_copies_out = 0;
    if (residual_out) *residual_out = 0.0;
    if (!rep || !basis || !n_copies_out || max_copies < 1 || irrep < 0 || irrep >= rep->n_irrep) return AIM_ERR_ARG;
    int32_t rc = sym_rep_action_check(rep, n, U);
    if (rc != AIM_OK) return rc;
    const int32_t d = rep->irrep[irrep].dim;
    const size_t nn = (size_t)n * (size_t)n;
    double *P = (double *)calloc(nn, sizeof(double));
    double *v = (double *)calloc((size_t)n, sizeof(double));
    double *w = (double *)calloc((size_t)n, sizeof(double));
    if (!P || !v || !w) { free(P); free(v); free(w); return AIM_ERR_NOMEM; }
    rc = sym_rep_projector_matrix(rep, irrep, n, U, P);
    if (rc != AIM_OK) { free(P); free(v); free(w); return rc; }
    rc = sym_rep_projector_check(n, P, rep->tol, residual_out);
    if (rc != AIM_OK) { free(P); free(v); free(w); return rc; }
    double trace = 0.0;
    for (int32_t i = 0; i < n; ++i) trace += P[(size_t)i * (size_t)n + (size_t)i];
    const double rank_near = nearbyint(trace);
    if (fabs(trace - rank_near) > 1000.0 * rep->tol || rank_near < 0.0 || rank_near > (double)n ||
        (int32_t)rank_near % d != 0) {
        free(P); free(v); free(w); return AIM_ERR_PRECISION;
    }
    const int32_t expected = (int32_t)rank_near / d;
    if (expected > max_copies) { free(P); free(v); free(w); return AIM_ERR_RANGE; }
    memset(basis, 0, (size_t)expected * (size_t)d * (size_t)n * sizeof(double));
    int32_t copies = 0;
    double defect = fabs(trace - rank_near);
    for (int32_t seed = 0; seed < n && copies < expected && rc == AIM_OK; ++seed) {
        for (int32_t i = 0; i < n; ++i) v[i] = P[(size_t)i * (size_t)n + (size_t)seed];
        const int32_t n_global = copies * d;
        sym_rep_orthogonalize(n, v, basis, n_global);
        double vn = sym_rep_frob(v, (size_t)n);
        if (vn <= 100.0 * rep->tol) continue;
        for (int32_t i = 0; i < n; ++i) v[i] /= vn;
        double *local = basis + (size_t)copies * (size_t)d * (size_t)n;
        memcpy(local, v, (size_t)n * sizeof(double));
        int32_t n_local = 1;
        for (int32_t g = 0; g < rep->n_ops; ++g) {
            const double *Ug = U + (size_t)g * nn;
            for (int32_t i = 0; i < n; ++i) {
                double s = 0.0;
                for (int32_t j = 0; j < n; ++j) s += Ug[(size_t)i * (size_t)n + (size_t)j] * v[j];
                w[i] = s;
            }
            sym_rep_orthogonalize(n, w, basis, n_global + n_local);
            const double wn = sym_rep_frob(w, (size_t)n);
            if (wn > 100.0 * rep->tol) {
                if (n_local >= d) { rc = AIM_ERR_PRECISION; break; }
                for (int32_t i = 0; i < n; ++i) local[(size_t)n_local * (size_t)n + (size_t)i] = w[i] / wn;
                ++n_local;
            }
        }
        if (rc != AIM_OK) break;
        if (n_local != d) { rc = AIM_ERR_PRECISION; break; }
        for (int32_t g = 0; g < rep->n_ops && rc == AIM_OK; ++g) {
            double tr = 0.0;
            const double *Ug = U + (size_t)g * nn;
            for (int32_t a = 0; a < d; ++a) {
                const double *ba = local + (size_t)a * (size_t)n;
                for (int32_t i = 0; i < n; ++i) {
                    double s = 0.0;
                    for (int32_t j = 0; j < n; ++j) s += Ug[(size_t)i * (size_t)n + (size_t)j] * ba[j];
                    w[i] = s;
                }
                double proj_norm = 0.0;
                for (int32_t b = 0; b < d; ++b) {
                    const double *bb = local + (size_t)b * (size_t)n;
                    double dot = 0.0;
                    for (int32_t i = 0; i < n; ++i) dot += bb[i] * w[i];
                    if (a == b) tr += dot;
                    proj_norm += dot * dot;
                }
                const double leak2 = fmax(0.0, sym_rep_frob(w, (size_t)n) * sym_rep_frob(w, (size_t)n) - proj_norm);
                defect = fmax(defect, sqrt(leak2));
            }
            defect = fmax(defect, fabs(tr - rep->irrep[irrep].chi[g]));
            if (defect > 1000.0 * rep->tol) rc = AIM_ERR_PRECISION;
        }
        if (rc == AIM_OK) ++copies;
    }
    if (rc == AIM_OK && copies != expected) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) {
        *n_copies_out = copies;
        if (residual_out) *residual_out = defect;
    }
    free(P); free(v); free(w);
    return rc;
}

static int32_t sym_rep_mask_indices(uint32_t mask, int32_t n_orb, int32_t idx[32])
{
    int32_t n = 0;
    for (int32_t i = 0; i < n_orb; ++i) if ((mask >> i) & 1u) idx[n++] = i;
    return n;
}

static double sym_rep_det_minor(int32_t n_orb, int32_t n_occ, const int32_t *out_idx, const int32_t *in_idx, const double *U)
{
    if (n_occ == 0) return 1.0;
    double A[32 * 32];
    double det = 1.0;
    for (int32_t i = 0; i < n_occ; ++i)
        for (int32_t j = 0; j < n_occ; ++j)
            A[(size_t)i * (size_t)n_occ + (size_t)j] = U[(size_t)out_idx[i] * (size_t)n_orb + (size_t)in_idx[j]];
    for (int32_t k = 0; k < n_occ; ++k) {
        int32_t pivot = k;
        for (int32_t i = k + 1; i < n_occ; ++i)
            if (fabs(A[(size_t)i * (size_t)n_occ + (size_t)k]) > fabs(A[(size_t)pivot * (size_t)n_occ + (size_t)k])) pivot = i;
        const double p = A[(size_t)pivot * (size_t)n_occ + (size_t)k];
        if (fabs(p) <= DBL_MIN) return 0.0;
        if (pivot != k) {
            for (int32_t j = k; j < n_occ; ++j) {
                const double x = A[(size_t)k * (size_t)n_occ + (size_t)j];
                A[(size_t)k * (size_t)n_occ + (size_t)j] = A[(size_t)pivot * (size_t)n_occ + (size_t)j];
                A[(size_t)pivot * (size_t)n_occ + (size_t)j] = x;
            }
            det = -det;
        }
        const double diag = A[(size_t)k * (size_t)n_occ + (size_t)k];
        det *= diag;
        for (int32_t i = k + 1; i < n_occ; ++i) {
            const double f = A[(size_t)i * (size_t)n_occ + (size_t)k] / diag;
            for (int32_t j = k + 1; j < n_occ; ++j) A[(size_t)i * (size_t)n_occ + (size_t)j] -= f * A[(size_t)k * (size_t)n_occ + (size_t)j];
        }
    }
    return det;
}

static int32_t sym_rep_matrix_orthogonal(int32_t n, const double *U, double tol)
{
    if (n < 1 || n > 32 || !U) return AIM_ERR_ARG;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double s = 0.0;
            for (int32_t k = 0; k < n; ++k) s += U[(size_t)k * (size_t)n + (size_t)i] * U[(size_t)k * (size_t)n + (size_t)j];
            if (!isfinite(s) || fabs(s - (i == j ? 1.0 : 0.0)) > tol) return AIM_ERR_PRECISION;
        }
    }
    return AIM_OK;
}

static int32_t sym_rep_ci_action_impl(
    int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const double *U, const double *c_in, double *c_out)
{
    int32_t aidx[32], bidx[32], aj[32], bj[32];
    if (n_orb < 32) {
        const uint32_t allowed = (UINT32_C(1) << (uint32_t)n_orb) - UINT32_C(1);
        for (int32_t i = 0; i < n_det; ++i) if ((det_a[i] & ~allowed) || (det_b[i] & ~allowed)) return AIM_ERR_ARG;
    }
    int32_t na = sym_rep_mask_indices(det_a[0], n_orb, aidx);
    int32_t nb = sym_rep_mask_indices(det_b[0], n_orb, bidx);
    for (int32_t i = 0; i < n_det; ++i) {
        if (sym_rep_mask_indices(det_a[i], n_orb, aj) != na || sym_rep_mask_indices(det_b[i], n_orb, bj) != nb) return AIM_ERR_UNSUPPORTED;
        for (int32_t j = 0; j < i; ++j) if (det_a[i] == det_a[j] && det_b[i] == det_b[j]) return AIM_ERR_ARG;
        if (!isfinite(c_in[i])) return AIM_ERR_ARG;
    }
    memset(c_out, 0, (size_t)n_det * sizeof(double));
    for (int32_t jout = 0; jout < n_det; ++jout) {
        (void)sym_rep_mask_indices(det_a[jout], n_orb, aj);
        (void)sym_rep_mask_indices(det_b[jout], n_orb, bj);
        double sum = 0.0;
        for (int32_t iin = 0; iin < n_det; ++iin) {
            const int32_t nia = sym_rep_mask_indices(det_a[iin], n_orb, aidx);
            const int32_t nib = sym_rep_mask_indices(det_b[iin], n_orb, bidx);
            const double da = sym_rep_det_minor(n_orb, nia, aj, aidx, U);
            if (da == 0.0) continue;
            const double db = sym_rep_det_minor(n_orb, nib, bj, bidx, U);
            sum += da * db * c_in[iin];
        }
        c_out[jout] = sum;
        if (!isfinite(sum)) return AIM_ERR_PRECISION;
    }
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_rep_ci_action(
    int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const double *U, const double *c_in, double *c_out)
{
    if (n_orb < 1 || n_orb > 32 || n_det < 1 || n_det > SYM_REP_CI_MAX_DET || !det_a || !det_b || !U ||
        !c_in || !c_out || c_in == c_out) return AIM_ERR_ARG;
    int32_t rc = sym_rep_matrix_orthogonal(n_orb, U, 1e-9);
    if (rc != AIM_OK) return rc;
    return sym_rep_ci_action_impl(n_orb, n_det, det_a, det_b, U, c_in, c_out);
}

static int32_t sym_rep_is_generator(const int32_t *generators, int32_t n_generator, int32_t op)
{
    for (int32_t i = 0; i < n_generator; ++i) if (generators[i] == op) return 1;
    return 0;
}

static int32_t sym_rep_ci_projector_plan_create_mode(
    const aim_sym_rep *rep, int32_t irrep, int32_t n_orb, int32_t n_det,
    const uint32_t *det_a, const uint32_t *det_b, const int32_t *orb_space,
    const double *U, int32_t component, aim_sym_rep_ci_projector_plan **plan_out)
{
    if (!plan_out) return AIM_ERR_ARG;
    *plan_out = NULL;
    if (!rep || irrep < 0 || irrep >= rep->n_irrep || n_orb < 1 || n_orb > 32 || n_det < 1 ||
        !det_a || !det_b || !U || component < -1) return AIM_ERR_ARG;
    const aim_sym_irrep_data *target = &rep->irrep[irrep];
    if (component >= target->dim) return AIM_ERR_ARG;
    if (component >= 0 && target->schur_dim != 1) return AIM_ERR_UNSUPPORTED;
    int32_t rc = sym_rep_action_check(rep, n_orb, U);
    if (rc != AIM_OK) return rc;
    aim_sym_rep_ci_projector_plan *plan = (aim_sym_rep_ci_projector_plan *)calloc(1u, sizeof(*plan));
    if (!plan) return AIM_ERR_NOMEM;
    plan->n_ops = rep->n_ops;
    plan->n_det = n_det;
    plan->coefficient = (double *)calloc((size_t)rep->n_ops, sizeof(double));
    plan->action = (aim_sym_det_action_plan **)calloc((size_t)rep->n_ops, sizeof(aim_sym_det_action_plan *));
    if (!plan->coefficient || !plan->action) {
        aim_sym_rep_ci_projector_plan_destroy(plan);
        return AIM_ERR_NOMEM;
    }
    int32_t generators[AIM_SYM_MAX_OPS], n_generator = 0;
    rc = sym_rep_generators(rep, generators, &n_generator);
    const double factor = (double)target->dim /
                          ((double)rep->n_ops * (double)(component < 0 ? target->schur_dim : 1));
    for (int32_t g = 0; g < rep->n_ops && rc == AIM_OK; ++g) {
        const double weight = (component < 0)
            ? target->chi[g]
            : target->gamma[((size_t)g * (size_t)target->dim + (size_t)component) * (size_t)target->dim + (size_t)component];
        plan->coefficient[g] = factor * weight;
        if (weight == 0.0 && !sym_rep_is_generator(generators, n_generator, g)) continue;
        rc = aim_sym_det_action_plan_create(n_orb, n_det, det_a, det_b, orb_space,
                                            U + (size_t)g * (size_t)n_orb * (size_t)n_orb, rep->tol,
                                            &plan->action[g]);
    }
    if (rc != AIM_OK) {
        aim_sym_rep_ci_projector_plan_destroy(plan);
        return rc;
    }
    *plan_out = plan;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_rep_ci_projector_plan_create(
    const aim_sym_rep *rep, int32_t irrep, int32_t n_orb, int32_t n_det,
    const uint32_t *det_a, const uint32_t *det_b, const int32_t *orb_space,
    const double *U, aim_sym_rep_ci_projector_plan **plan_out)
{
    return sym_rep_ci_projector_plan_create_mode(rep, irrep, n_orb, n_det, det_a, det_b,
                                                  orb_space, U, -1, plan_out);
}

AIM_INTERNAL int32_t aim_sym_rep_ci_component_projector_plan_create(
    const aim_sym_rep *rep, int32_t irrep, int32_t component, int32_t n_orb, int32_t n_det,
    const uint32_t *det_a, const uint32_t *det_b, const int32_t *orb_space,
    const double *U, aim_sym_rep_ci_projector_plan **plan_out)
{
    if (component < 0) {
        if (plan_out) *plan_out = NULL;
        return AIM_ERR_ARG;
    }
    return sym_rep_ci_projector_plan_create_mode(rep, irrep, n_orb, n_det, det_a, det_b,
                                                  orb_space, U, component, plan_out);
}

AIM_INTERNAL int32_t aim_sym_rep_ci_projector_plan_apply(
    const aim_sym_rep_ci_projector_plan *plan, int32_t n_vec, const double *in, double *out)
{
    if (!plan || n_vec < 1 || !in || !out || in == out) return AIM_ERR_ARG;
    size_t batch = 0;
    size_t batch_bytes = 0;
    if (!sym_rep_size_mul((size_t)n_vec, (size_t)plan->n_det, &batch) || !sym_rep_size_mul(batch, sizeof(double), &batch_bytes)) return AIM_ERR_ARG;
    memset(out, 0, batch_bytes);
    double *tmp = (double *)calloc(batch, sizeof(double));
    if (!tmp) return AIM_ERR_NOMEM;
    int32_t rc = AIM_OK;
    for (int32_t g = 0; g < plan->n_ops && rc == AIM_OK; ++g) {
        const double c = plan->coefficient[g];
        if (c == 0.0) continue;
        if (!plan->action[g]) { rc = AIM_ERR_PRECISION; break; }
        rc = aim_sym_det_action_plan_apply(plan->action[g], n_vec, in, tmp);
        if (rc == AIM_OK) for (size_t i = 0; i < batch; ++i) out[i] += c * tmp[i];
    }
    if (rc != AIM_OK) memset(out, 0, batch_bytes);
    free(tmp);
    return rc;
}

AIM_INTERNAL void aim_sym_rep_ci_projector_plan_destroy(aim_sym_rep_ci_projector_plan *plan)
{
    if (!plan) return;
    if (plan->action) for (int32_t g = 0; g < plan->n_ops; ++g) aim_sym_det_action_plan_destroy(plan->action[g]);
    free(plan->action); free(plan->coefficient); free(plan);
}

AIM_INTERNAL int32_t aim_sym_rep_ci_projector_callback(
    void *context, int32_t n_det, int32_t n_vec, const double *in, double *out)
{
    const aim_sym_rep_ci_projector_plan *plan = (const aim_sym_rep_ci_projector_plan *)context;
    if (!plan || n_det != plan->n_det) return AIM_ERR_ARG;
    return aim_sym_rep_ci_projector_plan_apply(plan, n_vec, in, out);
}

AIM_INTERNAL int32_t aim_sym_rep_ci_project_batch(
    const aim_sym_rep *rep, int32_t irrep, int32_t n_orb, int32_t n_det, const uint32_t *det_a,
    const uint32_t *det_b, const int32_t *orb_space, int32_t n_vec, const double *U,
    const double *in, double *out)
{
    if (!out || n_det < 1 || n_vec < 1 || n_det > INT32_MAX / n_vec) return AIM_ERR_ARG;
    size_t count = 0;
    size_t bytes = 0;
    if (!sym_rep_size_mul((size_t)n_det, (size_t)n_vec, &count) ||
        !sym_rep_size_mul(count, sizeof(double), &bytes)) return AIM_ERR_RANGE;
    aim_sym_rep_ci_projector_plan *plan = NULL;
    int32_t rc = aim_sym_rep_ci_projector_plan_create(rep, irrep, n_orb, n_det, det_a, det_b, orb_space, U, &plan);
    if (rc == AIM_OK) rc = aim_sym_rep_ci_projector_plan_apply(plan, n_vec, in, out);
    else memset(out, 0, bytes);
    aim_sym_rep_ci_projector_plan_destroy(plan);
    return rc;
}

static size_t sym_rep_rdm4_index(int32_t n, int32_t p, int32_t q, int32_t r, int32_t s)
{
    return (((size_t)p * (size_t)n + (size_t)q) * (size_t)n + (size_t)r) * (size_t)n + (size_t)s;
}

static void sym_rep_transform_rdm1(int32_t n, const double *U, const double *in, double *out)
{
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q) {
            double s = 0.0;
            for (int32_t a = 0; a < n; ++a)
                for (int32_t b = 0; b < n; ++b)
                    s += U[(size_t)p * (size_t)n + (size_t)a] * U[(size_t)q * (size_t)n + (size_t)b] * in[(size_t)a * (size_t)n + (size_t)b];
            out[(size_t)p * (size_t)n + (size_t)q] = s;
        }
}

static void sym_rep_transform_rdm2(int32_t n, const double *U, const double *in, double *out, double *work)
{
    const size_t n4 = (size_t)n * (size_t)n * (size_t)n * (size_t)n;
    double *a = work;
    double *b = work + n4;
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q)
            for (int32_t r = 0; r < n; ++r)
                for (int32_t s = 0; s < n; ++s) {
                    double v = 0.0;
                    for (int32_t i = 0; i < n; ++i) v += U[(size_t)p * (size_t)n + (size_t)i] * in[sym_rep_rdm4_index(n, i, q, r, s)];
                    a[sym_rep_rdm4_index(n, p, q, r, s)] = v;
                }
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q)
            for (int32_t r = 0; r < n; ++r)
                for (int32_t s = 0; s < n; ++s) {
                    double v = 0.0;
                    for (int32_t i = 0; i < n; ++i) v += U[(size_t)q * (size_t)n + (size_t)i] * a[sym_rep_rdm4_index(n, p, i, r, s)];
                    b[sym_rep_rdm4_index(n, p, q, r, s)] = v;
                }
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q)
            for (int32_t r = 0; r < n; ++r)
                for (int32_t s = 0; s < n; ++s) {
                    double v = 0.0;
                    for (int32_t i = 0; i < n; ++i) v += U[(size_t)r * (size_t)n + (size_t)i] * b[sym_rep_rdm4_index(n, p, q, i, s)];
                    a[sym_rep_rdm4_index(n, p, q, r, s)] = v;
                }
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q)
            for (int32_t r = 0; r < n; ++r)
                for (int32_t s = 0; s < n; ++s) {
                    double v = 0.0;
                    for (int32_t i = 0; i < n; ++i) v += U[(size_t)s * (size_t)n + (size_t)i] * a[sym_rep_rdm4_index(n, p, q, r, i)];
                    out[sym_rep_rdm4_index(n, p, q, r, s)] = v;
                }
}

AIM_INTERNAL int32_t aim_sym_rep_ci_multiplet_check(
    const aim_sym_rep *rep, int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const int32_t *orb_space, const double *U, int32_t n_state, const int32_t *multiplet_id,
    const int32_t *irrep_id, const int32_t *partner_id, const double *ci, double tol, double *defect_out)
{
    if (defect_out) *defect_out = 0.0;
    if (!rep || n_orb < 1 || n_orb > 32 || n_det < 1 || !det_a || !det_b || !U || n_state < 1 || n_state > 256 ||
        !multiplet_id || !irrep_id || !partner_id || !ci || !(tol > 0.0) || !isfinite(tol)) return AIM_ERR_ARG;
    int32_t rc = sym_rep_action_check(rep, n_orb, U);
    if (rc != AIM_OK) return rc;
    size_t batch = 0, batch_bytes = 0;
    if (!sym_rep_size_mul((size_t)n_state, (size_t)n_det, &batch) ||
        !sym_rep_size_mul(batch, sizeof(double), &batch_bytes)) return AIM_ERR_RANGE;
    for (size_t k = 0; k < batch; ++k) if (!isfinite(ci[k])) return AIM_ERR_ARG;
    for (int32_t s = 0; s < n_state; ++s) {
        const int32_t ir = irrep_id[s];
        if (multiplet_id[s] < 0 || ir < 0 || ir >= rep->n_irrep || partner_id[s] < 0 ||
            partner_id[s] >= rep->irrep[ir].dim) return AIM_ERR_ARG;
        uint8_t seen[SYM_REP_MAX_DIM] = {0};
        int32_t count = 0;
        for (int32_t t = 0; t < n_state; ++t) {
            if (multiplet_id[t] != multiplet_id[s]) continue;
            if (irrep_id[t] != ir || partner_id[t] < 0 || partner_id[t] >= rep->irrep[ir].dim ||
                seen[partner_id[t]]) return AIM_ERR_PRECISION;
            seen[partner_id[t]] = 1u;
            ++count;
        }
        const int32_t d = rep->irrep[ir].dim;
        if (count != d) return AIM_ERR_PRECISION;
        double norm = 0.0;
        const double *v = ci + (size_t)s * (size_t)n_det;
        for (int32_t k = 0; k < n_det; ++k) norm += v[k] * v[k];
        if (!isfinite(norm) || fabs(sqrt(norm) - 1.0) > tol) return AIM_ERR_PRECISION;
        for (int32_t t = 0; t < s; ++t) {
            if (multiplet_id[t] != multiplet_id[s]) continue;
            double dot = 0.0;
            const double *w = ci + (size_t)t * (size_t)n_det;
            for (int32_t k = 0; k < n_det; ++k) dot += v[k] * w[k];
            if (!isfinite(dot) || fabs(dot) > tol) return AIM_ERR_PRECISION;
        }
    }
    double *transformed = (double *)malloc(batch_bytes);
    if (!transformed) return AIM_ERR_NOMEM;
    int32_t generators[AIM_SYM_MAX_OPS], n_generator = 0;
    rc = sym_rep_generators(rep, generators, &n_generator);
    double defect = 0.0;
    for (int32_t gi = 0; gi < n_generator && rc == AIM_OK; ++gi) {
        const int32_t g = generators[gi];
        aim_sym_det_action_plan *action = NULL;
        rc = aim_sym_det_action_plan_create(n_orb, n_det, det_a, det_b, orb_space,
                                            U + (size_t)g * (size_t)n_orb * (size_t)n_orb, rep->tol, &action);
        if (rc == AIM_OK) rc = aim_sym_det_action_plan_apply(action, n_state, ci, transformed);
        if (rc == AIM_OK) {
            for (int32_t s = 0; s < n_state && rc == AIM_OK; ++s) {
                const int32_t ir = irrep_id[s];
                const int32_t d = rep->irrep[ir].dim;
                const int32_t c = partner_id[s];
                double residual2 = 0.0, target2 = 0.0;
                for (int32_t k = 0; k < n_det; ++k) {
                    double target = 0.0;
                    for (int32_t t = 0; t < n_state; ++t) {
                        if (multiplet_id[t] != multiplet_id[s]) continue;
                        const int32_t r = partner_id[t];
                        const double gamma = rep->irrep[ir].gamma[
                            ((size_t)g * (size_t)d + (size_t)r) * (size_t)d + (size_t)c];
                        target += gamma * ci[(size_t)t * (size_t)n_det + (size_t)k];
                    }
                    const double delta = transformed[(size_t)s * (size_t)n_det + (size_t)k] - target;
                    residual2 += delta * delta;
                    target2 += target * target;
                }
                const double rel = sqrt(residual2) / fmax(1.0, sqrt(target2));
                defect = fmax(defect, rel);
                if (!isfinite(rel) || rel > tol) rc = AIM_ERR_PRECISION;
            }
        }
        aim_sym_det_action_plan_destroy(action);
    }
    if (defect_out) *defect_out = defect;
    free(transformed);
    return rc;
}

AIM_INTERNAL int32_t aim_sym_rep_multiplet_check(
    const aim_sym_rep *rep, int32_t n, const double *U, int32_t n_state, const int32_t *multiplet_id,
    const int32_t *irrep_id, const int32_t *partner_id, const double *energy, const double *weight,
    const double *rdm1, const double *rdm2, double tol, double *defect_out)
{
    if (defect_out) *defect_out = 0.0;
    if (!rep || n < 1 || n > 16 || n_state < 1 || n_state > 256 || !multiplet_id || !irrep_id || !partner_id ||
        !energy || !weight || !rdm1 || !rdm2 || !(tol > 0.0) || !isfinite(tol)) return AIM_ERR_ARG;
    int32_t rc = sym_rep_action_check(rep, n, U);
    if (rc != AIM_OK) return rc;
    double defect = 0.0, wsum = 0.0;
    for (int32_t s = 0; s < n_state; ++s) {
        if (multiplet_id[s] < 0 || irrep_id[s] < 0 || irrep_id[s] >= rep->n_irrep || partner_id[s] < 0 ||
            !isfinite(energy[s]) || !isfinite(weight[s]) || !(weight[s] > 0.0)) return AIM_ERR_ARG;
        wsum += weight[s];
        int32_t count = 0;
        double e_min = energy[s], e_max = energy[s], w_min = weight[s], w_max = weight[s];
        for (int32_t t = 0; t < n_state; ++t) {
            if (multiplet_id[t] != multiplet_id[s]) continue;
            if (irrep_id[t] != irrep_id[s]) return AIM_ERR_PRECISION;
            ++count;
            e_min = fmin(e_min, energy[t]); e_max = fmax(e_max, energy[t]);
            w_min = fmin(w_min, weight[t]); w_max = fmax(w_max, weight[t]);
            if (t != s && partner_id[t] == partner_id[s]) return AIM_ERR_PRECISION;
        }
        if (count != rep->irrep[irrep_id[s]].dim || partner_id[s] >= count) return AIM_ERR_PRECISION;
        const double escale = fmax(1.0, fmax(fabs(e_min), fabs(e_max)));
        const double wscale = fmax(fabs(w_min), fabs(w_max));
        defect = fmax(defect, (e_max - e_min) / escale);
        defect = fmax(defect, wscale > 0.0 ? (w_max - w_min) / wscale : 0.0);
        if (e_max - e_min > tol * escale || w_max - w_min > tol * wscale) return AIM_ERR_PRECISION;
    }
    if (fabs(wsum - 1.0) > tol) return AIM_ERR_PRECISION;
    const size_t n2 = (size_t)n * (size_t)n;
    size_t n4 = 0, all1 = 0, all2 = 0;
    if (!sym_rep_size_mul(n2, n2, &n4) || !sym_rep_size_mul((size_t)n_state, n2, &all1) ||
        !sym_rep_size_mul((size_t)n_state, n4, &all2)) return AIM_ERR_ARG;
    (void)all1; (void)all2;
    for (size_t k = 0; k < all1; ++k) if (!isfinite(rdm1[k])) return AIM_ERR_ARG;
    for (size_t k = 0; k < all2; ++k) if (!isfinite(rdm2[k])) return AIM_ERR_ARG;
    double *avg1 = (double *)calloc(n2, sizeof(double));
    double *trans1 = (double *)calloc(n2, sizeof(double));
    double *avg2 = (double *)calloc(n4, sizeof(double));
    double *trans2 = (double *)calloc(n4, sizeof(double));
    size_t work_n = 0;
    if (!sym_rep_size_mul(n4, 2u, &work_n)) { free(avg1); free(trans1); free(avg2); free(trans2); return AIM_ERR_ARG; }
    double *work = (double *)calloc(work_n, sizeof(double));
    if (!avg1 || !trans1 || !avg2 || !trans2 || !work) {
        free(avg1); free(trans1); free(avg2); free(trans2); free(work); return AIM_ERR_NOMEM;
    }
    for (int32_t s = 0; s < n_state; ++s) {
        for (size_t k = 0; k < n2; ++k) avg1[k] += weight[s] * rdm1[(size_t)s * n2 + k];
        for (size_t k = 0; k < n4; ++k) avg2[k] += weight[s] * rdm2[(size_t)s * n4 + k];
    }
    const double scale1 = sym_rep_max_abs(avg1, n2);
    const double scale2 = sym_rep_max_abs(avg2, n4);
    int32_t generators[AIM_SYM_MAX_OPS], n_generator = 0;
    rc = sym_rep_generators(rep, generators, &n_generator);
    for (int32_t gi = 0; gi < n_generator && rc == AIM_OK; ++gi) {
        const double *Ug = U + (size_t)generators[gi] * n2;
        sym_rep_transform_rdm1(n, Ug, avg1, trans1);
        for (size_t k = 0; k < n2; ++k) {
            const double d = fabs(trans1[k] - avg1[k]);
            const double rel = scale1 > 0.0 ? d / scale1 : d;
            defect = fmax(defect, rel);
            if (rel > tol) rc = AIM_ERR_PRECISION;
        }
        sym_rep_transform_rdm2(n, Ug, avg2, trans2, work);
        for (size_t k = 0; k < n4; ++k) {
            const double d = fabs(trans2[k] - avg2[k]);
            const double rel = scale2 > 0.0 ? d / scale2 : d;
            defect = fmax(defect, rel);
            if (rel > tol) rc = AIM_ERR_PRECISION;
        }
    }
    if (defect_out) *defect_out = defect;
    free(avg1); free(trans1); free(avg2); free(trans2); free(work);
    return rc;
}

AIM_INTERNAL int32_t aim_sym_rep_ci_bundle_check(
    const aim_sym_rep *rep, int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const int32_t *orb_space, const double *U, int32_t irrep, int32_t n_state,
    const double *ci, const double *energy, const double *weight,
    const double *rdm1, const double *rdm2, double tol, double *defect_out)
{
    if (defect_out) *defect_out = 0.0;
    if (!rep || n_orb < 1 || n_orb > 16 || n_det < 1 || n_det > SYM_REP_CI_BUNDLE_MAX_DET || !det_a || !det_b || !U ||
        irrep < 0 || irrep >= rep->n_irrep || n_state != rep->irrep[irrep].dim || n_state < 1 ||
        n_state > SYM_REP_MAX_DIM || !ci || !energy || !weight || !rdm1 || !rdm2 ||
        !(tol > 0.0) || !isfinite(tol)) return AIM_ERR_ARG;
    int32_t rc = sym_rep_action_check(rep, n_orb, U);
    if (rc != AIM_OK) return rc;
    const size_t nd = (size_t)n_det, ns = (size_t)n_state, no = (size_t)n_orb;
    const size_t n2 = no * no, n4 = n2 * n2;
    size_t ci_count = 0u, rdm1_count = 0u, rdm2_count = 0u, root_action_count = 0u;
    if (!sym_rep_size_mul(ns, nd, &ci_count) || !sym_rep_size_mul(ns, n2, &rdm1_count) ||
        !sym_rep_size_mul(ns, n4, &rdm2_count) ||
        !sym_rep_size_mul((size_t)rep->n_ops, ns * ns, &root_action_count) ||
        ci_count > SIZE_MAX / sizeof(double) || rdm1_count > SIZE_MAX / sizeof(double) ||
        rdm2_count > SIZE_MAX / sizeof(double) || root_action_count > SIZE_MAX / sizeof(double))
        return AIM_ERR_RANGE;

    double defect = 0.0;
    double e_min = energy[0], e_max = energy[0];
    double w_min = weight[0], w_max = weight[0], weight_sum = 0.0;
    for (size_t row = 0u; row < ns; ++row) {
        if (!isfinite(energy[row]) || !isfinite(weight[row]) || !(weight[row] > 0.0)) return AIM_ERR_ARG;
        e_min = fmin(e_min, energy[row]); e_max = fmax(e_max, energy[row]);
        w_min = fmin(w_min, weight[row]); w_max = fmax(w_max, weight[row]);
        weight_sum += weight[row];
        for (size_t k = 0u; k < nd; ++k) if (!isfinite(ci[row * nd + k])) return AIM_ERR_ARG;
        for (size_t k = 0u; k < n2; ++k) if (!isfinite(rdm1[row * n2 + k])) return AIM_ERR_ARG;
        for (size_t k = 0u; k < n4; ++k) if (!isfinite(rdm2[row * n4 + k])) return AIM_ERR_ARG;
        double norm2 = 0.0;
        for (size_t k = 0u; k < nd; ++k) norm2 += ci[row * nd + k] * ci[row * nd + k];
        defect = fmax(defect, fabs(norm2 - 1.0));
        if (fabs(norm2 - 1.0) > tol) return AIM_ERR_PRECISION;
        for (size_t prior = 0u; prior < row; ++prior) {
            double dot = 0.0;
            for (size_t k = 0u; k < nd; ++k) dot += ci[row * nd + k] * ci[prior * nd + k];
            defect = fmax(defect, fabs(dot));
            if (fabs(dot) > tol) return AIM_ERR_PRECISION;
        }
    }
    const double energy_scale = fmax(1.0, fmax(fabs(e_min), fabs(e_max)));
    const double weight_scale = fmax(fabs(w_min), fabs(w_max));
    defect = fmax(defect, (e_max - e_min) / energy_scale);
    defect = fmax(defect, (w_max - w_min) / weight_scale);
    if (e_max - e_min > tol * energy_scale || w_max - w_min > tol * weight_scale ||
        fabs(weight_sum - 1.0) > tol) return AIM_ERR_PRECISION;

    double *root_rep = (double *)calloc(root_action_count, sizeof(double));
    double *transformed = (double *)malloc(ci_count * sizeof(double));
    double *reconstructed = (double *)calloc(nd, sizeof(double));
    if (!root_rep || !transformed || !reconstructed) {
        free(root_rep); free(transformed); free(reconstructed);
        return AIM_ERR_NOMEM;
    }
    const size_t orbital_action_size = no * no;
    for (int32_t op = 0; op < rep->n_ops && rc == AIM_OK; ++op) {
        aim_sym_det_action_plan *action = NULL;
        rc = aim_sym_det_action_plan_create(n_orb, n_det, det_a, det_b, orb_space,
            U + (size_t)op * orbital_action_size, rep->tol, &action);
        if (rc == AIM_OK) rc = aim_sym_det_action_plan_apply(action, n_state, ci, transformed);
        if (rc == AIM_OK) {
            double trace = 0.0;
            for (size_t col = 0u; col < ns; ++col) {
                double residual2 = 0.0, target2 = 0.0;
                memset(reconstructed, 0, nd * sizeof(double));
                for (size_t row = 0u; row < ns; ++row) {
                    double coefficient = 0.0;
                    for (size_t k = 0u; k < nd; ++k)
                        coefficient += ci[row * nd + k] * transformed[col * nd + k];
                    root_rep[((size_t)op * ns + row) * ns + col] = coefficient;
                    if (row == col) trace += coefficient;
                    for (size_t k = 0u; k < nd; ++k) reconstructed[k] += coefficient * ci[row * nd + k];
                }
                for (size_t k = 0u; k < nd; ++k) {
                    const double delta = transformed[col * nd + k] - reconstructed[k];
                    residual2 += delta * delta;
                    target2 += transformed[col * nd + k] * transformed[col * nd + k];
                }
                const double leakage = sqrt(residual2) / fmax(1.0, sqrt(target2));
                defect = fmax(defect, leakage);
                if (!isfinite(leakage) || leakage > tol) rc = AIM_ERR_PRECISION;
            }
            defect = fmax(defect, fabs(trace - rep->irrep[irrep].chi[op]));
            if (!isfinite(trace) || fabs(trace - rep->irrep[irrep].chi[op]) > tol) rc = AIM_ERR_PRECISION;
        }
        aim_sym_det_action_plan_destroy(action);
    }
    for (int32_t g = 0; g < rep->n_ops && rc == AIM_OK; ++g) {
        const double *Rg = root_rep + (size_t)g * ns * ns;
        for (int32_t row = 0; row < n_state; ++row)
            for (int32_t col = 0; col < n_state; ++col) {
                double dot = 0.0;
                for (int32_t k = 0; k < n_state; ++k)
                    dot += Rg[(size_t)k * ns + (size_t)row] * Rg[(size_t)k * ns + (size_t)col];
                const double delta = fabs(dot - (row == col ? 1.0 : 0.0));
                defect = fmax(defect, delta);
                if (delta > tol) rc = AIM_ERR_PRECISION;
            }
        for (int32_t h = 0; h < rep->n_ops && rc == AIM_OK; ++h) {
            const double *Rh = root_rep + (size_t)h * ns * ns;
            const double *Rgh = root_rep + (size_t)rep->mul[(size_t)g * (size_t)rep->n_ops + (size_t)h] * ns * ns;
            for (int32_t row = 0; row < n_state; ++row)
                for (int32_t col = 0; col < n_state; ++col) {
                    double product = 0.0;
                    for (int32_t k = 0; k < n_state; ++k)
                        product += Rg[(size_t)row * ns + (size_t)k] * Rh[(size_t)k * ns + (size_t)col];
                    const double delta = fabs(product - Rgh[(size_t)row * ns + (size_t)col]);
                    defect = fmax(defect, delta);
                    if (delta > tol) rc = AIM_ERR_PRECISION;
                }
        }
    }
    free(root_rep); free(transformed); free(reconstructed);
    if (rc != AIM_OK) { if (defect_out) *defect_out = defect; return rc; }

    double *avg1 = (double *)calloc(n2, sizeof(double));
    double *trans1 = (double *)calloc(n2, sizeof(double));
    double *avg2 = (double *)calloc(n4, sizeof(double));
    double *trans2 = (double *)calloc(n4, sizeof(double));
    size_t work_n = 0u;
    if (!sym_rep_size_mul(n4, 2u, &work_n) || work_n > SIZE_MAX / sizeof(double)) {
        free(avg1); free(trans1); free(avg2); free(trans2);
        return AIM_ERR_RANGE;
    }
    double *work = (double *)calloc(work_n, sizeof(double));
    if (!avg1 || !trans1 || !avg2 || !trans2 || !work) {
        free(avg1); free(trans1); free(avg2); free(trans2); free(work);
        return AIM_ERR_NOMEM;
    }
    for (size_t row = 0u; row < ns; ++row) {
        for (size_t k = 0u; k < n2; ++k) avg1[k] += weight[row] * rdm1[row * n2 + k];
        for (size_t k = 0u; k < n4; ++k) avg2[k] += weight[row] * rdm2[row * n4 + k];
    }
    const double scale1 = sym_rep_max_abs(avg1, n2), scale2 = sym_rep_max_abs(avg2, n4);
    for (int32_t op = 0; op < rep->n_ops && rc == AIM_OK; ++op) {
        const double *Ug = U + (size_t)op * orbital_action_size;
        sym_rep_transform_rdm1(n_orb, Ug, avg1, trans1);
        for (size_t k = 0u; k < n2; ++k) {
            const double delta = fabs(trans1[k] - avg1[k]);
            const double rel = scale1 > 0.0 ? delta / scale1 : delta;
            defect = fmax(defect, rel);
            if (!isfinite(rel) || rel > tol) rc = AIM_ERR_PRECISION;
        }
        sym_rep_transform_rdm2(n_orb, Ug, avg2, trans2, work);
        for (size_t k = 0u; k < n4; ++k) {
            const double delta = fabs(trans2[k] - avg2[k]);
            const double rel = scale2 > 0.0 ? delta / scale2 : delta;
            defect = fmax(defect, rel);
            if (!isfinite(rel) || rel > tol) rc = AIM_ERR_PRECISION;
        }
    }
    if (defect_out) *defect_out = defect;
    free(avg1); free(trans1); free(avg2); free(trans2); free(work);
    return rc;
}
