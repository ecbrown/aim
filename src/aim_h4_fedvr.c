/*
 * aim_h4_fedvr.c -- Experimental Td-adapted spatial spectral elements
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define AIM_H4_FEDVR_MAX_ORDER 6
#define AIM_H4_FEDVR_NOPS 24
#define AIM_H4_FEDVR_MAX_RAW 16000
#define AIM_H4_FEDVR_MAX_QUAD_WORK_BYTES (32u * 1024u * 1024u)

typedef struct aim_h4_td_operation {
    int8_t permutation[3];
    int8_t sign[3];
} aim_h4_td_operation;

typedef struct aim_h4_local_cell {
    int32_t element[3];
    double lo[3], hi[3];
    int32_t n_local;
    int32_t n_raw_local;
    int32_t *local_basis;
    int32_t *raw_slot;
    double *raw_coefficient;
} aim_h4_local_cell;

typedef struct aim_h4_cell_quad {
    const aim_ctx *ctx;
    const aim_h4_fedvr_space *space;
    const aim_h4_fedvr_options *options;
    const double *charges;
    const double *centres;
    int32_t n_centres;
    int32_t n_local;
    int32_t n_component;
    const int32_t *local_basis;
    const int32_t *raw_slot;
    const double *raw_coefficient;
    const aim_h4_local_cell *cell;
    const double (*shape_coeff)[AIM_H4_FEDVR_MAX_ORDER + 1];
    int32_t element[3];
    double lo[3], hi[3];
    int32_t mode;              /* 0 Cartesian, 1 singular-cusp Duffy pyramid */
    int32_t centre_index;
    int32_t pivot_axis;
    double corner[3];
    double direction[3];
    double outer_u, outer_v;
    double *line_values;
    double *phi;
    double inner_error_max;
    int64_t inner_evaluations;
} aim_h4_cell_quad;

static int aim_h4_double_compare(const void *left, const void *right)
{
    const double a = *(const double *)left;
    const double b = *(const double *)right;
    return (a < b) ? -1 : (a > b) ? 1 : 0;
}

static size_t aim_h4_raw_index(int32_t i, int32_t j, int32_t k, int32_t n)
{
    return ((size_t)i * (size_t)n + (size_t)j) * (size_t)n + (size_t)k;
}

static int32_t aim_h4_td_operations(aim_h4_td_operation ops[AIM_H4_FEDVR_NOPS])
{
    static const int8_t permutations[6][3] = {
        {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}
    };
    int32_t count = 0;
    for (int32_t p = 0; p < 6; ++p) {
        for (int32_t mask = 0; mask < 8; ++mask) {
            const int8_t sx = (mask & 1) ? -1 : 1;
            const int8_t sy = (mask & 2) ? -1 : 1;
            const int8_t sz = (mask & 4) ? -1 : 1;
            if (sx * sy * sz != 1) continue;
            for (int32_t axis = 0; axis < 3; ++axis)
                ops[count].permutation[axis] = permutations[p][axis];
            ops[count].sign[0] = sx;
            ops[count].sign[1] = sy;
            ops[count].sign[2] = sz;
            ++count;
        }
    }
    return count;
}

static int32_t aim_h4_transform_raw(
    const aim_h4_td_operation *op, int32_t i, int32_t j, int32_t k, int32_t n)
{
    const int32_t input[3] = {i, j, k};
    int32_t output[3] = {0, 0, 0};
    for (int32_t axis = 0; axis < 3; ++axis) {
        const int32_t x = input[(int32_t)op->permutation[axis]];
        output[axis] = (op->sign[axis] > 0) ? x : n - 1 - x;
    }
    return (int32_t)aim_h4_raw_index(output[0], output[1], output[2], n);
}

static int32_t aim_h4_build_knots(
    const aim_h4_fedvr_options *options, int32_t n_centres, const double *centres,
    int32_t *n_knots_out, double **knots_out)
{
    if (n_knots_out) *n_knots_out = 0;
    if (knots_out) *knots_out = NULL;
    if (!options || !n_knots_out || !knots_out || n_centres < 1 || !centres) return AIM_ERR_ARG;
    const int32_t refinement = options->cusp_refinement_level;
    if ((size_t)n_centres > (SIZE_MAX - 3u) / 3u) return AIM_ERR_RANGE;
    const size_t max_base = 3u + 3u * (size_t)n_centres;
    if (max_base > SIZE_MAX / sizeof(double) ||
        max_base > SIZE_MAX / ((size_t)(2 * refinement + 1) * sizeof(double))) return AIM_ERR_RANGE;
    double *base = (double *)malloc(max_base * sizeof(double));
    if (!base) return AIM_ERR_NOMEM;
    size_t n_base = 0u;
    const double L = options->half_width_y;
    base[n_base++] = -L;
    base[n_base++] = 0.0;
    base[n_base++] = L;
    for (int32_t c = 0; c < n_centres; ++c)
        for (int32_t axis = 0; axis < 3; ++axis) base[n_base++] = centres[3 * (size_t)c + (size_t)axis];
    qsort(base, n_base, sizeof(double), aim_h4_double_compare);
    size_t unique = 0u;
    for (size_t i = 0u; i < n_base; ++i) {
        if (unique == 0u || fabs(base[i] - base[unique - 1u]) > 64.0 * DBL_EPSILON * fmax(1.0, L))
            base[unique++] = base[i];
    }
    const size_t per_centre = 6u * (size_t)refinement;
    if (per_centre > 0u && (size_t)n_centres > (SIZE_MAX - unique) / per_centre) {
        free(base); return AIM_ERR_RANGE;
    }
    const size_t max_all = unique + (size_t)n_centres * per_centre;
    if (max_all > SIZE_MAX / sizeof(double)) { free(base); return AIM_ERR_RANGE; }
    double *all = (double *)malloc(max_all * sizeof(double));
    if (!all) { free(base); return AIM_ERR_NOMEM; }
    size_t n_all = 0u;
    for (size_t i = 0u; i < unique; ++i) all[n_all++] = base[i];
    for (int32_t c = 0; c < n_centres; ++c) {
        for (int32_t axis = 0; axis < 3; ++axis) {
            const double x = centres[3 * (size_t)c + (size_t)axis];
            size_t pos = 0u;
            while (pos < unique && base[pos] < x) ++pos;
            if (pos == 0u || pos >= unique || fabs(base[pos] - x) > 64.0 * DBL_EPSILON * fmax(1.0, L)) {
                free(base); free(all); return AIM_ERR_UNSUPPORTED;
            }
            const double left = x - base[pos - 1u];
            const double right = base[pos + 1u] - x;
            for (int32_t level = 1; level <= refinement; ++level) {
                const double scale = ldexp(1.0, -level);
                all[n_all++] = x - scale * left;
                all[n_all++] = x + scale * right;
            }
        }
    }
    free(base);
    qsort(all, n_all, sizeof(double), aim_h4_double_compare);
    unique = 0u;
    for (size_t i = 0u; i < n_all; ++i) {
        if (unique == 0u || fabs(all[i] - all[unique - 1u]) > 64.0 * DBL_EPSILON * fmax(1.0, L))
            all[unique++] = all[i];
    }
    if (unique < 3u || unique - 1u > (size_t)INT32_MAX) { free(all); return AIM_ERR_RANGE; }
    for (size_t i = 0u; i < unique; ++i) {
        if (!isfinite(all[i]) || all[i] < -L || all[i] > L) { free(all); return AIM_ERR_PRECISION; }
    }
    *n_knots_out = (int32_t)unique;
    *knots_out = all;
    return AIM_OK;
}

static void aim_h4_poly_multiply(
    int32_t da, const double *a, int32_t db, const double *b, double *out)
{
    const int32_t degree = da + db;
    memset(out, 0, (size_t)(degree + 1) * sizeof(double));
    for (int32_t i = 0; i <= da; ++i)
        for (int32_t j = 0; j <= db; ++j) out[i + j] += a[i] * b[j];
}

static int32_t aim_h4_poly_derivative(int32_t degree, const double *p, double *out)
{
    if (degree <= 0) { out[0] = 0.0; return 0; }
    for (int32_t i = 1; i <= degree; ++i) out[i - 1] = (double)i * p[i];
    return degree - 1;
}

static double aim_h4_poly_integral_symmetric(int32_t degree, const double *p)
{
    double value = 0.0;
    for (int32_t i = 0; i <= degree; i += 2) value += 2.0 * p[i] / (double)(i + 1);
    return value;
}

static void aim_h4_lagrange_polynomials(int32_t degree, double poly[AIM_H4_FEDVR_MAX_ORDER + 1][AIM_H4_FEDVR_MAX_ORDER + 1])
{
    double node[AIM_H4_FEDVR_MAX_ORDER + 1];
    for (int32_t i = 0; i <= degree; ++i)
        node[i] = -cos(3.14159265358979323846264338327950288 * (double)i / (double)degree);
    for (int32_t a = 0; a <= degree; ++a) {
        double work[AIM_H4_FEDVR_MAX_ORDER + 1] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int32_t current = 0;
        double denom = 1.0;
        for (int32_t b = 0; b <= degree; ++b) if (b != a) {
            double next[AIM_H4_FEDVR_MAX_ORDER + 1] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            for (int32_t i = 0; i <= current; ++i) {
                next[i] -= node[b] * work[i];
                next[i + 1] += work[i];
            }
            denom *= node[a] - node[b];
            ++current;
            memcpy(work, next, sizeof(work));
        }
        for (int32_t i = 0; i <= degree; ++i) poly[a][i] = work[i] / denom;
    }
}

static int32_t aim_h4_assemble_1d(
    int32_t degree, int32_t n_elements, const double *knots,
    double **mass_out, double **stiffness_out, double **dilation_out, double **dilation_gram_out)
{
    if (!mass_out || !stiffness_out || !dilation_out || !dilation_gram_out || !knots ||
        degree < 2 || degree > AIM_H4_FEDVR_MAX_ORDER || n_elements < 1) return AIM_ERR_ARG;
    *mass_out = *stiffness_out = *dilation_out = *dilation_gram_out = NULL;
    const int32_t n = degree * n_elements - 1;
    if (n < 1 || (size_t)n > SIZE_MAX / (size_t)n / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nn = (size_t)n * (size_t)n;
    double *M = (double *)calloc(nn, sizeof(double));
    double *K = (double *)calloc(nn, sizeof(double));
    double *B = (double *)calloc(nn, sizeof(double));
    double *C = (double *)calloc(nn, sizeof(double));
    if (!M || !K || !B || !C) { free(M); free(K); free(B); free(C); return AIM_ERR_NOMEM; }
    double L[AIM_H4_FEDVR_MAX_ORDER + 1][AIM_H4_FEDVR_MAX_ORDER + 1] = {{0.0}};
    aim_h4_lagrange_polynomials(degree, L);
    for (int32_t e = 0; e < n_elements; ++e) {
        const double half = 0.5 * (knots[e + 1] - knots[e]);
        const double mid = 0.5 * (knots[e + 1] + knots[e]);
        if (!(half > 0.0) || !isfinite(half)) { free(M); free(K); free(B); free(C); return AIM_ERR_PRECISION; }
        const int32_t full_n = degree * n_elements + 1;
        for (int32_t a = 0; a <= degree; ++a) {
            const int32_t ga = e * degree + a;
            if (ga == 0 || ga == full_n - 1) continue;
            const int32_t ia = ga - 1;
            double dLa[AIM_H4_FEDVR_MAX_ORDER] = {0.0};
            const int32_t dda = aim_h4_poly_derivative(degree, L[a], dLa);
            for (int32_t b = 0; b <= degree; ++b) {
                const int32_t gb = e * degree + b;
                if (gb == 0 || gb == full_n - 1) continue;
                const int32_t ib = gb - 1;
                double dLb[AIM_H4_FEDVR_MAX_ORDER] = {0.0};
                const int32_t ddb = aim_h4_poly_derivative(degree, L[b], dLb);
                double poly[AIM_H4_FEDVR_MAX_ORDER * 2 + 3] = {0.0};
                aim_h4_poly_multiply(degree, L[a], degree, L[b], poly);
                M[(size_t)ia * (size_t)n + (size_t)ib] += half * aim_h4_poly_integral_symmetric(2 * degree, poly);
                aim_h4_poly_multiply(dda, dLa, ddb, dLb, poly);
                K[(size_t)ia * (size_t)n + (size_t)ib] += (1.0 / half) * aim_h4_poly_integral_symmetric(dda + ddb, poly);
                double product[AIM_H4_FEDVR_MAX_ORDER * 2 + 3] = {0.0};
                aim_h4_poly_multiply(degree, L[a], ddb, dLb, product);
                const int32_t product_degree = degree + ddb;
                for (int32_t i = 0; i <= product_degree + 1; ++i) {
                    double value = 0.0;
                    if (i <= product_degree) value += mid * product[i];
                    if (i > 0) value += half * product[i - 1];
                    poly[i] = value;
                }
                B[(size_t)ia * (size_t)n + (size_t)ib] += aim_h4_poly_integral_symmetric(degree + ddb + 1, poly);
                aim_h4_poly_multiply(dda, dLa, ddb, dLb, product);
                double xpoly[AIM_H4_FEDVR_MAX_ORDER * 2 + 3] = {mid * mid, 2.0 * mid * half, half * half};
                aim_h4_poly_multiply(dda + ddb, product, 2, xpoly, poly);
                C[(size_t)ia * (size_t)n + (size_t)ib] += (1.0 / half) * aim_h4_poly_integral_symmetric(dda + ddb + 2, poly);
            }
        }
    }
    *mass_out = M;
    *stiffness_out = K;
    *dilation_out = B;
    *dilation_gram_out = C;
    return AIM_OK;
}

static int32_t aim_h4_centres_td_check(
    int32_t n_centres, const double *charges, const double *centres,
    const aim_h4_td_operation ops[AIM_H4_FEDVR_NOPS], double *residual_out)
{
    if (residual_out) *residual_out = INFINITY;
    if (n_centres < 1 || !charges || !centres || !ops || !residual_out) return AIM_ERR_ARG;
    double residual = 0.0;
    for (int32_t g = 0; g < AIM_H4_FEDVR_NOPS; ++g) {
        for (int32_t a = 0; a < n_centres; ++a) {
            double image[3];
            for (int32_t axis = 0; axis < 3; ++axis)
                image[axis] = (double)ops[g].sign[axis] * centres[3 * (size_t)a + (size_t)ops[g].permutation[axis]];
            double best = INFINITY;
            for (int32_t b = 0; b < n_centres; ++b) {
                double defect = fabs(charges[a] - charges[b]);
                for (int32_t axis = 0; axis < 3; ++axis)
                    defect = fmax(defect, fabs(image[axis] - centres[3 * (size_t)b + (size_t)axis]));
                best = fmin(best, defect);
            }
            residual = fmax(residual, best);
        }
    }
    *residual_out = residual;
    return (residual <= 1e-12) ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

static int32_t aim_h4_knots_symmetry_check(int32_t n_knots, const double *knots,
                                            double half_width, double *residual_out)
{
    if (residual_out) *residual_out = INFINITY;
    if (n_knots < 3 || !knots || !residual_out || !(half_width > 0.0)) return AIM_ERR_ARG;
    double residual = 0.0;
    for (int32_t i = 0; i < n_knots; ++i) {
        const double reflected = knots[i] + knots[n_knots - 1 - i];
        residual = fmax(residual, fabs(reflected));
    }
    *residual_out = residual;
    return (residual <= 256.0 * DBL_EPSILON * fmax(1.0, half_width)) ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

static int32_t aim_h4_build_a1_projection(
    int32_t n_1d, int32_t *n_raw_out, int32_t *n_basis_out,
    int32_t **raw_to_a1_out, double **raw_coefficient_out, double *residual_out)
{
    if (n_raw_out) *n_raw_out = 0;
    if (n_basis_out) *n_basis_out = 0;
    if (raw_to_a1_out) *raw_to_a1_out = NULL;
    if (raw_coefficient_out) *raw_coefficient_out = NULL;
    if (residual_out) *residual_out = INFINITY;
    if (!n_raw_out || !n_basis_out || !raw_to_a1_out || !raw_coefficient_out || !residual_out || n_1d < 1)
        return AIM_ERR_ARG;
    if ((size_t)n_1d > SIZE_MAX / (size_t)n_1d / (size_t)n_1d) return AIM_ERR_RANGE;
    const size_t nraw_sz = (size_t)n_1d * (size_t)n_1d * (size_t)n_1d;
    if (nraw_sz > (size_t)AIM_H4_FEDVR_MAX_RAW || nraw_sz > (size_t)INT32_MAX) return AIM_ERR_UNSUPPORTED;
    const int32_t nraw = (int32_t)nraw_sz;
    int32_t *root = (int32_t *)malloc((size_t)nraw * sizeof(int32_t));
    int32_t *root_size = (int32_t *)calloc((size_t)nraw, sizeof(int32_t));
    int32_t *root_to_a1 = (int32_t *)malloc((size_t)nraw * sizeof(int32_t));
    int32_t *raw_to_a1 = (int32_t *)malloc((size_t)nraw * sizeof(int32_t));
    double *raw_coefficient = (double *)malloc((size_t)nraw * sizeof(double));
    if (!root || !root_size || !root_to_a1 || !raw_to_a1 || !raw_coefficient) {
        free(root); free(root_size); free(root_to_a1); free(raw_to_a1); free(raw_coefficient);
        return AIM_ERR_NOMEM;
    }
    aim_h4_td_operation ops[AIM_H4_FEDVR_NOPS];
    const int32_t nops = aim_h4_td_operations(ops);
    if (nops != AIM_H4_FEDVR_NOPS) {
        free(root); free(root_size); free(root_to_a1); free(raw_to_a1); free(raw_coefficient);
        return AIM_ERR_PRECISION;
    }
    double projection_residual = 0.0;
    for (int32_t i = 0; i < n_1d; ++i) {
        for (int32_t j = 0; j < n_1d; ++j) {
            for (int32_t k = 0; k < n_1d; ++k) {
                const int32_t raw = (int32_t)aim_h4_raw_index(i, j, k, n_1d);
                int32_t canonical = raw;
                for (int32_t g = 0; g < AIM_H4_FEDVR_NOPS; ++g)
                    canonical = (int32_t)fmin((double)canonical,
                        (double)aim_h4_transform_raw(&ops[g], i, j, k, n_1d));
                root[raw] = canonical;
                ++root_size[canonical];
            }
        }
    }
    int32_t n_basis = 0;
    for (int32_t raw = 0; raw < nraw; ++raw) {
        root_to_a1[raw] = -1;
        if (root_size[raw] > 0) root_to_a1[raw] = n_basis++;
    }
    for (int32_t raw = 0; raw < nraw; ++raw) {
        if (root[raw] < 0 || root[raw] >= nraw || root_to_a1[root[raw]] < 0 || root_size[root[raw]] < 1) {
            free(root); free(root_size); free(root_to_a1); free(raw_to_a1); free(raw_coefficient);
            return AIM_ERR_PRECISION;
        }
        raw_to_a1[raw] = root_to_a1[root[raw]];
        raw_coefficient[raw] = 1.0 / sqrt((double)root_size[root[raw]]);
    }
    for (int32_t raw = 0; raw < nraw; ++raw) {
        const int32_t i = raw / (n_1d * n_1d);
        const int32_t j = (raw / n_1d) % n_1d;
        const int32_t k = raw % n_1d;
        for (int32_t g = 0; g < AIM_H4_FEDVR_NOPS; ++g) {
            const int32_t image = aim_h4_transform_raw(&ops[g], i, j, k, n_1d);
            if (raw_to_a1[image] != raw_to_a1[raw]) projection_residual = fmax(projection_residual, 1.0);
        }
    }
    free(root); free(root_size); free(root_to_a1);
    *n_raw_out = nraw;
    *n_basis_out = n_basis;
    *raw_to_a1_out = raw_to_a1;
    *raw_coefficient_out = raw_coefficient;
    *residual_out = projection_residual;
    return (n_basis > 0 && projection_residual == 0.0) ? AIM_OK : AIM_ERR_PRECISION;
}

static double aim_h4_raw_tensor_entry(
    const double *M, const double *K, const double *B, const double *C, int32_t n,
    int32_t ix, int32_t iy, int32_t iz, int32_t jx, int32_t jy, int32_t jz, int which)
{
    const double mx = M[(size_t)ix * (size_t)n + (size_t)jx];
    const double my = M[(size_t)iy * (size_t)n + (size_t)jy];
    const double mz = M[(size_t)iz * (size_t)n + (size_t)jz];
    const double bx = B[(size_t)ix * (size_t)n + (size_t)jx];
    const double by = B[(size_t)iy * (size_t)n + (size_t)jy];
    const double bz = B[(size_t)iz * (size_t)n + (size_t)jz];
    const double btx = B[(size_t)jx * (size_t)n + (size_t)ix];
    const double bty = B[(size_t)jy * (size_t)n + (size_t)iy];
    const double btz = B[(size_t)jz * (size_t)n + (size_t)iz];
    const double sx = mx * my * mz;
    if (which == 0) return sx;
    if (which == 1) {
        const double tx = K[(size_t)ix * (size_t)n + (size_t)jx] * my * mz;
        const double ty = mx * K[(size_t)iy * (size_t)n + (size_t)jy] * mz;
        const double tz = mx * my * K[(size_t)iz * (size_t)n + (size_t)jz];
        return 0.5 * (tx + ty + tz);
    }
    if (which == 2) return bx * my * mz + mx * by * mz + mx * my * bz + 1.5 * sx;
    const double cx = C[(size_t)ix * (size_t)n + (size_t)jx] * my * mz;
    const double cy = mx * C[(size_t)iy * (size_t)n + (size_t)jy] * mz;
    const double cz = mx * my * C[(size_t)iz * (size_t)n + (size_t)jz];
    const double xy = btx * by * mz + bx * bty * mz;
    const double xz = btx * my * bz + bx * my * btz;
    const double yz = mx * bty * bz + mx * by * btz;
    const double cross_id = 1.5 * ((btx + bx) * my * mz + mx * (bty + by) * mz + mx * my * (btz + bz));
    return cx + cy + cz + xy + xz + yz + cross_id + 2.25 * sx;
}

static int32_t aim_h4_assemble_tensor_matrices(
    aim_h4_fedvr_space *space, const double *M, const double *K, const double *B, const double *C)
{
    if (!space || !M || !K || !B || !C || !space->S || !space->T_y || !space->D_y || !space->Q_y)
        return AIM_ERR_ARG;
    const int32_t n = space->n_1d;
    const int32_t p = space->polynomial_degree;
    const int32_t nraw = space->n_raw_basis;
    const int32_t nb = space->n_basis;
    const size_t nbb = (size_t)nb * (size_t)nb;
    memset(space->S, 0, nbb * sizeof(double));
    memset(space->T_y, 0, nbb * sizeof(double));
    memset(space->D_y, 0, nbb * sizeof(double));
    memset(space->Q_y, 0, nbb * sizeof(double));
    for (int32_t i = 0; i < nraw; ++i) {
        const int32_t ix = i / (n * n), iy = (i / n) % n, iz = i % n;
        const int32_t ai = space->raw_to_a1[i];
        const double ci = space->raw_a1_coefficient[i];
        for (int32_t jx = (ix > p) ? ix - p : 0; jx <= ix + p && jx < n; ++jx) {
            const double mx = M[(size_t)ix * (size_t)n + (size_t)jx];
            const double kx = K[(size_t)ix * (size_t)n + (size_t)jx];
            const double bx = B[(size_t)ix * (size_t)n + (size_t)jx];
            const double cx = C[(size_t)ix * (size_t)n + (size_t)jx];
            const double btx = B[(size_t)jx * (size_t)n + (size_t)ix];
            if (mx == 0.0 && kx == 0.0 && bx == 0.0 && cx == 0.0 && btx == 0.0) continue;
            for (int32_t jy = (iy > p) ? iy - p : 0; jy <= iy + p && jy < n; ++jy) {
                const double my = M[(size_t)iy * (size_t)n + (size_t)jy];
                const double ky = K[(size_t)iy * (size_t)n + (size_t)jy];
                const double by = B[(size_t)iy * (size_t)n + (size_t)jy];
                const double bty = B[(size_t)jy * (size_t)n + (size_t)iy];
                const double cy = C[(size_t)iy * (size_t)n + (size_t)jy];
                if (my == 0.0 && ky == 0.0 && by == 0.0 && bty == 0.0 && cy == 0.0) continue;
                for (int32_t jz = (iz > p) ? iz - p : 0; jz <= iz + p && jz < n; ++jz) {
                    const double mz = M[(size_t)iz * (size_t)n + (size_t)jz];
                    const double kz = K[(size_t)iz * (size_t)n + (size_t)jz];
                    const double bz = B[(size_t)iz * (size_t)n + (size_t)jz];
                    const double btz = B[(size_t)jz * (size_t)n + (size_t)iz];
                    const double cz = C[(size_t)iz * (size_t)n + (size_t)jz];
                    if (mz == 0.0 && kz == 0.0 && bz == 0.0 && btz == 0.0 && cz == 0.0) continue;
                    const int32_t j = (int32_t)aim_h4_raw_index(jx, jy, jz, n);
                    const int32_t aj = space->raw_to_a1[j];
                    const double factor = ci * space->raw_a1_coefficient[j];
                    const size_t ij = (size_t)ai * (size_t)nb + (size_t)aj;
                    space->S[ij] += factor * aim_h4_raw_tensor_entry(M, K, B, C, n,
                        ix, iy, iz, jx, jy, jz, 0);
                    space->T_y[ij] += factor * aim_h4_raw_tensor_entry(M, K, B, C, n,
                        ix, iy, iz, jx, jy, jz, 1);
                    space->D_y[ij] += factor * aim_h4_raw_tensor_entry(M, K, B, C, n,
                        ix, iy, iz, jx, jy, jz, 2);
                    space->Q_y[ij] += factor * aim_h4_raw_tensor_entry(M, K, B, C, n,
                        ix, iy, iz, jx, jy, jz, 3);
                }
            }
        }
    }
    double dscale = 1.0, ddefect = 0.0, qscale = 1.0, qdefect = 0.0;
    for (int32_t i = 0; i < nb; ++i) for (int32_t j = 0; j < nb; ++j) {
        const size_t ij = (size_t)i * (size_t)nb + (size_t)j;
        const size_t ji = (size_t)j * (size_t)nb + (size_t)i;
        dscale = fmax(dscale, fabs(space->D_y[ij]));
        ddefect = fmax(ddefect, fabs(space->D_y[ij] + space->D_y[ji]));
        qscale = fmax(qscale, fabs(space->Q_y[ij]));
        qdefect = fmax(qdefect, fabs(space->Q_y[ij] - space->Q_y[ji]));
    }
    space->report.dilation_antisymmetry_defect = ddefect / dscale;
    space->report.q_symmetry_defect = qdefect / qscale;
    return (space->report.dilation_antisymmetry_defect <= 1e-10 && space->report.q_symmetry_defect <= 1e-10)
        ? AIM_OK : AIM_ERR_PRECISION;
}

static void aim_h4_cell_destroy(aim_h4_local_cell *cell)
{
    if (!cell) return;
    free(cell->local_basis);
    free(cell->raw_slot);
    free(cell->raw_coefficient);
    memset(cell, 0, sizeof(*cell));
}

static int32_t aim_h4_cell_create(
    const aim_h4_fedvr_space *space, const int32_t element[3], aim_h4_local_cell *cell)
{
    if (!space || !element || !cell) return AIM_ERR_ARG;
    memset(cell, 0, sizeof(*cell));
    const int32_t p = space->polynomial_degree;
    const int32_t width = p + 1;
    const int32_t n_raw_local = width * width * width;
    cell->n_raw_local = n_raw_local;
    for (int32_t axis = 0; axis < 3; ++axis) {
        if (element[axis] < 0 || element[axis] >= space->n_elements_per_axis) return AIM_ERR_RANGE;
        cell->element[axis] = element[axis];
        cell->lo[axis] = space->knots_y[element[axis]];
        cell->hi[axis] = space->knots_y[element[axis] + 1];
    }
    cell->local_basis = (int32_t *)malloc((size_t)n_raw_local * sizeof(int32_t));
    cell->raw_slot = (int32_t *)malloc((size_t)n_raw_local * sizeof(int32_t));
    cell->raw_coefficient = (double *)calloc((size_t)n_raw_local, sizeof(double));
    if (!cell->local_basis || !cell->raw_slot || !cell->raw_coefficient) {
        aim_h4_cell_destroy(cell);
        return AIM_ERR_NOMEM;
    }
    const int32_t full_n = p * space->n_elements_per_axis + 1;
    int32_t local = 0;
    for (int32_t a = 0; a <= p; ++a) {
        const int32_t gx = element[0] * p + a;
        for (int32_t b = 0; b <= p; ++b) {
            const int32_t gy = element[1] * p + b;
            for (int32_t c = 0; c <= p; ++c, ++local) {
                const int32_t gz = element[2] * p + c;
                cell->raw_slot[local] = -1;
                if (gx == 0 || gy == 0 || gz == 0 || gx == full_n - 1 || gy == full_n - 1 || gz == full_n - 1)
                    continue;
                const size_t raw_sz = aim_h4_raw_index(gx - 1, gy - 1, gz - 1, space->n_1d);
                const int32_t raw = (int32_t)raw_sz;
                const int32_t basis = space->raw_to_a1[raw];
                int32_t slot = 0;
                while (slot < cell->n_local && cell->local_basis[slot] != basis) ++slot;
                if (slot == cell->n_local) cell->local_basis[cell->n_local++] = basis;
                cell->raw_slot[local] = slot;
                cell->raw_coefficient[local] = space->raw_a1_coefficient[raw];
            }
        }
    }
    return AIM_OK;
}

static int32_t aim_h4_cell_eval_phi(
    const aim_h4_fedvr_space *space,
    const double shape_coeff[][AIM_H4_FEDVR_MAX_ORDER + 1],
    const aim_h4_local_cell *cell, const double xyz[3], double *phi)
{
    if (!space || !shape_coeff || !cell || !xyz || !phi) return AIM_ERR_ARG;
    const int32_t p = space->polynomial_degree;
    double shape[3][AIM_H4_FEDVR_MAX_ORDER + 1];
    for (int32_t axis = 0; axis < 3; ++axis) {
        const double half = 0.5 * (cell->hi[axis] - cell->lo[axis]);
        const double mid = 0.5 * (cell->hi[axis] + cell->lo[axis]);
        const double t = (xyz[axis] - mid) / half;
        if (!isfinite(t) || fabs(t) > 1.0 + 1e-9) return AIM_ERR_RANGE;
        for (int32_t a = 0; a <= p; ++a) {
            double v = 0.0;
            for (int32_t d = p; d >= 0; --d)
                v = v * t + shape_coeff[a][d];
            shape[axis][a] = v;
        }
    }
    for (int32_t i = 0; i < cell->n_local; ++i) phi[i] = 0.0;
    int32_t local = 0;
    for (int32_t a = 0; a <= p; ++a)
        for (int32_t b = 0; b <= p; ++b)
            for (int32_t c = 0; c <= p; ++c, ++local) {
                const int32_t slot = cell->raw_slot[local];
                if (slot < 0) continue;
                phi[slot] += cell->raw_coefficient[local] * shape[0][a] * shape[1][b] * shape[2][c];
            }
    return AIM_OK;
}

static int32_t aim_h4_cell_line_integrand(double x, double *out, void *user)
{
    aim_h4_cell_quad *q = (aim_h4_cell_quad *)user;
    if (!q || !out || !q->space || !q->local_basis || !q->raw_slot || !q->raw_coefficient || !q->phi)
        return AIM_ERR_ARG;
    double xyz[3] = {x, q->outer_u, q->outer_v};
    double scalar = 0.0;
    if (q->mode == 0) {
        for (int32_t c = 0; c < q->n_centres; ++c) {
            if (c == q->centre_index) continue;
            double dx = xyz[0] - q->centres[3 * (size_t)c + 0u];
            double dy = xyz[1] - q->centres[3 * (size_t)c + 1u];
            double dz = xyz[2] - q->centres[3 * (size_t)c + 2u];
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (!(r2 > 0.0) || !isfinite(r2)) return AIM_ERR_PRECISION;
            scalar -= q->charges[c] / sqrt(r2);
        }
    } else {
        const int32_t p = q->pivot_axis;
        double u = q->outer_u, v = q->outer_v;
        int32_t rest[2], nr = 0;
        for (int32_t axis = 0; axis < 3; ++axis) if (axis != p) rest[nr++] = axis;
        double relative[3] = {0.0, 0.0, 0.0};
        relative[p] = q->direction[p] * x;
        const double hp = q->hi[p] - q->lo[p];
        double jacobian_scale = 1.0;
        const double other[2] = {u, v};
        for (int32_t t = 0; t < 2; ++t) {
            const int32_t axis = rest[t];
            const double ha = q->hi[axis] - q->lo[axis];
            const double ratio = ha / hp;
            relative[axis] = q->direction[axis] * ratio * x * other[t];
            jacobian_scale *= ratio;
        }
        xyz[0] = q->corner[0] + relative[0];
        xyz[1] = q->corner[1] + relative[1];
        xyz[2] = q->corner[2] + relative[2];
        const double r2 = relative[0] * relative[0] + relative[1] * relative[1] + relative[2] * relative[2];
        if (!(r2 > 0.0) || !isfinite(r2)) return AIM_ERR_PRECISION;
        scalar = -q->charges[q->centre_index] * jacobian_scale * x * x / sqrt(r2);
    }
    int32_t rc = aim_h4_cell_eval_phi(q->space, q->shape_coeff, q->cell, xyz, q->phi);
    if (rc != AIM_OK) return rc;
    for (int32_t i = 0; i < q->n_local; ++i)
        for (int32_t j = 0; j < q->n_local; ++j)
            out[(size_t)i * (size_t)q->n_local + (size_t)j] = scalar * q->phi[i] * q->phi[j];
    return AIM_OK;
}

static int32_t aim_h4_cell_outer_integrand(double u, double v, double *out, void *user)
{
    aim_h4_cell_quad *q = (aim_h4_cell_quad *)user;
    if (!q || !out || !q->line_values || !q->options) return AIM_ERR_ARG;
    q->outer_u = u;
    q->outer_v = v;
    double lower = q->lo[0], upper = q->hi[0];
    if (q->mode == 1) {
        lower = 0.0;
        upper = q->hi[q->pivot_axis] - q->lo[q->pivot_axis];
    }
    aim_quad_1d_opts inner = {0};
    inner.abs_tol = q->options->potential_abs_tol * 0.05;
    inner.rel_tol = q->options->potential_rel_tol;
    inner.max_panels = q->options->quadrature_max_panels;
    inner.max_depth = q->options->quadrature_max_depth;
    aim_quad_1d_report report;
    const int32_t rc = aim_quad_1d_vec(q->ctx, lower, upper, q->n_component,
                                       aim_h4_cell_line_integrand, q, &inner,
                                       q->line_values, &report);
    q->inner_error_max = fmax(q->inner_error_max, report.err_est);
    q->inner_evaluations += report.n_evals;
    if (rc != AIM_OK) return rc;
    memcpy(out, q->line_values, (size_t)q->n_component * sizeof(double));
    return AIM_OK;
}

static int32_t aim_h4_cell_integrate(
    const aim_ctx *ctx, const aim_h4_fedvr_space *space, const aim_h4_fedvr_options *options,
    const double *charges, const double *centres, int32_t n_centres,
    const double shape_coeff[][AIM_H4_FEDVR_MAX_ORDER + 1],
    const aim_h4_local_cell *cell, int32_t mode, int32_t centre_index, int32_t pivot_axis,
    const double corner[3], const double direction[3], double *integral,
    double *error_out, int64_t *evals_out)
{
    if (error_out) *error_out = 0.0;
    if (evals_out) *evals_out = 0;
    if (!space || !options || !charges || !centres || !shape_coeff || !cell || !integral ||
        !error_out || !evals_out || cell->n_local < 1) return AIM_ERR_ARG;
    if ((size_t)cell->n_local > SIZE_MAX / (size_t)cell->n_local ||
        (size_t)cell->n_local * (size_t)cell->n_local > (size_t)INT32_MAX) return AIM_ERR_RANGE;
    const int32_t ncomp = cell->n_local * cell->n_local;
    const size_t ncomp_sz = (size_t)ncomp;
    if (ncomp_sz > SIZE_MAX / 2u / sizeof(double)) return AIM_ERR_RANGE;
    const size_t bytes_per_panel = 2u * ncomp_sz * sizeof(double);
    if (bytes_per_panel == 0u ||
        (size_t)options->quadrature_max_panels > (size_t)AIM_H4_FEDVR_MAX_QUAD_WORK_BYTES / bytes_per_panel) {
        aim_error_detail_set("the adaptive Coulomb cell vector exceeds the 32 MiB per-rule workspace cap; lower spectral order or panel budget");
        return AIM_ERR_RANGE;
    }
    double *phi = (double *)calloc((size_t)cell->n_local, sizeof(double));
    double *line_values = (double *)calloc((size_t)ncomp, sizeof(double));
    double *result = (double *)calloc((size_t)ncomp, sizeof(double));
    if (!phi || !line_values || !result) { free(phi); free(line_values); free(result); return AIM_ERR_NOMEM; }
    aim_h4_cell_quad q;
    memset(&q, 0, sizeof(q));
    q.ctx = ctx; q.space = space; q.options = options; q.charges = charges; q.centres = centres;
    q.n_centres = n_centres; q.n_local = cell->n_local; q.n_component = ncomp;
    q.local_basis = cell->local_basis; q.raw_slot = cell->raw_slot; q.raw_coefficient = cell->raw_coefficient;
    q.cell = cell; q.shape_coeff = shape_coeff; q.mode = mode; q.centre_index = centre_index; q.pivot_axis = pivot_axis;
    q.phi = phi; q.line_values = line_values;
    for (int32_t axis = 0; axis < 3; ++axis) {
        q.lo[axis] = cell->lo[axis]; q.hi[axis] = cell->hi[axis];
        q.corner[axis] = corner ? corner[axis] : 0.0;
        q.direction[axis] = direction ? direction[axis] : 0.0;
    }
    aim_quad_1d_opts outer = {0};
    outer.abs_tol = options->potential_abs_tol * 0.1;
    outer.rel_tol = options->potential_rel_tol;
    outer.max_panels = options->quadrature_max_panels;
    outer.max_depth = options->quadrature_max_depth;
    aim_quad_1d_report report;
    double ua = cell->lo[1], ub = cell->hi[1], va = cell->lo[2], vb = cell->hi[2];
    if (mode == 1) { ua = 0.0; ub = 1.0; va = 0.0; vb = 1.0; }
    const int32_t rc = aim_quad_2d_vec(ctx, ua, ub, va, vb, ncomp,
                                       aim_h4_cell_outer_integrand, &q, &outer, result, &report);
    const double outer_area = (mode == 1) ? 1.0 : (ub - ua) * (vb - va);
    *error_out = report.err_est + outer_area * q.inner_error_max;
    *evals_out = (int64_t)report.n_evals + q.inner_evaluations;
    if (rc == AIM_OK)
        for (int32_t i = 0; i < ncomp; ++i) integral[i] += result[i];
    free(phi); free(line_values); free(result);
    return rc;
}

static int32_t aim_h4_cell_cusp(
    const aim_h4_local_cell *cell, int32_t n_centres, const double *centres,
    int32_t *centre_out, double corner[3], double direction[3])
{
    *centre_out = -1;
    for (int32_t c = 0; c < n_centres; ++c) {
        int match = 1;
        double local_corner[3], local_direction[3];
        for (int32_t axis = 0; axis < 3; ++axis) {
            const double x = centres[3 * (size_t)c + (size_t)axis];
            const double tol = 64.0 * DBL_EPSILON * fmax(1.0, fmax(fabs(cell->lo[axis]), fabs(cell->hi[axis])));
            if (fabs(x - cell->lo[axis]) <= tol) {
                local_corner[axis] = cell->lo[axis]; local_direction[axis] = 1.0;
            } else if (fabs(x - cell->hi[axis]) <= tol) {
                local_corner[axis] = cell->hi[axis]; local_direction[axis] = -1.0;
            } else { match = 0; break; }
        }
        if (match) {
            if (*centre_out >= 0) return AIM_ERR_UNSUPPORTED;
            *centre_out = c;
            memcpy(corner, local_corner, sizeof(local_corner));
            memcpy(direction, local_direction, sizeof(local_direction));
        }
    }
    return AIM_OK;
}

typedef struct aim_h4_cell_task_result {
    int32_t rc;
    int32_t n_local;
    double error;
    int64_t evaluations;
    char detail[512];
} aim_h4_cell_task_result;

typedef struct aim_h4_cell_batch {
    const aim_ctx *ctx;
    const aim_h4_fedvr_space *space;
    const aim_h4_fedvr_options *options;
    const double *charges;
    const double *centres;
    int32_t n_centres;
    const double (*shape)[AIM_H4_FEDVR_MAX_ORDER + 1];
    const int32_t *orbit_cell;
    int32_t first_orbit;
    size_t max_local;
    size_t max_components;
    double *values;
    int32_t *basis;
    aim_h4_cell_task_result *result;
} aim_h4_cell_batch;

static void aim_h4_cell_batch_range(aim_int begin, aim_int end, int32_t worker, void *arg)
{
    (void)worker;
    aim_h4_cell_batch *batch = (aim_h4_cell_batch *)arg;
    const int32_t n_elem = batch->space->n_elements_per_axis;
    const size_t n_elem_sz = (size_t)n_elem;
    for (aim_int task = begin; task < end; ++task) {
        const size_t slot = (size_t)task;
        const size_t flat = (size_t)batch->orbit_cell[(size_t)batch->first_orbit + slot];
        const size_t n2 = n_elem_sz * n_elem_sz;
        const int32_t element[3] = {
            (int32_t)(flat / n2), (int32_t)((flat / n_elem_sz) % n_elem_sz),
            (int32_t)(flat % n_elem_sz)
        };
        aim_h4_cell_task_result *result = &batch->result[slot];
        result->rc = AIM_OK;
        result->n_local = 0;
        result->error = 0.0;
        result->evaluations = 0;
        result->detail[0] = '\0';
        aim_error_detail_clear();
        double *values = batch->values + slot * batch->max_components;
        int32_t *basis = batch->basis + slot * batch->max_local;
        memset(values, 0, batch->max_components * sizeof(double));
        aim_h4_local_cell cell;
        int32_t rc = aim_h4_cell_create(batch->space, element, &cell);
        if (rc == AIM_OK && cell.n_local > 0) {
            int32_t cusp = -1;
            double corner[3] = {0.0, 0.0, 0.0}, direction[3] = {0.0, 0.0, 0.0};
            rc = aim_h4_cell_cusp(&cell, batch->n_centres, batch->centres, &cusp, corner, direction);
            if (rc == AIM_OK && (cusp < 0 || batch->n_centres > 1)) {
                double error = 0.0;
                int64_t evaluations = 0;
                rc = aim_h4_cell_integrate(batch->ctx, batch->space, batch->options,
                                           batch->charges, batch->centres, batch->n_centres,
                                           batch->shape, &cell, 0, cusp, 0, NULL, NULL,
                                           values, &error, &evaluations);
                result->error += error;
                result->evaluations += evaluations;
            }
            if (rc == AIM_OK && cusp >= 0) {
                for (int32_t pivot = 0; pivot < 3 && rc == AIM_OK; ++pivot) {
                    double error = 0.0;
                    int64_t evaluations = 0;
                    rc = aim_h4_cell_integrate(batch->ctx, batch->space, batch->options,
                                               batch->charges, batch->centres, batch->n_centres,
                                               batch->shape, &cell, 1, cusp, pivot, corner, direction,
                                               values, &error, &evaluations);
                    result->error += error;
                    result->evaluations += evaluations;
                }
            }
            if (rc == AIM_OK) {
                result->n_local = cell.n_local;
                memcpy(basis, cell.local_basis, (size_t)cell.n_local * sizeof(int32_t));
            }
            aim_h4_cell_destroy(&cell);
        } else if (rc == AIM_OK) {
            aim_h4_cell_destroy(&cell);
        }
        result->rc = rc;
        if (rc != AIM_OK) {
            const char *detail = aim_last_error_detail();
            if (detail && detail[0]) (void)snprintf(result->detail, sizeof(result->detail), "%s", detail);
        }
    }
}

static int32_t aim_h4_cell_orbit_list(
    int32_t n_elem, const aim_h4_td_operation ops[AIM_H4_FEDVR_NOPS], int32_t use_orbits,
    int32_t *n_orbits_out, int32_t **cell_out, int32_t **multiplicity_out)
{
    if (n_orbits_out) *n_orbits_out = 0;
    if (cell_out) *cell_out = NULL;
    if (multiplicity_out) *multiplicity_out = NULL;
    if (n_elem < 1 || !n_orbits_out || !cell_out || !multiplicity_out || (use_orbits && !ops))
        return AIM_ERR_ARG;
    const size_t n = (size_t)n_elem;
    if (n > SIZE_MAX / n || n * n > SIZE_MAX / n) return AIM_ERR_RANGE;
    const size_t n_cells = n * n * n;
    if (n_cells > (size_t)INT32_MAX || n_cells > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    int32_t *cell = (int32_t *)malloc(n_cells * sizeof(int32_t));
    int32_t *multiplicity = (int32_t *)malloc(n_cells * sizeof(int32_t));
    unsigned char *visited = use_orbits ? (unsigned char *)calloc(n_cells, sizeof(unsigned char)) : NULL;
    if (!cell || !multiplicity || (use_orbits && !visited)) {
        free(cell); free(multiplicity); free(visited);
        return AIM_ERR_NOMEM;
    }
    int32_t n_orbits = 0;
    if (!use_orbits) {
        for (size_t id = 0; id < n_cells; ++id) {
            cell[n_orbits] = (int32_t)id;
            multiplicity[n_orbits] = 1;
            ++n_orbits;
        }
    } else {
        for (size_t id = 0; id < n_cells; ++id) {
            if (visited[id]) continue;
            const int32_t input[3] = {
                (int32_t)(id / (n * n)), (int32_t)((id / n) % n), (int32_t)(id % n)
            };
            size_t orbit_ids[AIM_H4_FEDVR_NOPS];
            int32_t orbit_size = 0;
            for (int32_t g = 0; g < AIM_H4_FEDVR_NOPS; ++g) {
                int32_t image[3];
                for (int32_t axis = 0; axis < 3; ++axis) {
                    const int32_t source = input[(int32_t)ops[g].permutation[axis]];
                    image[axis] = (ops[g].sign[axis] > 0) ? source : n_elem - 1 - source;
                }
                const size_t image_id = ((size_t)image[0] * n + (size_t)image[1]) * n + (size_t)image[2];
                int32_t seen = 0;
                for (int32_t k = 0; k < orbit_size; ++k) if (orbit_ids[k] == image_id) { seen = 1; break; }
                if (!seen) orbit_ids[orbit_size++] = image_id;
            }
            if (orbit_size < 1 || orbit_size > AIM_H4_FEDVR_NOPS || n_orbits >= (int32_t)n_cells) {
                free(cell); free(multiplicity); free(visited);
                return AIM_ERR_PRECISION;
            }
            for (int32_t k = 0; k < orbit_size; ++k) {
                if (visited[orbit_ids[k]]) {
                    free(cell); free(multiplicity); free(visited);
                    return AIM_ERR_PRECISION;
                }
                visited[orbit_ids[k]] = 1u;
            }
            cell[n_orbits] = (int32_t)id;
            multiplicity[n_orbits] = orbit_size;
            ++n_orbits;
        }
    }
    free(visited);
    *n_orbits_out = n_orbits;
    *cell_out = cell;
    *multiplicity_out = multiplicity;
    return AIM_OK;
}

static int32_t aim_h4_assemble_potential(
    const aim_ctx *ctx, aim_h4_fedvr_space *space, const aim_h4_fedvr_options *options,
    int32_t n_centres, const double *charges, const double *centres, int32_t use_cell_orbits)
{
    const int32_t n_elem = space->n_elements_per_axis;
    const int32_t p = space->polynomial_degree;
    const size_t nb = (size_t)space->n_basis;
    const size_t nbb = nb * nb;
    memset(space->V_y, 0, nbb * sizeof(double));
    double shape[AIM_H4_FEDVR_MAX_ORDER + 1][AIM_H4_FEDVR_MAX_ORDER + 1] = {{0.0}};
    aim_h4_lagrange_polynomials(p, shape);
    const double (*shape_readonly)[AIM_H4_FEDVR_MAX_ORDER + 1] =
        (const double (*)[AIM_H4_FEDVR_MAX_ORDER + 1])shape;
    const double cell_abs_tol = options->potential_abs_tol /
        ((double)n_elem * (double)n_elem * (double)n_elem);
    aim_h4_fedvr_options local_options = *options;
    local_options.potential_abs_tol = cell_abs_tol;
    aim_h4_td_operation ops[AIM_H4_FEDVR_NOPS] = {0};
    /* Reuse is exact only when both the supplied centres and shared mesh have zero residual. */
    const int32_t exact_cell_symmetry = use_cell_orbits &&
        space->report.td_geometry_residual == 0.0 && space->report.td_mesh_residual == 0.0;
    if (exact_cell_symmetry && aim_h4_td_operations(ops) != AIM_H4_FEDVR_NOPS) return AIM_ERR_PRECISION;
    int32_t n_orbits = 0, *orbit_cell = NULL, *orbit_size = NULL;
    int32_t rc = aim_h4_cell_orbit_list(n_elem, ops, exact_cell_symmetry,
                                        &n_orbits, &orbit_cell, &orbit_size);
    if (rc != AIM_OK) return rc;
    const size_t width = (size_t)p + 1u;
    const size_t max_local = width * width * width;
    if (max_local > SIZE_MAX / max_local) { free(orbit_cell); free(orbit_size); return AIM_ERR_RANGE; }
    const size_t max_components = max_local * max_local;
    if (max_components > SIZE_MAX / sizeof(double)) { free(orbit_cell); free(orbit_size); return AIM_ERR_RANGE; }
    const size_t panel_count = (size_t)options->quadrature_max_panels;
    if (max_components > SIZE_MAX / (2u * sizeof(double)) / panel_count) {
        free(orbit_cell); free(orbit_size); return AIM_ERR_RANGE;
    }
    const size_t per_rule_bytes = max_components * 2u * panel_count * sizeof(double);
    if (max_local > SIZE_MAX / sizeof(int32_t) ||
        max_components * sizeof(double) > SIZE_MAX - max_local * sizeof(int32_t) - sizeof(aim_h4_cell_task_result) ||
        per_rule_bytes > (SIZE_MAX - max_components * sizeof(double) -
                          max_local * sizeof(int32_t) - sizeof(aim_h4_cell_task_result)) / 2u) {
        free(orbit_cell); free(orbit_size); return AIM_ERR_RANGE;
    }
    const size_t per_task_bytes = max_components * sizeof(double) + max_local * sizeof(int32_t) +
                                  sizeof(aim_h4_cell_task_result) + 2u * per_rule_bytes;
    const size_t parallel_workspace_budget = (size_t)256u * 1024u * 1024u;
    size_t batch_capacity = (size_t)(ctx ? aim_ctx_num_threads(ctx) : 1);
    if (batch_capacity < 1u) batch_capacity = 1u;
    if (batch_capacity > (size_t)n_orbits) batch_capacity = (size_t)n_orbits;
    const size_t memory_capacity = parallel_workspace_budget / per_task_bytes;
    if (memory_capacity > 0u && batch_capacity > memory_capacity) batch_capacity = memory_capacity;
    if (batch_capacity < 1u) batch_capacity = 1u;
    if (batch_capacity > SIZE_MAX / (max_components * sizeof(double)) ||
        batch_capacity > SIZE_MAX / (max_local * sizeof(int32_t)) ||
        batch_capacity > SIZE_MAX / sizeof(aim_h4_cell_task_result)) {
        free(orbit_cell); free(orbit_size); return AIM_ERR_RANGE;
    }
    double *batch_values = (double *)calloc(batch_capacity * max_components, sizeof(double));
    int32_t *batch_basis = (int32_t *)malloc(batch_capacity * max_local * sizeof(int32_t));
    aim_h4_cell_task_result *batch_result =
        (aim_h4_cell_task_result *)calloc(batch_capacity, sizeof(aim_h4_cell_task_result));
    if (!batch_values || !batch_basis || !batch_result) {
        free(orbit_cell); free(orbit_size); free(batch_values); free(batch_basis); free(batch_result);
        return AIM_ERR_NOMEM;
    }
    for (int32_t first = 0; first < n_orbits && rc == AIM_OK; ) {
        const int32_t count = (size_t)(n_orbits - first) < batch_capacity ? n_orbits - first : (int32_t)batch_capacity;
        aim_h4_cell_batch batch = {
            ctx, space, &local_options, charges, centres, n_centres, shape_readonly,
            orbit_cell, first, max_local, max_components, batch_values, batch_basis, batch_result
        };
        aim_parallel_for(ctx, (aim_int)count, aim_h4_cell_batch_range, &batch);
        for (int32_t slot = 0; slot < count; ++slot) {
            const aim_h4_cell_task_result *result = &batch_result[slot];
            if (result->rc != AIM_OK) {
                rc = result->rc;
                if (rc == AIM_ERR_CONVERGE) space->report.potential_unconverged = 1;
                if (result->detail[0]) aim_error_detail_set("%s", result->detail);
                else aim_error_detail_set("adaptive Coulomb integration failed for cell orbit representative %d with status %d",
                                          (int)orbit_cell[first + slot], (int)rc);
                break;
            }
            const int32_t multiplicity = orbit_size[first + slot];
            const size_t local_n = (size_t)result->n_local;
            const int32_t *basis = batch_basis + (size_t)slot * max_local;
            const double *values = batch_values + (size_t)slot * max_components;
            /* A1 basis functions and the accepted Coulomb operator are invariant on each cell orbit.
             * Weight the embedded error for the full orbit, but retain the actual work count. */
            space->report.potential_error_estimate += (double)multiplicity * result->error;
            if (result->evaluations > INT64_MAX - space->report.potential_n_evals) {
                rc = AIM_ERR_RANGE;
                aim_error_detail_set("adaptive Coulomb cell evaluation count exceeds the report range");
                break;
            }
            space->report.potential_n_evals += result->evaluations;
            for (size_t i = 0; i < local_n; ++i)
                for (size_t j = 0; j < local_n; ++j)
                    space->V_y[(size_t)basis[i] * nb + (size_t)basis[j]] +=
                        (double)multiplicity * values[i * local_n + j];
        }
        first += count;
    }
    free(orbit_cell); free(orbit_size); free(batch_values); free(batch_basis); free(batch_result);
    if (rc != AIM_OK) return rc;
    double scale = 1.0, defect = 0.0;
    for (int32_t i = 0; i < space->n_basis; ++i) {
        for (int32_t j = i; j < space->n_basis; ++j) {
            const size_t ij = (size_t)i * nb + (size_t)j;
            const size_t ji = (size_t)j * nb + (size_t)i;
            scale = fmax(scale, fmax(fabs(space->V_y[ij]), fabs(space->V_y[ji])));
            defect = fmax(defect, fabs(space->V_y[ij] - space->V_y[ji]));
            const double average = 0.5 * (space->V_y[ij] + space->V_y[ji]);
            space->V_y[ij] = average;
            space->V_y[ji] = average;
        }
    }
    space->report.potential_symmetry_defect = defect / scale;
    return (space->report.potential_symmetry_defect <= 1e-7) ? AIM_OK : AIM_ERR_PRECISION;
}

void aim_h4_fedvr_space_destroy(aim_h4_fedvr_space *space)
{
    if (!space) return;
    free(space->knots_y);
    free(space->raw_to_a1);
    free(space->raw_a1_coefficient);
    free(space->S);
    free(space->T_y);
    free(space->V_y);
    free(space->D_y);
    free(space->Q_y);
    free(space);
}

static int32_t aim_h4_fedvr_build_td_a1_mode(
    const aim_ctx *ctx,
    const aim_h4_fedvr_options *options,
    int32_t n_centres,
    const double *nuclear_charges,
    const double *centres_y,
    aim_h4_fedvr_space **space_out,
    int32_t use_cell_orbits)
{
    if (space_out) *space_out = NULL;
    if (!space_out || !options || n_centres < 1 || !nuclear_charges || !centres_y ||
        options->polynomial_degree < 2 || options->polynomial_degree > AIM_H4_FEDVR_MAX_ORDER ||
        options->cusp_refinement_level < 0 || options->cusp_refinement_level > 2 ||
        !(options->half_width_y > 0.5) || !isfinite(options->half_width_y) ||
        !(options->potential_abs_tol > 0.0) || !isfinite(options->potential_abs_tol) ||
        !(options->potential_rel_tol >= 0.0) || !isfinite(options->potential_rel_tol) ||
        options->quadrature_max_panels < 8 || options->quadrature_max_panels > 256 ||
        options->quadrature_max_depth < 2 || options->quadrature_max_depth > 24) return AIM_ERR_ARG;
    if ((size_t)n_centres > SIZE_MAX / 3u / sizeof(double)) return AIM_ERR_RANGE;
    for (int32_t c = 0; c < n_centres; ++c) {
        if (!(nuclear_charges[c] > 0.0) || !isfinite(nuclear_charges[c])) return AIM_ERR_ARG;
        for (int32_t axis = 0; axis < 3; ++axis) {
            const double x = centres_y[3 * (size_t)c + (size_t)axis];
            if (!isfinite(x) || fabs(x) >= options->half_width_y) return AIM_ERR_ARG;
        }
    }
    aim_h4_td_operation ops[AIM_H4_FEDVR_NOPS];
    if (aim_h4_td_operations(ops) != AIM_H4_FEDVR_NOPS) return AIM_ERR_PRECISION;
    double td_geometry_residual = 0.0;
    int32_t rc = aim_h4_centres_td_check(n_centres, nuclear_charges, centres_y, ops, &td_geometry_residual);
    if (rc != AIM_OK) {
        aim_error_detail_set("the point-Coulomb centres are not invariant under the full 24-operation Td group");
        return rc;
    }
    int32_t n_knots = 0;
    double *knots = NULL;
    rc = aim_h4_build_knots(options, n_centres, centres_y, &n_knots, &knots);
    if (rc != AIM_OK) return rc;
    double td_mesh_residual = 0.0;
    rc = aim_h4_knots_symmetry_check(n_knots, knots, options->half_width_y, &td_mesh_residual);
    if (rc != AIM_OK) {
        free(knots);
        aim_error_detail_set("the cusp-refined tensor mesh is not closed under Td reflections");
        return rc;
    }
    const int32_t n_elements = n_knots - 1;
    const int64_t n1_64 = (int64_t)options->polynomial_degree * (int64_t)n_elements - 1;
    if (n1_64 < 1 || n1_64 > INT32_MAX) { free(knots); return AIM_ERR_RANGE; }
    aim_h4_fedvr_space *space = (aim_h4_fedvr_space *)calloc(1u, sizeof(*space));
    if (!space) { free(knots); return AIM_ERR_NOMEM; }
    space->knots_y = knots;
    space->n_1d = (int32_t)n1_64;
    space->n_elements_per_axis = n_elements;
    space->polynomial_degree = options->polynomial_degree;
    space->report.polynomial_degree = options->polynomial_degree;
    space->report.cusp_refinement_level = options->cusp_refinement_level;
    space->report.n_elements_per_axis = n_elements;
    space->report.n_td_operations = AIM_H4_FEDVR_NOPS;
    space->report.dirichlet_boundary = 1;
    space->report.half_width_y = options->half_width_y;
    space->report.td_geometry_residual = td_geometry_residual;
    space->report.td_mesh_residual = td_mesh_residual;
    int32_t n_raw = 0, n_basis = 0;
    rc = aim_h4_build_a1_projection(space->n_1d, &n_raw, &n_basis,
                                    &space->raw_to_a1, &space->raw_a1_coefficient,
                                    &space->report.td_projector_residual);
    if (rc != AIM_OK) {
        aim_h4_fedvr_space_destroy(space);
        aim_error_detail_set("the symmetry-closed tensor spectral basis exceeds its bounded raw-basis cap or Td projection failed");
        return rc;
    }
    space->n_raw_basis = n_raw;
    space->n_basis = n_basis;
    space->report.n_raw_basis = n_raw;
    space->report.n_basis = n_basis;
    const size_t nb = (size_t)n_basis;
    if (nb > SIZE_MAX / nb / sizeof(double)) { aim_h4_fedvr_space_destroy(space); return AIM_ERR_RANGE; }
    const size_t nbb = nb * nb;
    space->S = (double *)calloc(nbb, sizeof(double));
    space->T_y = (double *)calloc(nbb, sizeof(double));
    space->V_y = (double *)calloc(nbb, sizeof(double));
    space->D_y = (double *)calloc(nbb, sizeof(double));
    space->Q_y = (double *)calloc(nbb, sizeof(double));
    if (!space->S || !space->T_y || !space->V_y || !space->D_y || !space->Q_y) {
        aim_h4_fedvr_space_destroy(space);
        return AIM_ERR_NOMEM;
    }
    double *M = NULL, *K = NULL, *B = NULL, *C = NULL;
    rc = aim_h4_assemble_1d(space->polynomial_degree, n_elements, space->knots_y, &M, &K, &B, &C);
    if (rc == AIM_OK) rc = aim_h4_assemble_tensor_matrices(space, M, K, B, C);
    free(M); free(K); free(B); free(C);
    if (rc == AIM_OK)
        rc = aim_h4_assemble_potential(ctx, space, options, n_centres,
                                       nuclear_charges, centres_y, use_cell_orbits);
    if (rc != AIM_OK) {
        if (rc == AIM_ERR_CONVERGE) {
            space->report.potential_unconverged = 1;
            aim_error_detail_set("nested adaptive Gauss-Kronrod integration of the point-Coulomb matrix did not meet the requested estimate tolerance");
        }
        aim_h4_fedvr_space_destroy(space);
        return rc;
    }
    *space_out = space;
    aim_error_detail_clear();
    return AIM_OK;
}

AIM_MAYBE_UNUSED int32_t aim_h4_fedvr_build_td_a1(
    const aim_ctx *ctx,
    const aim_h4_fedvr_options *options,
    int32_t n_centres,
    const double *nuclear_charges,
    const double *centres_y,
    aim_h4_fedvr_space **space_out)
{
    return aim_h4_fedvr_build_td_a1_mode(ctx, options, n_centres,
                                         nuclear_charges, centres_y, space_out, 1);
}

AIM_MAYBE_UNUSED int32_t aim_h4_fedvr_build_td_a1_direct_cells(
    const aim_ctx *ctx,
    const aim_h4_fedvr_options *options,
    int32_t n_centres,
    const double *nuclear_charges,
    const double *centres_y,
    aim_h4_fedvr_space **space_out)
{
    return aim_h4_fedvr_build_td_a1_mode(ctx, options, n_centres,
                                         nuclear_charges, centres_y, space_out, 0);
}

AIM_MAYBE_UNUSED int32_t aim_h4_fedvr_ground_a1(
    const aim_h4_fedvr_space *space,
    double scale_a,
    double *energy_out,
    double *coefficients_out,
    double *residual_out)
{
    if (energy_out) *energy_out = NAN;
    if (residual_out) *residual_out = INFINITY;
    if (!space || !energy_out || space->n_basis < 1 || !space->S || !space->T_y || !space->V_y ||
        !(scale_a > 0.0) || !isfinite(scale_a)) return AIM_ERR_ARG;
    const int32_t n = space->n_basis;
    if ((size_t)n > SIZE_MAX / (size_t)n / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nn = (size_t)n * (size_t)n;
    if (nn > SIZE_MAX / sizeof(double) || (size_t)n > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *chol = (double *)malloc(nn * sizeof(double));
    double *h = (double *)malloc(nn * sizeof(double));
    double *white = (double *)malloc(nn * sizeof(double));
    double *vectors = (double *)malloc(nn * sizeof(double));
    double *evals = (double *)malloc((size_t)n * sizeof(double));
    double *coeff = (double *)calloc((size_t)n, sizeof(double));
    double *hc = (double *)calloc((size_t)n, sizeof(double));
    double *sc = (double *)calloc((size_t)n, sizeof(double));
    if (!chol || !h || !white || !vectors || !evals || !coeff || !hc || !sc) {
        free(chol); free(h); free(white); free(vectors); free(evals); free(coeff); free(hc); free(sc);
        return AIM_ERR_NOMEM;
    }
    const double inv_a = 1.0 / scale_a;
    const double inv_a2 = inv_a * inv_a;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            const size_t ij = (size_t)i * (size_t)n + (size_t)j;
            const size_t ji = (size_t)j * (size_t)n + (size_t)i;
            const double sij = 0.5 * (space->S[ij] + space->S[ji]);
            const double hij = 0.5 * ((inv_a2 * space->T_y[ij] + inv_a * space->V_y[ij]) +
                                      (inv_a2 * space->T_y[ji] + inv_a * space->V_y[ji]));
            if (!isfinite(sij) || !isfinite(hij)) {
                free(chol); free(h); free(white); free(vectors); free(evals); free(coeff); free(hc); free(sc);
                return AIM_ERR_RANGE;
            }
            chol[ij] = sij;
            h[ij] = hij;
        }
    }
    int32_t rc = aim_dpotrf(n, chol, NULL);
    if (rc != AIM_OK) {
        free(chol); free(h); free(white); free(vectors); free(evals); free(coeff); free(hc); free(sc);
        return rc;
    }
    /* First apply L^{-1} from the left, with S = L L^T. */
    for (int32_t i = 0; i < n; ++i) {
        const double diagonal = chol[(size_t)i * (size_t)n + (size_t)i];
        if (!(diagonal > DBL_MIN) || !isfinite(diagonal)) { rc = AIM_ERR_PRECISION; break; }
        for (int32_t j = 0; j < n; ++j) {
            double value = h[(size_t)i * (size_t)n + (size_t)j];
            for (int32_t k = 0; k < i; ++k)
                value -= chol[(size_t)i * (size_t)n + (size_t)k] * h[(size_t)k * (size_t)n + (size_t)j];
            h[(size_t)i * (size_t)n + (size_t)j] = value / diagonal;
        }
        if (rc != AIM_OK) break;
    }
    /* Then apply L^{-T} from the right to form a symmetric standard problem. */
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < n; ++i) {
            for (int32_t j = 0; j < n; ++j) {
                const double diagonal = chol[(size_t)j * (size_t)n + (size_t)j];
                if (!(diagonal > DBL_MIN) || !isfinite(diagonal)) { rc = AIM_ERR_PRECISION; break; }
                double value = h[(size_t)i * (size_t)n + (size_t)j];
                for (int32_t k = 0; k < j; ++k)
                    value -= chol[(size_t)j * (size_t)n + (size_t)k] * white[(size_t)i * (size_t)n + (size_t)k];
                white[(size_t)i * (size_t)n + (size_t)j] = value / diagonal;
            }
            if (rc != AIM_OK) break;
        }
    }
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < n; ++i) for (int32_t j = i + 1; j < n; ++j) {
            const size_t ij = (size_t)i * (size_t)n + (size_t)j;
            const size_t ji = (size_t)j * (size_t)n + (size_t)i;
            const double average = 0.5 * (white[ij] + white[ji]);
            white[ij] = average;
            white[ji] = average;
        }
        rc = aim_dsyev(n, white, evals, vectors);
    }
    if (rc == AIM_OK) {
        /* c = L^{-T} v_0; the eigenvectors of the whitened problem are Euclidean normalized. */
        for (int32_t i = n; i-- > 0;) {
            double value = vectors[(size_t)i * (size_t)n];
            for (int32_t k = i + 1; k < n; ++k)
                value -= chol[(size_t)k * (size_t)n + (size_t)i] * coeff[k];
            coeff[i] = value / chol[(size_t)i * (size_t)n + (size_t)i];
        }
        double snorm = 0.0;
        for (int32_t i = 0; i < n; ++i) for (int32_t j = 0; j < n; ++j)
            snorm += coeff[i] * space->S[(size_t)i * (size_t)n + (size_t)j] * coeff[j];
        if (!(snorm > 0.0) || !isfinite(snorm)) rc = AIM_ERR_PRECISION;
        else {
            const double norm_factor = 1.0 / sqrt(snorm);
            for (int32_t i = 0; i < n; ++i) coeff[i] *= norm_factor;
            double hnorm2 = 0.0, snorm2 = 0.0, rnorm2 = 0.0;
            for (int32_t i = 0; i < n; ++i) {
                for (int32_t j = 0; j < n; ++j) {
                    const size_t ij = (size_t)i * (size_t)n + (size_t)j;
                    hc[i] += (inv_a2 * space->T_y[ij] + inv_a * space->V_y[ij]) * coeff[j];
                    sc[i] += space->S[ij] * coeff[j];
                }
                const double residual = hc[i] - evals[0] * sc[i];
                hnorm2 += hc[i] * hc[i];
                snorm2 += sc[i] * sc[i];
                rnorm2 += residual * residual;
            }
            const double denom = sqrt(hnorm2) + fabs(evals[0]) * sqrt(snorm2);
            const double relative_residual = sqrt(rnorm2) / fmax(1.0, denom);
            if (!isfinite(relative_residual) || relative_residual > 1e-8) rc = AIM_ERR_PRECISION;
            else {
                *energy_out = evals[0];
                if (coefficients_out) memcpy(coefficients_out, coeff, (size_t)n * sizeof(double));
                if (residual_out) *residual_out = relative_residual;
            }
        }
    }
    free(chol); free(h); free(white); free(vectors); free(evals); free(coeff); free(hc); free(sc);
    return rc;
}
