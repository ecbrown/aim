/*
 * aim_sym_double_group.c -- explicit finite double-group products and spinor representation
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_sym_double_group.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define AIM_SYM_DOUBLE_GROUP_MATCH_TOL 1e-5
#define AIM_SYM_DOUBLE_GROUP_LIFT_TOL 1e-8
#define AIM_SYM_DOUBLE_GROUP_REP_TOL 1e-12

static double sym_dg_det3(const double R[9])
{
    return R[0] * (R[4] * R[8] - R[5] * R[7]) - R[1] * (R[3] * R[8] - R[5] * R[6]) +
           R[2] * (R[3] * R[7] - R[4] * R[6]);
}

static void sym_dg_real_product(const double A[9], const double B[9], double C[9])
{
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            double v = 0.0;
            for (int k = 0; k < 3; ++k) v += A[3 * i + k] * B[3 * k + j];
            C[3 * i + j] = v;
        }
}

static double sym_dg_matrix_distance(const double A[9], const double B[9])
{
    double worst = 0.0;
    for (int i = 0; i < 9; ++i) {
        const double d = fabs(A[i] - B[i]);
        if (d > worst) worst = d;
    }
    return worst;
}

static void sym_dg_quaternion_product(const double a[4], const double b[4], double c[4])
{
    c[0] = a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
    c[1] = a[0] * b[1] + b[0] * a[1] + a[2] * b[3] - a[3] * b[2];
    c[2] = a[0] * b[2] + b[0] * a[2] + a[3] * b[1] - a[1] * b[3];
    c[3] = a[0] * b[3] + b[0] * a[3] + a[1] * b[2] - a[2] * b[1];
}

static void sym_dg_complex_product_4(const double ar[16], const double ai[16], const double br[16], const double bi[16],
                                     double cr[16], double ci[16])
{
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            double re = 0.0, im = 0.0;
            for (int k = 0; k < 4; ++k) {
                const size_t ik = (size_t)i * 4u + (size_t)k;
                const size_t kj = (size_t)k * 4u + (size_t)j;
                re += ar[ik] * br[kj] - ai[ik] * bi[kj];
                im += ar[ik] * bi[kj] + ai[ik] * br[kj];
            }
            cr[(size_t)i * 4u + (size_t)j] = re;
            ci[(size_t)i * 4u + (size_t)j] = im;
        }
}

static int32_t sym_dg_validate_spatial(const aim_sym_group *spatial, double *worst_out)
{
    if (!spatial || !spatial->ops || spatial->n_ops <= 0 || spatial->n_ops > AIM_SYM_MAX_OPS) return AIM_ERR_ARG;
    double worst = 0.0;
    const double I[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    for (int32_t g = 0; g < spatial->n_ops; ++g) {
        const aim_sym_op *op = &spatial->ops[g];
        if (!isfinite(op->det)) return AIM_ERR_UNSUPPORTED;
        if (fabs(fabs(op->det) - 1.0) > 1e-8) return AIM_ERR_UNSUPPORTED;
        for (int i = 0; i < 9; ++i) if (!isfinite(op->R[i])) return AIM_ERR_UNSUPPORTED;
        const double d = sym_dg_det3(op->R);
        const double declared = op->det < 0.0 ? -1.0 : 1.0;
        const double de = fabs(d - declared);
        if (de > worst) worst = de;
        if (de > 1e-7) return AIM_ERR_UNSUPPORTED;
        for (int i = 0; i < 3; ++i) {
            if (!isfinite(op->t[i]) || fabs(op->t[i]) > 1e-10) return AIM_ERR_UNSUPPORTED;
            for (int j = 0; j < 3; ++j) {
                double dot = 0.0;
                for (int k = 0; k < 3; ++k) dot += op->R[3 * k + i] * op->R[3 * k + j];
                const double target = i == j ? 1.0 : 0.0;
                const double err = fabs(dot - target);
                if (err > worst) worst = err;
                if (err > 1e-8) return AIM_ERR_UNSUPPORTED;
            }
        }
        for (int32_t h = 0; h < g; ++h)
            if (sym_dg_matrix_distance(op->R, spatial->ops[h].R) < AIM_SYM_DOUBLE_GROUP_MATCH_TOL)
                return AIM_ERR_UNSUPPORTED;
    }
    if (sym_dg_matrix_distance(spatial->ops[0].R, I) > AIM_SYM_DOUBLE_GROUP_MATCH_TOL ||
        !spatial->ops[0].is_identity) return AIM_ERR_UNSUPPORTED;
    if (worst_out) *worst_out = worst;
    return AIM_OK;
}

void aim_sym_double_group_destroy(aim_sym_double_group *group)
{
    if (!group) return;
    free(group->spatial_product);
    free(group->lift_cocycle);
    free(group->product);
    free(group->inverse);
    free(group->spatial_index);
    free(group->central_sign);
    free(group->matrix_re);
    free(group->matrix_im);
    memset(group, 0, sizeof(*group));
}

static int32_t sym_dg_alloc(aim_sym_double_group *out, int32_t n)
{
    const size_t ns = (size_t)n;
    if (ns > SIZE_MAX / ns) return AIM_ERR_NOMEM;
    const size_t n2 = ns * ns;
    const size_t ne = 2u * ns;
    if (ne > SIZE_MAX / ne || ne > SIZE_MAX / (16u * sizeof(double))) return AIM_ERR_NOMEM;
    out->spatial_product = (int32_t *)malloc(n2 * sizeof(int32_t));
    out->lift_cocycle = (int8_t *)malloc(n2 * sizeof(int8_t));
    out->product = (int32_t *)malloc(ne * ne * sizeof(int32_t));
    out->inverse = (int32_t *)malloc(ne * sizeof(int32_t));
    out->spatial_index = (int32_t *)malloc(ne * sizeof(int32_t));
    out->central_sign = (int8_t *)malloc(ne * sizeof(int8_t));
    out->matrix_re = (double *)malloc(ne * 16u * sizeof(double));
    out->matrix_im = (double *)malloc(ne * 16u * sizeof(double));
    if (!out->spatial_product || !out->lift_cocycle || !out->product || !out->inverse || !out->spatial_index ||
        !out->central_sign || !out->matrix_re || !out->matrix_im) return AIM_ERR_NOMEM;
    out->n_spatial = n;
    out->n_elements = (int32_t)ne;
    out->central_element = 1;
    return AIM_OK;
}

static int32_t sym_dg_build_spatial_table(const aim_sym_group *spatial, aim_sym_double_group *out,
                                          const double *q, double *worst_out)
{
    const int32_t n = spatial->n_ops;
    double worst = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double Rij[9];
            sym_dg_real_product(spatial->ops[i].R, spatial->ops[j].R, Rij);
            int32_t k_best = -1;
            double best = AIM_SYM_DOUBLE_GROUP_MATCH_TOL;
            for (int32_t k = 0; k < n; ++k) {
                const double d = sym_dg_matrix_distance(Rij, spatial->ops[k].R);
                if (d < best) { best = d; k_best = k; }
            }
            if (k_best < 0) return AIM_ERR_CONVERGE;
            if (best > worst) worst = best;
            double qq[4];
            sym_dg_quaternion_product(q + (size_t)i * 4u, q + (size_t)j * 4u, qq);
            double dot = 0.0;
            for (int a = 0; a < 4; ++a) dot += qq[a] * q[(size_t)k_best * 4u + (size_t)a];
            const double lift_error = fabs(fabs(dot) - 1.0);
            if (lift_error > worst) worst = lift_error;
            if (lift_error > AIM_SYM_DOUBLE_GROUP_LIFT_TOL) return AIM_ERR_CONVERGE;
            out->spatial_product[(size_t)i * (size_t)n + (size_t)j] = k_best;
            out->lift_cocycle[(size_t)i * (size_t)n + (size_t)j] = (int8_t)(dot >= 0.0 ? 1 : -1);
        }
    }
    /* Closure and associativity of the spatial table and its SU(2) sign cocycle imply associativity of the expanded
     * 2n-element table. Check the exact integer identities here, then build and expose that expanded table below. */
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = 0; j < n; ++j)
            for (int32_t k = 0; k < n; ++k) {
                const size_t ij = (size_t)i * (size_t)n + (size_t)j;
                const size_t jk = (size_t)j * (size_t)n + (size_t)k;
                const int32_t ijk = out->spatial_product[(size_t)out->spatial_product[ij] * (size_t)n + (size_t)k];
                const int32_t ikj = out->spatial_product[(size_t)i * (size_t)n +
                                                         (size_t)out->spatial_product[jk]];
                if (ijk != ikj) return AIM_ERR_CONVERGE;
                const int lhs = out->lift_cocycle[ij] *
                    out->lift_cocycle[(size_t)out->spatial_product[ij] * (size_t)n + (size_t)k];
                const int rhs = out->lift_cocycle[jk] *
                    out->lift_cocycle[(size_t)i * (size_t)n + (size_t)out->spatial_product[jk]];
                if (lhs != rhs) return AIM_ERR_CONVERGE;
            }
    if (worst_out) *worst_out = worst;
    return AIM_OK;
}

static void sym_dg_make_element_matrix(const double q[4], double det, int8_t central_sign, double re[16], double im[16])
{
    double ur[4], ui[4];
    aim_sym_spinor_matrix(q, ur, ui);
    memset(re, 0, 16u * sizeof(double));
    memset(im, 0, 16u * sizeof(double));
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            const size_t u = (size_t)i * 2u + (size_t)j;
            const size_t l = (size_t)i * 4u + (size_t)j;
            const size_t s = (size_t)(i + 2) * 4u + (size_t)(j + 2);
            re[l] = (double)central_sign * ur[u];
            im[l] = (double)central_sign * ui[u];
            re[s] = (double)central_sign * det * ur[u];
            im[s] = (double)central_sign * det * ui[u];
        }
}

static double sym_dg_check_unitary(const double re[16], const double im[16])
{
    double worst = 0.0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            double r = 0.0, v = 0.0;
            for (int k = 0; k < 4; ++k) {
                const size_t ki = (size_t)k * 4u + (size_t)i;
                const size_t kj = (size_t)k * 4u + (size_t)j;
                r += re[ki] * re[kj] + im[ki] * im[kj];
                v += re[ki] * im[kj] - im[ki] * re[kj];
            }
            const double er = fabs(r - (i == j ? 1.0 : 0.0));
            if (er > worst) worst = er;
            if (fabs(v) > worst) worst = fabs(v);
        }
    return worst;
}

static int32_t sym_dg_build_representation(const aim_sym_group *spatial, const double *q, aim_sym_double_group *out)
{
    const int32_t ne = out->n_elements;
    for (int32_t g = 0; g < ne; ++g) {
        const int32_t k = g / 2;
        const int8_t sign = (g & 1) ? -1 : 1;
        out->spatial_index[g] = k;
        out->central_sign[g] = sign;
        sym_dg_make_element_matrix(q + (size_t)k * 4u, spatial->ops[k].det < 0.0 ? -1.0 : 1.0, sign,
                                   out->matrix_re + (size_t)g * 16u, out->matrix_im + (size_t)g * 16u);
        const double unitary = sym_dg_check_unitary(out->matrix_re + (size_t)g * 16u,
                                                     out->matrix_im + (size_t)g * 16u);
        if (unitary > out->max_representation_residual) out->max_representation_residual = unitary;
    }
    for (int32_t a = 0; a < ne; ++a)
        for (int32_t b = 0; b < ne; ++b) {
            const int32_t k = out->product[(size_t)a * (size_t)ne + (size_t)b];
            double pr[16], pi[16];
            sym_dg_complex_product_4(out->matrix_re + (size_t)a * 16u, out->matrix_im + (size_t)a * 16u,
                                     out->matrix_re + (size_t)b * 16u, out->matrix_im + (size_t)b * 16u, pr, pi);
            for (size_t e = 0; e < 16u; ++e) {
                const double dr = fabs(pr[e] - out->matrix_re[(size_t)k * 16u + e]);
                const double di = fabs(pi[e] - out->matrix_im[(size_t)k * 16u + e]);
                if (dr > out->max_representation_residual) out->max_representation_residual = dr;
                if (di > out->max_representation_residual) out->max_representation_residual = di;
            }
        }
    return out->max_representation_residual <= AIM_SYM_DOUBLE_GROUP_REP_TOL ? AIM_OK : AIM_ERR_CONVERGE;
}

int32_t aim_sym_double_group_build(const aim_sym_group *spatial, aim_sym_double_group *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    double residual = 0.0;
    int32_t rc = sym_dg_validate_spatial(spatial, &residual);
    if (rc != AIM_OK) return rc;
    const int32_t n = spatial->n_ops;
    if (n > INT32_MAX / 2) return AIM_ERR_NOMEM;
    double *q = (double *)malloc((size_t)n * 4u * sizeof(double));
    if (!q) return AIM_ERR_NOMEM;
    rc = sym_dg_alloc(out, n);
    if (rc != AIM_OK) { free(q); aim_sym_double_group_destroy(out); return rc; }
    out->max_spatial_residual = residual;
    for (int32_t k = 0; k < n; ++k) aim_sym_spinor_quaternion(&spatial->ops[k], q + (size_t)k * 4u);
    rc = sym_dg_build_spatial_table(spatial, out, q, &out->max_lift_residual);
    if (rc != AIM_OK) goto fail;
    const int32_t ne = out->n_elements;
    for (int32_t a = 0; a < ne; ++a)
        for (int32_t b = 0; b < ne; ++b) {
            const int32_t i = a / 2, j = b / 2;
            const size_t ij = (size_t)i * (size_t)n + (size_t)j;
            const int central = ((a & 1) ? -1 : 1) * ((b & 1) ? -1 : 1) * out->lift_cocycle[ij];
            const int32_t k = out->spatial_product[ij];
            out->product[(size_t)a * (size_t)ne + (size_t)b] = 2 * k + (central < 0 ? 1 : 0);
        }
    for (int32_t a = 0; a < ne; ++a) {
        out->inverse[a] = -1;
        for (int32_t b = 0; b < ne; ++b) {
            if (out->product[(size_t)a * (size_t)ne + (size_t)b] == 0 &&
                out->product[(size_t)b * (size_t)ne + (size_t)a] == 0) {
                out->inverse[a] = b;
                break;
            }
        }
        if (out->inverse[a] < 0 || out->product[(size_t)a * (size_t)ne] != a || out->product[(size_t)a] != a) {
            rc = AIM_ERR_CONVERGE;
            goto fail;
        }
    }
    rc = sym_dg_build_representation(spatial, q, out);
    if (rc != AIM_OK) goto fail;
    free(q);
    return AIM_OK;

fail:
    free(q);
    aim_sym_double_group_destroy(out);
    return rc;
}

int32_t aim_sym_double_group_matrix(const aim_sym_double_group *group, int32_t element, double real_out[16], double imag_out[16])
{
    if (!group || element < 0 || element >= group->n_elements || !real_out || !imag_out || !group->matrix_re || !group->matrix_im)
        return AIM_ERR_ARG;
    memcpy(real_out, group->matrix_re + (size_t)element * 16u, 16u * sizeof(double));
    memcpy(imag_out, group->matrix_im + (size_t)element * 16u, 16u * sizeof(double));
    return AIM_OK;
}

int32_t aim_sym_double_group_real_irreps(
    const aim_sym_double_group *group, double tolerance, aim_sym_rep **rep_out)
{
    if (!rep_out) return AIM_ERR_ARG;
    *rep_out = NULL;
    if (!group || group->n_elements < 1 || group->n_elements > AIM_SYM_MAX_OPS ||
        !group->product || !group->matrix_re || !group->matrix_im ||
        !isfinite(tolerance) || !(tolerance > 0.0)) return AIM_ERR_ARG;
    const size_t ne = (size_t)group->n_elements;
    if (ne > SIZE_MAX / 64u / sizeof(double)) return AIM_ERR_RANGE;
    double *realified = (double *)calloc(ne * 64u, sizeof(double));
    if (!realified) return AIM_ERR_NOMEM;
    for (int32_t element = 0; element < group->n_elements; ++element) {
        const double *re = group->matrix_re + (size_t)element * 16u;
        const double *im = group->matrix_im + (size_t)element * 16u;
        double *matrix = realified + (size_t)element * 64u;
        for (int32_t row = 0; row < 4; ++row)
            for (int32_t col = 0; col < 4; ++col) {
                const size_t c = (size_t)row * 4u + (size_t)col;
                matrix[(size_t)row * 8u + (size_t)col] = re[c];
                matrix[(size_t)row * 8u + 4u + (size_t)col] = -im[c];
                matrix[(size_t)(4 + row) * 8u + (size_t)col] = im[c];
                matrix[(size_t)(4 + row) * 8u + 4u + (size_t)col] = re[c];
            }
    }
    const int32_t rc = aim_sym_rep_create_faithful(
        group->n_elements, group->product, 8, realified, tolerance, rep_out);
    free(realified);
    return rc;
}

int32_t aim_sym_determinant_action(int32_t dimension, const double *matrix_re, const double *matrix_im, int32_t n_occupied,
                                   const int32_t *occupied, double tolerance, double *phase_re, double *phase_im,
                                   double *residual_out)
{
    if (dimension <= 0 || n_occupied < 0 || n_occupied > dimension || !matrix_re || !matrix_im ||
        (n_occupied > 0 && !occupied) || !phase_re || !phase_im || !isfinite(tolerance) || tolerance < 0.0)
        return AIM_ERR_ARG;
    *phase_re = 0.0;
    *phase_im = 0.0;
    if (residual_out) *residual_out = INFINITY;
    if (n_occupied == 0) {
        *phase_re = 1.0;
        *phase_im = 0.0;
        if (residual_out) *residual_out = 0.0;
        return AIM_OK;
    }
    const size_t nd = (size_t)dimension;
    if (nd > SIZE_MAX / nd) return AIM_ERR_NOMEM;
    const size_t no = (size_t)n_occupied;
    if (no > SIZE_MAX / no || no * no > SIZE_MAX / sizeof(double)) return AIM_ERR_NOMEM;
    for (int32_t a = 0; a < n_occupied; ++a) {
        if (occupied[a] < 0 || occupied[a] >= dimension) return AIM_ERR_ARG;
        for (int32_t b = 0; b < a; ++b) if (occupied[a] == occupied[b]) return AIM_ERR_ARG;
    }
    const size_t noo = no * no;
    double *ar = (double *)malloc(noo * sizeof(double));
    double *ai = (double *)malloc(noo * sizeof(double));
    if (!ar || !ai) { free(ar); free(ai); return AIM_ERR_NOMEM; }
    double residual = 0.0;
    for (int32_t a = 0; a < n_occupied; ++a) {
        const int32_t col = occupied[a];
        double outside2 = 0.0;
        for (int32_t row = 0; row < dimension; ++row) {
            const size_t rc = (size_t)row * (size_t)dimension + (size_t)col;
            if (!isfinite(matrix_re[rc]) || !isfinite(matrix_im[rc])) { free(ar); free(ai); return AIM_ERR_UNSUPPORTED; }
            int is_occupied = 0;
            for (int32_t b = 0; b < n_occupied; ++b) if (occupied[b] == row) { is_occupied = 1; break; }
            if (!is_occupied) {
                outside2 += matrix_re[rc] * matrix_re[rc] + matrix_im[rc] * matrix_im[rc];
            }
        }
        const double outside = sqrt(outside2);
        if (outside > residual) residual = outside;
        for (int32_t row = 0; row < n_occupied; ++row) {
            const size_t src = (size_t)occupied[row] * (size_t)dimension + (size_t)col;
            ar[(size_t)row * no + (size_t)a] = matrix_re[src];
            ai[(size_t)row * no + (size_t)a] = matrix_im[src];
        }
    }
    /* The occupied block must be unitary on the selected subspace. */
    for (int32_t a = 0; a < n_occupied; ++a)
        for (int32_t b = 0; b < n_occupied; ++b) {
            double re = 0.0, im = 0.0;
            for (int32_t row = 0; row < n_occupied; ++row) {
                const size_t ra = (size_t)row * no + (size_t)a;
                const size_t rb = (size_t)row * no + (size_t)b;
                re += ar[ra] * ar[rb] + ai[ra] * ai[rb];
                im += ar[ra] * ai[rb] - ai[ra] * ar[rb];
            }
            const double er = fabs(re - (a == b ? 1.0 : 0.0));
            if (er > residual) residual = er;
            if (fabs(im) > residual) residual = fabs(im);
        }
    if (residual_out) *residual_out = residual;
    if (residual > tolerance) { free(ar); free(ai); return AIM_ERR_UNSUPPORTED; }

    double det_re = 1.0, det_im = 0.0;
    int parity = 1;
    for (int32_t k = 0; k < n_occupied; ++k) {
        int32_t pivot_row = k;
        double pivot_abs = hypot(ar[(size_t)k * no + (size_t)k], ai[(size_t)k * no + (size_t)k]);
        for (int32_t row = k + 1; row < n_occupied; ++row) {
            const size_t rk = (size_t)row * no + (size_t)k;
            const double v = hypot(ar[rk], ai[rk]);
            if (v > pivot_abs) { pivot_abs = v; pivot_row = row; }
        }
        if (!(pivot_abs > DBL_MIN) || !isfinite(pivot_abs)) { free(ar); free(ai); return AIM_ERR_CONVERGE; }
        if (pivot_row != k) {
            for (int32_t col = k; col < n_occupied; ++col) {
                const size_t pk = (size_t)k * no + (size_t)col;
                const size_t pp = (size_t)pivot_row * no + (size_t)col;
                const double tr = ar[pk], ti = ai[pk];
                ar[pk] = ar[pp]; ai[pk] = ai[pp];
                ar[pp] = tr; ai[pp] = ti;
            }
            parity = -parity;
        }
        const size_t kk = (size_t)k * no + (size_t)k;
        const double pr = ar[kk], pi = ai[kk];
        const double next_re = det_re * pr - det_im * pi;
        det_im = det_re * pi + det_im * pr;
        det_re = next_re;
        const double den = pr * pr + pi * pi;
        for (int32_t row = k + 1; row < n_occupied; ++row) {
            const size_t rk = (size_t)row * no + (size_t)k;
            const double mr = (ar[rk] * pr + ai[rk] * pi) / den;
            const double mi = (ai[rk] * pr - ar[rk] * pi) / den;
            for (int32_t col = k + 1; col < n_occupied; ++col) {
                const size_t rc = (size_t)row * no + (size_t)col;
                const size_t kc = (size_t)k * no + (size_t)col;
                ar[rc] -= mr * ar[kc] - mi * ai[kc];
                ai[rc] -= mr * ai[kc] + mi * ar[kc];
            }
        }
    }
    free(ar);
    free(ai);
    *phase_re = (double)parity * det_re;
    *phase_im = (double)parity * det_im;
    return AIM_OK;
}

int32_t aim_sym_time_reversal_spinor(double real_out[16], double imag_out[16])
{
    if (!real_out || !imag_out) return AIM_ERR_ARG;
    memset(real_out, 0, 16u * sizeof(double));
    memset(imag_out, 0, 16u * sizeof(double));
    for (int base = 0; base <= 2; base += 2) {
        real_out[(size_t)base * 4u + (size_t)(base + 1)] = -1.0;
        real_out[(size_t)(base + 1) * 4u + (size_t)base] = 1.0;
    }
    return AIM_OK;
}

/* Compatibility for the original orbital certificate: return the spatial multiplication and SU(2) cocycle from the
 * explicit 2n-element object. */
AIM_INTERNAL int32_t aim_sym_double_group_signs(const aim_sym_group *spatial, int8_t *sign, int32_t *product, double *worst_dev)
{
    if (!sign || !product) return AIM_ERR_ARG;
    aim_sym_double_group group;
    int32_t rc = aim_sym_double_group_build(spatial, &group);
    if (rc != AIM_OK) return rc;
    const size_t n2 = (size_t)group.n_spatial * (size_t)group.n_spatial;
    memcpy(sign, group.lift_cocycle, n2 * sizeof(int8_t));
    memcpy(product, group.spatial_product, n2 * sizeof(int32_t));
    if (worst_dev) *worst_dev = group.max_lift_residual;
    aim_sym_double_group_destroy(&group);
    return AIM_OK;
}
