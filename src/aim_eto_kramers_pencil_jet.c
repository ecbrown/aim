/*
 * aim_eto_kramers_pencil_jet.c — matrix-normalized degenerate nonlinear-pencil response
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_eto_kramers_pencil_jet.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static void aim_eto_kp_partial_decode(int32_t index, int32_t *r_order, int32_t *e_order, int32_t *b_order)
{
    static const int32_t r_values[AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT] =
        {0, 1, 0, 0, 2, 1, 1, 0, 0, 2, 2, 1, 1, 0, 0};
    static const int32_t e_values[AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT] =
        {0, 0, 1, 0, 0, 1, 0, 2, 1, 1, 0, 2, 1, 3, 2};
    static const int32_t b_values[AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT] =
        {0, 0, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1};
    *r_order = r_values[index];
    *e_order = e_values[index];
    *b_order = b_values[index];
}

static void aim_eto_kp_jet_decode(int32_t index, int32_t *r_order, int32_t *b_order)
{
    static const int32_t r_values[AIM_ETO_KRAMERS_PENCIL_JET_COUNT] = {0, 1, 0, 2, 1, 2};
    static const int32_t b_values[AIM_ETO_KRAMERS_PENCIL_JET_COUNT] = {0, 0, 1, 0, 1, 1};
    *r_order = r_values[index];
    *b_order = b_values[index];
}

int32_t aim_eto_kramers_pencil_partial_index(int32_t r_order, int32_t e_order, int32_t b_order)
{
    for (int32_t index = 0; index < AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT; ++index) {
        int32_t r = 0, e = 0, b = 0;
        aim_eto_kp_partial_decode(index, &r, &e, &b);
        if (r == r_order && e == e_order && b == b_order) return index;
    }
    return -1;
}

int32_t aim_eto_kramers_pencil_jet_index(int32_t r_order, int32_t b_order)
{
    if (r_order == 0 && b_order == 0) return 0;
    if (r_order == 1 && b_order == 0) return 1;
    if (r_order == 0 && b_order == 1) return 2;
    if (r_order == 2 && b_order == 0) return 3;
    if (r_order == 1 && b_order == 1) return 4;
    if (r_order == 2 && b_order == 1) return 5;
    return -1;
}

static void aim_eto_kp_matmul(
    int32_t rows, int32_t inner, int32_t cols,
    const double *a_re, const double *a_im, const double *b_re, const double *b_im,
    double *out_re, double *out_im)
{
    for (int32_t i = 0; i < rows; ++i) {
        for (int32_t j = 0; j < cols; ++j) {
            double sr = 0.0, si = 0.0;
            for (int32_t k = 0; k < inner; ++k) {
                const size_t ik = (size_t)i * (size_t)inner + (size_t)k;
                const size_t kj = (size_t)k * (size_t)cols + (size_t)j;
                sr += a_re[ik] * b_re[kj] - a_im[ik] * b_im[kj];
                si += a_re[ik] * b_im[kj] + a_im[ik] * b_re[kj];
            }
            const size_t ij = (size_t)i * (size_t)cols + (size_t)j;
            out_re[ij] = sr;
            out_im[ij] = si;
        }
    }
}

static void aim_eto_kp_matmul2(
    const double *a_re, const double *a_im, const double *b_re, const double *b_im,
    double *out_re, double *out_im)
{
    aim_eto_kp_matmul(2, 2, 2, a_re, a_im, b_re, b_im, out_re, out_im);
}

static int32_t aim_eto_kp_symmetrize(
    int32_t n, const double *in_re, const double *in_im, double *out_re, double *out_im)
{
    const size_t n2 = (size_t)n * (size_t)n;
    double scale = 1.0;
    for (size_t k = 0; k < n2; ++k) {
        if (!isfinite(in_re[k]) || !isfinite(in_im[k])) return AIM_ERR_PRECISION;
        if (fabs(in_re[k]) > scale) scale = fabs(in_re[k]);
        if (fabs(in_im[k]) > scale) scale = fabs(in_im[k]);
    }
    const double tol = 512.0 * DBL_EPSILON * (double)n * scale;
    for (int32_t i = 0; i < n; ++i) {
        const size_t ii = (size_t)i * (size_t)n + (size_t)i;
        if (fabs(in_im[ii]) > tol) return AIM_ERR_PRECISION;
        out_re[ii] = in_re[ii];
        out_im[ii] = 0.0;
        for (int32_t j = i + 1; j < n; ++j) {
            const size_t ij = (size_t)i * (size_t)n + (size_t)j;
            const size_t ji = (size_t)j * (size_t)n + (size_t)i;
            if (fabs(in_re[ij] - in_re[ji]) > tol || fabs(in_im[ij] + in_im[ji]) > tol)
                return AIM_ERR_PRECISION;
            out_re[ij] = out_re[ji] = 0.5 * (in_re[ij] + in_re[ji]);
            out_im[ij] = 0.5 * (in_im[ij] - in_im[ji]);
            out_im[ji] = -out_im[ij];
        }
    }
    return AIM_OK;
}

static int32_t aim_eto_kp_hermitian2(double *re, double *im, double tolerance)
{
    double scale = 1.0;
    for (int k = 0; k < 4; ++k) {
        if (!isfinite(re[k]) || !isfinite(im[k])) return AIM_ERR_PRECISION;
        if (fabs(re[k]) > scale) scale = fabs(re[k]);
        if (fabs(im[k]) > scale) scale = fabs(im[k]);
    }
    if (fabs(im[0]) > tolerance * scale || fabs(im[3]) > tolerance * scale ||
        fabs(re[1] - re[2]) > tolerance * scale || fabs(im[1] + im[2]) > tolerance * scale)
        return AIM_ERR_PRECISION;
    im[0] = im[3] = 0.0;
    const double off_re = 0.5 * (re[1] + re[2]);
    const double off_im = 0.5 * (im[1] - im[2]);
    re[1] = re[2] = off_re;
    im[1] = off_im;
    im[2] = -off_im;
    return AIM_OK;
}

static double aim_eto_kp_max_abs(const double *re, const double *im, size_t count)
{
    double scale = 0.0;
    for (size_t k = 0; k < count; ++k) {
        if (!isfinite(re[k]) || !isfinite(im[k])) return INFINITY;
        const double ar = fabs(re[k]);
        const double ai = fabs(im[k]);
        if (ar > scale) scale = ar;
        if (ai > scale) scale = ai;
    }
    return scale;
}

static void aim_eto_kp_seed_metric(
    int32_t n, const double *pe_re, const double *pe_im,
    const double *seed_re, const double *seed_im,
    double *metric_re, double *metric_im, double *work_re, double *work_im)
{
    aim_eto_kp_matmul(n, n, 2, pe_re, pe_im, seed_re, seed_im, work_re, work_im);
    for (size_t k = 0; k < (size_t)n * 2u; ++k) {
        work_re[k] = -work_re[k];
        work_im[k] = -work_im[k];
    }
    /* `work` is -P_E seed, so form the sesquilinear seed^dagger work here. */
    for (int32_t a = 0; a < 2; ++a) {
        for (int32_t b = 0; b < 2; ++b) {
            double sr = 0.0, si = 0.0;
            for (int32_t i = 0; i < n; ++i) {
                const size_t ci = (size_t)i * 2u + (size_t)a;
                const size_t wi = (size_t)i * 2u + (size_t)b;
                sr += seed_re[ci] * work_re[wi] + seed_im[ci] * work_im[wi];
                si += seed_re[ci] * work_im[wi] - seed_im[ci] * work_re[wi];
            }
            metric_re[2 * a + b] = sr;
            metric_im[2 * a + b] = si;
        }
    }
}

static void aim_eto_kp_cdag_matrix_c(
    int32_t n, const double *c_left_re, const double *c_left_im,
    const double *matrix_re, const double *matrix_im,
    const double *c_right_re, const double *c_right_im,
    double *out_re, double *out_im, double *work_re, double *work_im)
{
    aim_eto_kp_matmul(n, n, 2, matrix_re, matrix_im, c_right_re, c_right_im, work_re, work_im);
    for (int32_t a = 0; a < 2; ++a) {
        for (int32_t b = 0; b < 2; ++b) {
            double sr = 0.0, si = 0.0;
            for (int32_t i = 0; i < n; ++i) {
                const size_t ci = (size_t)i * 2u + (size_t)a;
                const size_t wi = (size_t)i * 2u + (size_t)b;
                sr += c_left_re[ci] * work_re[wi] + c_left_im[ci] * work_im[wi];
                si += c_left_re[ci] * work_im[wi] - c_left_im[ci] * work_re[wi];
            }
            out_re[2 * a + b] = sr;
            out_im[2 * a + b] = si;
        }
    }
}

static void aim_eto_kp_build_x_powers(
    const double *x_re, const double *x_im, double *power_re, double *power_im)
{
    memset(power_re, 0, 4u * AIM_ETO_KRAMERS_PENCIL_JET_COUNT * 4u * sizeof(double));
    memset(power_im, 0, 4u * AIM_ETO_KRAMERS_PENCIL_JET_COUNT * 4u * sizeof(double));
    power_re[0] = 1.0;
    power_re[3] = 1.0;
    for (int32_t degree = 1; degree <= 3; ++degree) {
        for (int32_t slot = 0; slot < AIM_ETO_KRAMERS_PENCIL_JET_COUNT; ++slot) {
            int32_t ar = 0, ab = 0;
            aim_eto_kp_jet_decode(slot, &ar, &ab);
            double *out_re = power_re + ((size_t)degree * AIM_ETO_KRAMERS_PENCIL_JET_COUNT + (size_t)slot) * 4u;
            double *out_im = power_im + ((size_t)degree * AIM_ETO_KRAMERS_PENCIL_JET_COUNT + (size_t)slot) * 4u;
            for (int32_t xs = 1; xs < AIM_ETO_KRAMERS_PENCIL_JET_COUNT; ++xs) {
                int32_t xr = 0, xb = 0;
                aim_eto_kp_jet_decode(xs, &xr, &xb);
                if (xr > ar || xb > ab) continue;
                const int32_t prev = aim_eto_kramers_pencil_jet_index(ar - xr, ab - xb);
                if (prev < 0) continue;
                const double *a_re = power_re + ((size_t)(degree - 1) * AIM_ETO_KRAMERS_PENCIL_JET_COUNT + (size_t)prev) * 4u;
                const double *a_im = power_im + ((size_t)(degree - 1) * AIM_ETO_KRAMERS_PENCIL_JET_COUNT + (size_t)prev) * 4u;
                const double *b_re = x_re + (size_t)xs * 4u;
                const double *b_im = x_im + (size_t)xs * 4u;
                double tmp_re[4], tmp_im[4];
                aim_eto_kp_matmul2(a_re, a_im, b_re, b_im, tmp_re, tmp_im);
                for (int32_t k = 0; k < 4; ++k) {
                    out_re[k] += tmp_re[k];
                    out_im[k] += tmp_im[k];
                }
            }
        }
    }
}

static void aim_eto_kp_stationarity_known(
    int32_t n, int32_t target_slot,
    const double *p_re, const double *p_im,
    const double *c_re, const double *c_im,
    const double *x_power_re, const double *x_power_im,
    double *known_re, double *known_im, double *work_re, double *work_im)
{
    int32_t ar = 0, ab = 0;
    aim_eto_kp_jet_decode(target_slot, &ar, &ab);
    const size_t n2 = (size_t)n * (size_t)n;
    memset(known_re, 0, (size_t)n * 2u * sizeof(double));
    memset(known_im, 0, (size_t)n * 2u * sizeof(double));
    for (int32_t p = 0; p < AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT; ++p) {
        int32_t pr = 0, pe = 0, pb = 0;
        aim_eto_kp_partial_decode(p, &pr, &pe, &pb);
        if (pr > ar || pb > ab) continue;
        const int32_t rr = ar - pr, rb = ab - pb;
        const double *pm_re = p_re + (size_t)p * n2;
        const double *pm_im = p_im + (size_t)p * n2;
        for (int32_t cs = 0; cs < AIM_ETO_KRAMERS_PENCIL_JET_COUNT; ++cs) {
            int32_t cr = 0, cb = 0;
            aim_eto_kp_jet_decode(cs, &cr, &cb);
            if (cr > rr || cb > rb) continue;
            const int32_t xs = aim_eto_kramers_pencil_jet_index(rr - cr, rb - cb);
            if (xs < 0) continue;
            const double *cm_re = c_re + (size_t)cs * (size_t)n * 2u;
            const double *cm_im = c_im + (size_t)cs * (size_t)n * 2u;
            const double *xp_re = x_power_re + ((size_t)pe * AIM_ETO_KRAMERS_PENCIL_JET_COUNT + (size_t)xs) * 4u;
            const double *xp_im = x_power_im + ((size_t)pe * AIM_ETO_KRAMERS_PENCIL_JET_COUNT + (size_t)xs) * 4u;
            aim_eto_kp_matmul(n, n, 2, pm_re, pm_im, cm_re, cm_im, work_re, work_im);
            aim_eto_kp_matmul(n, 2, 2, work_re, work_im, xp_re, xp_im, work_re + (size_t)n * 2u,
                              work_im + (size_t)n * 2u);
            for (size_t k = 0; k < (size_t)n * 2u; ++k) {
                known_re[k] += work_re[(size_t)n * 2u + k];
                known_im[k] += work_im[(size_t)n * 2u + k];
            }
        }
    }
}

static int32_t aim_eto_kp_normalization_known(
    int32_t n, int32_t target_slot,
    const double *p_re, const double *p_im,
    const double *c_re, const double *c_im,
    const double *x_power_re, const double *x_power_im,
    double *norm_re, double *norm_im, double *work_re, double *work_im)
{
    int32_t ar = 0, ab = 0;
    aim_eto_kp_jet_decode(target_slot, &ar, &ab);
    const size_t n2 = (size_t)n * (size_t)n;
    double sandwich_re[AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT][AIM_ETO_KRAMERS_PENCIL_JET_COUNT]
                     [AIM_ETO_KRAMERS_PENCIL_JET_COUNT][4] = {{{{0.0}}}};
    double sandwich_im[AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT][AIM_ETO_KRAMERS_PENCIL_JET_COUNT]
                     [AIM_ETO_KRAMERS_PENCIL_JET_COUNT][4] = {{{{0.0}}}};
    memset(norm_re, 0, 4u * sizeof(double));
    memset(norm_im, 0, 4u * sizeof(double));
    for (int32_t p = 0; p < AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT; ++p) {
        int32_t pr = 0, pe = 0, pb = 0;
        aim_eto_kp_partial_decode(p, &pr, &pe, &pb);
        if (pe == 0 || pr > ar || pb > ab) continue;
        const double *pm_re = p_re + (size_t)p * n2;
        const double *pm_im = p_im + (size_t)p * n2;
        for (int32_t cl = 0; cl < AIM_ETO_KRAMERS_PENCIL_JET_COUNT; ++cl) {
            int32_t lr = 0, lb = 0;
            aim_eto_kp_jet_decode(cl, &lr, &lb);
            if (lr > ar - pr || lb > ab - pb) continue;
            const double *left_re = c_re + (size_t)cl * (size_t)n * 2u;
            const double *left_im = c_im + (size_t)cl * (size_t)n * 2u;
            for (int32_t cr = 0; cr < AIM_ETO_KRAMERS_PENCIL_JET_COUNT; ++cr) {
                int32_t rr = 0, rb = 0;
                aim_eto_kp_jet_decode(cr, &rr, &rb);
                if (lr + rr > ar - pr || lb + rb > ab - pb) continue;
                const double *right_re = c_re + (size_t)cr * (size_t)n * 2u;
                const double *right_im = c_im + (size_t)cr * (size_t)n * 2u;
                aim_eto_kp_cdag_matrix_c(n, left_re, left_im, pm_re, pm_im,
                                         right_re, right_im,
                                         sandwich_re[p][cl][cr], sandwich_im[p][cl][cr],
                                         work_re, work_im);
            }
        }
    }

    for (int32_t p = 0; p < AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT; ++p) {
        int32_t pr = 0, pe = 0, pb = 0;
        aim_eto_kp_partial_decode(p, &pr, &pe, &pb);
        if (pe == 0 || pr > ar || pb > ab) continue;
        const int32_t rr_left = ar - pr, rb_left = ab - pb;
        for (int32_t cl = 0; cl < AIM_ETO_KRAMERS_PENCIL_JET_COUNT; ++cl) {
            int32_t lr = 0, lb = 0;
            aim_eto_kp_jet_decode(cl, &lr, &lb);
            if (lr > rr_left || lb > rb_left) continue;
            for (int32_t cr = 0; cr < AIM_ETO_KRAMERS_PENCIL_JET_COUNT; ++cr) {
                int32_t rr = 0, rb = 0;
                aim_eto_kp_jet_decode(cr, &rr, &rb);
                if (lr + rr > rr_left || lb + rb > rb_left) continue;
                const int32_t xr_total = rr_left - lr - rr;
                const int32_t xb_total = rb_left - lb - rb;
                for (int32_t xl = 0; xl < AIM_ETO_KRAMERS_PENCIL_JET_COUNT; ++xl) {
                    int32_t xlr = 0, xlb = 0;
                    aim_eto_kp_jet_decode(xl, &xlr, &xlb);
                    if (xlr > xr_total || xlb > xb_total) continue;
                    const int32_t xr = aim_eto_kramers_pencil_jet_index(xr_total - xlr, xb_total - xlb);
                    if (xr < 0) continue;
                    for (int32_t left_power = 0; left_power < pe; ++left_power) {
                        const int32_t right_power = pe - 1 - left_power;
                        const double *lp_re = x_power_re + ((size_t)left_power * AIM_ETO_KRAMERS_PENCIL_JET_COUNT + (size_t)xl) * 4u;
                        const double *lp_im = x_power_im + ((size_t)left_power * AIM_ETO_KRAMERS_PENCIL_JET_COUNT + (size_t)xl) * 4u;
                        const double *sp_re = sandwich_re[p][cl][cr];
                        const double *sp_im = sandwich_im[p][cl][cr];
                        const double *rp_re = x_power_re + ((size_t)right_power * AIM_ETO_KRAMERS_PENCIL_JET_COUNT + (size_t)xr) * 4u;
                        const double *rp_im = x_power_im + ((size_t)right_power * AIM_ETO_KRAMERS_PENCIL_JET_COUNT + (size_t)xr) * 4u;
                        double tmp_re[4], tmp_im[4], term_re[4], term_im[4];
                        aim_eto_kp_matmul2(sp_re, sp_im, rp_re, rp_im, tmp_re, tmp_im);
                        aim_eto_kp_matmul2(lp_re, lp_im, tmp_re, tmp_im, term_re, term_im);
                        for (int32_t k = 0; k < 4; ++k) {
                            norm_re[k] -= term_re[k];
                            norm_im[k] -= term_im[k];
                        }
                    }
                }
            }
        }
    }
    return aim_eto_kp_hermitian2(norm_re, norm_im, 2e-8);
}

int32_t aim_eto_kramers_pencil_jet(
    int32_t n, const double *partial_taylor_re, const double *partial_taylor_im,
    const double *root_seed_re, const double *root_seed_im,
    double kernel_tol, double gap_tol,
    double *frame_taylor_re, double *frame_taylor_im,
    double *energy_taylor_re, double *energy_taylor_im)
{
    if (n < 2 || n > AIM_ETO_KRAMERS_PENCIL_MAX_DIM || !partial_taylor_re || !partial_taylor_im ||
        !root_seed_re || !root_seed_im || !frame_taylor_re || !frame_taylor_im ||
        !energy_taylor_re || !energy_taylor_im || frame_taylor_re == frame_taylor_im ||
        energy_taylor_re == energy_taylor_im || !isfinite(kernel_tol) || !isfinite(gap_tol) ||
        !(kernel_tol > 0.0) || !(gap_tol >= kernel_tol))
        return (n > AIM_ETO_KRAMERS_PENCIL_MAX_DIM) ? AIM_ERR_RANGE : AIM_ERR_ARG;
    const size_t n_size = (size_t)n;
    if (n_size > SIZE_MAX / n_size) return AIM_ERR_RANGE;
    const size_t n2 = n_size * n_size;
    if ((size_t)AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT > SIZE_MAX / n2 ||
        (size_t)AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT * n2 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    const size_t p_len = (size_t)AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT * n2;
    const size_t c_len = (size_t)AIM_ETO_KRAMERS_PENCIL_JET_COUNT * n_size * 2u;
    const size_t x_len = (size_t)AIM_ETO_KRAMERS_PENCIL_JET_COUNT * 4u;
    double *p_re = (double *)calloc(p_len, sizeof(double));
    double *p_im = (double *)calloc(p_len, sizeof(double));
    double *c_re = (double *)calloc(c_len, sizeof(double));
    double *c_im = (double *)calloc(c_len, sizeof(double));
    double *x_re = (double *)calloc(x_len, sizeof(double));
    double *x_im = (double *)calloc(x_len, sizeof(double));
    double *evals = (double *)calloc(n_size, sizeof(double));
    double *u_re = (double *)calloc(n2, sizeof(double));
    double *u_im = (double *)calloc(n2, sizeof(double));
    double *work_re = (double *)calloc(8u * n_size * 2u, sizeof(double));
    double *work_im = (double *)calloc(8u * n_size * 2u, sizeof(double));
    if (!p_re || !p_im || !c_re || !c_im || !x_re || !x_im || !evals || !u_re || !u_im || !work_re || !work_im) {
        free(p_re); free(p_im); free(c_re); free(c_im); free(x_re); free(x_im);
        free(evals); free(u_re); free(u_im); free(work_re); free(work_im);
        return AIM_ERR_NOMEM;
    }
    double *tmp_re = work_re;
    double *tmp_im = work_im;
    double *known_re = work_re + 2u * n_size * 2u;
    double *known_im = work_im + 2u * n_size * 2u;
    double *rhs_re = work_re + 3u * n_size * 2u;
    double *rhs_im = work_im + 3u * n_size * 2u;
    double *cperp_re = work_re + 4u * n_size * 2u;
    double *cperp_im = work_im + 4u * n_size * 2u;
    double *pe_c_re = work_re + 5u * n_size * 2u;
    double *pe_c_im = work_im + 5u * n_size * 2u;

    int32_t rc = AIM_OK;
    for (int32_t p = 0; p < AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT && rc == AIM_OK; ++p) {
        rc = aim_eto_kp_symmetrize(n, partial_taylor_re + (size_t)p * n2,
            partial_taylor_im + (size_t)p * n2, p_re + (size_t)p * n2, p_im + (size_t)p * n2);
    }
    const int32_t p0 = aim_eto_kramers_pencil_partial_index(0, 0, 0);
    const int32_t pe = aim_eto_kramers_pencil_partial_index(0, 1, 0);
    if (rc == AIM_OK) rc = aim_hermitian_eig(n, p_re + (size_t)p0 * n2,
                                              p_im + (size_t)p0 * n2, evals, u_re, u_im);

    int32_t kernel_index[2] = {-1, -1};
    double operator_scale = 1.0;
    for (size_t k = 0; k < n2; ++k) {
        if (fabs(p_re[(size_t)p0 * n2 + k]) > operator_scale) operator_scale = fabs(p_re[(size_t)p0 * n2 + k]);
        if (fabs(p_im[(size_t)p0 * n2 + k]) > operator_scale) operator_scale = fabs(p_im[(size_t)p0 * n2 + k]);
    }
    if (rc == AIM_OK) {
        int32_t n_kernel = 0;
        for (int32_t i = 0; i < n; ++i) {
            if (!isfinite(evals[i])) { rc = AIM_ERR_PRECISION; break; }
            if (fabs(evals[i]) <= kernel_tol * operator_scale) {
                if (n_kernel < 2) kernel_index[n_kernel] = i;
                ++n_kernel;
            } else if (fabs(evals[i]) <= gap_tol * operator_scale) {
                rc = AIM_ERR_PRECISION;
            }
        }
        if (rc == AIM_OK && n_kernel != 2) rc = AIM_ERR_PRECISION;
        if (rc == AIM_OK && kernel_index[0] < 0) rc = AIM_ERR_PRECISION;
    }

    if (rc == AIM_OK) {
        for (size_t k = 0; k < n_size * 2u; ++k) {
            if (!isfinite(root_seed_re[k]) || !isfinite(root_seed_im[k])) rc = AIM_ERR_PRECISION;
        }
    }
    if (rc == AIM_OK) {
        double seed_metric_re[4], seed_metric_im[4], metric_eval[2], metric_u_re[4], metric_u_im[4];
        aim_eto_kp_seed_metric(n, p_re + (size_t)pe * n2, p_im + (size_t)pe * n2,
                               root_seed_re, root_seed_im,
                               seed_metric_re, seed_metric_im, tmp_re, tmp_im);
        rc = aim_eto_kp_hermitian2(seed_metric_re, seed_metric_im, 2e-9);
        if (rc == AIM_OK) rc = aim_hermitian_eig(2, seed_metric_re, seed_metric_im,
                                                  metric_eval, metric_u_re, metric_u_im);
        if (rc == AIM_OK && (!(metric_eval[0] > 256.0 * DBL_EPSILON) || !(metric_eval[1] > 0.0)))
            rc = AIM_ERR_PRECISION;
        if (rc == AIM_OK) {
            double invsqrt_re[4] = {0}, invsqrt_im[4] = {0};
            for (int32_t a = 0; a < 2; ++a) {
                for (int32_t b = 0; b < 2; ++b) {
                    for (int32_t k = 0; k < 2; ++k) {
                        const double factor = 1.0 / sqrt(metric_eval[k]);
                        const double ar = metric_u_re[2 * a + k], ai = metric_u_im[2 * a + k];
                        const double br = metric_u_re[2 * b + k], bi = -metric_u_im[2 * b + k];
                        invsqrt_re[2 * a + b] += factor * (ar * br - ai * bi);
                        invsqrt_im[2 * a + b] += factor * (ar * bi + ai * br);
                    }
                }
            }
            aim_eto_kp_matmul(n, 2, 2, root_seed_re, root_seed_im,
                              invsqrt_re, invsqrt_im, c_re, c_im);
        }
    }

    if (rc == AIM_OK) {
        /* Check that the supplied, physically normalized seed spans the exact
         * two-dimensional kernel, then establish the base energy derivative. */
        double max_seed_res = 0.0;
        for (int32_t i = 0; i < n; ++i) {
            for (int32_t a = 0; a < 2; ++a) {
                double rr = 0.0, ii = 0.0;
                for (int32_t j = 0; j < n; ++j) {
                    const size_t ij = (size_t)i * n_size + (size_t)j;
                    const size_t ja = (size_t)j * 2u + (size_t)a;
                    rr += p_re[(size_t)p0 * n2 + ij] * c_re[ja] - p_im[(size_t)p0 * n2 + ij] * c_im[ja];
                    ii += p_re[(size_t)p0 * n2 + ij] * c_im[ja] + p_im[(size_t)p0 * n2 + ij] * c_re[ja];
                }
                const double value = hypot(rr, ii);
                if (!isfinite(value)) rc = AIM_ERR_PRECISION;
                if (value > max_seed_res) max_seed_res = value;
            }
        }
        if (max_seed_res > 16.0 * kernel_tol * operator_scale) rc = AIM_ERR_PRECISION;
    }

    if (rc == AIM_OK) {
        double norm0_re[4], norm0_im[4];
        aim_eto_kp_cdag_matrix_c(n, c_re, c_im,
            p_re + (size_t)pe * n2, p_im + (size_t)pe * n2,
            c_re, c_im, norm0_re, norm0_im, tmp_re, tmp_im);
        for (int32_t k = 0; k < 4; ++k) {
            norm0_re[k] = -norm0_re[k];
            norm0_im[k] = -norm0_im[k];
        }
        const double norm0_error = fmax(
            fmax(fabs(norm0_re[0] - 1.0), fabs(norm0_re[3] - 1.0)),
            fmax(fabs(norm0_re[1]), fmax(fabs(norm0_re[2]),
                fmax(fabs(norm0_im[0]), fmax(fabs(norm0_im[1]),
                    fmax(fabs(norm0_im[2]), fabs(norm0_im[3])))))));
        const double norm0_tol = fmax(4096.0 * DBL_EPSILON * (double)n, 32.0 * kernel_tol);
        if (!isfinite(aim_eto_kp_max_abs(norm0_re, norm0_im, 4u)) || norm0_error > norm0_tol)
            rc = AIM_ERR_PRECISION;
    }

    if (rc == AIM_OK) {
        aim_eto_kp_matmul(n, n, 2, p_re + (size_t)pe * n2, p_im + (size_t)pe * n2,
                          c_re, c_im, pe_c_re, pe_c_im);
        x_re[0] = 0.0;
        x_im[0] = 0.0;
    }

    for (int32_t slot = 1; slot < AIM_ETO_KRAMERS_PENCIL_JET_COUNT && rc == AIM_OK; ++slot) {
        double power_re[4 * AIM_ETO_KRAMERS_PENCIL_JET_COUNT * 4];
        double power_im[4 * AIM_ETO_KRAMERS_PENCIL_JET_COUNT * 4];
        aim_eto_kp_build_x_powers(x_re, x_im, power_re, power_im);
        aim_eto_kp_stationarity_known(n, slot, p_re, p_im, c_re, c_im,
                                      power_re, power_im, known_re, known_im, tmp_re, tmp_im);

        double *energy_re = x_re + (size_t)slot * 4u;
        double *energy_im = x_im + (size_t)slot * 4u;
        for (int32_t a = 0; a < 2; ++a) {
            for (int32_t b = 0; b < 2; ++b) {
                double er = 0.0, ei = 0.0;
                for (int32_t i = 0; i < n; ++i) {
                    const size_t ci = (size_t)i * 2u + (size_t)a;
                    const size_t ki = (size_t)i * 2u + (size_t)b;
                    er += c_re[ci] * known_re[ki] + c_im[ci] * known_im[ki];
                    ei += c_re[ci] * known_im[ki] - c_im[ci] * known_re[ki];
                }
                energy_re[2 * a + b] = er;
                energy_im[2 * a + b] = ei;
            }
        }
        rc = aim_eto_kp_hermitian2(energy_re, energy_im, 5e-8);
        int32_t ar = 0, ab = 0;
        aim_eto_kp_jet_decode(slot, &ar, &ab);
        (void)ar;
        if (rc == AIM_OK && ab == 0) {
            const double diag = 0.5 * (energy_re[0] + energy_re[3]);
            const double scale = 1.0 + fmax(fabs(energy_re[0]), fabs(energy_re[3]));
            if (fabs(energy_re[0] - energy_re[3]) > 5e-8 * scale ||
                fabs(energy_re[1]) > 5e-8 * scale || fabs(energy_im[1]) > 5e-8 * scale)
                rc = AIM_ERR_PRECISION;
            energy_re[0] = energy_re[3] = diag;
            energy_re[1] = energy_re[2] = 0.0;
            energy_im[0] = energy_im[1] = energy_im[2] = energy_im[3] = 0.0;
        }
        if (rc != AIM_OK) break;

        for (int32_t i = 0; i < n; ++i) {
            for (int32_t a = 0; a < 2; ++a) {
                double rr = 0.0, ii = 0.0;
                for (int32_t k = 0; k < 2; ++k) {
                    const size_t ik = (size_t)i * 2u + (size_t)k;
                    rr += pe_c_re[ik] * energy_re[2 * k + a] - pe_c_im[ik] * energy_im[2 * k + a];
                    ii += pe_c_re[ik] * energy_im[2 * k + a] + pe_c_im[ik] * energy_re[2 * k + a];
                }
                const size_t ia = (size_t)i * 2u + (size_t)a;
                rhs_re[ia] = -known_re[ia] - rr;
                rhs_im[ia] = -known_im[ia] - ii;
            }
        }

        memset(cperp_re, 0, n_size * 2u * sizeof(double));
        memset(cperp_im, 0, n_size * 2u * sizeof(double));
        for (int32_t eig = 0; eig < n; ++eig) {
            if (eig == kernel_index[0] || eig == kernel_index[1]) continue;
            const double den = evals[eig];
            if (fabs(den) <= gap_tol * operator_scale) { rc = AIM_ERR_PRECISION; break; }
            for (int32_t a = 0; a < 2; ++a) {
                double pr = 0.0, pi = 0.0;
                for (int32_t i = 0; i < n; ++i) {
                    const size_t ui = (size_t)i * n_size + (size_t)eig;
                    const size_t ia = (size_t)i * 2u + (size_t)a;
                    pr += u_re[ui] * rhs_re[ia] + u_im[ui] * rhs_im[ia];
                    pi += u_re[ui] * rhs_im[ia] - u_im[ui] * rhs_re[ia];
                }
                pr /= den;
                pi /= den;
                for (int32_t i = 0; i < n; ++i) {
                    const size_t ui = (size_t)i * n_size + (size_t)eig;
                    const size_t ia = (size_t)i * 2u + (size_t)a;
                    cperp_re[ia] += u_re[ui] * pr - u_im[ui] * pi;
                    cperp_im[ia] += u_re[ui] * pi + u_im[ui] * pr;
                }
            }
        }
        if (rc != AIM_OK) break;

        /* Rebuild powers after X_(r,b) is known. The normalization divided
         * difference contains terms linear in this energy jet through P_EE. */
        aim_eto_kp_build_x_powers(x_re, x_im, power_re, power_im);
        double norm_known_re[4], norm_known_im[4];
        rc = aim_eto_kp_normalization_known(n, slot, p_re, p_im, c_re, c_im,
                                            power_re, power_im,
                                            norm_known_re, norm_known_im, tmp_re, tmp_im);
        if (rc != AIM_OK) break;
        double overlap_re[4], overlap_im[4], gauge_re[4], gauge_im[4];
        /* Form C0^dagger (-P_E) C_perp for the matrix gauge overlap. */
        for (int32_t i = 0; i < n; ++i) {
            for (int32_t a = 0; a < 2; ++a) {
                double rr = 0.0, ii = 0.0;
                for (int32_t k = 0; k < n; ++k) {
                    const size_t ik = (size_t)i * n_size + (size_t)k;
                    const size_t ka = (size_t)k * 2u + (size_t)a;
                    rr += -p_re[(size_t)pe * n2 + ik] * cperp_re[ka] +
                          p_im[(size_t)pe * n2 + ik] * cperp_im[ka];
                    ii += -p_re[(size_t)pe * n2 + ik] * cperp_im[ka] -
                          p_im[(size_t)pe * n2 + ik] * cperp_re[ka];
                }
                tmp_re[(size_t)i * 2u + (size_t)a] = rr;
                tmp_im[(size_t)i * 2u + (size_t)a] = ii;
            }
        }
        for (int32_t a = 0; a < 2; ++a) {
            for (int32_t b = 0; b < 2; ++b) {
                double rr = 0.0, ii = 0.0;
                for (int32_t i = 0; i < n; ++i) {
                    const size_t ia = (size_t)i * 2u + (size_t)a;
                    const size_t ib = (size_t)i * 2u + (size_t)b;
                    rr += c_re[ia] * tmp_re[ib] + c_im[ia] * tmp_im[ib];
                    ii += c_re[ia] * tmp_im[ib] - c_im[ia] * tmp_re[ib];
                }
                overlap_re[2 * a + b] = rr;
                overlap_im[2 * a + b] = ii;
            }
        }
        for (int32_t k = 0; k < 4; ++k) {
            gauge_re[k] = -0.5 * norm_known_re[k] - overlap_re[k];
            gauge_im[k] = -0.5 * norm_known_im[k] - overlap_im[k];
        }
        for (int32_t k = 0; k < 4; ++k) {
            if (!isfinite(gauge_re[k]) || !isfinite(gauge_im[k])) rc = AIM_ERR_PRECISION;
        }
        if (rc != AIM_OK) break;
        aim_eto_kp_matmul(n, 2, 2, c_re, c_im, gauge_re, gauge_im,
                          tmp_re, tmp_im);
        double *frame_re = c_re + (size_t)slot * n_size * 2u;
        double *frame_im = c_im + (size_t)slot * n_size * 2u;
        for (size_t k = 0; k < n_size * 2u; ++k) {
            frame_re[k] = cperp_re[k] + tmp_re[k];
            frame_im[k] = cperp_im[k] + tmp_im[k];
        }

        /* Verify the coefficient of P(E(R,B),R,B) C(R,B) at this jet order. */
        aim_eto_kp_matmul(n, n, 2, p_re + (size_t)p0 * n2, p_im + (size_t)p0 * n2,
                          frame_re, frame_im, tmp_re, tmp_im);
        const double stationarity_scale = fmax(1.0, aim_eto_kp_max_abs(tmp_re, tmp_im, n_size * 2u));
        for (size_t k = 0; k < n_size * 2u; ++k) {
            double er = 0.0, ei = 0.0;
            for (int32_t j = 0; j < 2; ++j) {
                const size_t kj = k / 2u * 2u + (size_t)j;
                const int32_t a = (int32_t)(k % 2u);
                er += pe_c_re[kj] * energy_re[2 * j + a] - pe_c_im[kj] * energy_im[2 * j + a];
                ei += pe_c_re[kj] * energy_im[2 * j + a] + pe_c_im[kj] * energy_re[2 * j + a];
            }
            tmp_re[k] += er + known_re[k];
            tmp_im[k] += ei + known_im[k];
        }
        const double residual_scale = fmax(stationarity_scale,
            fmax(1.0, fmax(aim_eto_kp_max_abs(known_re, known_im, n_size * 2u),
                aim_eto_kp_max_abs(pe_c_re, pe_c_im, n_size * 2u) *
                aim_eto_kp_max_abs(energy_re, energy_im, 4u))));
        const double residual_tol = fmax(8192.0 * DBL_EPSILON * (double)n, 16.0 * kernel_tol);
        const double residual_max = aim_eto_kp_max_abs(tmp_re, tmp_im, n_size * 2u);
        if (!isfinite(residual_scale) || !isfinite(residual_max) ||
            residual_max > residual_tol * residual_scale)
            rc = AIM_ERR_PRECISION;
        if (rc != AIM_OK) break;

        /* The full divided-difference norm coefficient must vanish. */
        double norm_check_re[4], norm_check_im[4];
        rc = aim_eto_kp_normalization_known(n, slot, p_re, p_im, c_re, c_im,
            power_re, power_im, norm_check_re, norm_check_im, tmp_re, tmp_im);
        if (rc != AIM_OK) break;
        const double norm_error = aim_eto_kp_max_abs(norm_check_re, norm_check_im, 4u);
        const double norm_tol = fmax(8192.0 * DBL_EPSILON * (double)n, 64.0 * kernel_tol);
        if (norm_error > norm_tol) rc = AIM_ERR_PRECISION;
    }

    if (rc == AIM_OK) {
        memcpy(frame_taylor_re, c_re, c_len * sizeof(double));
        memcpy(frame_taylor_im, c_im, c_len * sizeof(double));
        memcpy(energy_taylor_re, x_re, x_len * sizeof(double));
        memcpy(energy_taylor_im, x_im, x_len * sizeof(double));
    }
    free(p_re); free(p_im); free(c_re); free(c_im); free(x_re); free(x_im);
    free(evals); free(u_re); free(u_im); free(work_re); free(work_im);
    return rc;
}
