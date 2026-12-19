/*
 * aim_state_check.c - An Exported State Against the Source Program's Own Data
 *
 * A WFX file names one state: a root, a symmetry and a density kind. These checks test that the matrix the loader read
 * is that state's matrix in the source program's own output, and that a deliberately wrong matrix is rejected; the
 * SCF reference check does the same for the Kramers pairs of an SCF reference. They compare arrays only; reading the
 * source program's files is the caller's task. Every sum runs in a fixed serial order, so repeated calls agree bit
 * for bit.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_internal.h"

static int aim_sc_finite(const double *a, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(a[i])) return 0;
    }
    return 1;
}

/* Element (i, j) of a source matrix in spinor order, from either form */
static void aim_sc_native(int32_t form, int32_t n, const double *re, const double *im, int32_t i, int32_t j,
                            double *out_re, double *out_im)
{
    if (form == AIM_STATE_NATIVE_SPINOR) {
        size_t ij = (size_t)i * (size_t)n + (size_t)j;
        *out_re = re[ij];
        *out_im = im ? im[ij] : 0.0;
        return;
    }
    *out_im = 0.0;
    if ((i & 1) != (j & 1)) {
        *out_re = 0.0;
        return;
    }
    size_t m = (size_t)(n / 2);
    *out_re = 0.5 * re[(size_t)(i / 2) * m + (size_t)(j / 2)];
}

int32_t aim_state_check_rdm(int32_t n_spinors, const double *wfx_re, const double *wfx_im, int32_t native_form,
                              const double *native_re, const double *native_im, const double *control_re,
                              const double *control_im, double tolerance, aim_state_rdm_report *report_out)
{
    if (!report_out) return AIM_ERR_ARG;
    memset(report_out, 0, sizeof *report_out);
    if (n_spinors < 1 || n_spinors > 46340 || !wfx_re || !wfx_im || !native_re || (!control_re && control_im) ||
        !isfinite(tolerance) || !(tolerance > 0.0)) {
        return AIM_ERR_ARG;
    }
    size_t nn = (size_t)n_spinors * (size_t)n_spinors, nn_native = nn;
    if (native_form == AIM_STATE_NATIVE_KRAMERS_PAIR) {
        if (n_spinors % 2 != 0 || native_im || control_im) return AIM_ERR_ARG;
        nn_native = (size_t)(n_spinors / 2) * (size_t)(n_spinors / 2);
    } else if (native_form != AIM_STATE_NATIVE_SPINOR) {
        return AIM_ERR_ARG;
    }
    if (!aim_sc_finite(wfx_re, nn) || !aim_sc_finite(wfx_im, nn) || !aim_sc_finite(native_re, nn_native) ||
        (native_im && !aim_sc_finite(native_im, nn_native)) ||
        (control_re && !aim_sc_finite(control_re, nn_native)) ||
        (control_im && !aim_sc_finite(control_im, nn_native))) {
        return AIM_ERR_ARG;
    }

    double diff = 0.0, control_diff = 0.0, wfx_herm = 0.0, native_herm = 0.0;
    double wfx_tr_re = 0.0, wfx_tr_im = 0.0, native_tr_re = 0.0, native_tr_im = 0.0;
    for (int32_t i = 0; i < n_spinors; ++i) {
        for (int32_t j = 0; j < n_spinors; ++j) {
            size_t ij = (size_t)i * (size_t)n_spinors + (size_t)j;
            size_t ji = (size_t)j * (size_t)n_spinors + (size_t)i;
            double n_re, n_im, nt_re, nt_im;
            aim_sc_native(native_form, n_spinors, native_re, native_im, i, j, &n_re, &n_im);
            aim_sc_native(native_form, n_spinors, native_re, native_im, j, i, &nt_re, &nt_im);
            double d = hypot(wfx_re[ij] - n_re, wfx_im[ij] - n_im);
            if (d > diff) diff = d;
            double hw = hypot(wfx_re[ij] - wfx_re[ji], wfx_im[ij] + wfx_im[ji]);
            if (hw > wfx_herm) wfx_herm = hw;
            double hn = hypot(n_re - nt_re, n_im + nt_im);
            if (hn > native_herm) native_herm = hn;
            if (control_re) {
                double c_re, c_im;
                aim_sc_native(native_form, n_spinors, control_re, control_im, i, j, &c_re, &c_im);
                double dc = hypot(wfx_re[ij] - c_re, wfx_im[ij] - c_im);
                if (dc > control_diff) control_diff = dc;
            }
            if (i == j) {
                wfx_tr_re += wfx_re[ij];
                wfx_tr_im += wfx_im[ij];
                native_tr_re += n_re;
                native_tr_im += n_im;
            }
        }
    }
    report_out->n_spinors = n_spinors;
    report_out->max_abs_difference = diff;
    report_out->matches = diff <= tolerance;
    report_out->control_supplied = control_re != NULL;
    report_out->control_max_abs_difference = control_diff;
    report_out->control_rejected = control_re != NULL && control_diff > tolerance;
    report_out->wfx_hermiticity = wfx_herm;
    report_out->native_hermiticity = native_herm;
    report_out->wfx_trace_re = wfx_tr_re;
    report_out->wfx_trace_im = wfx_tr_im;
    report_out->native_trace_re = native_tr_re;
    report_out->native_trace_im = native_tr_im;
    return AIM_OK;
}

int32_t aim_state_check_spectral(int32_t n, int32_t n_support, const double *d_re, const double *d_im,
                                   const double *v_re, const double *v_im, const double *occupations,
                                   double occupation_bound, int32_t n_weights, const double *weights,
                                   aim_state_spectral_report *report_out)
{
    if (!report_out) return AIM_ERR_ARG;
    memset(report_out, 0, sizeof *report_out);
    if (n < 1 || n > 46340 || n_support < 1 || n_support > n || !d_re || !d_im || !v_re || !v_im || !occupations ||
        !isfinite(occupation_bound) || !(occupation_bound > 0.0) || n_weights < 0 || (n_weights > 0 && !weights)) {
        return AIM_ERR_ARG;
    }
    size_t nn = (size_t)n * (size_t)n, nv = (size_t)n * (size_t)n_support;
    if (!aim_sc_finite(d_re, nn) || !aim_sc_finite(d_im, nn) || !aim_sc_finite(v_re, nv) ||
        !aim_sc_finite(v_im, nv) || !aim_sc_finite(occupations, (size_t)n_support) ||
        (n_weights > 0 && !aim_sc_finite(weights, (size_t)n_weights))) {
        return AIM_ERR_ARG;
    }

    /* the l1 norm of the negative occupations, accumulated as a positive number so that it is +0 when there are none */
    double occ_min = occupations[0], occ_max = occupations[0], negative_l1 = 0.0;
    int32_t n_negative = 0;
    for (int32_t k = 0; k < n_support; ++k) {
        double w = occupations[k];
        if (w < occ_min) occ_min = w;
        if (w > occ_max) occ_max = w;
        if (w < 0.0) {
            ++n_negative;
            negative_l1 -= w;
        }
    }
    /* the Frobenius norm as scale * sqrt(ssq), as LAPACK's dnrm2 does, so that it cannot overflow before the norm does */
    double d_scale = 0.0, residual_max = 0.0, fro_scale = 0.0, fro_ssq = 1.0;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            size_t ij = (size_t)i * (size_t)n + (size_t)j;
            double r_re = 0.0, r_im = 0.0;
            for (int32_t k = 0; k < n_support; ++k) {
                double a = v_re[(size_t)i * (size_t)n_support + (size_t)k];
                double b = v_im[(size_t)i * (size_t)n_support + (size_t)k];
                double c = v_re[(size_t)j * (size_t)n_support + (size_t)k];
                double d = v_im[(size_t)j * (size_t)n_support + (size_t)k];
                /* V(i,k) occ(k) conj(V(j,k)) */
                r_re += occupations[k] * (a * c + b * d);
                r_im += occupations[k] * (b * c - a * d);
            }
            double m = hypot(d_re[ij], d_im[ij]);
            if (m > d_scale) d_scale = m;
            double e_re = r_re - d_re[ij], e_im = r_im - d_im[ij];
            double e = hypot(e_re, e_im);
            if (e > residual_max) residual_max = e;
            const double parts[2] = {fabs(e_re), fabs(e_im)};
            for (int q = 0; q < 2; ++q) {
                if (parts[q] == 0.0) continue;
                if (fro_scale < parts[q]) {
                    fro_ssq = 1.0 + fro_ssq * (fro_scale / parts[q]) * (fro_scale / parts[q]);
                    fro_scale = parts[q];
                } else {
                    fro_ssq += (parts[q] / fro_scale) * (parts[q] / fro_scale);
                }
            }
        }
    }
    double weight_sum = 0.0;
    int32_t n_negative_weights = 0;
    for (int32_t k = 0; k < n_weights; ++k) {
        if (weights[k] < 0.0) {
            ++n_negative_weights;
            weight_sum += weights[k];
        }
    }
    double bound = 100.0 * DBL_EPSILON * (double)n * fmax(1.0, d_scale);
    double residual_frobenius = fro_scale * sqrt(fro_ssq);
    report_out->n_negative_occupations = n_negative;
    report_out->occupation_min = occ_min;
    report_out->occupation_max = occ_max;
    report_out->negative_occupation_l1 = negative_l1;
    report_out->occupations_admissible = negative_l1 <= occupation_bound && occ_min >= -occupation_bound;
    report_out->residual_max = residual_max;
    report_out->residual_frobenius = residual_frobenius;
    report_out->residual_bound = bound;
    report_out->within_bound = residual_max <= bound && residual_frobenius <= bound;
    report_out->n_negative_weights = n_negative_weights;
    report_out->negative_weight_sum = weight_sum;
    return AIM_OK;
}

/* ------------------------------------------------------------------------------------------------------------- *
 * SCF reference check
 * ------------------------------------------------------------------------------------------------------------- */

/* a * b into *out, or 0 when the product does not fit in a size_t */
static int aim_sc_mul(size_t a, size_t b, size_t *out)
{
    if (a != 0 && b > SIZE_MAX / a) return 0;
    *out = a * b;
    return 1;
}

/* A Frobenius norm as scale * sqrt(ssq), as LAPACK's dnrm2 does, so that it cannot overflow before the norm does */
typedef struct aim_sc_norm {
    double scale, ssq;
} aim_sc_norm;

static void aim_sc_norm_add(aim_sc_norm *s, double x)
{
    x = fabs(x);
    if (x == 0.0) return;
    if (s->scale < x) {
        s->ssq = 1.0 + s->ssq * (s->scale / x) * (s->scale / x);
        s->scale = x;
    } else {
        s->ssq += (x / s->scale) * (x / s->scale);
    }
}

static double aim_sc_norm_value(const aim_sc_norm *s)
{
    return s->scale * sqrt(s->ssq);
}

/* |a - b| into *delta_out, and the value of |a - b| / (atol + rtol max(|a|, |b|)). A difference that is not finite, which
 * means that a or b is not or that the subtraction overflows, gives infinity for both and never NaN. */
static double aim_sc_scaled(double a, double b, double atol, double rtol, double *delta_out)
{
    double delta = fabs(a - b);
    if (!isfinite(delta)) {
        *delta_out = INFINITY;
        return INFINITY;
    }
    *delta_out = delta;
    double limit = atol + rtol * fmax(fabs(a), fabs(b));
    return limit > 0.0 ? delta / limit : 0.0;
}

/* One component of the SCF reference check. The spin-summed primitive 1-RDM of each side, D(p, q) = sum over the pairs k
 * of n_k times the sum over c of Q[k][p][c] Q[k][q][c], is built one row p at a time. Each row goes into the max-abs
 * difference of the two sides and into the three Frobenius norms (the two matrices and their difference), and then
 * into the running densities at the probes: rho(j) gains chi[j][p] times the sum over q of D(p, q) chi[j][q]. The sums
 * over the pairs, the primitives and the probes run in ascending order. A 1-RDM element that is not finite makes both
 * results infinite. */
static void aim_sc_scf_block(size_t n_pairs, size_t n_prim, size_t n_probes, const double *occ_w, const double *occ_n,
                               const double *q_w, const double *q_n, const double *values, double *row_w,
                               double *row_n, double *rho_w, double *rho_n, double *max_abs_out, double *relative_out)
{
    aim_sc_norm norm_w = {0.0, 1.0}, norm_n = {0.0, 1.0}, norm_d = {0.0, 1.0};
    double max_abs = 0.0;
    int not_finite = 0;
    for (size_t p = 0; p < n_prim; ++p) {
        for (size_t q = 0; q < n_prim; ++q) {
            row_w[q] = 0.0;
            row_n[q] = 0.0;
        }
        for (size_t k = 0; k < n_pairs; ++k) {
            const double *pw = q_w + (k * n_prim + p) * 4, *pn = q_n + (k * n_prim + p) * 4;
            for (size_t q = 0; q < n_prim; ++q) {
                const double *cw = q_w + (k * n_prim + q) * 4, *cn = q_n + (k * n_prim + q) * 4;
                row_w[q] += occ_w[k] * (pw[0] * cw[0] + pw[1] * cw[1] + pw[2] * cw[2] + pw[3] * cw[3]);
                row_n[q] += occ_n[k] * (pn[0] * cn[0] + pn[1] * cn[1] + pn[2] * cn[2] + pn[3] * cn[3]);
            }
        }
        for (size_t q = 0; q < n_prim; ++q) {
            double d = row_w[q] - row_n[q];
            if (!isfinite(row_w[q]) || !isfinite(row_n[q]) || !isfinite(d)) not_finite = 1;
            if (fabs(d) > max_abs) max_abs = fabs(d);
            aim_sc_norm_add(&norm_w, row_w[q]);
            aim_sc_norm_add(&norm_n, row_n[q]);
            aim_sc_norm_add(&norm_d, d);
        }
        for (size_t j = 0; j < n_probes; ++j) {
            const double *chi = values + j * n_prim;
            double tw = 0.0, tn = 0.0;
            for (size_t q = 0; q < n_prim; ++q) {
                tw += row_w[q] * chi[q];
                tn += row_n[q] * chi[q];
            }
            rho_w[j] += chi[p] * tw;
            rho_n[j] += chi[p] * tn;
        }
    }
    double difference = aim_sc_norm_value(&norm_d);
    double scale = fmax(1.0, fmax(aim_sc_norm_value(&norm_w), aim_sc_norm_value(&norm_n)));
    if (not_finite || !isfinite(difference)) {
        *max_abs_out = INFINITY;
        *relative_out = INFINITY;
    } else {
        *max_abs_out = max_abs;
        *relative_out = difference / scale;
    }
}

int32_t aim_state_check_scf(int32_t n_pairs, int32_t n_large, int32_t n_small, int32_t n_probes,
                              const double *wfx_occupations, const double *native_occupations,
                              const double *wfx_energies, const double *native_energies, const double *wfx_large,
                              const double *native_large, const double *wfx_small, const double *native_small,
                              const double *large_values, const double *small_values,
                              const aim_state_scf_tolerances *tolerances, aim_state_scf_report *report_out)
{
    if (!report_out) return AIM_ERR_ARG;
    memset(report_out, 0, sizeof *report_out);
    if (n_pairs < 1 || n_large < 1 || n_small < 1 || n_probes < 1 || !wfx_occupations || !native_occupations ||
        !wfx_energies || !native_energies || !wfx_large || !native_large || !wfx_small || !native_small ||
        !large_values || !small_values) {
        return AIM_ERR_ARG;
    }
    aim_state_scf_tolerances tol = {1e-13, 1e-13, 1e-10, 1e-12, 1e-12, 2e-10, 2e-11};
    if (tolerances) {
        tol = *tolerances;
        const double supplied[7] = {tol.occupation_atol, tol.occupation_rtol, tol.energy_atol, tol.energy_rtol,
                                    tol.rdm_relative_frobenius, tol.density_atol, tol.density_rtol};
        for (int i = 0; i < 7; ++i) {
            if (!isfinite(supplied[i]) || !(supplied[i] > 0.0)) return AIM_ERR_ARG;
        }
    }

    /* the sizes of the arrays that C reads, and of the work array, all of which must fit in a size_t of bytes */
    const size_t np = (size_t)n_pairs, nl = (size_t)n_large, ns = (size_t)n_small, nq = (size_t)n_probes;
    const size_t widest = nl > ns ? nl : ns;
    size_t n_lcoef, n_scoef, n_lvalues, n_svalues, work_rows, work_probes, work_count, tmp;
    if (!aim_sc_mul(np, nl, &tmp) || !aim_sc_mul(tmp, 4, &n_lcoef) || n_lcoef > SIZE_MAX / sizeof(double) ||
        !aim_sc_mul(np, ns, &tmp) || !aim_sc_mul(tmp, 4, &n_scoef) || n_scoef > SIZE_MAX / sizeof(double) ||
        !aim_sc_mul(nq, nl, &n_lvalues) || n_lvalues > SIZE_MAX / sizeof(double) ||
        !aim_sc_mul(nq, ns, &n_svalues) || n_svalues > SIZE_MAX / sizeof(double) ||
        !aim_sc_mul(widest, 2, &work_rows) || !aim_sc_mul(nq, 2, &work_probes) ||
        work_rows > SIZE_MAX - work_probes || (work_count = work_rows + work_probes) > SIZE_MAX / sizeof(double)) {
        return AIM_ERR_ARG;
    }
    if (!aim_sc_finite(wfx_occupations, np) || !aim_sc_finite(native_occupations, np) ||
        !aim_sc_finite(wfx_energies, np) || !aim_sc_finite(native_energies, np) ||
        !aim_sc_finite(wfx_large, n_lcoef) || !aim_sc_finite(native_large, n_lcoef) ||
        !aim_sc_finite(wfx_small, n_scoef) || !aim_sc_finite(native_small, n_scoef) ||
        !aim_sc_finite(large_values, n_lvalues) || !aim_sc_finite(small_values, n_svalues)) {
        return AIM_ERR_ARG;
    }
    double *work = (double *)calloc(work_count, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *row_w = work, *row_n = work + widest, *rho_w = work + work_rows, *rho_n = work + work_rows + nq;

    /* the pairs: occupations, energies, and the electron count that each side's occupations add up to */
    double occ_abs = 0.0, occ_scaled = 0.0, energy_abs = 0.0, energy_scaled = 0.0, electrons_w = 0.0, electrons_n = 0.0;
    for (size_t k = 0; k < np; ++k) {
        double d, s;
        s = aim_sc_scaled(wfx_occupations[k], native_occupations[k], tol.occupation_atol, tol.occupation_rtol, &d);
        if (d > occ_abs) occ_abs = d;
        if (s > occ_scaled) occ_scaled = s;
        s = aim_sc_scaled(wfx_energies[k], native_energies[k], tol.energy_atol, tol.energy_rtol, &d);
        if (d > energy_abs) energy_abs = d;
        if (s > energy_scaled) energy_scaled = s;
        electrons_w += wfx_occupations[k];
        electrons_n += native_occupations[k];
    }

    /* the 1-RDMs of the large and then the small component; the densities at the probes gain both */
    double large_abs, large_relative, small_abs, small_relative;
    aim_sc_scf_block(np, nl, nq, wfx_occupations, native_occupations, wfx_large, native_large, large_values, row_w,
                       row_n, rho_w, rho_n, &large_abs, &large_relative);
    aim_sc_scf_block(np, ns, nq, wfx_occupations, native_occupations, wfx_small, native_small, small_values, row_w,
                       row_n, rho_w, rho_n, &small_abs, &small_relative);
    double density_abs = 0.0, density_scaled = 0.0;
    for (size_t j = 0; j < nq; ++j) {
        double d, s = aim_sc_scaled(rho_w[j], rho_n[j], tol.density_atol, tol.density_rtol, &d);
        if (d > density_abs) density_abs = d;
        if (s > density_scaled) density_scaled = s;
    }
    free(work);

    report_out->n_pairs = n_pairs;
    report_out->n_probes = n_probes;
    report_out->occupation_max_abs = occ_abs;
    report_out->occupation_max_scaled = occ_scaled;
    report_out->occupations_match = occ_scaled <= 1.0;
    report_out->energy_max_abs = energy_abs;
    report_out->energy_max_scaled = energy_scaled;
    report_out->energies_match = energy_scaled <= 1.0;
    report_out->large_max_abs = large_abs;
    report_out->large_relative_frobenius = large_relative;
    report_out->small_max_abs = small_abs;
    report_out->small_relative_frobenius = small_relative;
    report_out->rdm_match = large_relative <= tol.rdm_relative_frobenius && small_relative <= tol.rdm_relative_frobenius;
    report_out->density_max_abs = density_abs;
    report_out->density_max_scaled = density_scaled;
    report_out->density_match = density_scaled <= 1.0;
    report_out->wfx_electrons = electrons_w;
    report_out->native_electrons = electrons_n;
    return AIM_OK;
}
