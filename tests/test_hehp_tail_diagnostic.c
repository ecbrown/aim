/*
 * test_hehp_tail_diagnostic.c -- Fixture-specific asymptotic density estimate and fail-closed exterior ledger
 * diagnostic for asymmetric HeH+.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct aim_hehp_tail_estimate {
    double alpha;
    double leading_norm;
    double radius;
    double relative_remainder_estimate;
    double log_gradient_remainder_estimate;
    double radial_inward_margin_estimate;
    double angular_speed_estimate;
} aim_hehp_tail_estimate;

static double aim_hehp_distance(const double a[3], const double b[3])
{
    return hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]);
}

static double aim_hehp_double_up(long double value)
{
    double result = (double)value;
    if ((long double)result < value) result = nextafter(result, INFINITY);
    return result;
}

static double aim_hehp_double_down(long double value)
{
    double result = (double)value;
    if ((long double)result > value) result = nextafter(result, -INFINITY);
    return result;
}

static int32_t aim_hehp_density_eval(
    void *user,
    const double xyz[3],
    int32_t deriv_order,
    double *scratch,
    double *rho,
    double grad[3],
    double hess[9])
{
    const aim_wfn *wfn = (const aim_wfn *)user;
    if (!wfn || !xyz || !scratch || !rho || deriv_order < 0 || deriv_order > 2) return AIM_ERR_ARG;
    aim_eval_density_point_buf(wfn, xyz, deriv_order, scratch, rho, grad, hess, NULL, NULL, NULL);
    if (!isfinite(*rho) || (deriv_order >= 1 && (!grad || !aim_all_finite(grad, 3))) ||
        (deriv_order >= 2 && (!hess || !aim_all_finite(hess, 9)))) return AIM_ERR_RANGE;
    return AIM_OK;
}

static int32_t aim_hehp_cap_green_flux(
    const aim_wfn *wfn,
    const aim_ias_patch_geometry *geom,
    double *cap_flux_out)
{
    if (!wfn || !geom || !cap_flux_out || geom->nq_cap <= 0 || !geom->Pq_cap || !geom->Nq_cap) return AIM_ERR_ARG;
    if (wfn->n_xc_modes < 0) return AIM_ERR_RANGE;
    const size_t n_mode = 1u + (size_t)wfn->n_xc_modes;
    if (n_mode > SIZE_MAX / (4u * sizeof(double))) return AIM_ERR_RANGE;
    double *scratch = (double *)calloc(4u * n_mode, sizeof(double));
    if (!scratch) return AIM_ERR_NOMEM;
    double sum = 0.0;
    int32_t status = AIM_OK;
    for (int32_t q = 0; q < geom->nq_cap && status == AIM_OK; ++q) {
        double flux[3] = {0.0, 0.0, 0.0};
        status = aim_eval_maxwell_green_flux_point(wfn, &geom->Pq_cap[3 * (size_t)q], scratch, flux);
        if (status == AIM_OK) {
            const double *normal_area = &geom->Nq_cap[3 * (size_t)q];
            sum += flux[0] * normal_area[0] + flux[1] * normal_area[1] + flux[2] * normal_area[2];
            if (!isfinite(sum)) status = AIM_ERR_RANGE;
        }
    }
    free(scratch);
    if (status == AIM_OK) *cap_flux_out = sum / AIM_MAXWELL_ENERGY_DIV;
    return status;
}

static int32_t aim_hehp_full_sphere_green_flux(
    const aim_wfn *wfn,
    const double center[3],
    double radius,
    int32_t lebedev_n,
    double *flux_out)
{
    if (!wfn || !center || !flux_out || !isfinite(radius) || radius <= 0.0 || wfn->n_xc_modes < 0)
        return AIM_ERR_ARG;
    double *dirs = NULL, *weights = NULL;
    int32_t n_dir = 0;
    int32_t status = aim_lebedev_sphere(lebedev_n, 1, &dirs, &weights, &n_dir);
    if (status != AIM_OK) return status;
    const size_t n_mode = 1u + (size_t)wfn->n_xc_modes;
    if (n_mode > SIZE_MAX / (4u * sizeof(double))) {
        free(dirs);
        free(weights);
        return AIM_ERR_RANGE;
    }
    double *scratch = (double *)calloc(4u * n_mode, sizeof(double));
    if (!scratch) {
        free(dirs);
        free(weights);
        return AIM_ERR_NOMEM;
    }
    double sum = 0.0;
    for (int32_t q = 0; q < n_dir && status == AIM_OK; ++q) {
        const double *n = &dirs[3 * (size_t)q];
        const double pt[3] = {center[0] + radius * n[0], center[1] + radius * n[1], center[2] + radius * n[2]};
        double flux[3] = {0.0, 0.0, 0.0};
        status = aim_eval_maxwell_green_flux_point(wfn, pt, scratch, flux);
        if (status == AIM_OK) {
            sum += weights[q] * radius * radius *
                (flux[0] * n[0] + flux[1] * n[1] + flux[2] * n[2]);
            if (!isfinite(sum)) status = AIM_ERR_RANGE;
        }
    }
    free(scratch);
    free(dirs);
    free(weights);
    if (status == AIM_OK) *flux_out = sum / AIM_MAXWELL_ENERGY_DIV;
    return status;
}

/* Numerical evaluation of the exact absolute polynomial/Gaussian envelope for the represented occupied-orbital table.
 * The inequalities in the comments are analytic; ordinary long-double exp/pow and their rounding are not a validated
 * interval implementation. The result is therefore deliberately named an estimate. */
static int32_t aim_hehp_tail_source_estimate(
    const aim_wfn *wfn,
    int32_t h_atom,
    double radius,
    aim_hehp_tail_estimate *out)
{
    if (!wfn || !out || h_atom < 0 || h_atom >= wfn->n_atoms || !isfinite(radius) || radius <= 0.0 ||
        wfn->n_atoms != 2 || wfn->n_no <= 0 || wfn->nao <= 0 || !wfn->atomic_Z || !wfn->atom_xyz ||
        !wfn->no_occ || !wfn->no_C || !wfn->terms || !wfn->ao_term_off || wfn->mo_C_im || wfn->n_edf != 0)
        return AIM_ERR_UNSUPPORTED;
    if (wfn->nuclear_zeta) {
        for (int32_t atom = 0; atom < wfn->n_atoms; ++atom)
            if (!isfinite(wfn->nuclear_zeta[atom]) || wfn->nuclear_zeta[atom] != 0.0)
                return AIM_ERR_UNSUPPORTED;
    }
    if (wfn->atomic_Z[h_atom] != 1.0 || wfn->atomic_Z[1 - h_atom] != 2.0) return AIM_ERR_UNSUPPORTED;
    if (wfn->center_role && (wfn->center_role[h_atom] != AIM_CENTER_NUCLEUS ||
                             wfn->center_role[1 - h_atom] != AIM_CENTER_NUCLEUS)) return AIM_ERR_UNSUPPORTED;
    if (!aim_all_finite(wfn->ext_efield, 3) || !aim_all_finite(wfn->ext_bfield, 3) ||
        wfn->ext_efield[0] != 0.0 || wfn->ext_efield[1] != 0.0 || wfn->ext_efield[2] != 0.0 ||
        wfn->ext_bfield[0] != 0.0 || wfn->ext_bfield[1] != 0.0 || wfn->ext_bfield[2] != 0.0)
        return AIM_ERR_UNSUPPORTED;
    const double *anchor = wfn->atom_xyz + 3u * (size_t)h_atom;

    double alpha = INFINITY;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        const double occ = wfn->no_occ[i];
        if (!isfinite(occ) || occ < 0.0) return AIM_ERR_ARG;
        if (occ == 0.0) continue;
        const double *coeff = wfn->no_C + (size_t)i * (size_t)wfn->nao;
        for (int32_t mu = 0; mu < wfn->nao; ++mu) {
            if (!isfinite(coeff[mu])) return AIM_ERR_RANGE;
            if (coeff[mu] == 0.0) continue;
            for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
                const aim_prim_term *term = &wfn->terms[it];
                if (!isfinite(term->alpha) || term->alpha <= 0.0 || !isfinite(term->weight)) return AIM_ERR_RANGE;
                const long double amplitude = (long double)coeff[mu] * (long double)term->weight;
                if (!isfinite(amplitude)) return AIM_ERR_RANGE;
                if (amplitude != 0.0L && term->alpha < alpha) alpha = term->alpha;
            }
        }
    }
    if (!isfinite(alpha) || fabs(alpha - 0.165) > 16.0 * DBL_EPSILON * 0.165) return AIM_ERR_UNSUPPORTED;

    size_t active_terms = 0;
    long double leading_sq = 0.0L, leading_abs_sq = 0.0L;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        const double occ = wfn->no_occ[i];
        if (occ == 0.0) continue;
        const double *coeff = wfn->no_C + (size_t)i * (size_t)wfn->nao;
        long double lead_i = 0.0L, lead_abs_i = 0.0L;
        for (int32_t mu = 0; mu < wfn->nao; ++mu) {
            if (coeff[mu] == 0.0) continue;
            for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
                const aim_prim_term *term = &wfn->terms[it];
                const long double c = (long double)coeff[mu] * (long double)term->weight;
                if (!isfinite(c)) return AIM_ERR_RANGE;
                if (c == 0.0L) continue;
                ++active_terms;
                if (term->alpha != alpha) continue;
                if (aim_hehp_distance(term->center, anchor) != 0.0 ||
                    term->exp_xyz[0] != 0 || term->exp_xyz[1] != 0 || term->exp_xyz[2] != 0)
                    return AIM_ERR_UNSUPPORTED;
                lead_i += c;
                lead_abs_i += fabsl(c);
            }
        }
        const long double occ_ld = (long double)occ;
        leading_sq += occ_ld * lead_i * lead_i;
        leading_abs_sq += occ_ld * lead_abs_i * lead_abs_i;
    }
    if (active_terms == 0u) return AIM_ERR_UNSUPPORTED;

    if (!(leading_sq > 0.0L) || !isfinite((double)leading_sq)) return AIM_ERR_UNSUPPORTED;
    const long double leading_norm = sqrtl(leading_sq);
    const long double coefficient_guard =
        256.0L * LDBL_EPSILON * (long double)(active_terms + 1u) * (1.0L + sqrtl(leading_abs_sq));
    if (!(leading_norm > coefficient_guard)) return AIM_ERR_PRECISION;

    long double remainder = 0.0L, derivative = 0.0L;
    const long double r = (long double)radius;
    const long double a0 = (long double)alpha;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        const double occ = wfn->no_occ[i];
        if (occ == 0.0) continue;
        const long double occ_root = sqrtl((long double)occ);
        const double *coeff = wfn->no_C + (size_t)i * (size_t)wfn->nao;
        for (int32_t mu = 0; mu < wfn->nao; ++mu) {
            if (coeff[mu] == 0.0) continue;
            for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
                const aim_prim_term *term = &wfn->terms[it];
                const long double c = occ_root * fabsl((long double)coeff[mu] * (long double)term->weight);
                if (c == 0.0L || term->alpha == alpha) continue;
                const long double aj = (long double)term->alpha;
                const long double delta = aj - a0;
                const long double dx = (long double)term->center[0] - (long double)anchor[0];
                const long double dy = (long double)term->center[1] - (long double)anchor[1];
                const long double dz = (long double)term->center[2] - (long double)anchor[2];
                const long double d = nextafterl(sqrtl(dx * dx + dy * dy + dz * dz), INFINITY);
                if (!(d < r)) return AIM_ERR_UNSUPPORTED;
                if (!(delta > 0.0L)) return AIM_ERR_UNSUPPORTED;
                if (term->exp_xyz[0] < 0 || term->exp_xyz[1] < 0 || term->exp_xyz[2] < 0)
                    return AIM_ERR_UNSUPPORTED;
                const int64_t degree_wide = (int64_t)term->exp_xyz[0] + (int64_t)term->exp_xyz[1] +
                    (int64_t)term->exp_xyz[2];
                if (degree_wide < 0 || degree_wide > AIM_MAX_LPAIR) return AIM_ERR_UNSUPPORTED;
                const int32_t degree = (int32_t)degree_wide;

                /* For s=|x-R_H| >= R, the exponent ratio is bounded by
                 *   exp[-(a_j-a_*) s^2 + 2 a_j d s - a_j d^2].
                 * The value and derivative polynomial envelopes decrease after the displayed logarithmic derivative
                 * is nonpositive. If that premise fails, enlarge R instead of treating the value at R as a tail bound. */
                const long double log_slope =
                    1.0L / r + (long double)degree / (r + d) - 2.0L * delta * r + 2.0L * aj * d;
                if (!(log_slope <= 0.0L)) return AIM_ERR_CONVERGE;
                const long double x = r + d;
                const long double exponent = -delta * r * r + 2.0L * aj * d * r - aj * d * d;
                const long double exp_value = expl(exponent);
                if (!isfinite(exp_value) || exp_value < 0.0L) return AIM_ERR_RANGE;
                /* Retain a positive upper estimate even when a tight Gaussian underflows. */
                const long double eg = fmaxl(exp_value, LDBL_MIN);
                const long double poly = powl(x, (long double)degree);
                const long double grad_poly = (long double)degree *
                    powl(x, (long double)(degree > 0 ? degree - 1 : 0));
                const long double exp_grad = 2.0L * (delta * r + aj * d);
                const long double value_term = c * poly * eg;
                const long double grad_term = c * (grad_poly + exp_grad * poly) * eg;
                if (!isfinite((double)value_term) || !isfinite((double)grad_term)) return AIM_ERR_RANGE;
                remainder += value_term;
                derivative += grad_term;
            }
        }
    }
    const long double summation_guard =
        1024.0L * LDBL_EPSILON * (long double)(active_terms + 1u) * (1.0L + remainder + derivative);
    remainder = nextafterl(remainder + summation_guard, INFINITY);
    derivative = nextafterl(derivative + summation_guard, INFINITY);
    if (!(remainder < leading_norm)) return AIM_ERR_PRECISION;

    /* rho = exp(-2 a_* s^2) ||a + R(s)||^2, hence
     * |grad log rho + 4 a_* (x-R_H)| <= 2 (A+r0) r1 / (A-r0)^2. */
    const long double log_gradient_error =
        2.0L * (leading_norm + remainder) * derivative /
        ((leading_norm - remainder) * (leading_norm - remainder));
    const long double radial_margin = 4.0L * a0 * r - log_gradient_error;
    if (!(radial_margin > 0.0L) || !isfinite((double)log_gradient_error)) return AIM_ERR_CONVERGE;
    const long double angular_speed = r * log_gradient_error / radial_margin;
    if (!isfinite((double)angular_speed)) return AIM_ERR_RANGE;

    const long double scale = 1.0L + 4096.0L * LDBL_EPSILON * (long double)(active_terms + 1u);
    out->alpha = alpha;
    out->leading_norm = aim_hehp_double_up(leading_norm);
    out->radius = radius;
    out->relative_remainder_estimate = aim_hehp_double_up(scale * remainder / leading_norm);
    out->log_gradient_remainder_estimate = aim_hehp_double_up(scale * log_gradient_error);
    out->radial_inward_margin_estimate = aim_hehp_double_down(radial_margin / scale);
    out->angular_speed_estimate = aim_hehp_double_up(scale * angular_speed);
    const double values[] = {
        out->alpha, out->leading_norm, out->radius, out->relative_remainder_estimate,
        out->log_gradient_remainder_estimate, out->radial_inward_margin_estimate, out->angular_speed_estimate
    };
    return aim_all_finite(values, sizeof(values) / sizeof(values[0])) ? AIM_OK : AIM_ERR_RANGE;
}

typedef struct aim_hehp_meridian_node {
    double t;
    double theta;
    double dtheta_dt;
} aim_hehp_meridian_node;

typedef struct aim_hehp_meridian {
    const aim_wfn *wfn;
    double origin[3];
    double axis[3];
    double transverse[3];
    double alpha;
    aim_hehp_meridian_node *node;
    size_t n_node;
    size_t cap_node;
    double max_step_error;
} aim_hehp_meridian;

typedef struct aim_hehp_inner_surface {
    double *radius;
    double *theta;
    size_t n;
    double r_bcp;
    double r_ball;
    double theta_rim;
    double rim_phi_rms;
} aim_hehp_inner_surface;

typedef struct aim_hehp_outer_quad {
    const aim_wfn *wfn;
    const aim_hehp_meridian *meridian;
    double *mode_scratch;
    double *ao_mode_scratch;
} aim_hehp_outer_quad;

typedef struct aim_hehp_inner_quad {
    const aim_wfn *wfn;
    const aim_hehp_inner_surface *surface;
    double origin[3];
    double axis[3];
    double transverse[3];
    double *ao_mode_scratch;
    int32_t radial_region;
} aim_hehp_inner_quad;

typedef struct aim_hehp_ledger_estimate {
    double source_inside[2];
    double source_outside[2];
    double electron_nuclear_endpoint[2];
    double nuclear_pair_half;
    double cap_flux[2];
    double ias_inside_flux;
    double ias_outside_flux;
    double field_outside[2];
    double field_ledger_outside[2];
    double field_ledger_full[2];
    double field_ledger_energy[2];
    double outside_identity_residual[2];
    double inner_quad_error;
    double outer_quad_error;
    double outer_flux_error;
    double outer_flux_tail_estimate;
    double outer_angle_tail_estimate;
    double outer_ode_max_step_error;
    size_t outer_steps;
    double min_scaled_radial;
    double zero_flux_residual;
    double ray_delta[2];
    double energy_delta[2];
} aim_hehp_ledger_estimate;

static long double aim_hehp_pow_int(long double value, int32_t power)
{
    long double result = 1.0L;
    for (int32_t i = 0; i < power; ++i) result *= value;
    return result;
}

/* Evaluate grad(log rho) after factoring out exp(-2 alpha r^2). The estimate
 * uses the represented primitive table and long-double arithmetic so the
 * diffuse tail remains visible after the ordinary density underflows. */
static int32_t aim_hehp_scaled_log_gradient(
    const aim_hehp_meridian *m,
    double r,
    double theta,
    double grad_out[3])
{
    if (!m || !m->wfn || !grad_out || !isfinite(r) || r <= 0.0 || !isfinite(theta)) return AIM_ERR_ARG;
    const aim_wfn *wfn = m->wfn;
    const double st = sin(theta), ct = cos(theta);
    long double u[3];
    for (int32_t k = 0; k < 3; ++k)
        u[k] = (long double)r * ((long double)st * (long double)m->transverse[k] +
                                 (long double)ct * (long double)m->axis[k]);

    long double density_scaled = 0.0L;
    long double psi_grad_sum[3] = {0.0L, 0.0L, 0.0L};
    const long double alpha0 = (long double)m->alpha;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        const double occupation = wfn->no_occ[i];
        if (occupation == 0.0) continue;
        if (!isfinite(occupation) || occupation < 0.0) return AIM_ERR_RANGE;
        const long double occ_root = sqrtl((long double)occupation);
        const double *coeff = wfn->no_C + (size_t)i * (size_t)wfn->nao;
        long double psi = 0.0L;
        long double dpsi[3] = {0.0L, 0.0L, 0.0L};
        for (int32_t mu = 0; mu < wfn->nao; ++mu) {
            if (coeff[mu] == 0.0) continue;
            for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
                const aim_prim_term *term = &wfn->terms[it];
                const long double aj = (long double)term->alpha;
                const long double delta = aj - alpha0;
                long double d[3], x[3], exponent = -delta * (long double)r * (long double)r;
                for (int32_t k = 0; k < 3; ++k) {
                    if (term->exp_xyz[k] < 0 || term->exp_xyz[k] > AIM_MAX_LPAIR) return AIM_ERR_UNSUPPORTED;
                    d[k] = (long double)term->center[k] - (long double)m->origin[k];
                    x[k] = u[k] - d[k];
                    exponent += 2.0L * aj * u[k] * d[k] - aj * d[k] * d[k];
                }
                const long double gaussian = expl(exponent);
                if (!isfinite(gaussian)) return AIM_ERR_RANGE;
                if (gaussian == 0.0L) continue;

                long double poly = 1.0L;
                for (int32_t k = 0; k < 3; ++k) poly *= aim_hehp_pow_int(x[k], term->exp_xyz[k]);
                const long double amplitude = occ_root * (long double)coeff[mu] * (long double)term->weight;
                const long double value = amplitude * poly * gaussian;
                if (!isfinite(value)) return AIM_ERR_RANGE;
                psi += value;
                for (int32_t axis = 0; axis < 3; ++axis) {
                    long double dpoly = 0.0L;
                    if (term->exp_xyz[axis] > 0) {
                        dpoly = (long double)term->exp_xyz[axis];
                        for (int32_t k = 0; k < 3; ++k)
                            dpoly *= aim_hehp_pow_int(x[k], term->exp_xyz[k] - (k == axis ? 1 : 0));
                    }
                    const long double dlog = -2.0L * delta * u[axis] + 2.0L * aj * d[axis];
                    dpsi[axis] += amplitude * gaussian * (dpoly + poly * dlog);
                }
            }
        }
        density_scaled += psi * psi;
        for (int32_t k = 0; k < 3; ++k) psi_grad_sum[k] += psi * dpsi[k];
    }
    if (!(density_scaled > 0.0L) || !isfinite(density_scaled)) return AIM_ERR_PRECISION;

    const long double two_over_rho = 2.0L / density_scaled;
    for (int32_t k = 0; k < 3; ++k) {
        const long double value = -4.0L * alpha0 * u[k] + two_over_rho * psi_grad_sum[k];
        if (!isfinite(value) || fabsl(value) > (long double)DBL_MAX) return AIM_ERR_RANGE;
        grad_out[k] = (double)value;
    }
    return AIM_OK;
}

static int32_t aim_hehp_meridian_rhs(const aim_hehp_meridian *m, double t, double theta, double *out)
{
    if (!m || !out || !isfinite(t) || !isfinite(theta) || t < 0.0) return AIM_ERR_ARG;
    if (t == 0.0) {
        *out = 0.0;
        return AIM_OK;
    }
    const double radius = 1.0 / t;
    if (!isfinite(radius) || radius <= 0.0) return AIM_ERR_RANGE;
    double grad[3];
    int32_t status = aim_hehp_scaled_log_gradient(m, radius, theta, grad);
    if (status != AIM_OK) return status;
    const double st = sin(theta), ct = cos(theta);
    double radial = 0.0, angular = 0.0;
    for (int32_t k = 0; k < 3; ++k) {
        const double n = st * m->transverse[k] + ct * m->axis[k];
        const double e_theta = ct * m->transverse[k] - st * m->axis[k];
        radial += grad[k] * n;
        angular += grad[k] * e_theta;
    }
    const double scaled_radial = -t * radial;
    if (!(radial < 0.0) || !(scaled_radial >= 2.0 * m->alpha) || !isfinite(scaled_radial))
        return AIM_ERR_CONVERGE;
    *out = -angular / (t * radial);
    return isfinite(*out) ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t aim_hehp_meridian_append(aim_hehp_meridian *m, double t, double theta, double dtheta_dt)
{
    if (!m || !isfinite(t) || !isfinite(theta) || !isfinite(dtheta_dt)) return AIM_ERR_ARG;
    if (m->n_node == m->cap_node) {
        const size_t next = m->cap_node == 0u ? 64u : 2u * m->cap_node;
        if (next < m->cap_node || next > SIZE_MAX / sizeof(*m->node)) return AIM_ERR_RANGE;
        aim_hehp_meridian_node *grown = (aim_hehp_meridian_node *)realloc(m->node, next * sizeof(*m->node));
        if (!grown) return AIM_ERR_NOMEM;
        m->node = grown;
        m->cap_node = next;
    }
    m->node[m->n_node++] = (aim_hehp_meridian_node){t, theta, dtheta_dt};
    return AIM_OK;
}

typedef struct aim_hehp_meridian_ode_context {
    const aim_hehp_meridian *meridian;
    double t_start;
    double t_stop;
} aim_hehp_meridian_ode_context;

static int32_t aim_hehp_meridian_progress_rhs(void *user, const double *y, double *dy_out,
                                               double *aux_scalar_out)
{
    const aim_hehp_meridian_ode_context *ctx = (const aim_hehp_meridian_ode_context *)user;
    if (!ctx || !ctx->meridian || !y || !dy_out || !isfinite(y[0]) || !isfinite(y[1]) ||
        y[0] < ctx->t_stop || y[0] > ctx->t_start || y[1] < 0.0 || y[1] > AIM_PI)
        return AIM_ERR_CONVERGE;
    double dtheta_dt = 0.0;
    int32_t status = aim_hehp_meridian_rhs(ctx->meridian, y[0], y[1], &dtheta_dt);
    if (status != AIM_OK) return status;
    /* Positive solver progress is s=t_start-t, so dt/ds=-1 and dtheta/ds=-dtheta/dt. */
    dy_out[0] = -1.0;
    dy_out[1] = -dtheta_dt;
    if (aux_scalar_out) *aux_scalar_out = dtheta_dt;
    return AIM_OK;
}

static int32_t aim_hehp_meridian_continue(
    aim_hehp_meridian *m,
    double t_start,
    double theta_start,
    double t_stop,
    double abs_tol,
    double rel_tol)
{
    /* The shared adaptive ODE engine supplies the embedded local estimate; this accepted path is not an interval
     * solution. Transversality and direction are checked separately at every stored node. */
    if (!m || !isfinite(t_start) || !isfinite(t_stop) || !(t_start > t_stop) || t_stop < 0.0 ||
        !isfinite(theta_start) || theta_start <= 0.0 || theta_start >= AIM_PI || abs_tol <= 0.0 || rel_tol <= 0.0)
        return AIM_ERR_ARG;
    aim_hehp_meridian_ode_context ode_ctx = {m, t_start, t_stop};
    double y[2] = {t_start, theta_start};
    double dtheta = 0.0;
    int32_t status = aim_hehp_meridian_rhs(m, y[0], y[1], &dtheta);
    if (status != AIM_OK) return status;
    double dy[2] = {-1.0, -dtheta};
    status = aim_hehp_meridian_append(m, y[0], y[1], dtheta);
    if (status != AIM_OK) return status;
    double h = fmin(0.01, 0.0625 * (t_start - t_stop));
    int32_t explicit_rejections = 0, rodas_steps_left = 0;
    size_t n_steps = 0u;
    while (y[0] > t_stop) {
        if (++n_steps > 100000u) return AIM_ERR_CONVERGE;
        const double t_before = y[0];
        const double theta_before = y[1];
        const double remaining = t_before - t_stop;
        const double h_min = fmin(1e-14 * fmax(1.0, t_start), 0.125 * remaining);
        double h_try = fmin(h, remaining);
        double error[2] = {0.0, 0.0};
        double accepted = 0.0;
        status = aim_oden_advance_step(2, aim_hehp_meridian_progress_rhs, NULL, &ode_ctx,
                                       abs_tol, rel_tol, h_min, remaining, 3, 2.0, 3,
                                       y, dy, &h_try, &explicit_rejections, &rodas_steps_left,
                                       error, &accepted, NULL);
        if (status != AIM_OK || !(accepted > 0.0) || accepted > remaining * (1.0 + 16.0 * DBL_EPSILON) ||
            !(y[0] < t_before) || !isfinite(error[1])) return status == AIM_OK ? AIM_ERR_CONVERGE : status;
        const double progressed = t_before - y[0];
        if (fabs(progressed - accepted) > 32.0 * DBL_EPSILON * fmax(1.0, t_before)) return AIM_ERR_CONVERGE;
        const double predicted_theta_step = -dtheta * accepted;
        const double observed_theta_step = y[1] - theta_before;
        const double direction_margin = 8.0 * error[1] + 32.0 * DBL_EPSILON * fmax(1.0, fabs(theta_before));
        if (fabs(predicted_theta_step) > direction_margin && predicted_theta_step * observed_theta_step <= 0.0)
            return AIM_ERR_CONVERGE;
        if (fabs(y[1] - theta_before) > 0.2 || y[1] < 0.0 || y[1] > AIM_PI) return AIM_ERR_CONVERGE;
        m->max_step_error = fmax(m->max_step_error, error[1]);
        if (y[0] <= t_stop || fabs(y[0] - t_stop) < 4.0 * DBL_EPSILON * fmax(1.0, t_stop)) y[0] = t_stop;
        status = aim_hehp_meridian_rhs(m, y[0], y[1], &dtheta);
        if (status != AIM_OK) return status;
        status = aim_hehp_meridian_append(m, y[0], y[1], dtheta);
        if (status != AIM_OK) return status;
        h = h_try;
    }
    return AIM_OK;
}

static int32_t aim_hehp_meridian_check(const aim_hehp_meridian *m, double *min_scaled_radial_out,
                                       double *max_zero_flux_residual_out)
{
    if (!m || m->n_node < 2u || !min_scaled_radial_out || !max_zero_flux_residual_out) return AIM_ERR_ARG;
    double min_scaled_radial = INFINITY, max_residual = 0.0;
    for (size_t i = 0; i < m->n_node; ++i) {
        if (i > 0u && !(m->node[i].t < m->node[i - 1u].t)) return AIM_ERR_CONVERGE;
        const double t = m->node[i].t, theta = m->node[i].theta;
        const double radius = 1.0 / t;
        double grad[3];
        int32_t status = aim_hehp_scaled_log_gradient(m, radius, theta, grad);
        if (status != AIM_OK) return status;
        const double st = sin(theta), ct = cos(theta);
        double radial = 0.0, angular = 0.0;
        for (int32_t k = 0; k < 3; ++k) {
            radial += grad[k] * (st * m->transverse[k] + ct * m->axis[k]);
            angular += grad[k] * (ct * m->transverse[k] - st * m->axis[k]);
        }
        const double inward = -t * radial;
        if (!(radial < 0.0) || !(inward >= 2.0 * m->alpha) || !isfinite(inward)) return AIM_ERR_CONVERGE;
        min_scaled_radial = fmin(min_scaled_radial, inward);
        const double tangent_residual = fabs(angular + t * m->node[i].dtheta_dt * radial) /
            fmax(1e-30, fabs(angular) + fabs(t * m->node[i].dtheta_dt * radial));
        if (!isfinite(tangent_residual)) return AIM_ERR_RANGE;
        max_residual = fmax(max_residual, tangent_residual);
    }
    *min_scaled_radial_out = min_scaled_radial;
    *max_zero_flux_residual_out = max_residual;
    return AIM_OK;
}

static int32_t aim_hehp_meridian_value(
    const aim_hehp_meridian *m,
    double t,
    double *theta_out,
    double *dtheta_out)
{
    if (!m || m->n_node < 2u || !theta_out || !dtheta_out || !isfinite(t) || t < 0.0) return AIM_ERR_ARG;
    if (t < m->node[m->n_node - 1u].t) {
        *theta_out = m->node[m->n_node - 1u].theta;
        *dtheta_out = 0.0;
        return AIM_OK;
    }
    size_t lo = 0u, hi = m->n_node - 1u;
    if (t >= m->node[0].t) {
        *theta_out = m->node[0].theta;
        *dtheta_out = m->node[0].dtheta_dt;
        return AIM_OK;
    }
    while (hi - lo > 1u) {
        const size_t mid = lo + (hi - lo) / 2u;
        if (t <= m->node[mid].t) lo = mid; else hi = mid;
    }
    const aim_hehp_meridian_node *a = &m->node[lo], *b = &m->node[hi];
    const double h = b->t - a->t;
    if (h == 0.0) return AIM_ERR_RANGE;
    const double s = (t - a->t) / h;
    const double s2 = s * s, s3 = s2 * s;
    const double h00 = 2.0 * s3 - 3.0 * s2 + 1.0;
    const double h10 = s3 - 2.0 * s2 + s;
    const double h01 = -2.0 * s3 + 3.0 * s2;
    const double h11 = s3 - s2;
    *theta_out = h00 * a->theta + h10 * h * a->dtheta_dt + h01 * b->theta + h11 * h * b->dtheta_dt;
    const double dh00 = (6.0 * s2 - 6.0 * s) / h;
    const double dh10 = 3.0 * s2 - 4.0 * s + 1.0;
    const double dh01 = (-6.0 * s2 + 6.0 * s) / h;
    const double dh11 = 3.0 * s2 - 2.0 * s;
    *dtheta_out = dh00 * a->theta + dh10 * a->dtheta_dt + dh01 * b->theta + dh11 * b->dtheta_dt;
    return isfinite(*theta_out) && isfinite(*dtheta_out) && *theta_out >= 0.0 && *theta_out <= AIM_PI
        ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t aim_hehp_surface_from_geom(
    const aim_ias_patch_geometry *geom,
    const double origin[3],
    const double axis[3],
    const double transverse[3],
    int32_t n_azimuth,
    aim_hehp_inner_surface *out)
{
    /* The private finite-sphere geometry retains quadrature rows, not its rim coefficients. Reconstruct the axial
     * rim by a three-row polynomial extrapolation; the 16/24-mode difference is an estimate, not a rim enclosure. */
    if (!geom || !origin || !axis || !transverse || !out || n_azimuth < 4 || geom->nq_tot <= 0 ||
        !geom->Pq_ias || geom->nq_tot % n_azimuth != 0 || !isfinite(geom->r0_bcp) ||
        !isfinite(geom->r_ball) || !(geom->r_ball > geom->r0_bcp)) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    const int32_t n_rows = geom->nq_tot / n_azimuth;
    if (n_rows < 3) return AIM_ERR_CONVERGE;
    const size_t n_alloc = (size_t)n_rows + 2u;
    if (n_alloc > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    out->radius = (double *)calloc(n_alloc, sizeof(double));
    out->theta = (double *)calloc(n_alloc, sizeof(double));
    if (!out->radius || !out->theta) {
        free(out->radius);
        free(out->theta);
        memset(out, 0, sizeof(*out));
        return AIM_ERR_NOMEM;
    }

    double *row_r = (double *)calloc((size_t)n_rows, sizeof(double));
    double *row_t = (double *)calloc((size_t)n_rows, sizeof(double));
    if (!row_r || !row_t) {
        free(row_r);
        free(row_t);
        free(out->radius);
        free(out->theta);
        memset(out, 0, sizeof(*out));
        return AIM_ERR_NOMEM;
    }
    int32_t status = AIM_OK;
    double endpoint_variance = 0.0;
    for (int32_t row = 0; row < n_rows && status == AIM_OK; ++row) {
        double r_sum = 0.0, theta_sum = 0.0;
        for (int32_t ip = 0; ip < n_azimuth; ++ip) {
            const double *pt = &geom->Pq_ias[3u * (size_t)(row * n_azimuth + ip)];
            double dr[3];
            for (int32_t k = 0; k < 3; ++k) dr[k] = pt[k] - origin[k];
            const double radius = hypot(hypot(dr[0], dr[1]), dr[2]);
            if (!isfinite(radius) || !(radius > 0.0)) { status = AIM_ERR_RANGE; break; }
            double axial = 0.0;
            for (int32_t k = 0; k < 3; ++k) axial += dr[k] * axis[k];
            const double cosine = fmax(-1.0, fmin(1.0, axial / radius));
            const double theta = acos(cosine);
            r_sum += radius;
            theta_sum += theta;
            if (row == n_rows - 1) endpoint_variance += theta * theta;
        }
        if (status == AIM_OK) {
            row_r[row] = r_sum / (double)n_azimuth;
            row_t[row] = theta_sum / (double)n_azimuth;
            if (!isfinite(row_r[row]) || !isfinite(row_t[row])) status = AIM_ERR_RANGE;
            if (row > 0 && !(row_r[row] > row_r[row - 1])) status = AIM_ERR_CONVERGE;
        }
    }
    if (status == AIM_OK) {
        const int32_t last = n_rows - 1;
        if (!(geom->r_ball >= row_r[last])) status = AIM_ERR_CONVERGE;
        else {
            long double theta_rim = 0.0L;
            for (int32_t a = last - 2; a <= last; ++a) {
                long double weight = 1.0L;
                for (int32_t b = last - 2; b <= last; ++b) {
                    if (a == b) continue;
                    const double denominator = row_r[a] - row_r[b];
                    if (denominator == 0.0) { status = AIM_ERR_CONVERGE; break; }
                    weight *= ((long double)geom->r_ball - (long double)row_r[b]) / (long double)denominator;
                }
                theta_rim += weight * (long double)row_t[a];
            }
            out->theta_rim = (double)theta_rim;
            out->rim_phi_rms = sqrt(fmax(0.0, endpoint_variance / (double)n_azimuth - row_t[last] * row_t[last]));
            if (!isfinite(out->theta_rim) || out->theta_rim <= 0.0 || out->theta_rim >= AIM_PI ||
                !isfinite(out->rim_phi_rms)) status = AIM_ERR_CONVERGE;
        }
    }
    if (status == AIM_OK) {
        out->radius[0] = geom->r0_bcp;
        out->theta[0] = 0.0;
        out->n = 1u;
        for (int32_t row = 0; row < n_rows; ++row) {
            if (row_r[row] <= geom->r0_bcp || row_r[row] >= geom->r_ball) continue;
            out->radius[out->n] = row_r[row];
            out->theta[out->n] = row_t[row];
            ++out->n;
        }
        out->radius[out->n] = geom->r_ball;
        out->theta[out->n] = out->theta_rim;
        ++out->n;
        out->r_bcp = geom->r0_bcp;
        out->r_ball = geom->r_ball;
    }
    free(row_r);
    free(row_t);
    if (status != AIM_OK) {
        free(out->radius);
        free(out->theta);
        memset(out, 0, sizeof(*out));
    }
    return status;
}

static void aim_hehp_inner_surface_free(aim_hehp_inner_surface *surface)
{
    if (!surface) return;
    free(surface->radius);
    free(surface->theta);
    memset(surface, 0, sizeof(*surface));
}

static int32_t aim_hehp_inner_theta(const aim_hehp_inner_surface *surface, double r, double *theta_out)
{
    if (!surface || !theta_out || !isfinite(r) || r < 0.0 || surface->n < 2u) return AIM_ERR_ARG;
    if (r <= surface->r_bcp) { *theta_out = 0.0; return AIM_OK; }
    if (r >= surface->r_ball) { *theta_out = surface->theta_rim; return AIM_OK; }
    size_t lo = 0u, hi = surface->n - 1u;
    while (hi - lo > 1u) {
        const size_t mid = lo + (hi - lo) / 2u;
        if (r >= surface->radius[mid]) lo = mid; else hi = mid;
    }
    const double dr = surface->radius[hi] - surface->radius[lo];
    if (!(dr > 0.0)) return AIM_ERR_RANGE;
    const double f = (r - surface->radius[lo]) / dr;
    *theta_out = surface->theta[lo] + f * (surface->theta[hi] - surface->theta[lo]);
    return isfinite(*theta_out) && *theta_out >= 0.0 && *theta_out <= AIM_PI ? AIM_OK : AIM_ERR_RANGE;
}

static void aim_hehp_point_from_mu(
    const double origin[3],
    const double axis[3],
    const double transverse[3],
    double r,
    double mu,
    double point[3])
{
    const double transverse_radius = sqrt(fmax(0.0, 1.0 - mu * mu));
    for (int32_t k = 0; k < 3; ++k)
        point[k] = origin[k] + r * (mu * axis[k] + transverse_radius * transverse[k]);
}

static int32_t aim_hehp_geometry_green_flux(
    const aim_wfn *wfn,
    const double *points,
    const double *normal_area,
    int32_t n_points,
    double *flux_out)
{
    if (!wfn || !points || !normal_area || n_points <= 0 || !flux_out || wfn->n_xc_modes < 0)
        return AIM_ERR_ARG;
    const size_t n_mode = 1u + (size_t)wfn->n_xc_modes;
    if (n_mode > SIZE_MAX / (4u * sizeof(double))) return AIM_ERR_RANGE;
    double *scratch = (double *)calloc(4u * n_mode, sizeof(double));
    if (!scratch) return AIM_ERR_NOMEM;
    double sum = 0.0;
    int32_t status = AIM_OK;
    for (int32_t q = 0; q < n_points && status == AIM_OK; ++q) {
        double flux[3] = {0.0, 0.0, 0.0};
        status = aim_eval_maxwell_green_flux_point(wfn, &points[3u * (size_t)q], scratch, flux);
        if (status == AIM_OK) {
            const double *normal = &normal_area[3u * (size_t)q];
            sum += flux[0] * normal[0] + flux[1] * normal[1] + flux[2] * normal[2];
            if (!isfinite(sum)) status = AIM_ERR_RANGE;
        }
    }
    free(scratch);
    if (status == AIM_OK) *flux_out = sum / AIM_MAXWELL_ENERGY_DIV;
    return status;
}

static int32_t aim_hehp_cap_geometry_check(
    const aim_ias_patch_geometry *geom,
    const double center[3],
    double *max_radius_error_out,
    double *min_outward_dot_out)
{
    if (!geom || !center || !max_radius_error_out || !min_outward_dot_out || geom->nq_cap <= 0 ||
        !geom->Pq_cap || !geom->Nq_cap || !isfinite(geom->r_ball) || geom->r_ball <= 0.0) return AIM_ERR_ARG;
    double max_radius_error = 0.0, min_outward_dot = INFINITY;
    for (int32_t q = 0; q < geom->nq_cap; ++q) {
        const double *p = &geom->Pq_cap[3u * (size_t)q];
        const double *n = &geom->Nq_cap[3u * (size_t)q];
        const double dx = p[0] - center[0], dy = p[1] - center[1], dz = p[2] - center[2];
        const double radius = hypot(hypot(dx, dy), dz);
        const double radial_dot = dx * n[0] + dy * n[1] + dz * n[2];
        if (!isfinite(radius) || !isfinite(radial_dot) || !(radial_dot > 0.0)) return AIM_ERR_CONVERGE;
        max_radius_error = fmax(max_radius_error, fabs(radius - geom->r_ball));
        min_outward_dot = fmin(min_outward_dot, radial_dot / geom->r_ball);
    }
    *max_radius_error_out = max_radius_error;
    *min_outward_dot_out = min_outward_dot;
    return max_radius_error <= 1e-10 * fmax(1.0, geom->r_ball) ? AIM_OK : AIM_ERR_CONVERGE;
}

static int32_t aim_hehp_ias_orientation_check(
    const aim_ias_patch_geometry *geom,
    const double center[3],
    const double axis[3],
    const double transverse[3],
    double *worst_shared_normal_residual_out)
{
    if (!geom || !center || !axis || !transverse || !worst_shared_normal_residual_out || geom->nq_tot <= 0 ||
        !geom->Pq_ias || !geom->Nq_ias) return AIM_ERR_ARG;
    double worst = 0.0;
    for (int32_t q = 0; q < geom->nq_tot; ++q) {
        const double *p = &geom->Pq_ias[3u * (size_t)q];
        const double *n_h = &geom->Nq_ias[3u * (size_t)q];
        double d[3];
        for (int32_t k = 0; k < 3; ++k) d[k] = p[k] - center[k];
        const double radius = hypot(hypot(d[0], d[1]), d[2]);
        if (!(radius > 0.0) || !isfinite(radius)) return AIM_ERR_RANGE;
        double axial = 0.0;
        for (int32_t k = 0; k < 3; ++k) axial += d[k] * axis[k];
        const double c = fmax(-1.0, fmin(1.0, axial / radius));
        const double s = sqrt(fmax(0.0, 1.0 - c * c));
        if (s < 1e-10) continue;
        /* One stored normal is the outward H orientation; the complementary He orientation is its negative. */
        double e_theta[3], nh_norm2 = 0.0, h_dot = 0.0, he_dot = 0.0, shared_sum2 = 0.0;
        for (int32_t k = 0; k < 3; ++k) {
            e_theta[k] = c * transverse[k] - s * axis[k];
            nh_norm2 += n_h[k] * n_h[k];
            const double n_he = -n_h[k];
            h_dot += n_h[k] * e_theta[k];
            he_dot += n_he * e_theta[k];
            shared_sum2 += (n_h[k] + n_he) * (n_h[k] + n_he);
        }
        if (!(nh_norm2 > 0.0)) return AIM_ERR_RANGE;
        const double norm = sqrt(nh_norm2);
        if (!(h_dot < 0.0) || !(he_dot > 0.0)) return AIM_ERR_CONVERGE;
        worst = fmax(worst, sqrt(shared_sum2) / norm);
    }
    *worst_shared_normal_residual_out = worst;
    return worst <= 64.0 * DBL_EPSILON ? AIM_OK : AIM_ERR_CONVERGE;
}

static int32_t aim_hehp_outer_ias_flux_value(double t, double *out, void *user)
{
    /* With x(t,phi)=R_H+t^-1 n(theta(t),phi), outward from the H side is
     * (x_r cross x_phi)=-r sin(theta)[e_theta+t theta'(t)n]. Integrating phi and dividing by 8 pi gives
     * -sin(theta)/4 * (F_theta/t^3 + F_r theta'/t^2), with F from the exact Green kernel evaluator. */
    const aim_hehp_meridian *m = (const aim_hehp_meridian *)user;
    if (!m || !m->wfn || !out || !isfinite(t) || t <= 0.0) return AIM_ERR_ARG;
    double theta = 0.0, theta_t = 0.0;
    int32_t status = aim_hehp_meridian_value(m, t, &theta, &theta_t);
    if (status != AIM_OK) return status;
    const double st = sin(theta), ct = cos(theta), r = 1.0 / t;
    if (!isfinite(r)) return AIM_ERR_RANGE;
    double point[3], radial[3], e_theta[3];
    for (int32_t k = 0; k < 3; ++k) {
        radial[k] = st * m->transverse[k] + ct * m->axis[k];
        e_theta[k] = ct * m->transverse[k] - st * m->axis[k];
        point[k] = m->origin[k] + r * radial[k];
    }
    if (m->wfn->n_xc_modes < 0) return AIM_ERR_RANGE;
    const size_t n_mode = 1u + (size_t)m->wfn->n_xc_modes;
    if (n_mode > SIZE_MAX / (4u * sizeof(double))) return AIM_ERR_RANGE;
    double *scratch = (double *)calloc(4u * n_mode, sizeof(double));
    if (!scratch) return AIM_ERR_NOMEM;
    double green[3] = {0.0, 0.0, 0.0};
    status = aim_eval_maxwell_green_flux_point(m->wfn, point, scratch, green);
    free(scratch);
    if (status != AIM_OK) return status;
    double fr = 0.0, ftheta = 0.0;
    for (int32_t k = 0; k < 3; ++k) {
        fr += green[k] * radial[k];
        ftheta += green[k] * e_theta[k];
    }
    const double value = -0.25 * st * (ftheta / (t * t * t) + fr * theta_t / (t * t));
    if (!isfinite(value)) return AIM_ERR_RANGE;
    *out = value;
    return AIM_OK;
}

static int32_t aim_hehp_outer_source_and_field(
    double t,
    double v,
    double *out,
    void *user)
{
    aim_hehp_outer_quad *q = (aim_hehp_outer_quad *)user;
    if (!q || !q->wfn || !q->meridian || !out || !isfinite(t) || t <= 0.0 || !isfinite(v) ||
        v < 0.0 || v > 1.0 || q->wfn->n_xc_modes < 0) return AIM_ERR_ARG;
    double theta = 0.0, theta_t = 0.0;
    int32_t status = aim_hehp_meridian_value(q->meridian, t, &theta, &theta_t);
    (void)theta_t;
    if (status != AIM_OK) return status;
    const double rim_mu = cos(theta);
    const double radius = 1.0 / t;
    if (!isfinite(radius)) return AIM_ERR_RANGE;
    /* Map each basin's own angular interval to the quadrature square. The moving IAS
     * is an integration endpoint, so the integrator never sees an ownership jump. */
    const double lo[2] = {rim_mu, -1.0};
    const double hi[2] = {1.0, rim_mu};
    for (int32_t atom = 0; atom < 2; ++atom) {
        const double width = hi[atom] - lo[atom];
        const double mu = lo[atom] + width * v;
        double point[3], phi = 0.0, field[3] = {0.0, 0.0, 0.0}, phi_e = 0.0, e_e[3] = {0.0};
        double u_bie = 0.0;
        aim_hehp_point_from_mu(q->meridian->origin, q->meridian->axis, q->meridian->transverse,
                               radius, mu, point);
        aim_eval_maxwell_point(q->wfn, point, atom, q->mode_scratch, &phi, field, &phi_e, e_e, &u_bie);
        if (!isfinite(u_bie)) return AIM_ERR_RANGE;
        double rho = 0.0, vne = 0.0, vh = 0.0, vxc = 0.0;
        aim_eval_wfn_bie_potentials_point(q->wfn, point, q->ao_mode_scratch, &rho, &vne, &vh, &vxc);
        const double source = 0.5 * vne + vh + vxc;
        const double jac = 2.0 * AIM_PI * width / (t * t * t * t);
        out[atom] = jac * u_bie;
        out[2 + atom] = jac * source;
    }
    if (!isfinite(out[0]) || !isfinite(out[1]) || !isfinite(out[2]) || !isfinite(out[3])) return AIM_ERR_RANGE;
    return AIM_OK;
}

static int32_t aim_hehp_inner_source(
    double u,
    double v,
    double *out,
    void *user)
{
    aim_hehp_inner_quad *q = (aim_hehp_inner_quad *)user;
    if (!q || !q->wfn || !q->surface || !out || !isfinite(u) || u < 0.0 || u > 1.0 ||
        !isfinite(v) || v < 0.0 || v > 1.0 || (q->radial_region != 0 && q->radial_region != 1))
        return AIM_ERR_ARG;
    double r = 0.0, dr_du = 0.0;
    if (q->radial_region == 0) {
        r = q->surface->r_bcp * u;
        dr_du = q->surface->r_bcp;
    } else {
        const double width = q->surface->r_ball - q->surface->r_bcp;
        r = q->surface->r_bcp + width * u * u;
        dr_du = 2.0 * width * u;
    }
    double theta = 0.0;
    int32_t status = aim_hehp_inner_theta(q->surface, r, &theta);
    if (status != AIM_OK) return status;
    const double rim_mu = cos(theta);
    const double lo[2] = {rim_mu, -1.0};
    const double hi[2] = {1.0, rim_mu};
    for (int32_t atom = 0; atom < 2; ++atom) {
        const double width = hi[atom] - lo[atom];
        out[atom] = 0.0;
        if (width == 0.0) continue;
        /* Concentrate He's quadrature near its polar nucleus. The transformed
         * angular measure cancels the integrable Coulomb pole at r = R_HeH. */
        const double mu = atom == 0 ? hi[atom] - width * v * v : lo[atom] + width * v;
        const double dmu = atom == 0 ? 2.0 * width * v : width;
        double point[3];
        aim_hehp_point_from_mu(q->origin, q->axis, q->transverse, r, mu, point);
        double rho = 0.0, vne = 0.0, vh = 0.0, vxc = 0.0;
        aim_eval_wfn_bie_potentials_point(q->wfn, point, q->ao_mode_scratch, &rho, &vne, &vh, &vxc);
        const double source = 0.5 * vne + vh + vxc;
        const double jac = 2.0 * AIM_PI * dmu * r * r * dr_du;
        out[atom] = jac * source;
    }
    return isfinite(out[0]) && isfinite(out[1]) ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t aim_hehp_inner_shell_quadrature(
    aim_ctx *ctx, aim_hehp_inner_quad *q, double separation, const aim_quad_1d_opts *opts,
    double integral[2], aim_quad_1d_report *report)
{
    /* The interpolated IAS has known radial knots. Split at each and at the He
     * nucleus, so no panel straddles a change of slope or a Coulomb pole. */
    const aim_hehp_inner_surface *surface = q->surface;
    const double width = surface->r_ball - surface->r_bcp;
    aim_quad_1d_opts interval_opts = *opts;
    interval_opts.abs_tol /= (double)surface->n;
    for (size_t i = 1u; i < surface->n; ++i) {
        const double a = surface->radius[i - 1u], b = surface->radius[i];
        const double mid = a < separation && separation < b ? separation : b;
        const double bounds[3] = {a, mid, b};
        const int32_t n_intervals = mid == b ? 1 : 2;
        for (int32_t interval = 0; interval < n_intervals; ++interval) {
            const double ua = sqrt((bounds[interval] - surface->r_bcp) / width);
            const double ub = sqrt((bounds[interval + 1] - surface->r_bcp) / width);
            double value[2] = {0.0, 0.0};
            aim_quad_1d_report interval_report = {0};
            const int32_t status = aim_quad_2d_vec(ctx, ua, ub, 0.0, 1.0, 2,
                aim_hehp_inner_source, q, &interval_opts, value, &interval_report);
            report->err_est += interval_report.err_est;
            report->n_panels += interval_report.n_panels;
            report->n_evals += interval_report.n_evals;
            report->unconverged |= interval_report.unconverged;
            if (status != AIM_OK || interval_report.unconverged)
                return status == AIM_OK ? AIM_ERR_CONVERGE : status;
            integral[0] += value[0];
            integral[1] += value[1];
        }
    }
    return AIM_OK;
}

static int32_t aim_hehp_compute_ledger(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_ias_patch_geometry *geom,
    const aim_hehp_inner_surface *surface,
    const aim_hehp_tail_estimate *tail,
    double full_sphere_flux,
    const aim_atom_result ray[2],
    double ode_abs_tol,
    double ode_rel_tol,
    aim_hehp_ledger_estimate *out)
{
    /* The source density below is the Green-identity allocation used by the existing point evaluator:
     * half of vne plus its already-half-pair vh and vxc. The two point endpoint terms are added once below. */
    if (!ctx || !wfn || !geom || !surface || !tail || !ray || !out ||
        !isfinite(full_sphere_flux) || !(surface->r_ball > 0.0) || ode_abs_tol <= 0.0 || ode_rel_tol <= 0.0 ||
        wfn->n_xc_modes < 0 || wfn->nao <= 0) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    aim_hehp_meridian meridian = {0};
    meridian.wfn = wfn;
    meridian.alpha = tail->alpha;
    const double *h = wfn->atom_xyz + 3u;
    const double *he = wfn->atom_xyz;
    for (int32_t k = 0; k < 3; ++k) meridian.origin[k] = h[k];
    double separation[3] = {he[0] - h[0], he[1] - h[1], he[2] - h[2]};
    const double sep = hypot(hypot(separation[0], separation[1]), separation[2]);
    if (!(sep > 0.0) || !isfinite(sep)) return AIM_ERR_RANGE;
    for (int32_t k = 0; k < 3; ++k) meridian.axis[k] = separation[k] / sep;
    double reference[3] = {1.0, 0.0, 0.0};
    if (fabs(meridian.axis[0]) > 0.8) { reference[0] = 0.0; reference[1] = 1.0; }
    const double projection = reference[0] * meridian.axis[0] + reference[1] * meridian.axis[1] + reference[2] * meridian.axis[2];
    for (int32_t k = 0; k < 3; ++k) meridian.transverse[k] = reference[k] - projection * meridian.axis[k];
    const double trans_norm = hypot(hypot(meridian.transverse[0], meridian.transverse[1]), meridian.transverse[2]);
    if (!(trans_norm > 0.0)) return AIM_ERR_RANGE;
    for (int32_t k = 0; k < 3; ++k) meridian.transverse[k] /= trans_norm;

    const double t_start = 1.0 / surface->r_ball;
    const double t_stop = 1e-5;
    int32_t status = aim_hehp_meridian_continue(&meridian, t_start, surface->theta_rim, t_stop,
                                               ode_abs_tol, ode_rel_tol);
    if (status != AIM_OK) { fprintf(stderr, "HeH+ meridian continuation status=%d stored=%zu\n", (int)status, meridian.n_node); free(meridian.node); return status; }
    status = aim_hehp_meridian_check(&meridian, &out->min_scaled_radial, &out->zero_flux_residual);
    if (status != AIM_OK) { fprintf(stderr, "HeH+ meridian check status=%d stored=%zu\n", (int)status, meridian.n_node); free(meridian.node); return status; }
    out->outer_angle_tail_estimate = t_stop * tail->angular_speed_estimate;
    if (!isfinite(out->outer_angle_tail_estimate) || out->outer_angle_tail_estimate > 1e-4) {
        free(meridian.node);
        return AIM_ERR_CONVERGE;
    }

    const size_t n_mode = 1u + (size_t)wfn->n_xc_modes;
    if (n_mode > SIZE_MAX / (4u * sizeof(double)) ||
        (size_t)wfn->nao > SIZE_MAX / sizeof(double) - n_mode) {
        free(meridian.node);
        return AIM_ERR_RANGE;
    }
    double *mode_scratch = (double *)calloc(4u * n_mode, sizeof(double));
    double *ao_mode_scratch = (double *)calloc((size_t)wfn->nao + n_mode, sizeof(double));
    if (!mode_scratch || !ao_mode_scratch) {
        free(mode_scratch);
        free(ao_mode_scratch);
        free(meridian.node);
        return AIM_ERR_NOMEM;
    }

    aim_hehp_outer_quad oq = {wfn, &meridian, mode_scratch, ao_mode_scratch};
    aim_hehp_inner_quad iq = {wfn, surface, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0},
                              {0.0, 0.0, 0.0}, ao_mode_scratch, 0};
    for (int32_t k = 0; k < 3; ++k) {
        iq.origin[k] = meridian.origin[k];
        iq.axis[k] = meridian.axis[k];
        iq.transverse[k] = meridian.transverse[k];
    }
    const aim_quad_1d_opts outer_opts = {2e-8, 2e-8, 2048, 24, 0, 0, NULL};
    const aim_quad_1d_opts inner_opts = {2e-9, 2e-8, 2048, 24, 0, 0, NULL};
    double outer[4] = {0.0, 0.0, 0.0, 0.0};
    aim_quad_1d_report outer_rep = {0};
    status = aim_quad_2d_vec(ctx, 0.0, t_start, 0.0, 1.0, 4, aim_hehp_outer_source_and_field,
                             &oq, &outer_opts, outer, &outer_rep);
    if (status == AIM_OK && outer_rep.unconverged) status = AIM_ERR_CONVERGE;
    if (status != AIM_OK) { fprintf(stderr, "HeH+ outer volume quadrature status=%d err=%g panels=%d evals=%d\n", (int)status, outer_rep.err_est, (int)outer_rep.n_panels, (int)outer_rep.n_evals); goto cleanup; }
    out->field_outside[0] = outer[0];
    out->field_outside[1] = outer[1];
    out->source_outside[0] = outer[2];
    out->source_outside[1] = outer[3];
    out->outer_quad_error = outer_rep.err_est;

    aim_quad_1d_report flux_rep = {0};
    double flux_integral = 0.0;
    status = aim_quad_1d_vec(ctx, t_stop, t_start, 1, aim_hehp_outer_ias_flux_value,
                             &meridian, &outer_opts, &flux_integral, &flux_rep);
    if (status == AIM_OK && flux_rep.unconverged) status = AIM_ERR_CONVERGE;
    if (status != AIM_OK) { fprintf(stderr, "HeH+ outer flux quadrature status=%d err=%g\n", (int)status, flux_rep.err_est); goto cleanup; }
    double q1 = 0.0, q2 = 0.0, q3 = 0.0;
    status = aim_hehp_outer_ias_flux_value(t_stop, &q1, &meridian);
    if (status == AIM_OK) status = aim_hehp_outer_ias_flux_value(0.5 * t_stop, &q2, &meridian);
    if (status == AIM_OK) status = aim_hehp_outer_ias_flux_value(0.25 * t_stop, &q3, &meridian);
    if (status != AIM_OK) goto cleanup;
    const double c1 = q1 / t_stop, c2 = q2 / (0.5 * t_stop), c3 = q3 / (0.25 * t_stop);
    const double tail_flux = 0.5 * c1 * t_stop * t_stop;
    const double tail_flux_error = 0.5 * t_stop * t_stop * fmax(fabs(c1 - c2), fabs(c2 - c3));
    if (!isfinite(tail_flux) || !isfinite(tail_flux_error) || tail_flux_error > 1e-4) {
        status = AIM_ERR_CONVERGE;
        goto cleanup;
    }
    out->ias_outside_flux = flux_integral + tail_flux;
    out->outer_flux_tail_estimate = tail_flux;
    out->outer_flux_error = flux_rep.err_est + tail_flux_error;
    out->outer_ode_max_step_error = meridian.max_step_error;
    out->outer_steps = meridian.n_node - 1u;

    double inside[2] = {0.0, 0.0};
    double inside_ball[2] = {0.0, 0.0}, inside_shell[2] = {0.0, 0.0};
    aim_quad_1d_report inside_ball_rep = {0}, inside_shell_rep = {0};
    iq.radial_region = 0;
    status = aim_quad_2d_vec(ctx, 0.0, 1.0, 0.0, 1.0, 2, aim_hehp_inner_source,
                             &iq, &inner_opts, inside_ball, &inside_ball_rep);
    if (status == AIM_OK) {
        iq.radial_region = 1;
        status = aim_hehp_inner_shell_quadrature(ctx, &iq, sep, &inner_opts, inside_shell, &inside_shell_rep);
    }
    if (status == AIM_OK && (inside_ball_rep.unconverged || inside_shell_rep.unconverged)) status = AIM_ERR_CONVERGE;
    if (status != AIM_OK) { fprintf(stderr, "HeH+ inner quadrature status=%d err=%g/%g\n", (int)status, inside_ball_rep.err_est, inside_shell_rep.err_est); goto cleanup; }
    for (int32_t atom = 0; atom < 2; ++atom) inside[atom] = inside_ball[atom] + inside_shell[atom];
    out->source_inside[0] = inside[0];
    out->source_inside[1] = inside[1];
    out->inner_quad_error = inside_ball_rep.err_est + inside_shell_rep.err_est;

    status = aim_hehp_geometry_green_flux(wfn, geom->Pq_ias, geom->Nq_ias, geom->nq_tot,
                                          &out->ias_inside_flux);
    if (status != AIM_OK) goto cleanup;
    status = aim_hehp_cap_green_flux(wfn, geom, &out->cap_flux[1]);
    if (status != AIM_OK) goto cleanup;
    out->cap_flux[0] = full_sphere_flux - out->cap_flux[1];

    double nuclear_pair = wfn->atomic_Z[0] * wfn->atomic_Z[1] / sep;
    double electron_potential[2] = {0.0, 0.0};
    for (int32_t atom = 0; atom < 2 && status == AIM_OK; ++atom) {
        double phi_tot = 0.0, field[3] = {0.0, 0.0, 0.0}, phi_e = 0.0, e_e[3] = {0.0};
        aim_eval_maxwell_point(wfn, &wfn->atom_xyz[3u * (size_t)atom], atom,
                               mode_scratch, &phi_tot, field, &phi_e, e_e, NULL);
        if (!isfinite(phi_e)) status = AIM_ERR_RANGE;
        electron_potential[atom] = phi_e;
    }
    if (status != AIM_OK) goto cleanup;
    const double common_nn_half = 0.5 * nuclear_pair;
    out->nuclear_pair_half = common_nn_half;
    for (int32_t atom = 0; atom < 2; ++atom) {
        const double sign = atom == 1 ? 1.0 : -1.0;
        const double k_ias = sign * (out->ias_inside_flux + out->ias_outside_flux);
        out->field_ledger_outside[atom] = out->cap_flux[atom] - sign * out->ias_outside_flux;
        out->electron_nuclear_endpoint[atom] = 0.5 * wfn->atomic_Z[atom] * electron_potential[atom];
        const double source_total = out->source_inside[atom] + out->source_outside[atom] +
            out->electron_nuclear_endpoint[atom] + common_nn_half;
        out->field_ledger_full[atom] = source_total - k_ias;
        out->field_ledger_energy[atom] = ray[atom].G + out->field_ledger_full[atom];
        out->ray_delta[atom] = out->field_ledger_full[atom] - ray[atom].V_BIE;
        out->energy_delta[atom] = out->field_ledger_energy[atom] - ray[atom].E_BIE;
        out->outside_identity_residual[atom] = out->field_outside[atom] - out->source_outside[atom] -
            out->field_ledger_outside[atom];
        if (!isfinite(out->field_ledger_full[atom]) || !isfinite(out->field_ledger_energy[atom]) ||
            !isfinite(out->ray_delta[atom]) || !isfinite(out->energy_delta[atom]) ||
            !isfinite(out->outside_identity_residual[atom])) status = AIM_ERR_RANGE;
    }
cleanup:
    free(mode_scratch);
    free(ao_mode_scratch);
    free(meridian.node);
    return status;
}

int main(void)
{
    if (aim_test_experimental_skipped("fixture-specific asymptotic HeH+ tail diagnostic")) return aim_test_status(0);

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 1;
    const double z[2] = {2.0, 1.0};
    const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.4632};
    double scf_energy = 0.0;
    aim_wfn *wfn = aim_wfn_from_geometry(ctx, 2, z, xyz, 1, 1, &scf_energy);
    if (!wfn) {
        fprintf(stderr, "FAIL: HeH+ native scalar state construction failed\n");
        aim_ctx_destroy(ctx);
        return 1;
    }

    aim_sym_state *sym = NULL;
    const int32_t sym_status = aim_sym_state_build_wfn(ctx, wfn, &sym);
    if (sym_status == AIM_OK && sym) aim_sym_state_install(ctx, sym);
    if (sym_status != AIM_OK || !sym || sym->certificate_kind != AIM_SYM_CERT_ORBITAL ||
        sym->n_used != 16 || strcmp(sym->used.schoenflies, "Cinfv") != 0) {
        fprintf(stderr, "FAIL: HeH+ expected certified Cinfv (16 operations) before integration, got %s/%d status=%d\n",
                sym ? sym->used.schoenflies : "none", sym ? (int)sym->n_used : 0, (int)sym_status);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }
    printf("HeH+ auto symmetry %s, %d operations\n", sym->used.schoenflies, (int)sym->n_used);

    aim_hehp_tail_estimate tail;
    /* The finite IAS cap stays at 4.6 bohr. The compactified meridian is continued numerically
     * from there through the transition region before using the asymptotic envelope at 8 bohr. */
    int32_t tail_status = aim_hehp_tail_source_estimate(wfn, 1, 8.0, &tail);
    if (tail_status != AIM_OK) {
        fprintf(stderr, "FAIL: HeH+ dominant-Gaussian density estimate status=%d\n", (int)tail_status);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }
    printf("HeH+ density tail estimates (ordinary long-double libm, not a directed interval): "
           "alpha*=%.17g  origin=H  R=%.6g  lead=%.9g  rel_remainder=%.3e  "
           "|delta grad ln rho|=%.3e  inward_margin=%.3e  |dn/dt|=%.3e\n",
           tail.alpha, tail.radius, tail.leading_norm, tail.relative_remainder_estimate,
           tail.log_gradient_remainder_estimate, tail.radial_inward_margin_estimate,
           tail.angular_speed_estimate);

    aim_density_source density_source = {0};
    density_source.eval = aim_hehp_density_eval;
    density_source.user = wfn;
    density_source.n_scratch = (aim_int)(10 * wfn->nao);
    density_source.n_centers = wfn->n_atoms;
    density_source.center_xyz = wfn->atom_xyz;
    aim_ias_patch_geometry geom16 = {0}, geom24 = {0};
    int32_t ias_status = aim_ias_solve_patch_source(ctx, &density_source, 1, 0, 4.6, 16, 2, &geom16);
    if (ias_status == AIM_OK)
        ias_status = aim_ias_solve_patch_source(ctx, &density_source, 1, 0, 4.6, 24, 2, &geom24);
    if (ias_status != AIM_OK) {
        fprintf(stderr, "FAIL: HeH+ finite-sphere IAS geometry status=%d\n", (int)ias_status);
        aim_ias_patch_geometry_free(&geom16);
        aim_ias_patch_geometry_free(&geom24);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }
    if (fabs(geom16.r_ball - geom24.r_ball) > 1e-12 * fmax(1.0, geom24.r_ball)) {
        fprintf(stderr, "FAIL: HeH+ common IAS sphere radii differ (%.17g, %.17g)\n",
                geom16.r_ball, geom24.r_ball);
        aim_ias_patch_geometry_free(&geom16);
        aim_ias_patch_geometry_free(&geom24);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }
    const double common_radius = geom24.r_ball;
    double k_cap16 = 0.0, k_cap24 = 0.0, k_full_low = 0.0, k_full = 0.0;
    double sphere_error16 = 0.0, sphere_error24 = 0.0, cap_out16 = 0.0, cap_out24 = 0.0;
    ias_status = aim_hehp_cap_green_flux(wfn, &geom16, &k_cap16);
    if (ias_status == AIM_OK) ias_status = aim_hehp_cap_green_flux(wfn, &geom24, &k_cap24);
    const double *sphere_center = wfn->atom_xyz + 3u; /* origin at the diffuse H Gaussian/nucleus */
    if (ias_status == AIM_OK)
        ias_status = aim_hehp_full_sphere_green_flux(wfn, sphere_center, common_radius, 3470, &k_full_low);
    if (ias_status == AIM_OK)
        ias_status = aim_hehp_full_sphere_green_flux(wfn, sphere_center, common_radius, 5810, &k_full);
    if (ias_status == AIM_OK)
        ias_status = aim_hehp_cap_geometry_check(&geom16, sphere_center, &sphere_error16, &cap_out16);
    if (ias_status == AIM_OK)
        ias_status = aim_hehp_cap_geometry_check(&geom24, sphere_center, &sphere_error24, &cap_out24);
    if (ias_status != AIM_OK) {
        fprintf(stderr, "FAIL: HeH+ finite-sphere Green cap status=%d\n", (int)ias_status);
        aim_ias_patch_geometry_free(&geom16);
        aim_ias_patch_geometry_free(&geom24);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }
    if (fabs(wfn->nelec - 2.0) > 1e-8) {
        fprintf(stderr, "FAIL: the asymmetric HeH+ control expects two electrons; got %.12g\n", wfn->nelec);
        aim_ias_patch_geometry_free(&geom16);
        aim_ias_patch_geometry_free(&geom24);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }

    aim_atom_result ray[2] = {{0}};
    aim_basin_report ray_report[2] = {{0}};
    int32_t n_unique = 0;
    double ray_sum[4] = {0.0, 0.0, 0.0, 0.0};
    const int32_t ray_status = aim_integrate_basins_sym_tol(
        ctx, wfn, 5e-5, 3e-4, 400000, 1, AIM_SYM_MAXIMAL, 1,
        ray, ray_report, &n_unique, NULL, ray_sum);
    if (ray_status != AIM_OK || !ray_report[0].converged || !ray_report[1].converged ||
        !isfinite(ray[0].E_BIE) || !isfinite(ray[1].E_BIE) || ray[0].host_basin != 0 ||
        ray[1].host_basin != 0 || n_unique != 2) {
        fprintf(stderr, "FAIL: HeH+ independent full-ray P2 status=%d convergence=%d/%d unique=%d hosts=%d/%d\n",
                (int)ray_status, (int)ray_report[0].converged, (int)ray_report[1].converged,
                (int)n_unique, (int)ray[0].host_basin, (int)ray[1].host_basin);
        aim_ias_patch_geometry_free(&geom16);
        aim_ias_patch_geometry_free(&geom24);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }

    const int64_t n_azimuth_wide = aim_ctx_param_i64_or(ctx, "ias.n_azimuth", 32);
    if (n_azimuth_wide < 4 || n_azimuth_wide > INT32_MAX) {
        fprintf(stderr, "FAIL: invalid HeH+ IAS azimuth rule count\n");
        aim_ias_patch_geometry_free(&geom16);
        aim_ias_patch_geometry_free(&geom24);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }
    const int32_t n_azimuth = (int32_t)n_azimuth_wide;
    const double h_to_he[3] = {xyz[0] - xyz[3], xyz[1] - xyz[4], xyz[2] - xyz[5]};
    const double hhe_norm = hypot(hypot(h_to_he[0], h_to_he[1]), h_to_he[2]);
    if (!(hhe_norm > 0.0) || !isfinite(hhe_norm)) {
        fprintf(stderr, "FAIL: invalid HeH+ molecular axis\n");
        aim_ias_patch_geometry_free(&geom16);
        aim_ias_patch_geometry_free(&geom24);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }
    double axis[3], reference[3] = {1.0, 0.0, 0.0}, transverse[3];
    for (int32_t k = 0; k < 3; ++k) axis[k] = h_to_he[k] / hhe_norm;
    if (fabs(axis[0]) > 0.8) { reference[0] = 0.0; reference[1] = 1.0; }
    const double ref_dot_axis = reference[0] * axis[0] + reference[1] * axis[1] + reference[2] * axis[2];
    for (int32_t k = 0; k < 3; ++k) transverse[k] = reference[k] - ref_dot_axis * axis[k];
    const double transverse_norm = hypot(hypot(transverse[0], transverse[1]), transverse[2]);
    if (!(transverse_norm > 0.0) || !isfinite(transverse_norm)) {
        fprintf(stderr, "FAIL: invalid HeH+ transverse axis\n");
        aim_ias_patch_geometry_free(&geom16);
        aim_ias_patch_geometry_free(&geom24);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }
    for (int32_t k = 0; k < 3; ++k) transverse[k] /= transverse_norm;
    aim_hehp_inner_surface surface16 = {0}, surface24 = {0};
    int32_t surface_status = aim_hehp_surface_from_geom(&geom16, wfn->atom_xyz + 3u, axis, transverse,
                                                        n_azimuth, &surface16);
    if (surface_status == AIM_OK)
        surface_status = aim_hehp_surface_from_geom(&geom24, wfn->atom_xyz + 3u, axis, transverse,
                                                    n_azimuth, &surface24);
    if (surface_status != AIM_OK || fabs(surface16.theta_rim - surface24.theta_rim) > 5e-3 ||
        surface16.rim_phi_rms > 5e-3 || surface24.rim_phi_rms > 5e-3) {
        fprintf(stderr, "FAIL: HeH+ axial rim extraction/refinement status=%d theta=%.8g/%.8g phi-rms=%.3e/%.3e\n",
                (int)surface_status, surface16.theta_rim, surface24.theta_rim,
                surface16.rim_phi_rms, surface24.rim_phi_rms);
        aim_hehp_inner_surface_free(&surface16);
        aim_hehp_inner_surface_free(&surface24);
        aim_ias_patch_geometry_free(&geom16);
        aim_ias_patch_geometry_free(&geom24);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }
    double shared_normal_residual = 0.0;
    surface_status = aim_hehp_ias_orientation_check(&geom24, sphere_center, axis, transverse,
                                                    &shared_normal_residual);
    if (surface_status != AIM_OK) {
        fprintf(stderr, "FAIL: HeH+ shared IAS normal orientation status=%d\n", (int)surface_status);
        aim_hehp_inner_surface_free(&surface16);
        aim_hehp_inner_surface_free(&surface24);
        aim_ias_patch_geometry_free(&geom16);
        aim_ias_patch_geometry_free(&geom24);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }

    aim_hehp_ledger_estimate ledger16 = {0}, ledger24 = {0}, ledger24_fine = {0};
    int32_t ledger_status = aim_hehp_compute_ledger(ctx, wfn, &geom16, &surface16, &tail, k_full,
                                                    ray, 1e-9, 1e-8, &ledger16);
    if (ledger_status == AIM_OK)
        ledger_status = aim_hehp_compute_ledger(ctx, wfn, &geom24, &surface24, &tail, k_full,
                                                ray, 1e-9, 1e-8, &ledger24);
    if (ledger_status == AIM_OK)
        ledger_status = aim_hehp_compute_ledger(ctx, wfn, &geom24, &surface24, &tail, k_full,
                                                ray, 1e-11, 1e-10, &ledger24_fine);
    if (ledger_status != AIM_OK) {
        fprintf(stderr, "FAIL: HeH+ compactified axial ledger status=%d\n", (int)ledger_status);
        aim_hehp_inner_surface_free(&surface16);
        aim_hehp_inner_surface_free(&surface24);
        aim_ias_patch_geometry_free(&geom16);
        aim_ias_patch_geometry_free(&geom24);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return 1;
    }

    printf("HeH+ axial meridian estimates: N=%.8g  theta_R(16/24)=%.9g/%.9g  phi_rms=%.3e/%.3e  "
           "steps(24,fine)=%zu/%zu  max_ode_err=%.3e  min(-t*g_r)=%.3e  zero_flux_res=%.3e  "
           "angle_tail_est=%.3e rad\n",
           wfn->nelec, surface16.theta_rim, surface24.theta_rim,
           surface16.rim_phi_rms, surface24.rim_phi_rms,
           ledger24.outer_steps, ledger24_fine.outer_steps, ledger24_fine.outer_ode_max_step_error,
           ledger24_fine.min_scaled_radial, ledger24_fine.zero_flux_residual,
           ledger24_fine.outer_angle_tail_estimate);
    printf("HeH+ finite common-sphere estimates: r=%.6g  Kcap(H)16/24=%.12g/%.12g  Kfull=%.12g  "
           "sphere_geom_err=%.3e/%.3e  sphere_flux_refine=%.3e  cap_normal_min=%.3e/%.3e  shared_normal_res=%.3e  "
           "rms_zero_flux=%.3e/%.3e  ray_reports=%d/%d  ray_V=(%.12g,%.12g)\n",
           geom24.r_ball, k_cap16, k_cap24, k_full,
           sphere_error16, sphere_error24, fabs(k_full - k_full_low), cap_out16, cap_out24, shared_normal_residual,
           geom16.rms_zero_flux_cos, geom24.rms_zero_flux_cos,
           (int)ray_report[0].converged, (int)ray_report[1].converged,
           ray[0].V_BIE, ray[1].V_BIE);

    int failed = 0;
    for (int32_t atom = 0; atom < 2; ++atom) {
        const double cap_delta = fabs(ledger16.cap_flux[atom] - ledger24.cap_flux[atom]);
        const double sphere_flux_delta = fabs(k_full - k_full_low);
        const double refine_delta = fabs(ledger16.field_ledger_full[atom] - ledger24.field_ledger_full[atom]);
        const double ode_delta = fabs(ledger24.field_ledger_full[atom] - ledger24_fine.field_ledger_full[atom]);
        const double ray_error = ray_report[atom].radial_error_E + ray_report[atom].angular_error_E;
        const double angle_tail_estimate = ledger24_fine.outer_angle_tail_estimate *
            (fabs(ledger24_fine.field_outside[atom]) + fabs(ledger24_fine.source_outside[atom]) + 1.0);
        const double exterior_budget = 5.0 * (ledger24_fine.outer_quad_error +
            ledger24_fine.outer_flux_error + angle_tail_estimate + cap_delta + sphere_flux_delta +
            refine_delta + ode_delta + 1e-7);
        const double budget = exterior_budget + 5.0 * (ledger24_fine.inner_quad_error + ray_error);
        const double outer_residual = ledger24_fine.outside_identity_residual[atom];
        printf("HeH+ %s ledger: source_in=%.12g source_out=%.12g B/2=%.12g NN/2=%.12g "
               "Kcap=%.12g Kias_in/out=%.12g/%.12g "
               "Vout=%.12g Vledger=%.12g Vray=%.12g dV=%.3e Eledger=%.12g Eray=%.12g "
               "outside_residual=%.3e exterior_budget=%.3e budget=%.3e errors(in/out/ray)=%.2e/%.2e/%.2e\n",
               atom == 1 ? "H" : "He", ledger24_fine.source_inside[atom], ledger24_fine.source_outside[atom],
               ledger24_fine.electron_nuclear_endpoint[atom], ledger24_fine.nuclear_pair_half,
               ledger24_fine.cap_flux[atom], atom == 1 ? ledger24_fine.ias_inside_flux : -ledger24_fine.ias_inside_flux,
               atom == 1 ? ledger24_fine.ias_outside_flux : -ledger24_fine.ias_outside_flux,
               ledger24_fine.field_outside[atom], ledger24_fine.field_ledger_full[atom], ray[atom].V_BIE,
               ledger24_fine.ray_delta[atom], ledger24_fine.field_ledger_energy[atom], ray[atom].E_BIE,
               outer_residual, exterior_budget, budget, ledger24_fine.inner_quad_error, ledger24_fine.outer_quad_error, ray_error);
        printf("HeH+ %s estimated errors: inner_quad=%.3e outer_quad=%.3e outer_flux_quad_tail=%.3e "
               "flux_tail_term=%.3e angle_tail=%.3e angle_effect=%.3e rim_delta=%.3e cap_delta=%.3e sphere_flux_refine=%.3e "
               "mode_refine=%.3e ode_refine=%.3e ray_radial=%.3e ray_angular=%.3e\n",
               atom == 1 ? "H" : "He", ledger24_fine.inner_quad_error, ledger24_fine.outer_quad_error,
               ledger24_fine.outer_flux_error, ledger24_fine.outer_flux_tail_estimate,
               ledger24_fine.outer_angle_tail_estimate, angle_tail_estimate,
               fabs(surface16.theta_rim - surface24.theta_rim),
               cap_delta, sphere_flux_delta, refine_delta, ode_delta, ray_report[atom].radial_error_E,
               ray_report[atom].angular_error_E);
        if (!isfinite(exterior_budget) || exterior_budget > 1e-4 || !isfinite(budget) || budget > 1e-3 ||
            !(ray_report[atom].radial_error_E >= 0.0) || !(ray_report[atom].angular_error_E >= 0.0) ||
            fabs(outer_residual) > exterior_budget || fabs(ledger24_fine.ray_delta[atom]) > budget ||
            fabs(ledger24_fine.energy_delta[atom]) > budget) failed = 1;
    }
    if (failed) {
        fprintf(stderr, "FAIL: HeH+ estimated finite/exterior ledgers did not close within their numerical refinement budget\n");
    } else {
        printf("HeH+ exterior Green ledger: numerical estimate closed against full-ray P2 and signed source ledger; "
               "continuous ownership and quadrature errors are refinement estimates, not interval certificates.\n");
    }
    aim_hehp_inner_surface_free(&surface16);
    aim_hehp_inner_surface_free(&surface24);
    aim_ias_patch_geometry_free(&geom16);
    aim_ias_patch_geometry_free(&geom24);
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    return failed ? 1 : 0;
}
