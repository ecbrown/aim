/*
 * aim_scalar_tail.c -- Private Scalar Maxwell Exterior Enclosure
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct aim_tail_channel {
    double q;
    double q_comp;
    double q_abs_sum;
    double q_error;
    double p[3];
    double p_comp[3];
    double p_abs_sum[3];
    double p_error[3];
    double a_remainder;
    double b_remainder;
    double exterior_mass;
    size_t moment_terms;
} aim_tail_channel;

typedef struct aim_tail_contractions {
    double c;
    double c_comp;
    double c_abs_sum;
    double c_error;
    double p[3];
    double p_comp[3];
    double p_abs_sum[3];
    double p_error[3];
    size_t pair_terms;
} aim_tail_contractions;

static int aim_tail_finite_nonnegative(double x)
{
    return isfinite(x) && x >= 0.0;
}

static double aim_tail_up(double x)
{
    return (x > 0.0 && isfinite(x)) ? nextafter(x, INFINITY) : x;
}

static int aim_tail_add_up(double a, double b, double *out)
{
    if (!aim_tail_finite_nonnegative(a) || !aim_tail_finite_nonnegative(b) || !out) return 0;
    double x = a + b;
    if (!isfinite(x)) return 0;
    if (x == 0.0 && (a > 0.0 || b > 0.0)) x = nextafter(0.0, 1.0);
    else x = aim_tail_up(x);
    *out = x;
    return 1;
}

static int aim_tail_mul_up(double a, double b, double *out)
{
    if (!aim_tail_finite_nonnegative(a) || !aim_tail_finite_nonnegative(b) || !out) return 0;
    if (a == 0.0 || b == 0.0) {
        *out = 0.0;
        return 1;
    }
    double x = a * b;
    if (!isfinite(x)) return 0;
    if (x == 0.0) x = nextafter(0.0, 1.0);
    else x = aim_tail_up(x);
    *out = x;
    return 1;
}

static int aim_tail_div_up(double a, double b, double *out)
{
    if (!aim_tail_finite_nonnegative(a) || !isfinite(b) || b <= 0.0 || !out) return 0;
    if (a == 0.0) {
        *out = 0.0;
        return 1;
    }
    double x = a / b;
    if (!isfinite(x)) return 0;
    if (x == 0.0) x = nextafter(0.0, 1.0);
    else x = aim_tail_up(x);
    *out = x;
    return 1;
}

static int aim_tail_kahan_add(double value, double *sum, double *comp)
{
    if (!isfinite(value) || !sum || !comp) return 0;
    const double y = value - *comp;
    const double next = *sum + y;
    if (!isfinite(next)) return 0;
    *comp = (next - *sum) - y;
    *sum = next;
    return isfinite(*comp);
}

static int aim_tail_add_moment(aim_tail_channel *channel, double q, const double p[3])
{
    if (!channel || !p || !isfinite(q) || !aim_all_finite(p, 3)) return 0;
    if (!aim_tail_kahan_add(q, &channel->q, &channel->q_comp)) return 0;
    if (!aim_tail_add_up(channel->q_abs_sum, fabs(q), &channel->q_abs_sum)) return 0;
    for (int axis = 0; axis < 3; ++axis) {
        if (!aim_tail_kahan_add(p[axis], &channel->p[axis], &channel->p_comp[axis]) ||
            !aim_tail_add_up(channel->p_abs_sum[axis], fabs(p[axis]), &channel->p_abs_sum[axis])) return 0;
    }
    if (channel->moment_terms == SIZE_MAX) return 0;
    ++channel->moment_terms;
    return 1;
}

static int aim_tail_rounding_bound(double abs_sum, size_t terms, double *out)
{
    if (!aim_tail_finite_nonnegative(abs_sum) || !out) return 0;
    if (abs_sum == 0.0) {
        *out = 0.0;
        return 1;
    }
    const double factor = 1e-12 * ((double)terms + 1.0);
    if (!isfinite(factor)) return 0;
    return aim_tail_mul_up(abs_sum, factor, out);
}

static double aim_tail_factorial(int n)
{
    double value = 1.0;
    for (int i = 2; i <= n; ++i) value *= (double)i;
    return value;
}

static double aim_tail_double_factorial_odd(int n)
{
    double value = 1.0;
    for (int i = n; i > 1; i -= 2) value *= (double)i;
    return value;
}

static int aim_tail_distance_upper(const double xyz[3], const double origin[3], double *out)
{
    if (!xyz || !origin || !out || !aim_all_finite(xyz, 3) || !aim_all_finite(origin, 3)) return 0;
    double norm = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        const double delta = xyz[axis] - origin[axis];
        double square = delta * delta;
        if (delta != 0.0 && square == 0.0) square = nextafter(0.0, 1.0);
        if (!isfinite(delta) || !isfinite(square) || !aim_tail_add_up(norm, square, &norm)) return 0;
    }
    double distance = sqrt(norm);
    if (!isfinite(distance)) return 0;
    distance *= 1.0 + 256.0 * DBL_EPSILON;
    if (!isfinite(distance)) return 0;
    *out = (distance == 0.0) ? 0.0 : aim_tail_up(distance);
    return 1;
}

static int aim_tail_derivative_constant(int m, double *out)
{
    if (m < 0 || m > AIM_MAX_LPAIR + 2 || !out) return 0;
    const double fm = aim_tail_factorial(m);
    double sum = 0.0;
    for (int j = 0; j <= m / 2; ++j) {
        const double denominator = ldexp(1.0, j) * aim_tail_factorial(j) * aim_tail_factorial(m - 2 * j);
        const double numerator = fm * aim_tail_double_factorial_odd(2 * m - 2 * j - 1);
        const double term = (numerator / denominator) * (1.0 + 1e-12);
        if (!isfinite(term) || term < 0.0 || !aim_tail_add_up(sum, term, &sum)) return 0;
    }
    *out = sum;
    return isfinite(sum);
}

/* Upper incomplete-gamma enclosure. For x below 2(s-1), use Γ(s,x) <= Γ(s). Above it,
 * integrate t=x+u and use (1+u/x)^(s-1) <= exp((s-1)u/x), giving
 * Γ(s,x) <= x^(s-1) exp(-x)/(1-(s-1)/x). The wide switch margin keeps the denominator >= 1/2.
 * A conservative libm margin is applied to log/exp results; this is not interval-libm certification. */
static int aim_tail_log_gamma_upper(double s, double x, double *log_upper)
{
    if (!isfinite(s) || s <= 1.0 || x < 0.0 || !log_upper) return 0;
    if (isinf(x)) {
        *log_upper = -INFINITY;
        return 1;
    }
    if (!isfinite(x)) return 0;
    const double log_full_raw = lgamma(s);
    if (!isfinite(log_full_raw)) return 0;
    const double full_margin = 1e-12 * (1.0 + fabs(log_full_raw));
    const double log_full_upper = aim_tail_up(log_full_raw + full_margin);
    const double threshold = 2.0 * (s - 1.0);
    if (x < threshold) {
        *log_upper = log_full_upper;
        return 1;
    }
    const double ratio = (s - 1.0) / x;
    if (!(ratio >= 0.0 && ratio <= 0.5)) return 0;
    const double log_x = log(x);
    const double log_denominator = log1p(-ratio);
    if (!isfinite(log_x) || !isfinite(log_denominator)) return 0;
    double value = (s - 1.0) * log_x - x - log_denominator;
    if (!isfinite(value)) return 0;
    value += 1e-12 * (1.0 + fabs((s - 1.0) * log_x) + fabs(x) + fabs(log_denominator));
    *log_upper = aim_tail_up(value);
    return isfinite(*log_upper) || *log_upper == -INFINITY;
}

static int aim_tail_exp_upper(double log_value, double *out)
{
    if (!out) return 0;
    if (log_value == -INFINITY) {
        *out = nextafter(0.0, 1.0);
        return 1;
    }
    if (!isfinite(log_value) || log_value > log(DBL_MAX)) return 0;
    const double value = exp(log_value + 1e-12 * (1.0 + fabs(log_value)));
    if (!isfinite(value)) return 0;
    *out = (value == 0.0) ? nextafter(0.0, 1.0) : aim_tail_up(value);
    return 1;
}

static int aim_tail_inverse_power(double g, int power, double *out)
{
    if (!isfinite(g) || g <= 0.0 || power < 0 || !out) return 0;
    double value = 1.0;
    for (int i = 0; i < power; ++i) {
        if (!aim_tail_div_up(value, g, &value)) return 0;
    }
    *out = value;
    return 1;
}

static int aim_tail_source_remainder(
    int k,
    double center_distance,
    double p,
    double radius_inv,
    double g,
    int field,
    double *out)
{
    if (k < 0 || p <= 0.0 || !isfinite(p) || !out) return 0;
    const int z = field ? 1 : 0;
    double d_m = 0.0;
    double factor = 0.0;
    if (k < 2) {
        const int l = 2 - k;
        double d_power = 1.0;
        for (int i = 0; i < l; ++i) {
            if (!aim_tail_mul_up(d_power, center_distance, &d_power)) return 0;
        }
        if (!aim_tail_div_up(d_power, aim_tail_factorial(l), &d_power) ||
            !aim_tail_derivative_constant(2 + z, &d_m)) return 0;
        double inv_g = 0.0;
        if (!aim_tail_inverse_power(g, 3 + z, &inv_g) ||
            !aim_tail_mul_up(d_power, d_m, &factor) ||
            !aim_tail_mul_up(factor, inv_g, &factor)) return 0;

        double radius_lower = radius_inv > 0.0 ? nextafter(1.0 / radius_inv, 0.0) : 0.0;
        double gap = radius_lower - center_distance;
        if (!(gap > 0.0) || !isfinite(gap)) return 0;
        gap = nextafter(gap, 0.0);
        double root_p = sqrt(p) * (1.0 - 1e-12);
        if (!isfinite(root_p)) return 0;
        double scaled = nextafter(root_p * gap, 0.0);
        double x = isfinite(scaled) ? nextafter(scaled * scaled, 0.0) : INFINITY;
        if (x < 0.0 || isnan(x)) return 0;
        const double s = (double)(k + z) + 0.5 + 0.5 * (double)l;
        double log_gamma = 0.0;
        if (!aim_tail_log_gamma_upper(s, x, &log_gamma)) return 0;
        const double base_s = (double)(k + z) + 0.5;
        const double log_base_raw = lgamma(base_s);
        if (!isfinite(log_base_raw)) return 0;
        const double base_margin = 1e-12 * (1.0 + fabs(log_base_raw));
        const double log_den = (log_base_raw - base_margin) +
                               (double)l * (log(g) + 0.5 * log(p) - 1e-12);
        if (!isfinite(log_den)) return 0;
        double h = 0.0;
        if (!aim_tail_exp_upper(log_gamma - log_den, &h)) return 0;
        if (!aim_tail_derivative_constant(k + z, &d_m) ||
            !aim_tail_inverse_power(g, k + z + 1, &inv_g)) return 0;
        double second = 0.0;
        if (!aim_tail_mul_up(d_m, inv_g, &second) || !aim_tail_mul_up(second, h, &second) ||
            !aim_tail_add_up(factor, second, &factor)) return 0;
    } else {
        if (!aim_tail_derivative_constant(k + z, &d_m) ||
            !aim_tail_inverse_power(g, k + z + 1, &factor)) return 0;
        if (!aim_tail_mul_up(factor, d_m, &factor)) return 0;
        for (int i = 0; i < k - 2; ++i) {
            if (!aim_tail_mul_up(factor, radius_inv, &factor)) return 0;
        }
    }
    *out = factor;
    return aim_tail_finite_nonnegative(factor);
}

static int aim_tail_add_point_remainder(aim_tail_channel *channel, double charge, double distance, double g)
{
    if (!channel || !isfinite(charge) || !isfinite(distance) || distance < 0.0 || !isfinite(g) || g <= 0.0)
        return 0;
    if (charge == 0.0) return 1;
    double d2 = 0.0, factor = 0.0, d_m = 0.0, inv_g = 0.0, term = 0.0;
    if (!aim_tail_mul_up(distance, distance, &d2) || !aim_tail_div_up(d2, 2.0, &d2)) return 0;
    if (!aim_tail_derivative_constant(2, &d_m) || !aim_tail_inverse_power(g, 3, &inv_g) ||
        !aim_tail_mul_up(d2, d_m, &factor) || !aim_tail_mul_up(factor, inv_g, &factor) ||
        !aim_tail_mul_up(fabs(charge), factor, &term) ||
        !aim_tail_add_up(channel->a_remainder, term, &channel->a_remainder)) return 0;
    if (!aim_tail_derivative_constant(3, &d_m) || !aim_tail_inverse_power(g, 4, &inv_g) ||
        !aim_tail_mul_up(d2, d_m, &factor) || !aim_tail_mul_up(factor, inv_g, &factor) ||
        !aim_tail_mul_up(fabs(charge), factor, &term) ||
        !aim_tail_add_up(channel->b_remainder, term, &channel->b_remainder)) return 0;
    return 1;
}

static void aim_tail_decode_tuv(int index, int *t_out, int *u_out, int *v_out)
{
    int degree = 0;
    while (degree < AIM_MAX_LPAIR + 2 &&
           index >= (degree + 1) * (degree + 2) * (degree + 3) / 6) ++degree;
    const int rem_index = index - degree * (degree + 1) * (degree + 2) / 6;
    int rem = 0;
    while (rem < degree && rem_index >= (rem + 1) * (rem + 2) / 2) ++rem;
    const int v = rem_index - rem * (rem + 1) / 2;
    *t_out = degree - rem;
    *u_out = rem - v;
    *v_out = v;
}

static int aim_tail_gaussian_mass_term(
    double coefficient,
    int t,
    int u,
    int v,
    double p,
    double x,
    double *out)
{
    if (!out || !isfinite(coefficient) || coefficient == 0.0 || p <= 0.0 || !isfinite(p)) return 0;
    const int k = t + u + v;
    const double log_p = log(p);
    if (!isfinite(log_p)) return 0;
    double total = 0.0;
    const int max_jt = t / 2, max_ju = u / 2, max_jv = v / 2;
    for (int jt = 0; jt <= max_jt; ++jt) {
        const int mt = t - 2 * jt;
        const double ct = aim_tail_factorial(t) /
                          (aim_tail_factorial(jt) * aim_tail_factorial(mt)) * ldexp(1.0, t - 2 * jt);
        for (int ju = 0; ju <= max_ju; ++ju) {
            const int mu = u - 2 * ju;
            const double cu = aim_tail_factorial(u) /
                              (aim_tail_factorial(ju) * aim_tail_factorial(mu)) * ldexp(1.0, u - 2 * ju);
            for (int jv = 0; jv <= max_jv; ++jv) {
                const int mv = v - 2 * jv;
                const double cv = aim_tail_factorial(v) /
                                  (aim_tail_factorial(jv) * aim_tail_factorial(mv)) * ldexp(1.0, v - 2 * jv);
                const int m = mt + mu + mv;
                const double s = 0.5 * (double)(m + 3);
                double log_gamma = 0.0;
                if (!aim_tail_log_gamma_upper(s, x, &log_gamma)) return 0;
                const double log_term = log(2.0 * AIM_PI) + log(fabs(coefficient)) + log(ct) + log(cu) + log(cv) +
                                         0.5 * (double)(k - 3) * log_p + log_gamma;
                double term = 0.0;
                if (log_term == -INFINITY) term = nextafter(0.0, 1.0);
                else if (!aim_tail_exp_upper(log_term, &term)) return 0;
                if (!aim_tail_add_up(total, term, &total)) return 0;
            }
        }
    }
    *out = total;
    return 1;
}

static int aim_tail_add_hermite_entry(
    aim_tail_channel *channel,
    double source_sign,
    double h,
    int t,
    int u,
    int v,
    const aim_hermite_ctr *center,
    const double origin[3],
    double distance,
    double radius_inv,
    double g)
{
    if (!channel || !center || !origin || !isfinite(h)) return 0;
    if (h == 0.0) return 1;
    const int k = t + u + v;
    const double scale = pow(AIM_PI / center->p, 1.5);
    const double scale_upper = aim_tail_up(scale * (1.0 + 1e-12));
    if (!isfinite(scale) || scale <= 0.0 || !isfinite(scale_upper)) return 0;
    const double signed_weight = source_sign * h * scale;
    if (!isfinite(signed_weight) || signed_weight == 0.0) return 0;
    double q = 0.0, pvec[3] = {0.0, 0.0, 0.0};
    const double relative[3] = {
        center->P[0] - origin[0], center->P[1] - origin[1], center->P[2] - origin[2]
    };
    if (!aim_all_finite(relative, 3)) return 0;
    if (k == 0) {
        q = signed_weight;
        for (int axis = 0; axis < 3; ++axis) {
            pvec[axis] = q * relative[axis];
            if (relative[axis] != 0.0 && pvec[axis] == 0.0) return 0;
        }
    } else if (k == 1) {
        /* The first center derivative has zero integral and a dipole independent of the center. */
        if (t == 1) pvec[0] = signed_weight;
        else if (u == 1) pvec[1] = signed_weight;
        else if (v == 1) pvec[2] = signed_weight;
    }
    if (k <= 1 && !aim_tail_add_moment(channel, q, pvec)) return 0;

    double potential_factor = 0.0, field_factor = 0.0;
    if (!aim_tail_source_remainder(k, distance, center->p, radius_inv, g, 0, &potential_factor) ||
        !aim_tail_source_remainder(k, distance, center->p, radius_inv, g, 1, &field_factor)) return 0;
    double term = 0.0;
    if (!aim_tail_mul_up(fabs(h), scale_upper, &term) ||
        !aim_tail_mul_up(term, potential_factor, &term) ||
        !aim_tail_add_up(channel->a_remainder, term, &channel->a_remainder)) return 0;
    term = 0.0;
    if (!aim_tail_mul_up(fabs(h), scale_upper, &term) ||
        !aim_tail_mul_up(term, field_factor, &term) ||
        !aim_tail_add_up(channel->b_remainder, term, &channel->b_remainder)) return 0;

    double mass = 0.0;
    const double radius_lower = nextafter(1.0 / radius_inv, 0.0);
    const double gap = nextafter(radius_lower - distance, 0.0);
    const double root_p = sqrt(center->p) * (1.0 - 1e-12);
    const double scaled = nextafter(root_p * gap, 0.0);
    const double x = isfinite(scaled) ? nextafter(scaled * scaled, 0.0) : INFINITY;
    if (!(gap > 0.0) || !isfinite(root_p) || x < 0.0 || isnan(x) ||
        !aim_tail_gaussian_mass_term(h, t, u, v, center->p, x, &mass) ||
        !aim_tail_add_up(channel->exterior_mass, mass, &channel->exterior_mass)) return 0;
    return 1;
}

static int aim_tail_weight(const aim_wfn *wfn, size_t i, size_t j, double *weight)
{
    if (!wfn || !weight) return 0;
    const size_t point_begin = 1u;
    const size_t point_end = point_begin + (size_t)wfn->n_atoms;
    const size_t mode_begin = point_end;
    const size_t mode_end = mode_begin + (size_t)wfn->n_xc_modes;
    double w = 0.0;
    if (i == j) {
        if (i == 0u) w = 1.0;
        else if (i < point_end) w = -1.0;
        else if (i < mode_end) w = wfn->xc_lambdas[i - mode_begin];
    } else if (i >= point_begin && i < point_end && j >= point_begin && j < point_end) {
        const int32_t ai = (int32_t)(i - point_begin), aj = (int32_t)(j - point_begin);
        if (aim_wfn_is_external_charge(wfn, ai) && aim_wfn_is_external_charge(wfn, aj)) w = -1.0;
    }
    *weight = w;
    return isfinite(w);
}

static int aim_tail_add_contraction_pair(
    const aim_tail_channel *channels,
    size_t i,
    size_t j,
    double weight,
    aim_tail_contractions *result)
{
    if (!channels || !result || !isfinite(weight)) return 0;
    if (weight == 0.0) return 1;
    const double qterm = weight * channels[i].q * channels[j].q;
    if (!aim_tail_kahan_add(qterm, &result->c, &result->c_comp)) return 0;
    double cabs = 0.0, err = 0.0;
    if (!aim_tail_mul_up(fabs(weight), fabs(channels[i].q), &cabs) ||
        !aim_tail_mul_up(cabs, fabs(channels[j].q), &cabs) ||
        !aim_tail_add_up(result->c_abs_sum, cabs, &result->c_abs_sum)) return 0;
    const double qi = fabs(channels[i].q), qj = fabs(channels[j].q);
    double error_term = 0.0;
    if (!aim_tail_mul_up(qi, channels[j].q_error, &err) ||
        !aim_tail_mul_up(channels[i].q_error, qj, &error_term) ||
        !aim_tail_add_up(err, error_term, &err) ||
        !aim_tail_mul_up(channels[i].q_error, channels[j].q_error, &error_term) ||
        !aim_tail_add_up(err, error_term, &err) ||
        !aim_tail_mul_up(err, fabs(weight), &err) ||
        !aim_tail_add_up(result->c_error, err, &result->c_error)) return 0;
    for (int axis = 0; axis < 3; ++axis) {
        const double term = weight * channels[i].q * channels[j].p[axis];
        if (!aim_tail_kahan_add(term, &result->p[axis], &result->p_comp[axis])) return 0;
        double pabs = 0.0, perr = 0.0;
        if (!aim_tail_mul_up(fabs(weight), qi, &pabs) ||
            !aim_tail_mul_up(pabs, fabs(channels[j].p[axis]), &pabs) ||
            !aim_tail_add_up(result->p_abs_sum[axis], pabs, &result->p_abs_sum[axis]) ||
            !aim_tail_mul_up(qi, channels[j].p_error[axis], &perr) ||
            !aim_tail_mul_up(channels[i].q_error, fabs(channels[j].p[axis]), &error_term) ||
            !aim_tail_add_up(perr, error_term, &perr) ||
            !aim_tail_mul_up(channels[i].q_error, channels[j].p_error[axis], &error_term) ||
            !aim_tail_add_up(perr, error_term, &perr) ||
            !aim_tail_mul_up(perr, fabs(weight), &perr) ||
            !aim_tail_add_up(result->p_error[axis], perr, &result->p_error[axis])) return 0;
    }
    if (result->pair_terms == SIZE_MAX) return 0;
    ++result->pair_terms;
    return 1;
}

static int aim_tail_pair_remainders(
    const aim_tail_channel *channels,
    size_t i,
    size_t j,
    double weight,
    double t,
    double *kf,
    double *kh)
{
    if (!channels || !kf || !kh) return 0;
    const double aw = fabs(weight);
    if (aw == 0.0) return 1;
    double pi = 0.0, pj = 0.0, qi = 0.0, qj = 0.0;
    double mi = 0.0, mj = 0.0, ni = 0.0, nj = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        double ci = 0.0, cj = 0.0;
        if (!aim_tail_add_up(fabs(channels[i].p[axis]), channels[i].p_error[axis], &ci) ||
            !aim_tail_add_up(fabs(channels[j].p[axis]), channels[j].p_error[axis], &cj) ||
            !aim_tail_add_up(pi, ci, &pi) || !aim_tail_add_up(pj, cj, &pj)) return 0;
    }
    if (!aim_tail_add_up(fabs(channels[i].q), channels[i].q_error, &qi) ||
        !aim_tail_add_up(fabs(channels[j].q), channels[j].q_error, &qj) ||
        !aim_tail_mul_up(t, pi, &mi) ||
        !aim_tail_add_up(qi, mi, &mi) || !aim_tail_mul_up(t, pj, &mj) ||
        !aim_tail_add_up(qj, mj, &mj)) return 0;
    double two_t = 0.0;
    if (!aim_tail_mul_up(2.0, t, &two_t) || !aim_tail_mul_up(two_t, pi, &ni) ||
        !aim_tail_add_up(qi, ni, &ni) || !aim_tail_mul_up(two_t, pj, &nj) ||
        !aim_tail_add_up(qj, nj, &nj)) return 0;

    double pprod = 0.0, term_f = 0.0, term_h = 0.0, tt = 0.0;
    if (!aim_tail_mul_up(pi, pj, &pprod) || !aim_tail_mul_up(2.0, pprod, &term_f) ||
        !aim_tail_mul_up(4.0, pprod, &term_h) || !aim_tail_mul_up(channels[i].a_remainder, nj, &tt) ||
        !aim_tail_add_up(term_f, tt, &term_f) ||
        !aim_tail_mul_up(mi, channels[j].b_remainder, &tt) || !aim_tail_add_up(term_f, tt, &term_f) ||
        !aim_tail_mul_up(t, t, &tt) || !aim_tail_mul_up(tt, channels[i].a_remainder, &tt) ||
        !aim_tail_mul_up(tt, channels[j].b_remainder, &tt) || !aim_tail_add_up(term_f, tt, &term_f) ||
        !aim_tail_mul_up(channels[i].b_remainder, nj, &tt) || !aim_tail_add_up(term_h, tt, &term_h) ||
        !aim_tail_mul_up(ni, channels[j].b_remainder, &tt) || !aim_tail_add_up(term_h, tt, &term_h) ||
        !aim_tail_mul_up(t, t, &tt) || !aim_tail_mul_up(tt, channels[i].b_remainder, &tt) ||
        !aim_tail_mul_up(tt, channels[j].b_remainder, &tt) || !aim_tail_add_up(term_h, tt, &term_h) ||
        !aim_tail_mul_up(term_f, aw, &term_f) || !aim_tail_mul_up(term_h, aw, &term_h) ||
        !aim_tail_add_up(*kf, term_f, kf) || !aim_tail_add_up(*kh, term_h, kh)) return 0;
    return 1;
}

static int aim_tail_add_source_pair(
    const aim_tail_channel *channels,
    size_t i,
    size_t j,
    double weight,
    double t,
    double t2,
    double *sum)
{
    if (!channels || !sum || !isfinite(weight)) return 0;
    if (weight == 0.0) return 1;
    double pbound = 0.0, qbound = 0.0, m = 0.0, potential = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        double component = 0.0;
        if (!aim_tail_add_up(fabs(channels[j].p[axis]), channels[j].p_error[axis], &component) ||
            !aim_tail_add_up(pbound, component, &pbound)) return 0;
    }
    if (!aim_tail_add_up(fabs(channels[j].q), channels[j].q_error, &qbound) ||
        !aim_tail_mul_up(t, pbound, &m) || !aim_tail_add_up(qbound, m, &m) ||
        !aim_tail_mul_up(t2, channels[j].a_remainder, &potential) ||
        !aim_tail_add_up(m, potential, &m) || !aim_tail_mul_up(t, m, &potential)) return 0;
    double term = 0.0;
    if (!aim_tail_mul_up(channels[i].exterior_mass, potential, &term) ||
        !aim_tail_mul_up(term, fabs(weight), &term) || !aim_tail_add_up(*sum, term, sum)) return 0;
    return 1;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_scalar_tail_enclose(
    const aim_wfn *wfn,
    const double origin[3],
    double radius,
    aim_scalar_tail_enclosure *out)
{
    if (!wfn || !origin || !out || !aim_all_finite(origin, 3) || !isfinite(radius) || radius <= 0.0 ||
        wfn->n_atoms < 0 || wfn->n_xc_modes < 0 || wfn->n_hcenters < 0) return AIM_ERR_ARG;
    if (wfn->wfx_is_spinor || wfn->pair_unavailable || wfn->herm_dirty) return AIM_ERR_UNSUPPORTED;
    if (wfn->n_edf != 0 || wfn->xc_herm_bytes_refused != 0 || wfn->xc_trunc_residual != 0.0)
        return AIM_ERR_UNSUPPORTED;
    if ((wfn->n_atoms > 0 && (!wfn->atomic_Z || !wfn->atom_xyz)) ||
        (wfn->n_hcenters > 0 && (!wfn->hcenters || !wfn->herm_coeffs)) ||
        (wfn->n_xc_modes > 0 && !wfn->xc_lambdas)) return AIM_ERR_ARG;
    if (wfn->n_hcenters == 0 &&
        ((wfn->nao > 0 && wfn->dm1_ao) || wfn->n_xc_modes > 0 || wfn->n_no > 0 || wfn->nelec != 0.0))
        return AIM_ERR_UNSUPPORTED;
    if (wfn->n_xc_modes > INT32_MAX - 1 - wfn->n_atoms) return AIM_ERR_RANGE;
    const size_t nchan = 1u + (size_t)wfn->n_atoms + (size_t)wfn->n_xc_modes;
    if (nchan > SIZE_MAX / sizeof(aim_tail_channel)) return AIM_ERR_RANGE;
    aim_tail_channel *channels = (aim_tail_channel *)calloc(nchan, sizeof(*channels));
    if (!channels) return AIM_ERR_NOMEM;

    int32_t status = AIM_OK;
    const double t = nextafter(1.0 / radius, INFINITY);
    if (!isfinite(t) || t <= 0.0) status = AIM_ERR_RANGE;
    double t2 = 0.0;
    if (status == AIM_OK && !aim_tail_mul_up(t, t, &t2)) status = AIM_ERR_RANGE;
    for (int32_t atom = 0; atom < wfn->n_atoms && status == AIM_OK; ++atom) {
        const double z = wfn->atomic_Z[atom];
        const double *xyz = wfn->atom_xyz + 3u * (size_t)atom;
        if (!isfinite(z) || !aim_all_finite(xyz, 3)) {
            status = AIM_ERR_ARG;
            break;
        }
        const double zeta = aim_wfn_nuclear_zeta(wfn, atom);
        if (!isfinite(zeta) || zeta < 0.0) {
            status = AIM_ERR_ARG;
            break;
        }
        if (zeta != 0.0) {
            status = AIM_ERR_UNSUPPORTED;
            break;
        }
        if (wfn->center_role && wfn->center_role[atom] > AIM_CENTER_EXTERNAL_CHARGE) {
            status = AIM_ERR_UNSUPPORTED;
            break;
        }
        if (wfn->center_role && wfn->center_role[atom] == AIM_CENTER_GHOST && z != 0.0) {
            status = AIM_ERR_UNSUPPORTED;
            break;
        }
        double distance = 0.0;
        if (!aim_tail_distance_upper(xyz, origin, &distance) || !(distance < radius)) {
            status = AIM_ERR_UNSUPPORTED;
            break;
        }
        const double ratio = nextafter(distance / radius, INFINITY);
        const double g = nextafter(1.0 - ratio, 0.0);
        if (!isfinite(g) || g <= 0.0 ||
            !aim_tail_add_point_remainder(&channels[0], z, distance, g) ||
            !aim_tail_add_point_remainder(&channels[1u + (size_t)atom], z, distance, g)) {
            status = AIM_ERR_RANGE;
            break;
        }
        const double relative[3] = {xyz[0] - origin[0], xyz[1] - origin[1], xyz[2] - origin[2]};
        double pvec[3] = {z * relative[0], z * relative[1], z * relative[2]};
        for (int axis = 0; axis < 3; ++axis) {
            if (z != 0.0 && relative[axis] != 0.0 && pvec[axis] == 0.0) status = AIM_ERR_RANGE;
        }
        if (status != AIM_OK) break;
        const double qtotal = z;
        if (!aim_all_finite(pvec, 3) || !aim_tail_add_moment(&channels[0], qtotal, pvec) ||
            !aim_tail_add_moment(&channels[1u + (size_t)atom], qtotal, pvec)) status = AIM_ERR_RANGE;
    }

    for (int32_t im = 0; im < wfn->n_xc_modes && status == AIM_OK; ++im) {
        if (!isfinite(wfn->xc_lambdas[im])) status = AIM_ERR_ARG;
    }

    for (int32_t ic = 0; ic < wfn->n_hcenters && status == AIM_OK; ++ic) {
        const aim_hermite_ctr *center = &wfn->hcenters[ic];
        if (!aim_all_finite(center->P, 3) || !isfinite(center->p) || center->p <= 0.0 ||
            center->L_max < 0 || center->L_max > AIM_MAX_LPAIR) {
            status = AIM_ERR_UNSUPPORTED;
            break;
        }
        const int32_t expected = ((center->L_max + 1) * (center->L_max + 2) * (center->L_max + 3)) / 6;
        if (center->n_tuv != expected || center->coeff_off < 0) {
            status = AIM_ERR_UNSUPPORTED;
            break;
        }
        const size_t n_tot = 1u + (size_t)wfn->n_xc_modes;
        if ((uint64_t)center->coeff_off > SIZE_MAX / sizeof(double) ||
            (size_t)center->n_tuv > (SIZE_MAX / sizeof(double) - (size_t)center->coeff_off) / n_tot) {
            status = AIM_ERR_RANGE;
            break;
        }
        double distance = 0.0;
        if (!aim_tail_distance_upper(center->P, origin, &distance) || !(distance < radius)) {
            status = AIM_ERR_UNSUPPORTED;
            break;
        }
        double ratio = nextafter(distance / radius, INFINITY);
        double g = nextafter(1.0 - ratio, 0.0);
        if (!isfinite(g) || g <= 0.0) {
            status = AIM_ERR_UNSUPPORTED;
            break;
        }
        const size_t coefficient_offset = (size_t)center->coeff_off;
        for (int32_t id = 0; id < center->n_tuv && status == AIM_OK; ++id) {
            int t_exp = 0, u_exp = 0, v_exp = 0;
            aim_tail_decode_tuv(id, &t_exp, &u_exp, &v_exp);
            const size_t k0 = coefficient_offset + (size_t)id * n_tot;
            const double *row = wfn->herm_coeffs + k0;
            if (!aim_all_finite(row, n_tot)) {
                status = AIM_ERR_ARG;
                break;
            }
            for (int32_t im = 0; im <= wfn->n_xc_modes; ++im) {
                const size_t channel_index = (im == 0) ? 0u :
                    1u + (size_t)wfn->n_atoms + (size_t)(im - 1);
                const double source_sign = (im == 0) ? -1.0 : 1.0;
                if (!aim_tail_add_hermite_entry(&channels[channel_index], source_sign, row[im],
                                                t_exp, u_exp, v_exp, center, origin, distance, t, g)) {
                    status = AIM_ERR_RANGE;
                    break;
                }
            }
        }
    }

    if (status == AIM_OK) {
        for (size_t i = 0; i < nchan; ++i) {
            if (!aim_tail_rounding_bound(channels[i].q_abs_sum, channels[i].moment_terms, &channels[i].q_error)) {
                status = AIM_ERR_RANGE;
                break;
            }
            for (int axis = 0; axis < 3; ++axis) {
                if (!aim_tail_rounding_bound(channels[i].p_abs_sum[axis], channels[i].moment_terms,
                                             &channels[i].p_error[axis])) {
                    status = AIM_ERR_RANGE;
                    break;
                }
            }
            if (status != AIM_OK) break;
        }
    }

    aim_tail_contractions contraction;
    memset(&contraction, 0, sizeof(contraction));
    double kf = 0.0, kh = 0.0;
    if (status == AIM_OK) {
        for (size_t i = 0; i < nchan && status == AIM_OK; ++i) {
            double weight = 0.0;
            if (!aim_tail_weight(wfn, i, i, &weight) ||
                !aim_tail_add_contraction_pair(channels, i, i, weight, &contraction) ||
                !aim_tail_pair_remainders(channels, i, i, weight, t, &kf, &kh)) status = AIM_ERR_RANGE;
        }
        for (int32_t a = 0; a < wfn->n_atoms && status == AIM_OK; ++a) {
            if (!aim_wfn_is_external_charge(wfn, a)) continue;
            for (int32_t b = a + 1; b < wfn->n_atoms && status == AIM_OK; ++b) {
                if (!aim_wfn_is_external_charge(wfn, b)) continue;
                const size_t i = 1u + (size_t)a, j = 1u + (size_t)b;
                if (!aim_tail_add_contraction_pair(channels, i, j, -1.0, &contraction) ||
                    !aim_tail_add_contraction_pair(channels, j, i, -1.0, &contraction) ||
                    !aim_tail_pair_remainders(channels, i, j, -1.0, t, &kf, &kh) ||
                    !aim_tail_pair_remainders(channels, j, i, -1.0, t, &kf, &kh)) status = AIM_ERR_RANGE;
            }
        }
    }

    aim_scalar_tail_enclosure candidate;
    memset(&candidate, 0, sizeof(candidate));
    if (status == AIM_OK) {
        double c_round = 0.0;
        if (!aim_tail_rounding_bound(contraction.c_abs_sum, contraction.pair_terms, &c_round) ||
            !aim_tail_add_up(contraction.c_error, c_round, &contraction.c_error)) status = AIM_ERR_RANGE;
        for (int axis = 0; axis < 3 && status == AIM_OK; ++axis) {
            double p_round = 0.0;
            if (!aim_tail_rounding_bound(contraction.p_abs_sum[axis], contraction.pair_terms, &p_round) ||
                !aim_tail_add_up(contraction.p_error[axis], p_round, &contraction.p_error[axis]))
                status = AIM_ERR_RANGE;
        }
        if (status == AIM_OK) {
            candidate.radius = radius;
            candidate.monopole = contraction.c;
            candidate.monopole_error_bound = contraction.c_error;
            double c_abs = 0.0, p_l1 = 0.0;
            if (!aim_tail_add_up(fabs(contraction.c), contraction.c_error, &c_abs)) status = AIM_ERR_RANGE;
            for (int axis = 0; axis < 3 && status == AIM_OK; ++axis) {
                candidate.dipole[axis] = contraction.p[axis];
                candidate.dipole_error_bound[axis] = contraction.p_error[axis];
                double component = 0.0;
                if (!aim_tail_add_up(fabs(contraction.p[axis]), contraction.p_error[axis], &component) ||
                    !aim_tail_add_up(p_l1, component, &p_l1)) status = AIM_ERR_RANGE;
            }
            double b = c_abs, tmp = 0.0, t3 = 0.0;
            if (status == AIM_OK && (!aim_tail_mul_up(t, p_l1, &tmp) || !aim_tail_mul_up(3.0, tmp, &tmp) ||
                                     !aim_tail_add_up(b, tmp, &b) ||
                                     !aim_tail_mul_up(t2, kf, &tmp) || !aim_tail_add_up(b, tmp, &b)))
                status = AIM_ERR_RANGE;
            if (status == AIM_OK && (!aim_tail_mul_up(t, t2, &t3) ||
                                     !aim_tail_mul_up(t3, kf, &tmp) ||
                                     !aim_tail_mul_up(0.5, tmp, &candidate.full_sphere_cap_remainder_bound) ||
                                     !isfinite(contraction.c))) status = AIM_ERR_RANGE;
            if (status == AIM_OK) {
                const double nominal_t = 1.0 / radius;
                candidate.full_sphere_cap_leading = 0.5 * nominal_t * contraction.c;
                double cerr_cap = 0.0, dt_cap = 0.0, round_cap = 0.0;
                if (!isfinite(candidate.full_sphere_cap_leading) ||
                    !aim_tail_mul_up(0.5 * nominal_t, contraction.c_error, &cerr_cap) ||
                    !aim_tail_mul_up(0.5 * (t - nominal_t), c_abs, &dt_cap) ||
                    !aim_tail_mul_up(fabs(candidate.full_sphere_cap_leading),
                                     1e-12, &round_cap) ||
                    !aim_tail_add_up(candidate.full_sphere_cap_remainder_bound, cerr_cap,
                                     &candidate.full_sphere_cap_remainder_bound) ||
                    !aim_tail_add_up(candidate.full_sphere_cap_remainder_bound, dt_cap,
                                     &candidate.full_sphere_cap_remainder_bound) ||
                    !aim_tail_add_up(candidate.full_sphere_cap_remainder_bound, round_cap,
                                     &candidate.full_sphere_cap_remainder_bound) ||
                    !aim_tail_mul_up(0.5 * t, b, &candidate.cap_abs_bound)) status = AIM_ERR_RANGE;
            }
            if (status == AIM_OK) {
                double volume = 0.0, term = 0.0;
                if (!aim_tail_mul_up(c_abs, t, &volume) || !aim_tail_mul_up(p_l1, t2, &term) ||
                    !aim_tail_mul_up(2.0, term, &term) || !aim_tail_add_up(volume, term, &volume) ||
                    !aim_tail_mul_up(kh, t3, &term) || !aim_tail_div_up(term, 3.0, &term) ||
                    !aim_tail_add_up(volume, term, &volume) ||
                    !aim_tail_mul_up(0.5, volume, &candidate.outer_field_volume_abs_bound))
                    status = AIM_ERR_RANGE;
            }
        }
    }

    if (status == AIM_OK) {
        double qout = 0.0;
        for (size_t i = 0; i < nchan && status == AIM_OK; ++i) {
            double weight = 0.0;
            if (!aim_tail_weight(wfn, i, i, &weight) ||
                !aim_tail_add_source_pair(channels, i, i, weight, t, t2, &qout)) status = AIM_ERR_RANGE;
        }
        for (int32_t a = 0; a < wfn->n_atoms && status == AIM_OK; ++a) {
            if (!aim_wfn_is_external_charge(wfn, a)) continue;
            for (int32_t b = a + 1; b < wfn->n_atoms && status == AIM_OK; ++b) {
                if (!aim_wfn_is_external_charge(wfn, b)) continue;
                const size_t i = 1u + (size_t)a, j = 1u + (size_t)b;
                if (!aim_tail_add_source_pair(channels, i, j, -1.0, t, t2, &qout) ||
                    !aim_tail_add_source_pair(channels, j, i, -1.0, t, t2, &qout)) status = AIM_ERR_RANGE;
            }
        }
        if (status == AIM_OK) {
            if (!aim_tail_mul_up(0.5, qout, &candidate.outer_source_abs_bound)) status = AIM_ERR_RANGE;
        }
        if (status == AIM_OK) {
            if (!aim_tail_add_up(candidate.cap_abs_bound, candidate.outer_field_volume_abs_bound,
                                 &candidate.outer_green_flux_abs_bound) ||
                !aim_tail_add_up(candidate.outer_green_flux_abs_bound, candidate.outer_source_abs_bound,
                                 &candidate.outer_green_flux_abs_bound)) status = AIM_ERR_RANGE;
        }
    }

    free(channels);
    if (status == AIM_OK) {
        const double values[] = {
            candidate.radius, candidate.monopole, candidate.monopole_error_bound,
            candidate.dipole[0], candidate.dipole[1], candidate.dipole[2],
            candidate.dipole_error_bound[0], candidate.dipole_error_bound[1], candidate.dipole_error_bound[2],
            candidate.full_sphere_cap_leading, candidate.full_sphere_cap_remainder_bound,
            candidate.cap_abs_bound, candidate.outer_field_volume_abs_bound,
            candidate.outer_source_abs_bound, candidate.outer_green_flux_abs_bound
        };
        if (!aim_all_finite(values, sizeof(values) / sizeof(values[0]))) return AIM_ERR_RANGE;
        *out = candidate;
    }
    return status;
}
