/*
 * test_4c_pair_field.c — Four-component local pair-field contractions
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * Independent closed-form Gaussian fields exercise the internal signed ordered-pair
 * contraction. These pointwise controls do not claim basin integration or native-operator
 * qualification.
 */

#include "aim_4c_internal.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static int g_fail;

#define CHECK(cond, ...)                                               \
    do {                                                               \
        if (!(cond)) {                                                 \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);       \
            fprintf(stderr, __VA_ARGS__);                              \
            fputc('\n', stderr);                                       \
            g_fail = 1;                                                \
        }                                                              \
    } while (0)

static int close_to(double got, double want)
{
    return isfinite(got) && isfinite(want) && fabs(got - want) <= 3.0e-12 * fmax(1.0, fabs(want));
}

static void check_close(const char *name, double got, double want)
{
    CHECK(close_to(got, want), "%s: got %.17g, expected %.17g", name, got, want);
}

static double dot3(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static void cross3(const double a[3], const double b[3], double out[3])
{
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
}

/* Exact normalized s-type Gaussian charge and constant-direction current mode. */
static aim_4c_pair_field_mode gaussian_mode(double alpha, const double xyz[3], const double center[3],
                                             const double direction[3])
{
    aim_4c_pair_field_mode m;
    memset(&m, 0, sizeof(m));
    double rvec[3], rhat[3];
    for (int k = 0; k < 3; ++k) rvec[k] = xyz[k] - center[k];
    const double r = sqrt(dot3(rvec, rvec));
    const double z = sqrt(alpha) * r;
    const double ex = exp(-alpha * r * r);
    const double erfz = erf(z);
    const double norm = pow(alpha / AIM_PI, 1.5);
    const double phi = erfz / r;
    const double dphi = 2.0 * sqrt(alpha / AIM_PI) * ex / r - erfz / (r * r);
    const double e_rad = -dphi;
    const double wprime = (1.0 - 1.0 / (2.0 * alpha * r * r)) * erfz +
                          ex / (sqrt(alpha * AIM_PI) * r);
    const double wsecond = erfz / (alpha * r * r * r) -
                           2.0 * ex / (sqrt(alpha * AIM_PI) * r * r);
    const double h_iso = wprime / r;
    const double h_aniso = wsecond - h_iso;
    const double rho = norm * ex;
    for (int k = 0; k < 3; ++k) rhat[k] = rvec[k] / r;
    m.charge_source = rho;
    m.charge_potential = phi;
    m.current_divergence = dphi * dot3(rhat, direction);
    for (int k = 0; k < 3; ++k) {
        m.electric_field[k] = e_rad * rhat[k];
        m.current_source_over_c[k] = rho * direction[k];
        m.current_potential[k] = phi * direction[k];
        m.retardation_potential[k] = 0.5 * (h_iso * direction[k] +
                                                   h_aniso * dot3(rhat, direction) * rhat[k]);
    }
    double grad_phi[3];
    for (int k = 0; k < 3; ++k) grad_phi[k] = dphi * rhat[k];
    cross3(grad_phi, direction, m.current_curl);
    return m;
}

static void test_single_mode_identity(void)
{
    const double xyz[3] = {0.37, -0.29, 0.46};
    const double center[3] = {-0.12, 0.08, 0.17};
    const double dir[3] = {0.6, -0.3, 0.7};
    const aim_4c_pair_field_mode m = gaussian_mode(0.83, xyz, center, dir);
    const double weight[1] = {1.0};
    aim_4c_pair_field_result got;
    CHECK(aim_4c_pair_field_contract(1, weight, &m, &got) == AIM_OK, "one-mode contraction succeeds");

    const double q_c = 0.5 * m.charge_source * m.charge_potential;
    const double u_c = dot3(m.electric_field, m.electric_field) / (8.0 * AIM_PI);
    const double q_g = -0.5 * dot3(m.current_source_over_c, m.current_potential);
    const double u_g = -(dot3(m.current_curl, m.current_curl) + m.current_divergence * m.current_divergence) /
                       (8.0 * AIM_PI);
    const double q_r = 0.5 * dot3(m.current_source_over_c, m.retardation_potential);
    const double u_r = m.current_divergence * m.current_divergence / (8.0 * AIM_PI);
    check_close("single Coulomb endpoint", got.coulomb.endpoint, q_c);
    check_close("single Coulomb volume", got.coulomb.volume, u_c);
    check_close("single Gaunt endpoint", got.gaunt.endpoint, q_g);
    check_close("single Gaunt volume", got.gaunt.volume, u_g);
    check_close("single retardation endpoint", got.retardation.endpoint, q_r);
    check_close("single retardation volume", got.retardation.volume, u_r);
    for (int k = 0; k < 3; ++k) {
        double cross_u_b[3], cross_l_b[3];
        cross3(m.current_potential, m.current_curl, cross_u_b);
        cross3(m.retardation_potential, m.current_curl, cross_l_b);
        check_close("single Coulomb flux", got.coulomb.flux[k], m.charge_potential * m.electric_field[k]);
        check_close("single Gaunt flux", got.gaunt.flux[k],
                    m.current_divergence * m.current_potential[k] + cross_u_b[k]);
        check_close("single retardation flux", got.retardation.flux[k],
                    -(m.current_divergence * m.retardation_potential[k] + cross_l_b[k]));
        check_close("Breit is Gaunt plus retardation flux", got.breit.flux[k],
                    got.gaunt.flux[k] + got.retardation.flux[k]);
    }
    check_close("Breit endpoint is the exact channel sum", got.breit.endpoint,
                got.gaunt.endpoint + got.retardation.endpoint);
    check_close("Breit volume cancels the longitudinal term", got.breit.volume,
                -dot3(m.current_curl, m.current_curl) / (8.0 * AIM_PI));
}

static void test_oblique_ordered_pair(void)
{
    const double xyz[3] = {0.31, -0.42, 0.27};
    const double c0[3] = {-0.2, 0.1, 0.05}, c1[3] = {0.17, 0.29, -0.11};
    const double e0[3] = {1.0, 0.0, 0.0}, e1[3] = {0.0, 0.6, 0.8};
    const aim_4c_pair_field_mode modes[2] = {
        gaussian_mode(0.71, xyz, c0, e0), gaussian_mode(1.13, xyz, c1, e1)
    };
    const double w = -0.73;
    const double weights[4] = {0.0, w, w, 0.0};
    aim_4c_pair_field_result got;
    CHECK(aim_4c_pair_field_contract(2, weights, modes, &got) == AIM_OK, "oblique signed pair succeeds");

    const aim_4c_pair_field_mode *a = &modes[0], *b = &modes[1];
    /* W01 and W10 both contribute to U; Q alone carries the endpoint factor 1/2. */
    check_close("ordered Coulomb endpoint", got.coulomb.endpoint,
                0.5 * w * (a->charge_source * b->charge_potential + b->charge_source * a->charge_potential));
    check_close("ordered Coulomb volume", got.coulomb.volume,
                2.0 * w * dot3(a->electric_field, b->electric_field) / (8.0 * AIM_PI));
    check_close("ordered Gaunt endpoint", got.gaunt.endpoint,
                -0.5 * w * (dot3(a->current_source_over_c, b->current_potential) +
                            dot3(b->current_source_over_c, a->current_potential)));
    check_close("ordered retardation endpoint", got.retardation.endpoint,
                0.5 * w * (dot3(a->current_source_over_c, b->retardation_potential) +
                            dot3(b->current_source_over_c, a->retardation_potential)));
    check_close("ordered Gaunt volume", got.gaunt.volume,
                -2.0 * w * (dot3(a->current_curl, b->current_curl) +
                      a->current_divergence * b->current_divergence) / (8.0 * AIM_PI));
    check_close("ordered retardation volume", got.retardation.volume,
                2.0 * w * a->current_divergence * b->current_divergence / (8.0 * AIM_PI));
    double u0xb1[3], u1xb0[3], l0xb1[3], l1xb0[3];
    cross3(a->current_potential, b->current_curl, u0xb1);
    cross3(b->current_potential, a->current_curl, u1xb0);
    cross3(a->retardation_potential, b->current_curl, l0xb1);
    cross3(b->retardation_potential, a->current_curl, l1xb0);
    for (int k = 0; k < 3; ++k) {
        check_close("ordered Coulomb flux", got.coulomb.flux[k],
                    w * (a->charge_potential * b->electric_field[k] +
                         b->charge_potential * a->electric_field[k]));
        check_close("ordered Gaunt flux", got.gaunt.flux[k],
                    w * (a->current_divergence * b->current_potential[k] + u1xb0[k] +
                         b->current_divergence * a->current_potential[k] + u0xb1[k]));
        check_close("ordered retardation flux", got.retardation.flux[k],
                    -w * (a->current_divergence * b->retardation_potential[k] + l1xb0[k] +
                          b->current_divergence * a->retardation_potential[k] + l0xb1[k]));
    }
    CHECK(fabs(a->current_divergence * b->current_divergence) > 1.0e-8,
          "oblique Gaussian modes exercise nonzero divergence");
    CHECK(fabs(dot3(a->current_curl, b->current_curl)) > 1.0e-8,
          "oblique Gaussian modes exercise a nonzero tensor contraction");
    CHECK(fabs(dot3(a->current_source_over_c, b->retardation_potential)) > 1.0e-8 &&
              fabs(dot3(b->current_source_over_c, a->retardation_potential)) > 1.0e-8,
          "oblique modes exercise both ordered Hessian-source contractions");

    double asymmetric[4] = {0.0, w, 0.5 * w, 0.0};
    CHECK(aim_4c_pair_field_contract(2, asymmetric, modes, &got) == AIM_ERR_ARG,
          "asymmetric ordered-pair coefficients are refused, not symmetrized");
    double nonfinite[4] = {0.0, NAN, NAN, 0.0};
    CHECK(aim_4c_pair_field_contract(2, nonfinite, modes, &got) == AIM_ERR_RANGE,
          "non-finite ordered-pair coefficients are refused");
}

static void test_zero_mean_current_keeps_pair_channel(void)
{
    const double xyz[3] = {0.23, -0.19, 0.41};
    const double center[3] = {-0.07, 0.14, -0.12};
    const double plus[3] = {0.0, 0.0, 1.0}, minus[3] = {0.0, 0.0, -1.0};
    const aim_4c_pair_field_mode modes[2] = {
        gaussian_mode(0.94, xyz, center, plus), gaussian_mode(0.94, xyz, center, minus)
    };
    const double weights[4] = {0.0, -1.0, -1.0, 0.0};
    aim_4c_pair_field_result got;
    for (int k = 0; k < 3; ++k)
        check_close("equal-occupation mean current vanishes", modes[0].current_source_over_c[k] +
                    modes[1].current_source_over_c[k], 0.0);
    CHECK(aim_4c_pair_field_contract(2, weights, modes, &got) == AIM_OK,
          "zero-mean-current pair contraction succeeds");
    CHECK(fabs(got.gaunt.endpoint) > 1.0e-10,
          "zero one-particle mean current does not erase signed exchange-pair current");
}

static void test_longitudinal_cancellation_and_error_output(void)
{
    aim_4c_pair_field_mode mode;
    memset(&mode, 0, sizeof(mode));
    mode.current_divergence = 1.0e8;
    mode.current_curl[0] = 1.0e-4;
    const double weight[1] = {1.0};
    aim_4c_pair_field_result got;
    CHECK(aim_4c_pair_field_contract(1, weight, &mode, &got) == AIM_OK,
          "near-longitudinal cancellation fixture succeeds");
    check_close("direct Breit volume retains the small transverse term", got.breit.volume,
                -1.0e-8 / (8.0 * AIM_PI));
    CHECK(fabs(got.gaunt.volume + got.retardation.volume) < 1.0e-12,
          "the separately accumulated Gaunt and retardation terms lose this sub-ulp difference");
    CHECK(fabs(got.breit.volume - (got.gaunt.volume + got.retardation.volume)) <=
              4.0 * DBL_EPSILON * (fabs(got.gaunt.volume) + fabs(got.retardation.volume)),
          "direct Breit remains equal to Gaunt plus retardation within cancellation roundoff");

    mode.electric_field[0] = 1.0e100;
    const double huge_weight[1] = {DBL_MAX};
    got.coulomb.endpoint = 123.0;
    got.breit.volume = -456.0;
    CHECK(aim_4c_pair_field_contract(1, huge_weight, &mode, &got) == AIM_ERR_RANGE,
          "overflowed field contraction is refused");
    check_close("overflow leaves caller endpoint unchanged", got.coulomb.endpoint, 123.0);
    check_close("overflow leaves caller Breit result unchanged", got.breit.volume, -456.0);
}

int main(void)
{
    test_single_mode_identity();
    test_oblique_ordered_pair();
    test_zero_mean_current_keeps_pair_channel();
    test_longitudinal_cancellation_and_error_output();
    if (g_fail) return 1;
    puts("4c local pair-field contraction checks passed");
    return 0;
}
