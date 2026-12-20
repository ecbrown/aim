/*
 * test_eto_magnetic_integrand_jet.c — composed analytic Biot–Savart response
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_eto_magnetic_integrand_jet.h"

#include <math.h>
#include <stdio.h>

static int test_check(int condition, const char *message)
{
    if (!condition) fprintf(stderr, "FAIL: %s\n", message);
    return condition;
}

static double test_cross_component(int32_t direction, const double a[3], const double b[3])
{
    if (direction == 0) return a[1] * b[2] - a[2] * b[1];
    if (direction == 1) return a[2] * b[0] - a[0] * b[2];
    return a[0] * b[1] - a[1] * b[0];
}

int main(void)
{
    int ok = 1;
    const double R = 2.76;
    const double u = 0.83;
    const double theta = 1.09;
    const double phi = 0.61;
    const double measure = 0.73;
    const double kernel_scale = 1.17;
    const double current_scale = 0.91;
    const double gauge_origin[3] = {0.27, -0.38, 0.44};
    aim_eto_complex_spinor_r_jet large = {0}, small = {0};
    aim_eto_complex_spinor_r_jet large_b = {0}, small_b = {0};
    for (int32_t r = 0; r < 3; ++r) {
        for (int32_t spin = 0; spin < 2; ++spin) {
            large.re[r][spin] = 0.31 + 0.08 * (double)r - 0.12 * (double)spin;
            large.im[r][spin] = -0.17 + 0.03 * (double)r + 0.06 * (double)spin;
            small.re[r][spin] = -0.23 + 0.05 * (double)r + 0.09 * (double)spin;
            small.im[r][spin] = 0.11 - 0.04 * (double)r + 0.02 * (double)spin;
            large_b.re[r][spin] = 0.04 - 0.02 * (double)r + 0.03 * (double)spin;
            large_b.im[r][spin] = -0.06 + 0.01 * (double)r - 0.05 * (double)spin;
            small_b.re[r][spin] = -0.02 + 0.03 * (double)r + 0.01 * (double)spin;
            small_b.im[r][spin] = 0.07 - 0.015 * (double)r + 0.025 * (double)spin;
        }
    }

    const double cu = cosh(u), su = sinh(u);
    const double ct = cos(theta), st = sin(theta);
    const int32_t direction = 1;
    for (int32_t nucleus = -1; nucleus <= 1; nucleus += 2) {
        double phase[3], current[3][3], kernel[3][3], expected[3] = {0.0};
        int32_t rc = aim_eto_gauge_phase_taylor(
            R, u, theta, phi, direction, gauge_origin, phase);
        ok &= test_check(rc == AIM_OK, "pointwise London phase jet is valid");
        rc = aim_eto_dirac_current_b_jet(
            current_scale, &large, &small, &large_b, &small_b, phase, current);
        ok &= test_check(rc == AIM_OK, "local Hermitian-conjugate current jet is valid");
        rc = aim_eto_biot_savart_kernel_taylor(
            R, u, theta, phi, nucleus, measure, kernel_scale, kernel);
        ok &= test_check(rc == AIM_OK, "weighted moving-nucleus kernel jet is valid");

        const double radial_shape = cu - (double)nucleus * ct;
        const double shape[3] = {
            su * st * cos(phi), su * st * sin(phi), cu * ct - (double)nucleus
        };
        const double factor = kernel_scale * measure /
            (radial_shape * radial_shape * radial_shape);
        for (int32_t k = 0; k < 3; ++k) {
            ok &= test_check(fabs(kernel[1][k] - kernel[0][k] / R) <= 2e-14,
                             "moving-nucleus kernel has exact linear R scaling");
            ok &= test_check(kernel[2][k] == 0.0,
                             "moving-nucleus kernel has zero quadratic R coefficient");
            ok &= test_check(fabs(kernel[0][k] - 0.5 * factor * R * shape[k]) <= 2e-14,
                             "weighted kernel contains the fixed prolate measure and nucleus geometry");
        }
        for (int32_t total = 0; total < 3; ++total) {
            for (int32_t kr = 0; kr <= total; ++kr)
                expected[total] += test_cross_component(direction, kernel[kr], current[total - kr]);
        }

        double composed[3] = {0.0};
        rc = aim_eto_dirac_magnetic_bs_integrand_jet(
            R, u, theta, phi, nucleus, measure, kernel_scale, direction,
            current_scale, &large, &small, &large_b, &small_b,
            gauge_origin, composed);
        ok &= test_check(rc == AIM_OK, "composed current and moving-kernel jet is valid");
        for (int32_t r = 0; r < 3; ++r)
            ok &= test_check(fabs(composed[r] - expected[r]) <= 2e-13 * (1.0 + fabs(expected[r])),
                             "composed R jet equals the analytic current/kernel convolution");
    }

    double refused[3] = {17.0, 19.0, 23.0};
    const int32_t bad_rc = aim_eto_dirac_magnetic_bs_integrand_jet(
        R, u, theta, phi, 1, measure, kernel_scale, 3, current_scale,
        &large, &small, &large_b, &small_b, gauge_origin, refused);
    ok &= test_check(bad_rc == AIM_ERR_ARG && refused[0] == 17.0 &&
                     refused[1] == 19.0 && refused[2] == 23.0,
                     "invalid component is refused without changing the output");
    if (!ok) return 1;
    puts("composed analytic magnetic-current integrand jets passed");
    return 0;
}
