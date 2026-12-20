/*
 * test_eto_biot_savart_jet.c — exact prolate measure and moving-kernel jets
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_eto_biot_savart_jet.h"

#include <math.h>
#include <stdio.h>

static int check(int condition, const char *what)
{
    if (condition) return 1;
    fprintf(stderr, "FAIL: %s\n", what);
    return 0;
}

static double cross_component(int direction, const double r[3], const double j[3])
{
    if (direction == 0) return r[1] * j[2] - r[2] * j[1];
    if (direction == 1) return r[2] * j[0] - r[0] * j[2];
    return r[0] * j[1] - r[1] * j[0];
}

int main(void)
{
    int ok = 1;
    const double R = 3.4, u = 0.83, theta = 1.12, phi = 0.47;
    const double measure = 0.37, scale = 0.82;
    const double current[3][3] = {
        {0.4, -0.2, 0.8},
        {0.1, 0.5, -0.3},
        {-0.07, 0.11, 0.02}
    };

    for (int side = -1; side <= 1; side += 2) {
        double kernel[3][3] = {{0.0}}, integrand[3] = {0.0};
        int32_t rc = aim_eto_biot_savart_kernel_taylor(
            R, u, theta, phi, side, measure, scale, kernel);
        ok &= check(rc == AIM_OK, "valid prolate nuclear kernel returns analytic jets");
        if (rc != AIM_OK) continue;
        for (int k = 0; k < 3; ++k) {
            ok &= check(fabs(kernel[1][k] - kernel[0][k] / R) < 2e-14,
                        "weighted moving Biot-Savart vector scales linearly with R");
            ok &= check(kernel[2][k] == 0.0, "geometric kernel has zero second R Taylor coefficient");
        }

        const double cu = cosh(u), su = sinh(u), ct = cos(theta), st = sin(theta);
        const double radial = cu - (double)side * ct;
        const double shape[3] = {su * st * cos(phi), su * st * sin(phi), cu * ct - (double)side};
        const double factor = scale * measure / (radial * radial * radial);
        double kernel0[3], kernel1[3];
        for (int k = 0; k < 3; ++k) {
            kernel0[k] = factor * 0.5 * R * shape[k];
            kernel1[k] = factor * 0.5 * shape[k];
        }
        for (int direction = 0; direction < 3; ++direction) {
            rc = aim_eto_biot_savart_contract_taylor(direction,
                (const double (*)[3])kernel, (const double (*)[3])current, integrand);
            ok &= check(rc == AIM_OK, "real current contracts with every Cartesian shielding component");
            const double expected[3] = {
                cross_component(direction, kernel0, current[0]),
                cross_component(direction, kernel1, current[0]) +
                    cross_component(direction, kernel0, current[1]),
                cross_component(direction, kernel1, current[1]) +
                    cross_component(direction, kernel0, current[2])
            };
            for (int r = 0; r < 3; ++r) {
                ok &= check(fabs(integrand[r] - expected[r]) < 3e-14 * (1.0 + fabs(expected[r])),
                            "R0/R1/R2 Taylor contraction matches the closed-form moving-center kernel");
            }
        }
    }

    double untouched[3][3];
    for (int r = 0; r < 3; ++r) for (int k = 0; k < 3; ++k) untouched[r][k] = 7.0;
    int32_t rc = aim_eto_biot_savart_kernel_taylor(R, u, theta, phi, 0, measure, scale, untouched);
    ok &= check(rc == AIM_ERR_ARG && untouched[0][0] == 7.0,
                "invalid moving-center identity is refused without changing output");
    double invalid_current[3][3] = {{0}};
    double invalid_integrand[3] = {3.0, 3.0, 3.0};
    rc = aim_eto_biot_savart_contract_taylor(3,
        (const double (*)[3])untouched, (const double (*)[3])invalid_current, invalid_integrand);
    ok &= check(rc == AIM_ERR_ARG && invalid_integrand[0] == 3.0,
                "invalid Cartesian direction is refused without changing output");
    return ok ? 0 : 1;
}
