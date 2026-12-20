/*
 * test_eto_current_jet.c — analytic Dirac current and gauge-phase jets
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_eto_current_jet.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int check(int condition, const char *what)
{
    if (condition) return 1;
    fprintf(stderr, "FAIL: %s\n", what);
    return 0;
}

static int close_to(double actual, double expected, double tolerance)
{
    return isfinite(actual) && fabs(actual - expected) <= tolerance * (1.0 + fabs(expected));
}

int main(void)
{
    int ok = 1;
    aim_eto_complex_spinor_r_jet large, small, large_b, small_b;
    memset(&large, 0, sizeof(large));
    memset(&small, 0, sizeof(small));
    memset(&large_b, 0, sizeof(large_b));
    memset(&small_b, 0, sizeof(small_b));
    large.re[0][0] = 1.0;
    large.re[1][0] = 2.0;
    small.re[0][1] = 0.5;
    small.re[1][1] = 1.0;
    large_b.re[0][0] = 0.1;
    large_b.re[1][0] = 0.3;
    large_b.re[0][1] = 0.1;
    large_b.re[1][1] = 0.3;
    small_b.re[0][0] = 0.2;
    small_b.re[1][0] = -0.1;
    small_b.re[0][1] = 0.2;
    small_b.re[1][1] = -0.1;
    const double no_phase[3] = {0.0, 0.0, 0.0};
    const double current_scale = 1.7;
    double current[3][3] = {{0.0}};
    int32_t rc = aim_eto_dirac_current_b_jet(current_scale, &large, &small,
                                              &large_b, &small_b, no_phase, current);
    ok &= check(rc == AIM_OK, "real two-component response accepts its current jet");
    const double expected_x[3] = {0.25, 0.55, 0.10};
    const double expected_y[3] = {0.0, 0.0, 0.0};
    const double expected_z[3] = {0.15, 0.05, -0.50};
    for (int r = 0; r < 3; ++r) {
        ok &= check(close_to(current[r][0], current_scale * expected_x[r], 2e-14),
                    "x-current coefficient matches analytic spinor polynomial");
        ok &= check(close_to(current[r][1], expected_y[r], 2e-14),
                    "y-current coefficient respects the Pauli sigma-y phase");
        ok &= check(close_to(current[r][2], current_scale * expected_z[r], 2e-14),
                    "z-current coefficient matches analytic spinor polynomial");
    }

    const double R = 3.4, u = 0.83, theta = 1.12, phi = 0.47;
    const double gauge[3] = {1.4, -0.3, 0.8};
    double phase[3] = {0.0};
    rc = aim_eto_gauge_phase_taylor(R, u, theta, phi, 0, gauge, phase);
    ok &= check(rc == AIM_OK && close_to(phase[0], R * phase[1], 2e-15) && phase[2] == 0.0,
                "London phase has the exact linear prolate R jet");

    /* A common infinitesimal phase i theta(R) on all four spinor blocks cannot
     * change the local Dirac current. Test with complex spinors and a nonzero
     * phase jet so every R-order cancellation is exercised. */
    aim_eto_complex_spinor_r_jet complex_large, complex_small, zero_large_b, zero_small_b;
    memset(&complex_large, 0, sizeof(complex_large));
    memset(&complex_small, 0, sizeof(complex_small));
    memset(&zero_large_b, 0, sizeof(zero_large_b));
    memset(&zero_small_b, 0, sizeof(zero_small_b));
    for (int r = 0; r < 3; ++r) {
        complex_large.re[r][0] = 0.2 + 0.1 * (double)r;
        complex_large.im[r][0] = -0.3 + 0.04 * (double)r;
        complex_large.re[r][1] = 0.5 - 0.06 * (double)r;
        complex_large.im[r][1] = 0.11 + 0.02 * (double)r;
        complex_small.re[r][0] = -0.1 + 0.07 * (double)r;
        complex_small.im[r][0] = 0.33 - 0.03 * (double)r;
        complex_small.re[r][1] = 0.41 + 0.05 * (double)r;
        complex_small.im[r][1] = -0.2 + 0.01 * (double)r;
    }
    const double phase_probe[3] = {0.23, -0.17, 0.09};
    double gauge_current[3][3];
    rc = aim_eto_dirac_current_b_jet(1.0, &complex_large, &complex_small,
                                     &zero_large_b, &zero_small_b,
                                     phase_probe, gauge_current);
    ok &= check(rc == AIM_OK, "complex common-phase response accepts analytic jets");
    for (int r = 0; r < 3; ++r)
        for (int k = 0; k < 3; ++k)
            ok &= check(fabs(gauge_current[r][k]) < 4e-14,
                        "common London phase cancels from physical current at every R order");

    double untouched[3][3];
    for (int r = 0; r < 3; ++r) for (int k = 0; k < 3; ++k) untouched[r][k] = 5.0;
    large_b.re[0][0] = NAN;
    rc = aim_eto_dirac_current_b_jet(1.0, &large, &small, &large_b, &small_b, no_phase, untouched);
    ok &= check(rc == AIM_ERR_RANGE && untouched[0][0] == 5.0,
                "non-finite spinor jet is refused without changing output");
    return ok ? 0 : 1;
}
