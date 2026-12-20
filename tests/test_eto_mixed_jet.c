/*
 * test_eto_mixed_jet.c — exact order-reduced mixed nonlinear-pencil response
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_eto_mixed_jet.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int close_to(double actual, double expected, double tol)
{
    return isfinite(actual) && fabs(actual - expected) <= tol * (1.0 + fabs(expected));
}

static int check(int ok, const char *what)
{
    if (ok) return 1;
    fprintf(stderr, "FAIL: %s\n", what);
    return 0;
}

int main(void)
{
    int ok = 1;
    enum { N = 2 };
    const double delta = 1.7;
    const double g0 = 0.6;
    const double coupling_rf = 0.23;
    const double root_disc = sqrt(delta * delta + 4.0 * g0 * g0);
    const double e0 = 0.5 * (delta - root_disc);
    const double ratio = e0 / g0;
    const double c_norm = 1.0 / sqrt(1.0 + ratio * ratio);
    const double c0[N] = {c_norm, ratio * c_norm};
    double partial[AIM_ETO_MIXED_PARTIAL_COUNT * N * N];
    double c_response[AIM_ETO_MIXED_BIVAR_COUNT * N];
    double e_response[AIM_ETO_MIXED_BIVAR_COUNT];
    memset(partial, 0, sizeof(partial));
    memset(c_response, 0, sizeof(c_response));
    memset(e_response, 0, sizeof(e_response));

    const int32_t p0 = aim_eto_mixed_partial_index(0, 0, 0);
    const int32_t pe = aim_eto_mixed_partial_index(0, 1, 0);
    const int32_t prf = aim_eto_mixed_partial_index(1, 0, 1);
    ok &= check(p0 >= 0 && pe >= 0 && prf >= 0, "partial index map covers R/E/F coefficients");
    if (!ok) return 1;
    double *P0 = partial + (size_t)p0 * N * N;
    double *PE = partial + (size_t)pe * N * N;
    double *PRF = partial + (size_t)prf * N * N;
    P0[0] = -e0;
    P0[1] = P0[2] = g0;
    P0[3] = delta - e0;
    PE[0] = PE[3] = -1.0;
    PRF[1] = PRF[2] = coupling_rf;

    double d4 = NAN;
    int32_t rc = aim_eto_stationary_pencil_jet_rrff(
        N, partial, c0, c_response, e_response, &d4);
    const double expected_e_rf = -2.0 * g0 * coupling_rf / root_disc;
    const double expected_e_rrff = -4.0 * coupling_rf * coupling_rf * delta * delta /
        (root_disc * root_disc * root_disc);
    const int32_t bi_r = aim_eto_mixed_bivar_index(1, 0);
    const int32_t bi_f = aim_eto_mixed_bivar_index(0, 1);
    const int32_t bi_rf = aim_eto_mixed_bivar_index(1, 1);
    ok &= check(rc == AIM_OK, "isolated two-level root accepts analytic response");
    if (rc == AIM_OK) {
        ok &= check(close_to(d4, expected_e_rrff, 2e-11), "E_RRFF matches closed-form two-level derivative");
        ok &= check(close_to(e_response[bi_r], 0.0, 2e-12), "E_R vanishes by the model symmetry");
        ok &= check(close_to(e_response[bi_f], 0.0, 2e-12), "E_F vanishes by the model symmetry");
        ok &= check(close_to(e_response[bi_rf], expected_e_rf, 2e-11), "E_RF matches closed-form response");
        const double *c_rf = c_response + (size_t)bi_rf * N;
        ok &= check(fabs(c0[0] * c_rf[0] + c0[1] * c_rf[1]) < 2e-11,
                    "mixed vector response obeys physical normalization gauge");
        const double *c_r = c_response + (size_t)bi_r * N;
        const double *c_f = c_response + (size_t)bi_f * N;
        ok &= check(fabs(c_r[0]) + fabs(c_r[1]) < 2e-12 &&
                    fabs(c_f[0]) + fabs(c_f[1]) < 2e-12,
                    "first response vectors vanish by the model symmetry");
    }

    /* A scalar nonlinear pencil exercises P_EE and the parameter-dependent
     * physical normalization directly: P = lambda(R,F) - E - beta E^2. */
    const double beta = 0.31;
    const double lambda0 = 0.42;
    const double scalar_rf = 0.19;
    const double scalar_disc = sqrt(1.0 + 4.0 * beta * lambda0);
    const double scalar_e0 = (scalar_disc - 1.0) / (2.0 * beta);
    const double scalar_norm = 1.0 + 2.0 * beta * scalar_e0;
    double scalar_partial[AIM_ETO_MIXED_PARTIAL_COUNT];
    double scalar_c_response[AIM_ETO_MIXED_BIVAR_COUNT];
    double scalar_e_response[AIM_ETO_MIXED_BIVAR_COUNT];
    memset(scalar_partial, 0, sizeof(scalar_partial));
    memset(scalar_c_response, 0, sizeof(scalar_c_response));
    memset(scalar_e_response, 0, sizeof(scalar_e_response));
    scalar_partial[aim_eto_mixed_partial_index(0, 1, 0)] = -scalar_norm;
    scalar_partial[aim_eto_mixed_partial_index(0, 2, 0)] = -beta;
    scalar_partial[aim_eto_mixed_partial_index(1, 0, 1)] = scalar_rf;
    const double scalar_seed = 1.0;
    const int32_t scalar_00 = aim_eto_mixed_bivar_index(0, 0);
    double scalar_d4 = NAN;
    rc = aim_eto_stationary_pencil_jet_rrff(
        1, scalar_partial, &scalar_seed, scalar_c_response, scalar_e_response, &scalar_d4);
    const double scalar_expected_rf = scalar_rf / scalar_norm;
    const double scalar_expected_rrff = -4.0 * beta * scalar_rf * scalar_rf /
        (scalar_norm * scalar_norm * scalar_norm);
    ok &= check(rc == AIM_OK, "nonlinear scalar root accepts physical normalization response");
    if (rc == AIM_OK) {
        ok &= check(close_to(scalar_d4, scalar_expected_rrff, 2e-11),
                    "nonlinear scalar E_RRFF includes P_EE normalization terms");
        ok &= check(close_to(scalar_e_response[bi_rf], scalar_expected_rf, 2e-11),
                    "nonlinear scalar E_RF respects energy-dependent norm");
        ok &= check(close_to(scalar_c_response[(size_t)scalar_00],
                             1.0 / sqrt(scalar_norm), 2e-12),
                    "root vector is scaled to physical nonlinear-pencil norm");
        ok &= check(close_to(scalar_c_response[(size_t)bi_rf],
                             -beta * scalar_rf / pow(scalar_norm, 2.5), 2e-11),
                    "mixed vector carries the differentiated physical normalization");
    }

    /* The same physical norm with a two-dimensional kernel is not a simple
     * nonlinear root and must be refused before any response is reported. */
    memset(partial, 0, sizeof(partial));
    P0 = partial + (size_t)p0 * N * N;
    PE = partial + (size_t)pe * N * N;
    PE[0] = PE[3] = -1.0;
    const double degenerate_c0[N] = {1.0, 0.0};
    rc = aim_eto_stationary_pencil_jet_rrff(N, partial, degenerate_c0, NULL, NULL, &d4);
    ok &= check(rc == AIM_ERR_PRECISION, "degenerate pencil kernel is refused");
    ok &= check(aim_eto_mixed_partial_index(3, 1, 1) < 0 &&
                aim_eto_mixed_bivar_index(3, 2) < 0,
                "coefficient index helpers refuse orders above four");
    return ok ? 0 : 1;
}
