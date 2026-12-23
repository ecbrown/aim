/*
 * test_4c_cumulant_regional.c -- the adaptive regional field integrator on a correlated one-center state
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * The one-center J = 0 CI of aim_test_4c_cumulant_fixture.h has one attractor, so the adaptive regional driver
 * (exact J0 ownership by ray cubature, and the project's energy_tolerance/5 budget for every channel) integrates all
 * space in one region. Its twelve channels must equal the independent molecular contraction, its Coulomb channel the
 * radial known answer of the fixture, and the reversed pair-transfer variant must move the Coulomb, Gaunt, retardation
 * and Breit volumes by what the independent contraction says: the regional integrand is the field kernel that sees the
 * cumulant, and the driver keeps no pair-density logic of its own. This is an internal test (it calls
 * aim_wfx_4c_bie_regional_field), so it links the static library and has no hosted twin; the public route to the
 * same kernel is c_4c_cumulant_field.
 */

#include "aim_4c_internal.h"
#include "aim_test_threads.h"
#include "aim_test_4c_cumulant_fixture.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif

static int failed;
#define CHECK(ok, ...) do { if (!(ok)) { \
    fprintf(stderr, "FAIL line %d: ", __LINE__); \
    fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); failed = 1; \
} } while (0)

typedef struct regional_outcome {
    int ran;
    double value[AIM_4C_ALLSPACE_N_VALUES], error[AIM_4C_ALLSPACE_N_VALUES], expected[AIM_4C_ALLSPACE_N_VALUES];
    double analytic_c;
    int64_t n_points;
} regional_outcome;

static int run_regional(aim_ctx *ctx, const cum_variant *v, regional_outcome *out)
{
    char raw[1024];
    (void)snprintf(raw, sizeof(raw), "%s/test_4c_cumulant_regional_%s.wfx", AIM_BINARY_DIR, v->tag);
    (void)remove(raw);
    memset(out, 0, sizeof(*out));
    CHECK(cum_write_state(raw, v, NULL), "write the raw %s state", v->tag);
    if (failed) return 0;
    int32_t rc = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(raw, 1, "CI_UNRELAXED", &rc);
    (void)remove(raw);
    CHECK(d && rc == AIM_OK && d->has_active_2rdm == 1 && d->xc_tier == AIM_XC_EXACT_2RDM &&
              aim_4c_field_pair_density_supported(d) == 1,
          "load the %s correlated state with its active cumulant (%d)", v->tag, rc);
    if (!d) return 0;

    double n = NAN, t = NAN, vne = NAN, dipole[3], dc = NAN, dcg = NAN, dcb = NAN;
    rc = aim_4c_mol_ref_1e(ctx, d, &n, &t, &vne, dipole);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_COULOMB, &dc);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_GAUNT, &dcg);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_BREIT, &dcb);
    CHECK(rc == AIM_OK, "independent references of %s (%d)", v->tag, rc);

    aim_density_source source;
    aim_cp cps[64];
    aim_cp_search_report report;
    const aim_cp_search_options options = {1e-14, 24.0, 6, 0};
    if (rc == AIM_OK) rc = aim_wfx_4c_density_as_source(d, &source);
    if (rc == AIM_OK) rc = aim_search_critical_points_source(ctx, &source, &options, 64, cps, &report);
    CHECK(rc == AIM_OK && report.n_written == 1 && report.counts_nbrc[0] == 1 && report.counts_nbrc[1] == 0 &&
              report.counts_nbrc[2] == 0 && report.counts_nbrc[3] == 0 && report.euler == 1,
          "%s has one isolated attractor (%d)", v->tag, rc);
    aim_4c_regional_field_result result;
    memset(&result, 0, sizeof(result));
    if (rc == AIM_OK)
        rc = aim_wfx_4c_bie_regional_field(ctx, d, cps, &report, AIM_4C_BIE_BREIT, 5e-5, 3e-3, 400000, &result);
    CHECK(rc == AIM_OK && result.n_rows == 1, "adaptive regional field of %s (%d): %s", v->tag, rc,
          aim_last_error_detail());
    if (rc == AIM_OK) {
        const double ref_c = dc - t - vne;
        const double expected[AIM_4C_ALLSPACE_N_VALUES] = {
            n, t, vne, vne, ref_c, ref_c, dcg - dc, dcg - dc, dcb - dcg, dcb - dcg, dcb - dc, dcb - dc
        };
        memcpy(out->expected, expected, sizeof(expected));
        memcpy(out->value, result.aggregate.value, sizeof(out->value));
        memcpy(out->error, result.aggregate.error, sizeof(out->error));
        out->n_points = result.aggregate.n_points;
        const double c1p_re = v->c1_re * cos(v->gauge) - v->c1_im * sin(v->gauge);
        const double c1p_im = v->c1_re * sin(v->gauge) + v->c1_im * cos(v->gauge);
        out->analytic_c = cum_analytic_coulomb(v->c0, c1p_re, c1p_im, NULL, NULL, NULL);
        out->ran = 1;
        for (int k = 0; k < AIM_4C_ALLSPACE_N_VALUES; ++k)
            CHECK(isfinite(out->error[k]) && fabs(out->value[k] - expected[k]) <= 2e-8 + 8.0 * out->error[k],
                  "%s regional channel %d: %.15g vs independent reference %.15g (estimate %.2e)", v->tag, k,
                  out->value[k], expected[k], out->error[k]);
        CHECK(fabs(out->value[AIM_4C_ALLSPACE_C_VOLUME] - out->analytic_c) <=
                  2e-8 + 8.0 * out->error[AIM_4C_ALLSPACE_C_VOLUME],
              "%s regional Coulomb energy %.15g vs the radial known answer %.15g", v->tag,
              out->value[AIM_4C_ALLSPACE_C_VOLUME], out->analytic_c);
        printf("%s: regional rows=%d points=%lld C_volume=%.12f analytic=%.12f G=%.10e R=%.10e Breit=%.10e\n", v->tag,
               (int)result.n_rows, (long long)out->n_points, out->value[AIM_4C_ALLSPACE_C_VOLUME], out->analytic_c,
               out->value[AIM_4C_ALLSPACE_G_VOLUME], out->value[AIM_4C_ALLSPACE_R_VOLUME],
               out->value[AIM_4C_ALLSPACE_B_VOLUME]);
    }
    aim_4c_regional_field_result_free(&result);
    aim_wfx_4c_density_destroy(d);
    return out->ran;
}

int main(void)
{
    cum_gauss_legendre();
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "create the context");
    if (!ctx) return 1;
    const cum_variant plus = {"plus", 0.8, 0.6, 0.0, 0.0}, minus = {"minus", 0.8, -0.6, 0.0, 0.0};
    regional_outcome p, m;
    (void)run_regional(ctx, &plus, &p);
    (void)run_regional(ctx, &minus, &m);
    if (p.ran && m.ran) {
        static const int pair_channels[4] = {AIM_4C_ALLSPACE_C_VOLUME, AIM_4C_ALLSPACE_G_VOLUME,
                                             AIM_4C_ALLSPACE_R_VOLUME, AIM_4C_ALLSPACE_B_VOLUME};
        for (int i = 0; i < 4; ++i) {
            const int k = pair_channels[i];
            const double field_delta = p.value[k] - m.value[k], ref_delta = p.expected[k] - m.expected[k];
            CHECK(fabs(field_delta - ref_delta) <= 2e-8 + 8.0 * (p.error[k] + m.error[k]) &&
                      fabs(field_delta) > 1e-3,
                  "pair-transfer contribution to regional channel %d: %.12e vs independent %.12e", k, field_delta,
                  ref_delta);
            printf("pair-transfer contribution to regional channel %d: %+.12e (independent %+.12e)\n", k, field_delta,
                   ref_delta);
        }
    }
    aim_ctx_destroy(ctx);
    return failed ? 1 : 0;
}
