/*
 * test_4c_cumulant_field.c -- the exact active-space cumulant in the four-component field partition
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * The state, its radial Coulomb known answer and the four variants (plus, minus, gauge, zero) are described in
 * aim_test_4c_cumulant_fixture.h. Each variant is written as a state-bound WFX, run through the public automatic
 * route (aim_wfx_to_h5, aim_h5_run_project) and read back; the stored channels are compared with the radial known
 * answer, with the independent molecular contraction (which treats the cumulant by its own spectral modes), and with
 * each other (a gauge-rotated copy, and the reversed pair-transfer elements). The modular twin also audits each file
 * with the command line.
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "aim_test_skip.h"
#include "aim_test_4c_cumulant_fixture.h"
#ifdef AIM_CLI_BIN_PATH
#include "aim_test_4c_field_cli.h"
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failed;
#define CHECK(ok, ...) do { if (!(ok)) { \
    fprintf(stderr, "FAIL line %d: ", __LINE__); \
    fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); failed = 1; \
} } while (0)

/* ---- one variant through the public project route ------------------------------------------------------------ */

typedef struct outcome {
    int ran;
    double value[AIM_H5_4C_FIELD_VALUE_COUNT], error[AIM_H5_4C_FIELD_VALUE_COUNT];
    double expected[AIM_H5_4C_FIELD_VALUE_COUNT];
    double analytic_c;
} outcome;

static int run_variant(aim_ctx *ctx, const cum_variant *v, outcome *out)
{
    char raw[1024], bound[1024], h5[1024];
    (void)snprintf(raw, sizeof(raw), "%s/test_4c_cumulant_%s_raw.wfx", AIM_BINARY_DIR, v->tag);
    (void)snprintf(bound, sizeof(bound), "%s/test_4c_cumulant_%s.wfx", AIM_BINARY_DIR, v->tag);
    (void)snprintf(h5, sizeof(h5), "%s/test_4c_cumulant_%s.aimh5", AIM_BINARY_DIR, v->tag);
    (void)remove(raw); (void)remove(bound); (void)remove(h5);
    memset(out, 0, sizeof(*out));

    CHECK(cum_write_state(raw, v, NULL), "write the raw %s state", v->tag);
    if (failed) return 0;
    int32_t rc = AIM_OK;
    aim_wfx_4c_density *density = aim_wfx_4c_density_load_state(raw, 1, "CI_UNRELAXED", &rc);
    CHECK(density && rc == AIM_OK, "load the raw %s correlated state (%d)", v->tag, rc);
    if (!density) { (void)remove(raw); return 0; }
    double n = NAN, t = NAN, vne = NAN, dipole[3], dc = NAN, dcg = NAN, dcb = NAN;
    rc = aim_4c_mol_ref_1e(ctx, density, &n, &t, &vne, dipole);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_COULOMB, &dc);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_GAUNT, &dcg);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_BREIT, &dcb);
    aim_wfx_4c_density_destroy(density);
    (void)remove(raw);
    CHECK(rc == AIM_OK && fabs(n - 2.0) < 1e-12, "independent references of %s (%d), N = %.15g", v->tag, rc, n);
    if (rc != AIM_OK) return 0;

    const double ref_c = dc - t - vne;
    const double expected[AIM_H5_4C_FIELD_VALUE_COUNT] = {
        n, t, vne, vne, ref_c, ref_c, dcg - dc, dcg - dc, dcb - dcg, dcb - dcg, dcb - dc, dcb - dc
    };
    memcpy(out->expected, expected, sizeof(expected));
    cum_manifest terms = {1, dcb, t + vne, 0.0, dcb - t - vne};
    CHECK(cum_write_state(bound, v, &terms), "write the state-bound %s file", v->tag);
    if (failed) return 0;

    rc = aim_wfx_to_h5(bound, h5);
    int32_t n_cps = 0, n_atoms = 0;
    if (rc == AIM_OK) rc = aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);
    if (rc == AIM_OK) rc = aim_h5_run_project(ctx, h5, AIM_H5_BIE_AUTO, 0, &n_cps, &n_atoms);
    CHECK(rc == AIM_OK && n_cps == 1 && n_atoms == 1, "automatic project of %s (%d, cps=%d rows=%d): %s",
          v->tag, rc, (int)n_cps, (int)n_atoms, aim_last_error_detail());
    if (rc != AIM_OK) { (void)remove(bound); (void)remove(h5); return 0; }

    char partition[64] = {0};
    CHECK(aim_h5_read_bie_partition(h5, partition, sizeof(partition), NULL) == AIM_OK &&
              strcmp(partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) == 0,
          "the automatic route selects the punctured-Maxwell field partition for %s", v->tag);
    aim_h5_4c_field_record record;
    rc = aim_h5_read_4c_field_record(h5, &record);
    CHECK(rc == AIM_OK && record.closure_verified == 1 && record.operator_flag == AIM_4C_BIE_BREIT &&
              strcmp(record.density_kind, "CI_UNRELAXED") == 0 && fabs(record.electron_count - 2.0) < 1e-12 &&
              fabs(record.rdm_trace - 2.0) < 1e-12 && record.native_status == 1 &&
              record.native_state_matches == 1 && record.error_estimate_certified == 0,
          "%s field record: closure, DCB operator, CI_UNRELAXED state and bound native terms (%d)", v->tag, rc);
    if (rc != AIM_OK) { (void)remove(bound); (void)remove(h5); return 0; }
    CHECK(record.spherical_radial == 1,
          "the J = 0 pair density is rotationally invariant: the radial rule applies to %s", v->tag);
    memcpy(out->value, record.value, sizeof(out->value));
    memcpy(out->error, record.error, sizeof(out->error));
    double j_a = NAN, j_b = NAN, p = NAN;
    const double c1p_re = v->c1_re * cos(v->gauge) - v->c1_im * sin(v->gauge);
    const double c1p_im = v->c1_re * sin(v->gauge) + v->c1_im * cos(v->gauge);
    out->analytic_c = cum_analytic_coulomb(v->c0, c1p_re, c1p_im, &j_a, &j_b, &p);
    out->ran = 1;

    for (int k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k)
        CHECK(isfinite(record.error[k]) && fabs(record.value[k] - expected[k]) <= 1e-10 + 8.0 * record.error[k],
              "%s channel %d: field %.15g, independent reference %.15g, estimate %.2e", v->tag, k,
              record.value[k], expected[k], record.error[k]);
    CHECK(fabs(record.value[AIM_H5_4C_FIELD_C_VOLUME] - out->analytic_c) <= 1e-10 &&
              fabs(record.value[AIM_H5_4C_FIELD_C_ENDPOINT] - out->analytic_c) <= 1e-10,
          "%s Coulomb pair energy %.15g (endpoint %.15g) vs the radial known answer %.15g (J_A %.12g, J_B %.12g, P %.12g)",
          v->tag, record.value[AIM_H5_4C_FIELD_C_VOLUME], record.value[AIM_H5_4C_FIELD_C_ENDPOINT], out->analytic_c,
          j_a, j_b, p);
    CHECK(fabs(record.native_host_minus_aim[2]) < 1e-9 &&
              fabs(record.field_E_dcb - record.reference_E_dcb) < 1e-8,
          "%s field energy %.15g closes on the DCB reference %.15g", v->tag, record.field_E_dcb, record.reference_E_dcb);
    printf("%s: C_volume=%.12f analytic=%.12f G_volume=%.12e R_volume=%.12e Breit_volume=%.12e E_DCB=%.12f (J_A=%.10f J_B=%.10f P=%.10f)\n",
           v->tag, record.value[AIM_H5_4C_FIELD_C_VOLUME], out->analytic_c, record.value[AIM_H5_4C_FIELD_G_VOLUME],
           record.value[AIM_H5_4C_FIELD_R_VOLUME], record.value[AIM_H5_4C_FIELD_B_VOLUME], record.field_E_dcb,
           j_a, j_b, p);
#ifdef AIM_CLI_BIN_PATH
    char cli_output[65536];
    const int cli_status = aim_test_4c_verify_audit(h5, cli_output, sizeof(cli_output));
    CHECK(cli_status == 0 && strstr(cli_output, "bie_partition=punctured_maxwell_field") &&
              strstr(cli_output, "field_energy_closure=passed") && strstr(cli_output, "native_terms=passed") &&
              strstr(cli_output, "status=passed"),
          "CLI audit of %s: partition, closure, native terms and status (rc=%d): %s", v->tag, cli_status, cli_output);
#endif
    (void)remove(bound);
    (void)remove(h5);
    return 1;
}

int main(void)
{
    if (!aim_has_hdf5()) {
        aim_test_skip("the cumulant field route runs through the HDF5 project");
        return aim_test_status(0);
    }
    cum_gauss_legendre();
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "create the context");
    if (!ctx) return 1;

    enum { PLUS, MINUS, GAUGE, ZERO, N_VARIANTS };
    const cum_variant variants[N_VARIANTS] = {
        {"plus", 0.8, 0.6, 0.0, 0.0},
        {"minus", 0.8, -0.6, 0.0, 0.0},
        {"gauge", 0.8, 0.6 * cos(-0.7), 0.6 * sin(-0.7), 0.7},
        {"zero", 1.0, 0.0, 0.0, 0.0}
    };
    outcome out[N_VARIANTS];
    for (int i = 0; i < N_VARIANTS; ++i) (void)run_variant(ctx, &variants[i], &out[i]);

    if (out[PLUS].ran && out[MINUS].ran && out[GAUGE].ran && out[ZERO].ran) {
        /* The same physical state in a rotated gauge has the same pair energies in every channel. */
        for (int k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k)
            CHECK(fabs(out[GAUGE].value[k] - out[PLUS].value[k]) <=
                      1e-10 + 8.0 * (out[GAUGE].error[k] + out[PLUS].error[k]),
                  "gauge invariance of channel %d: %.15g vs %.15g", k, out[GAUGE].value[k], out[PLUS].value[k]);
        /* Same 1-RDM, reversed pair-transfer elements: the one-body channels are identical and every pair channel
         * moves by exactly what the independent contraction says the cumulant contributes. */
        for (int k = 0; k <= AIM_H5_4C_FIELD_VNE_FIELD; ++k)
            CHECK(fabs(out[PLUS].value[k] - out[MINUS].value[k]) < 1e-11, "one-body channel %d does not see the cumulant", k);
        for (int k = AIM_H5_4C_FIELD_C_ENDPOINT; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
            const double field_delta = out[PLUS].value[k] - out[MINUS].value[k];
            const double ref_delta = out[PLUS].expected[k] - out[MINUS].expected[k];
            CHECK(fabs(field_delta - ref_delta) <= 1e-10 + 8.0 * (out[PLUS].error[k] + out[MINUS].error[k]),
                  "pair-transfer contribution to channel %d: field %.12e, reference %.12e", k, field_delta, ref_delta);
            printf("pair-transfer contribution to channel %d: field %+.12e reference %+.12e\n", k, field_delta, ref_delta);
        }
        const int moving[6] = {AIM_H5_4C_FIELD_C_VOLUME, AIM_H5_4C_FIELD_G_VOLUME, AIM_H5_4C_FIELD_R_VOLUME,
                               AIM_H5_4C_FIELD_B_VOLUME, AIM_H5_4C_FIELD_C_ENDPOINT, AIM_H5_4C_FIELD_B_ENDPOINT};
        for (int i = 0; i < 6; ++i)
            CHECK(fabs(out[PLUS].value[moving[i]] - out[MINUS].value[moving[i]]) > 1e-8,
                  "the cumulant moves channel %d by %.3e", moving[i],
                  out[PLUS].value[moving[i]] - out[MINUS].value[moving[i]]);
        /* The analytic difference of the Coulomb channel: 12 c0 c1 P. */
        CHECK(fabs((out[PLUS].value[AIM_H5_4C_FIELD_C_VOLUME] - out[MINUS].value[AIM_H5_4C_FIELD_C_VOLUME]) -
                   (out[PLUS].analytic_c - out[MINUS].analytic_c)) <= 1e-10,
              "the Coulomb pair-transfer difference follows 12 c0 c1 P");
        /* c1 = 0: the determinant |A+ A-| with an identically zero cumulant. */
        double j_a = NAN;
        (void)cum_analytic_coulomb(1.0, 0.0, 0.0, &j_a, NULL, NULL);
        CHECK(fabs(out[ZERO].value[AIM_H5_4C_FIELD_C_VOLUME] - j_a) <= 1e-10,
              "zero cumulant: the Coulomb energy of the determinant is J_A = %.15g, got %.15g", j_a,
              out[ZERO].value[AIM_H5_4C_FIELD_C_VOLUME]);
    }
    aim_ctx_destroy(ctx);
    return aim_test_status(failed ? 1 : 0);
}
