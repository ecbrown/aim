#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

/*
 * test_4c_axial_meridian.c -- the axial meridian route of the four-component field partition
 *
 * H2 (D-infinity-h) through the public project route twice, with the single certified axial meridian and with the full azimuthal cubature
 * (AIM_4C_AXIAL_MERIDIAN=off): the regions and the closure agree to the integration tolerance and the meridian needs a small part of the points.
 * The certificate of continuous axial symmetry is exercised directly: it passes about the molecular axis and refuses a transverse axis,
 * a bent molecule (water), a two-centre state whose spinors are tilted off the axis (invariant under no rotation about it) and a correlated
 * pair density.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"
#include "aim_test_threads.h"
#ifdef AIM_CLI_BIN_PATH
#  include "aim_test_4c_field_cli.h"
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_BINARY_DIR
#  define AIM_BINARY_DIR "."
#endif

static int failed;
#define CHECK(ok, ...)                                         \
    do {                                                       \
        if (!(ok)) {                                           \
            fprintf(stderr, "FAIL line %d: ", __LINE__);       \
            fprintf(stderr, __VA_ARGS__);                      \
            fputc('\n', stderr);                               \
            failed = 1;                                        \
        }                                                      \
    } while (0)

#if defined(_WIN32)
static int test_setenv(const char *name, const char *value) { return _putenv_s(name, value); }
static void test_unsetenv(const char *name) { (void)_putenv_s(name, ""); }
#else
static int test_setenv(const char *name, const char *value) { return setenv(name, value, 1); }
static void test_unsetenv(const char *name) { (void)unsetenv(name); }
#endif

enum { MAX_REGIONS = 8 };

typedef struct run_result {
    aim_h5_4c_field_record record;
    aim_h5_4c_adaptive_region regions[MAX_REGIONS];
    int32_t n_regions;
    char path[1024];
} run_result;

static int run_project(const char *wfx, const char *tag, run_result *out)
{
    memset(out, 0, sizeof(*out));
    const int n = snprintf(out->path, sizeof(out->path), "%s/test_4c_axial_meridian_%s.aimh5", AIM_BINARY_DIR, tag);
    if (n <= 0 || (size_t)n >= sizeof(out->path)) return 0;
    (void)remove(out->path);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    if (!ctx) return 0;
    int32_t rc = aim_wfx_to_h5(wfx, out->path);
    CHECK(rc == AIM_OK, "convert %s (%d)", wfx, (int)rc);
    if (rc == AIM_OK) rc = aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);
    int32_t n_cps = 0, n_atoms = 0;
    if (rc == AIM_OK) rc = aim_h5_run_project(ctx, out->path, AIM_H5_BIE_AUTO, 0, &n_cps, &n_atoms);
    CHECK(rc == AIM_OK && n_atoms == 2, "field project of H2 [%s] (rc=%d rows=%d): %s", tag, (int)rc, (int)n_atoms, aim_last_error_detail());
    aim_ctx_destroy(ctx);
    if (rc != AIM_OK) return 0;
    rc = aim_h5_read_4c_field_record(out->path, &out->record);
    CHECK(rc == AIM_OK, "read the field record [%s] (%d)", tag, (int)rc);
    if (rc != AIM_OK) return 0;
    rc = aim_h5_read_4c_field_regions(out->path, MAX_REGIONS, out->regions, &out->n_regions);
    CHECK(rc == AIM_OK && out->n_regions == 2, "read the regions [%s] (rc=%d n=%d)", tag, (int)rc, (int)out->n_regions);
    return rc == AIM_OK && out->n_regions == 2;
}

static void axis_of_atoms(const aim_wfx_4c_density *d, double axis[3], double com[3])
{
    double len = 0.0;
    for (int k = 0; k < 3; ++k) {
        axis[k] = d->atom_xyz[3 + k] - d->atom_xyz[k];
        com[k] = 0.5 * (d->atom_xyz[3 + k] + d->atom_xyz[k]);
        len += axis[k] * axis[k];
    }
    len = sqrt(len);
    for (int k = 0; k < 3; ++k) axis[k] /= len;
}

static int close_to(double got, double want, double tol) { return fabs(got - want) <= tol; }

/* a group that only claims what the route asks of its candidate: linear along `axis` through `com`, two operations (the identity and a second) */
static void claim_axial_group(aim_sym_group *g, aim_sym_op ops[2], const double axis[3], const double com[3])
{
    memset(g, 0, sizeof(*g));
    memset(ops, 0, 2u * sizeof(*ops));
    ops[0].R[0] = ops[0].R[4] = ops[0].R[8] = 1.0;
    ops[0].det = 1.0;
    ops[0].is_identity = 1;
    ops[1] = ops[0];
    ops[1].is_identity = 0;
    g->n_ops = 2;
    g->ops = ops;
    g->is_linear = 1;
    g->is_axial_exact = 1;
    memcpy(g->com, com, sizeof(g->com));
    memcpy(g->linear_dir, axis, sizeof(g->linear_dir));
    g->geom_tol = 1e-7;
    g->site_tol = 1e-6;
    g->state_tol = 1e-8;
}

/* the two layers of the certificate that the regional driver runs (the 1-RDM, the integrand at the probe points) on states of known symmetry,
 * each layer alone: the decision logic is what is under test, not only the rotation machinery below it */
static void certificate_layers(void)
{
    const aim_sym_tols tols = {.geom_tol = 1e-7, .field_tol = 1e-8, .state_tol = 1e-8, .site_tol = 1e-6};
    int32_t status = AIM_OK;
    aim_wfx_4c_density *h2 = aim_wfx_4c_density_load_project_state(AIM_SOURCE_DIR "/tests/data/h2_dc_4c_dirac.wfx", &status);
    CHECK(h2 != NULL && status == AIM_OK, "H2 loads for the layers (%d)", (int)status);
    if (h2) {
        double axis[3], com[3];
        axis_of_atoms(h2, axis, com);
        aim_4c_field_plan plan;
        memset(&plan, 0, sizeof(plan));
        CHECK(aim_4c_field_plan_init(&plan, h2) == AIM_OK, "H2 field plan");
        aim_sym_group g;
        aim_sym_op ops[2];
        claim_axial_group(&g, ops, axis, com);
        aim_4c_axial_cert cert;
        aim_4c_regional_axial_state_cert(&plan, &g, &tols, &cert);
        CHECK(cert.ok == 1 && cert.res_leak <= 1e-10, "H2 about its axis: ok %d (%s)", (int)cert.ok, cert.reason);
        CHECK(aim_4c_regional_axial_probe(&plan, &g, h2->atom_xyz) == 1, "the H2 integrand is invariant about its axis at the nucleus");
        /* a state tolerance above 1e-8 does not loosen it: the residuals are held to min(state_tol, 1e-8) */
        const aim_sym_tols loose = {.geom_tol = 1e-7, .field_tol = 1e-3, .state_tol = 1e-3, .site_tol = 1e-6};
        aim_4c_regional_axial_state_cert(&plan, &g, &loose, &cert);
        CHECK(cert.ok == 1 && cert.tolerance == 1e-8, "the tolerance of the certificate is capped at 1e-8 (%.1e)", cert.tolerance);
        aim_4c_regional_axial_state_cert(&plan, &g, NULL, &cert);
        CHECK(cert.ok == 0 && strstr(cert.reason, "no certified") != NULL, "no symmetry state: '%s'", cert.reason);
        /* a transverse axis claimed for the same state: the 1-RDM test cannot even map the basis, and the integrand differs at the probes */
        double u[3] = {1.0, 0.0, 0.0}, t[3];
        if (fabs(axis[0]) > 0.9) { u[0] = 0.0; u[1] = 1.0; }
        t[0] = axis[1] * u[2] - axis[2] * u[1];
        t[1] = axis[2] * u[0] - axis[0] * u[2];
        t[2] = axis[0] * u[1] - axis[1] * u[0];
        const double tn = sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
        for (int k = 0; k < 3; ++k) t[k] /= tn;
        claim_axial_group(&g, ops, t, com);
        aim_4c_regional_axial_state_cert(&plan, &g, &tols, &cert);
        CHECK(cert.ok == 0 && cert.reason[0], "H2 about a transverse axis is certified (%s)", cert.reason);
        /* at the pivot the rotation fixes the origin, so the field IS evaluated, and it differs: 0; at an atom (0.7 bohr off that axis) the
         * rotation moves the origin and nothing is evaluated: -1, which is a different refusal and is told apart */
        CHECK(aim_4c_regional_axial_probe(&plan, &g, com) == 0, "the H2 integrand is declared invariant about a transverse axis");
        CHECK(aim_4c_regional_axial_probe(&plan, &g, h2->atom_xyz) == -1, "an origin off the axis is not told apart from a difference of the field");
        /* the cap at 1e-8 decides: an axis tilted by 1e-5 rad (the atoms 1.4e-5 bohr off it, within the matching tolerance given here) leaves the
         * 1-RDM with a residual between 1e-8 and the loose state tolerance 1e-3, which that tolerance alone would admit */
        {
            double tilted[3] = {axis[0] + 1e-5 * u[0], axis[1] + 1e-5 * u[1], axis[2] + 1e-5 * u[2]};
            const double tl = sqrt(tilted[0] * tilted[0] + tilted[1] * tilted[1] + tilted[2] * tilted[2]);
            for (int k = 0; k < 3; ++k) tilted[k] /= tl;
            claim_axial_group(&g, ops, tilted, com);
            g.geom_tol = 1e-3;
            const aim_sym_tols loose_tilt = {.geom_tol = 1e-3, .field_tol = 1e-3, .state_tol = 1e-3, .site_tol = 1e-3};
            aim_4c_regional_axial_state_cert(&plan, &g, &loose_tilt, &cert);
            CHECK(cert.ok == 0 && cert.res_leak > 1e-8 && cert.res_leak < 1e-3 && cert.tolerance == 1e-8,
                  "a residual %.2e between 1e-8 and the state tolerance 1e-3: ok %d, tolerance %.1e (%s)", cert.res_leak, (int)cert.ok, cert.tolerance,
                  cert.reason);
            printf("axis tilted by 1e-5 rad: leakage %.2e, refused at the 1e-8 cap although the state tolerance is 1e-3\n", cert.res_leak);
        }
        aim_4c_field_plan_free(&plan);
        aim_wfx_4c_density_destroy(h2);
    }
    status = AIM_OK;
    aim_wfx_4c_density *pair = aim_wfx_4c_density_load_state(AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", 1, "CI_UNRELAXED", &status);
    CHECK(pair != NULL && status == AIM_OK, "the tilted state loads for the layers (%d)", (int)status);
    if (pair) {
        double axis[3], com[3], len = 0.0;
        for (int k = 0; k < 3; ++k) {
            axis[k] = pair->atom_xyz[3 + k] - pair->atom_xyz[k];
            com[k] = pair->atom_xyz[k];
            len += axis[k] * axis[k];
        }
        len = sqrt(len);
        for (int k = 0; k < 3; ++k) axis[k] /= len;
        aim_4c_field_plan plan;
        memset(&plan, 0, sizeof(plan));
        CHECK(aim_4c_field_plan_init(&plan, pair) == AIM_OK, "tilted field plan");
        aim_sym_group g;
        aim_sym_op ops[2];
        claim_axial_group(&g, ops, axis, com);
        aim_4c_axial_cert cert;
        aim_4c_regional_axial_state_cert(&plan, &g, &tols, &cert);
        CHECK(cert.ok == 0 && strstr(cert.reason, "not invariant") != NULL, "the tilted state is certified: ok %d (%s)", (int)cert.ok, cert.reason);
        CHECK(aim_4c_regional_axial_probe(&plan, &g, pair->atom_xyz) == 0, "the tilted integrand is declared invariant at the probes (or not evaluated)");
        printf("tilted two-centre state: the 1-RDM layer refuses (%s); the probe layer refuses too\n", cert.reason);
        aim_4c_field_plan_free(&plan);
        aim_wfx_4c_density_destroy(pair);
    }
}

int main(void)
{
    test_unsetenv("AIM_4C_AXIAL_MERIDIAN");
    const char *h2_wfx = AIM_SOURCE_DIR "/tests/data/h2_dc_4c_dirac.wfx";

    /* ---- the certificate of continuous axial symmetry, directly ---- */
    int32_t status = AIM_OK;
    aim_wfx_4c_density *h2 = aim_wfx_4c_density_load_project_state(h2_wfx, &status);
    CHECK(h2 != NULL && status == AIM_OK, "H2 loads (%d)", (int)status);
    if (h2) {
        double axis[3], com[3];
        axis_of_atoms(h2, axis, com);
        aim_sym_spinor_report rep;
        char why[200];
        int32_t rc = aim_sym_spinor_axial_check(h2, axis, com, 1e-6, 1e-8, &rep, why, sizeof(why));
        CHECK(rc == AIM_OK && rep.closed && rep.res_leak <= 1e-10 && rep.res_occupation <= 1e-10,
              "H2 about its axis: rc %d closed %d leakage %.2e commutator %.2e (%s)", (int)rc, (int)rep.closed, rep.res_leak,
              rep.res_occupation, why);
        printf("H2 axial certificate about the molecular axis: leakage %.2e, commutator %.2e\n", rep.res_leak, rep.res_occupation);
        /* a transverse axis through the same pivot: the state is not invariant under a rotation about it */
        double u[3] = {1.0, 0.0, 0.0}, t[3];
        if (fabs(axis[0]) > 0.9) { u[0] = 0.0; u[1] = 1.0; }
        t[0] = axis[1] * u[2] - axis[2] * u[1];
        t[1] = axis[2] * u[0] - axis[0] * u[2];
        t[2] = axis[0] * u[1] - axis[1] * u[0];
        const double tn = sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
        for (int k = 0; k < 3; ++k) t[k] /= tn;
        rc = aim_sym_spinor_axial_check(h2, t, com, 1e-6, 1e-8, &rep, why, sizeof(why));
        /* the atoms are not on that axis, so the rotation does not map the basis onto itself: the refusal is by the basis, with the reason named */
        CHECK(rc == AIM_ERR_UNSUPPORTED && why[0] != '\0', "H2 about a transverse axis: rc %d leakage %.2e commutator %.2e (%s)", (int)rc, rep.res_leak,
              rep.res_occupation, why);
        printf("H2 axial certificate about a transverse axis: refused (rc %d, leakage %.2e, commutator %.2e)\n", (int)rc, rep.res_leak, rep.res_occupation);
        /* a correlated pair density is outside what the 1-RDM test can speak for */
        h2->has_active_2rdm = 1;
        rc = aim_sym_spinor_axial_check(h2, axis, com, 1e-6, 1e-8, &rep, why, sizeof(why));
        CHECK(rc == AIM_ERR_UNSUPPORTED && strstr(why, "pair density") != NULL, "a correlated pair density is not refused by name (rc %d): '%s'", (int)rc, why);
        printf("H2 with an active 2-RDM: refused (%s)\n", why);
        h2->has_active_2rdm = 0;
        aim_wfx_4c_density_destroy(h2);
    }
    status = AIM_OK;
    aim_wfx_4c_density *water = aim_wfx_4c_density_load_project_state(AIM_SOURCE_DIR "/tests/data/h2o_4c_dcb_sto3g.wfx", &status);
    CHECK(water != NULL && status == AIM_OK, "water loads (%d)", (int)status);
    if (water) {
        /* a bent molecule is not invariant under a rotation about any axis: the C2 axis of the molecule, the best candidate */
        double axis[3] = {0.0, 0.0, 1.0}, com[3] = {water->atom_xyz[0], water->atom_xyz[1], water->atom_xyz[2]};
        aim_sym_spinor_report rep;
        char why[200];
        const int32_t rc = aim_sym_spinor_axial_check(water, axis, com, 1e-6, 1e-8, &rep, why, sizeof(why));
        CHECK(rc == AIM_ERR_UNSUPPORTED && why[0] != '\0', "water: rc %d leakage %.2e commutator %.2e (%s)", (int)rc, rep.res_leak, rep.res_occupation, why);
        printf("water axial certificate: refused (rc %d, leakage %.2e, commutator %.2e)\n", (int)rc, rep.res_leak, rep.res_occupation);
        aim_wfx_4c_density_destroy(water);
    }
    status = AIM_OK;
    aim_wfx_4c_density *pair = aim_wfx_4c_density_load_state(AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", 1, "CI_UNRELAXED", &status);
    CHECK(pair != NULL && status == AIM_OK, "the tilted two-centre state loads (%d)", (int)status);
    if (pair) {
        /* two centres, so the line through them is the only candidate axis: the basis maps onto itself under the rotation, the tilted spinors do not */
        double axis[3], com[3], len = 0.0;
        for (int k = 0; k < 3; ++k) {
            axis[k] = pair->atom_xyz[3 + k] - pair->atom_xyz[k];
            com[k] = pair->atom_xyz[k];
            len += axis[k] * axis[k];
        }
        len = sqrt(len);
        for (int k = 0; k < 3; ++k) axis[k] /= len;
        aim_sym_spinor_report rep;
        char why[200];
        const int32_t rc = aim_sym_spinor_axial_check(pair, axis, com, 1e-6, 1e-8, &rep, why, sizeof(why));
        CHECK(rc == AIM_OK && rep.closed && rep.res_leak > 1e-3, "the tilted state is declared axially invariant: rc %d leakage %.2e", (int)rc, rep.res_leak);
        printf("tilted two-centre state about the line through its atoms: refused (leakage %.2e)\n", rep.res_leak);
        aim_wfx_4c_density_destroy(pair);
    }

    certificate_layers();

    /* ---- H2 through the public field route: the axial meridian against the full azimuthal cubature ---- */
    static run_result axial, full;
    /* an unknown value of the switch is a refusal of the field partition (AIM_ERR_ARG), not a silent default */
    {
        char bad_path[1024];
        (void)snprintf(bad_path, sizeof(bad_path), "%s/test_4c_axial_meridian_bad.aimh5", AIM_BINARY_DIR);
        (void)remove(bad_path);
        CHECK(test_setenv("AIM_4C_AXIAL_MERIDIAN", "sometimes") == 0, "setenv");
        aim_ctx *bad_ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(bad_ctx != NULL, "context");
        if (bad_ctx) {
            int32_t bad_rc = aim_wfx_to_h5(h2_wfx, bad_path);
            if (bad_rc == AIM_OK) bad_rc = aim_ctx_set_param_str(bad_ctx, "basin.bie_partition", "auto", NULL, 0);
            int32_t n_cps = 0, n_atoms = 0;
            if (bad_rc == AIM_OK) bad_rc = aim_h5_run_project(bad_ctx, bad_path, AIM_H5_BIE_AUTO, 0, &n_cps, &n_atoms);
            CHECK(bad_rc == AIM_ERR_ARG, "AIM_4C_AXIAL_MERIDIAN=sometimes gives status %d, not a refusal (AIM_ERR_ARG)", (int)bad_rc);
            aim_ctx_destroy(bad_ctx);
        }
        (void)remove(bad_path);
        test_unsetenv("AIM_4C_AXIAL_MERIDIAN");
    }
    CHECK(test_setenv("AIM_4C_AXIAL_MERIDIAN", "off") == 0, "setenv");
    const int have_full = run_project(h2_wfx, "full", &full);
    test_unsetenv("AIM_4C_AXIAL_MERIDIAN");
    const int have_axial = run_project(h2_wfx, "axial", &axial);
    if (have_full && have_axial) {
        /* the route is named in the symmetry summary that is stored with the run */
        aim_h5_symmetry_report sym_axial, sym_full;
        memset(&sym_axial, 0, sizeof(sym_axial));
        memset(&sym_full, 0, sizeof(sym_full));
        CHECK(aim_h5_read_symmetry(axial.path, &sym_axial) == AIM_OK && strstr(sym_axial.summary, "route=axial-meridian") != NULL,
              "the stored symmetry summary does not name the axial route: '%s'", sym_axial.summary);
        CHECK(aim_h5_read_symmetry(full.path, &sym_full) == AIM_OK && strstr(sym_full.summary, "route=full-cubature") != NULL &&
              strstr(sym_full.summary, "AIM_4C_AXIAL_MERIDIAN=off") != NULL,
              "the stored symmetry summary does not name the full route and its reason: '%s'", sym_full.summary);
        CHECK(axial.record.closure_verified == 1 && full.record.closure_verified == 1, "closure verified (axial %d, full %d)",
              (int)axial.record.closure_verified, (int)full.record.closure_verified);
        const aim_h5_4c_adaptive_region *a = &axial.regions[0], *f = &full.regions[0];
        CHECK(a->convergence_status == AIM_H5_4C_FIELD_REGION_CONVERGED && f->convergence_status == AIM_H5_4C_FIELD_REGION_CONVERGED,
              "regions converged (axial %d, full %d)", (int)a->convergence_status, (int)f->convergence_status);
        CHECK(a->n_points > 0 && a->n_points * 10 < f->n_points, "the meridian used %lld points, the azimuthal cubature %lld",
              (long long)a->n_points, (long long)f->n_points);
        const double tol = 1e-7;
        CHECK(close_to(a->field.value[AIM_H5_4C_FIELD_N], f->field.value[AIM_H5_4C_FIELD_N], tol), "N %.12f against %.12f",
              a->field.value[AIM_H5_4C_FIELD_N], f->field.value[AIM_H5_4C_FIELD_N]);
        CHECK(close_to(a->field.E_BIE, f->field.E_BIE, tol), "E_BIE %.12f against %.12f", a->field.E_BIE, f->field.E_BIE);
        CHECK(close_to(a->field.V_BIE, f->field.V_BIE, tol), "V_BIE %.12f against %.12f", a->field.V_BIE, f->field.V_BIE);
        CHECK(close_to(a->field.dipole[2], f->field.dipole[2], tol) && fabs(a->field.dipole[0]) <= tol && fabs(a->field.dipole[1]) <= tol,
              "dipole (%.3e, %.3e, %.12f) against %.12f", a->field.dipole[0], a->field.dipole[1], a->field.dipole[2], f->field.dipole[2]);
        for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k)
            CHECK(close_to(a->field.value[k], f->field.value[k], tol * fmax(1.0, fabs(f->field.value[k]))),
                  "value %d: %.12f against %.12f", (int)k, a->field.value[k], f->field.value[k]);
        CHECK(close_to(axial.record.field_E_coulomb, full.record.field_E_coulomb, tol) &&
              close_to(axial.record.field_E_dcg, full.record.field_E_dcg, tol) && close_to(axial.record.field_E_dcb, full.record.field_E_dcb, tol),
              "energies %.12f %.12f %.12f against %.12f %.12f %.12f", axial.record.field_E_coulomb, axial.record.field_E_dcg,
              axial.record.field_E_dcb, full.record.field_E_coulomb, full.record.field_E_dcg, full.record.field_E_dcb);
        printf("H2: axial meridian %lld points, full cubature %lld points; dE_coulomb %.2e, dN %.2e\n", (long long)a->n_points, (long long)f->n_points,
               axial.record.field_E_coulomb - full.record.field_E_coulomb, a->field.value[AIM_H5_4C_FIELD_N] - f->field.value[AIM_H5_4C_FIELD_N]);
#ifdef AIM_CLI_BIN_PATH
        {
            char cli_output[65536];
            const int cli_status = aim_test_4c_verify_audit(axial.path, cli_output, sizeof(cli_output));
            CHECK(cli_status == 0 && strstr(cli_output, "bie_partition=punctured_maxwell_field") && strstr(cli_output, "field_energy_closure=passed") &&
                  strstr(cli_output, "native_terms=passed") && strstr(cli_output, "status=passed"),
                  "CLI audit passes the axial-meridian record (rc=%d): %s", cli_status, cli_output);
        }
#endif
    }
    (void)remove(axial.path);
    (void)remove(full.path);
    if (failed) {
        fprintf(stderr, "test_4c_axial_meridian FAILED\n");
        return 1;
    }
    printf("test_4c_axial_meridian passed\n");
    return 0;
}
