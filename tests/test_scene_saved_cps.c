/*
 * test_scene_saved_cps.c — Exact retention and refusal behavior for completed-project scene topology.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif
#ifndef AIM_CLI_BIN_PATH
#define AIM_CLI_BIN_PATH ""
#define AIM_SCENE_SAVED_CPS_CLI_AVAILABLE 0
#else
#define AIM_SCENE_SAVED_CPS_CLI_AVAILABLE 1
#endif

static int fail(const char *message)
{
    fprintf(stderr, "FAIL: %s\n", message);
    return 1;
}

static int write_scene_metadata(
    const char *h5_spec, const char *eval_mode, const char *effective_id, const char *representation_id)
{
    int ok = 0;
    aim_h5_io_lock();
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_rw_locked(
        h5_spec, "aim", &fid, &mol, &close_mol, &open_rc);
    if (g_aim >= 0) {
        hid_t g_selector = aim_h5_h5_group_open_opt(g_aim, "selector");
        if (g_selector < 0) g_selector = aim_h5_h5_group_create(g_aim, "selector");
        ok = g_selector >= 0 &&
             aim_h5_h5_replace_str_scalar(g_aim, "status", "completed") &&
             aim_h5_h5_replace_str_scalar(g_aim, "eval_mode", eval_mode) &&
             aim_h5_h5_replace_str_scalar(g_selector, "effective_id", effective_id) &&
             aim_h5_h5_replace_str_scalar(g_selector, "representation_id", representation_id);
        if (g_selector >= 0) H5Gclose(g_selector);
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_io_unlock();
    return ok;
}

static int cli_scene_cp_override_uses_fresh_search(const char *h5_spec, const char *json_path)
{
#if defined(_WIN32) || !AIM_SCENE_SAVED_CPS_CLI_AVAILABLE
    (void)h5_spec;
    (void)json_path;
    return 1;
#else
    char command[2048];
    int n = snprintf(command, sizeof(command),
                     "\"%s\" scene \"%s\" --format json --out \"%s\" --scene-layers 1 --cp-max-rounds 6",
                     AIM_CLI_BIN_PATH, h5_spec, json_path);
    if (n < 0 || (size_t)n >= sizeof(command) || system(command) != 0) return 0;
    FILE *fp = fopen(json_path, "rb");
    if (!fp) return 0;
    char text[65536];
    size_t length = fread(text, 1u, sizeof(text) - 1u, fp);
    int read_ok = !ferror(fp) && length < sizeof(text) - 1u;
    if (fclose(fp) != 0) read_ok = 0;
    text[length] = '\0';
    return read_ok && strstr(text, "\"cps\":[") != NULL && strstr(text, "1234.125") == NULL;
#endif
}

int main(void)
{
    const double z[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    const int32_t shell_atom[2] = {0, 1};
    const int32_t shell_l[2] = {0, 0};
    const int32_t shell_nprim[2] = {1, 1};
    const double exponents[2] = {1.0, 1.0};
    const double coeffs[2] = {1.0, 1.0};
    const double occupations[1] = {2.0};
    const double orbital_coeffs[2] = {0.7, 0.7};
    aim_wfn *wfn = aim_wfn_create_gto(2, z, xyz, 2, shell_atom, shell_l, shell_nprim,
                                      exponents, coeffs, 0, 1, 1, occupations, orbital_coeffs);
    if (!wfn) return fail("create minimal scene wavefunction");

    char path[512], spec[544], json_path[560];
    int n = snprintf(path, sizeof(path), "%s/scene_saved_cps.aimh5", AIM_BINARY_DIR);
    if (n < 0 || (size_t)n >= sizeof(path)) {
        aim_wfn_destroy(wfn);
        return fail("format H5 path");
    }
    n = snprintf(spec, sizeof(spec), "%s#root", path);
    if (n < 0 || (size_t)n >= sizeof(spec)) {
        aim_wfn_destroy(wfn);
        return fail("format H5 molecule spec");
    }
    n = snprintf(json_path, sizeof(json_path), "%s/scene_saved_cps_override.json", AIM_BINARY_DIR);
    if (n < 0 || (size_t)n >= sizeof(json_path)) {
        aim_wfn_destroy(wfn);
        return fail("format CP-override CLI scene path");
    }
    remove(path);
    remove(json_path);
    if (aim_h5_project_create(path, "Saved scene CP retention") != AIM_OK ||
        aim_h5_add_wfn_molecule(path, "root", wfn, "H2") != AIM_OK) {
        aim_wfn_destroy(wfn);
        remove(path);
        return fail("create H5 project with selected WFN");
    }

    /* Deliberately distinctive transport fixtures: this checks that the scene consumes the saved records verbatim,
     * not that these records are critical points of the small test wavefunction. */
    const int32_t signatures[5] = {-3, -3, -1, -1, 1};
    const int32_t types[5] = {AIM_CP_ATTRACTOR, AIM_CP_ATTRACTOR, AIM_CP_BOND, AIM_CP_BOND, AIM_CP_RING};
    aim_cp cps[5];
    memset(cps, 0, sizeof(cps));
    for (int32_t i = 0; i < 5; ++i) {
        cps[i].xyz[0] = 1234.125 + (double)i;
        cps[i].xyz[1] = -2345.375 + (double)i;
        cps[i].xyz[2] = 3456.625 - (double)i;
        cps[i].rho = 0.2 + 0.1 * (double)i;
        cps[i].grad_norm = 0.0;
        cps[i].hess_eig[0] = -3.0;
        cps[i].hess_eig[1] = signatures[i] == -3 ? -1.0 : signatures[i] == -1 ? -1.0 : 1.0;
        cps[i].hess_eig[2] = signatures[i] == -3 ? -0.5 : 1.0;
        cps[i].laplacian = -3.0;
        cps[i].krawczyk_radius = 1e-8;
        cps[i].rank = 3;
        cps[i].signature = signatures[i];
        cps[i].type = types[i];
        cps[i].local_test_passed = 1;
    }
    aim_cp_search_report report;
    memset(&report, 0, sizeof(report));
    report.n_found = 5;
    report.n_written = 5;
    report.counts_nbrc[0] = 2;
    report.counts_nbrc[1] = 2;
    report.counts_nbrc[2] = 1;
    report.euler = 1;
    if (aim_h5_write_topology(spec, 5, cps, &report) != AIM_OK ||
        !write_scene_metadata(spec, "exact", "rho", "scalar")) {
        aim_wfn_destroy(wfn);
        remove(path);
        return fail("write complete saved topology report and evaluator metadata");
    }

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 1);
    if (!ctx) {
        aim_wfn_destroy(wfn);
        remove(path);
        return fail("create scene context");
    }
    aim_scene scene;
    ctx->scene_saved_topology_spec = spec;
    int32_t rc = aim_scene_build(ctx, wfn, "saved CP retention fixture", AIM_SCENE_INCLUDE_CPS, &scene);
    ctx->scene_saved_topology_spec = NULL;
    int exact = rc == AIM_OK && scene.n_cps == 5;
    if (exact) {
        for (int32_t i = 0; i < 5; ++i) {
            if (scene.cps[i].signature != cps[i].signature || scene.cps[i].rank != cps[i].rank ||
                scene.cps[i].rho != cps[i].rho ||
                memcmp(scene.cps[i].xyz, cps[i].xyz, sizeof(cps[i].xyz)) != 0) {
                exact = 0;
                break;
            }
        }
    }
    if (rc == AIM_OK) aim_scene_free(&scene);
    if (!exact) {
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        remove(path);
        return fail("scene preserves every saved CP in stored order and coordinates");
    }

    report.n_written = 4;
    if (aim_h5_write_topology(spec, 5, cps, &report) != AIM_OK ||
        !write_scene_metadata(spec, "exact", "J0_space", "dirac_4c")) {
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        remove(path);
        return fail("write incompatible field with incomplete topology fixture");
    }
    aim_cp *fallback_cps = NULL;
    int32_t fallback_n = -1, fallback_saved = -1, fallback_mode = -1, fallback_pauli = -1;
    rc = aim_h5_read_completed_scene_topology(
        spec, &fallback_cps, &fallback_n, &fallback_saved, &fallback_mode, &fallback_pauli);
    if (rc != AIM_OK || fallback_cps || fallback_n != 0 || fallback_saved != 0) {
        free(fallback_cps);
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        remove(path);
        return fail("incompatible J0 topology keeps the ordinary scene path before rho report validation");
    }
    if (!write_scene_metadata(spec, "exact", "rho", "scalar")) {
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        remove(path);
        return fail("restore compatible rho metadata for incomplete report refusal");
    }
#if !defined(_WIN32) && AIM_SCENE_SAVED_CPS_CLI_AVAILABLE
    if (!cli_scene_cp_override_uses_fresh_search(spec, json_path)) {
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        remove(path);
        remove(json_path);
        return fail("normal CLI honors explicit CP-search override instead of reusing an incomplete saved report");
    }
#endif
    ctx->scene_saved_topology_spec = spec;
    rc = aim_scene_build(ctx, wfn, "incomplete saved CP report", AIM_SCENE_INCLUDE_CPS, &scene);
    ctx->scene_saved_topology_spec = NULL;
    if (rc != AIM_ERR_CONVERGE) {
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        remove(path);
        return fail("refuse a saved CP report whose written count is incomplete");
    }

    aim_ctx_destroy(ctx);
    aim_wfn_destroy(wfn);
    remove(path);
    remove(json_path);
    puts("PASS: completed H5 scenes retain complete saved CP records and refuse incomplete reports");
    return 0;
}
