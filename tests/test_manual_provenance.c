/*
 * test_manual_provenance.c — Strict No-Stale-Values Provenance CTest Oracle
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "../manual/aim_manual_sha256.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

static char *read_text_alloc(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return NULL; }
    long sz = ftell(fp);
    if (sz < 0 || (uintmax_t)sz >= SIZE_MAX || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return NULL; }
    char *buf = (char *)malloc((size_t)sz + 1u);
    if (!buf) { fclose(fp); return NULL; }
    size_t nr = fread(buf, 1u, (size_t)sz, fp);
    int failed = nr != (size_t)sz || ferror(fp);
    if (fclose(fp) != 0 || failed) { free(buf); return NULL; }
    buf[nr] = '\0';
    return buf;
}

int main(int argc, char **argv)
{
    const char *src_root = (argc >= 2) ? argv[1] : ".";
    const char *prov_json = (argc >= 3) ? argv[2] : "manual/generated/provenance.json";

    char reference[65];
    if (argc < 4 || aim_sha256_file_hex(argv[3], reference) != 0 ||
        !expect(strcmp(reference, "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad") == 0,
                "SHA-256 matches the published abc test vector")) return 1;

    char *pj = read_text_alloc(prov_json);
    if (!expect(pj != NULL, "load generated/provenance.json (run aim_manual_gen target first)")) return 1;

    /* The public site fetches the full snapshot manifest; its entries include wasm/aim.wasm. */
    char playground_fp[2048];
    int playground_n = snprintf(playground_fp, sizeof(playground_fp), "%s/docs/playground.html", src_root);
    if (playground_n < 0 || (size_t)playground_n >= sizeof(playground_fp)) { free(pj); return 1; }
    char *playground = read_text_alloc(playground_fp);
    if (!expect(playground != NULL, "load browser analyzer page")) { free(pj); return 1; }
    if (!expect(strstr(playground,
                       "const manifestUrl=external?assetRoot+\"SHA256SUMS\":\"assets/SHA256SUMS\";") != NULL &&
                strstr(playground,
                       "fetch(assetRoot+\"wasm/aim.wasm?sha256=\"+match[1],{integrity})") != NULL &&
                strstr(playground, "fetch(assets+\"assets/SHA256SUMS\")") == NULL,
                "browser analyzer selects the root manifest for external snapshots and the local manifest for hosted builds")) {
        free(playground);
        free(pj);
        return 1;
    }
    if (!expect(strstr(playground, "<label for=\"molecule\">") != NULL &&
                strstr(playground, "<select id=\"molecule\">") != NULL &&
                strstr(playground, "sums.match(/^([a-f0-9]{64})  assets\\/molecules\\/index\\.json$/m)") != NULL &&
                strstr(playground, "fetch(menuBase+path+\"?sha256=\"+hex,{integrity:toIntegrity(hex)})") != NULL &&
                strstr(playground, "That basis is not for chemistry") != NULL &&
                strstr(playground, "data-preset") == NULL,
                "browser analyzer offers the molecule menu with verified files and marks the built-in basis")) {
        free(playground);
        free(pj);
        return 1;
    }
    free(playground);

    /* 1. Verify cryptographic SHA-256 digests of canonical source files match live tree */
    const char *rels[3] = {
        "cmake/aim_qc_programs.cmake",
        "schemas/selectors.json",
        "include/aim.h"
    };
    const char *keys[] = {"cmake_qc_programs", "selectors_json", "aim_h"};
    for (int i = 0; i < 3; ++i) {
        char fp[2048], hex[65], entry[128];
        int n = snprintf(fp, sizeof(fp), "%s/%s", src_root, rels[i]);
        if (n < 0 || (size_t)n >= sizeof(fp)) { free(pj); return 1; }
        if (!expect(aim_sha256_file_hex(fp, hex) == 0, "compute live SHA-256")) { free(pj); return 1; }
        snprintf(entry, sizeof(entry), "\"%s\": \"%s\"", keys[i], hex);
        if (!expect(strstr(pj, entry) != NULL, "provenance.json SHA-256 matches live source file (no stale values)")) {
            fprintf(stderr, "MISMATCH for %s (live=%s)\n", fp, hex);
            free(pj);
            return 1;
        }
    }

    /* 2. Verify live selector and operator counts match provenance.json */
    char needle[128];
    snprintf(needle, sizeof(needle), "\"n_selectors\": %d,", (int)aim_selector_count());
    if (!expect(strstr(pj, needle) != NULL, "n_selectors matches live aim_selector_count()")) { free(pj); return 1; }
    snprintf(needle, sizeof(needle), "\"n_int_operators\": %d,", (int)aim_ints_operator_count());
    if (!expect(strstr(pj, needle) != NULL, "n_int_operators matches live aim_ints_operator_count()")) { free(pj); return 1; }
    snprintf(needle, sizeof(needle), "\"n_parameters\": %d,", (int)aim_param_count());
    if (!expect(strstr(pj, needle) != NULL, "n_parameters matches live aim_param_count()")) { free(pj); return 1; }

    /* 3. Recompute live H2 sum_N benchmark and confirm provenance.json is up to date */
    const char *p_sum = strstr(pj, "\"h2_sum_N\":");
    if (!expect(p_sum != NULL, "find h2_sum_N in provenance.json")) { free(pj); return 1; }
    const char *value = p_sum + strlen("\"h2_sum_N\":");
    char *end = NULL;
    double logged_h2_sum_N = strtod(value, &end);
    if (end == value || *end != ',' || !isfinite(logged_h2_sum_N)) { free(pj); return 1; }

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    const double Z_h2[2] = {1.0, 1.0};
    const double xyz_h2[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    aim_wfn *w_h2 = aim_wfn_from_geometry(ctx, 2, Z_h2, xyz_h2, 0, 0, NULL);
    if (!ctx || !w_h2) { aim_wfn_destroy(w_h2); aim_ctx_destroy(ctx); free(pj); return 1; }
    aim_cp_search_options copt;
    memset(&copt, 0, sizeof(copt));
    copt.box_margin = 4.0;
    copt.rho_floor = 1e-6;
    aim_basin_flow_options fopt = {1e-10, 1e-7, 5e-4, 256, 512};
    aim_basin_flow_result b_h2[4];
    aim_density_basins_report drep_h2;
    memset(&drep_h2, 0, sizeof(drep_h2));
    int32_t rc = aim_integrate_density_basins_flow(ctx, w_h2, &copt, &fopt, 4, b_h2, &drep_h2);
    if (!expect(rc == AIM_OK &&
                fabs(drep_h2.sum_N - logged_h2_sum_N) < 1e-7,
                "live H2 sum_N matches manual provenance.json within 1e-7")) {
        aim_wfn_destroy(w_h2);
        aim_ctx_destroy(ctx);
        free(pj);
        return 1;
    }

    aim_wfn_destroy(w_h2);
    aim_ctx_destroy(ctx);
    free(pj);
    printf("PASS: Manual provenance & SHA-256 digests verified with zero stale values.\n");
    return 0;
}
