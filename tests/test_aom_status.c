/*
 * test_aom_status.c -- every AOM-derived output carries the current version in its approximation label
 *
 * 0.0.2 ships the AOM, lambda(A), delta(A,B), the AOM quadrupoles, V_xc(A,B), the ring indices and the four-component lambda
 * and delta as approximations: the quadrature of an integrand that is discontinuous at the zero-flux surfaces has no error
 * estimate yet (the adaptive quadrature with one is planned for a later release), and the status says so where the numbers are. This test
 * requires the label
 *
 *   1. in the library: aim_aom_status() and AIM_AOM_STATUS; in the .aimh5 as the attribute "status" of every AOM-derived
 *      dataset, listed by aim_h5_read_aom_status as one entry per quantity group, written by the run (H2: aom_matrices,
 *      localization, delocalization, basin_lambda), by the writers of the other groups (aim_h5_write_aom,
 *      aim_h5_write_localization_and_aromaticity with V_xc(A,B) and a ring, aim_h5_write_bie with the four-component
 *      lambda) and by a four-component run (four_component_aom); absent where the AOM was not computed (--aom off);
 *      in the JSON of the file, as "approximation" with one field per group and "lambda_loc_status" of the basins, and kept
 *      through the JSON round trip;
 *   2. on the command line (modular build): the summary line of aim run, inspect and convert, the run JSON, the nmr-j and
 *      gasscf printouts, and not for a run with --aom off.
 *
 * Numbers are not changed by the label: the values of the run are those of a run before it was added (the AOM tests).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"
#include "aim_test_4c_fixture.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define STATUS "approximate: no error estimate in " AIM_VERSION_STRING

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static char *slurp(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    size_t cap = 1u << 16, n = 0;
    char *buf = (char *)malloc(cap);
    while (buf) {
        const size_t r = fread(buf + n, 1u, cap - n - 1u, fp);
        n += r;
        if (r == 0) break;
        if (n + 1u >= cap) {
            char *nb = (char *)realloc(buf, cap * 2u);
            if (!nb) { free(buf); buf = NULL; break; }
            buf = nb; cap *= 2u;
        }
    }
    fclose(fp);
    if (buf) buf[n] = '\0';
    return buf;
}

static const aim_h5_aom_status_group *find_group(const aim_h5_aom_status_group *g, int32_t n, const char *name)
{
    for (int32_t i = 0; i < n; ++i) if (strcmp(g[i].name, name) == 0) return &g[i];
    return NULL;
}

/* the groups the file holds are exactly `expect` (a comma-separated list, any order), each with the recorded status */
static int check_groups(const char *label, const char *h5, const char *expect)
{
    aim_h5_aom_status_group g[AIM_H5_AOM_STATUS_MAX];
    int32_t n = -1;
    CHECK(aim_h5_read_aom_status(h5, AIM_H5_AOM_STATUS_MAX, g, &n) == AIM_OK, "%s: read the status", label);
    int32_t n_expect = 0;
    char list[256];
    snprintf(list, sizeof(list), "%s", expect);
    for (char *tok = strtok(list, ","); tok; tok = strtok(NULL, ",")) {
        if (!*tok) continue;
        ++n_expect;
        const aim_h5_aom_status_group *f = find_group(g, n, tok);
        CHECK(f != NULL, "%s: the group %s is missing from the file", label, tok);
        CHECK(strcmp(f->status, STATUS) == 0 && f->recorded == 1, "%s: group %s has status '%s' (recorded %d)", label, tok,
              f->status, (int)f->recorded);
        CHECK(f->datasets[0] != '\0', "%s: group %s names no dataset", label, tok);
    }
    CHECK(n == n_expect, "%s: %d groups where %d are expected", label, (int)n, (int)n_expect);
    printf("%s: %d group(s) with the status \"%s\"\n", label, (int)n, n > 0 ? g[0].status : "-");
    return 0;
}

static int json_has_group(const char *json, const char *name)
{
    char key[96];
    snprintf(key, sizeof(key), "\"%s\": \"" STATUS "\"", name);
    return strstr(json, key) != NULL;
}

static int test_library(void)
{
    CHECK(strcmp(aim_aom_status(), STATUS) == 0 && strcmp(AIM_AOM_STATUS, STATUS) == 0, "the status string is '%s'", aim_aom_status());

    char wfx[512], h5_on[512], h5_off[512], json[512], h5_rt[512];
    snprintf(wfx, sizeof(wfx), "%s/test_aom_status_h2.wfx", AIM_BINARY_DIR);
    snprintf(h5_on, sizeof(h5_on), "%s/test_aom_status_on.aimh5", AIM_BINARY_DIR);
    snprintf(h5_off, sizeof(h5_off), "%s/test_aom_status_off.aimh5", AIM_BINARY_DIR);
    snprintf(json, sizeof(json), "%s/test_aom_status.json", AIM_BINARY_DIR);
    snprintf(h5_rt, sizeof(h5_rt), "%s/test_aom_status_rt.aimh5", AIM_BINARY_DIR);
    remove(h5_on); remove(h5_off); remove(json); remove(h5_rt);

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    const double Z[2] = {1.0, 1.0}, xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, 2, Z, xyz, 0, 1, &e);
    CHECK(w && aim_wfn_write_wfx3(w, wfx) == AIM_OK, "H2");
    aim_wfn_destroy(w);

    /* a run without the AOM has no AOM-derived output, and says nothing */
    {
        aim_ctx *c0 = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(c0 && aim_ctx_set_param_str(c0, "obs.aom_mode", "off", NULL, 0) == AIM_OK, "obs.aom_mode");
        int32_t ncp = 0, nat = 0;
        CHECK(aim_wfx_to_h5(wfx, h5_off) == AIM_OK && aim_h5_run_project(c0, h5_off, 0, 0, &ncp, &nat) == AIM_OK, "run with --aom off");
        aim_ctx_destroy(c0);
        CHECK(check_groups("--aom off", h5_off, "") == 0, "the run without the AOM");
        CHECK(aim_json_export_file(h5_off, json) == AIM_OK, "JSON of the run without the AOM");
        char *t = slurp(json);
        CHECK(t && strstr(t, "\"approximation\"") == NULL && strstr(t, "lambda_loc_status") == NULL, "no label where there is no AOM");
        free(t);
        remove(json);
    }

    /* the run: aom_matrices, localization, delocalization and basin_lambda */
    int32_t ncp = 0, nat = 0;
    CHECK(aim_wfx_to_h5(wfx, h5_on) == AIM_OK && aim_h5_run_project(ctx, h5_on, 0, 0, &ncp, &nat) == AIM_OK && nat == 2,
          "run H2");
    CHECK(check_groups("run", h5_on, "aom_matrices,localization,delocalization,basin_lambda") == 0, "the run");

    /* the other writers: the AOM of /integrals, V_xc(A,B) and a ring, the four-component lambda */
    const double aom[2] = {0.5, 0.5}, delta[4] = {0.0, 0.1, 0.1, 0.0}, vxc[4] = {0.0, -0.3, -0.3, 0.0};
    CHECK(aim_h5_write_aom(h5_on, "molecular_orbitals", 2, 1, aom, NULL) == AIM_OK, "write the AOM");
    aim_aom_atom_result at[2];
    memset(at, 0, sizeof(at));
    for (int a = 0; a < 2; ++a) { at[a].atom_index = a; at[a].N = 1.0; at[a].lambda_loc = 0.8; at[a].deloc_total = 0.2; }
    int32_t members[2] = {0, 1};
    double e_arom[2] = {0.01, 0.01}, wgt[2] = {0.5, 0.5};
    aim_ring_aromaticity ring;
    memset(&ring, 0, sizeof(ring));
    ring.n_members = 2; ring.member_cap = 2; ring.member_atoms = members; ring.rcp_index = -1;
    ring.I_ring = 0.1; ring.MCI = 0.1; ring.PDI = NAN; ring.E_arom_total = 0.02;
    ring.per_atom_E_arom = e_arom; ring.per_atom_weight = wgt;
    CHECK(aim_h5_write_localization_and_aromaticity(h5_on, 2, 1, at, aom, delta, vxc, 1, &ring) == AIM_OK, "write the indices");
    CHECK(check_groups("writers", h5_on, "aom_matrices,localization,delocalization,xc_pairs,aromaticity,basin_lambda") == 0,
          "the writers");

    aim_4c_atom_bie a4[2];
    memset(a4, 0, sizeof(a4));
    a4[0].lambda_loc = NAN; a4[1].lambda_loc = NAN;
    aim_h5_bie_data bie;
    memset(&bie, 0, sizeof(bie));
    bie.n_atoms = 2; bie.is_four_component = 1; bie.atoms_4c = a4;
    CHECK(aim_h5_write_bie(h5_on, &bie) == AIM_OK, "write the four-component BIE without the AOM");
    CHECK(check_groups("4c without the AOM", h5_on, "aom_matrices,localization,delocalization,xc_pairs,aromaticity,basin_lambda") == 0,
          "NaN is not labelled");
    a4[0].lambda_loc = 0.4; a4[1].lambda_loc = 0.4;
    CHECK(aim_h5_write_bie(h5_on, &bie) == AIM_OK, "write the four-component BIE with the AOM");
    CHECK(check_groups("4c with the AOM", h5_on,
                       "aom_matrices,localization,delocalization,xc_pairs,aromaticity,basin_lambda,four_component_aom") == 0,
          "the four-component lambda");
    {
        aim_h5_aom_status_group g[AIM_H5_AOM_STATUS_MAX];
        int32_t n = 0;
        CHECK(aim_h5_read_aom_status(h5_on, AIM_H5_AOM_STATUS_MAX, g, &n) == AIM_OK, "read");
        const aim_h5_aom_status_group *f = find_group(g, n, "aom_matrices");
        CHECK(f && strstr(f->datasets, "integrals/atomic_overlap") && strstr(f->datasets, "aim/localization/aom"),
              "the AOM datasets: %s", f ? f->datasets : "-");
        int32_t count = 0;
        CHECK(aim_h5_read_aom_status(h5_on, 0, NULL, &count) == AIM_OK && count == n, "count only: %d of %d", (int)count, (int)n);
        CHECK(aim_h5_read_aom_status(h5_on, 2, g, &count) == AIM_OK && count == n, "a short array still counts all");
    }

    /* the JSON: one field per group, and the status survives the round trip */
    CHECK(aim_json_export_file(h5_on, json) == AIM_OK, "export the JSON");
    char *t = slurp(json);
    CHECK(t != NULL, "read the JSON");
    static const char *const names[] = {"aom_matrices", "localization", "delocalization", "xc_pairs", "aromaticity",
                                        "basin_lambda", "four_component_aom"};
    CHECK(strstr(t, "\"approximation\": {") != NULL, "the JSON has no approximation field");
    for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); ++i)
        CHECK(json_has_group(t, names[i]), "the JSON has no status for %s", names[i]);
    CHECK(strstr(t, "\"lambda_loc_status\": \"" STATUS "\"") != NULL, "the basins of the JSON carry the status of lambda_loc");
    free(t);
    CHECK(aim_json_import_to_h5(json, h5_rt) == AIM_OK, "import the JSON");
    CHECK(check_groups("JSON round trip", h5_rt,
                       "aom_matrices,localization,delocalization,xc_pairs,aromaticity,basin_lambda,four_component_aom") == 0,
          "the round trip");
    aim_ctx_destroy(ctx);
    remove(wfx); remove(h5_on); remove(h5_off); remove(json); remove(h5_rt);
    return 0;
}

#if defined(AIM_CLI_BIN_PATH) && !defined(_WIN32)
static int run_capture(const char *cmd, char *out, size_t cap)
{
    FILE *p = popen(cmd, "r");
    if (!p) return -1;
    size_t n = 0;
    while (n + 1u < cap) {
        const size_t r = fread(out + n, 1u, cap - 1u - n, p);
        if (r == 0) break;
        n += r;
    }
    out[n] = '\0';
    char sink[256];
    while (fread(sink, 1u, sizeof(sink), p) > 0) {}
    const int st = pclose(p);
    return st;
}

static int test_cli(void)
{
    const char *aim = AIM_CLI_BIN_PATH;
    char wfx[512], f4c[512], h5[512], json[512], h5_off[512], json_off[512], h5_4c[512], conv[512], cmd[2048];
    static char out[1 << 17];
    snprintf(wfx, sizeof(wfx), "%s/test_aom_status_cli_h2.wfx", AIM_BINARY_DIR);
    snprintf(f4c, sizeof(f4c), "%s/test_aom_status_cli_4c.wfx", AIM_BINARY_DIR);
    snprintf(h5, sizeof(h5), "%s/test_aom_status_cli.aimh5", AIM_BINARY_DIR);
    snprintf(json, sizeof(json), "%s/test_aom_status_cli_run.json", AIM_BINARY_DIR);
    snprintf(h5_off, sizeof(h5_off), "%s/test_aom_status_cli_off.aimh5", AIM_BINARY_DIR);
    snprintf(json_off, sizeof(json_off), "%s/test_aom_status_cli_off.json", AIM_BINARY_DIR);
    snprintf(h5_4c, sizeof(h5_4c), "%s/test_aom_status_cli_4c.aimh5", AIM_BINARY_DIR);
    snprintf(conv, sizeof(conv), "%s/test_aom_status_cli_conv.json", AIM_BINARY_DIR);
    const char *all[] = {wfx, f4c, h5, json, h5_off, json_off, h5_4c, conv};
    for (size_t i = 0; i < sizeof(all) / sizeof(all[0]); ++i) remove(all[i]);

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    const double Z[2] = {1.0, 1.0}, xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, 2, Z, xyz, 0, 1, &e);
    CHECK(w && aim_wfn_write_wfx3(w, wfx) == AIM_OK, "H2");
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    CHECK(aim_test_write_4c_c2v(f4c, 0) == 0, "four-component fixture");

    /* aim run: the summary line and the run JSON */
    snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --json \"%s\" --bie off --ints 0 --cpus %d -q 2>&1",
             aim, wfx, h5, json, (int)AIM_TEST_THREAD_COUNT);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0, "aim run H2");
    const char *line = strstr(out, "  AOM ");
    CHECK(line && strstr(line, "| " STATUS " | groups=") && strstr(line, "localization") && strstr(line, "basin_lambda"),
          "the summary line of aim run has no status:\n%s", out);
    char *t = slurp(json);
    CHECK(t && strstr(t, "\"approximation\": {\"aom_matrices\": \"" STATUS "\"") && json_has_group(t, "localization") &&
          json_has_group(t, "delocalization") && json_has_group(t, "basin_lambda"), "the run JSON has no approximation field");
    free(t);

    /* aim inspect and aim convert */
    snprintf(cmd, sizeof(cmd), "\"%s\" inspect \"%s\" 2>&1", aim, h5);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "  AOM ") && strstr(out, STATUS), "aim inspect has no status:\n%s", out);
    snprintf(cmd, sizeof(cmd), "\"%s\" convert \"%s\" \"%s\" 2>&1", aim, h5, conv);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0, "aim convert");
    t = slurp(conv);
    CHECK(t && strstr(t, "\"approximation\": {") && json_has_group(t, "localization") && strstr(t, "\"lambda_loc_status\""),
          "the converted JSON has no approximation field");
    free(t);

    /* a run without the AOM prints no status and has an empty approximation */
    snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --json \"%s\" --bie off --ints 0 --aom off --cpus %d -q 2>&1",
             aim, wfx, h5_off, json_off, (int)AIM_TEST_THREAD_COUNT);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, STATUS) == NULL, "aim run --aom off prints a status:\n%s", out);
    t = slurp(json_off);
    CHECK(t && strstr(t, "\"approximation\": {}") && strstr(t, STATUS) == NULL, "the run JSON of --aom off has a status");
    free(t);

    /* the basin-resolved terms of the couplings and the active-space plan are traced with the AOM */
    snprintf(cmd, sizeof(cmd), "\"%s\" nmr-j \"%s\" 2>&1", aim, wfx);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "AOM_STATUS") && strstr(out, STATUS), "aim nmr-j has no status:\n%s", out);
    snprintf(cmd, sizeof(cmd), "\"%s\" gasscf \"%s\" --max-active 2 -q 2>&1", aim, wfx);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0 && strstr(out, "AOM_STATUS") && strstr(out, STATUS), "aim gasscf has no status:\n%s", out);

    /* the MCP tools that summarize the file and plan the active space */
    snprintf(cmd, sizeof(cmd),
             "printf '%%s\\n' "
             "'{\"jsonrpc\":\"2.0\",\"id\":1,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_inspect\",\"arguments\":{\"path\":\"%s\"}}}' "
             "'{\"jsonrpc\":\"2.0\",\"id\":2,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_gasscf\",\"arguments\":{\"path\":\"%s\"}}}' "
             "| \"%s\" mcp 2>&1", h5, wfx, aim);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0, "aim mcp");
    {
        int n_status = 0;
        for (const char *q = out; (q = strstr(q, "aom_status")) != NULL; ++q) ++n_status;
        /* in the text and in the structured content of each of the two answers */
        CHECK(n_status == 4 && strstr(out, STATUS), "the MCP summaries carry the status (%d of 4):\n%s", n_status, out);
    }

    /* a four-component run: the lambda and delta of the BIE */
    snprintf(cmd, sizeof(cmd), "\"%s\" run --in-wfx \"%s\" --out-aimh5 \"%s\" --bie on --bie-partition "
                               "topological_component_sum --ints 0 --cpus %d -q 2>&1", aim, f4c, h5_4c,
             (int)AIM_TEST_THREAD_COUNT);
    CHECK(run_capture(cmd, out, sizeof(out)) == 0, "aim run four-component");
    line = strstr(out, "  AOM ");
    CHECK(line && strstr(line, STATUS) && strstr(line, "four_component_aom"), "the four-component summary has no status:\n%s", out);
    printf("command line: the summary lines, the run JSON, nmr-j and gasscf carry \"%s\"\n", STATUS);
    for (size_t i = 0; i < sizeof(all) / sizeof(all[0]); ++i) remove(all[i]);
    return 0;
}
#endif

int main(void)
{
    if (test_library()) return 1;
#if defined(AIM_CLI_BIN_PATH) && !defined(_WIN32)
    if (test_cli()) return 1;
#else
    printf("the command-line part runs in the modular build only\n");
#endif
    printf("test_aom_status: ok\n");
    return 0;
}
