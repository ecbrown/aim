/*
 * aim_wasm.c — WebAssembly (wasm32-wasi) Entry Points for Browser & Node.js Execution
 *
 * Exposes pure-C17 topological critical-point search, adaptive basin integration,
 * pointwise observables, and JSON/scene export without OS threads or dynamic loading.
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define AIM_WASM_VER_STR "0.0.1-dev"

#if defined(__wasm__)
#  define AIM_WASM_EXPORT __attribute__((visibility("default")))
#else
#  define AIM_WASM_EXPORT
#endif

static char *aim_wasm_dup_str(const char *s)
{
    if (!s) return NULL;
    size_t n = strlen(s);
    char *p = (char *)malloc(n + 1u);
    if (!p) return NULL;
    memcpy(p, s, n + 1u);
    return p;
}

static int aim_wasm_append(char **buf, size_t *len, size_t *cap, const char *fmt, ...)
{
    va_list ap, measure;
    va_start(ap, fmt);
    va_copy(measure, ap);
    int n = vsnprintf(NULL, 0, fmt, measure);
    va_end(measure);
    if (n < 0 || (size_t)n >= SIZE_MAX - *len) {
        va_end(ap);
        return 0;
    }
    size_t need = *len + (size_t)n + 1;
    if (need > *cap) {
        size_t next = *cap && *cap < SIZE_MAX / 2 ? 2 * *cap : need;
        if (next < need) next = need;
        char *b = realloc(*buf, next);
        if (!b) { va_end(ap); return 0; }
        *buf = b;
        *cap = next;
    }
    int written = vsnprintf(*buf + *len, *cap - *len, fmt, ap);
    va_end(ap);
    if (written != n) return 0;
    *len += (size_t)n;
    return 1;
}

static const char *aim_wasm_number(double x, char text[32])
{
    if (!isfinite(x)) return "null";
    snprintf(text, 32, "%.17g", x);
    return text;
}

static int aim_wasm_xyz(char **out, size_t *len, size_t *cap, const double xyz[3])
{
    char text[3][32];
    return aim_wasm_append(out, len, cap, "[%s,%s,%s]",
                          aim_wasm_number(xyz[0], text[0]), aim_wasm_number(xyz[1], text[1]),
                          aim_wasm_number(xyz[2], text[2]));
}

static int aim_wasm_graph(char **out, size_t *len, size_t *cap, const aim_scene *sc)
{
    if (!aim_wasm_append(out, len, cap, ",\n  \"graph\": {\"atoms\":[")) return 0;
    for (int32_t a = 0; a < sc->n_atoms; ++a) {
        char z[32];
        if (!aim_wasm_append(out, len, cap, "%s{\"Z\":%s,\"xyz\":", a ? "," : "",
                             aim_wasm_number(sc->atom_Z[a], z)) ||
            !aim_wasm_xyz(out, len, cap, sc->atom_xyz + 3 * a) ||
            !aim_wasm_append(out, len, cap, "}")) return 0;
    }
    double right[3], up[3];
    if (aim_scene_water_axes(sc, right, up, NULL)) {
        if (!aim_wasm_append(out, len, cap, "],\"camera_axes\":[") ||
            !aim_wasm_xyz(out, len, cap, right) || !aim_wasm_append(out, len, cap, ",") ||
            !aim_wasm_xyz(out, len, cap, up)) return 0;
    }
    if (!aim_wasm_append(out, len, cap, "],\"paths\":[")) return 0;
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        const aim_scene_polyline *line = &sc->lines[i];
        if (!aim_wasm_append(out, len, cap, "%s[", i ? "," : "")) return 0;
        for (int32_t j = 0; j < line->n_pts; ++j) {
            if ((j && !aim_wasm_append(out, len, cap, ",")) ||
                !aim_wasm_xyz(out, len, cap, sc->line_pts_xyz + 3 * (line->pt_offset + j))) return 0;
        }
        if (!aim_wasm_append(out, len, cap, "]")) return 0;
    }
    return aim_wasm_append(out, len, cap, "]}");
}

static char *aim_wasm_report_wfx(const char *input, const aim_cp *cps,
                                 const aim_cp_search_report *report, const aim_atom_result *atoms,
                                 const aim_basin_report *errors, int32_t n_basins, int complete)
{
    char *out = aim_wasm_dup_str(input);
    if (!out) return NULL;
    size_t cap = strlen(out) + 1, len = aim_wfx_strip_result_sections(out, cap - 1);
    if (!aim_wasm_append(&out, &len, &cap,
            "\n<AIM Results Summary>\nstatus %s\nengine_version %s\n"
            "has_topology %d\nhas_basins %d\nhas_iqa 0\nis_four_component 0\n"
            "has_approx_density 0\nhas_traced_paths 0\n</AIM Results Summary>\n",
            complete ? "completed" : "completed_with_warning", AIM_WASM_VER_STR,
            report->n_written > 0, n_basins > 0)) goto fail;
    if (report->n_written > 0) {
        if (!aim_wasm_append(&out, &len, &cap,
                "<AIM Critical Points>\n %d %d %d %d %d %d 1 %d %d %d %d %d %d %d %d %lld %lld %lld %lld\n",
                (int)report->n_written, (int)report->counts_nbrc[0], (int)report->counts_nbrc[1],
                (int)report->counts_nbrc[2], (int)report->counts_nbrc[3], (int)report->euler,
                (int)report->status_flags, (int)report->n_found, (int)report->n_written,
                (int)report->n_degenerate, (int)report->n_local_test_failed, (int)report->rounds,
                (int)report->n_new_last_round, (int)report->source_status, (long long)report->n_seeds,
                (long long)report->n_unconverged, (long long)report->n_left_region,
                (long long)report->n_below_floor)) goto fail;
        for (int32_t i = 0; i < report->n_written; ++i) {
            const aim_cp *cp = &cps[i];
            if (!aim_wasm_append(&out, &len, &cap, " %d %d %d %d %d %.17g %.17g %.17g %.17g %.17g"
                    " %.17g %.17g %.17g %.17g %.17g\n",
                    (int)(i + 1), (int)cp->rank, (int)cp->signature, (int)cp->type, (int)cp->local_test_passed,
                    cp->xyz[0], cp->xyz[1], cp->xyz[2], cp->rho, cp->grad_norm,
                    cp->hess_eig[0], cp->hess_eig[1], cp->hess_eig[2], cp->laplacian, cp->krawczyk_radius)) goto fail;
        }
        if (!aim_wasm_append(&out, &len, &cap, "</AIM Critical Points>\n")) goto fail;
    }
    if (n_basins > 0) {
        if (!aim_wasm_append(&out, &len, &cap, "<AIM Atomic Basins>\n %d 0 %d 2\n",
                             (int)n_basins, errors != NULL)) goto fail;
        for (int32_t i = 0; i < n_basins; ++i) {
            const aim_atom_result *a = &atoms[i];
            const aim_basin_report *e = &errors[i];
            if (!aim_wasm_append(&out, &len, &cap,
                    " %lld %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g"
                    " nan nan %.17g %.17g %.17g %.17g %lld %d\n",
                    (long long)a->atom_index + 1, a->nuclear_charge, a->center[0], a->center[1], a->center[2],
                    a->N, a->q, a->dipole[0], a->dipole[1], a->dipole[2], a->volume, a->G, a->K, a->L,
                    a->dV_surf, a->lambda_loc, e->radial_error_N, e->radial_error_L,
                    (long long)e->n_points, (int)e->n_unconverged_panels)) goto fail;
        }
        if (!aim_wasm_append(&out, &len, &cap, "</AIM Atomic Basins>\n")) goto fail;
    }
    if (!aim_wasm_append(&out, &len, &cap, "<End of WFX File>\n")) goto fail;
    return out;
fail:
    free(out);
    return NULL;
}

static FILE *aim_wasm_scratch(const char *ext, char name[64])
{
    for (unsigned int i = 0; i < 1024; ++i) {
        snprintf(name, 64, "aim_wasm_scratch_%u.%s", i, ext);
        FILE *fp = fopen(name, "wbx");
        if (fp || errno != EEXIST) return fp;
    }
    return NULL;
}

AIM_WASM_EXPORT
const char *aim_wasm_version(void)
{
    return AIM_WASM_VER_STR;
}

AIM_WASM_EXPORT
void aim_wasm_free(void *ptr)
{
    free(ptr);
}

static char *aim_wasm_format_result_json(aim_ctx *ctx, const aim_wfn *wfn, int32_t integrate_basins,
                                         const char *input_wfx, char **augmented_wfx)
{
    int32_t nat = aim_wfn_natoms(wfn);
    if (nat < 1 || nat > INT32_MAX / 16) return NULL;
    int32_t max_cps = (nat * 16 > 64) ? (nat * 16) : 64;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    if (!cps) return NULL;
    aim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    aim_cp_search_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.rho_floor = 1e-6;
    opt.box_margin = 5.0;

    int32_t cp_rc = aim_search_critical_points(ctx, wfn, &opt, max_cps, cps, &rep);
    if ((cp_rc == AIM_OK || cp_rc == AIM_ERR_CONVERGE) && (rep.status_flags & AIM_CPS_DENSITY_AT_BOX)) {
        opt.box_margin *= 2;
        cp_rc = aim_search_critical_points(ctx, wfn, &opt, max_cps, cps, &rep);
    }
    int cp_warning = cp_rc != AIM_OK || (rep.status_flags &
        (AIM_CPS_TRUNCATED | AIM_CPS_SOURCE_FAILED | AIM_CPS_LOCAL_TEST_FAILED |
         AIM_CPS_STILL_FINDING | AIM_CPS_DENSITY_AT_BOX));

    aim_atom_result *atoms = NULL;
    aim_basin_report *errors = NULL;
    int32_t n_basins = 0;
    int32_t bas_rc = AIM_ERR_UNSUPPORTED;
    if (integrate_basins && nat > 0) {
        int32_t max_bas = nat + 16;
        atoms = (aim_atom_result *)calloc((size_t)max_bas, sizeof(aim_atom_result));
        if (augmented_wfx) errors = calloc((size_t)max_bas, sizeof(*errors));
        if (!atoms || (augmented_wfx && !errors)) bas_rc = AIM_ERR_NOMEM;
        else {
            if (integrate_basins >= 2) {
                bas_rc = AIM_OK;
                n_basins = nat;
                for (int32_t a = 0; a < nat; ++a) {
                    int32_t rc = aim_integrate_atom_adaptive(ctx, wfn, a, 6, 8, 3e-3, 2e-2, 160, 1, &atoms[a], NULL);
                    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
                        bas_rc = rc;
                        break;
                    }
                    if (rc == AIM_ERR_CONVERGE) bas_rc = AIM_ERR_CONVERGE;
                }
            } else {
                aim_density_basins_report brep;
                memset(&brep, 0, sizeof(brep));
                bas_rc = aim_integrate_density_basins(ctx, wfn, &opt, 6, 8, 5e-3, 0, max_bas, atoms, errors, &brep);
                n_basins = brep.n_basins;
            }
        }
    }

    char *out = NULL;
    size_t len = 0, cap = 0;
    char num[7][32];
    if (!aim_wasm_append(&out, &len, &cap,
        "{\n  \"version\": \"%s\",\n  \"n_atoms\": %d,\n  \"nelec_ref\": %s,\n"
        "  \"cp_status\": %d,\n  \"cp_flags\": %d,\n  \"cp_warning\": %s,\n"
        "  \"counts_nbrc\": [%d, %d, %d, %d],\n  \"euler\": %d,\n  \"cps\": [\n",
        AIM_WASM_VER_STR, (int)nat, aim_wasm_number(aim_wfn_nelec(wfn), num[0]), (int)cp_rc,
        (int)rep.status_flags, cp_warning ? "true" : "false",
        (int)rep.counts_nbrc[0], (int)rep.counts_nbrc[1], (int)rep.counts_nbrc[2], (int)rep.counts_nbrc[3],
        (int)rep.euler)) goto fail;

    for (int32_t i = 0; i < rep.n_written; ++i) {
        if (!aim_wasm_append(&out, &len, &cap,
            "    {\"type\": %d, \"signature\": %d, \"xyz\": [%s, %s, %s], \"rho\": %s, \"laplacian\": %s, \"ellipticity\": %s}%s\n",
            (int)cps[i].type, (int)cps[i].signature,
            aim_wasm_number(cps[i].xyz[0], num[0]), aim_wasm_number(cps[i].xyz[1], num[1]),
            aim_wasm_number(cps[i].xyz[2], num[2]), aim_wasm_number(cps[i].rho, num[3]),
            aim_wasm_number(cps[i].laplacian, num[4]),
            aim_wasm_number(cps[i].signature == -1 && cps[i].rank == 3 && cps[i].hess_eig[1] < 0.0
                            ? cps[i].hess_eig[0] / cps[i].hess_eig[1] - 1.0 : NAN, num[5]),
            (i + 1 < rep.n_written) ? "," : "")) goto fail;
    }
    if (!aim_wasm_append(&out, &len, &cap, "  ],\n")) goto fail;

    if (bas_rc != AIM_OK && bas_rc != AIM_ERR_CONVERGE) n_basins = 0;
    if (atoms && n_basins > 0) {
        double sum_N = 0.0, sum_IQA = 0.0;
        if (!aim_wasm_append(&out, &len, &cap, "  \"basin_status\": %d,\n  \"atoms\": [\n", (int)bas_rc)) goto fail;
        for (int32_t a = 0; a < n_basins; ++a) {
            const aim_atom_result *atom = &atoms[a];
            sum_N += atom->N;
            sum_IQA += atom->E_IQA;
            if (!aim_wasm_append(&out, &len, &cap,
                "    {\"atom\": %d, \"Z\": %s, \"N\": %s, \"q\": %s, \"G\": %s, \"K\": %s, \"E_IQA\": %s, \"volume\": %s}%s\n",
                (int)(atom->atom_index + 1), aim_wasm_number(atom->nuclear_charge, num[0]), aim_wasm_number(atom->N, num[1]),
                aim_wasm_number(atom->q, num[2]), aim_wasm_number(atom->G, num[3]), aim_wasm_number(atom->K, num[4]),
                aim_wasm_number(atom->E_IQA, num[5]), aim_wasm_number(atom->volume, num[6]),
                (a + 1 < n_basins) ? "," : "")) goto fail;
        }
        if (!aim_wasm_append(&out, &len, &cap,
            "  ],\n  \"sum_N\": %s,\n  \"sum_E_IQA\": %s",
            aim_wasm_number(sum_N, num[0]), aim_wasm_number(sum_IQA, num[1]))) goto fail;
    } else {
        if (!aim_wasm_append(&out, &len, &cap, "  \"basin_status\": %d,\n  \"atoms\": []", (int)bas_rc)) goto fail;
    }
    if (augmented_wfx) {
        aim_scene scene;
        int32_t rc = aim_scene_build(ctx, wfn, "WFX molecular graph",
                                     AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_BONDS, &scene);
        if (rc == AIM_OK) {
            int ok = aim_wasm_graph(&out, &len, &cap, &scene);
            aim_scene_free(&scene);
            if (!ok) goto fail;
        }
        if (!aim_wasm_append(&out, &len, &cap, ",\n  \"graph_status\": %d", (int)rc)) goto fail;
    }
    if (!aim_wasm_append(&out, &len, &cap, "\n}\n")) goto fail;
    if (augmented_wfx && (rep.n_written > 0 || n_basins > 0)) {
        *augmented_wfx = aim_wasm_report_wfx(input_wfx, cps, &rep, atoms, errors, n_basins,
                        !cp_warning && (!integrate_basins || bas_rc == AIM_OK));
        if (!*augmented_wfx) goto fail;
    }
    free(errors);
    free(atoms);
    free(cps);
    return out;
fail:
    free(out); free(errors); free(atoms); free(cps);
    return NULL;
}

AIM_WASM_EXPORT
char *aim_wasm_analyze_geometry_to_json(
    int32_t n_atoms,
    const double *Z_arr,
    const double *xyz_arr,
    int32_t charge,
    int32_t mult,
    int32_t integrate_basins)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) return aim_wasm_dup_str("{\"error\": \"ctx\"}");
    double scf_e = 0.0;
    aim_wfn *wfn = aim_wfn_from_geometry(ctx, n_atoms, Z_arr, xyz_arr, charge, mult, &scf_e);
    if (!wfn) {
        aim_ctx_destroy(ctx);
        return aim_wasm_dup_str("{\"error\": \"scf\"}");
    }
    char *json = aim_wasm_format_result_json(ctx, wfn, integrate_basins, NULL, NULL);
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    return json ? json : aim_wasm_dup_str("{\"error\": \"nomem\"}");
}

static char *aim_wasm_run_wfx(const char *wfx_text, int32_t integrate_basins, char **augmented_wfx)
{
    if (!wfx_text || !*wfx_text) return aim_wasm_dup_str("{\"error\": \"empty\"}");
    int needs_conversion = augmented_wfx && !strstr(wfx_text, "<Number of Nuclei>");
    if (augmented_wfx && !needs_conversion &&
        (strstr(wfx_text, "<Frame>") || strstr(wfx_text, "<Periodic ") ||
         aim_wfx_is_spinor(wfx_text) || aim_wfx_is_four_component(wfx_text))) {
        return aim_wasm_dup_str("{\"error\": \"unsupported_wavefunction\"}");
    }
    int32_t rc = AIM_OK;
    aim_wfn *wfn = aim_wfx_load_wfn_buffer_internal(wfx_text, strlen(wfx_text), &rc);
    if (!wfn) {
        char msg[64];
        snprintf(msg, sizeof(msg), "{\"error\": \"wavefunction\", \"status\": %d}", (int)rc);
        return aim_wasm_dup_str(msg);
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) {
        aim_wfn_destroy(wfn);
        return aim_wasm_dup_str("{\"error\": \"ctx\"}");
    }
    char *converted = needs_conversion ? aim_wfx_serialize_wfn(wfn, &rc) : NULL;
    char *json = NULL;
    if (rc == AIM_OK) {
        json = aim_wasm_format_result_json(ctx, wfn, integrate_basins,
                                         converted ? converted : wfx_text, augmented_wfx);
    } else {
        char msg[64];
        snprintf(msg, sizeof(msg), "{\"error\": \"wfx_conversion\", \"status\": %d}", (int)rc);
        json = aim_wasm_dup_str(msg);
    }
    free(converted);
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    return json ? json : aim_wasm_dup_str("{\"error\": \"nomem\"}");
}

AIM_WASM_EXPORT
char *aim_wasm_analyze_wfx_to_json(const char *wfx_text, int32_t integrate_basins)
{
    return aim_wasm_run_wfx(wfx_text, integrate_basins, NULL);
}

AIM_WASM_EXPORT
char *aim_wasm_analyze_wfx_report(const char *wfx_text, int32_t integrate_basins, char **augmented_wfx)
{
    if (!augmented_wfx) return aim_wasm_dup_str("{\"error\": \"arguments\"}");
    *augmented_wfx = NULL;
    return aim_wasm_run_wfx(wfx_text, integrate_basins != 0, augmented_wfx);
}

AIM_WASM_EXPORT
char *aim_wasm_scene_from_geometry_json(
    int32_t n_atoms,
    const double *Z_arr,
    const double *xyz_arr,
    int32_t charge,
    int32_t mult)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) return aim_wasm_dup_str("{\"error\": \"ctx\"}");
    double scf_e = 0.0;
    aim_wfn *wfn = aim_wfn_from_geometry(ctx, n_atoms, Z_arr, xyz_arr, charge, mult, &scf_e);
    if (!wfn) {
        aim_ctx_destroy(ctx);
        return aim_wasm_dup_str("{\"error\": \"scf\"}");
    }
    aim_scene sc;
    if (aim_scene_build(ctx, wfn, "Interactive AIM Scene",
                        AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_BONDS | AIM_SCENE_INCLUDE_CONTOURS, &sc) != AIM_OK) {
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return aim_wasm_dup_str("{\"error\": \"scene\"}");
    }
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    char tmp_path[64];
    FILE *reserved = aim_wasm_scratch("json", tmp_path);
    if (!reserved) { aim_scene_free(&sc); return aim_wasm_dup_str("{\"error\": \"io\"}"); }
    if (fclose(reserved) != 0 || aim_scene_export_json(&sc, tmp_path) != AIM_OK) {
        remove(tmp_path);
        aim_scene_free(&sc);
        return aim_wasm_dup_str("{\"error\": \"io\"}");
    }
    aim_scene_free(&sc);
    FILE *fp = fopen(tmp_path, "rb");
    if (!fp) { remove(tmp_path); return aim_wasm_dup_str("{\"error\": \"io\"}"); }
    long sz = fseek(fp, 0, SEEK_END) == 0 ? ftell(fp) : -1;
    if (fseek(fp, 0, SEEK_SET) != 0) sz = -1;
    char *buf = (sz > 0) ? (char *)malloc((size_t)sz + 1u) : NULL;
    if (buf) {
        size_t nr = fread(buf, 1u, (size_t)sz, fp);
        if (nr != (size_t)sz) { free(buf); buf = NULL; }
        else buf[nr] = '\0';
    }
    fclose(fp);
    remove(tmp_path);
    return buf ? buf : aim_wasm_dup_str("{\"error\": \"nomem\"}");
}

#if defined(__wasm__)
AIM_WASM_EXPORT
void *aim_wasm_alloc(int32_t bytes)
{
    return (bytes > 0) ? calloc(1, (size_t)bytes) : NULL;
}

AIM_WASM_EXPORT
int32_t aim_wasm_selftest(void)
{
    const double Z[3] = {8.0, 1.0, 1.0};
    const double xyz[9] = {
        0.0, 0.0, 0.224,
        0.0, 1.430, -0.897,
        0.0, -1.430, -0.897
    };
    char *js = aim_wasm_analyze_geometry_to_json(3, Z, xyz, 0, 1, 1);
    if (!js) return 1;
    int ok = (strstr(js, "\"counts_nbrc\": [3, 2, 0, 0]") != NULL) && (strstr(js, "\"sum_N\": ") != NULL);
    if (ok) {
        printf("%s", js);
    }
    aim_wasm_free(js);
    return ok ? 0 : 2;
}
#endif
