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

static char *aim_wasm_format_result_json(aim_ctx *ctx, const aim_wfn *wfn, int32_t integrate_basins)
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
    opt.max_rounds = 1;

    int32_t cp_rc = aim_search_critical_points(ctx, wfn, &opt, max_cps, cps, &rep);

    aim_atom_result *atoms = NULL;
    int32_t n_basins = 0;
    int32_t bas_rc = AIM_ERR_UNSUPPORTED;
    if (integrate_basins && nat > 0) {
        int32_t max_bas = nat + 16;
        atoms = (aim_atom_result *)calloc((size_t)max_bas, sizeof(aim_atom_result));
        if (!atoms) bas_rc = AIM_ERR_NOMEM;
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
                bas_rc = aim_integrate_density_basins(ctx, wfn, &opt, 6, 8, 5e-3, 0, max_bas, atoms, NULL, &brep);
                n_basins = brep.n_basins;
            }
        }
    }

    char *out = NULL;
    size_t len = 0, cap = 0;
    char num[7][32];
    if (!aim_wasm_append(&out, &len, &cap,
        "{\n  \"version\": \"%s\",\n  \"n_atoms\": %d,\n  \"nelec_ref\": %s,\n"
        "  \"cp_status\": %d,\n  \"counts_nbrc\": [%d, %d, %d, %d],\n  \"euler\": %d,\n  \"cps\": [\n",
        AIM_WASM_VER_STR, (int)nat, aim_wasm_number(aim_wfn_nelec(wfn), num[0]), (int)cp_rc,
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

    if (atoms && n_basins > 0 && (bas_rc == AIM_OK || bas_rc == AIM_ERR_CONVERGE)) {
        double sum_N = 0.0, sum_IQA = 0.0;
        if (!aim_wasm_append(&out, &len, &cap, "  \"basin_status\": %d,\n  \"atoms\": [\n", (int)bas_rc)) goto fail;
        for (int32_t a = 0; a < n_basins; ++a) {
            const aim_atom_result *atom = &atoms[a];
            sum_N += atom->N;
            sum_IQA += atom->E_IQA;
            if (!aim_wasm_append(&out, &len, &cap,
                "    {\"atom\": %d, \"Z\": %s, \"N\": %s, \"q\": %s, \"G\": %s, \"K\": %s, \"E_IQA\": %s, \"volume\": %s}%s\n",
                (int)(a + 1), aim_wasm_number(atom->nuclear_charge, num[0]), aim_wasm_number(atom->N, num[1]),
                aim_wasm_number(atom->q, num[2]), aim_wasm_number(atom->G, num[3]), aim_wasm_number(atom->K, num[4]),
                aim_wasm_number(atom->E_IQA, num[5]), aim_wasm_number(atom->volume, num[6]),
                (a + 1 < n_basins) ? "," : "")) goto fail;
        }
        if (!aim_wasm_append(&out, &len, &cap,
            "  ],\n  \"sum_N\": %s,\n  \"sum_E_IQA\": %s\n}\n",
            aim_wasm_number(sum_N, num[0]), aim_wasm_number(sum_IQA, num[1]))) goto fail;
    } else {
        if (!aim_wasm_append(&out, &len, &cap, "  \"basin_status\": %d,\n  \"atoms\": []\n}\n", (int)bas_rc)) goto fail;
    }

    free(atoms);
    free(cps);
    return out;
fail:
    free(out); free(atoms); free(cps);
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
    char *json = aim_wasm_format_result_json(ctx, wfn, integrate_basins);
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    return json ? json : aim_wasm_dup_str("{\"error\": \"nomem\"}");
}

AIM_WASM_EXPORT
char *aim_wasm_analyze_wfx_to_json(const char *wfx_text, int32_t integrate_basins)
{
    if (!wfx_text || !*wfx_text) return aim_wasm_dup_str("{\"error\": \"empty\"}");
    char tmp_path[64];
    FILE *fp = aim_wasm_scratch("wfx", tmp_path);
    if (!fp) return aim_wasm_dup_str("{\"error\": \"io\"}");
    size_t len = strlen(wfx_text);
    int failed = fwrite(wfx_text, 1, len, fp) != len;
    if (fclose(fp) != 0) failed = 1;
    if (failed) { remove(tmp_path); return aim_wasm_dup_str("{\"error\": \"io\"}"); }

    int32_t rc = AIM_OK;
    aim_wfn *wfn = aim_wfn_load_wfx(tmp_path, &rc);
    remove(tmp_path);
    if (!wfn) {
        char msg[64];
        snprintf(msg, sizeof(msg), "{\"error\": \"wfx\", \"status\": %d}", (int)rc);
        return aim_wasm_dup_str(msg);
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) {
        aim_wfn_destroy(wfn);
        return aim_wasm_dup_str("{\"error\": \"ctx\"}");
    }
    char *json = aim_wasm_format_result_json(ctx, wfn, integrate_basins);
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    return json ? json : aim_wasm_dup_str("{\"error\": \"nomem\"}");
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
