/*
 * test_scene_bond_style.c -- a bond path is dashed where the Laplacian of the density is positive at its bond critical
 * point and solid where it is negative. Diborane (RHF/cc-pVDZ, D2h, written by PySCF) has both: four bridge paths, each from
 * a boron to a bridging hydrogen, with +0.2336 e/bohr^5, and four outer B-H paths with -0.0596. No path joins the borons.
 * The picture must also keep the two bridging hydrogens apart, since on the B-B axis they would look like a B-B bond.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failed;
#define CHECK(ok, ...) do { if (!(ok)) { \
    fprintf(stderr, "FAIL line %d: ", __LINE__); \
    fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); failed = 1; \
} } while (0)

static char *read_text(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    char *text = NULL;
    if (fseek(fp, 0, SEEK_END) == 0) {
        const long n = ftell(fp);
        if (n > 0 && fseek(fp, 0, SEEK_SET) == 0 && (text = (char *)malloc((size_t)n + 1u)) != NULL)
            text[fread(text, 1, (size_t)n, fp)] = 0;
    }
    fclose(fp);
    return text;
}

static int count(const char *text, const char *word)
{
    int n = 0;
    for (const char *p = text; (p = strstr(p, word)) != NULL; p += strlen(word)) ++n;
    return n;
}

int main(void)
{
    const char *svg = AIM_BINARY_DIR "/test_scene_bond_style.svg", *json = AIM_BINARY_DIR "/test_scene_bond_style.json";
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    if (!ctx) return 1;
    int32_t rc = AIM_OK, fmt = 0;
    aim_wfn *wfn = aim_wfn_load_file(AIM_SOURCE_DIR "/tests/data/b2h6_rhf_ccpvdz.molden", &fmt, NULL, NULL, &rc);
    CHECK(wfn != NULL, "load diborane (%d): %s", (int)rc, aim_last_error_detail());
    aim_scene sc;
    memset(&sc, 0, sizeof(sc));
    if (wfn) {
        rc = aim_scene_build(ctx, wfn, "diborane", AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_BONDS, &sc);
        CHECK(rc == AIM_OK && sc.n_lines == 8 && sc.line_laplacian, "eight bond paths (rc=%d, %d)", (int)rc, (int)sc.n_lines);
        aim_wfn_destroy(wfn);
    }
    if (!failed) {
        int dashed = 0;
        for (int32_t i = 0; i < sc.n_lines; ++i) {
            const int32_t a = sc.lines[i].atom_a, b = sc.lines[i].atom_b;
            CHECK(a >= 0 && b >= 0 && a < sc.n_atoms && b < sc.n_atoms, "path %d ends at nuclei", (int)i);
            if (a < 0 || b < 0 || a >= sc.n_atoms || b >= sc.n_atoms) continue;
            CHECK((sc.atom_Z[a] == 5.0) != (sc.atom_Z[b] == 5.0), "path %d joins a boron and a hydrogen", (int)i);
            const int32_t h = sc.atom_Z[a] == 5.0 ? b : a; /* the borons are on z; the bridging hydrogens are at z = 0 */
            const int bridge = fabs(sc.atom_xyz[3 * h + 2]) < 1e-6;
            CHECK(aim_scene_line_is_dashed(&sc, i) == bridge, "path %d: %s, Laplacian %g", (int)i, bridge ? "bridge" : "outer",
                  sc.line_laplacian[i]);
            CHECK(fabs(sc.line_laplacian[i] - (bridge ? 0.233616 : -0.059598)) < 1e-4, "path %d: Laplacian %.6f", (int)i,
                  sc.line_laplacian[i]);
            dashed += aim_scene_line_is_dashed(&sc, i);
        }
        CHECK(dashed == 4, "four dashed paths (%d)", dashed);
        CHECK(!aim_scene_line_is_dashed(&sc, -1) && !aim_scene_line_is_dashed(&sc, sc.n_lines) &&
              !aim_scene_line_is_dashed(NULL, 0), "a line that does not exist is not dashed");

        CHECK(aim_scene_export_svg(&sc, svg) == AIM_OK && aim_scene_export_json(&sc, json) == AIM_OK, "write the picture");
        char *text = read_text(svg);
        CHECK(text && count(text, "stroke-dasharray=\"5 5\"") == 4 && count(text, "stroke=\"#111827\"") == 8 &&
              count(text, "dashed where") == 1, "the picture has four dashed paths of eight, and its key");
        /* the nuclei are the circles with a white rim */
        double c[8][2];
        int n = 0;
        for (const char *p = text; p && n < 8 && (p = strstr(p, "<circle")) != NULL; ++p) {
            const char *end = strchr(p, '>'), *rim = strstr(p, "stroke=\"white\"");
            const char *x = strstr(p, "cx=\""), *y = strstr(p, "cy=\"");
            if (!end || !rim || rim > end || !x || !y || x > end || y > end) continue;
            c[n][0] = strtod(x + 4, NULL);
            c[n++][1] = strtod(y + 4, NULL);
        }
        CHECK(n == 8, "eight nuclei in the picture (%d)", n);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < i; ++j)
                CHECK(hypot(c[i][0] - c[j][0], c[i][1] - c[j][1]) > 12.0, "nuclei %d and %d overlap in the picture", j, i);
        free(text);
        text = read_text(json);
        CHECK(text && count(text, "\"laplacian\":0.2336") == 4 && count(text, "\"laplacian\":-0.0595") == 4,
              "the JSON scene records the Laplacian of each bond path");
        free(text);

        /* without the values, every path is solid */
        double *keep = sc.line_laplacian;
        sc.line_laplacian = NULL;
        CHECK(!aim_scene_line_is_dashed(&sc, 0) && aim_scene_export_svg(&sc, svg) == AIM_OK, "a scene without Laplacians");
        text = read_text(svg);
        CHECK(text && count(text, "stroke-dasharray") == 0, "unknown Laplacians are drawn solid");
        free(text);
        sc.line_laplacian = keep;
    }
    aim_scene_free(&sc);
    aim_ctx_destroy(ctx);
    (void)remove(svg);
    (void)remove(json);
    return failed ? 1 : 0;
}
