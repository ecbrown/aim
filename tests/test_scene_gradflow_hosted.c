/*
 * test_scene_gradflow_hosted.c — Hosted public scene API path and density smoke test.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int main(void)
{
    const double z[2] = {8.0, 8.0};
    const double xyz[6] = {0.0, 0.0, -1.14, 0.0, 0.0, 1.14};
    const int32_t center[2] = {0, 1};
    const int32_t lxyz[6] = {0, 0, 0, 0, 0, 0};
    const double exponent[2] = {0.8, 0.8};
    const double occupation[2] = {1.0, 1.0};
    const double coeff = pow(1.6 / 3.14159265358979323846, 0.75);
    const double mo_coeff[4] = {coeff, 0.0, 0.0, coeff};
    double ortho = 0.0;
    int32_t repaired = 0, status = AIM_OK;
    aim_wfn *wfn = aim_wfn_create_raw_prims(2, z, xyz, 2, center, NULL, lxyz, exponent,
                                            2, occupation, mo_coeff, NULL, 0,
                                            &ortho, &repaired, &status);
    if (!wfn || status != AIM_OK) {
        aim_wfn_destroy(wfn);
        fprintf(stderr, "FAIL: create hosted O2 scene density (status=%d)\n", (int)status);
        return 1;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) {
        aim_wfn_destroy(wfn);
        fprintf(stderr, "FAIL: create hosted O2 scene context\n");
        return 1;
    }
    aim_scene scene = {0};
    const int32_t build_rc = aim_scene_build(ctx, wfn, "Hosted O2 gradient paths",
                                              AIM_SCENE_INCLUDE_GRADFLOW, &scene);
    if (build_rc != AIM_OK || scene.n_lines <= 0 || scene.total_line_pts < 3) {
        const int32_t line_count = scene.n_lines;
        aim_scene_free(&scene);
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        fprintf(stderr, "FAIL: hosted scene build (status=%d, lines=%d)\n", (int)build_rc, (int)line_count);
        return 1;
    }
    double *rho = (double *)malloc((size_t)scene.total_line_pts * sizeof(*rho));
    if (!rho || aim_eval_density_batch(ctx, wfn, scene.total_line_pts, scene.line_pts_xyz,
                                       0, 0, rho, NULL, NULL, NULL, NULL, NULL) != AIM_OK) {
        free(rho);
        aim_scene_free(&scene);
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        fprintf(stderr, "FAIL: evaluate hosted O2 path density\n");
        return 1;
    }
    int valid = 1;
    for (int32_t i = 0; i < scene.n_lines && valid; ++i) {
        const aim_scene_polyline *line = &scene.lines[i];
        if (line->kind != AIM_SCENE_LINE_GRAD_FLOW || line->n_pts < 3 ||
            !(rho[line->pt_offset + line->n_pts - 1] < rho[line->pt_offset])) {
            valid = 0;
            break;
        }
        for (int32_t k = 1; k < line->n_pts; ++k) {
            const double before = rho[line->pt_offset + k - 1];
            const double after = rho[line->pt_offset + k];
            if (after - before > 64.0 * DBL_EPSILON * fmax(1.0, before)) {
                valid = 0;
                break;
            }
        }
    }
    free(rho);
    aim_scene_free(&scene);
    aim_ctx_destroy(ctx);
    aim_wfn_destroy(wfn);
    if (!valid) {
        fprintf(stderr, "FAIL: hosted O2 paths are not monotone density-gradient lines\n");
        return 1;
    }
    return 0;
}
