/*
 * test_scene_lone_pairs.c — Opt-in finite negative-Laplacian scene candidates and JSON status.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_SOURCE_DIR
#define AIM_SOURCE_DIR "."
#endif
#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif

static int fail(const char *message)
{
    fprintf(stderr, "FAIL: %s\n", message);
    return 1;
}

int main(void)
{
    char input[1024], output[1024];
    int32_t format = 0, permutation = 0, status = AIM_OK;
    double orthogonality = 1.0;
    int n = snprintf(input, sizeof(input), "%s/tests/data/h2o_rhf_631gs.wfx", AIM_SOURCE_DIR);
    if (n < 0 || (size_t)n >= sizeof(input)) return fail("format H2O fixture path");
    n = snprintf(output, sizeof(output), "%s/scene_lone_pairs.json", AIM_BINARY_DIR);
    if (n < 0 || (size_t)n >= sizeof(output)) return fail("format scene JSON path");

    aim_wfn *wfn = aim_wfn_load_file(input, &format, &orthogonality, &permutation, &status);
    if (!wfn) return fail("load scalar H2O WFX fixture");

    aim_scene scene = {0};
    int32_t rc = aim_scene_build(NULL, wfn, "H2O finite lone-pair test", AIM_SCENE_INCLUDE_BONDS, &scene);
    if (rc != AIM_OK || scene.lone_pair_search_state != AIM_SCENE_LONE_PAIR_NOT_REQUESTED ||
        scene.n_lone_pair_candidates != 0 || scene.lone_pair_candidates != NULL) {
        aim_scene_free(&scene);
        aim_wfn_destroy(wfn);
        return fail("default scene does not run the optional search");
    }
    aim_scene_free(&scene);

    rc = aim_scene_build(NULL, wfn, "H2O finite lone-pair test",
                         AIM_SCENE_INCLUDE_BONDS | AIM_SCENE_INCLUDE_LONE_PAIRS, &scene);
    if (rc != AIM_OK || scene.lone_pair_search_state != AIM_SCENE_LONE_PAIR_COMPLETED_FINITE_SEARCH ||
        scene.lone_pair_status != AIM_OK || scene.n_lone_pair_atoms_searched != scene.n_atoms ||
        scene.n_lone_pair_candidates != 2 || !scene.lone_pair_candidates) {
        aim_scene_free(&scene);
        aim_wfn_destroy(wfn);
        return fail("opt-in H2O finite -Laplacian search completes with two candidates");
    }
    for (int32_t i = 0; i < scene.n_lone_pair_candidates; ++i) {
        const aim_scene_lone_pair_candidate *candidate = &scene.lone_pair_candidates[i];
        if (candidate->atom_index != 0 || !(candidate->negative_laplacian > 0.0) ||
            !isfinite(candidate->negative_laplacian) || !isfinite(candidate->xyz[0]) ||
            !isfinite(candidate->xyz[1]) || !isfinite(candidate->xyz[2])) {
            aim_scene_free(&scene);
            aim_wfn_destroy(wfn);
            return fail("candidate carries valid oxygen index, position, and field value");
        }
    }
    if (scene.lone_pair_candidates[0].xyz[0] * scene.lone_pair_candidates[1].xyz[0] >= 0.0 ||
        fabs(scene.lone_pair_candidates[0].xyz[0] + scene.lone_pair_candidates[1].xyz[0]) > 1e-6) {
        aim_scene_free(&scene);
        aim_wfn_destroy(wfn);
        return fail("H2O candidates retain the saved mirror-related pair of finite maxima");
    }
    if (aim_scene_export_json(&scene, output) != AIM_OK) {
        aim_scene_free(&scene);
        aim_wfn_destroy(wfn);
        remove(output);
        return fail("write opt-in scene JSON");
    }
    aim_scene_free(&scene);
    aim_wfn_destroy(wfn);

    FILE *fp = fopen(output, "rb");
    if (!fp) {
        remove(output);
        return fail("open exported scene JSON");
    }
    char json[262144];
    const size_t size = fread(json, 1u, sizeof(json) - 1u, fp);
    const int read_ok = !ferror(fp) && size < sizeof(json) - 1u;
    if (fclose(fp) != 0 || !read_ok) {
        remove(output);
        return fail("read exported scene JSON");
    }
    json[size] = '\0';
    const int valid = strstr(json, "\"status\":\"completed_finite_search\"") != NULL &&
                      strstr(json, "\"lone_pair_status\":0") != NULL &&
                      strstr(json, "\"lone_pair_candidates\":[") != NULL &&
                      strstr(json, "not two-electron pair populations") != NULL;
    remove(output);
    if (!valid) return fail("JSON declares finite search status, raw code, candidates, and population scope");
    return 0;
}
