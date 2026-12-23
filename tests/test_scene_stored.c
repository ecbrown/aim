/*
 * test_scene_stored.c -- a scene from what a project stores (aim_scene_build_stored): the nuclei, critical points and
 * bond paths of a graph-only water project agree with the scene built by evaluating its wavefunction, and the layers that
 * need the density are refused. This is the scene of four-component J0 projects, which have no scalar wavefunction.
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

static int count_bond_lines(const aim_scene *sc)
{
    int n = 0;
    for (int32_t i = 0; i < sc->n_lines; ++i) n += sc->lines[i].kind == AIM_SCENE_LINE_BOND_PATH;
    return n;
}

int main(void)
{
    const char *wfx = AIM_SOURCE_DIR "/tests/data/h2o_rhf_631gs.wfx";
    const char *h5 = AIM_BINARY_DIR "/test_scene_stored.aimh5";
    (void)remove(h5);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    if (!ctx) return 1;

    int32_t rc = aim_wfx_to_h5(wfx, h5);
    CHECK(rc == AIM_OK, "convert water (%d)", (int)rc);
    aim_h5_project_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.compute_bie = AIM_H5_BIE_OFF;
    opt.graph_only = 1;
    opt.scale_factor = 1.0;
    int32_t n_cps = 0, n_atoms = 0;
    if (rc == AIM_OK) rc = aim_h5_run_project_ext(ctx, h5, &opt, &n_cps, &n_atoms);
    CHECK(rc == AIM_OK && n_cps == 5, "graph-only project of water (rc=%d cps=%d): %s", (int)rc, (int)n_cps,
          aim_last_error_detail());

    aim_scene stored, evaluated;
    memset(&stored, 0, sizeof(stored));
    memset(&evaluated, 0, sizeof(evaluated));
    if (!failed) {
        rc = aim_scene_build_stored(h5, "stored", AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_BONDS, &stored);
        CHECK(rc == AIM_OK, "stored scene (%d)", (int)rc);
        int32_t fmt = 0;
        aim_wfn *wfn = aim_wfn_load_file(wfx, &fmt, NULL, NULL, &rc);
        CHECK(wfn != NULL, "load water (%d)", (int)rc);
        if (wfn) {
            rc = aim_scene_build(ctx, wfn, "evaluated", AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_BONDS, &evaluated);
            CHECK(rc == AIM_OK, "evaluated scene (%d)", (int)rc);
            aim_wfn_destroy(wfn);
        }
    }
    if (!failed) {
        CHECK(stored.n_atoms == 3 && evaluated.n_atoms == 3, "three nuclei (%d, %d)", (int)stored.n_atoms,
              (int)evaluated.n_atoms);
        for (int32_t k = 0; k < 9 && stored.n_atoms == 3; ++k)
            CHECK(fabs(stored.atom_xyz[k] - evaluated.atom_xyz[k]) < 1e-12, "nucleus coordinate %d", (int)k);
        CHECK(stored.n_cps == evaluated.n_cps && stored.n_cps == 5, "five critical points (%d, %d)",
              (int)stored.n_cps, (int)evaluated.n_cps);
        int sig_stored = 0, sig_evaluated = 0;
        for (int32_t i = 0; i < stored.n_cps; ++i) sig_stored += stored.cps[i].signature;
        for (int32_t i = 0; i < evaluated.n_cps; ++i) sig_evaluated += evaluated.cps[i].signature;
        CHECK(sig_stored == sig_evaluated, "same critical-point signatures (%d, %d)", sig_stored, sig_evaluated);
        CHECK(count_bond_lines(&stored) == 2 && count_bond_lines(&evaluated) == 2, "two O-H bond paths (%d, %d)",
              count_bond_lines(&stored), count_bond_lines(&evaluated));
        for (int32_t i = 0; i < stored.n_lines; ++i) {
            const aim_scene_polyline *l = &stored.lines[i];
            CHECK(l->n_pts >= 3 && l->atom_a >= 0 && l->atom_b >= 0 && l->atom_a != l->atom_b,
                  "bond path %d joins two nuclei through the saddle (%d pts, %d-%d)", (int)i, (int)l->n_pts,
                  (int)l->atom_a, (int)l->atom_b);
            /* The ends of a joined path are where the stored tracer reached its attractors (it stops inside a capture
             * radius of the nucleus, 0.064 bohr short of H here), and the path runs through its bond critical point. */
            const double *a = stored.line_pts_xyz + 3 * l->pt_offset;
            const double *b = stored.line_pts_xyz + 3 * (l->pt_offset + l->n_pts - 1);
            if (l->atom_a >= 0 && l->atom_a < 3 && l->atom_b >= 0 && l->atom_b < 3) {
                const double *na = stored.atom_xyz + 3 * l->atom_a, *nb = stored.atom_xyz + 3 * l->atom_b;
                CHECK(hypot(hypot(a[0] - na[0], a[1] - na[1]), a[2] - na[2]) < 0.1 &&
                      hypot(hypot(b[0] - nb[0], b[1] - nb[1]), b[2] - nb[2]) < 0.1,
                      "bond path %d ends at its nuclei", (int)i);
            }
            int through_bcp = 0;
            for (int32_t c = 0; c < stored.n_cps; ++c) {
                if (stored.cps[c].signature != -1) continue;
                for (int32_t k = 0; k < l->n_pts; ++k) {
                    const double *q = stored.line_pts_xyz + 3 * (l->pt_offset + k);
                    if (hypot(hypot(q[0] - stored.cps[c].xyz[0], q[1] - stored.cps[c].xyz[1]),
                              q[2] - stored.cps[c].xyz[2]) < 1e-9) through_bcp = 1;
                }
            }
            CHECK(through_bcp, "bond path %d runs through a bond critical point", (int)i);
        }
    }
    aim_scene_free(&stored);
    aim_scene_free(&evaluated);

    aim_scene refused;
    memset(&refused, 0, sizeof(refused));
    CHECK(aim_scene_build_stored(h5, NULL, AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_CONTOURS, &refused) ==
          AIM_ERR_UNSUPPORTED && refused.n_atoms == 0, "a layer that needs the density is refused");
    aim_scene_free(&refused);

    aim_ctx_destroy(ctx);
    (void)remove(h5);
    return failed ? 1 : 0;
}
