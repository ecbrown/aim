/*
 * test_multipole_center.c - aim_multipole_approx_density_eval_center: the piece of the multipole approximate density that
 * belongs to one center.
 *
 * The approximate density is a sum over centers of Becke-partitioned solid-harmonic expansions, so the pieces of the centers
 * add up, at every point and to every order the evaluation gives (the density, the gradient, the Hessian), to the whole that
 * aim_multipole_approx_density_eval returns; and next to a nucleus the piece of that center is all of the density there.
 * Checked on the LiH of tests/data at degree 2, with the refusals of the center index and of the arguments.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int expect(int cond, const char *msg)
{
    if (!cond) fprintf(stderr, "FAIL: %s\n", msg);
    return cond;
}

int main(void)
{
    int rc_main = 1;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    int32_t st = AIM_OK;
    aim_wfn *w = aim_wfn_load_file(AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx", NULL, NULL, NULL, &st);
    aim_multipole_approx_density *ad = NULL;
    if (!expect(ctx != NULL && w != NULL && st == AIM_OK, "load LiH")) goto done;
    aim_multipole_approx_density_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.lmax = 2;
    int32_t bst = AIM_OK;
    ad = aim_multipole_approx_density_build_wfn(ctx, w, &opt, &bst);
    if (!expect(ad != NULL && bst == AIM_OK, "build the multipole approximate density of LiH at degree 2")) goto done;

    /* the nuclei: the first center is the one of the first atom, as aim_multipole_approx_density_as_source lists them */
    aim_density_source src;
    if (!expect(aim_multipole_approx_density_as_source(ad, &src) == AIM_OK && src.n_centers == 2 && src.center_xyz != NULL,
                "two centers")) goto done;
    const double *li = src.center_xyz, *h = src.center_xyz + 3;
    const double pts[15] = {li[0] + 0.03, li[1] - 0.02, li[2] + 0.04,                   /* next to Li */
                            0.5 * (li[0] + h[0]) + 0.1, 0.5 * (li[1] + h[1]) - 0.2, 0.5 * (li[2] + h[2]),   /* off the axis, between */
                            h[0] - 0.02, h[1] + 0.03, h[2] + 0.02,                      /* next to H */
                            1.1, -0.7, 0.5 * (li[2] + h[2]) + 0.6,
                            -2.5, 1.0, li[2] - 1.0};

    /* the pieces of the two centers add up to the whole, for the value, the gradient and the Hessian */
    double rho_t[5], g_t[15], h_t[45], rho_c[2][5], g_c[2][15], h_c[2][45];
    for (int order = 0; order <= 2; ++order) {
        memset(rho_t, 0, sizeof(rho_t)); memset(g_t, 0, sizeof(g_t)); memset(h_t, 0, sizeof(h_t));
        memset(rho_c, 0, sizeof(rho_c)); memset(g_c, 0, sizeof(g_c)); memset(h_c, 0, sizeof(h_c));
        if (!expect(aim_multipole_approx_density_eval(ad, 5, pts, order, rho_t, g_t, h_t) == AIM_OK &&
                    aim_multipole_approx_density_eval_center(ad, 0, 5, pts, order, rho_c[0], g_c[0], h_c[0]) == AIM_OK &&
                    aim_multipole_approx_density_eval_center(ad, 1, 5, pts, order, rho_c[1], g_c[1], h_c[1]) == AIM_OK,
                    "evaluate the whole and the two pieces")) goto done;
        int ok = 1;
        for (int i = 0; i < 5; ++i) {
            ok = ok && fabs(rho_c[0][i] + rho_c[1][i] - rho_t[i]) <= 1e-13 * fabs(rho_t[i]) + 1e-18 && rho_t[i] > 0.0;
            if (order >= 1)
                for (int k = 0; k < 3; ++k)
                    ok = ok && fabs(g_c[0][3 * i + k] + g_c[1][3 * i + k] - g_t[3 * i + k]) <= 1e-12 * fabs(g_t[3 * i + k]) + 1e-16;
            if (order >= 2)
                for (int k = 0; k < 9; ++k)
                    ok = ok && fabs(h_c[0][9 * i + k] + h_c[1][9 * i + k] - h_t[9 * i + k]) <= 1e-11 * fabs(h_t[9 * i + k]) + 1e-15;
        }
        if (!expect(ok, "the pieces of the centers add up to the whole")) {
            fprintf(stderr, "      order %d\n", order);
            goto done;
        }
    }

    /* next to a nucleus the density is mostly that center's: the other piece is the tail of its expansion (2e-3 of the density
     * next to Li, 2e-2 next to H, where the density is 30 times smaller and the Li expansion still reaches) */
    if (!expect(rho_c[0][0] > 0.99 * rho_t[0] && fabs(rho_c[1][0]) < 0.01 * rho_t[0] && rho_c[1][2] > 0.95 * rho_t[2] &&
                fabs(rho_c[0][2]) < 0.05 * rho_t[2],
                "next to Li the piece of Li is the density, next to H the piece of H")) {
        fprintf(stderr, "      Li point: %.6e of %.6e; H point: %.6e of %.6e\n", rho_c[0][0], rho_t[0], rho_c[1][2], rho_t[2]);
        goto done;
    }
    /* between the nuclei both centers take part: neither piece is the whole (a piece may be negative where the harmonics of its
     * center are: here the piece of H is -4e-3 of a density of 2.5e-2) */
    if (!expect(fabs(rho_c[0][1]) > 0.01 * rho_t[1] && fabs(rho_c[1][1]) > 0.01 * rho_t[1],
                "between the nuclei the two pieces both count")) {
        fprintf(stderr, "      pieces %.6e and %.6e of %.6e\n", rho_c[0][1], rho_c[1][1], rho_t[1]);
        goto done;
    }

    /* what is refused: no density, a center that does not exist, an order that does not exist, a missing point or output */
    double r1[2], g1[6], h1[18];
    if (!expect(aim_multipole_approx_density_eval_center(NULL, 0, 1, pts, 0, r1, g1, h1) == AIM_ERR_ARG &&
                aim_multipole_approx_density_eval_center(ad, -1, 1, pts, 0, r1, g1, h1) == AIM_ERR_ARG &&
                aim_multipole_approx_density_eval_center(ad, 2, 1, pts, 0, r1, g1, h1) == AIM_ERR_ARG &&
                aim_multipole_approx_density_eval_center(ad, 0, -1, pts, 0, r1, g1, h1) == AIM_ERR_ARG &&
                aim_multipole_approx_density_eval_center(ad, 0, 1, pts, 3, r1, g1, h1) == AIM_ERR_ARG &&
                aim_multipole_approx_density_eval_center(ad, 0, 1, pts, -1, r1, g1, h1) == AIM_ERR_ARG &&
                aim_multipole_approx_density_eval_center(ad, 0, 1, NULL, 0, r1, g1, h1) == AIM_ERR_ARG &&
                aim_multipole_approx_density_eval_center(ad, 0, 1, pts, 0, NULL, g1, h1) == AIM_ERR_ARG &&
                aim_multipole_approx_density_eval_center(ad, 0, 1, pts, 1, r1, NULL, h1) == AIM_ERR_ARG &&
                aim_multipole_approx_density_eval_center(ad, 0, 1, pts, 2, r1, g1, NULL) == AIM_ERR_ARG,
                "refused: no density, a center outside 0..1, a negative count, an order outside 0..2, a missing point, density, gradient or Hessian")) goto done;
    {
        const double bad[3] = {NAN, 0.0, 0.0};
        if (!expect(aim_multipole_approx_density_eval_center(ad, 0, 1, bad, 0, r1, g1, h1) == AIM_ERR_ARG,
                    "refused: a point that is not a number")) goto done;
        /* lower orders do not ask for the higher outputs; no points ask for nothing */
        if (!expect(aim_multipole_approx_density_eval_center(ad, 1, 1, pts, 0, r1, NULL, NULL) == AIM_OK &&
                    aim_multipole_approx_density_eval_center(ad, 1, 1, pts, 1, r1, g1, NULL) == AIM_OK &&
                    aim_multipole_approx_density_eval_center(ad, 1, 0, NULL, 2, NULL, NULL, NULL) == AIM_OK,
                    "a lower order needs no gradient or Hessian, and no points need nothing")) goto done;
    }

    printf("PASS: multipole approximate density: the pieces of the two centers add up to the whole at order 0, 1 and 2\n");
    rc_main = 0;
done:
    aim_multipole_approx_density_destroy(ad);
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    return rc_main;
}
