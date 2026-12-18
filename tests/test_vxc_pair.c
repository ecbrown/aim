/*
 * test_vxc_pair.c — Interbasin exchange-correlation energy V_xc(A,B): pruned pair grid,
 *                   second-order basin multipole far field, and the two-centre limit
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int g_fail = 0;
static int g_n_multipole = -1, g_n_direct = -1;

static void on_progress(const aim_progress_event *ev, void *user)
{
    (void)user;
    int nm = 0, nd = 0;
    if (ev && ev->phase && ev->detail && strcmp(ev->phase, "vxc") == 0 &&
        sscanf(ev->detail, "V_xc pairs: %d multipole, %d direct", &nm, &nd) == 2) {
        g_n_multipole = nm;
        g_n_direct = nd;
    }
}

static void check(int ok, const char *what, double got, double want, double tol)
{
    printf("%s %-58s got % .12e want % .12e tol %.1e\n", ok ? "ok  " : "FAIL", what, got, want, tol);
    if (!ok) g_fail = 1;
}

static int set(aim_ctx *ctx, const char *k, double v)
{
    if (aim_ctx_set_param_f64(ctx, k, v) != AIM_OK) {
        printf("FAIL cannot set %s\n", k);
        g_fail = 1;
        return 0;
    }
    return 1;
}

/* V_xc and delta matrices over all basins */
static int run_pair(aim_ctx *ctx, aim_wfn *w, int32_t n, double *vxc, double *del)
{
    aim_aom_atom_result aom[3];
    int32_t rc = aim_compute_aom_localization(ctx, w, n, NULL, aom, NULL, del, vxc);
    if (rc != AIM_OK) {
        printf("FAIL aim_compute_aom_localization rc=%d\n", (int)rc);
        g_fail = 1;
    }
    return rc == AIM_OK;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 1;
    aim_ctx_set_progress(ctx, on_progress, NULL);

    /* 1. Two-centre limit: RHF Li2 at R = 20 bohr (three doubly occupied orbitals, so the off-diagonal orbital-pair
     *    moments enter the multipole expansion). The 2sigma_g valence pair splits evenly between the basins, so
     *    V_xc(A,B) -> -sum_s (1/2)(1/2)/R = -delta(A,B)/(2R) with delta = 1, up to O(R^-3) corrections. */
    {
        const double R = 20.0;
        double Z[2] = {3.0, 3.0}, xyz[6] = {0, 0, 0, 0, 0, R}, e = 0.0;
        aim_wfn *w = aim_wfn_from_geometry(ctx, 2, Z, xyz, 0, 0, &e);
        if (!w) { printf("FAIL Li2 wavefunction\n"); return 1; }
        double v_direct[4] = {0}, d_direct[4] = {0}, v_far[4] = {0}, d_far[4] = {0};
        int ok = set(ctx, "quad.tol", 1e-4) && set(ctx, "obs.vxc_pair_tol", 1e-4) &&
                 set(ctx, "obs.vxc_far_tol", 0.0) && run_pair(ctx, w, 2, v_direct, d_direct);
        int direct_pairs = g_n_direct;
        ok = ok && set(ctx, "obs.vxc_far_tol", 1e-2) && set(ctx, "obs.vxc_far_ratio", 1.0) &&
             run_pair(ctx, w, 2, v_far, d_far);
        if (ok) {
            check(direct_pairs == 1, "Li2 R=20: far field off -> pair summed directly", direct_pairs, 1, 0.0);
            check(g_n_multipole == 1, "Li2 R=20: far field on -> pair expanded", g_n_multipole, 1, 0.0);
            check(fabs(d_direct[1] - 1.0) < 1e-6, "Li2 R=20: delta(A,B) = 1", d_direct[1], 1.0, 1e-6);
            check(fabs(v_direct[1] + d_direct[1] / (2.0 * R)) < 1e-4, "Li2 R=20: direct V_xc = -delta/(2R)",
                  v_direct[1], -d_direct[1] / (2.0 * R), 1e-4);
            check(fabs(v_far[1] - v_direct[1]) < 1e-8, "Li2 R=20: multipole V_xc = direct V_xc",
                  v_far[1], v_direct[1], 1e-8);
            check(v_far[1] == v_far[2], "Li2 R=20: V_xc symmetric", v_far[2], v_far[1], 0.0);
        }
        aim_wfn_destroy(w);
        set(ctx, "obs.vxc_far_tol", 1e-6);
        set(ctx, "obs.vxc_far_ratio", 2.5);
    }

    /* 2. Water: on the AOM grid itself (pair tolerance = quadrature tolerance) the default point pruning
     *    changes V_xc by no more than its bounded dropped mass allows, and the mirror-equivalent O-H pairs agree. */
    {
        double Z[3] = {8.0, 1.0, 1.0}, xyz[9] = {0, 0, 0.2217, 0, 1.4309, -0.8867, 0, -1.4309, -0.8867}, e = 0.0;
        aim_wfn *w = aim_wfn_from_geometry(ctx, 3, Z, xyz, 0, 0, &e);
        if (!w) { printf("FAIL water wavefunction\n"); return 1; }
        double v0[9] = {0}, d0[9] = {0}, v1[9] = {0}, d1[9] = {0};
        int ok = set(ctx, "quad.tol", 1e-3) && set(ctx, "obs.vxc_pair_tol", 1e-3) &&
                 set(ctx, "obs.vxc_prune_mass", 0.0) && run_pair(ctx, w, 3, v0, d0) &&
                 set(ctx, "obs.vxc_prune_mass", 1e-8) && run_pair(ctx, w, 3, v1, d1);
        if (ok) {
            for (int p = 0; p < 3; ++p) {
                int a = p == 2 ? 1 : 0, b = p == 0 ? 1 : 2;
                char what[96];
                snprintf(what, sizeof what, "H2O: pruned V_xc(%d,%d) = unpruned", a, b);
                check(fabs(v1[3 * a + b] - v0[3 * a + b]) < 1e-6, what, v1[3 * a + b], v0[3 * a + b], 1e-6);
            }
            check(fabs(v1[1] - v1[2]) < 1e-10 * fabs(v1[1]), "H2O: V_xc(O,H1) = V_xc(O,H2)", v1[2], v1[1], 1e-10);
            check(v1[1] < -0.2 && v1[1] > -0.3, "H2O: V_xc(O,H) in [-0.3, -0.2] Ha", v1[1], -0.2566, 0.05);
        }
        aim_wfn_destroy(w);
    }

    aim_ctx_destroy(ctx);
    printf(g_fail ? "test_vxc_pair: FAILED\n" : "test_vxc_pair: all checks passed\n");
    return g_fail;
}
