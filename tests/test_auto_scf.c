/*
 * test_auto_scf.c -- Auto mode: a geometry-only molecular RHF of H2 (energy between -1.15 and -1.12 hartree) and
 * the local test of its bond critical point.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    {
        const double z_h2[2] = {1.0, 1.0};
        const double xyz_h2[6] = {0.0, 0.0, 0.0,  0.0, 0.0, 1.401};
        double e_auto = 0.0;
        aim_wfn *w_auto = aim_wfn_from_geometry(ctx, 2, z_h2, xyz_h2, 0, 0, &e_auto);
        if (!w_auto || !(e_auto < -1.12 && e_auto > -1.15)) {
            fprintf(stderr, "FAIL: Auto mode H2 RHF expected E in (-1.15,-1.12), got %.6f\n", e_auto);
            return 1;
        }
        aim_cp cp_mid;
        const double seed_mid[3] = {0.0, 0.0, 0.7005};
        aim_refine_and_certify_cp(w_auto, seed_mid, 1e-4, &cp_mid);
        if (!cp_mid.local_test_passed || cp_mid.signature != -1) {
            fprintf(stderr, "FAIL: Auto mode H2 BCP local test failed\n");
            return 1;
        }
        aim_wfn_destroy(w_auto);
    }

    /* Translating the nuclei and orbitals by a shifts the total energy in
     * a uniform field by -Q E.a. Compare H and He+ at the same charge sign
     * conventions; each system has exactly one electron. */
    const double origin[3] = {0.0, 0.0, 0.0};
    const double shift[3] = {1.25, -1.75, 0.5};
    const double field[3] = {0.002, -0.003, 0.004};
    double edot = field[0] * shift[0] + field[1] * shift[1] + field[2] * shift[2];
    for (int charge = 0; charge <= 1; ++charge) {
        double z = charge + 1.0, e0, e1;
        aim_wfn *w0 = aim_wfn_from_geometry_field(ctx, 1, &z, origin, charge, 2, field, &e0);
        aim_wfn *w1 = aim_wfn_from_geometry_field(ctx, 1, &z, shift, charge, 2, field, &e1);
        int ok = w0 && w1 && fabs(e1 - e0 + charge * edot) < 1e-10;
        aim_wfn_destroy(w0);
        aim_wfn_destroy(w1);
        if (!ok) {
            fprintf(stderr, "FAIL: uniform-field translation for charge %d\n", charge);
            aim_ctx_destroy(ctx);
            return 1;
        }
    }

    const double hydrogen = 1.0;
    aim_wfn *odd_auto = aim_wfn_from_geometry(ctx, 1, &hydrogen, origin, 0, 0, NULL);
    aim_wfn *odd_singlet = aim_wfn_from_geometry(ctx, 1, &hydrogen, origin, 0, 1, NULL);
    int spin_ok = odd_auto && !odd_singlet;
    aim_wfn_destroy(odd_auto);
    aim_wfn_destroy(odd_singlet);
    if (!spin_ok) { aim_ctx_destroy(ctx); return 1; }
    const double half_charges[2] = {0.5, 0.5};
    const double x_pair[6] = {-1, 0, 0, 1, 0, 0};
    aim_wfn *fractional = aim_wfn_from_geometry(ctx, 2, half_charges, x_pair, 0, 2, NULL);
    int count_ok = fractional && fabs(aim_wfn_nelec(fractional) - 1.0) < 1e-12;
    aim_wfn_destroy(fractional);
    aim_ctx_destroy(ctx);
    if (!count_ok) { fprintf(stderr, "FAIL: electron count from total nuclear charge\n"); return 1; }
    printf("PASS: Auto mode H2 RHF and its bond critical point\n");
    return 0;
}
