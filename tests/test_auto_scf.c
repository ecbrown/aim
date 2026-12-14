/*
 * test_auto_scf.c -- Auto mode: a geometry-only molecular RHF of H2 (energy between -1.15 and -1.12 hartree) and
 * the local test of its bond critical point.
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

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

    aim_ctx_destroy(ctx);
    printf("PASS: Auto mode H2 RHF and its bond critical point\n");
    return 0;
}
