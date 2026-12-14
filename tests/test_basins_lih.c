/*
 * test_basins_lih.c -- Basin integration of LiH (RHF/6-31G*, PySCF), whose H rays leave and re-enter the basin: the
 * populations, the Li Lagrangian, the summed IQA energy, and the convergence failure reported for a maximum in the
 * tail of the basis.
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);

    /* 9d'. LiH RHF/6-31G* (PySCF wfn, E_SCF = -7.9806512): the H rays leave and re-enter the basin, so the
     * first-segment rule lost electrons; |L(Li)| gates the crossing position (a loose ascent left 1e-5 hartree);
     * and the sum of E_IQA of aim_integrate_basins. */
    {
        char path[1024];
        int32_t fmt = 0, rep = 0, st = 0;
        double oerr = 1.0, sum[4] = {0.0};
        snprintf(path, sizeof(path), "%s/tests/data/lih_rhf_631gs.wfx", AIM_SOURCE_DIR);
        aim_wfn *w = aim_wfn_load_file(path, &fmt, &oerr, &rep, &st);
        aim_atom_result ar[2], coarse;
        aim_basin_report rc;
        /* a maximum in the tail of the basis behind Li makes the one-attractor-per-nucleus basins unconverged */
        if (!w || aim_integrate_basins(ctx, w, 24, 48, 40, 1, ar, NULL, sum) != AIM_ERR_CONVERGE ||
            aim_integrate_atom_adaptive(ctx, w, 1, 24, 48, 5e-4, 3e-2, 400000, 1, &coarse, &rc) != AIM_OK) {
            fprintf(stderr, "FAIL: LiH basin integration (%s)\n", path);
            return 1;
        }
        printf("LiH IQA: N(Li)=%.6f N(H)=%.6f E=%.7f %.7f dE=%.2e\n", ar[0].N, ar[1].N, ar[0].E_IQA, ar[1].E_IQA,
               sum[2] + 7.980651244);
        if (fabs(sum[0]) > 1e-4 || fabs(ar[0].N - 2.094395) > 1e-4 || fabs(ar[1].N - 1.905604) > 1e-4 || fabs(ar[0].L) > 4e-6 ||
            fabs(sum[2] + 7.980651244) > 3e-3 ||
            fabs(coarse.E_IQA - ar[1].E_IQA) > rc.angular_error_E + 3e-3) {
            fprintf(stderr, "FAIL: LiH gates\n");
            return 1;
        }
        aim_wfn_destroy(w);
    }

    aim_ctx_destroy(ctx);
    printf("PASS: LiH basins with re-entering rays\n");
    return 0;
}
