/*
 * test_basins_he.c -- Separated He fragments (RHF/6-31G, PySCF), two atoms at 8 and at 34 bohr and three far apart:
 * each basin holds two electrons, with and without IQA.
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

    /* 9d4. Separated fragments (He atoms, PySCF RHF/6-31G): each basin holds two electrons at every distance.
     * Without IQA, probing used to stop where rho fell below 1e-10 and a ray still inside ran on to infinity,
     * through the other atom: at 34 bohr each atom held all four. he3: a third atom off the line. */
    {
        static const char *const file[3] = {"he2_8bohr_631g", "he2_34bohr_631g", "he3_far_631g"};
        for (int m = 0; m < 3; ++m) {
            char path[1024];
            int32_t fmt = 0, rep = 0, st = 0;
            double oerr = 1.0;
            snprintf(path, sizeof(path), "%s/tests/data/%s.wfx", AIM_SOURCE_DIR, file[m]);
            aim_wfn *w = aim_wfn_load_file(path, &fmt, &oerr, &rep, &st);
            if (!w) {
                fprintf(stderr, "FAIL: cannot load %s\n", path);
                return 1;
            }
            for (int a = 0; a < (m == 2 ? 3 : 2); ++a) {
                for (int iqa = 0; iqa <= (m == 1 && a == 0); ++iqa) {
                    aim_atom_result ar;
                    aim_basin_report r;
                    if (aim_integrate_atom_adaptive(ctx, w, a, 24, 48, 5e-5, 3e-3, 400000, iqa, &ar, &r) !=
                            AIM_OK ||
                        !r.converged || r.n_unconverged_panels != 0 || fabs(ar.N - 2.0) > 1e-5) {
                        fprintf(stderr, "FAIL: %s atom %d iqa %d N=%.7f converged=%d\n", file[m], a, iqa, ar.N,
                                r.converged);
                        return 1;
                    }
                }
            }
            aim_wfn_destroy(w);
        }
    }

    aim_ctx_destroy(ctx);
    printf("PASS: separated He fragments\n");
    return 0;
}
