/*
 * test_basins_li2.c -- Li2 (RHF/def2-TZVP) has a density maximum midway between the nuclei: with the three
 * attractors the basins hold the six electrons and each Lagrangian vanishes, a non-finite attractor is refused, and
 * with the nuclei alone the missing attractor is reported as unconverged.
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);

    /* 9d3. Li2 RHF/def2-TZVP: a density maximum midway between the nuclei. With the three attractors given,
     * the three basins hold the six electrons and each Lagrangian vanishes. */
    {
        static const double att[9] = {0.0, 0.0, -2.5255, 0.0, 0.0, 2.5255, 0.0, 0.0, 0.0};
        char path[1024];
        int32_t fmt = 0, rep = 0, st = 0;
        double oerr = 1.0;
        aim_atom_result li, nna;
        aim_basin_report r1, r2;
        snprintf(path, sizeof(path), "%s/tests/data/li2_rhf_def2tzvp.wfx", AIM_SOURCE_DIR);
        aim_wfn *w = aim_wfn_load_file(path, &fmt, &oerr, &rep, &st);
        if (!w || aim_integrate_attractor_basin(ctx, w, 3, att, 0, 48, 48, 5e-5, 400000, &li, &r1) != AIM_OK ||
            aim_integrate_attractor_basin(ctx, w, 3, att, 2, 48, 48, 5e-5, 400000, &nna, &r2) != AIM_OK) {
            fprintf(stderr, "FAIL: Li2 attractor basins (%s)\n", path);
            return 1;
        }
        {
            double bad[9];
            memcpy(bad, att, sizeof(bad));
            bad[6] = nan("");
            aim_atom_result x;
            if (aim_integrate_attractor_basin(ctx, w, 3, bad, 2, 48, 48, 5e-5, 0, &x, NULL) != AIM_ERR_ARG ||
                aim_integrate_attractor_basin(ctx, w, 3, bad, 0, 48, 48, 5e-5, 0, &x, NULL) != AIM_ERR_ARG) {
                fprintf(stderr, "FAIL: a non-finite attractor was accepted\n");
                return 1;
            }
        }
        printf("Li2: q(Li)=%.6f N(midpoint)=%.6f sumN-6=%.1e L=%.1e %.1e\n", li.q, nna.N, 2.0 * li.N + nna.N - 6.0,
               li.L, nna.L);
        if (!r1.converged || !r2.converged || li.nuclear_charge != 3.0 || nna.nuclear_charge != 0.0 ||
            fabs(2.0 * li.N + nna.N - 6.0) > 1e-4 || fabs(li.L) > 1e-4 || fabs(nna.L) > 1e-4 ||
            fabs(li.q - 0.527) > 2e-3 || fabs(nna.N - 1.053) > 3e-3) {
            fprintf(stderr, "FAIL: Li2 attractor gates\n");
            return 1;
        }
        aim_wfn_destroy(w);
    }

    /* 9d5. Li2 with the nuclei as the only attractors: the maximum between them is missing from the list, and
     * the report must say so. */
    {
        char path[1024];
        int32_t fmt = 0, rep = 0, st = 0;
        double oerr = 1.0;
        aim_atom_result ar;
        aim_basin_report r;
        memset(&ar, 0, sizeof(ar));
        memset(&r, 0, sizeof(r));
        snprintf(path, sizeof(path), "%s/tests/data/li2_rhf_def2tzvp.wfx", AIM_SOURCE_DIR);
        aim_wfn *w = aim_wfn_load_file(path, &fmt, &oerr, &rep, &st);
        if (!w || aim_integrate_atom_adaptive(ctx, w, 0, 24, 48, 5e-5, 3e-3, 0, 0, &ar, &r) != AIM_OK ||
            r.converged || r.n_unconverged_panels == 0) {
            fprintf(stderr, "FAIL: Li2 with a missing attractor reports converged=%d unresolved=%d\n", r.converged,
                    r.n_unconverged_panels);
            return 1;
        }
        aim_wfn_destroy(w);
    }

    aim_ctx_destroy(ctx);
    printf("PASS: Li2 attractor basins\n");
    return 0;
}
