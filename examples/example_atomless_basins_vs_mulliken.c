/*
 * example_atomless_basins_vs_mulliken.c — Atomless Floating/Ghost Centers (Z = 0):
 *                                         Real Physical AIM Basins vs Mulliken Basis Artifacts
 *
 * Demonstrates AIM generality on ghost/floating-Gaussian basis sets (electride-like
 * non-nuclear attractors vs counterpoise ghost basis centers in H2): AIM partitioning
 * depends purely on physical rho(r) and grad(rho) . n = 0, whereas Mulliken assigns
 * unphysical basis-label populations to Z = 0 centers.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_example_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_EXAMPLE_THREAD_COUNT
#define AIM_EXAMPLE_THREAD_COUNT 0
#endif

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

int main(void)
{
    const int32_t thread_count = aim_example_thread_count(AIM_EXAMPLE_THREAD_COUNT);
    if (thread_count < 0) return 2;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, thread_count);
    if (!ctx) return 1;

    /* Part 1: Ghost basis center at midpoint of H2 with Z = 0 carrying large fraction of basis weight.
     * H2 symmetric GTO at +-1.2 bohr + diffuse s-GTO at (0,0,0) with Z=0, matching total physical bonding density. */
    {
        const double Z[3] = {1.0, 0.0, 1.0};
        const double xyz[9] = {0.0, 0.0, -1.20,  0.0, 0.0, 0.0,  0.0, 0.0, 1.20};
        const int32_t sh_at[3] = {0, 1, 2};
        const int32_t sh_l[3] = {0, 0, 0};
        const int32_t sh_np[3] = {1, 1, 1};
        const double exps[3] = {1.20, 0.45, 1.20};
        const double cfs[3]  = {1.0, 1.0, 1.0};
        const double occ[1]  = {2.0};
        /* Normalize MO in 3x3 overlap */
        double rawC[3] = {0.45, 0.26, 0.45};
        aim_wfn *w0 = aim_wfn_create_gto(3, Z, xyz, 3, sh_at, sh_l, sh_np, exps, cfs, 0, 1, 1, occ, rawC);
        if (!expect(w0 != NULL, "create H2+ghost GTO wfn")) return 1;
        double S[9];
        if (!expect(aim_md_int1e(w0, S, NULL, NULL) == AIM_OK, "compute 3x3 AO overlap")) return 1;
        double norm2 = 0.0;
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) norm2 += rawC[i] * S[3 * i + j] * rawC[j];
        double inv = 1.0 / sqrt(norm2);
        for (int i = 0; i < 3; ++i) rawC[i] *= inv;
        aim_wfn_destroy(w0);

        aim_wfn *w = aim_wfn_create_gto(3, Z, xyz, 3, sh_at, sh_l, sh_np, exps, cfs, 0, 1, 1, occ, rawC);
        if (!expect(w != NULL, "normalized H2+ghost GTO")) return 1;
        aim_md_int1e(w, S, NULL, NULL);

        /* Mulliken populations per basis center: P_ij S_ij with P = 2 * C * C^T */
        double mull[3] = {0.0, 0.0, 0.0};
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                mull[i] += 2.0 * rawC[i] * rawC[j] * S[3 * i + j];
            }
        }

        aim_cp cps[16];
        aim_cp_search_report rep;
        memset(&rep, 0, sizeof(rep));
        if (!expect(aim_search_critical_points(ctx, w, NULL, 16, cps, &rep) == AIM_OK, "CP search")) return 1;

        aim_atom_result bas[8];
        aim_density_basins_report brep;
        memset(&brep, 0, sizeof(brep));
        int32_t rc = aim_integrate_density_basins(ctx, w, NULL, 1e-4, 0, 8, bas, NULL, &brep);
        if (!expect(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "density basins")) return 1;

        printf("Part 1 (Ghost counterpoise center Z=0 at H2 midpoint):\n");
        printf("  Mulliken: H1=%.4f, Ghost(Z=0)=%.4f (artifact!), H2=%.4f\n", mull[0], mull[1], mull[2]);
        printf("  AIM CPs : n=%d b=%d r=%d c=%d (euler=%d); physical AIM basins=%d\n",
               (int)rep.counts_nbrc[0], (int)rep.counts_nbrc[1], (int)rep.counts_nbrc[2],
               (int)rep.counts_nbrc[3], (int)rep.euler, (int)brep.n_basins);
        for (int b = 0; b < brep.n_basins; ++b) {
            printf("    Basin %d (Z=%.1f): N=%.6f\n", (int)b, bas[b].nuclear_charge, bas[b].N);
        }
        /* Density has one attractor on each side of the midpoint ghost. */
        if (!expect(mull[1] > 0.5 && brep.n_basins == 2 && rep.counts_nbrc[0] == 2 &&
                    brep.n_non_nuclear == 0 && fabs(bas[0].N - 1.0) < 1e-3 && fabs(bas[1].N - 1.0) < 1e-3, "Mulliken vs physical AIM contrast")) return 1;
        aim_wfn_destroy(w);
    }

    /* Part 2: True Electride / Interstitial Atomless Electron Packet (Z = 0 floating Gaussian trap well separated at origin)
     * flanked by two separated He nuclei at +-4.5 bohr: real (3,-3) non-nuclear attractor appears with N ~ 2! */
    {
        const double Z[3] = {2.0, 0.0, 2.0};
        const double xyz[9] = {0.0, 0.0, -4.5,  0.0, 0.0, 0.0,  0.0, 0.0, 4.5};
        const int32_t sh_at[3] = {0, 1, 2};
        const int32_t sh_l[3] = {0, 0, 0};
        const int32_t sh_np[3] = {1, 1, 1};
        const double exps[3] = {1.8, 0.65, 1.8};
        const double cfs[3] = {1.0, 1.0, 1.0};
        const double occ[3] = {2.0, 2.0, 2.0};
        const double C[9] = {
            1.0, 0.0, 0.0,
            0.0, 0.0, 1.0,
            0.0, 1.0, 0.0
        };
        aim_wfn *w = aim_wfn_create_gto(3, Z, xyz, 3, sh_at, sh_l, sh_np, exps, cfs, 0, 1, 3, occ, C);
        if (!expect(w != NULL, "electride floating-Gaussian state")) return 1;
        aim_cp cps[16];
        aim_cp_search_report rep;
        memset(&rep, 0, sizeof(rep));
        if (!expect(aim_search_critical_points(ctx, w, NULL, 16, cps, &rep) == AIM_OK &&
                    rep.counts_nbrc[0] == 3 && rep.euler == 1,
                    "interstitial atomless (3,-3) electride attractor detected")) {
            return 1;
        }
        aim_atom_result bas[8];
        aim_density_basins_report brep;
        memset(&brep, 0, sizeof(brep));
        int32_t rc = aim_integrate_density_basins(ctx, w, NULL, 1e-4, 0, 8, bas, NULL, &brep);
        if (!expect((rc == AIM_OK || rc == AIM_ERR_CONVERGE) && brep.n_basins == 3 && brep.n_non_nuclear >= 1,
                    "electride atomless basin integrated with Z=0, N~2.0")) {
            return 1;
        }
        double total_n = 0.0, interstitial_n = 0.0;
        for (int b = 0; b < brep.n_basins; ++b) {
            total_n += bas[b].N;
            if (bas[b].nuclear_charge == 0.0) interstitial_n += bas[b].N;
        }
        if (!expect(fabs(total_n - 6.0) < 1e-3 && fabs(interstitial_n - 2.0) < 1e-3,
                    "six electrons in the three basins, including two in the interstitial basin")) return 1;
        printf("Part 2 (Atomless floating-Gaussian electride Z=0 between two He atoms):\n");
        for (int b = 0; b < brep.n_basins; ++b) {
            printf("  Basin %d (Z=%.1f, z=%+.2f): N=%.6f\n",
                   (int)b, bas[b].nuclear_charge, bas[b].center[2], bas[b].N);
        }
        aim_wfn_destroy(w);
    }

    aim_ctx_destroy(ctx);
    printf("PASS: Atomless (Z=0) counterpoise vs electride non-nuclear AIM basins verified.\n");
    return 0;
}
