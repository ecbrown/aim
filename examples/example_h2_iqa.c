/*
 * example_h2_iqa.c — Minimal C17 Quantum-Chemistry Linkage Example for libaim
 *
 * Demonstrates constructing a Spherical-Harmonic GTO wavefunction in memory,
 * searching for critical points, and integrating zero-flux atomic basins + 3D IQA
 * across native OS threads.
 * Copyright (C) 2026 Eric Brown
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>

int main(void)
{
    const double R = 2.0;
    const double al = 0.65;
    const double Z[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, R};
    const int32_t sh_atom[2] = {0, 1};
    const int32_t sh_l[2]    = {0, 0};
    const int32_t sh_np[2]   = {1, 1};
    const double exps[2]     = {al, al};
    const double cfs[2]      = {1.0, 1.0};
    const double S12 = exp(-0.5 * al * R * R);
    const double c_mo = 1.0 / sqrt(2.0 * (1.0 + S12));
    const double occ[1] = {1.0};
    const double C[2]   = {c_mo, c_mo};

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 0); /* 0: every processor */
    aim_wfn *wfn = aim_wfn_create_gto(2, Z, xyz, 2, sh_atom, sh_l, sh_np, exps, cfs, 0, 1, 1, occ, C);
    if (!ctx || !wfn) {
        return 1;
    }

    aim_cp cps[6];
    int32_t nbrc[4] = {0}, euler = 0;
    int32_t ncps = aim_find_critical_points(ctx, wfn, 6, cps, nbrc, &euler);

    aim_atom_result atoms[2];
    double summary[4] = {0.0};
    aim_integrate_basins(ctx, wfn, 18, 32, 36, 1, atoms, NULL, summary);

    printf("AIM %d.%d.%d | H2+ (R = %.2f bohr) | CPs = %d (%d,%d,%d,%d), Euler = %d\n",
           (int)aim_version_major(), (int)aim_version_minor(), (int)aim_version_patch(),
           R, (int)ncps, (int)nbrc[0], (int)nbrc[1], (int)nbrc[2], (int)nbrc[3], (int)euler);
    for (int a = 0; a < 2; ++a) {
        printf("  Atom %d: N = %.6f, q = %+.6f, G = %.6f, L = %+.2e, V_IQA = %.6f, E_IQA = %.6f Ha\n",
               a, atoms[a].N, atoms[a].q, atoms[a].G, atoms[a].L, atoms[a].V_IQA, atoms[a].E_IQA);
    }
    printf("  Unforced closure: sum(N)-N = %+.2e, sum(E_IQA) = %.6f Ha\n", summary[0], summary[2]);

    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    return 0;
}
