/*
 * test_basins_h2p.c -- Basin integration of the minimal-basis H2+ model: aim_integrate_basins closes the
 * population and the Lagrangians, and the energy to 3e-3 hartree per atom; adaptive IQA atoms sum to the exact
 * energy within 5e-5 hartree.
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>

int main(void)
{
    /* H2+ in a minimal basis: one s Gaussian (exponent 0.65) on each proton, R = 2 bohr, and the bonding orbital */
    const double Z_h2p[2] = {1.0, 1.0};
    const double R = 2.0;
    const double xyz_h2p[6] = {0.0, 0.0, 0.0, 0.0, 0.0, R};
    const int32_t sh_a[2] = {0, 1}, sh_l[2] = {0, 0}, sh_n[2] = {1, 1};
    const double al = 0.65;
    const double exps_h[2] = {al, al}, cfs_h[2] = {1.0, 1.0};
    const double S12 = exp(-0.5 * al * R * R);
    const double c_mo = 1.0 / sqrt(2.0 * (1.0 + S12));
    const double occ1[1] = {1.0}, C_h2p[2] = {c_mo, c_mo};

    aim_wfn *wfn_h = aim_wfn_create_gto(2, Z_h2p, xyz_h2p, 2, sh_a, sh_l, sh_n, exps_h, cfs_h, 0, 1, 1, occ1, C_h2p);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);

    /* the exact energy of the model, from its one-electron integrals */
    double S_md[4], T_md[4], V_md[4];
    aim_md_int1e(wfn_h, S_md, T_md, V_md);
    double E_1e_md = 0.0;
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            E_1e_md += C_h2p[i] * C_h2p[j] * (T_md[2 * i + j] + V_md[2 * i + j]);
        }
    }
    double E_bo_exact = E_1e_md + 1.0 / R;

    aim_atom_result atoms[2];
    double summary[4] = {0.0};
    aim_integrate_basins(ctx, wfn_h, 32, 32, 48, 1, atoms, NULL, summary);
    /* its energy, at the 3e-3 hartree per atom it converges to */
    if (fabs(summary[0]) > 1e-5 || summary[3] > 2e-4 || fabs(summary[2] - E_bo_exact) > 3e-3) {
        fprintf(stderr, "FAIL: H2+ basin closure dN=%.3e max|L|=%.3e dE=%.3e\n", summary[0], summary[3],
                summary[2] - E_bo_exact);
        return 1;
    }
    /* That call converges each atomic energy to 3e-3 hartree only (its total is 5.0e-4 from the exact value, whatever
     * the mesh arguments), so the energy is gated on the adaptive call with a requested tolerance. */
    double E_adaptive = 0.0;
    for (int32_t a = 0; a < 2; ++a) {
        aim_atom_result ar;
        aim_basin_report r;
        if (aim_integrate_atom_adaptive(ctx, wfn_h, a, 32, 32, 5e-5, 3e-4, 400000, 1, &ar, &r) != AIM_OK ||
            !r.converged) {
            fprintf(stderr, "FAIL: H2+ adaptive IQA, atom %d\n", (int)a);
            return 1;
        }
        E_adaptive += ar.E_IQA;
    }
    if (fabs(E_adaptive - E_bo_exact) > 5e-5) {
        fprintf(stderr, "FAIL: H2+ 3D IQA closure error dE=%.3e\n", fabs(E_adaptive - E_bo_exact));
        return 1;
    }

    aim_wfn_destroy(wfn_h);
    aim_ctx_destroy(ctx);
    printf("PASS: H2+ basin closure and adaptive IQA\n");
    return 0;
}
