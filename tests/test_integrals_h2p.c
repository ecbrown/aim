/*
 * test_integrals_h2p.c -- McMurchie-Davidson integrals of the minimal-basis H2+ model against closed forms: the
 * overlap S12 and the two-electron integral (AA|AA).
 * Copyright (C) 2026 Eric C. Brown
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

    /* Verify McMurchie-Davidson 1e & 2e integrals against closed-form analytical expressions */
    double S_md[4], T_md[4], V_md[4], eri_md[16];
    aim_md_int1e(wfn_h, S_md, T_md, V_md);
    aim_md_int2e_full(ctx, wfn_h, eri_md);
    double eri_aaaa_exact = 2.0 * sqrt(al / 3.14159265358979323846);
    if (fabs(S_md[1] - S12) > 1e-14 || fabs(eri_md[0] - eri_aaaa_exact) > 1e-13) {
        fprintf(stderr, "FAIL: McMurchie-Davidson S12 or (AA|AA) mismatch!\n");
        return 1;
    }

    aim_wfn_destroy(wfn_h);
    aim_ctx_destroy(ctx);
    printf("PASS: McMurchie-Davidson integrals of H2+ against closed forms\n");
    return 0;
}
