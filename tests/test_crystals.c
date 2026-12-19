/*
 * test_crystals.c -- Periodic crystals: the automatic k-grid selector (a 2D slab, metallic BCC Li, insulating
 * rock-salt LiH), zero flux through the Wigner-Seitz faces and mirror planes, the critical-point counts and Euler
 * characteristic on the 3-torus, and cell integrations under full symmetry against C1.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

int main(void)
{
    /* an experimental route in 0.0.2 (CTest label experimental): Skipped unless AIM_RUN_EXPERIMENTAL=1 */
    if (aim_test_experimental_skipped("periodic/crystal route experimental in 0.0.2 (B27, B18/B19); "
                                      "set AIM_RUN_EXPERIMENTAL=1 to run it"))
        return aim_test_status(0);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_ctx *ctx_ser = aim_ctx_create(AIM_EXEC_SERIAL, 1);

    /* 6. Periodic Crystal AIM: Auto k-Selector, BCC Li (Im-3m), & Rock-Salt LiH (Fm-3m) */
    {
        /* Verify 2D slab vacuum detection (25 bohr vacuum along z -> dim == 2, nk_z == 1) */
        const double slab_lat[9] = {5.0, 0.0, 0.0,  0.0, 5.0, 0.0,  0.0, 0.0, 28.0};
        const double slab_xyz[6] = {0.0, 0.0, 0.0,  2.5, 2.5, 1.8};
        int32_t slab_dim = -1, slab_nk[3] = {0};
        aim_select_kgrid_auto(2, slab_xyz, slab_lat, 0, &slab_dim, slab_nk);
        if (slab_dim != 2 || slab_nk[0] < 3 || slab_nk[1] < 3 || slab_nk[2] != 1) {
            fprintf(stderr, "FAIL: Slab auto-k expected dim=2 nk_z=1, got dim=%d (%d,%d,%d)\n",
                    (int)slab_dim, (int)slab_nk[0], (int)slab_nk[1], (int)slab_nk[2]);
            return 1;
        }

        aim_crystal *bcc = aim_crystal_create_bcc_li(6.597, AIM_KGRID_AUTO);
        if (!bcc) return 1;
        int32_t bcc_dim = 0, bcc_nk[3] = {0}, bcc_nktot = 0, bcc_met = 0;
        double bcc_gap = 1.0;
        aim_crystal_kgrid_info(bcc, &bcc_dim, bcc_nk, &bcc_nktot, &bcc_gap, &bcc_met);
        if (bcc_dim != 3 || bcc_met != 1 || (bcc_nk[0] % 2) != 1 || bcc_nk[0] < 5) {
            fprintf(stderr, "FAIL: BCC Li auto-k expected metallic odd Gamma-centered >=5, got met=%d nk=%d\n",
                    (int)bcc_met, (int)bcc_nk[0]);
            return 1;
        }
        double ws_flux[2] = {1.0, 1.0};
        aim_crystal_verify_ws_zero_flux(bcc, ws_flux);
        if (ws_flux[0] > 1e-13 || ws_flux[1] > 1e-13) {
            fprintf(stderr, "FAIL: BCC Li Wigner-Seitz zero-flux violated: {111}=%.3e {100}=%.3e\n", ws_flux[0], ws_flux[1]);
            return 1;
        }
        int32_t bcc_nbrc[4] = {0}, bcc_euler = 99;
        aim_crystal_torus_topology(bcc, bcc_nbrc, &bcc_euler);
        if (bcc_euler != 0 || bcc_nbrc[0] != 1 || bcc_nbrc[1] != 7 || bcc_nbrc[2] != 12 || bcc_nbrc[3] != 6) {
            fprintf(stderr, "FAIL: BCC Li torus topology expected (1,7,12,6) chi=0, got (%d,%d,%d,%d) chi=%d\n",
                    (int)bcc_nbrc[0], (int)bcc_nbrc[1], (int)bcc_nbrc[2], (int)bcc_nbrc[3], (int)bcc_euler);
            return 1;
        }
        double bcc_sym[8], bcc_c1[8], sum_sym[3], sum_c1[3];
        aim_crystal_integrate_cell_flat(ctx, bcc, AIM_SYM_MAXIMAL, bcc_sym, sum_sym);
        aim_crystal_integrate_cell_flat(ctx, bcc, AIM_SYM_C1,      bcc_c1,  sum_c1);
        if (fabs(bcc_sym[1] - 3.0) > 2e-2 || fabs(bcc_sym[1] - bcc_c1[1]) > 5e-3 || fabs(bcc_sym[6]) > 5e-3) {
            fprintf(stderr, "FAIL: BCC Li cell integration N_sym=%.5f N_c1=%.5f L=%.2e\n", bcc_sym[1], bcc_c1[1], bcc_sym[6]);
            return 1;
        }
        /* the cheap serial check of the crystal kernels: a coarse cell integration over the full sphere and a batch of
         * densities give the same bits on the serial backend as on the threads */
        {
            enum { NB = 64 };
            double c_t[8], c_s[8], cs_t[3], cs_s[3], pts[3 * NB], rho_t[NB], rho_s[NB];
            double g_t[3 * NB], g_s[3 * NB], h_t[9 * NB], h_s[9 * NB], l_t[NB], l_s[NB];
            for (int i = 0; i < NB; ++i) {
                pts[3 * i + 0] = 0.4 * (double)(i % 4);
                pts[3 * i + 1] = 0.3 * (double)((i / 4) % 4);
                pts[3 * i + 2] = 0.2 * (double)(i / 16);
            }
            if (aim_crystal_integrate_cell_flat(ctx, bcc, AIM_SYM_C1, c_t, cs_t) != AIM_OK ||
                aim_crystal_integrate_cell_flat(ctx_ser, bcc, AIM_SYM_C1, c_s, cs_s) != AIM_OK ||
                aim_crystal_eval_density_batch(ctx, bcc, NB, pts, 2, rho_t, g_t, h_t, l_t) != AIM_OK ||
                aim_crystal_eval_density_batch(ctx_ser, bcc, NB, pts, 2, rho_s, g_s, h_s, l_s) != AIM_OK ||
                memcmp(c_t, c_s, sizeof(c_t)) || memcmp(cs_t, cs_s, sizeof(cs_t)) || memcmp(rho_t, rho_s, sizeof(rho_t)) ||
                memcmp(g_t, g_s, sizeof(g_t)) || memcmp(h_t, h_s, sizeof(h_t)) || memcmp(l_t, l_s, sizeof(l_t))) {
                fprintf(stderr, "FAIL: crystal cell integration or density batch differs between serial and threads\n");
                return 1;
            }
        }
        aim_crystal_destroy(bcc);

        aim_crystal *lih = aim_crystal_create_rocksalt_lih(7.716, AIM_KGRID_AUTO);
        if (!lih) return 1;
        int32_t lih_met = 1;
        double lih_gap = 0.0;
        aim_crystal_kgrid_info(lih, NULL, NULL, NULL, &lih_gap, &lih_met);
        if (lih_met != 0 || lih_gap <= 0.02) {
            fprintf(stderr, "FAIL: Rock-Salt LiH auto-k expected insulator gap>0.02, got met=%d gap=%.4f\n",
                    (int)lih_met, lih_gap);
            return 1;
        }
        double lih_flux[2] = {1.0, 1.0};
        aim_crystal_verify_ws_zero_flux(lih, lih_flux);
        if (lih_flux[0] > 1e-13 || lih_flux[1] > 1e-13) {
            fprintf(stderr, "FAIL: Rock-Salt LiH mirror zero-flux violated: %.3e %.3e\n", lih_flux[0], lih_flux[1]);
            return 1;
        }
        int32_t lih_nbrc[4] = {0}, lih_euler = 99;
        aim_crystal_torus_topology(lih, lih_nbrc, &lih_euler);
        if (lih_euler != 0 || lih_nbrc[0] != 2) {
            fprintf(stderr, "FAIL: Rock-Salt LiH torus topology expected n=2 chi=0, got (%d,%d,%d,%d) chi=%d\n",
                    (int)lih_nbrc[0], (int)lih_nbrc[1], (int)lih_nbrc[2], (int)lih_nbrc[3], (int)lih_euler);
            return 1;
        }
        double lih_sym[16], lih_c1[16], lsum_sym[3], lsum_c1[3];
        aim_crystal_integrate_cell_flat(ctx, lih, AIM_SYM_MAXIMAL, lih_sym, lsum_sym);
        aim_crystal_integrate_cell_flat(ctx, lih, AIM_SYM_C1,      lih_c1,  lsum_c1);
        /* Verify ionic charge transfer q(Li) > +0.5, neutral Li+H cell closure, inward BCP < a/4, and Symmetry == C1 on BOTH Li and H */
        if (!(lih_sym[2] > 0.5) || !(lih_sym[7] < 0.25 * 7.716) ||
            fabs(lih_sym[1] + lih_sym[9] - 4.0) > 4e-2 ||
            fabs(lih_sym[1] - lih_c1[1]) > 1.5e-2 || fabs(lih_sym[9] - lih_c1[9]) > 1.5e-2) {
            fprintf(stderr, "FAIL: Rock-Salt LiH cell q(Li)=%.4f N_tot=%.4f |dLi|=%.2e |dH|=%.2e\n",
                    lih_sym[2], lih_sym[1] + lih_sym[9], fabs(lih_sym[1] - lih_c1[1]), fabs(lih_sym[9] - lih_c1[9]));
            return 1;
        }
        aim_crystal_destroy(lih);
    }

    aim_ctx_destroy(ctx_ser);
    aim_ctx_destroy(ctx);
    printf("PASS: periodic crystals\n");
    return 0;
}
