/*
 * test_basis.c -- Boys functions F_0 to F_12 against Gauss-Legendre quadrature for T from 0 to 95, and the analytic
 * spherical (to 13i) and Cartesian (to 28i) AO jets: a unit overlap diagonal, an orthonormal i shell, K - G =
 * -lap/4 at a point, and the density gradient and electric field against central differences.
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void)
{
    /* 3. Boys function accuracy across T in [0, 100] (verified against 4-pt Gauss-Legendre on 256 panels) */
    const double t_grid[8] = {0.0, 1e-16, 1e-6, 0.25, 4.5, 17.9, 35.0, 95.0};
    double f_out[8 * 13] = {0.0};
    if (aim_boys_batch(12, 8, t_grid, f_out) != AIM_OK) return 1;
    static const double gl4_x[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
    static const double gl4_w[4] = { 0.3478548451374538,  0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
    for (int i = 0; i < 8; ++i) {
        double T = t_grid[i];
        for (int m = 0; m <= 12; ++m) {
            double ref = 0.0;
            const int NPAN = 256;
            for (int k = 0; k < NPAN; ++k) {
                double a0 = (double)k / (double)NPAN;
                double half = 0.5 / (double)NPAN;
                double mid = a0 + half;
                for (int q = 0; q < 4; ++q) {
                    double u = mid + half * gl4_x[q];
                    ref += half * gl4_w[q] * pow(u, 2.0 * (double)m) * exp(-T * u * u);
                }
            }
            if (fabs(f_out[i * 13 + m] - ref) / (fabs(ref) + 1e-30) > 1e-13) {
                fprintf(stderr, "FAIL: Boys F_%d(%.3e) = %.15e vs %.15e\n", m, T, f_out[i * 13 + m], ref);
                return 1;
            }
        }
    }

    /* 4. Spherical (1s..13i) & Cartesian (1s..28i) analytic jets + McMurchie-Davidson S_ii == 1 */
    for (int cart = 0; cart <= 1; ++cart) {
        const double Z[2] = {2.0, 1.0};
        const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.5};
        /* Test shells all the way through h (l=5) and i (l=6)! */
        const int32_t sh_atom[7] = {0, 0, 0, 0, 1, 1, 1};
        const int32_t sh_l[7]    = {0, 2, 4, 6, 1, 3, 5};
        const int32_t sh_np[7]   = {1, 1, 1, 1, 1, 1, 1};
        const double exps[7]     = {1.4, 0.9, 0.55, 0.45, 1.1, 0.7, 0.5};
        const double cfs[7]      = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};

        int32_t nao = 0;
        for (int k = 0; k < 7; ++k) nao += aim_shell_ncomp(sh_l[k], cart);
        double *C = (double *)calloc((size_t)nao, sizeof(double));
        for (int32_t mu = 0; mu < nao; ++mu) C[mu] = 0.08 * cos(0.7 * (double)(mu + 1));
        const double occ[1] = {1.0};

        aim_wfn *wfn = aim_wfn_create_gto(2, Z, xyz, 7, sh_atom, sh_l, sh_np, exps, cfs, cart, 1, 1, occ, C);
        if (!wfn || aim_wfn_nao(wfn) != nao) return 1;

        /* Verify McMurchie-Davidson overlap diagonal S[mu,mu] == 1.0 for every s..i AO! */
        double *S = (double *)calloc((size_t)(nao * nao), sizeof(double));
        aim_md_int1e(wfn, S, NULL, NULL);
        for (int32_t mu = 0; mu < nao; ++mu) {
            if (fabs(S[mu * nao + mu] - 1.0) > 1e-12) {
                fprintf(stderr, "FAIL: S[%d,%d] = %.15f != 1.0 (cart=%d)\n", (int)mu, (int)mu, S[mu * nao + mu], cart);
                return 1;
            }
        }
        /* For Spherical Harmonics (cart=0), concentric shells of same or different l on same atom are orthogonal! */
        if (cart == 0) {
            int32_t n0 = aim_shell_ncomp(0, 0) + aim_shell_ncomp(2, 0) + aim_shell_ncomp(4, 0) + aim_shell_ncomp(6, 0);
            /* Check within the 13-component i-shell block that S == I_13 to 1e-12! */
            int32_t i_start = n0 - 13;
            for (int32_t a = i_start; a < n0; ++a) {
                for (int32_t b = i_start; b < n0; ++b) {
                    double tgt = (a == b) ? 1.0 : 0.0;
                    if (fabs(S[a * nao + b] - tgt) > 1e-12) {
                        fprintf(stderr, "FAIL: Spherical 13i orthogonality error %.3e\n", fabs(S[a * nao + b] - tgt));
                        return 1;
                    }
                }
            }
        }
        free(S);

        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        const double pt[3] = {0.23, -0.31, 0.64};
        double rho = 0.0, grad[3] = {0.0}, hess[9] = {0.0}, lap = 0.0, G = 0.0, K = 0.0;
        aim_eval_density_batch(ctx, wfn, 1, pt, 2, 1, &rho, grad, hess, &lap, &G, &K);
        if (fabs((K - G) - (-0.25 * lap)) > 1e-12) return 1;

        const double h = 1e-6;
        double phi_t = 0.0, E_t[3] = {0.0};
        aim_eval_maxwell_fields_batch(ctx, wfn, 1, pt, -1, &phi_t, E_t, NULL, NULL, NULL);
        for (int ax = 0; ax < 3; ++ax) {
            double pp[3] = {pt[0], pt[1], pt[2]}, pm[3] = {pt[0], pt[1], pt[2]};
            pp[ax] += h; pm[ax] -= h;
            double rp = 0.0, rm = 0.0, gp[3], gm[3], ptp = 0.0, ptm = 0.0;
            aim_eval_density_batch(ctx, wfn, 1, pp, 1, 0, &rp, gp, NULL, NULL, NULL, NULL);
            aim_eval_density_batch(ctx, wfn, 1, pm, 1, 0, &rm, gm, NULL, NULL, NULL, NULL);
            if (fabs(grad[ax] - (rp - rm) / (2.0 * h)) > 1e-7) return 1;
            aim_eval_maxwell_fields_batch(ctx, wfn, 1, pp, -1, &ptp, NULL, NULL, NULL, NULL);
            aim_eval_maxwell_fields_batch(ctx, wfn, 1, pm, -1, &ptm, NULL, NULL, NULL, NULL);
            if (fabs(E_t[ax] - (-(ptp - ptm) / (2.0 * h))) > 1e-7) return 1;
        }
        /* the cheap serial check of the density and field batches: the serial backend gives the same bits */
        {
            enum { NB = 256 };
            static double pts[3 * NB], rho_t[NB], rho_s[NB], g_t[3 * NB], g_s[3 * NB], h_t[9 * NB], h_s[9 * NB];
            static double lap_t[NB], lap_s[NB], G_t[NB], G_s[NB], K_t[NB], K_s[NB];
            static double phi_ft[NB], phi_fs[NB], E_ft[3 * NB], E_fs[3 * NB];
            for (int i = 0; i < NB; ++i) {
                pts[3 * i + 0] = 0.9 * sin(0.37 * (double)i);
                pts[3 * i + 1] = 0.9 * cos(0.53 * (double)i);
                pts[3 * i + 2] = -0.6 + 2.7 * (double)i / (double)NB;
            }
            aim_ctx *ser = aim_ctx_create(AIM_EXEC_SERIAL, 1);
            aim_eval_density_batch(ctx, wfn, NB, pts, 2, 1, rho_t, g_t, h_t, lap_t, G_t, K_t);
            aim_eval_density_batch(ser, wfn, NB, pts, 2, 1, rho_s, g_s, h_s, lap_s, G_s, K_s);
            aim_eval_maxwell_fields_batch(ctx, wfn, NB, pts, -1, phi_ft, E_ft, NULL, NULL, NULL);
            aim_eval_maxwell_fields_batch(ser, wfn, NB, pts, -1, phi_fs, E_fs, NULL, NULL, NULL);
            aim_ctx_destroy(ser);
            if (memcmp(rho_t, rho_s, sizeof(rho_t)) || memcmp(g_t, g_s, sizeof(g_t)) || memcmp(h_t, h_s, sizeof(h_t)) ||
                memcmp(lap_t, lap_s, sizeof(lap_t)) || memcmp(G_t, G_s, sizeof(G_t)) || memcmp(K_t, K_s, sizeof(K_t)) ||
                memcmp(phi_ft, phi_fs, sizeof(phi_ft)) || memcmp(E_ft, E_fs, sizeof(E_ft))) {
                fprintf(stderr, "FAIL: density or field batch differs between serial and threads (cart=%d)\n", cart);
                return 1;
            }
        }
        aim_ctx_destroy(ctx);
        aim_wfn_destroy(wfn);
        free(C);
    }

    printf("PASS: Boys functions and analytic AO jets\n");
    return 0;
}
