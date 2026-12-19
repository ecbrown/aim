/*
 * test_basis.c -- Boys functions F_0 to F_12 against Gauss-Legendre quadrature for T from 0 to 95, and the analytic
 * spherical (to 13i) and Cartesian (to 28i) AO jets: a unit overlap diagonal, an orthonormal i shell, K - G =
 * -lap/4 at a point, and the density gradient and electric field against central differences.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* aim_wfn_set_basis_shells: the contraction scheme a wavefunction retains is replaced by a validated deep copy of the
 * caller's, an empty scheme clears it, and data that are not a scheme leave the wavefunction as it was. */
static int shells_equal(const aim_wfn_basis_shells *a, const aim_wfn_basis_shells *b)
{
    if (a->n_shells != b->n_shells || a->n_primitives != b->n_primitives) return 0;
    for (int i = 0; i < a->n_shells; ++i) {
        if (a->center_index[i] != b->center_index[i] || a->angular_momentum[i] != b->angular_momentum[i] ||
            a->is_cartesian[i] != b->is_cartesian[i] || a->group_index[i] != b->group_index[i] ||
            a->coefficients_are_normalized[i] != b->coefficients_are_normalized[i]) return 0;
    }
    for (int i = 0; i <= a->n_shells; ++i) if (a->primitive_offsets[i] != b->primitive_offsets[i]) return 0;
    for (int i = 0; i < a->n_primitives; ++i)
        if (a->exponents[i] != b->exponents[i] || a->contraction_coefficients[i] != b->contraction_coefficients[i]) return 0;
    return 1;
}

static int check_basis_shells(void)
{
    const double Z[2] = {1.0, 1.0}, xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 2.0};
    const int32_t at[2] = {0, 1}, ll[2] = {0, 0}, np[2] = {1, 1};
    const double ex0[2] = {1.0, 1.0}, cf0[2] = {1.0, 1.0}, occ[1] = {1.0}, orb[2] = {0.7, 0.7};
    aim_wfn *w = aim_wfn_create_gto(2, Z, xyz, 2, at, ll, np, ex0, cf0, 0, 1, 1, occ, orb);
    aim_wfn_basis_shells orig, view;
    int ok = 0;
    if (!w || aim_wfn_get_basis_shells(w, &orig) != AIM_OK || orig.n_shells != 2 || orig.n_primitives != 2) {
        fprintf(stderr, "FAIL: the constructor retains its two shells\n");
        goto done;
    }

    /* a scheme of three shells on two atoms: contracted s and p on atom 0, a Cartesian s on atom 1 */
    int32_t center[3] = {0, 0, 1}, lq[3] = {0, 1, 0}, cart[3] = {0, 0, 1}, group[3] = {0, 1, 2}, norm[3] = {1, 0, 1};
    int32_t offsets[4] = {0, 2, 3, 4};
    double expo[4] = {1.5, 0.4, 0.9, 0.7}, coef[4] = {0.6, 0.5, 1.0, 1.0};
    aim_wfn_basis_shells b = {3, 4, center, lq, cart, group, norm, offsets, expo, coef};
    const aim_wfn_basis_shells good = b;

    if (aim_wfn_set_basis_shells(NULL, &b) != AIM_ERR_ARG || aim_wfn_set_basis_shells(w, NULL) != AIM_ERR_ARG ||
        aim_wfn_get_basis_shells(NULL, &view) != AIM_ERR_ARG || aim_wfn_get_basis_shells(w, NULL) != AIM_ERR_ARG) {
        fprintf(stderr, "FAIL: basis shells accepted a missing wavefunction, scheme or view\n");
        goto done;
    }

    /* data that are not a scheme, one at a time, each leaving the retained scheme as it was */
#define REFUSE(MUTATE, RESTORE, WANT, WHAT)                                                                      \
    do {                                                                                                         \
        MUTATE;                                                                                                  \
        const int32_t rc_ = aim_wfn_set_basis_shells(w, &b);                                                     \
        RESTORE;                                                                                                 \
        if (rc_ != (WANT) || aim_wfn_get_basis_shells(w, &view) != AIM_OK || !shells_equal(&view, &orig)) {      \
            fprintf(stderr, "FAIL: basis shells: %s (rc %d, wanted %d)\n", WHAT, (int)rc_, (int)(WANT));         \
            goto done;                                                                                           \
        }                                                                                                        \
    } while (0)
    REFUSE(b.n_shells = -1, b.n_shells = 3, AIM_ERR_ARG, "negative shell count");
    REFUSE(b.n_shells = 0, b.n_shells = 3, AIM_ERR_ARG, "no shells with primitives");
    REFUSE(b.n_primitives = 0, b.n_primitives = 4, AIM_ERR_ARG, "shells without primitives");
    REFUSE(b.center_index = NULL, b.center_index = center, AIM_ERR_ARG, "missing center array");
    REFUSE(b.exponents = NULL, b.exponents = expo, AIM_ERR_ARG, "missing exponents");
    REFUSE(offsets[0] = 1, offsets[0] = 0, AIM_ERR_ARG, "first offset not 0");
    REFUSE(offsets[3] = 5, offsets[3] = 4, AIM_ERR_ARG, "last offset not the primitive count");
    REFUSE(offsets[2] = 2, offsets[2] = 3, AIM_ERR_ARG, "a shell without primitives");
    REFUSE(expo[1] = NAN, expo[1] = 0.4, AIM_ERR_ARG, "NaN exponent");
    REFUSE(expo[1] = 0.0, expo[1] = 0.4, AIM_ERR_ARG, "zero exponent");
    REFUSE(expo[1] = 1e40, expo[1] = 0.4, AIM_ERR_ARG, "exponent past 1e30");
    REFUSE(coef[2] = INFINITY, coef[2] = 1.0, AIM_ERR_ARG, "infinite coefficient");
    REFUSE(center[2] = 2, center[2] = 1, AIM_ERR_ARG, "a center that is not an atom");
    REFUSE(center[0] = -1, center[0] = 0, AIM_ERR_ARG, "a negative center");
    REFUSE(lq[1] = AIM_MAX_ANGULAR_MOMENTUM + 1, lq[1] = 1, AIM_ERR_ARG, "angular momentum past 16");
    REFUSE(lq[1] = -1, lq[1] = 1, AIM_ERR_ARG, "negative angular momentum");
    REFUSE(cart[0] = 2, cart[0] = 0, AIM_ERR_ARG, "a Cartesian flag that is not 0 or 1");
    REFUSE(norm[0] = 2, norm[0] = 1, AIM_ERR_ARG, "a normalization flag that is not 0 or 1");
    REFUSE(group[0] = -1, group[0] = 0, AIM_ERR_ARG, "a negative group index");
    /* shells of one group are the contractions of one native shell: the same centre, l, flags and exponents */
    REFUSE(group[1] = 0, group[1] = 1, AIM_ERR_ARG, "one group of shells that differ in l and in the number of primitives");
#undef REFUSE

    /* the scheme is read back as given, in storage of the wavefunction's own */
    if (aim_wfn_set_basis_shells(w, &b) != AIM_OK || aim_wfn_get_basis_shells(w, &view) != AIM_OK || !shells_equal(&view, &good) ||
        view.center_index == center || view.exponents == expo || view.contraction_coefficients == coef ||
        view.primitive_offsets == offsets) {
        fprintf(stderr, "FAIL: basis shells: the scheme read back differs from the one set, or shares its storage\n");
        goto done;
    }
    {
        const aim_wfn_basis_shells kept = view;
        double saved = expo[0];
        expo[0] = 9.0;
        center[0] = 1;
        if (view.exponents[0] != saved || view.center_index[0] != 0 || kept.exponents != view.exponents) {
            fprintf(stderr, "FAIL: basis shells: a change of the caller's arrays reached the wavefunction\n");
            goto done;
        }
        expo[0] = saved;
        center[0] = 0;
    }

    /* two shells of one group with the same centre, l, flags and exponents are the contractions of one native shell */
    {
        int32_t c2[2] = {0, 0}, l2[2] = {0, 0}, k2[2] = {0, 0}, g2[2] = {7, 7}, n2[2] = {1, 1}, o2[3] = {0, 2, 4};
        double e2[4] = {1.5, 0.4, 1.5, 0.4}, f2[4] = {0.6, 0.5, -0.3, 0.9};
        aim_wfn_basis_shells multi = {2, 4, c2, l2, k2, g2, n2, o2, e2, f2};
        if (aim_wfn_set_basis_shells(w, &multi) != AIM_OK || aim_wfn_get_basis_shells(w, &view) != AIM_OK ||
            !shells_equal(&view, &multi)) {
            fprintf(stderr, "FAIL: basis shells: two contractions of one group\n");
            goto done;
        }
    }

    /* an empty scheme clears it: no shells, no primitives and no pointers; with primitives it is refused */
    {
        aim_wfn_basis_shells none = {0, 0, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL};
        if (aim_wfn_set_basis_shells(w, &none) != AIM_OK || aim_wfn_get_basis_shells(w, &view) != AIM_OK || view.n_shells != 0 ||
            view.n_primitives != 0 || view.center_index != NULL || view.angular_momentum != NULL || view.is_cartesian != NULL ||
            view.group_index != NULL || view.coefficients_are_normalized != NULL || view.primitive_offsets != NULL ||
            view.exponents != NULL || view.contraction_coefficients != NULL) {
            fprintf(stderr, "FAIL: basis shells: the empty scheme does not clear\n");
            goto done;
        }
    }
    ok = 1;
done:
    aim_wfn_destroy(w);
    return ok;
}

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

    if (!check_basis_shells()) return 1;

    printf("PASS: Boys functions and analytic AO jets, and the retained basis shells\n");
    return 0;
}
