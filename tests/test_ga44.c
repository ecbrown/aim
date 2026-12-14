/*
 * test_ga44.c -- The G(4,4,0) algebra: the metric signature, the null conformal Witt pair and virial bivector, the
 * dyadic to Witt bivector bijection and its commutator, the Faraday stress sandwich, the origin-covariant dipole,
 * the MTH polar spinor at the Klein horizon, the Compton erf-Maxwell potential and the Furry POVM; and a sector
 * plugin loaded at run time (not in the amalgamated build).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>

int main(void)
{
    /* 8. G_{4+M_F,4+M_F,0|M_B,M_B} Core, Dyadic <-> Witt Isomorphism, MTH 4c Horizon, & DSO Plugin */
    {
        int32_t sig8[8] = {0};
        aim_ga44_metric_sig(sig8);
        int n_plus = 0, n_minus = 0;
        for (int i = 0; i < 8; ++i) {
            if (sig8[i] == 1) ++n_plus;
            else if (sig8[i] == -1) ++n_minus;
        }
        if (n_plus != 4 || n_minus != 4) {
            fprintf(stderr, "FAIL: G_{4,4,0} expected (4,4,0), got (%d,%d)\n", n_plus, n_minus);
            return 1;
        }

        /* Null conformal Witt pair (e_o, e_inf) & Bader virial bivector D_vir = e_o ^ e_inf */
        aim_mv44 eo, einf, dvir, eo2, ei2, eoei, eieo, dv2;
        aim_mv44_null_conformal(&eo, &einf, &dvir);
        aim_mv44_gp(&eo, &eo, &eo2);
        aim_mv44_gp(&einf, &einf, &ei2);
        aim_mv44_gp(&eo, &einf, &eoei);
        aim_mv44_gp(&einf, &eo, &eieo);
        aim_mv44_gp(&dvir, &dvir, &dv2);
        double eo_dot_ei = 0.5 * (eoei.c[0] + eieo.c[0]);
        if (fabs(eo2.c[0]) > 1e-15 || fabs(ei2.c[0]) > 1e-15 ||
            fabs(eo_dot_ei + 1.0) > 1e-15 || fabs(dv2.c[0] - 1.0) > 1e-15) {
            fprintf(stderr, "FAIL: G_{1,1,0} conformal Witt/virial identities violated\n");
            return 1;
        }

        /* Bijective 3x3 Dyadic <-> G_{3,3,0}^+ Witt bivector & Lie commutator [B_A, B_B] == B_{[A,B]} */
        const double MA[9] = { 1.25, -0.40,  0.15,  -0.40, -2.10,  0.33,   0.15,  0.33,  0.55 };
        const double MB[9] = {-0.30,  0.70, -0.20,   0.25,  0.85, -0.45,  -0.10,  0.60, -0.15 };
        double MC_ref[9] = {0.0}, MA_rec[9] = {0.0}, MC_rec[9] = {0.0}, trA = 0.0;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    MC_ref[3 * i + j] += MA[3 * i + k] * MB[3 * k + j] - MB[3 * i + k] * MA[3 * k + j];
        aim_mv44 BA, BB, BC;
        aim_dyadic3x3_to_witt44(MA, &BA);
        aim_dyadic3x3_to_witt44(MB, &BB);
        aim_witt44_to_dyadic3x3(&BA, MA_rec, &trA);
        aim_mv44_commutator(&BA, &BB, &BC);
        aim_witt44_to_dyadic3x3(&BC, MC_rec, NULL);
        for (int i = 0; i < 9; ++i) {
            if (fabs(MA_rec[i] - MA[i]) > 1e-14 || fabs(MC_rec[i] - MC_ref[i]) > 1e-14) {
                fprintf(stderr, "FAIL: Dyadic <-> G_{3,3,0}^+ Witt bijection/commutator mismatch at %d\n", i);
                return 1;
            }
        }
        if (fabs(trA - (MA[0] + MA[4] + MA[8])) > 1e-14) return 1;

        /* Faraday bivector sandwich -F v F / (8 pi) == 3x3 Maxwell stress dyadic */
        const double E3[3] = {0.35, -0.22, 0.48};
        const double B3[3] = {-0.004, 0.009, -0.003};
        double l_em = 0.0, u_em = 0.0, S3[3] = {0.0}, T9[9] = {0.0};
        aim_maxwell_faraday_stress44(E3, B3, AIM_C_AU, NULL, &l_em, &u_em, S3, T9);
        double e2 = E3[0]*E3[0] + E3[1]*E3[1] + E3[2]*E3[2];
        double cb2 = AIM_C_AU * AIM_C_AU * (B3[0]*B3[0] + B3[1]*B3[1] + B3[2]*B3[2]);
        if (fabs(l_em - (e2 - cb2) / AIM_MAXWELL_ENERGY_DIV) > 1e-15 ||
            fabs(u_em - (e2 + cb2) / AIM_MAXWELL_ENERGY_DIV) > 1e-15) {
            fprintf(stderr, "FAIL: Faraday L_EM / u_EM mismatch\n");
            return 1;
        }
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                double t_ref = (E3[i]*E3[j] + AIM_C_AU*AIM_C_AU*B3[i]*B3[j]
                              - ((i == j) ? 0.5 * (e2 + cb2) : 0.0)) / AIM_POISSON_RHS_FACTOR;
                if (fabs(T9[3 * i + j] - t_ref) > 1e-14) {
                    fprintf(stderr, "FAIL: Faraday stress sandwich != 3x3 Maxwell dyadic at (%d,%d)\n", i, j);
                    return 1;
                }
            }
        }

        /* Origin-covariant dipole on charged B2- basin (Q_A = -0.5) */
        const double d_raw[3] = {0.0, 0.0, -0.412}, Y0[3] = {0.3, -0.7, 1.535};
        double d_sh[3] = {0.0};
        aim_covariant_dipole44(d_raw, -0.5, Y0, NULL, NULL, d_sh);
        for (int k = 0; k < 3; ++k) {
            if (fabs(d_sh[k] - (d_raw[k] - (-0.5) * Y0[k])) > 1e-15) {
                fprintf(stderr, "FAIL: Origin-covariant G_{4,4,0} dipole shift mismatch\n");
                return 1;
            }
        }

        /* MTH 4c polar spinor at the beta = pi/2 Klein horizon (|psi_L|^2 == |psi_S|^2 => sigma = 0) */
        const double sp_klein[8] = {0.6, -0.2, 0.3, 0.1,  0.0, 0.0, 0.0, sqrt(0.50)};
        double g_osm = 0.0, sig_b = 1.0, om_p = 0.0, rho0 = 0.0, beta = 0.0, J4[4] = {0.0}, R8[8] = {0.0};
        aim_dirac_polar_mth(sp_klein, &g_osm, &sig_b, &om_p, &rho0, &beta, J4, R8);
        if (fabs(sig_b) > 1e-15 || fabs(g_osm - 1.0) > 1e-15 || fabs(fabs(beta) - 0.5 * 3.14159265358979323846) > 1e-14) {
            fprintf(stderr, "FAIL: MTH Klein horizon expected sigma=0, Gamma_osm=1.0, |beta|=pi/2, got %.2e %.6f %.6f\n",
                    sig_b, g_osm, beta);
            return 1;
        }

        /* Auto-telescoping Compton Erf-Maxwell & Furry POVM partition of unity */
        double phi_0 = 0.0, e_0 = 0.0, phi_lim = 0.0, e_lim = 0.0;
        aim_compton_erf_coulomb(0.0, AIM_LAMBDA_COMPTON_AU, &phi_0, &e_0);
        aim_compton_erf_coulomb(1.5, 1e-9, &phi_lim, &e_lim);
        if (!(phi_0 > 100.0 && fabs(e_0) < 1e-15) || fabs(phi_lim - 1.0 / 1.5) > 1e-14) {
            fprintf(stderr, "FAIL: Compton Erf-Maxwell core finiteness / L_BO limit recovery failed\n");
            return 1;
        }
        double wA = aim_compton_povm_weight(-0.004, 0.18, AIM_LAMBDA_COMPTON_AU);
        double wB = aim_compton_povm_weight(+0.004, -0.18, AIM_LAMBDA_COMPTON_AU);
        if (fabs((wA + wB) - 1.0) > 1e-15) {
            fprintf(stderr, "FAIL: Furry Compton POVM partition of unity violated\n");
            return 1;
        }

#ifdef AIM_DEMO_PLUGIN_PATH
#  if !defined(AIM_FORCE_INTERNAL_MATHLIB)
        /* Live runtime DSO load (dlopen / LoadLibraryA) on libaim_demo_plugin */
        aim_sector_plugin plug;
        int32_t st_p = -1;
        aim_plugin_dso *dso = aim_plugin_load_dso(AIM_DEMO_PLUGIN_PATH, NULL, &plug, &st_p);
        if (!dso || st_p != AIM_OK || plug.m_fermi != 4 || plug.m_bose != 2) {
            fprintf(stderr, "FAIL: aim_plugin_load_dso failed st=%d path=%s\n", (int)st_p, AIM_DEMO_PLUGIN_PATH);
            return 1;
        }
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        aim_wfn *w_pl = aim_wfn_from_sector_plugin(ctx, &plug, &st_p);
        int32_t xct = -1;
        double xcr = 0.0, lam_w = 0.0;
        aim_wfn_xc_info(w_pl, &xct, &xcr, &lam_w);
        if (!w_pl || xct != AIM_XC_LOWRANK_MODES || fabs(xcr - 1.25e-8) > 1e-15 ||
            fabs(lam_w - AIM_LAMBDA_COMPTON_AU) > 1e-12) {
            fprintf(stderr, "FAIL: Sector plugin metadata/horizon mismatch xct=%d xcr=%.2e lam=%.3e\n",
                    (int)xct, xcr, lam_w);
            return 1;
        }
        aim_wfn_destroy(w_pl);
        aim_plugin_unload_dso(dso, &plug);
        aim_ctx_destroy(ctx);
#  endif
#endif
    }

    printf("PASS: G(4,4,0) algebra, Faraday stress, Klein horizon, Compton POVM, sector plugin\n");
    return 0;
}
