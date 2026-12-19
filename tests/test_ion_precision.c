/*
 * Verification test for Workstream A1: High-precision finite-mass three-body
 * QED benchmark and AIM regional partitioning for H2+ and HD+ (Rows 1-3).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int check_closure(const char *tag, const aim_ion_operator_closure *cl, double tol)
{
    if (!isfinite(cl->total) || !isfinite(cl->raw_sum) || !isfinite(cl->residual) ||
        fabs(cl->residual) > tol) {
        fprintf(stderr, "FAIL closure %s: sum=%.12f total=%.12f res=%.3e > %.3e\n",
                tag, cl->raw_sum, cl->total, cl->residual, tol);
        return 0;
    }
    return 1;
}

int main(void)
{
    int ok = 1;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return EXIT_FAILURE;

    /* Run both ions under CODATA14 (matching Korobov 2017/2018 tables), CODATA18 (2021) and CODATA22, aim's own set.
     * Only the first two have published reference frequencies: they are compared with the constants they were
     * computed with. The default preset is CODATA18, the set of the references, so that the default report always
     * has one; CODATA22 has none (NaN, never borrowed from another set). */
    const int32_t presets[3] = {AIM_ION_CONSTANTS_CODATA2014, AIM_ION_CONSTANTS_CODATA2018, AIM_ION_CONSTANTS_CODATA2022};
    const char *pnames[3] = {"CODATA14", "CODATA18", "CODATA22"};
    double total_mhz[3][2] = {{0.0}};
    {
        aim_ion_precision_config dflt;
        aim_ion_precision_config_default(&dflt, 0);
        if (dflt.constants_preset != AIM_ION_CONSTANTS_CODATA2018) {
            fprintf(stderr, "FAIL default constants preset %d is not CODATA2018\n", (int)dflt.constants_preset);
            ok = 0;
        }
    }

    for (int32_t ip = 0; ip < 3; ++ip) {
        for (int32_t is_hd = 0; is_hd < 2; ++is_hd) {
            aim_ion_precision_config cfg;
            aim_ion_precision_report rep;
            aim_ion_precision_config_default(&cfg, is_hd);
            cfg.constants_preset = presets[ip];

            int32_t rc = aim_eval_ion_precision_benchmark(ctx, &cfg, &rep);
            if (rc != AIM_OK) {
                fprintf(stderr, "FAIL eval rc=%d for %s (%s)\n", (int)rc, is_hd ? "HD+" : "H2+", pnames[ip]);
                ok = 0;
                continue;
            }

            total_mhz[ip][is_hd] = rep.nu01_total_mhz;
            const aim_ion_level_report *l0 = &rep.levels[0], *l1 = &rep.levels[1];
            printf("[%s %s] E0=%.12f nu01_nr=%.4f nu01_tot=%.4f (diff_Kor=%.4f MHz) | "
                   "BL(0,1)=(%.6f, %.6f) Q_A=%.6f ball_diff=%.2e\n",
                   pnames[ip], is_hd ? "HD+" : "H2+",
                   l0->energy_nr_au, rep.nu01_nr_mhz, rep.nu01_total_mhz, rep.nu01_diff_korobov_mhz,
                   l0->bethe_lnk0_3body, l1->bethe_lnk0_3body, l0->araki_q_ea_ibp, l0->araki_ball_regulator_diff);

            /* Row 1 checks */
            for (int32_t v = 0; v < 2; ++v) {
                const aim_ion_level_report *l = &rep.levels[v];
                ok &= check_closure("t_e", &l->t_e, 1.0e-12);
                ok &= check_closure("t_a", &l->t_a, 1.0e-12);
                ok &= check_closure("t_b", &l->t_b, 1.0e-12);
                ok &= check_closure("t_tot", &l->t_total, 1.0e-12);
                ok &= check_closure("v_ea", &l->v_ea, 1.0e-12);
                ok &= check_closure("v_eb", &l->v_eb, 1.0e-12);
                ok &= check_closure("v_ab", &l->v_ab, 1.0e-12);
                ok &= check_closure("v_tot", &l->v_total, 1.0e-12);
                ok &= check_closure("pe4", &l->pe4, 1.0e-10);
                ok &= check_closure("pa4", &l->pa4, 1.0e-9);
                ok &= check_closure("pb4", &l->pb4, 1.0e-9);
                ok &= check_closure("r_ae", &l->r_ae, 1.0e-10);
                ok &= check_closure("r_be", &l->r_be, 1.0e-10);
                ok &= check_closure("r_ab", &l->r_ab, 1.0e-10);

                if (fabs(l->electron_norm_sum - 1.0) > 1.0e-12) {
                    fprintf(stderr, "FAIL norm=%.15f\n", l->electron_norm_sum);
                    ok = 0;
                }
                if (fabs(l->virial_2t_plus_v_au) > 1.0e-7) {
                    fprintf(stderr, "FAIL virial=%.3e\n", l->virial_2t_plus_v_au);
                    ok = 0;
                }
                if (!(l->jensen_gap_au > 1.0e-3)) {
                    fprintf(stderr, "FAIL jensen_gap=%.6f\n", l->jensen_gap_au);
                    ok = 0;
                }
                if (fabs(l->dilation_flux_l_surface) > 2.0e-7) {
                    fprintf(stderr, "FAIL L_tot=%.3e\n", l->dilation_flux_l_surface);
                    ok = 0;
                }
                if (fabs(l->bethe_chi_pair_residual) > 1.0e-12 ||
                    !(fabs(l->bethe_chi_pair[0][1]) > 1.0e-3)) {
                    fprintf(stderr, "FAIL bethe chi pair closure=%.3e cross=%.6f\n",
                            l->bethe_chi_pair_residual, l->bethe_chi_pair[0][1]);
                    ok = 0;
                }
                if (!is_hd) {
                    if (fabs(l->electron_norm_omega[0] - l->electron_norm_omega[1]) > 1.0e-12) {
                        fprintf(stderr, "FAIL H2+ basin norm symmetry\n");
                        ok = 0;
                    }
                    if (fabs(l->bethe_chi_pair[0][0] - l->bethe_chi_pair[1][1]) > 1.0e-12) {
                        fprintf(stderr, "FAIL H2+ chi_pair symmetry (%.12f vs %.12f)\n",
                                l->bethe_chi_pair[0][0], l->bethe_chi_pair[1][1]);
                        ok = 0;
                    }
                } else {
                    if (!(l->electron_norm_omega[1] > l->electron_norm_omega[0]) ||
                        !(fabs(l->electron_norm_omega[0] - l->electron_norm_geom[0]) > 1.0e-6)) {
                        fprintf(stderr, "FAIL HD+ genuine non-adiabatic mass-conormal shift\n");
                        ok = 0;
                    }
                    if (l->bp_darwin_p_omega[1] != 0.0 || !(l->bp_darwin_p_omega[0] > 0.0)) {
                        fprintf(stderr, "FAIL HD+ proton-only spin-1/2 Darwin\n");
                        ok = 0;
                    }
                }
                if (fabs(l->delta_ea_drachman_diff) > 2.0e-4 || fabs(l->delta_eb_drachman_diff) > 2.0e-4) {
                    fprintf(stderr, "FAIL Drachman delta diff=(%.3e, %.3e)\n",
                            l->delta_ea_drachman_diff, l->delta_eb_drachman_diff);
                    ok = 0;
                }
                if (fabs(l->pe4_drachman_diff) > 5.0e-3) {
                    fprintf(stderr, "FAIL Drachman pe4 diff=%.3e\n", l->pe4_drachman_diff);
                    ok = 0;
                }
                if (fabs(l->bethe_lnk0_3body - l->bethe_lnk0_fixed_control) < 1.0e-5) {
                    fprintf(stderr, "FAIL dynamic 3-body BL matches fixed-nuc control\n");
                    ok = 0;
                }
                if (fabs(l->bethe_cutoff_match_diff) > 5.0e-4) {
                    fprintf(stderr, "FAIL Bethe cutoff match diff=%.3e\n", l->bethe_cutoff_match_diff);
                    ok = 0;
                }
                if (l->araki_ball_regulator_diff > 1.0e-3) {
                    fprintf(stderr, "FAIL Araki-Sucher punctured-ball regulator diff=%.3e\n",
                            l->araki_ball_regulator_diff);
                    ok = 0;
                }
            }

            /* Level ordering & dynamic BL increase v=0 -> v=1 */
            if (!(l1->bethe_lnk0_3body > l0->bethe_lnk0_3body)) {
                fprintf(stderr, "FAIL bethe(v=1)=%.6f <= bethe(v=0)=%.6f\n",
                        l1->bethe_lnk0_3body, l0->bethe_lnk0_3body);
                ok = 0;
            }

            /* Precision checks against Hijikata / Korobov 2017 & 2018 & 2021 */
            if (ip == 0) {
                double e0_ref = is_hd ? -0.597897968608955 : -0.597139063079175;
                double r0_ref = is_hd ? 2.054803238 : 2.063913867;
                double d_ref = is_hd ? 0.2070425995 : 0.2067364763;
                double pe4_ref = is_hd ? 6.3001999477 : 6.2856600594;
                double bl0_ref = is_hd ? 3.01233626 : 3.012230335;
                double bl1_ref = is_hd ? 3.01263268 : 3.01254755;
                double qa0_ref = is_hd ? -0.1345911956 : -0.1344262279;

                if (fabs(l0->energy_nr_au - e0_ref) > 1.0e-10) {
                    fprintf(stderr, "FAIL E0 err=%.3e\n", l0->energy_nr_au - e0_ref);
                    ok = 0;
                }
                if (fabs(l0->r_joint_au - r0_ref) > 5.0e-7) {
                    fprintf(stderr, "FAIL <R>_0=%.9f vs %.9f\n", l0->r_joint_au, r0_ref);
                    ok = 0;
                }
                if (fabs(l0->delta_ea.total - d_ref) > 1.0e-5) {
                    fprintf(stderr, "FAIL delta_p(0)=%.8f vs %.8f\n", l0->delta_ea.total, d_ref);
                    ok = 0;
                }
                if (fabs(l0->pe4.total - pe4_ref) > 2.0e-4) {
                    fprintf(stderr, "FAIL <pe4>(0)=%.7f vs %.7f\n", l0->pe4.total, pe4_ref);
                    ok = 0;
                }
                if (fabs(l0->bethe_lnk0_3body - bl0_ref) > 1.0e-4) {
                    fprintf(stderr, "FAIL BL(0)=%.6f vs %.6f\n", l0->bethe_lnk0_3body, bl0_ref);
                    ok = 0;
                }
                if (fabs(l1->bethe_lnk0_3body - bl1_ref) > 1.0e-4) {
                    fprintf(stderr, "FAIL BL(1)=%.6f vs %.6f\n", l1->bethe_lnk0_3body, bl1_ref);
                    ok = 0;
                }
                if (fabs(l0->araki_q_ea_ibp - qa0_ref) > 2.0e-4) {
                    fprintf(stderr, "FAIL Q_p(0)=%.6f vs %.6f\n", l0->araki_q_ea_ibp, qa0_ref);
                    ok = 0;
                }
            }
            if (presets[ip] == AIM_ION_CONSTANTS_CODATA2022) {
                /* no published reference for aim's own set: unavailable, not borrowed */
                if (!isnan(rep.nu01_diff_korobov_mhz) || !isnan(rep.nu01_korobov_ref_mhz) ||
                    !isnan(rep.nu01_nr_ref_mhz) || !isfinite(rep.nu01_total_mhz)) {
                    fprintf(stderr, "FAIL CODATA22 must report no Korobov reference (diff=%g ref=%g nr_ref=%g)\n",
                            rep.nu01_diff_korobov_mhz, rep.nu01_korobov_ref_mhz, rep.nu01_nr_ref_mhz);
                    ok = 0;
                }
                if (fabs(rep.alpha_inv - AIM_ALPHA_INV) > 0.0 || fabs(rep.m_a_au - AIM_M_PROTON_AU) > 0.0 ||
                    fabs(rep.m_b_au - (is_hd ? AIM_M_DEUTERON_AU : AIM_M_PROTON_AU)) > 0.0 ||
                    fabs(rep.rydberg_mhz - AIM_RYDBERG_HZ * 1.0e-6) > 1e-6) {
                    fprintf(stderr, "FAIL CODATA22 preset does not use aim/constants.h\n");
                    ok = 0;
                }
            } else if (!isfinite(rep.nu01_diff_korobov_mhz) || fabs(rep.nu01_diff_korobov_mhz) > 0.005) {
                /* a set that has published references must report a finite difference, and within 5 kHz */
                fprintf(stderr, "FAIL nu01 total vs Korobov diff=%.6f MHz (not finite or > 5 kHz)\n",
                        rep.nu01_diff_korobov_mhz);
                ok = 0;
            }
        }
    }
    /* The constants of 2022 against those of 2018 move the frequency by a few kHz at most (alpha^2 and the nuclear
     * radii, a relative change of 1e-9 and 1e-3 of terms of 810 MHz and 0.2 MHz) */
    for (int32_t is_hd = 0; is_hd < 2; ++is_hd) {
        double d = total_mhz[2][is_hd] - total_mhz[1][is_hd];
        printf("[%s] nu01(CODATA22) - nu01(CODATA18) = %+.6f MHz\n", is_hd ? "HD+" : "H2+", d);
        if (!(fabs(d) < 0.01)) {
            fprintf(stderr, "FAIL CODATA22 - CODATA18 frequency %.6f MHz\n", d);
            ok = 0;
        }
    }

    aim_ctx_destroy(ctx);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
