/*
 * test_selector_fields.c — Live Verification of All Valid ("Green Checkbox") & Candidate Selectors:
 *                          rho, f(rho), J^0_space (rest & boosted), J^0_spacetime (4D Hessian),
 *                          rho_prop, and Gamma_MC (H2+ vs HD+ non-BO isotope symmetry breaking).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

static aim_wfn *make_polar_h2p_like(double z0, double z1, double a_left, double a_right,
                                    double c_left, double c_right, double mass_occ)
{
    const double Z[2] = {z0, z1};
    const double xyz[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
    const int32_t sh_a[2] = {0, 1};
    const int32_t sh_l[2] = {0, 0};
    const int32_t sh_n[2] = {1, 1};
    const double exps[2]  = {a_left, a_right};
    const double cfs[2]   = {1.0, 1.0};
    const double occ[1]   = {mass_occ};
    const double C[2]     = {c_left, c_right};
    return aim_wfn_create_gto(2, Z, xyz, 2, sh_a, sh_l, sh_n, exps, cfs, 0, 1, 1, occ, C);
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!expect(ctx != NULL, "create context")) return 1;

    /* Normalized 1-electron homonuclear H2+ bond model */
    aim_wfn *h2p = make_polar_h2p_like(1.0, 1.0, 1.2, 1.2, 0.65, 0.65, 1.0);
    if (!expect(h2p != NULL, "create H2+ test wfn")) return 1;

    double scr[256] = {0.0};
    const double probe[3] = {0.15, -0.1, 0.35};

    /* 1. Registry completeness for all green / best-case-green candidates */
    static const char *const cand_ids[6] = {
        "rho", "f_of_rho", "J0_space", "J0_spacetime", "rho_prop", "gamma_MC"
    };
    for (int i = 0; i < 6; ++i) {
        int32_t idx = aim_selector_find(cand_ids[i]);
        aim_selector_info info;
        if (!expect(idx >= 0 && aim_selector_get(idx, &info) == AIM_OK &&
                    info.best_case_tier == AIM_TIER_GREEN,
                    "registry lists all 6 green / best-case-green candidate selectors")) {
            return 1;
        }
    }

    /* 2. rho vs f_of_rho: f(rho) preserves exact CP positions and gradient directions (M4 invariant) */
    aim_selector_eval_options o_rho, o_frho;
    memset(&o_rho, 0, sizeof(o_rho));
    memset(&o_frho, 0, sizeof(o_frho));
    o_rho.selector_id = "rho";
    o_frho.selector_id = "f_of_rho";
    o_frho.f_transform_kind = 1; /* ln(rho + eps) */
    o_frho.f_param = 1e-12;

    aim_selector_eval_handle *h_rho = NULL, *h_frho = NULL;
    aim_density_source s_rho, s_frho;
    aim_selector_info m_rho, m_frho;
    if (!expect(aim_selector_source_create(h2p, &o_rho, &h_rho, &s_rho, &m_rho) == AIM_OK &&
                aim_selector_source_create(h2p, &o_frho, &h_frho, &s_frho, &m_frho) == AIM_OK &&
                m_rho.tier == AIM_TIER_GREEN && m_frho.tier == AIM_TIER_GREEN,
                "create rho and f_of_rho sources")) {
        return 1;
    }
    double r1 = 0.0, g1[3] = {0.0}, H1[9] = {0.0}, r2 = 0.0, g2[3] = {0.0}, H2[9] = {0.0};
    if (!expect(s_rho.eval(s_rho.user, probe, 2, scr, &r1, g1, H1) == AIM_OK &&
                s_frho.eval(s_frho.user, probe, 2, scr, &r2, g2, H2) == AIM_OK,
                "evaluate rho and f(rho) 2-jets")) {
        return 1;
    }
    /* Verify gradient collinearity |grad(ln rho) - grad(rho)/(rho+eps)| < 1e-12 */
    double col_err = 0.0;
    for (int k = 0; k < 3; ++k) col_err += fabs(g2[k] - g1[k] / (r1 + 1e-12));
    if (!expect(col_err < 1e-12, "f(rho) preserves exact gradient direction (same basins & zero-flux IAS)")) return 1;

    aim_cp cps_rho[16], cps_frho[16];
    aim_cp_search_report rep_r, rep_f;
    aim_cp_search_options copt;
    memset(&copt, 0, sizeof(copt));
    copt.box_margin = 4.0;
    copt.rho_floor = 1e-6;
    if (!expect(aim_search_critical_points_source(ctx, &s_rho, &copt, 16, cps_rho, &rep_r) == AIM_OK &&
                aim_search_critical_points_source(ctx, &s_frho, &copt, 16, cps_frho, &rep_f) == AIM_OK &&
                rep_r.euler == 1 && rep_f.euler == 1 &&
                rep_r.counts_nbrc[0] == 2 && rep_f.counts_nbrc[0] == 2 &&
                rep_r.counts_nbrc[1] == 1 && rep_f.counts_nbrc[1] == 1,
                "both rho and f(rho) find 2 attractors + 1 BCP with chi=1")) {
        return 1;
    }
    double sentinel;
    if (!expect(aim_selector_eval_spacetime_hessian4(h_rho, 0.0, probe, &sentinel, NULL, NULL, NULL, NULL) ==
                AIM_ERR_UNSUPPORTED, "spacetime Hessian rejects a spatial selector")) return 1;
    aim_selector_source_destroy(h_rho);
    aim_selector_source_destroy(h_frho);

    /* 3. J0_space (rest frame vs Lorentz-boosted frame) + small component + rho_prop Fierz bound J0 >= rho_prop */
    aim_wfn *small = make_polar_h2p_like(1.0, 1.0, 2.5, 2.5, 0.03, -0.03, 1.0);
    aim_selector_eval_options o_j0, o_j0b, o_rp;
    memset(&o_j0, 0, sizeof(o_j0));
    memset(&o_j0b, 0, sizeof(o_j0b));
    memset(&o_rp, 0, sizeof(o_rp));
    o_j0.selector_id = "J0_space";
    o_j0.small_wfn = small;
    o_j0b.selector_id = "J0_space";
    o_j0b.small_wfn = small;
    o_j0b.frame_velocity_au[2] = -20.0; /* relativistic counter-boost v/c = -20/137 */
    o_j0b.current_velocity_au[2] = 10.0;
    o_rp.selector_id = "rho_prop";
    o_rp.small_wfn = small;
    o_rp.current_velocity_au[2] = 10.0;

    aim_selector_eval_handle *h_j0 = NULL, *h_j0b = NULL, *h_rp = NULL;
    aim_density_source s_j0, s_j0b, s_rp;
    if (!expect(aim_selector_source_create(h2p, &o_j0, &h_j0, &s_j0, NULL) == AIM_OK &&
                aim_selector_source_create(h2p, &o_j0b, &h_j0b, &s_j0b, NULL) == AIM_OK &&
                aim_selector_source_create(h2p, &o_rp, &h_rp, &s_rp, NULL) == AIM_OK,
                "create J0_space (rest, boosted) and rho_prop sources")) {
        return 1;
    }
    double vj0 = 0.0, vj0b = 0.0, vrp = 0.0;
    (void)s_j0.eval(s_j0.user, probe, 0, scr, &vj0, NULL, NULL);
    (void)s_j0b.eval(s_j0b.user, probe, 0, scr, &vj0b, NULL, NULL);
    (void)s_rp.eval(s_rp.user, probe, 0, scr, &vrp, NULL, NULL);
    if (!expect(vj0 > r1 && vj0b > vrp && fabs(vj0b - vj0) > 1e-4,
                "4c J0 >= rho_L, boosted frame J0 depends on frame, and J0 >= rho_prop")) {
        return 1;
    }
    aim_selector_source_destroy(h_j0);
    aim_selector_source_destroy(h_j0b);
    aim_selector_source_destroy(h_rp);

    /* 4. J0_spacetime 4x4 Hessian rank/signature at time extremum */
    aim_selector_eval_options o_st;
    memset(&o_st, 0, sizeof(o_st));
    o_st.selector_id = "J0_spacetime";
    o_st.small_wfn = small;
    o_st.omega_drive_au = 0.435;
    o_st.drive_amp_au = 0.25;
    o_st.time_au = 0.0;
    aim_selector_eval_handle *h_st = NULL;
    aim_density_source s_st;
    if (!expect(aim_selector_source_create(h2p, &o_st, &h_st, &s_st, NULL) == AIM_OK, "create J0_spacetime")) return 1;
    double val4 = 0.0, grad4[4] = {0.0}, hess4[16] = {0.0};
    int32_t rank4 = 0, sig4 = 0;
    const double nuc0[3] = {0.0, 0.0, -1.0};
    if (!expect(aim_selector_eval_spacetime_hessian4(h_st, 0.0, nuc0, &val4, grad4, hess4, &rank4, &sig4) == AIM_OK &&
                rank4 == 4 && fabs(grad4[0]) < 1e-12 && hess4[0] < 0.0,
                "4D spacetime Hessian reaches rank 4 with d_t^2 J0 < 0 at drive peak")) {
        return 1;
    }
    const double time = 0.71, dt = 1e-4;
    double plus[4], minus[4];
    if (!expect(aim_selector_eval_spacetime_hessian4(h_st, time, probe, NULL, NULL, hess4, NULL, NULL) == AIM_OK &&
                aim_selector_eval_spacetime_hessian4(h_st, time + dt, probe, NULL, plus, NULL, NULL, NULL) == AIM_OK &&
                aim_selector_eval_spacetime_hessian4(h_st, time - dt, probe, NULL, minus, NULL, NULL, NULL) == AIM_OK,
                "sample time derivatives of driven current")) return 1;
    for (int d=0; d<4; ++d)
        if (!expect(fabs(hess4[d] - (plus[d]-minus[d])/(2.0*dt)) < 1e-8, "mixed spacetime Hessian")) return 1;
    aim_selector_source_destroy(h_st);
    o_st.frame_velocity_au[0] = AIM_C_AU;
    if (!expect(aim_selector_source_create(h2p, &o_st, &h_st, &s_st, NULL) == AIM_ERR_RANGE,
                "lightlike selector frame rejected")) return 1;

    /* 5. Gamma_MC on H2+ (symmetric) vs HD+ (broken left-right nuclear mass asymmetry) */
    const double z_h2[2] = {1.0, 1.0};
    const double x_h2[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
    const int32_t sha1[1] = {0}, shl1[1] = {0}, shn1[1] = {1};
    const double ex_n[1] = {20.0}, cf_n[1] = {1.0}, occ_n[1] = {1.0}, C_n[1] = {1.0};
    aim_wfn *nuc_p = aim_wfn_create_gto(1, z_h2, x_h2, 1, sha1, shl1, shn1, ex_n, cf_n, 0, 1, 1, occ_n, C_n);
    const double x_d[3] = {0.0, 0.0, 1.0};
    aim_wfn *nuc_d = aim_wfn_create_gto(1, &z_h2[1], x_d, 1, sha1, shl1, shn1, ex_n, cf_n, 0, 1, 1, occ_n, C_n);
    if (!expect(nuc_p != NULL && nuc_d != NULL, "create localized proton and deuteron species")) return 1;

    const double masses_hd[3] = {1.0, AIM_M_PROTON_AU, AIM_M_DEUTERON_AU};
    const aim_wfn *wfns_hd[3] = {h2p, nuc_p, nuc_d};
    aim_selector_eval_options o_mc;
    memset(&o_mc, 0, sizeof(o_mc));
    o_mc.selector_id = "gamma_MC";
    o_mc.n_species = 3;
    o_mc.species_masses_au = masses_hd;
    o_mc.species_wfns = wfns_hd;

    aim_selector_eval_handle *h_mc = NULL;
    aim_density_source s_mc;
    if (!expect(aim_selector_source_create(h2p, &o_mc, &h_mc, &s_mc, NULL) == AIM_OK, "create gamma_MC")) return 1;
    double v_left = 0.0, v_right = 0.0;
    const double pL[3] = {0.0, 0.0, -1.0}, pR[3] = {0.0, 0.0, 1.0};
    (void)s_mc.eval(s_mc.user, pL, 0, scr, &v_left, NULL, NULL);
    (void)s_mc.eval(s_mc.user, pR, 0, scr, &v_right, NULL, NULL);
    if (!expect(v_left > v_right + 1e-6, "Gamma_MC breaks H vs D nuclear mass symmetry in HD+")) return 1;

    aim_selector_source_destroy(h_mc);
    aim_wfn_destroy(nuc_p);
    aim_wfn_destroy(nuc_d);
    aim_wfn_destroy(small);
    aim_wfn_destroy(h2p);
    aim_ctx_destroy(ctx);
    printf("PASS: All 6 green / best-case-green selector fields verified (rho, f(rho), J0_space, J0_spacetime, rho_prop, gamma_MC).\n");
    return 0;
}
