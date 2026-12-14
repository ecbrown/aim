/*
 * test_mc_aim.c — Verification of <Non-BO Quantum Species> WFX parsing,
 * Gamma_MC = sum_s (m_e/m_s) rho_s^(1) callback sources, species-resolved kinetic
 * densities, mass-limit recovery, and shared-partition BK flow integration.
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_fails = 0;

static void check_cond(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        ++g_fails;
    }
}

/* Custom analytic callback species for HD+-like shifted Gaussian proton/deuteron */
typedef struct cb_gauss_species {
    double center[3];
    double alpha;
    double mass_me;
} cb_gauss_species;

static int32_t cb_species_eval(
    void *user, const double xyz[3], int32_t deriv_order, double *scratch,
    double *rho, double grad[3], double hess[9])
{
    (void)scratch;
    const cb_gauss_species *sp = (const cb_gauss_species *)user;
    double a = sp->alpha;
    double pref = pow(2.0 * a / 3.14159265358979323846, 1.5);
    double dx = xyz[0] - sp->center[0];
    double dy = xyz[1] - sp->center[1];
    double dz = xyz[2] - sp->center[2];
    double r2 = dx * dx + dy * dy + dz * dz;
    double val = pref * exp(-2.0 * a * r2);
    *rho = val;
    if (deriv_order >= 1 && grad) {
        grad[0] = -4.0 * a * dx * val;
        grad[1] = -4.0 * a * dy * val;
        grad[2] = -4.0 * a * dz * val;
    }
    if (deriv_order >= 2 && hess) {
        double c = 16.0 * a * a;
        hess[0] = (c * dx * dx - 4.0 * a) * val;
        hess[1] = c * dx * dy * val;
        hess[2] = c * dx * dz * val;
        hess[3] = hess[1];
        hess[4] = (c * dy * dy - 4.0 * a) * val;
        hess[5] = c * dy * dz * val;
        hess[6] = hess[2];
        hess[7] = hess[5];
        hess[8] = (c * dz * dz - 4.0 * a) * val;
    }
    return AIM_OK;
}

static int32_t cb_species_kin(void *user, const double xyz[3], double *scratch, double *G, double *K)
{
    (void)scratch;
    const cb_gauss_species *sp = (const cb_gauss_species *)user;
    double a = sp->alpha;
    double pref = pow(2.0 * a / 3.14159265358979323846, 1.5);
    double dx = xyz[0] - sp->center[0];
    double dy = xyz[1] - sp->center[1];
    double dz = xyz[2] - sp->center[2];
    double r2 = dx * dx + dy * dy + dz * dz;
    double val = pref * exp(-2.0 * a * r2);
    *G = (0.5 / sp->mass_me) * a * a * r2 * val;
    double lap_chi_over_chi = a * (4.0 * a * r2 - 6.0);
    *K = -(0.5 / sp->mass_me) * lap_chi_over_chi * val;
    return AIM_OK;
}

static void build_h2p_electronic_wfx(const char *path)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return;
    /* Asymmetric non-BO-ready H2+ minimal GTO (R = 2.0 bohr, slightly asymmetric nuclear orbital test)
     * Use exact s-primitives with explicit norm weights on H1 (-1,0,0) and H2 (+1,0,0). */
    const double R = 2.0;
    const double ae = 0.65;
    const double s12_e = exp(-0.5 * ae * R * R);
    const double ce = pow(2.0 * ae / 3.14159265358979323846, 0.75) / sqrt(2.0 * (1.0 + s12_e));
    /* Nuclear protons H (mass 1836.15267343) and D (mass 3670.48296788) at x = +/- 1.0 bohr */
    const double mH = 1836.15267343;
    const double mD = 3670.48296788;
    const double aH = 8.0;
    const double aD = 12.0;
    const double cH = pow(2.0 * aH / 3.14159265358979323846, 0.75);
    const double cD = pow(2.0 * aD / 3.14159265358979323846, 0.75);

    fprintf(fp,
            "<Title>\n"
            " HD+ MC-AIM Non-BO Quantum Species Test\n"
            "</Title>\n"
            "<Keywords>\n GTO\n</Keywords>\n"
            "<Number of Nuclei>\n 2\n</Number of Nuclei>\n"
            "<Number of Primitives>\n 2\n</Number of Primitives>\n"
            "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
            "<Number of Perturbations>\n 0\n</Number of Perturbations>\n"
            "<Net Charge>\n 1.0\n</Net Charge>\n"
            "<Number of Electrons>\n 1\n</Number of Electrons>\n"
            "<Number of Alpha Electrons>\n 1\n</Number of Alpha Electrons>\n"
            "<Number of Beta Electrons>\n 0\n</Number of Beta Electrons>\n"
            "<Electronic Spin Multiplicity>\n 2\n</Electronic Spin Multiplicity>\n"
            "<Nuclear Names>\n H1\n D2\n</Nuclear Names>\n"
            "<Atomic Numbers>\n 1\n 1\n</Atomic Numbers>\n"
            "<Nuclear Charges>\n 1.0\n 1.0\n</Nuclear Charges>\n"
            "<Nuclear Cartesian Coordinates>\n -1.0 0.0 0.0\n  1.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
            "<Primitive Centers>\n 1 2\n</Primitive Centers>\n"
            "<Primitive Types>\n 1 1\n</Primitive Types>\n"
            "<Primitive Exponents>\n %.16e %.16e\n</Primitive Exponents>\n"
            "<Molecular Orbital Occupation Numbers>\n 1.0000000000000000E+00\n</Molecular Orbital Occupation Numbers>\n"
            "<Molecular Orbital Energies>\n -5.0000000000000000E-01\n</Molecular Orbital Energies>\n"
            "<Molecular Orbital Spin Types>\n Alpha\n</Molecular Orbital Spin Types>\n"
            "<Molecular Orbital Primitive Coefficients>\n"
            "<MO Number>\n 1\n</MO Number>\n"
            " %.16e %.16e\n"
            "</Molecular Orbital Primitive Coefficients>\n"
            "<Non-BO Quantum Species>\n"
            "<Number of Quantum Species>\n 2\n</Number of Quantum Species>\n"
            "<Coordinate Frame>\n body_frame\n</Coordinate Frame>\n"
            "<RDM Normalization>\n PARTICLE_COUNTING\n</RDM Normalization>\n"
            "<Quantum Species>\n"
            "<Species Symbol>\n H\n</Species Symbol>\n"
            "<Species Mass Me>\n %.12f\n</Species Mass Me>\n"
            "<Species Charge>\n 1.0\n</Species Charge>\n"
            "<Species Spin>\n 0.5\n</Species Spin>\n"
            "<Species Statistics>\n FERMION\n</Species Statistics>\n"
            "<Species Particle Count>\n 1.0\n</Species Particle Count>\n"
            "<Species Number of Primitives>\n 1\n</Species Number of Primitives>\n"
            "<Species Primitive Centers>\n -1.0 0.0 0.0\n</Species Primitive Centers>\n"
            "<Species Primitive Types>\n 1\n</Species Primitive Types>\n"
            "<Species Primitive Exponents>\n %.16e\n</Species Primitive Exponents>\n"
            "<Species Natural Orbitals Count>\n 1\n</Species Natural Orbitals Count>\n"
            "<Species Natural Orbital Occupations>\n 1.0\n</Species Natural Orbital Occupations>\n"
            "<Species Natural Orbital Coefficients>\n %.16e\n</Species Natural Orbital Coefficients>\n"
            "<Species Electron-Nucleus Pair 2-RDM>\n 1 1\n 1.0\n</Species Electron-Nucleus Pair 2-RDM>\n"
            "</Quantum Species>\n"
            "<Quantum Species>\n"
            "<Species Symbol>\n D\n</Species Symbol>\n"
            "<Species Mass Me>\n %.12f\n</Species Mass Me>\n"
            "<Species Charge>\n 1.0\n</Species Charge>\n"
            "<Species Spin>\n 1.0\n</Species Spin>\n"
            "<Species Statistics>\n BOSON\n</Species Statistics>\n"
            "<Species Particle Count>\n 1.0\n</Species Particle Count>\n"
            "<Species Number of Primitives>\n 1\n</Species Number of Primitives>\n"
            "<Species Primitive Centers>\n  1.0 0.0 0.0\n</Species Primitive Centers>\n"
            "<Species Primitive Types>\n 1\n</Species Primitive Types>\n"
            "<Species Primitive Exponents>\n %.16e\n</Species Primitive Exponents>\n"
            "<Species Primitive 1-RDM>\n %.16e\n</Species Primitive 1-RDM>\n"
            "</Quantum Species>\n"
            "</Non-BO Quantum Species>\n"
            "<End of WFX File>\n",
            ae, ae, ce, ce,
            mH, aH, cH,
            mD, aD, cD * cD);
    fclose(fp);
}

static void test_wfx_parse_eval_and_basins(aim_ctx *ctx)
{
    const char *path = AIM_BINARY_DIR "/test_mc_hd_plus.wfx";
    build_h2p_electronic_wfx(path);

    int32_t rc = 0;
    aim_mc_state *mc = aim_mc_state_load_file(path, &rc);
    check_cond(mc != NULL && rc == AIM_OK, "load HD+ <Non-BO Quantum Species> WFX");
    if (!mc) return;

    aim_mc_state_info info;
    check_cond(aim_mc_state_get_info(mc, &info) == AIM_OK, "mc get_info");
    check_cond(strcmp(info.coordinate_frame, "body_frame") == 0, "frame is body_frame");
    check_cond(info.rdm_norm == AIM_MC_NORM_PARTICLE_COUNTING, "rdm_norm is PARTICLE_COUNTING");
    check_cond(info.selector_tier == AIM_TIER_RED, "gamma_MC selector tier is AIM_TIER_RED");
    check_cond(info.has_electrons == 1 && info.n_quantum_species == 2 && info.total_species == 3,
               "total species count == 3 (e, H, D)");
    check_cond(fabs(info.n_electrons - 1.0) < 1e-12, "electronic N == 1");
    double expected_gamma_tr = 1.0 + 1.0 / 1836.15267343 + 1.0 / 3670.48296788;
    check_cond(fabs(info.tr_gamma_mc - expected_gamma_tr) < 1e-13, "analytic Tr(Gamma_MC) exact");

    aim_mc_species_info spH, spD;
    check_cond(aim_mc_state_get_species_info(mc, 1, &spH) == AIM_OK, "get H species info");
    check_cond(aim_mc_state_get_species_info(mc, 2, &spD) == AIM_OK, "get D species info");
    check_cond(strcmp(spH.symbol, "H") == 0 && spH.statistics == AIM_MC_FERMION &&
               spH.has_ea_2rdm == 1 && fabs(spH.tr_ea_2rdm - 1.0) < 1e-14 &&
               fabs(spH.tr_rdm1 - 1.0) < 1e-13,
               "H species metadata + overlap trace + e-H 2-RDM");
    check_cond(strcmp(spD.symbol, "D") == 0 && spD.statistics == AIM_MC_BOSON &&
               fabs(spD.tr_rdm1 - 1.0) < 1e-13,
               "D species primitive 1-RDM overlap trace");

    /* Verify exact jet linearity & kinetic Laplacian identity K_s - G_s = -(1/(4 m_s)) Delta rho_s */
    const double probe[3] = {-0.75, 0.15, -0.22};
    double gmc = 0.0, grad[3] = {0.0}, hess[9] = {0.0};
    double r_sp[3] = {0.0}, g_sp[3] = {0.0}, k_sp[3] = {0.0};
    check_cond(aim_mc_state_eval_point(mc, probe, &gmc, grad, hess, r_sp, g_sp, k_sp) == AIM_OK,
               "mc eval_point");
    double gmc_sum = r_sp[0] + r_sp[1] / spH.mass_me + r_sp[2] / spD.mass_me;
    check_cond(fabs(gmc - gmc_sum) < 1e-15, "Gamma_MC == sum_s (m_e/m_s) rho_s");
    double lap_gmc = hess[0] + hess[4] + hess[8];
    double L_sum = (k_sp[0] - g_sp[0]) + (k_sp[1] - g_sp[1]) + (k_sp[2] - g_sp[2]);
    check_cond(fabs(L_sum - (-0.25 * lap_gmc)) < 1e-14,
               "sum_s (K_s - G_s) == -(1/4) Delta Gamma_MC");

    /* Verify density_source callback matches eval_point and works in CP search */
    aim_density_source src;
    check_cond(aim_mc_state_as_density_source(mc, &src) == AIM_OK, "mc as_density_source");
    double *scr = (double *)malloc((size_t)src.n_scratch * sizeof(double));
    double cb_rho = 0.0, cb_g[3] = {0.0}, cb_h[9] = {0.0};
    check_cond(scr && src.eval(src.user, probe, 2, scr, &cb_rho, cb_g, cb_h) == AIM_OK, "mc source eval");
    check_cond(fabs(cb_rho - gmc) < 1e-15 && fabs(cb_g[0] - grad[0]) < 1e-15 && fabs(cb_h[0] - hess[0]) < 1e-15,
               "mc callback matches eval_point");
    free(scr);

    aim_cp cps[16];
    aim_cp_search_report crep;
    check_cond(aim_search_critical_points_source(ctx, &src, NULL, 16, cps, &crep) == AIM_OK,
               "CP search on Gamma_MC");
    check_cond(crep.counts_nbrc[0] == 2 && crep.counts_nbrc[1] == 1 && crep.euler == 1,
               "HD+ Gamma_MC topology (2 peaks, 1 BCP, Euler=1)");

    /* Full shared-surface BK flow basin integration */
    aim_mc_basin_result basins[8];
    aim_mc_report mrep;
    aim_basin_flow_options fo = {1e-12, 2e-8, 1e-6, 512, 256};
    rc = aim_mc_integrate_basins(ctx, mc, NULL, &fo, 8, basins, &mrep);
    check_cond(rc == AIM_OK, "mc_integrate_basins converged");
    check_cond(mrep.n_basins == 2 && mrep.selector_tier == AIM_TIER_RED, "2 MC basins & RED tier reported");
    check_cond(fabs(mrep.closure_residual_Gamma_N) < 5e-6, "raw Gamma_N basin sum closure");
    check_cond(fabs(mrep.sum_N_species[0] - 1.0) < 5e-6, "electron raw basin sum ~ 1.0");
    check_cond(fabs(mrep.sum_N_species[1] - 1.0) < 5e-6, "proton raw basin sum ~ 1.0");
    check_cond(fabs(mrep.sum_N_species[2] - 1.0) < 5e-6, "deuteron raw basin sum ~ 1.0");
    /* Isotopic asymmetry: H has smaller mass than D, so H basin has larger mass-weighted Gamma_N */
    check_cond(basins[0].Gamma_N > basins[1].Gamma_N, "proton basin Gamma_N > deuteron basin Gamma_N");
    check_cond(fabs(mrep.sum_L_mc) < 1e-5, "total mass-weighted zero-flux Lagrangian L_mc vanishes");
    check_cond(fabs(basins[0].component_sum_N_diff) < 1e-10 &&
               fabs(basins[1].component_sum_N_diff) < 1e-10,
               "per-basin Gamma_N == sum_s (m_e/m_s) N_s");
    printf("  HD+ MC basins: Gamma_N=(%.8f, %.8f) diff=%.2e sum_L_mc=%.2e sum_L_sp=(%.2e,%.2e,%.2e)\n",
           basins[0].Gamma_N, basins[1].Gamma_N, mrep.closure_residual_Gamma_N,
           mrep.sum_L_mc, mrep.sum_L_species[0], mrep.sum_L_species[1], mrep.sum_L_species[2]);

    aim_mc_state_destroy(mc);
}

static void test_mass_limit_and_callback_sources(aim_ctx *ctx)
{
    /* Verify clamped BO mass limit (m_s -> 1e12) recovers pure electronic density/basins
     * AND custom callback electronic+nuclear species works identically. */
    const double centers[6] = {-1.0, 0.0, 0.0,  1.0, 0.0, 0.0};
    cb_gauss_species cb_e1 = {{-1.0, 0.0, 0.0}, 0.8, 1.0};
    cb_gauss_species cb_nH = {{-1.0, 0.0, 0.0}, 8.0, 1e12};

    aim_density_source s_e = {cb_species_eval, &cb_e1, 4, 2, 0, 0, 0, centers, NULL, NULL, NULL};
    aim_density_source s_n = {cb_species_eval, &cb_nH, 4, 2, 0, 0, 0, centers, NULL, NULL, NULL};

    int32_t rc = 0;
    aim_mc_state *mc = aim_mc_state_create("clamped_limit", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
    check_cond(mc != NULL && rc == AIM_OK, "create clamped_limit mc_state");
    check_cond(aim_mc_state_attach_electrons_source(mc, &s_e, cb_species_kin, &cb_e1, 4, 1.0) == AIM_OK,
               "attach callback electronic source");
    check_cond(aim_mc_state_add_species_source(mc, "H_heavy", 1e12, 1.0, 0.5,
                                                 AIM_MC_FERMION, 1.0, &s_n, cb_species_kin, &cb_nH, 4) == AIM_OK,
               "add heavy callback nuclear species");

    const double pt[3] = {-0.8, 0.2, 0.1};
    double gmc = 0.0, rsp[2] = {0.0}, gsp[2] = {0.0}, ksp[2] = {0.0};
    check_cond(aim_mc_state_eval_point(mc, pt, &gmc, NULL, NULL, rsp, gsp, ksp) == AIM_OK,
               "eval heavy-limit callback state");
    check_cond(fabs(gmc - rsp[0]) < 1e-11, "large-mass limit m_s -> inf recovers rho_e");

    /* Negative validation checks */
    const double neg_m_ctr[3] = {0.0, 0.0, 0.0};
    const int32_t pt1[1] = {1};
    const double pe1[1] = {1.0}, mo1[1] = {1.0};
    check_cond(aim_mc_state_add_species_gto(mc, "bad", -1.0, 1.0, 0.5, AIM_MC_FERMION, 1.0,
                                              1, neg_m_ctr, pt1, pe1, 1, mo1, mo1, NULL) == AIM_ERR_ARG,
               "reject negative mass");
    check_cond(aim_mc_state_load_buffer("<Title>NoNonBO</Title>", 22, &rc) == NULL && rc == AIM_ERR_PARSE,
               "reject buffer missing <Non-BO Quantum Species>");
    (void)ctx;
    aim_mc_state_destroy(mc);
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 1;
    test_wfx_parse_eval_and_basins(ctx);
    test_mass_limit_and_callback_sources(ctx);
    aim_ctx_destroy(ctx);
    printf(g_fails ? "test_mc_aim: %d FAILURES\n" : "test_mc_aim: all gates passed\n", g_fails);
    return g_fails ? 1 : 0;
}
