/*
 * test_mc_aim.c — Verification of <Non-BO Quantum Species> WFX parsing,
 * Gamma_MC = sum_s (m_e/m_s) rho_s^(1) callback sources, species-resolved kinetic
 * densities, mass-limit recovery, and shared-partition BK flow integration.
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
    *G = (2.0 / sp->mass_me) * a * a * r2 * val;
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
    /* Nuclear protons H and D at x = +/- 1.0 bohr, with the masses the state declares below */
    const double mH = 1836.15267343; /* host-declared */
    const double mD = 3670.48296788; /* host-declared */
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

static int build_ea_pair_wfx(char *buf, size_t capacity, const double pair[16])
{
    const double pi = 3.14159265358979323846;
    double c_s = pow(2.0 / pi, 0.75);
    double c_px = 2.0 * c_s;
    int n = snprintf(buf, capacity,
        "<Title>\n Mixed Pair RDM Validation\n</Title>\n"
        "<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 1\n</Number of Nuclei>\n"
        "<Number of Primitives>\n 2\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n 2\n</Number of Occupied Molecular Orbitals>\n"
        "<Number of Perturbations>\n 0\n</Number of Perturbations>\n"
        "<Net Charge>\n 0.0\n</Net Charge>\n"
        "<Number of Electrons>\n 1\n</Number of Electrons>\n"
        "<Number of Alpha Electrons>\n 1\n</Number of Alpha Electrons>\n"
        "<Number of Beta Electrons>\n 0\n</Number of Beta Electrons>\n"
        "<Electronic Spin Multiplicity>\n 2\n</Electronic Spin Multiplicity>\n"
        "<Nuclear Names>\n H1\n</Nuclear Names>\n"
        "<Atomic Numbers>\n 1\n</Atomic Numbers>\n"
        "<Nuclear Charges>\n 1.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1 1\n</Primitive Centers>\n"
        "<Primitive Types>\n 1 2\n</Primitive Types>\n"
        "<Primitive Exponents>\n 1.0 1.0\n</Primitive Exponents>\n"
        "<Molecular Orbital Occupation Numbers>\n 0.5 0.5\n</Molecular Orbital Occupation Numbers>\n"
        "<Molecular Orbital Energies>\n -0.5 -0.2\n</Molecular Orbital Energies>\n"
        "<Molecular Orbital Primitive Coefficients>\n"
        "<MO Number>\n 1\n</MO Number>\n %.16e 0.0\n"
        "<MO Number>\n 2\n</MO Number>\n 0.0 %.16e\n"
        "</Molecular Orbital Primitive Coefficients>\n"
        "<Non-BO Quantum Species>\n"
        "<Number of Quantum Species>\n 1\n</Number of Quantum Species>\n"
        "<Coordinate Frame>\n body_frame\n</Coordinate Frame>\n"
        "<RDM Normalization>\n PARTICLE_COUNTING\n</RDM Normalization>\n"
        "<Quantum Species>\n"
        "<Species Symbol>\n H\n</Species Symbol>\n"
        "<Species Mass Me>\n 1836.15267343\n</Species Mass Me>\n" /* host-declared */
        "<Species Charge>\n 1.0\n</Species Charge>\n"
        "<Species Spin>\n 0.5\n</Species Spin>\n"
        "<Species Statistics>\n FERMION\n</Species Statistics>\n"
        "<Species Particle Count>\n 1.0\n</Species Particle Count>\n"
        "<Species Number of Primitives>\n 2\n</Species Number of Primitives>\n"
        "<Species Primitive Centers>\n 0.0 0.0 0.0 0.0 0.0 0.0\n</Species Primitive Centers>\n"
        "<Species Primitive Types>\n 1 2\n</Species Primitive Types>\n"
        "<Species Primitive Exponents>\n 1.0 1.0\n</Species Primitive Exponents>\n"
        "<Species Natural Orbitals Count>\n 2\n</Species Natural Orbitals Count>\n"
        "<Species Natural Orbital Occupations>\n 0.5 0.5\n</Species Natural Orbital Occupations>\n"
        "<Species Natural Orbital Coefficients>\n %.16e 0.0 0.0 %.16e\n</Species Natural Orbital Coefficients>\n"
        "<Species Electron-Nucleus Pair 2-RDM>\n 2 2\n"
        " %.16e %.16e %.16e %.16e %.16e %.16e %.16e %.16e"
        " %.16e %.16e %.16e %.16e %.16e %.16e %.16e %.16e\n"
        "</Species Electron-Nucleus Pair 2-RDM>\n"
        "</Quantum Species>\n</Non-BO Quantum Species>\n<End of WFX File>\n",
        c_s, c_px, c_s, c_px,
        pair[0], pair[1], pair[2], pair[3], pair[4], pair[5], pair[6], pair[7],
        pair[8], pair[9], pair[10], pair[11], pair[12], pair[13], pair[14], pair[15]);
    return n >= 0 && (size_t)n < capacity;
}

static void test_ea_pair_rdm_validation_and_copy(void)
{
    double valid[16] = {0.0};
    valid[0] = valid[5] = valid[10] = valid[15] = 0.25;
    char wfx[8192];
    check_cond(build_ea_pair_wfx(wfx, sizeof(wfx), valid), "build two-orbital mixed-pair WFX");
    int32_t rc = AIM_OK;
    aim_mc_state *mc = aim_mc_state_load_buffer(wfx, strlen(wfx), &rc);
    check_cond(mc != NULL && rc == AIM_OK, "load valid mixed electron-species pair 2-RDM");
    if (!mc) return;

    aim_mc_species_info info;
    size_t n_values = 0;
    rc = aim_mc_state_get_species_ea_2rdm(mc, 0, &info, 0u, NULL, &n_values);
    check_cond(rc == AIM_OK && n_values == 16u && strcmp(info.symbol, "H") == 0 &&
               info.ea_n_e_orb == 2 && info.ea_n_sp_orb == 2 &&
               fabs(info.tr_ea_2rdm - 1.0) < 1e-14,
               "pair getter query returns species identity, dimensions, and extent");

    double copied[16];
    for (size_t i = 0; i < 16u; ++i) copied[i] = -7.0;
    rc = aim_mc_state_get_species_ea_2rdm(mc, 0, &info, 15u, copied, &n_values);
    check_cond(rc == AIM_ERR_RANGE && n_values == 16u && copied[0] == -7.0 && copied[15] == -7.0,
               "short pair getter buffer reports required extent without partial copy");
    rc = aim_mc_state_get_species_ea_2rdm(mc, 0, &info, 16u, copied, &n_values);
    check_cond(rc == AIM_OK && n_values == 16u && fabs(copied[0] - 0.25) < 1e-14 &&
               fabs(copied[5] - 0.25) < 1e-14 && fabs(copied[15] - 0.25) < 1e-14,
               "pair getter copies all row-major values");
    copied[0] = 9.0;
    double copied_again[16];
    rc = aim_mc_state_get_species_ea_2rdm(mc, 0, &info, 16u, copied_again, &n_values);
    check_cond(rc == AIM_OK && fabs(copied_again[0] - 0.25) < 1e-14,
               "pair getter storage is independent of the caller buffer");

    check_cond(aim_mc_state_set_species_ea_2rdm(mc, 0, 3, 2, valid) == AIM_ERR_UNSUPPORTED,
               "reject dimensions inconsistent with the state before reading the pair tensor");

    double bad_trace[16] = {0.0};
    bad_trace[0] = 0.5;
    bad_trace[5] = bad_trace[10] = bad_trace[15] = 0.25;
    check_cond(aim_mc_state_set_species_ea_2rdm(mc, 0, 2, 2, bad_trace) == AIM_ERR_UNSUPPORTED,
               "reject mixed pair tensor with wrong particle-counting trace");

    /* Diagonal product-basis table [[0.4,0.2],[0.1,0.3]] has correct
     * species marginal but electron marginal [0.6,0.4] instead of [0.5,0.5]. */
    double bad_electron[16] = {0.0};
    bad_electron[0] = 0.4; bad_electron[5] = 0.2;
    bad_electron[10] = 0.1; bad_electron[15] = 0.3;
    check_cond(aim_mc_state_set_species_ea_2rdm(mc, 0, 2, 2, bad_electron) == AIM_ERR_UNSUPPORTED,
               "reject tensor whose species contraction fails to recover electron 1-RDM");

    /* [[0.4,0.1],[0.2,0.3]] has correct electron marginal but species marginal
     * [0.6,0.4] instead of [0.5,0.5]. */
    double bad_species[16] = {0.0};
    bad_species[0] = 0.4; bad_species[5] = 0.1;
    bad_species[10] = 0.2; bad_species[15] = 0.3;
    check_cond(aim_mc_state_set_species_ea_2rdm(mc, 0, 2, 2, bad_species) == AIM_ERR_UNSUPPORTED,
               "reject tensor whose electron contraction fails to recover species 1-RDM");

    rc = aim_mc_state_get_species_ea_2rdm(mc, 0, &info, 16u, copied_again, &n_values);
    check_cond(rc == AIM_OK && fabs(copied_again[0] - 0.25) < 1e-14 &&
               fabs(copied_again[15] - 0.25) < 1e-14,
               "rejected tensor replacement leaves the previously validated tensor intact");
    aim_mc_state_destroy(mc);
}

static void test_ea_pair_molecular_coulomb(void)
{
    double product[16] = {0.0};
    for (int32_t k = 0; k < 4; ++k) product[(size_t)k * 4u + (size_t)k] = 0.25;
    char wfx[8192];
    int fixture_ok = build_ea_pair_wfx(wfx, sizeof(wfx), product);
    check_cond(fixture_ok, "build mixed Coulomb fixture");
    if (!fixture_ok) return;

    int32_t rc = AIM_OK;
    aim_mc_state *mc = aim_mc_state_load_buffer(wfx, strlen(wfx), &rc);
    check_cond(mc && rc == AIM_OK, "load mixed Coulomb fixture");
    if (!mc) return;

    /* For the normalized unit-exponent s and p_x functions at a common center,
     * integrate the pair of s densities first in the mean coordinate. The
     * relative coordinate then has density exp(-|d|^2)/pi^(3/2). Conditional
     * p_x factors and the angular moments 1/3 and 1/5 give the positive Coulomb
     * integrals J_ss, J_sp, J_pp, and the transition integral (sp|sp). Apply
     * q_e q_s = -1 once to the mixed tensor contraction. */
    const double inverse_sqrt_pi = 1.0 / sqrt(3.14159265358979323846);
    const double j_ss = 2.0 * inverse_sqrt_pi;
    const double j_sp = (5.0 / 3.0) * inverse_sqrt_pi;
    const double j_pp = (49.0 / 30.0) * inverse_sqrt_pi;
    const double transition = inverse_sqrt_pi / 3.0;
    const double product_reference = -0.25 * (j_ss + 2.0 * j_sp + j_pp);
    const double re[3] = {0.35, 0.0, 0.0};
    const double rs[3] = {-0.61, 0.17, 0.0};
    const double ss = pow(2.0 / 3.14159265358979323846, 1.5) *
                      exp(-(re[0] * re[0] + rs[0] * rs[0] + rs[1] * rs[1]));
    const double pp = 4.0 * re[0] * rs[0] * ss;
    const double product_rho = 0.25 * ss * ss *
                               (1.0 + 4.0 * re[0] * re[0]) * (1.0 + 4.0 * rs[0] * rs[0]);
    double rho = 0.0;
    rc = aim_mc_state_eval_species_ea_pair_density(mc, 0, re, rs, &rho);
    check_cond(rc == AIM_OK && fabs(rho - product_rho) < 2e-13,
               "mixed pair density matches the product of the one-particle densities");

    double product_energy = 0.0;
    rc = aim_mc_state_eval_species_ea_coulomb(mc, 0, &product_energy);
    check_cond(rc == AIM_OK && fabs(product_energy - product_reference) < 2e-11,
               "mixed Coulomb contraction matches the closed-form product-state energy");

    /* Same 1-RDM marginals as `product`, but a correlated joint diagonal
     * tensor. A product-of-marginals estimate would incorrectly give the same
     * expectation for both tensors. */
    double correlated[16] = {0.0};
    correlated[0] = 0.5;
    correlated[15] = 0.5;
    rc = aim_mc_state_set_species_ea_2rdm(mc, 0, 2, 2, correlated);
    const double correlated_reference = -0.5 * (j_ss + j_pp);
    double correlated_energy = 0.0;
    const double correlated_rho = 0.5 * (ss * ss + pp * pp);
    if (rc == AIM_OK) rc = aim_mc_state_eval_species_ea_pair_density(mc, 0, re, rs, &rho);
    check_cond(rc == AIM_OK && fabs(rho - correlated_rho) < 2e-13 && fabs(rho - product_rho) > 1e-5,
               "mixed density distinguishes correlation at fixed marginals");
    if (rc == AIM_OK) rc = aim_mc_state_eval_species_ea_coulomb(mc, 0, &correlated_energy);
    check_cond(rc == AIM_OK && fabs(correlated_energy - correlated_reference) < 2e-11 &&
               fabs(correlated_energy - product_energy) > 1e-5,
               "mixed Coulomb observable consumes pair correlation rather than product marginals");

    correlated[3] = 0.5;
    correlated[12] = 0.5;
    rc = aim_mc_state_set_species_ea_2rdm(mc, 0, 2, 2, correlated);
    double coherent_energy = 0.0;
    if (rc == AIM_OK) rc = aim_mc_state_eval_species_ea_pair_density(mc, 0, re, rs, &rho);
    check_cond(rc == AIM_OK && fabs(rho - (correlated_rho + ss * pp)) < 2e-13 && rho < correlated_rho,
               "mixed density retains signed interference between pair amplitudes");
    if (rc == AIM_OK) rc = aim_mc_state_eval_species_ea_coulomb(mc, 0, &coherent_energy);
    check_cond(rc == AIM_OK && fabs(coherent_energy - (correlated_reference - transition)) < 2e-11,
               "off-diagonal mixed coherences contribute the signed transition Coulomb integral");
    printf("  mixed Coulomb energy (Ha): product=%.12f diagonal correlated=%.12f coherent=%.12f\n",
           product_energy, correlated_energy, coherent_energy);

    double asymmetric[16];
    memcpy(asymmetric, product, sizeof(asymmetric));
    asymmetric[1] = asymmetric[4] = 0.125;
    asymmetric[11] = asymmetric[14] = -0.125;
    rc = aim_mc_state_set_species_ea_2rdm(mc, 0, 2, 2, asymmetric);
    if (rc == AIM_OK) rc = aim_mc_state_eval_species_ea_pair_density(mc, 0, re, rs, &rho);
    const double asymmetric_rho = product_rho + 0.5 * rs[0] * ss * ss * (1.0 - 4.0 * re[0] * re[0]);
    check_cond(rc == AIM_OK && fabs(rho - asymmetric_rho) < 2e-13,
               "mixed density keeps the distinct electron and species axes in the tensor and coordinates");

    double sentinel = 123.0;
    check_cond(aim_mc_state_eval_species_ea_pair_density(mc, 1, re, rs, &sentinel) == AIM_ERR_ARG && sentinel == 123.0,
               "mixed density rejects an invalid species without changing output");
    check_cond(aim_mc_state_eval_species_ea_coulomb(mc, 1, &sentinel) == AIM_ERR_ARG && sentinel == 123.0,
               "mixed Coulomb rejects an invalid species index without changing output");
    aim_mc_state_destroy(mc);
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
    double expected_gamma_tr = 1.0 + 1.0 / 1836.15267343 + 1.0 / 3670.48296788; /* host-declared */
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
    check_cond(fabs(basins[0].component_sum_N_diff) < 5e-6 &&
               fabs(basins[1].component_sum_N_diff) < 5e-6,
               "per-basin Gamma_N component sum agrees within cubature tolerance");
    printf("  HD+ MC basins: Gamma_N=(%.8f, %.8f) closure=%.2e component_diff=(%.2e,%.2e) "
           "sum_L_mc=%.2e sum_L_sp=(%.2e,%.2e,%.2e)\n",
           basins[0].Gamma_N, basins[1].Gamma_N, mrep.closure_residual_Gamma_N,
           basins[0].component_sum_N_diff, basins[1].component_sum_N_diff,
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

    double rho, hess[9];
    cb_species_eval(&cb_e1, pt, 2, NULL, &rho, NULL, hess);
    check_cond(fabs(ksp[0] - gsp[0] + 0.25 * (hess[0] + hess[4] + hess[8])) < 1e-14,
               "Gaussian electronic K-G equals minus one quarter of the density Laplacian");
    const double callback_pair = 1.0;
    check_cond(aim_mc_state_set_species_ea_2rdm(mc, 0, 1, 1, &callback_pair) == AIM_ERR_UNSUPPORTED,
               "refuse mixed pair validation when only callback 1-RDMs are available");
    double unavailable_energy = 19.0;
    check_cond(aim_mc_state_eval_species_ea_coulomb(mc, 0, &unavailable_energy) == AIM_ERR_UNSUPPORTED &&
               unavailable_energy == 19.0,
               "refuse mixed Coulomb expectation without a verified Gaussian pair tensor");

    aim_density_source oversized = s_e;
    oversized.n_scratch = INT64_MAX;
    check_cond(aim_mc_state_attach_electrons_source(mc, &oversized, cb_species_kin, &cb_e1, 4, 1.0) ==
                   AIM_ERR_RANGE,
               "reject unaddressable callback scratch");
    check_cond(aim_mc_state_eval_point(mc, pt, &gmc, NULL, NULL, rsp, NULL, NULL) == AIM_OK,
               "existing source remains valid after rejecting a replacement");

    /* Negative validation checks */
    const double neg_m_ctr[3] = {0.0, 0.0, 0.0};
    const int32_t pt1[1] = {1};
    const double pe1[1] = {1.0}, mo1[1] = {1.0};
    check_cond(aim_mc_state_add_species_gto(mc, "bad", -1.0, 1.0, 0.5, AIM_MC_FERMION, 1.0,
                                              1, neg_m_ctr, pt1, pe1, 1, mo1, mo1, NULL) == AIM_ERR_ARG,
               "reject negative mass");
    check_cond(aim_mc_state_load_buffer("<Title>NoNonBO</Title>", 22, &rc) == NULL && rc == AIM_ERR_PARSE,
               "reject buffer missing <Non-BO Quantum Species>");
    aim_mc_state_destroy(mc);

    mc = aim_mc_state_create("unit", AIM_MC_NORM_UNIT, &rc);
    check_cond(mc && aim_mc_state_attach_electrons_source(mc, &s_e, NULL, NULL, 0, 2.0) == AIM_OK &&
               aim_mc_state_add_species_source(mc, "p", 2.0, 1.0, 0.5, AIM_MC_FERMION, 3.0,
                                               &s_n, NULL, NULL, 0) == AIM_OK,
               "attach unit-normalized species with explicit particle counts");
    check_cond(aim_mc_state_set_species_ea_2rdm(mc, 0, 1, 1, &callback_pair) == AIM_ERR_UNSUPPORTED,
               "refuse a unit-normalized pair tensor without its declared scale");
    aim_mc_state_info info;
    aim_mc_species_info species;
    check_cond(aim_mc_state_get_info(mc, &info) == AIM_OK && info.n_electrons == 2.0 &&
               info.tr_gamma_mc == 1.5 &&
               aim_mc_state_get_species_info(mc, 1, &species) == AIM_OK &&
               species.n_particles == 3.0 && species.tr_rdm1 == 1.0,
               "unit-normalized callback traces are distinguished from particle counts");
    aim_mc_state_destroy(mc);
    (void)ctx;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 1;
    test_ea_pair_rdm_validation_and_copy();
    test_ea_pair_molecular_coulomb();
    test_wfx_parse_eval_and_basins(ctx);
    test_mass_limit_and_callback_sources(ctx);
    aim_ctx_destroy(ctx);
    printf(g_fails ? "test_mc_aim: %d FAILURES\n" : "test_mc_aim: all gates passed\n", g_fails);
    return g_fails ? 1 : 0;
}
