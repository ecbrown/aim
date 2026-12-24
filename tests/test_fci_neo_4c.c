/*
 * test_fci_neo_4c.c - the electron of a relativistic NEO-FCI state is a four-component density (aim_run_fci, Dirac-Coulomb-Gaunt)
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * The Dirac-Coulomb-Gaunt route of aim_run_fci solves the electron and the quantum protons of H2+ and HD+ as positive-energy Dirac
 * particles in the restricted-kinetic-balance span of their Gaussian bases. The electron slot of the multicomponent state it returns
 * is the four-component density of the electron one-matrix, the natural spinors with their large and small components, as the
 * slot of a state loaded from a file is; the small-component density, its flux through the zero-flux basins of Gamma_MC^rel
 * (AIM_MC_DIAG_SMALL_COMPONENT_FLUX) and the Dirac kinetic energy density are those of the file route. Cases (argument):
 *   density       the electron density of the state against the J^0 marginal that aim_run_fci also returns (root_wfn[0]), point by point
 *                 and to rounding, its derivatives against finite differences, the field label, the requests that the slot refuses
 *   nr_limit      c = 1e9: the small components are zero, the slot is the scalar J^0 marginal and the flux is refused, not reported as 0
 *   refusal       the basin interaction energies of the state are refused by name (the quantum species are Dirac particles whose
 *                 kinetic energy, Coulomb cumulants over spinors and Gaunt channel this version does not locate)
 *   flux_h2p      H2+ (sto-3g electrons, a Gaussian s set for each proton): the populations of the basins, the small-component population
 *                 and the Dirac kinetic energy of the electron against the FCI's own numbers, and the flux through the mid-plane,
 *                 which the inversion symmetry makes zero
 *   flux_hdp      HD+ in the same bases: the flux does not vanish, the two basins have opposite fluxes, the populations and the energy hold
 *   flux_hdp_dz   HD+ with cc-pVDZ electrons: the same checks in a larger basis
 *   flux_scaling  the flux and the small-component population of HD+ at c = 137.036 and half of it: both are O(c^-2)
 * Every number is raw: a sum over the basins minus its reference, never rescaled; the thresholds are absolute and a few times the
 * differences measured, not physical tolerances.
 */
#include "aim.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_fail = 0;
#define CHECK(ok, ...)                                         \
    do {                                                       \
        if (!(ok)) {                                           \
            fprintf(stderr, "FAIL line %d: ", __LINE__);       \
            fprintf(stderr, __VA_ARGS__);                      \
            fputc('\n', stderr);                               \
            g_fail = 1;                                        \
        }                                                      \
    } while (0)

#define MAX_BASINS 8

/* the lab-pinned ion: protons at +-R/2 on z, one electron, one quantum proton or deuteron at each */
static int32_t solve(aim_ctx *ctx, int hd, const char *basis, double c, aim_fci_result *res)
{
    const double z[2] = {1.0, 1.0}, m[2] = {AIM_M_PROTON_AU, hd ? AIM_M_DEUTERON_AU : AIM_M_PROTON_AU};
    const double R = 2.0, xyz[6] = {0.0, 0.0, -0.5 * R, 0.0, 0.0, 0.5 * R};
    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = basis;
    cfg.neo_basis_name = "nakai-3-s";
    cfg.net_charge = 1;
    cfg.multiplicity = 2;
    cfg.n_roots = 1;
    cfg.clamped_bo = 0;
    cfg.enable_neo_fci = 1;
    cfg.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_GAUNT;
    cfg.finite_nucleus = 0;
    cfg.c_au = c;
    memset(res, 0, sizeof(*res));
    return aim_run_fci(ctx, 2, z, m, xyz, &cfg, res);
}

static const double probes[30][3] = {
    {0.0, 0.0, -1.0},    {0.0, 0.0, 1.0},     {0.02, 0.0, -1.0},   {0.0, 0.01, 1.0},    {0.0, 0.0, 0.0},      {0.3, 0.2, 0.1},
    {-0.4, 0.5, -0.7},   {0.7, -0.3, 0.9},    {0.1, 0.1, -1.6},    {-0.2, 0.3, 1.5},    {1.0, 1.0, 1.0},      {-1.2, 0.4, -0.3},
    {0.05, -0.02, -0.95}, {0.5, 0.0, 0.95},   {0.0, 0.0, -2.5},    {0.0, 0.0, 2.5},     {1.5, -1.5, 0.5},     {2.0, 1.0, -2.0},
    {0.0, 0.0, -4.0},    {0.0, 0.0, 4.0},     {3.0, 0.0, 0.0},     {0.0, -3.5, 1.0},    {2.0, 2.0, 2.0},      {-5.0, 1.0, 0.0},
    {0.0, 0.0, -6.0},    {0.0, 0.0, 6.0},     {0.25, 0.25, -0.5},  {-0.3, 0.1, 0.4},    {0.6, 0.6, 0.0},      {0.0, 0.0, 0.5}};

static double density_of_state(const aim_mc_state *mc, const double p[3], double *gamma, double grad[3], double hess[9])
{
    double rho[3] = {NAN, NAN, NAN};
    const int32_t rc = aim_mc_state_eval_point(mc, p, gamma, grad, hess, rho, NULL, NULL);
    CHECK(rc == AIM_OK, "aim_mc_state_eval_point rc=%d at (%g,%g,%g)", (int)rc, p[0], p[1], p[2]);
    return rho[0];
}

/* the electron density of the state is the J^0 marginal of the CI, point by point and to rounding */
static void check_density(aim_ctx *ctx, const char *name, const aim_fci_result *res)
{
    aim_mc_state_info info;
    CHECK(aim_mc_state_get_info(res->mc_state, &info) == AIM_OK, "%s: get_info", name);
    CHECK(info.has_electrons && info.total_species == 3 && strcmp(info.field_label, "gamma_mc_rel") == 0,
          "%s: three species, electrons first, the field is gamma_mc_rel (%s)", name, info.field_label);
    double worst = 0.0, near_nucleus = 0.0;
    for (int k = 0; k < 30; ++k) {
        double rho_w = NAN;
        CHECK(aim_eval_density_batch(ctx, res->root_wfn[0], 1, probes[k], 0, 0, &rho_w, NULL, NULL, NULL, NULL, NULL) == AIM_OK,
              "%s: density of root_wfn at probe %d", name, k);
        const double rho_s = density_of_state(res->mc_state, probes[k], NULL, NULL, NULL);
        const double rel = fabs(rho_s - rho_w) / fmax(rho_w, 1e-300);
        worst = fmax(worst, rel);
        if (k < 4) near_nucleus = fmax(near_nucleus, rel);
        CHECK(rho_w > 0.0 && rho_s > 0.0, "%s: positive density at probe %d", name, k);
    }
    printf("%-16s electron density, four-component slot against the J^0 marginal: largest relative difference %.2e (near the nuclei %.2e)\n",
           name, worst, near_nucleus);
    CHECK(worst < 1e-12, "%s: the four-component electron density differs from the J^0 marginal by %.3e", name, worst);
    /* the derivatives of the field: central differences of the field and of its gradient */
    const double h = 1e-4;
    for (int k = 4; k < 10; ++k) {
        double g0 = NAN, grad[3], hess[9];
        (void)density_of_state(res->mc_state, probes[k], &g0, grad, hess);
        double gscale = fabs(grad[0]) + fabs(grad[1]) + fabs(grad[2]), hscale = 0.0;
        for (int i = 0; i < 9; ++i) hscale = fmax(hscale, fabs(hess[i]));
        for (int a = 0; a < 3; ++a) {
            double pp[3] = {probes[k][0], probes[k][1], probes[k][2]}, pm[3] = {probes[k][0], probes[k][1], probes[k][2]};
            pp[a] += h;
            pm[a] -= h;
            double gp = NAN, gm = NAN, gradp[3], gradm[3], hp[9], hm[9];
            (void)density_of_state(res->mc_state, pp, &gp, gradp, hp);
            (void)density_of_state(res->mc_state, pm, &gm, gradm, hm);
            CHECK(fabs((gp - gm) / (2.0 * h) - grad[a]) <= 1e-6 * gscale + 1e-9, "%s: probe %d: d Gamma/dx%d = %.9e against the difference %.9e",
                  name, k, a, grad[a], (gp - gm) / (2.0 * h));
            for (int b = 0; b < 3; ++b)
                CHECK(fabs((gradp[b] - gradm[b]) / (2.0 * h) - hess[3 * b + a]) <= 1e-5 * hscale + 1e-9,
                      "%s: probe %d: d2 Gamma/dx%d dx%d = %.9e against the difference %.9e", name, k, b, a, hess[3 * b + a],
                      (gradp[b] - gradm[b]) / (2.0 * h));
        }
    }
}

static void case_density(aim_ctx *ctx)
{
    static const struct { const char *name; int hd; const char *basis; double c; } cases[4] = {
        {"H2+ sto-3g", 0, "sto-3g", AIM_C_AU}, {"HD+ sto-3g", 1, "sto-3g", AIM_C_AU},
        {"HD+ cc-pVDZ", 1, "cc-pvdz", AIM_C_AU}, {"HD+ c = 16", 1, "sto-3g", 16.0}};
    for (int k = 0; k < 4; ++k) {
        aim_fci_result res;
        const int32_t rc = solve(ctx, cases[k].hd, cases[k].basis, cases[k].c, &res);
        CHECK(rc == AIM_OK && res.mc_state && res.root_wfn[0], "%s: the NEO-FCI state (rc=%d)", cases[k].name, (int)rc);
        if (rc != AIM_OK) continue;
        CHECK(res.small_comp_elec > 0.0 && res.small_comp_elec < 1e-2, "%s: the electron has small components (%.3e)", cases[k].name,
              res.small_comp_elec);
        check_density(ctx, cases[k].name, &res);
        /* the slot declares its own picture, and the flux can be requested of it */
        CHECK(aim_mc_state_set_electron_field(res.mc_state, AIM_MC_ELECTRON_FIELD_RHO) == AIM_ERR_UNSUPPORTED,
              "%s: a four-component slot declares its own picture", cases[k].name);
        CHECK(aim_mc_state_set_diagnostics(res.mc_state, AIM_MC_DIAG_SMALL_COMPONENT_FLUX) == AIM_OK, "%s: the flux can be requested",
              cases[k].name);
        CHECK(aim_mc_state_set_diagnostics(res.mc_state, 0x80000000u) == AIM_ERR_ARG, "%s: an unknown diagnostic is refused", cases[k].name);
        CHECK(aim_mc_state_set_diagnostics(res.mc_state, 0u) == AIM_OK, "%s: the request can be cleared", cases[k].name);
        aim_fci_result_free(&res);
    }
}

static void case_nr_limit(aim_ctx *ctx)
{
    aim_fci_result res;
    const int32_t rc = solve(ctx, 1, "sto-3g", 1e9, &res);
    CHECK(rc == AIM_OK && res.mc_state && res.root_wfn[0], "the NEO-FCI state at c = 1e9 (rc=%d)", (int)rc);
    if (rc != AIM_OK) return;
    aim_mc_state_info info;
    CHECK(aim_mc_state_get_info(res.mc_state, &info) == AIM_OK && strcmp(info.field_label, "gamma_mc_rel") == 0,
          "the J^0 declaration holds at the nonrelativistic limit (%s)", info.field_label);
    CHECK(res.small_comp_elec == 0.0, "no small component at c = 1e9 (%.3e)", res.small_comp_elec);
    CHECK(aim_mc_state_set_diagnostics(res.mc_state, AIM_MC_DIAG_SMALL_COMPONENT_FLUX) == AIM_ERR_UNSUPPORTED,
          "the flux of a state without small components is refused, not reported as zero");
    for (int k = 0; k < 8; ++k) {
        double rho_w = NAN;
        CHECK(aim_eval_density_batch(ctx, res.root_wfn[0], 1, probes[k], 0, 0, &rho_w, NULL, NULL, NULL, NULL, NULL) == AIM_OK,
              "density of root_wfn at probe %d", k);
        const double rho_s = density_of_state(res.mc_state, probes[k], NULL, NULL, NULL);
        CHECK(fabs(rho_s - rho_w) <= 1e-13 * rho_w, "probe %d: the slot is the J^0 marginal (%.15e, %.15e)", k, rho_s, rho_w);
    }
    aim_fci_result_free(&res);
}

static void case_refusal(aim_ctx *ctx)
{
    aim_fci_result res;
    const int32_t rc = solve(ctx, 1, "sto-3g", AIM_C_AU, &res);
    CHECK(rc == AIM_OK && res.mc_state, "the NEO-FCI state (rc=%d)", (int)rc);
    if (rc != AIM_OK) return;
    aim_mc_bie_basin basins[AIM_MC_BIE_MAX_BASINS];
    aim_mc_bie_report rep;
    memset(&rep, 0, sizeof(rep));
    aim_mc_bie_options opt;
    aim_mc_bie_options_default(&opt);
    opt.has_host_energy = 1;
    opt.host_energy_ha = res.energies_ha[0];
    const int32_t brc = aim_mc_integrate_bie(ctx, res.mc_state, &opt, AIM_MC_BIE_MAX_BASINS, basins, &rep);
    CHECK(brc == AIM_ERR_UNSUPPORTED && rep.status == AIM_ERR_UNSUPPORTED && strcmp(rep.refusal_code, "mc_bie_refused_dirac_species") == 0 &&
              rep.n_basins == 0,
          "the basin interaction energies of a state of Dirac species are refused by name (rc=%d, %s)", (int)brc, rep.refusal_code);
    printf("BIE of the relativistic NEO-FCI state: %s\n  %s\n", rep.refusal_code, rep.refusal_reason);
    aim_fci_result_free(&res);
}

typedef struct flux_run {
    aim_mc_basin_result basins[MAX_BASINS];
    aim_mc_report rep;
    double flux[2], small_n[2], electrons[2], kinetic;
    int32_t rc;
} flux_run;

static const aim_mc_basin_result *basin_of_atom(const flux_run *r, int32_t atom)
{
    for (int32_t b = 0; b < r->rep.n_basins; ++b)
        if (r->basins[b].atom_index == atom) return &r->basins[b];
    return NULL;
}

/* the zero-flux basins of Gamma_MC^rel with the small-component diagnostics; the checks that hold for every state */
static void integrate_flux(aim_ctx *ctx, const char *name, aim_fci_result *res, double tol_kinetic, double tol_small, flux_run *r)
{
    memset(r, 0, sizeof(*r));
    CHECK(aim_mc_state_set_diagnostics(res->mc_state, AIM_MC_DIAG_SMALL_COMPONENT_FLUX) == AIM_OK, "%s: request the flux", name);
    r->rc = aim_mc_integrate_basins(ctx, res->mc_state, NULL, NULL, MAX_BASINS, r->basins, &r->rep);
    CHECK(r->rc == AIM_OK, "%s: aim_mc_integrate_basins rc=%d", name, (int)r->rc);
    if (r->rc != AIM_OK) return;
    const aim_mc_basin_result *a = basin_of_atom(r, 0), *b = basin_of_atom(r, 1);
    CHECK(a && b && r->rep.n_basins == 2 && r->rep.n_unconverged_basins == 0, "%s: two converged basins, one on each proton", name);
    CHECK(r->rep.diagnostics == AIM_MC_DIAG_SMALL_COMPONENT_FLUX && strcmp(r->rep.field_label, "gamma_mc_rel") == 0,
          "%s: the report holds the flux of the field gamma_mc_rel", name);
    if (!a || !b) return;
    r->flux[0] = a->small_component_boundary_flux;
    r->flux[1] = b->small_component_boundary_flux;
    r->small_n[0] = a->small_component_N;
    r->small_n[1] = b->small_component_N;
    r->electrons[0] = a->species[0].N_s;
    r->electrons[1] = b->species[0].N_s;
    /* the particle numbers: one electron, one of each nucleus, in the zero-flux basins */
    for (int s = 0; s < 3; ++s)
        CHECK(fabs(r->rep.sum_N_species[s] - 1.0) < 2e-5, "%s: species %d, %.9f particles in the basins", name, s, r->rep.sum_N_species[s]);
    /* the small-component population: the independent decomposition of the one-matrix into natural spinors and components (the
     * state's own small_comp_elec) against the integral of the small-component density of the evaluator */
    const double n_small = r->rep.sum_small_component_N;
    CHECK(fabs(n_small - res->small_comp_elec) <= tol_small, "%s: small-component population %.9e against the FCI's %.9e", name, n_small,
          res->small_comp_elec);
    CHECK(fabs(a->small_component_N + b->small_component_N - n_small) < 1e-18 && a->small_component_N > 0.0 && b->small_component_N > 0.0,
          "%s: the report sums the basins, and both hold some", name);
    /* the Dirac kinetic energy density of the slot: its integral over the basins is the kinetic energy of the electron in the FCI */
    r->kinetic = a->species[0].G_s + b->species[0].G_s;
    CHECK(fabs(r->kinetic - res->electronic_kinetic_ha) <= tol_kinetic, "%s: Dirac kinetic energy of the electron %.10f against the FCI's %.10f", name,
          r->kinetic, res->electronic_kinetic_ha);
    CHECK(a->species[0].G_s == a->species[0].K_s && b->species[0].G_s == b->species[0].K_s, "%s: the electron's G and K are the Dirac density", name);
    /* a closed surface: every interface enters twice with opposite normals, so the sum is the quadrature error of the total */
    CHECK(r->rep.sum_small_component_boundary_flux == r->flux[0] + r->flux[1], "%s: the report sums the basins", name);
    printf("%-14s N_e %.9f %.9f  N_S %.9e (FCI %.9e)  T_D %.10f (FCI %.10f)  flux %+.6e %+.6e  sum %+.2e\n", name, r->electrons[0], r->electrons[1],
           n_small, res->small_comp_elec, r->kinetic, res->electronic_kinetic_ha, r->flux[0], r->flux[1], r->flux[0] + r->flux[1]);
}

static void case_flux_h2p(aim_ctx *ctx)
{
    aim_fci_result res;
    flux_run r;
    const int32_t rc = solve(ctx, 0, "sto-3g", AIM_C_AU, &res);
    CHECK(rc == AIM_OK && res.mc_state, "H2+: the NEO-FCI state (rc=%d)", (int)rc);
    if (rc != AIM_OK) return;
    integrate_flux(ctx, "H2+ sto-3g", &res, 1e-8, 5e-11, &r);
    if (r.rc == AIM_OK && isfinite(r.flux[0])) {
        /* the two protons are the same particle: the basins are mirror images, so the flux through the mid-plane is that of an even
         * function's derivative: zero. What is left is the quadrature noise, four orders below the flux of HD+. */
        CHECK(fabs(r.electrons[0] - 0.5) < 1e-6 && fabs(r.electrons[1] - 0.5) < 1e-6, "H2+: half an electron in each basin (%.9f, %.9f)", r.electrons[0], r.electrons[1]);
        CHECK(fabs(r.flux[0]) < 5e-12 && fabs(r.flux[1]) < 5e-12, "H2+: the flux through the mid-plane vanishes by symmetry (%.3e, %.3e)", r.flux[0], r.flux[1]);
        CHECK(fabs(r.small_n[0] - r.small_n[1]) < 1e-12, "H2+: the basins hold the same small-component population (%.9e, %.9e)", r.small_n[0], r.small_n[1]);
    }
    aim_fci_result_free(&res);
}

static void check_hdp_flux(const char *name, const flux_run *r, double flux_lo, double flux_hi)
{
    if (r->rc != AIM_OK || !isfinite(r->flux[0])) return;
    CHECK(r->flux[0] < 0.0 && r->flux[1] > 0.0, "%s: the fluxes of the two basins have opposite signs (%.3e, %.3e)", name, r->flux[0], r->flux[1]);
    CHECK(fabs(r->flux[0]) > flux_lo && fabs(r->flux[0]) < flux_hi && fabs(r->flux[1]) > flux_lo && fabs(r->flux[1]) < flux_hi,
          "%s: the flux %.6e, %.6e is outside [%.2e, %.2e]", name, r->flux[0], r->flux[1], flux_lo, flux_hi);
    /* a closed surface: the two basins of the ion share one interface, so the fluxes are opposite and the sum is the quadrature error */
    CHECK(fabs(r->flux[0] + r->flux[1]) < 1e-2 * fabs(r->flux[0]), "%s: the fluxes of the two basins cancel (%.6e, %.6e)", name, r->flux[0], r->flux[1]);
    CHECK(fabs(r->flux[0]) > 100.0 * fabs(r->flux[0] + r->flux[1]), "%s: the flux %.6e is above its quadrature error %.2e", name, r->flux[0],
          fabs(r->flux[0] + r->flux[1]));
}

static void case_flux_hdp(aim_ctx *ctx)
{
    aim_fci_result res;
    flux_run r;
    const int32_t rc = solve(ctx, 1, "sto-3g", AIM_C_AU, &res);
    CHECK(rc == AIM_OK && res.mc_state, "HD+: the NEO-FCI state (rc=%d)", (int)rc);
    if (rc != AIM_OK) return;
    integrate_flux(ctx, "HD+ sto-3g", &res, 1e-8, 5e-11, &r);
    check_hdp_flux("HD+ sto-3g", &r, 5.5e-9, 7.5e-9);
    if (r.rc == AIM_OK && isfinite(r.flux[0]))
        CHECK(r.electrons[0] < 0.49 && r.electrons[1] > 0.51, "HD+: the heavier nucleus holds the larger share (%.9f, %.9f)", r.electrons[0], r.electrons[1]);
    aim_fci_result_free(&res);
}

static void case_flux_hdp_dz(aim_ctx *ctx)
{
    aim_fci_result res;
    flux_run r;
    const int32_t rc = solve(ctx, 1, "cc-pvdz", AIM_C_AU, &res);
    CHECK(rc == AIM_OK && res.mc_state, "HD+ cc-pVDZ: the NEO-FCI state (rc=%d)", (int)rc);
    if (rc != AIM_OK) return;
    integrate_flux(ctx, "HD+ cc-pVDZ", &res, 5e-6, 2e-10, &r);
    check_hdp_flux("HD+ cc-pVDZ", &r, 3.5e-8, 6e-8);
    aim_fci_result_free(&res);
}

static void case_flux_scaling(aim_ctx *ctx)
{
    aim_fci_result full, half;
    flux_run rf, rh;
    const int32_t rc1 = solve(ctx, 1, "sto-3g", AIM_C_AU, &full), rc2 = solve(ctx, 1, "sto-3g", 0.5 * AIM_C_AU, &half);
    CHECK(rc1 == AIM_OK && rc2 == AIM_OK, "the two NEO-FCI states (rc=%d, %d)", (int)rc1, (int)rc2);
    if (rc1 == AIM_OK && rc2 == AIM_OK) {
        integrate_flux(ctx, "HD+ c", &full, 1e-8, 5e-11, &rf);
        integrate_flux(ctx, "HD+ c/2", &half, 1e-8, 2e-10, &rh);
        if (rf.rc == AIM_OK && rh.rc == AIM_OK && isfinite(rf.flux[0]) && isfinite(rh.flux[0])) {
            /* rho_S = O(c^-2): the population and the flux follow each other, and both follow c^-2 */
            const double n_ratio = rh.rep.sum_small_component_N / rf.rep.sum_small_component_N, f_ratio = rh.flux[0] / rf.flux[0];
            printf("c^-2 scaling (c/2 over c): N_S %.4f, flux %.4f (c^2 ratio 4)\n", n_ratio, f_ratio);
            CHECK(fabs(n_ratio - 4.0) < 0.02, "the small-component population scales as c^-2 (%.4f)", n_ratio);
            CHECK(fabs(f_ratio / n_ratio - 1.0) < 0.01, "the flux scales as the population does (%.4f against %.4f)", f_ratio, n_ratio);
        }
    }
    aim_fci_result_free(&full);
    aim_fci_result_free(&half);
}

int main(int argc, char **argv)
{
    const char *which = argc > 1 ? argv[1] : "density";
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "create the context");
    if (!ctx) return aim_test_status(1);
    if (strcmp(which, "density") == 0) case_density(ctx);
    else if (strcmp(which, "nr_limit") == 0) case_nr_limit(ctx);
    else if (strcmp(which, "refusal") == 0) case_refusal(ctx);
    else if (strcmp(which, "flux_h2p") == 0) case_flux_h2p(ctx);
    else if (strcmp(which, "flux_hdp") == 0) case_flux_hdp(ctx);
    else if (strcmp(which, "flux_hdp_dz") == 0) case_flux_hdp_dz(ctx);
    else if (strcmp(which, "flux_scaling") == 0) case_flux_scaling(ctx);
    else {
        fprintf(stderr, "unknown case %s\n", which);
        g_fail = 1;
    }
    aim_ctx_destroy(ctx);
    return aim_test_status(g_fail);
}
