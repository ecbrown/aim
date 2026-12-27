/*
 * test_mc_rel.c - Gamma_MC^rel = sum_s (m_e/m_s) J_s^0 of a four-component NEO state: the file route
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * The states are H2 with one quantum proton (a Gaussian s and p set, with the proton mass that DIRAC writes, which agrees with AIM_M_PROTON_AU to 4e-9) and STO-3G electrons,
 * solved by the DIRAC-NEO driver of the maintainer's branch aim-neo-gammarel (nuclear-electronic Hartree-Fock, the proton a
 * Hartree product beside the electrons) and exported by utils/dirac_to_expanded_wfx.py of that branch:
 *     tests/data/neo_h2_ll.wfx        Levy-Leblond electrons: a scalar density, the field is Gamma_MC
 *     tests/data/neo_h2_x2c.wfx       X2C electrons: the density of the two-component picture, not J^0
 *     tests/data/neo_h2_4c.wfx        Dirac-Coulomb electrons at the physical c (AIM_C_AU): J_e^0 = psi^dagger psi
 *     tests/data/neo_h2_4c_c16.wfx    the same at c = 16 and
 *     tests/data/neo_h2_4c_c8.wfx     at c = 8 (a model device: the driver scales c, and the energy follows c^-2)
 *     tests/data/neo_water_{ll,x2c,4c}.wfx and tests/data/neo_hcn_{ll,x2c,4c}.wfx  polyatomic water (10 e, quantum H2) and HCN (14 e, quantum H1)
 * Only the copyright notice at the end of each title line was added by hand. The checks:
 *   1. the loader attaches the four-component electrons, names the field (gamma_mc_rel, gamma_mc, gamma_mc_2c_picture),
 *      and the registry holds gamma_mc_rel (body frame: RED, verdict open) and gamma_mc_rel_lab (lab_pinned: YELLOW, M1 open);
 *   2. the field is J_e^0 + (m_e/m_p) rho_p, point by point;
 *   3. the populations of every species, summed over the zero-flux basins, are the particle numbers;
 *   4. J^0 -> rho as c grows: the field and the electron populations approach the ones of the Levy-Leblond state as c^-2;
 *   5. with the protons removed the partition is the one that AIM computes for the four-component state alone;
 *   6. the project (AIM-H5) of the same file gives the same state;
 *   7. the selector is J^0 = psi^dagger psi (positive, conserved), never the scalar density psibar psi: the populations add up to
 *      the electron number, which psibar psi would miss by twice the small-component population. For four-component
 *      electrons the boundary term of the second-order representative that the J^0 selector leaves, the net flux of the small-component density through
 *      the boundary of each basin (small_component_boundary_flux), is computed, never rescaled, and checked against the
 *      small-component populations that the DIRAC-NEO export prints for the same states, the sum over the basins, the c^-2
 *      scaling and finite differences of the density of the small components.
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

typedef struct run {
    aim_mc_state *mc;
    aim_mc_state_info info;
    aim_mc_basin_result basins[MAX_BASINS];
    aim_mc_report rep;
    int32_t rc;
} run;

static void fixture_path(char *buf, size_t cap, const char *name)
{
    (void)snprintf(buf, cap, "%s/tests/data/%s", AIM_SOURCE_DIR, name);
}

static aim_mc_state *load_state(const char *name)
{
    char path[1024];
    fixture_path(path, sizeof(path), name);
    int32_t rc = AIM_OK;
    aim_mc_state *mc = aim_mc_state_load_file(path, &rc);
    CHECK(mc != NULL && rc == AIM_OK, "load %s (rc=%d): %s", name, (int)rc, aim_last_error_detail());
    return mc;
}

static int integrate(aim_ctx *ctx, aim_mc_state *mc, run *r)
{
    memset(r, 0, sizeof(*r));
    r->mc = mc;
    if (!mc) return 0;
    CHECK(aim_mc_state_get_info(mc, &r->info) == AIM_OK, "get_info");
    r->rc = aim_mc_integrate_basins(ctx, mc, NULL, NULL, MAX_BASINS, r->basins, &r->rep);
    CHECK(r->rc == AIM_OK, "aim_mc_integrate_basins rc=%d", (int)r->rc);
    return r->rc == AIM_OK;
}

/* the basin of a nucleus (the centre index of the attractor), or NULL */
static const aim_mc_basin_result *basin_of_atom(const run *r, int32_t atom)
{
    for (int32_t b = 0; b < r->rep.n_basins; ++b)
        if (r->basins[b].atom_index == atom) return &r->basins[b];
    return NULL;
}

/* largest difference between the electron populations of the two nuclear basins of two states */
static double electron_population_gap(const run *a, const run *b)
{
    double gap = 0.0;
    for (int32_t atom = 0; atom < 2; ++atom) {
        const aim_mc_basin_result *x = basin_of_atom(a, atom), *y = basin_of_atom(b, atom);
        if (!x || !y) return NAN;
        gap = fmax(gap, fabs(x->species[0].N_s - y->species[0].N_s));
    }
    return gap;
}

static const double probes[6][3] = {{0.0, 0.0, 0.065}, {0.0, 0.0, 1.295}, {0.0, 0.0, 0.767},
                                    {0.4, 0.2, 0.3},   {-0.5, 0.3, 1.0},  {0.2, 0.1, 2.0}};

/* largest relative difference between the fields of two states over the probe points */
static double field_gap(const aim_mc_state *a, const aim_mc_state *b)
{
    double gap = 0.0;
    for (int k = 0; k < 6; ++k) {
        double ga = 0.0, gb = 0.0;
        CHECK(aim_mc_state_eval_point(a, probes[k], &ga, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
                  aim_mc_state_eval_point(b, probes[k], &gb, NULL, NULL, NULL, NULL, NULL) == AIM_OK,
              "evaluate the field at probe %d", k);
        gap = fmax(gap, fabs(ga - gb) / gb);
    }
    return gap;
}

static void check_registry(void)
{
    const int32_t idx = aim_selector_find("gamma_mc_rel");
    aim_selector_info sel;
    CHECK(idx >= 0 && aim_selector_get(idx, &sel) == AIM_OK, "gamma_mc_rel is in the selector registry");
    if (idx < 0) return;
    /* at the status of gamma_MC: nothing is assessed for it, so it stays diagnostic */
    const int32_t old_idx = aim_selector_find("gamma_MC");
    aim_selector_info old;
    CHECK(old_idx >= 0 && aim_selector_get(old_idx, &old) == AIM_OK, "gamma_MC is in the registry");
    CHECK(sel.tier == AIM_TIER_RED && sel.best_case_tier == AIM_TIER_GREEN && strcmp(sel.verdict, "open") == 0,
          "gamma_mc_rel is RED with best case GREEN and verdict open (tier %d, verdict %s)", (int)sel.tier, sel.verdict);
    CHECK(sel.marks[0] == AIM_MARK_OPEN && sel.marks[1] == AIM_MARK_OPEN && sel.marks[2] == AIM_MARK_YES &&
              sel.marks[3] == AIM_MARK_OPEN && sel.marks[4] == AIM_MARK_YES,
          "gamma_mc_rel carries the marks of gamma_MC, none assessed");
    CHECK(sel.marks_met == 2, "two marks met");
    aim_selector_info lab;
    CHECK(aim_selector_get(aim_selector_find("gamma_mc_rel_lab"), &lab) == AIM_OK, "gamma_mc_rel_lab is in the selector registry");
    CHECK(lab.tier == AIM_TIER_YELLOW && lab.marks_met == 4 && lab.marks[0] == AIM_MARK_OPEN && lab.marks[1] == AIM_MARK_YES &&
              lab.marks[2] == AIM_MARK_YES && lab.marks[3] == AIM_MARK_YES && lab.marks[4] == AIM_MARK_YES &&
              strcmp(lab.verdict, "provisional") == 0 && strcmp(lab.slice, "laboratory frame") == 0,
          "gamma_mc_rel_lab is YELLOW with M1 open (tier %d, verdict %s)", (int)lab.tier, lab.verdict);
}

static void check_loader(void)
{
    struct {
        const char *file;
        int32_t field;
        const char *label;
    } cases[] = {{"neo_h2_4c.wfx", AIM_MC_ELECTRON_FIELD_J0, "gamma_mc_rel"},
                 {"neo_h2_ll.wfx", AIM_MC_ELECTRON_FIELD_RHO, "gamma_mc"},
                 {"neo_h2_x2c.wfx", AIM_MC_ELECTRON_FIELD_2C_PICTURE, "gamma_mc_2c_picture"}};
    for (int k = 0; k < 3; ++k) {
        aim_mc_state *mc = load_state(cases[k].file);
        if (!mc) continue;
        aim_mc_state_info info;
        CHECK(aim_mc_state_get_info(mc, &info) == AIM_OK, "get_info %s", cases[k].file);
        CHECK(info.electron_field == cases[k].field && strcmp(info.field_label, cases[k].label) == 0,
              "%s: field %d label %s (expected %d, %s)", cases[k].file, (int)info.electron_field, info.field_label,
              (int)cases[k].field, cases[k].label);
        CHECK(info.has_electrons == 1 && info.n_quantum_species == 1 && info.total_species == 2 &&
                  fabs(info.n_electrons - 2.0) < 1e-12 && strcmp(info.coordinate_frame, "lab_pinned") == 0,
              "%s: two species, two electrons, the basis pinned in the laboratory frame", cases[k].file);
        const int32_t tiers[3] = {AIM_TIER_YELLOW, AIM_TIER_GREEN, AIM_TIER_RED};
        CHECK(info.selector_tier == tiers[k],
              "%s: a lab_pinned state has Gamma_MC GREEN, Gamma_MC^rel YELLOW and the two-component picture RED (tier %d)", cases[k].file, (int)info.selector_tier);
        aim_mc_species_info sp;
        CHECK(aim_mc_state_get_species_info(mc, 1, &sp) == AIM_OK && strcmp(sp.symbol, "H") == 0 &&
                  fabs(sp.mass_me - AIM_M_PROTON_AU) < 1e-8 && sp.charge == 1.0 && sp.spin == 0.5 &&
                  sp.statistics == AIM_MC_FERMION && fabs(sp.n_particles - 1.0) < 1e-14 &&
                  fabs(sp.tr_rdm1 - 1.0) < 1e-12,
              "%s: the proton species (mass, charge, spin, statistics, particle number, Tr(gamma S) = 1)", cases[k].file);
        aim_mc_species_info el;
        CHECK(aim_mc_state_get_species_info(mc, 0, &el) == AIM_OK && strcmp(el.symbol, "e") == 0 &&
                  fabs(el.tr_rdm1 - 2.0) < 1e-12,
              "%s: the electron species and its trace", cases[k].file);
        /* a four-component density declares its own picture; a scalar wavefunction is declared by its caller */
        if (cases[k].field == AIM_MC_ELECTRON_FIELD_J0) {
            CHECK(aim_mc_state_set_electron_field(mc, AIM_MC_ELECTRON_FIELD_RHO) == AIM_ERR_UNSUPPORTED,
                  "%s: a four-component density declares its own picture", cases[k].file);
        } else {
            CHECK(aim_mc_state_set_electron_field(mc, AIM_MC_ELECTRON_FIELD_J0) == AIM_OK &&
                      aim_mc_state_get_info(mc, &info) == AIM_OK && strcmp(info.field_label, "gamma_mc_rel") == 0,
                  "%s: the caller of a wavefunction may declare its density a J^0 marginal", cases[k].file);
            CHECK(aim_mc_state_set_electron_field(mc, cases[k].field) == AIM_OK &&
                      aim_mc_state_get_info(mc, &info) == AIM_OK && strcmp(info.field_label, cases[k].label) == 0,
                  "%s: and declare it back", cases[k].file);
        }
        CHECK(aim_mc_state_set_electron_field(mc, 9) == AIM_ERR_ARG, "an unknown field is refused");
        aim_mc_state_destroy(mc);
    }
    CHECK(aim_mc_state_set_electron_field(NULL, AIM_MC_ELECTRON_FIELD_J0) == AIM_ERR_ARG, "no state: AIM_ERR_ARG");
    CHECK(aim_mc_state_attach_electrons_4c(NULL, NULL) == AIM_ERR_ARG, "no density: AIM_ERR_ARG");
    CHECK(aim_mc_state_remove_species(NULL) == AIM_ERR_ARG, "no state: AIM_ERR_ARG");
    int32_t rc = AIM_OK;
    aim_mc_state *bare = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
    CHECK(bare && rc == AIM_OK, "create an empty state");
    CHECK(aim_mc_state_remove_species(bare) == AIM_ERR_UNSUPPORTED, "no electron slot: nothing would remain");
    CHECK(aim_mc_state_set_electron_field(bare, AIM_MC_ELECTRON_FIELD_J0) == AIM_ERR_UNSUPPORTED,
          "no electron slot to declare a picture of");
    aim_mc_state_destroy(bare);
}

/* a four-component density attached by hand keeps its caller's ownership */
static void check_borrowed_attach(void)
{
    char path[1024];
    fixture_path(path, sizeof(path), "neo_h2_4c.wfx");
    int32_t rc = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_project_state(path, &rc);
    CHECK(d != NULL && rc == AIM_OK, "load the four-component state alone: %s", aim_last_error_detail());
    aim_mc_state *mc = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
    if (!d || !mc) {
        if (d) aim_wfx_4c_density_destroy(d);
        if (mc) aim_mc_state_destroy(mc);
        return;
    }
    CHECK(aim_mc_state_attach_electrons_4c(mc, d) == AIM_OK, "attach the four-component electrons");
    aim_mc_state_info info;
    CHECK(aim_mc_state_get_info(mc, &info) == AIM_OK && info.electron_field == AIM_MC_ELECTRON_FIELD_J0 &&
              info.n_quantum_species == 0 && strcmp(info.field_label, "gamma_mc_rel") == 0,
          "one species: the field is J_e^0, labelled gamma_mc_rel");
    CHECK(aim_mc_state_set_electron_field(mc, AIM_MC_ELECTRON_FIELD_RHO) == AIM_ERR_UNSUPPORTED,
          "the picture of an attached four-component state is not redeclared");
    double g = 0.0, j0 = 0.0;
    CHECK(aim_mc_state_eval_point(mc, probes[3], &g, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
              aim_wfx_4c_density_eval_point(d, probes[3], 0, &j0, NULL, NULL) == AIM_OK && fabs(g - j0) <= 1e-14 * j0,
          "one species: the field is J_e^0 of the same density, bit for bit");
    aim_mc_state_destroy(mc); /* the state does not own d */
    double again = 0.0;
    CHECK(aim_wfx_4c_density_eval_point(d, probes[3], 0, &again, NULL, NULL) == AIM_OK && again == j0,
          "the density outlives the state that borrowed it");
    aim_wfx_4c_density_destroy(d);
}

/* rho_S = psi_S^dagger psi_S: J^0 = rho_L + rho_S, and its gradient and Hessian against central finite differences */
static void check_small_density(void)
{
    char path[1024];
    fixture_path(path, sizeof(path), "neo_h2_4c.wfx");
    int32_t rc = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_project_state(path, &rc);
    CHECK(d != NULL && rc == AIM_OK, "load the four-component state: %s", aim_last_error_detail());
    if (!d) return;
    double dummy = 0.0, g_dummy[3], h_dummy[9];
    CHECK(aim_wfx_4c_density_eval_small_point(NULL, probes[0], 0, &dummy, NULL, NULL) == AIM_ERR_ARG &&
              aim_wfx_4c_density_eval_small_point(d, NULL, 0, &dummy, NULL, NULL) == AIM_ERR_ARG &&
              aim_wfx_4c_density_eval_small_point(d, probes[0], 3, &dummy, g_dummy, h_dummy) == AIM_ERR_ARG &&
              aim_wfx_4c_density_eval_small_point(d, probes[0], 1, &dummy, NULL, NULL) == AIM_ERR_ARG &&
              aim_wfx_4c_density_eval_small_point(d, probes[0], 2, &dummy, g_dummy, NULL) == AIM_ERR_ARG,
          "bad arguments of the small-component evaluator are refused");
    const double h = 2e-5; /* the truncation error of the central differences is about h^2, their rounding 1e-16 / h */
    for (int k = 0; k < 6; ++k) {
        double j0 = 0.0, rs = 0.0, gs[3], hs[9];
        CHECK(aim_wfx_4c_density_eval_point(d, probes[k], 0, &j0, NULL, NULL) == AIM_OK &&
                  aim_wfx_4c_density_eval_small_point(d, probes[k], 2, &rs, gs, hs) == AIM_OK,
              "evaluate J^0 and rho_S at probe %d", k);
        /* J^0 = rho_L + rho_S with both positive: the small component is a c^-2 correction (c = 137.036) */
        CHECK(rs > 0.0 && rs < 1e-3 * j0, "probe %d: 0 < rho_S (%.3e) << J^0 (%.3e)", k, rs, j0);
        double gnorm = 0.0, hnorm = 0.0;
        for (int a = 0; a < 3; ++a) gnorm += gs[a] * gs[a];
        gnorm = sqrt(gnorm);
        for (int a = 0; a < 9; ++a) hnorm = fmax(hnorm, fabs(hs[a]));
        for (int a = 0; a < 3; ++a) {
            double xp[3] = {probes[k][0], probes[k][1], probes[k][2]}, xm[3] = {probes[k][0], probes[k][1], probes[k][2]};
            double rp = 0.0, rm = 0.0, gp[3], gm[3], hp[9], hm[9];
            xp[a] += h;
            xm[a] -= h;
            CHECK(aim_wfx_4c_density_eval_small_point(d, xp, 2, &rp, gp, hp) == AIM_OK &&
                      aim_wfx_4c_density_eval_small_point(d, xm, 2, &rm, gm, hm) == AIM_OK,
                  "probe %d: neighbours", k);
            /* the central differences are good to (h^2 / 6) times the third derivative: the gradient is compared at the scale
             * of the gradient and of the density plus a share of h times the Hessian (near a nucleus rho_S is about r^2 and its
             * gradient vanishes), the Hessian at the scale of the Hessian */
            const double gscale = gnorm + rs, hscale = hnorm + rs;
            CHECK(fabs((rp - rm) / (2.0 * h) - gs[a]) <= 1e-5 * gscale + 1e-3 * h * hnorm,
                  "probe %d: d rho_S / dx%d = %.9e against the finite difference %.9e", k, a, gs[a], (rp - rm) / (2.0 * h));
            for (int b = 0; b < 3; ++b)
                CHECK(fabs((gp[b] - gm[b]) / (2.0 * h) - hs[3 * b + a]) <= 1e-5 * hscale,
                      "probe %d: d2 rho_S / dx%d dx%d = %.9e against the finite difference %.9e", k, b, a, hs[3 * b + a],
                      (gp[b] - gm[b]) / (2.0 * h));
        }
    }
    aim_wfx_4c_density_destroy(d);
}

/* requests of the diagnostic: refused where rho_S does not exist, cleared with the electron slot, NaN where not requested */
static void check_diagnostic_requests(void)
{
    CHECK(aim_mc_state_set_diagnostics(NULL, 0) == AIM_ERR_ARG, "no state: AIM_ERR_ARG");
    const char *no_small[2] = {"neo_h2_ll.wfx", "neo_h2_x2c.wfx"};
    for (int k = 0; k < 2; ++k) {
        aim_mc_state *mc = load_state(no_small[k]);
        if (!mc) continue;
        CHECK(aim_mc_state_set_diagnostics(mc, AIM_MC_DIAG_SMALL_COMPONENT_FLUX) == AIM_ERR_UNSUPPORTED,
              "%s has no small component: the flux is refused, not reported as zero", no_small[k]);
        CHECK(aim_mc_state_set_diagnostics(mc, 0u) == AIM_OK, "%s: clearing the request is always allowed", no_small[k]);
        aim_mc_state_destroy(mc);
    }
    char path[1024];
    fixture_path(path, sizeof(path), "neo_h2_4c.wfx");
    int32_t rc = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_project_state(path, &rc);
    aim_mc_state *mc = aim_mc_state_create("lab_pinned", AIM_MC_NORM_PARTICLE_COUNTING, &rc);
    if (!d || !mc) {
        if (d) aim_wfx_4c_density_destroy(d);
        if (mc) aim_mc_state_destroy(mc);
        CHECK(0, "create the state of the request test");
        return;
    }
    CHECK(aim_mc_state_set_diagnostics(mc, AIM_MC_DIAG_SMALL_COMPONENT_FLUX) == AIM_ERR_UNSUPPORTED,
          "no electron slot yet: nothing to request the flux of");
    CHECK(aim_mc_state_attach_electrons_4c(mc, d) == AIM_OK, "attach the four-component electrons");
    CHECK(aim_mc_state_set_diagnostics(mc, 0x80000000u) == AIM_ERR_ARG, "an unknown diagnostic is refused");
    CHECK(aim_mc_state_set_diagnostics(mc, AIM_MC_DIAG_SMALL_COMPONENT_FLUX) == AIM_OK, "request the flux");
    /* attaching an electron source clears the request: it was made for the previous source */
    CHECK(aim_mc_state_attach_electrons_4c(mc, d) == AIM_OK, "attach again");
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    run r;
    if (ctx && integrate(ctx, mc, &r)) {
        CHECK(r.rep.diagnostics == 0u && isnan(r.rep.sum_small_component_N) && isnan(r.rep.sum_small_component_boundary_flux) &&
                  isnan(r.rep.sum_total_field_boundary_flux),
              "the request was cleared with the electron slot: no diagnostic in the report");
        for (int32_t b = 0; b < r.rep.n_basins; ++b)
            CHECK(isnan(r.basins[b].small_component_N) && isnan(r.basins[b].small_component_boundary_flux) &&
                      isnan(r.basins[b].total_field_boundary_flux),
                  "basin %d: NaN where the diagnostic was not requested", (int)b);
    }
    if (ctx) aim_ctx_destroy(ctx);
    aim_mc_state_destroy(mc);
    aim_wfx_4c_density_destroy(d);
}

/* the net flux of rho_S through the boundary of each basin, at three speeds of light */
static void check_small_component_flux(aim_ctx *ctx)
{
    /* the small-component populations that the DIRAC-NEO export prints for the same states (test aim_neo_aim_export, five
     * figures), computed there from the exported primitives and their analytic overlaps without the AIM evaluators: they check
     * the AIM evaluator and its quadrature, not the export; the tolerance is half a unit of the last figure */
    static const struct {
        const char *file;
        const char *name;
        double dirac_population;
        double tolerance;
    } cases[3] = {{"neo_h2_4c.wfx", "c = 137.036", 3.2105e-5, 6e-10},
                  {"neo_h2_4c_c16.wfx", "c = 16", 2.3482e-3, 6e-8},
                  {"neo_h2_4c_c8.wfx", "c = 8", 9.3100e-3, 6e-7}};
    double flux[3] = {NAN, NAN, NAN}, pop[3] = {NAN, NAN, NAN};
    for (int k = 0; k < 3; ++k) {
        aim_mc_state *mc = load_state(cases[k].file);
        if (!mc) continue;
        CHECK(aim_mc_state_set_diagnostics(mc, AIM_MC_DIAG_SMALL_COMPONENT_FLUX) == AIM_OK, "%s: request the flux", cases[k].name);
        run r;
        if (!integrate(ctx, mc, &r)) {
            aim_mc_state_destroy(mc);
            continue;
        }
        const aim_mc_basin_result *a = basin_of_atom(&r, 0), *b = basin_of_atom(&r, 1);
        CHECK(a && b && r.rep.n_basins == 2, "%s: the two basins", cases[k].name);
        CHECK(r.rep.diagnostics == AIM_MC_DIAG_SMALL_COMPONENT_FLUX, "%s: the report says which diagnostic it holds", cases[k].name);
        if (a && b) {
            const double fa = a->small_component_boundary_flux, fb = b->small_component_boundary_flux;
            pop[k] = r.rep.sum_small_component_N;
            flux[k] = fa;
            /* the populations of the small components: the number that DIRAC computed */
            CHECK(fabs(pop[k] - cases[k].dirac_population) < cases[k].tolerance,
                  "%s: small-component population %.9e against DIRAC's %.5e", cases[k].name, pop[k], cases[k].dirac_population);
            CHECK(fabs(a->small_component_N + b->small_component_N - pop[k]) < 1e-18, "%s: the report sums the basins", cases[k].name);
            CHECK(a->small_component_N > 0.0 && b->small_component_N > 0.0, "%s: both basins hold some", cases[k].name);
            /* the selector is psi^dagger psi: the populations add up to the electron number, which the scalar density
             * psibar psi = rho_L - rho_S would miss by 2 N_S */
            const double miss = fabs(r.rep.sum_N_species[0] - 2.0);
            CHECK(miss < 1e-5 && 2.0 * pop[k] > 5e-5, "%s: sum of the electron populations %.9f (psibar psi would miss %.3e)", cases[k].name,
                  r.rep.sum_N_species[0], 2.0 * pop[k]);
            /* a closed surface: the two basins of H2 share one interface, so the fluxes are opposite, and each is the flux
             * through that surface (normal from the basin outward); the sum is the quadrature error of the total */
            CHECK(fabs(fa + fb) < 1e-4 * fmax(fabs(fa), fabs(fb)), "%s: the fluxes of the two basins cancel (%.6e, %.6e)", cases[k].name, fa, fb);
            CHECK(fabs(fa) > 1e3 * fabs(fa + fb) && fabs(fa) > 1e-8, "%s: the flux %.6e is above its quadrature error %.2e", cases[k].name, fa,
                  fabs(fa + fb));
            CHECK(r.rep.sum_small_component_boundary_flux == fa + fb, "%s: the report sums the basins", cases[k].name);
            /* the control: the zero-flux defect of the whole field and the quadrature floor of its Laplacian integral, about
             * 1e-7 per basin for two electrons and independent of c (it is the floor of the electron density, not of rho_S) */
            CHECK(fabs(a->total_field_boundary_flux) < 5e-7 && fabs(b->total_field_boundary_flux) < 5e-7,
                  "%s: flux of the whole field through the basin boundaries %.3e, %.3e", cases[k].name, a->total_field_boundary_flux,
                  b->total_field_boundary_flux);
            printf("%-12s N_S %.9e (DIRAC %.5e)  flux %+.6e %+.6e  sum %+.2e  whole-field %+.2e %+.2e\n", cases[k].name, pop[k],
                   cases[k].dirac_population, fa, fb, fa + fb, a->total_field_boundary_flux, b->total_field_boundary_flux);
        }
        aim_mc_state_destroy(mc);
    }
    /* rho_S = O(c^-2): the population and the flux follow each other, and both follow c^-2 */
    const double n_16_137 = pop[1] / pop[0], n_8_16 = pop[2] / pop[1];
    const double f_16_137 = flux[1] / flux[0], f_8_16 = flux[2] / flux[1];
    printf("c^-2 scaling: N_S %.3f, %.3f; flux %.3f, %.3f (c^2 ratios %.3f, %.3f)\n", n_16_137, n_8_16, f_16_137, f_8_16,
           pow(AIM_ALPHA_INV / 16.0, 2.0), 4.0);
    CHECK(n_16_137 > 60.0 && n_16_137 < 90.0 && n_8_16 > 3.5 && n_8_16 < 4.5, "the small-component population scales as c^-2");
    CHECK(fabs(f_16_137 / n_16_137 - 1.0) < 0.01 && fabs(f_8_16 / n_8_16 - 1.0) < 0.01,
          "the flux scales as the population does (%.4f, %.4f)", f_16_137 / n_16_137, f_8_16 / n_8_16);
}

/* Polyatomic DIRAC-NEO states: water (10 e, 3 atoms O1/H2/H3, quantum H2) and HCN (14 e, 3 atoms H1/C2/N3, quantum H1)
 * across Levy-Leblond, X2C, and 4C-DC. */
static void check_polyatomic_neo(aim_ctx *ctx)
{
    static const struct {
        const char *name;
        const char *f_ll;
        const char *f_x2c;
        const char *f_4c;
        double n_elec;
        int32_t q_atom;
        double e_ll;
        double e_4c;
        double probe[3];
    } mols[2] = {
        {"water", "neo_water_ll.wfx", "neo_water_x2c.wfx", "neo_water_4c.wfx", 10.0, 1,
         -74.841249640271, -74.883547591750, {0.4, 0.3, 0.2}},
        {"HCN", "neo_hcn_ll.wfx", "neo_hcn_x2c.wfx", "neo_hcn_4c.wfx", 14.0, 0,
         -91.585421527753, -91.621528128241, {0.2, 0.1, -0.5}}
    };
    for (int m = 0; m < 2; ++m) {
        const char *files[3] = {mols[m].f_ll, mols[m].f_x2c, mols[m].f_4c};
        const int32_t fields[3] = {AIM_MC_ELECTRON_FIELD_RHO, AIM_MC_ELECTRON_FIELD_2C_PICTURE, AIM_MC_ELECTRON_FIELD_J0};
        const char *labels[3] = {"gamma_mc", "gamma_mc_2c_picture", "gamma_mc_rel"};
        for (int k = 0; k < 3; ++k) {
            aim_mc_state *mc = load_state(files[k]);
            if (!mc) continue;
            aim_mc_state_info info;
            CHECK(aim_mc_state_get_info(mc, &info) == AIM_OK, "%s: get_info", files[k]);
            CHECK(info.electron_field == fields[k] && strcmp(info.field_label, labels[k]) == 0 &&
                      info.selector_tier == (fields[k] == AIM_MC_ELECTRON_FIELD_RHO ? AIM_TIER_GREEN
                                             : fields[k] == AIM_MC_ELECTRON_FIELD_J0 ? AIM_TIER_YELLOW : AIM_TIER_RED) &&
                      strcmp(info.coordinate_frame, "lab_pinned") == 0 &&
                      info.n_quantum_species == 1 && fabs(info.n_electrons - mols[m].n_elec) < 1e-12,
                  "%s: metadata/field label '%s'", files[k], info.field_label);
            aim_mc_species_info el, sp;
            CHECK(aim_mc_state_get_species_info(mc, 0, &el) == AIM_OK && fabs(el.tr_rdm1 - mols[m].n_elec) < 1e-10,
                  "%s: electron tr_rdm1 %.12f (expected %.1f)", files[k], el.tr_rdm1, mols[m].n_elec);
            CHECK(aim_mc_state_get_species_info(mc, 1, &sp) == AIM_OK && strcmp(sp.symbol, "H") == 0 &&
                      fabs(sp.mass_me - AIM_M_PROTON_AU) < 1e-8 && sp.charge == 1.0 && fabs(sp.tr_rdm1 - 1.0) < 1e-12,
                  "%s: quantum proton species metadata", files[k]);
            if (k < 2) {
                CHECK(aim_mc_state_set_diagnostics(mc, AIM_MC_DIAG_SMALL_COMPONENT_FLUX) == AIM_ERR_UNSUPPORTED,
                      "%s: small-component flux refused without small components", files[k]);
            } else {
                double g = 0.0, rho[2] = {0.0, 0.0};
                CHECK(aim_mc_state_eval_point(mc, mols[m].probe, &g, NULL, NULL, rho, NULL, NULL) == AIM_OK,
                      "%s: eval Gamma_MC^rel", files[k]);
                const double expect = rho[0] + rho[1] / AIM_M_PROTON_AU;
                CHECK(fabs(g - expect) <= 1e-13 * fmax(1.0, g) && rho[0] > 0.0 && rho[1] >= 0.0,
                      "%s: Gamma_MC^rel = J_e^0 + rho_p / M_p (%.15g vs %.15g)", files[k], g, expect);
                CHECK(aim_mc_state_set_diagnostics(mc, AIM_MC_DIAG_SMALL_COMPONENT_FLUX) == AIM_OK,
                      "%s: request small-component flux", files[k]);
            }
            if (k == 0 || k == 2) {
                run r;
                if (integrate(ctx, mc, &r)) {
                    CHECK(r.rep.n_basins == 3 && r.rep.n_unconverged_basins == 0,
                          "%s: three converged basins (%d, %d unconverged)", files[k],
                          (int)r.rep.n_basins, (int)r.rep.n_unconverged_basins);
                    CHECK(fabs(r.rep.sum_N_species[0] - mols[m].n_elec) < 2e-4 &&
                              fabs(r.rep.sum_N_species[1] - 1.0) < 2e-4,
                          "%s: population closure e=%.9f p=%.9f", files[k],
                          r.rep.sum_N_species[0], r.rep.sum_N_species[1]);
                    const aim_mc_basin_result *qb = basin_of_atom(&r, mols[m].q_atom);
                    const double q_min = (m == 0) ? 0.95 : 0.98;
                    CHECK(qb && qb->species[1].N_s > q_min,
                          "%s: quantum H localized in atom %d (N_p=%.6f, min %.2f)", files[k],
                          (int)mols[m].q_atom, qb ? qb->species[1].N_s : -1.0, q_min);
                    if (m == 0) {
                        const aim_mc_basin_result *ob = basin_of_atom(&r, 0);
                        CHECK(ob && ob->species[1].N_s > 0.02 && ob->species[1].N_s < 0.05,
                              "%s: oxygen captures polar O-H proton tail (N_p(O)=%.6f)", files[k],
                              ob ? ob->species[1].N_s : -1.0);
                    }
                    if (k == 2) {
                        double max_flux = 0.0;
                        for (int32_t b = 0; b < r.rep.n_basins; ++b)
                            max_flux = fmax(max_flux, fabs(r.basins[b].small_component_boundary_flux));
                        CHECK(r.rep.sum_small_component_N > 0.0 &&
                                  fabs(r.rep.sum_small_component_boundary_flux) < fmax(5e-6, 5e-3 * max_flux),
                              "%s: small-component N=%.6e flux sum=%+.3e (max|flux|=%.3e)", files[k],
                              r.rep.sum_small_component_N, r.rep.sum_small_component_boundary_flux, max_flux);
                        printf("%-18s basins=%d N_e=%.9f N_p=%.9f N_S=%.6e flux_sum=%+.2e\n", files[k],
                               (int)r.rep.n_basins, r.rep.sum_N_species[0], r.rep.sum_N_species[1],
                               r.rep.sum_small_component_N, r.rep.sum_small_component_boundary_flux);
                    } else {
                        printf("%-18s basins=%d N_e=%.9f N_p=%.9f\n", files[k],
                               (int)r.rep.n_basins, r.rep.sum_N_species[0], r.rep.sum_N_species[1]);
                    }
                }
                aim_mc_bie_options bopt;
                aim_mc_bie_options_default(&bopt);
                bopt.references_only = 1;
                bopt.has_host_energy = 1;
                bopt.host_energy_ha = (k == 0) ? mols[m].e_ll : mols[m].e_4c;
                if (k == 2) bopt.operator_declaration = AIM_4C_BIE_COULOMB;
                aim_mc_bie_basin bb[8];
                aim_mc_bie_report brep;
                const int32_t brc = aim_mc_integrate_bie(ctx, mc, &bopt, 8, bb, &brep);
                CHECK(brc == AIM_OK && isfinite(brep.host_residual_ref) && fabs(brep.host_residual_ref) < 1e-6,
                      "%s: BIE references reproduce DIRAC E(total) (rc=%d, code='%s', diff=%+.3e)",
                      files[k], (int)brc, brep.refusal_code, brep.host_residual_ref);
            }
            aim_mc_state_destroy(mc);
        }
    }
}

int main(void)
{
    check_registry();
    check_loader();
    check_borrowed_attach();
    check_small_density();
    check_diagnostic_requests();

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "create the context");
    if (!ctx) return 1;

    aim_mc_state *s_ll = load_state("neo_h2_ll.wfx"), *s_4c = load_state("neo_h2_4c.wfx");
    aim_mc_state *s_c16 = load_state("neo_h2_4c_c16.wfx"), *s_c8 = load_state("neo_h2_4c_c8.wfx");

    /* 2. the field point by point: J_e^0 + (m_e/m_p) rho_p, and the species densities it is made of */
    if (s_4c) {
        for (int k = 0; k < 6; ++k) {
            double g = 0.0, grad[3], hess[9], rho[2] = {0.0, 0.0};
            CHECK(aim_mc_state_eval_point(s_4c, probes[k], &g, grad, hess, rho, NULL, NULL) == AIM_OK,
                  "evaluate Gamma_MC^rel at probe %d", k);
            const double expect = rho[0] + rho[1] / AIM_M_PROTON_AU;
            CHECK(fabs(g - expect) <= 1e-13 * fmax(1.0, g), "probe %d: Gamma_MC^rel = J_e^0 + rho_p / M_p (%.15g vs %.15g)", k,
                  g, expect);
            CHECK(rho[0] > 0.0 && rho[1] >= 0.0, "probe %d: nonnegative number densities", k);
        }
    }

    /* 3. and 4. the sum rules and the nonrelativistic limit, state by state */
    run r_ll, r_4c, r_c16, r_c8;
    (void)integrate(ctx, s_ll, &r_ll);
    (void)integrate(ctx, s_4c, &r_4c);
    (void)integrate(ctx, s_c16, &r_c16);
    (void)integrate(ctx, s_c8, &r_c8);
    run *runs[4] = {&r_ll, &r_4c, &r_c16, &r_c8};
    const char *names[4] = {"Levy-Leblond", "c = 137.036", "c = 16", "c = 8"};
    for (int k = 0; k < 4; ++k) {
        const run *r = runs[k];
        if (!r->mc || r->rc != AIM_OK) continue;
        CHECK(r->rep.n_basins == 2 && r->rep.n_unconverged_basins == 0, "%s: two converged basins (%d, %d unconverged)", names[k],
              (int)r->rep.n_basins, (int)r->rep.n_unconverged_basins);
        CHECK(r->rep.n_species == 2, "%s: two species", names[k]);
        for (int s = 0; s < 2; ++s) {
            printf("%-14s species %d: sum over the basins %.9f, particle number %.9f, residual %+.2e\n", names[k], s,
                   r->rep.sum_N_species[s], r->rep.ref_N_species[s], r->rep.sum_N_species[s] - r->rep.ref_N_species[s]);
            CHECK(fabs(r->rep.sum_N_species[s] - r->rep.ref_N_species[s]) < 1e-5,
                  "%s: sum over the basins of N of species %d is its particle number", names[k], s);
        }
        CHECK(fabs(r->rep.closure_residual_Gamma_N) < 1e-5, "%s: the mass-weighted closure holds", names[k]);
        CHECK(strcmp(r->rep.field_label, k == 0 ? "gamma_mc" : "gamma_mc_rel") == 0 &&
                  r->rep.electron_field == (k == 0 ? AIM_MC_ELECTRON_FIELD_RHO : AIM_MC_ELECTRON_FIELD_J0) &&
                  r->rep.selector_tier == (k == 0 ? AIM_TIER_GREEN : AIM_TIER_YELLOW),
              "%s: the report names its field (%s) and its tier (%d)", names[k], r->rep.field_label, (int)r->rep.selector_tier);
        /* no diagnostic was requested: NaN, never a zero that would pass for a measurement */
        CHECK(r->rep.diagnostics == 0u && isnan(r->rep.sum_small_component_N) && isnan(r->rep.sum_small_component_boundary_flux) &&
                  isnan(r->rep.sum_total_field_boundary_flux),
              "%s: no diagnostic in the report", names[k]);
        for (int32_t b = 0; b < r->rep.n_basins; ++b)
            CHECK(isnan(r->basins[b].small_component_N) && isnan(r->basins[b].small_component_boundary_flux) &&
                      isnan(r->basins[b].total_field_boundary_flux),
                  "%s: basin %d holds NaN for the diagnostics that were not requested", names[k], (int)b);
        /* the proton sits in the basin of its own centre: the basin of the classical nucleus holds a tail only */
        const aim_mc_basin_result *own = basin_of_atom(r, 1), *other = basin_of_atom(r, 0);
        CHECK(own && other && own->species[1].N_s > 0.99 && other->species[1].N_s < 5e-3 && other->species[1].N_s > 0.0,
              "%s: the proton belongs to the basin of its centre, with a small tail in the other", names[k]);
    }
    const double gap_137 = electron_population_gap(&r_4c, &r_ll), gap_16 = electron_population_gap(&r_c16, &r_ll),
                 gap_8 = electron_population_gap(&r_c8, &r_ll);
    const double fgap_137 = s_4c && s_ll ? field_gap(s_4c, s_ll) : NAN, fgap_16 = s_c16 && s_ll ? field_gap(s_c16, s_ll) : NAN,
                 fgap_8 = s_c8 && s_ll ? field_gap(s_c8, s_ll) : NAN;
    printf("electron populations against Levy-Leblond: %.3e (c=137.036) %.3e (c=16) %.3e (c=8)\n", gap_137, gap_16, gap_8);
    printf("field against Levy-Leblond, relative:      %.3e (c=137.036) %.3e (c=16) %.3e (c=8)\n", fgap_137, fgap_16, fgap_8);
    CHECK(gap_8 > gap_16 && gap_16 > gap_137, "the electron populations approach those of Gamma_MC as c grows");
    CHECK(gap_8 / gap_16 > 3.0 && gap_8 / gap_16 < 5.5, "the population difference scales as c^-2 (c = 8 over c = 16: %.3f)",
          gap_8 / gap_16);
    CHECK(gap_16 / gap_137 > 40.0 && gap_16 / gap_137 < 130.0,
          "the population difference scales as c^-2 (c = 16 over c = 137.036: %.3f against %.3f)", gap_16 / gap_137,
          pow(AIM_ALPHA_INV / 16.0, 2.0));
    CHECK(gap_137 < 1e-5, "at the physical c the electron populations are those of Gamma_MC to 1e-5");
    CHECK(fgap_8 > fgap_16 && fgap_16 > fgap_137, "the field approaches Gamma_MC as c grows");
    CHECK(fgap_8 / fgap_16 > 3.0 && fgap_8 / fgap_16 < 5.5, "the field difference scales as c^-2 (c = 8 over c = 16: %.3f)",
          fgap_8 / fgap_16);
    CHECK(fgap_16 / fgap_137 > 40.0 && fgap_16 / fgap_137 < 110.0,
          "the field difference scales as c^-2 (c = 16 over c = 137.036: %.3f against %.3f)", fgap_16 / fgap_137,
          pow(AIM_ALPHA_INV / 16.0, 2.0));
    CHECK(fgap_137 < 1e-4, "at the physical c the field is Gamma_MC to 1e-4");

    /* 5. the protons removed: the partition of J_e^0 that AIM computes for the four-component state alone */
    {
        aim_mc_state *only = load_state("neo_h2_4c.wfx");
        char path[1024];
        fixture_path(path, sizeof(path), "neo_h2_4c.wfx");
        int32_t rc = AIM_OK;
        aim_wfx_4c_density *d = aim_wfx_4c_density_load_project_state(path, &rc);
        run r_only;
        aim_density_source src;
        aim_basin_flow_result direct[MAX_BASINS];
        aim_density_basins_report drep;
        memset(direct, 0, sizeof(direct));
        memset(&drep, 0, sizeof(drep));
        if (only && d && aim_mc_state_remove_species(only) == AIM_OK && integrate(ctx, only, &r_only) &&
            aim_wfx_4c_density_as_source(d, &src) == AIM_OK) {
            const int32_t frc = aim_integrate_density_basins_flow_source(ctx, &src, NULL, NULL, MAX_BASINS, direct, &drep);
            CHECK(frc == AIM_OK && drep.n_basins == 2, "the existing four-component partition: rc=%d basins=%d", (int)frc,
                  (int)drep.n_basins);
            CHECK(r_only.info.n_quantum_species == 0 && strcmp(r_only.info.field_label, "gamma_mc_rel") == 0 &&
                      r_only.rep.n_species == 1 && r_only.rep.n_basins == 2,
                  "no species: the field is J_e^0 (one species), still labelled gamma_mc_rel");
            double worst = 0.0, worst_xyz = 0.0;
            for (int32_t b = 0; b < 2; ++b) {
                const aim_mc_basin_result *m = &r_only.basins[b];
                const aim_basin_flow_result *f = NULL;
                for (int32_t q = 0; q < drep.n_basins; ++q)
                    if (direct[q].atom_index == m->atom_index) f = &direct[q];
                CHECK(f != NULL, "basin of centre %d exists in both partitions", (int)m->atom_index);
                if (!f) continue;
                worst = fmax(worst, fabs(m->species[0].N_s - f->N));
                for (int k = 0; k < 3; ++k) worst_xyz = fmax(worst_xyz, fabs(m->attractor_xyz[k] - f->attractor_xyz[k]));
            }
            printf("protons removed: electron populations differ from the four-component partition by %.2e, attractors by %.2e\n",
                   worst, worst_xyz);
            /* the surfaces are the same flow of the same density; the populations agree to the quadrature of the runs (the
             * closure residual of each is 7e-8: the kinetic callback of the multicomponent route moves the adaptive
             * sampling, the density does not change) */
            CHECK(worst < 5e-7 && worst_xyz < 1e-9, "protons removed: the partition is the four-component J^0 partition");
            /* and the whole state is a different partition: the proton term moves the surface */
            const aim_mc_basin_result *w0 = basin_of_atom(&r_4c, 0), *e0 = basin_of_atom(&r_only, 0);
            CHECK(w0 && e0 && fabs(w0->species[0].N_s - e0->species[0].N_s) > 1e-8 &&
                      fabs(w0->species[0].N_s - e0->species[0].N_s) < 1e-3,
                  "the proton term changes the electron partition, slightly");
        }
        if (only) aim_mc_state_destroy(only);
        if (d) aim_wfx_4c_density_destroy(d);
    }

    /* 7. the small-component boundary flux, the boundary term of the second-order representative on the J^0 zero-flux surface */
    check_small_component_flux(ctx);

    /* 8. polyatomic DIRAC-NEO states: water and HCN across Levy-Leblond, X2C, and 4C-DC */
    check_polyatomic_neo(ctx);

    /* 6. the project of the same file */
    if (!aim_has_hdf5()) {
        aim_test_skip("the AIM-H5 route needs HDF5");
    } else if (s_4c) {
        char wfx[1024];
        fixture_path(wfx, sizeof(wfx), "neo_h2_4c.wfx");
        const char *h5 = AIM_BINARY_DIR "/test_mc_rel_neo_h2_4c.aimh5";
        (void)remove(h5);
        const int32_t crc = aim_wfx_to_h5(wfx, h5);
        CHECK(crc == AIM_OK, "convert the four-component NEO file to a project (rc=%d): %s", (int)crc, aim_last_error_detail());
        int32_t n_species = 0;
        CHECK(crc == AIM_OK && aim_h5_read_species_count(h5, &n_species) == AIM_OK && n_species == 1,
              "the project keeps the quantum species");
        int32_t lrc = AIM_OK;
        aim_mc_state *from_h5 = crc == AIM_OK ? aim_mc_state_load_file(h5, &lrc) : NULL;
        CHECK(from_h5 != NULL, "load the project as a multicomponent state (rc=%d): %s", (int)lrc, aim_last_error_detail());
        run r_h5;
        if (from_h5 && integrate(ctx, from_h5, &r_h5)) {
            CHECK(strcmp(r_h5.info.field_label, "gamma_mc_rel") == 0 && r_h5.rep.n_basins == 2, "the project has the same field");
            double worst = 0.0;
            for (int32_t atom = 0; atom < 2; ++atom) {
                const aim_mc_basin_result *a = basin_of_atom(&r_h5, atom), *b = basin_of_atom(&r_4c, atom);
                CHECK(a && b, "both partitions have the basin of centre %d", (int)atom);
                if (a && b)
                    for (int s = 0; s < 2; ++s) worst = fmax(worst, fabs(a->species[s].N_s - b->species[s].N_s));
            }
            printf("project against file: populations differ by %.2e\n", worst);
            CHECK(worst < 1e-9, "the project gives the same populations as the file");
        }
        if (from_h5) aim_mc_state_destroy(from_h5);
        (void)remove(h5);
    }

    aim_mc_state_destroy(s_ll);
    aim_mc_state_destroy(s_4c);
    aim_mc_state_destroy(s_c16);
    aim_mc_state_destroy(s_c8);
    aim_ctx_destroy(ctx);
    if (!g_fail) printf("PASS: Gamma_MC^rel from four-component NEO states (file route)\n");
    return aim_test_status(g_fail);
}
