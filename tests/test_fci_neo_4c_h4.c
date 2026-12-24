/*
 * test_fci_neo_4c_h4.c - the Gamma_MC^rel corner of H4^3+ with a four-component electron slot: the flux of the small-component density
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * One electron and four distinguishable quantum protons on the vertices of a tetrahedron of edge 3.2 bohr (cc-pVDZ electrons, the
 * prot-sp-iso set of every proton, c = 137.036, point nuclei), solved as positive-energy Dirac particles by the matrix-free
 * Dirac-Coulomb-Gaunt route of aim_run_fci (CONVENTIONS.md Section 4.15). The electron slot of its multicomponent state is the
 * four-component density of the electron one-matrix (CONVENTIONS.md Section 3, the entry on the relativistic NEO-FCI state), so the
 * flux of the small-component density through the zero-flux basins of Gamma_MC^rel, small_component_boundary_flux, is computed at the
 * default population tolerance. Cases (argument):
 *   td      no field: the four basins are the images of one another under Td, every interface is a mirror plane on which d_n rho_S
 *           vanishes, so each flux is the quadrature noise, and the populations of the basins are equal
 *   field   0.01 au along (111): C3v, the vertex on the axis has its own basin and the other three are equivalent; the fluxes are not
 *           zero, those of the three equivalent basins are equal, and their sum over the four basins is the quadrature error
 *   breit   H2+ with two Dirac protons and the Breit retardation (Dirac-Coulomb-Breit): the electron slot is the four-component density too (the
 *           label of the state is 4C-DCB), the flux can be requested, and the basin interaction energies, which locate the Gaunt interaction but not its
 *           retardation, are refused by name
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

static void tetrahedron(double xyz[12], double edge)
{
    const double s = edge / (2.0 * sqrt(2.0));
    const double v[4][3] = {{s, s, s}, {s, -s, -s}, {-s, s, -s}, {-s, -s, s}};
    memcpy(xyz, v, sizeof(v));
}

static int32_t solve(aim_ctx *ctx, const double field[3], aim_fci_result *res)
{
    const double z[4] = {1, 1, 1, 1}, m[4] = {AIM_M_PROTON_AU, AIM_M_PROTON_AU, AIM_M_PROTON_AU, AIM_M_PROTON_AU};
    double xyz[12];
    tetrahedron(xyz, 3.2);
    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = "cc-pvdz";
    cfg.neo_basis_name = "prot-sp-iso";
    cfg.net_charge = 3;
    cfg.multiplicity = 2;
    cfg.n_roots = 1;
    cfg.clamped_bo = 1;
    cfg.enable_neo_fci = 1;
    cfg.neo_solver = 0;
    cfg.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_GAUNT;
    cfg.c_au = AIM_C_AU;
    cfg.finite_nucleus = 0;
    if (field) memcpy(cfg.e_field_au, field, sizeof(cfg.e_field_au));
    memset(res, 0, sizeof(*res));
    return aim_run_fci(ctx, 4, z, m, xyz, &cfg, res);
}

typedef struct run {
    aim_mc_basin_result basins[MAX_BASINS];
    aim_mc_report rep;
    int32_t rc;
} run;

static int32_t nbrc_b, nbrc_r, nbrc_c;

/* the basin that holds the proton at vertex v (the centre index of its attractor) */
static const aim_mc_basin_result *basin_of_atom(const run *r, int32_t atom)
{
    for (int32_t b = 0; b < r->rep.n_basins; ++b)
        if (r->basins[b].atom_index == atom) return &r->basins[b];
    return NULL;
}

static int integrate(aim_ctx *ctx, const char *name, aim_fci_result *res, run *r)
{
    memset(r, 0, sizeof(*r));
    aim_mc_state_info info;
    CHECK(aim_mc_state_get_info(res->mc_state, &info) == AIM_OK && info.n_quantum_species == 4 && info.total_species == 5 &&
              strcmp(info.field_label, "gamma_mc_rel") == 0,
          "%s: one electron and four quantum protons, the field is gamma_mc_rel", name);
    /* the three-dimensional critical points of Gamma_MC^rel (AGENTS.md rule 9 (a)): the signature (n,b,r,c) of the slice, not of spacetime */
    {
        aim_density_source src;
        aim_cp cps[64];
        aim_cp_search_report crep;
        memset(&crep, 0, sizeof(crep));
        CHECK(aim_mc_state_as_density_source(res->mc_state, &src) == AIM_OK &&
                  aim_search_critical_points_source(ctx, &src, NULL, 64, cps, &crep) == AIM_OK,
              "%s: the critical points of the field", name);
        printf("%-8s critical points (n,b,r,c) = (%d,%d,%d,%d), Euler characteristic %d\n", name, (int)crep.counts_nbrc[0], (int)crep.counts_nbrc[1],
               (int)crep.counts_nbrc[2], (int)crep.counts_nbrc[3], (int)crep.euler);
        CHECK(crep.counts_nbrc[0] == 4 && crep.euler == 1, "%s: four nuclear attractors and Euler characteristic 1", name);
        nbrc_b = crep.counts_nbrc[1]; nbrc_r = crep.counts_nbrc[2]; nbrc_c = crep.counts_nbrc[3];
    }
    CHECK(aim_mc_state_set_diagnostics(res->mc_state, AIM_MC_DIAG_SMALL_COMPONENT_FLUX) == AIM_OK, "%s: request the flux", name);
    r->rc = aim_mc_integrate_basins(ctx, res->mc_state, NULL, NULL, MAX_BASINS, r->basins, &r->rep);
    CHECK(r->rc == AIM_OK, "%s: aim_mc_integrate_basins rc=%d", name, (int)r->rc);
    if (r->rc != AIM_OK) return 0;
    CHECK(r->rep.n_basins == 4 && r->rep.n_unconverged_basins == 0 && r->rep.diagnostics == AIM_MC_DIAG_SMALL_COMPONENT_FLUX,
          "%s: four converged basins and the flux (%d, %d)", name, (int)r->rep.n_basins, (int)r->rep.n_unconverged_basins);
    for (int s = 0; s < 5; ++s)
        CHECK(fabs(r->rep.sum_N_species[s] - 1.0) < 5e-5, "%s: species %d, %.9f particles in the basins", name, s, r->rep.sum_N_species[s]);
    /* the independent decompositions of the one-matrix: the small-component population and the Dirac kinetic energy of the FCI */
    const double n_small = r->rep.sum_small_component_N;
    CHECK(fabs(n_small - res->small_comp_elec) <= 2e-5 * res->small_comp_elec, "%s: small-component population %.9e against the FCI's %.9e", name, n_small,
          res->small_comp_elec);
    double kinetic = 0.0;
    for (int32_t b = 0; b < r->rep.n_basins; ++b) kinetic += r->basins[b].species[0].G_s;
    CHECK(fabs(kinetic - res->electronic_kinetic_ha) <= 2e-5 * res->electronic_kinetic_ha, "%s: Dirac kinetic energy of the electron %.8f against the FCI's %.8f", name,
          kinetic, res->electronic_kinetic_ha);
    printf("%-8s E0 %.10f  N_S %.9e (FCI %.9e)  T_D %.8f (FCI %.8f)\n", name, res->energies_ha[0], n_small, res->small_comp_elec, kinetic,
           res->electronic_kinetic_ha);
    for (int32_t b = 0; b < r->rep.n_basins; ++b)
        printf("  basin atom %d  N_e %.9f  N_S %.9e  flux %+.6e\n", (int)r->basins[b].atom_index, r->basins[b].species[0].N_s,
               r->basins[b].small_component_N, r->basins[b].small_component_boundary_flux);
    printf("  sum of the fluxes %+.3e\n", r->rep.sum_small_component_boundary_flux);
    return 1;
}

static void case_td(aim_ctx *ctx)
{
    aim_fci_result res;
    run r;
    const int32_t rc = solve(ctx, NULL, &res);
    CHECK(rc == AIM_OK && res.mc_state && res.n_quantum_nuclei == 4, "H4^3+ Dirac-Coulomb-Gaunt NEO-FCI (rc=%d)", (int)rc);
    if (rc != AIM_OK) return;
    if (integrate(ctx, "Td", &res, &r)) {
        CHECK(nbrc_b == 6 && nbrc_r == 4 && nbrc_c == 1, "Td: 6 bond, 4 ring and 1 cage critical points (%d, %d, %d)", (int)nbrc_b, (int)nbrc_r, (int)nbrc_c);
        double scale = 0.0;
        for (int32_t b = 0; b < 4; ++b) {
            const aim_mc_basin_result *x = basin_of_atom(&r, b), *x0 = basin_of_atom(&r, 0);
            CHECK(x != NULL && x0 != NULL, "Td: the basin of vertex %d", (int)b);
            if (!x || !x0) continue;
            CHECK(fabs(x->species[0].N_s - 0.25) < 2e-5, "Td: a quarter of the electron in the basin of vertex %d (%.9f)", (int)b, x->species[0].N_s);
            CHECK(fabs(x->species[0].N_s - x0->species[0].N_s) < 5e-8, "Td: the basins hold the same electron population (%.9f, %.9f)", x->species[0].N_s,
                  x0->species[0].N_s);
            CHECK(fabs(x->small_component_N - x0->small_component_N) < 1e-11, "Td: the basins hold the same small-component population (%.9e, %.9e)", x->small_component_N,
                  x0->small_component_N);
            scale = fmax(scale, fabs(x->small_component_boundary_flux));
        }
        /* every interface is a mirror plane: d_n rho_S = 0 on it, what remains is the quadrature noise (2.7e-11, against 7.7e-9 and
         * 2.3e-8 once a field breaks the symmetry) */
        CHECK(scale < 1e-10, "Td: the flux through the mirror planes vanishes by symmetry (largest %.3e)", scale);
    }
    aim_fci_result_free(&res);
}

static void case_field(aim_ctx *ctx)
{
    aim_fci_result res;
    run r;
    const double f[3] = {0.01 / sqrt(3.0), 0.01 / sqrt(3.0), 0.01 / sqrt(3.0)};
    const int32_t rc = solve(ctx, f, &res);
    CHECK(rc == AIM_OK && res.mc_state && res.n_quantum_nuclei == 4, "H4^3+ in a field along (111) (rc=%d)", (int)rc);
    if (rc != AIM_OK) return;
    if (integrate(ctx, "field", &res, &r)) {
        CHECK(nbrc_b == 4 && nbrc_r == 1 && nbrc_c == 0, "field: 4 bond, 1 ring and no cage critical points (%d, %d, %d)", (int)nbrc_b, (int)nbrc_r, (int)nbrc_c);
        const aim_mc_basin_result *a = basin_of_atom(&r, 0), *b1 = basin_of_atom(&r, 1), *b2 = basin_of_atom(&r, 2), *b3 = basin_of_atom(&r, 3);
        CHECK(a && b1 && b2 && b3, "field: four basins");
        if (a && b1 && b2 && b3) {
            const double f0 = a->small_component_boundary_flux, f1 = b1->small_component_boundary_flux, f2 = b2->small_component_boundary_flux,
                         f3 = b3->small_component_boundary_flux;
            /* the vertex on the axis loses electron density to the other three (the electron is pushed against the field), which are equivalent */
            CHECK(a->species[0].N_s > 0.20 && a->species[0].N_s < 0.21 && fabs(b1->species[0].N_s - b2->species[0].N_s) < 1e-7 &&
                      fabs(b1->species[0].N_s - b3->species[0].N_s) < 1e-7,
                  "field: populations %.9f on the axis, %.9f %.9f %.9f", a->species[0].N_s, b1->species[0].N_s, b2->species[0].N_s, b3->species[0].N_s);
            CHECK(fabs(f1 - f2) < 1e-4 * fabs(f1) && fabs(f1 - f3) < 1e-4 * fabs(f1), "field: the three equivalent basins have the same flux (%.6e, %.6e, %.6e)", f1, f2, f3);
            CHECK(f0 < -2.1e-8 && f0 > -2.6e-8 && f1 > 6.8e-9 && f1 < 8.6e-9, "field: the fluxes %.6e on the axis and %.6e on the others are outside their ranges", f0, f1);
            CHECK(fabs(r.rep.sum_small_component_boundary_flux) < 3e-2 * fabs(f0), "field: the fluxes cancel over the closed surfaces (%.3e against %.3e)",
                  r.rep.sum_small_component_boundary_flux, f0);
            CHECK(fabs(f0) > 1e-8, "field: the flux on the axis %.3e is above the noise of the Td state (2.7e-11)", f0);
        }
    }
    aim_fci_result_free(&res);
}

static void case_breit(aim_ctx *ctx)
{
    const double z[2] = {1.0, 1.0}, m[2] = {AIM_M_PROTON_AU, AIM_M_PROTON_AU}, xyz[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = "sto-3g";
    cfg.neo_basis_name = "nakai-3-s";
    cfg.net_charge = 1;
    cfg.multiplicity = 2;
    cfg.n_roots = 1;
    cfg.clamped_bo = 1;
    cfg.enable_neo_fci = 1;
    cfg.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_BREIT;
    cfg.c_au = AIM_C_AU;
    cfg.finite_nucleus = 0;
    aim_fci_result res;
    memset(&res, 0, sizeof(res));
    const int32_t rc = aim_run_fci(ctx, 2, z, m, xyz, &cfg, &res);
    CHECK(rc == AIM_OK && res.mc_state, "H2+ Dirac-Coulomb-Breit NEO-FCI (rc=%d)", (int)rc);
    if (rc == AIM_OK) {
        aim_mc_state_info info;
        CHECK(aim_mc_state_get_info(res.mc_state, &info) == AIM_OK && info.total_species == 3 && strcmp(info.field_label, "gamma_mc_rel") == 0,
              "one electron and two quantum protons, the field is gamma_mc_rel");
        CHECK(aim_mc_state_set_diagnostics(res.mc_state, AIM_MC_DIAG_SMALL_COMPONENT_FLUX) == AIM_OK, "the flux of the small-component density can be requested");
        aim_mc_bie_basin basins[AIM_MC_BIE_MAX_BASINS];
        aim_mc_bie_report rep;
        memset(&rep, 0, sizeof(rep));
        aim_mc_bie_options opt;
        aim_mc_bie_options_default(&opt);
        const int32_t brc = aim_mc_integrate_bie(ctx, res.mc_state, &opt, AIM_MC_BIE_MAX_BASINS, basins, &rep);
        CHECK(brc == AIM_ERR_UNSUPPORTED && strcmp(rep.refusal_code, "mc_bie_refused_breit_retardation") == 0 && rep.n_basins == 0,
              "the basin interaction energies are refused by name (rc=%d, %s)", (int)brc, rep.refusal_code);
        printf("Breit: %s: %s\n", rep.refusal_code, rep.refusal_reason);
    }
    aim_fci_result_free(&res);
}

int main(int argc, char **argv)
{
    const char *which = argc > 1 ? argv[1] : "td";
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "create the context");
    if (!ctx) return aim_test_status(1);
    if (strcmp(which, "td") == 0) case_td(ctx);
    else if (strcmp(which, "field") == 0) case_field(ctx);
    else if (strcmp(which, "breit") == 0) case_breit(ctx);
    else {
        fprintf(stderr, "unknown case %s\n", which);
        g_fail = 1;
    }
    aim_ctx_destroy(ctx);
    return aim_test_status(g_fail);
}
