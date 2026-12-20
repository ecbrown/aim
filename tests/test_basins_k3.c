/*
 * test_basins_k3.c - the bookkeeping of basins and nuclei that CONVENTIONS.md K3 asks for.
 *
 *   1. A nucleus with no maximum of its own lies inside the basin of the attractor that the steepest ascent from it
 *      reaches, which is then a multi-nuclear basin, named. Its row keeps the nucleus and carries no population, no
 *      charge and no energy; its charge and its nuclear repulsion are the basin's, so that no empty basin carries
 *      energy and the sum over the basins still equals the energy of the molecule (blocker B26).
 *   2. The host of a nucleus survives the round trips through the WFX and JSON containers.
 *   3. A nucleus on the zero-flux surface between two basins is held by neither: it is reported, not assigned, keeps its
 *      own nuclear terms, and the run is a warning.
 *   4. The refinement of selected basins (aim refine --basins) follows the same bookkeeping: a nucleus that owns no
 *      attractor has no basin to integrate, its host is integrated with it and carries its charge, and no empty row
 *      carries energy.
 *   5. A centre of nonzero charge that owns no attractor is held by the basin that contains it whatever the sign of its
 *      charge: the point charges of an embedding (O.PC -0.6, H.PC +0.3) are not basins, and no empty row carries energy.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "basins_k3_fixtures.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32)
#  include <process.h>
#  define AIM_TEST_PID() ((int)_getpid())
#else
#  include <unistd.h>
#  define AIM_TEST_PID() ((int)getpid())
#endif

static int g_failures = 0;
#define CHECK(cond, msg) \
    do { if (!(cond)) { fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg)); ++g_failures; } } while (0)

static void scratch(char *out, size_t cap, const char *name)
{
    (void)snprintf(out, cap, "%s/k3_%d_%s", AIM_BINARY_DIR, AIM_TEST_PID(), name);
}

static int multinuclear_basin(aim_ctx *ctx)
{
    char wfx[1024], h5[1024], wfx2[1024], h5b[1024], js[1024], h5c[1024];
    scratch(wfx, sizeof(wfx), "shoulder.wfx");
    scratch(h5, sizeof(h5), "shoulder.aimh5");
    scratch(wfx2, sizeof(wfx2), "shoulder_back.wfx");
    scratch(h5b, sizeof(h5b), "shoulder_back.aimh5");
    scratch(js, sizeof(js), "shoulder.json");
    scratch(h5c, sizeof(h5c), "shoulder_json.aimh5");
    (void)remove(h5); (void)remove(h5b); (void)remove(h5c);
    CHECK(k3_write_shoulder_proton(wfx) && aim_wfx_to_h5(wfx, h5) == AIM_OK, "write the shoulder-proton fixture");

    int32_t n_cps = 0, n_rows = 0;
    const int32_t rc = aim_h5_run_project(ctx, h5, AIM_H5_BIE_ON, 1, &n_cps, &n_rows);
    CHECK(rc == AIM_OK, "a nucleus held by another basin is a state to report, not a failed run");
    aim_cp cps[8];
    aim_cp_search_report rep;
    int32_t n_top = 0;
    CHECK(aim_h5_read_topology(h5, &n_top, 8, cps, &rep) == AIM_OK && rep.counts_nbrc[0] == 1 &&
          rep.counts_nbrc[1] == 0 && rep.counts_nbrc[2] == 0 && rep.counts_nbrc[3] == 0 && rep.euler == 1,
          "the density has one maximum, on He: one nucleus has no attractor of its own");
    CHECK(n_rows == 2, "one row per nucleus");

    aim_atom_result row[2];
    memset(row, 0, sizeof(row));
    int32_t n = 0, has_bie = 0;
    CHECK(aim_h5_read_basins(h5, &n, &has_bie, 2, row, NULL) == AIM_OK && n == 2 && has_bie == 1, "read the basin rows");

    /* the basin: He, with the proton inside it */
    CHECK(row[0].atom_index == 0 && row[0].host_basin == 0, "row 0 is a basin");
    CHECK(fabs(row[0].nuclear_charge - 3.0) < 1e-12, "a multi-nuclear basin reports the sum of its nuclear charges");
    CHECK(fabs(row[0].N - 2.0) < 1e-4, "all the electrons are in the one basin");
    CHECK(fabs(row[0].q - (3.0 - row[0].N)) < 1e-12, "the charge of a multi-nuclear basin is the sum of the Z minus N");
    /* the nucleus: no population, charge or energy */
    CHECK(row[1].atom_index == 1 && row[1].host_basin == 1, "row 1 is the proton, held by the basin of row 0");
    CHECK(row[1].N == 0.0 && row[1].nuclear_charge == 0.0 && row[1].q == 0.0, "the held nucleus has no population or charge");
    CHECK(row[1].G == 0.0 && row[1].K == 0.0 && row[1].L == 0.0, "the held nucleus has no kinetic integrals");
    CHECK(row[1].V_BIE == 0.0 && row[1].E_BIE == 0.0, "no empty basin carries energy");
    for (int i = 0; i < 2; ++i) {
        CHECK(row[i].N != 0.0 || (row[i].E_BIE == 0.0 && row[i].V_BIE == 0.0), "an empty row carries no energy");
    }

    /* the nuclear repulsion of H goes with the basin that holds it: all of it, 2 * 1 / 1.5, is on row 0 */
    double v_nn[2] = {NAN, NAN};
    int32_t nr = 0, nc = 0;
    CHECK(aim_h5_read_bie_matrix(h5, "V_nn_half", &nr, &nc, 2, v_nn) == AIM_OK && nr == 2 && nc == 1 &&
          fabs(v_nn[0] - 2.0 * 1.0 / 1.5) < 1e-12 && v_nn[1] == 0.0,
          "the nuclear repulsion of the nucleus without an attractor is on the basin that holds it");

    /* the sum over the basins is the energy of the molecule, computed from the wavefunction alone */
    int32_t fmt = 0, st = AIM_OK;
    aim_wfn *wfn = aim_wfn_load_file(h5, &fmt, NULL, NULL, &st);
    aim_energy_breakdown e;
    memset(&e, 0, sizeof(e));
    CHECK(wfn && aim_recompute_total_energy(NULL, wfn, NULL, &e) == AIM_OK, "independent molecular energy");
    /* the density and its gradient at the proton, for the cusp test that the report makes */
    double rho_h = NAN, grad_h = NAN;
    if (wfn) {
        const double h_xyz[3] = {0.0, 0.0, 1.5};
        double g[3] = {0.0, 0.0, 0.0};
        CHECK(aim_eval_density_batch(ctx, wfn, 1, h_xyz, 1, 0, &rho_h, g, NULL, NULL, NULL, NULL) == AIM_OK,
              "density and gradient at the proton");
        grad_h = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        aim_wfn_destroy(wfn);
    }
    printf("shoulder proton: sum_E_BIE=%.9f molecular=%.9f dE=%.2e host row E=%.9f\n",
           row[0].E_BIE + row[1].E_BIE, e.e_total, row[0].E_BIE + row[1].E_BIE - e.e_total, row[0].E_BIE);
    CHECK(fabs((row[0].E_BIE + row[1].E_BIE) - e.e_total) < 1e-4, "the sum over the basins equals the molecular energy");

    /* the report names the multi-nuclear basin */
    aim_multinuclear_basin mn[2];
    int32_t n_mn = -1;
    CHECK(aim_h5_read_multinuclear_basins(h5, 2, mn, &n_mn) == AIM_OK && n_mn == 1 && mn[0].basin_row == 0 &&
          mn[0].n_nuclei == 2 && mn[0].nuclei[0] == 0 && mn[0].nuclei[1] == 1 && strcmp(mn[0].name, "He1+H2") == 0 &&
          fabs(mn[0].nuclear_charge - 3.0) < 1e-12 && fabs(mn[0].N - row[0].N) < 1e-12 &&
          fabs(mn[0].q - row[0].q) < 1e-12, "the multi-nuclear basin is listed and named");
    int32_t n_count = -1;
    CHECK(aim_h5_read_multinuclear_basins(h5, 0, NULL, &n_count) == AIM_OK && n_count == 1, "count without a buffer");

    /* the cusp test: Z = 1 at the proton, so an exact density has a maximum there when 2 rho > |grad rho|. The proton of
     * this fixture sits on a gentle slope (|grad rho| about a fifth of 2 Z rho): the maximum that the Gaussians lack is an
     * artifact of the basis, and the report says so. The basin's own nucleus is not tested. */
    CHECK(mn[0].cusp[0] == 0 && isnan(mn[0].rho[0]), "the nucleus that owns the attractor is not tested");
    printf("shoulder proton: rho=%.6f |grad rho|=%.6f 2 Z rho=%.6f\n", rho_h, grad_h, 2.0 * rho_h);
    CHECK(isfinite(rho_h) && isfinite(grad_h) && fabs(mn[0].rho[1] - rho_h) < 1e-12 &&
          fabs(mn[0].grad[1] - grad_h) < 1e-12 && fabs(mn[0].two_z_rho[1] - 2.0 * rho_h) < 1e-12,
          "rho, |grad rho| and 2 Z rho at the held nucleus");
    CHECK(mn[0].cusp[1] == 1 && 2.0 * rho_h > grad_h && 5.0 * grad_h < 2.0 * rho_h,
          "the cusp condition 2 Z rho > |grad rho| holds at the proton: an exact density would have a maximum");

    /* the host survives the containers */
    aim_atom_result back[2];
    memset(back, 0, sizeof(back));
    CHECK(aim_h5_to_wfx(h5, wfx2) == AIM_OK && aim_wfx_to_h5(wfx2, h5b) == AIM_OK &&
          aim_h5_read_basins(h5b, &n, &has_bie, 2, back, NULL) == AIM_OK && n == 2 &&
          back[0].host_basin == 0 && back[1].host_basin == 1 && back[1].E_BIE == 0.0 &&
          fabs(back[0].nuclear_charge - 3.0) < 1e-12, "WFX container round trip keeps the host");
    memset(back, 0, sizeof(back));
    CHECK(aim_convert_container(h5, js) == AIM_OK && aim_convert_container(js, h5c) == AIM_OK &&
          aim_h5_read_basins(h5c, &n, &has_bie, 2, back, NULL) == AIM_OK && n == 2 &&
          back[0].host_basin == 0 && back[1].host_basin == 1 && fabs(back[0].nuclear_charge - 3.0) < 1e-12,
          "JSON container round trip keeps the host");

    (void)remove(wfx); (void)remove(wfx2); (void)remove(h5); (void)remove(h5b); (void)remove(js); (void)remove(h5c);
    return 0;
}

/* The shoulder-proton state with two external point charges, one of each sign (the solvent charges of an embedding, O.PC
 * -0.6 and H.PC +0.3, carry no basis function). The electrons and the nuclei are those of the shoulder-proton fixture. */
static int k3_write_shoulder_with_charges(const char *wfx_path)
{
    const double charges[4] = {2.0, 1.0, -0.6, 0.3};
    const double xyz[12] = {0.0, 0.0, 0.0,  0.0, 0.0, 1.5,  0.4, 2.9, 0.8,  0.9, 3.4, 1.1};
    const int32_t centers[2] = {0, 1}, types[2] = {1, 1};
    const double alpha[2] = {2.0, 0.5};
    const double norm_a = pow(2.0 * alpha[0] / M_PI, 0.75), norm_b = pow(2.0 * alpha[1] / M_PI, 0.75);
    const double p = alpha[0] + alpha[1];
    const double overlap = pow(4.0 * alpha[0] * alpha[1] / (p * p), 0.75) * exp(-alpha[0] * alpha[1] / p * 1.5 * 1.5);
    const double scale = sqrt(2.0 + 2.0 * overlap);
    const double mo[2] = {norm_a / scale, norm_b / scale};
    const double occupation[1] = {2.0};
    int32_t status = AIM_ERR_ARG;
    aim_wfn *wfn = aim_wfn_create_raw_prims(4, charges, xyz, 2, centers, types, NULL, alpha, 1, occupation, mo, NULL, 1,
                                            NULL, NULL, &status);
    int ok = wfn && status == AIM_OK && aim_wfn_set_rhf_exchange_cumulant(wfn) == AIM_OK &&
             aim_wfn_write_wfx3(wfn, wfx_path) == AIM_OK;
    if (wfn) aim_wfn_destroy(wfn);
    return ok;
}

/* A centre of nonzero charge that owns no attractor is held by the basin that contains it, whatever the sign of its
 * charge: a point charge of an embedding is not a basin, and no empty row carries energy (the audit refuses one). */
static int point_charges(aim_ctx *ctx)
{
    char wfx[1024], h5[1024];
    scratch(wfx, sizeof(wfx), "charges.wfx");
    scratch(h5, sizeof(h5), "charges.aimh5");
    (void)remove(h5);
    CHECK(k3_write_shoulder_with_charges(wfx) && aim_wfx_to_h5(wfx, h5) == AIM_OK,
          "write the shoulder-proton state with a negative and a positive point charge");

    int32_t n_cps = 0, n_rows = 0;
    const int32_t rc = aim_h5_run_project(ctx, h5, AIM_H5_BIE_ON, 1, &n_cps, &n_rows);
    CHECK(rc == AIM_OK, "centres held by a basin are a state to report, not a failed run");
    CHECK(n_rows == 4, "one row per centre");

    aim_atom_result row[4];
    memset(row, 0, sizeof(row));
    int32_t n = 0, has_bie = 0;
    CHECK(aim_h5_read_basins(h5, &n, &has_bie, 4, row, NULL) == AIM_OK && n == 4 && has_bie == 1, "read the basin rows");
    CHECK(row[0].atom_index == 0 && row[0].host_basin == 0, "row 0 is the basin");
    CHECK(fabs(row[0].nuclear_charge - (2.0 + 1.0 - 0.6 + 0.3)) < 1e-12,
          "the basin carries the charge of every centre it holds, of either sign");
    CHECK(fabs(row[0].N - 2.0) < 1e-4, "all the electrons are in the one basin");
    for (int i = 1; i < 4; ++i) {
        char msg[160];
        (void)snprintf(msg, sizeof(msg), "row %d (charge %+.1f) is held by the basin of row 0 (host_basin %d)", i,
                       i == 2 ? -0.6 : (i == 3 ? 0.3 : 1.0), (int)row[i].host_basin);
        CHECK(row[i].host_basin == 1, msg);
        CHECK(row[i].N == 0.0 && row[i].nuclear_charge == 0.0 && row[i].q == 0.0,
              "a held centre has no population or charge of its own");
        CHECK(row[i].V_BIE == 0.0 && row[i].E_BIE == 0.0, "no empty basin carries energy");
    }

    aim_multinuclear_basin mn[2];
    int32_t n_mn = -1;
    CHECK(aim_h5_read_multinuclear_basins(h5, 2, mn, &n_mn) == AIM_OK && n_mn == 1 && mn[0].basin_row == 0 &&
          mn[0].n_nuclei == 4 && fabs(mn[0].nuclear_charge - 2.7) < 1e-12,
          "the basin is listed as multi-nuclear with its four centres");

    /* the sum over the basins is the energy of the molecule, which leaves out the repulsion between the point charges */
    int32_t fmt = 0, st = AIM_OK;
    aim_wfn *wfn = aim_wfn_load_file(h5, &fmt, NULL, NULL, &st);
    aim_energy_breakdown e;
    memset(&e, 0, sizeof(e));
    CHECK(wfn && aim_recompute_total_energy(NULL, wfn, NULL, &e) == AIM_OK, "independent molecular energy");
    if (wfn) aim_wfn_destroy(wfn);
    const double sum_e = row[0].E_BIE + row[1].E_BIE + row[2].E_BIE + row[3].E_BIE;
    printf("point charges: sum_E_BIE=%.9f molecular=%.9f dE=%.2e\n", sum_e, e.e_total, sum_e - e.e_total);
    CHECK(fabs(sum_e - e.e_total) < 1e-4, "the sum over the basins equals the molecular energy");

    (void)remove(wfx); (void)remove(h5);
    return 0;
}

static int surface_nucleus(aim_ctx *ctx)
{
    char wfx[1024], h5[1024];
    scratch(wfx, sizeof(wfx), "surface.wfx");
    scratch(h5, sizeof(h5), "surface.aimh5");
    (void)remove(h5);
    CHECK(k3_write_surface_proton(wfx) && aim_wfx_to_h5(wfx, h5) == AIM_OK, "write the surface-proton fixture");

    int32_t n_cps = 0, n_rows = 0;
    const int32_t rc = aim_h5_run_project(ctx, h5, AIM_H5_BIE_ON, 1, &n_cps, &n_rows);
    CHECK(rc == AIM_ERR_CONVERGE, "a nucleus on a zero-flux surface stays a warning of the run");
    aim_cp cps[16];
    aim_cp_search_report rep;
    int32_t n_top = 0;
    CHECK(aim_h5_read_topology(h5, &n_top, 16, cps, &rep) == AIM_OK && rep.counts_nbrc[0] == 2 &&
          rep.counts_nbrc[1] == 1, "two maxima, and the saddle on the middle proton");
    CHECK(n_rows == 3, "one row per nucleus");

    aim_atom_result row[3];
    memset(row, 0, sizeof(row));
    int32_t n = 0, has_bie = 0;
    CHECK(aim_h5_read_basins(h5, &n, &has_bie, 3, row, NULL) == AIM_OK && n == 3 && has_bie == 1, "read the basin rows");
    CHECK(row[0].host_basin == 0 && row[1].host_basin == 0, "the two outer protons are basins");
    CHECK(fabs(row[0].N - 1.0) < 1e-3 && fabs(row[1].N - 1.0) < 1e-3 && fabs(row[0].nuclear_charge - 1.0) < 1e-12 &&
          fabs(row[1].nuclear_charge - 1.0) < 1e-12, "each basin keeps its own nucleus and one electron");
    CHECK(row[2].host_basin < 0, "the middle proton is held by no basin");
    CHECK(row[2].N == 0.0 && fabs(row[2].nuclear_charge - 1.0) < 1e-12,
          "the unassigned nucleus keeps its own charge and has no population");
    /* it keeps its own nuclear repulsion: half of 1 * 1 / 1.5 with each of the other two protons */
    CHECK(fabs(row[2].V_BIE - 2.0 * 1.0 / 1.5 * 0.5) < 1e-12 && fabs(row[2].E_BIE - row[2].V_BIE) < 1e-12,
          "the unassigned nucleus keeps its own nuclear terms");

    aim_multinuclear_basin mn[2];
    int32_t n_mn = -1;
    CHECK(aim_h5_read_multinuclear_basins(h5, 2, mn, &n_mn) == AIM_OK && n_mn == 0, "no multi-nuclear basin is listed");

    /* nothing is lost: the sum over the rows is the energy of the molecule up to the integration of the Coulomb cusp
     * that sits on the surface between the two basins */
    int32_t fmt = 0, st = AIM_OK;
    aim_wfn *wfn = aim_wfn_load_file(h5, &fmt, NULL, NULL, &st);
    aim_energy_breakdown e;
    memset(&e, 0, sizeof(e));
    CHECK(wfn && aim_recompute_total_energy(NULL, wfn, NULL, &e) == AIM_OK, "independent molecular energy");
    if (wfn) aim_wfn_destroy(wfn);
    printf("surface proton: sum_E_BIE=%.9f molecular=%.9f dE=%.2e\n", row[0].E_BIE + row[1].E_BIE + row[2].E_BIE, e.e_total,
           row[0].E_BIE + row[1].E_BIE + row[2].E_BIE - e.e_total);
    CHECK(fabs((row[0].E_BIE + row[1].E_BIE + row[2].E_BIE) - e.e_total) < 5e-3,
          "the rows still add up to the molecular energy");

    (void)remove(wfx); (void)remove(h5);
    return 0;
}

static int refine_selection(aim_ctx *ctx)
{
    char wfx[1024], h5[1024], h5r[1024];
    scratch(wfx, sizeof(wfx), "pair.wfx");
    scratch(h5, sizeof(h5), "pair.aimh5");
    scratch(h5r, sizeof(h5r), "pair_refined.aimh5");
    (void)remove(h5);
    CHECK(k3_write_shoulder_pair(wfx) && aim_wfx_to_h5(wfx, h5) == AIM_OK, "write the shoulder-pair fixture");
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
          "select the component sum for the full K3 comparison table");
    int32_t n_cps = 0, n_rows = 0;
    CHECK(aim_h5_run_project(ctx, h5, AIM_H5_BIE_ON, 1, &n_cps, &n_rows) == AIM_OK && n_rows == 3,
          "the explicit component-sum run of the pair");
    aim_atom_result full[3];
    int32_t n = 0, has_bie = 0;
    memset(full, 0, sizeof(full));
    CHECK(aim_h5_read_basins(h5, &n, &has_bie, 3, full, NULL) == AIM_OK && n == 3 && has_bie == 1 &&
          full[0].host_basin == 0 && fabs(full[0].nuclear_charge - 3.0) < 1e-12 && full[1].host_basin == 1 &&
          full[2].host_basin == 0 && fabs(full[2].nuclear_charge - 2.0) < 1e-12,
          "the full table: He1 holds the proton, He3 is a basin of its own");
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) == AIM_OK,
          "restore automatic canonical routing for selected-basin refinement");

    /* the proton alone is asked for: it has no basin, so the basin that holds it is integrated, and the table is the host
     * and the proton */
    const int32_t only_proton[1] = {2};
    const int32_t proton_and_far[2] = {1, 3};
    const int32_t far_only[1] = {3};
    struct { const int32_t *sel; int32_t n_sel; int32_t n_rows; const char *what; } cases[3] = {
        {only_proton, 1, 2, "the held proton"}, {proton_and_far, 2, 3, "the host and the far atom"},
        {far_only, 1, 1, "the far atom"}};
    double e_host[2] = {NAN, NAN};
    for (int c = 0; c < 3; ++c) {
        (void)remove(h5r);
        CHECK(aim_convert_container(h5, h5r) == AIM_OK, "copy the full run");
        aim_h5_project_options opt;
        memset(&opt, 0, sizeof(opt));
        opt.compute_bie = AIM_H5_BIE_ON;
        opt.scale_factor = 1.0;
        opt.n_selected_basins = cases[c].n_sel;
        opt.selected_basins = cases[c].sel;
        int32_t nc = 0, nr = 0;
        const int32_t rc = aim_h5_run_project_ext(ctx, h5r, &opt, &nc, &nr);
        CHECK(rc == AIM_OK && nr == cases[c].n_rows, cases[c].what);
        aim_atom_result row[3];
        memset(row, 0, sizeof(row));
        int32_t nn = 0, hb = 0;
        CHECK(aim_h5_read_basins(h5r, &nn, &hb, 3, row, NULL) == AIM_OK && nn == cases[c].n_rows && hb == 1,
              "read the refined rows");
        int32_t host_row = -1, held_row = -1, far_row = -1;
        for (int32_t i = 0; i < nn; ++i) {
            if (row[i].atom_index == 0) host_row = i;
            else if (row[i].atom_index == 1) held_row = i;
            else if (row[i].atom_index == 2) far_row = i;
        }
        if (c < 2) {
            CHECK(host_row >= 0 && held_row >= 0 && row[host_row].host_basin == 0 && row[held_row].host_basin == host_row + 1,
                  "the host is in the table and holds the proton");
            CHECK(fabs(row[host_row].nuclear_charge - 3.0) < 1e-12 && fabs(row[host_row].N - 2.0) < 2e-3 &&
                  fabs(row[host_row].q - (3.0 - row[host_row].N)) < 1e-12,
                  "the host carries the charge of both nuclei");
            CHECK(row[held_row].N == 0.0 && row[held_row].nuclear_charge == 0.0 && row[held_row].q == 0.0 &&
                  row[held_row].V_BIE == 0.0 && row[held_row].E_BIE == 0.0 && row[held_row].G == 0.0 &&
                  row[held_row].K == 0.0 && row[held_row].L == 0.0, "the row of the proton is exactly empty");
            e_host[c] = row[host_row].E_BIE;
            aim_multinuclear_basin mn[2];
            int32_t n_mn = -1;
            CHECK(aim_h5_read_multinuclear_basins(h5r, 2, mn, &n_mn) == AIM_OK && n_mn == 1 &&
                  mn[0].basin_row == host_row && mn[0].n_nuclei == 2 && strcmp(mn[0].name, "He1+H2") == 0,
                  "the refined table names the multi-nuclear basin");
        } else {
            CHECK(far_row == 0 && row[0].host_basin == 0 && fabs(row[0].nuclear_charge - 2.0) < 1e-12 &&
                  fabs(row[0].N - 2.0) < 2e-3, "a basin that holds no foreign nucleus is as it was");
        }
        for (int32_t i = 0; i < nn; ++i)
            CHECK(fabs(row[i].N) > 1e-6 || row[i].E_BIE == 0.0, "no empty row carries energy");
        (void)far_row;
    }
    CHECK(isfinite(e_host[0]) && fabs(e_host[0] - e_host[1]) < 1e-9,
          "the host is integrated alike whichever rows were asked for");
    (void)remove(wfx); (void)remove(h5); (void)remove(h5r);
    return 0;
}

int main(void)
{
    if (!aim_has_hdf5()) {
        printf("basins_k3: HDF5 is not available; nothing to test\n");
        return 0;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
    if (!ctx) {
        fprintf(stderr, "FAIL: context\n");
        return 1;
    }
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
          "select the component sum for held and zero-flux K3 comparison cases");
    multinuclear_basin(ctx);
    point_charges(ctx);
    surface_nucleus(ctx);
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) == AIM_OK,
          "restore automatic routing before selected-basin refinement");
    refine_selection(ctx);
    aim_ctx_destroy(ctx);
    if (g_failures) {
        fprintf(stderr, "basins_k3: %d check(s) failed\n", g_failures);
        return 1;
    }
    printf("basins_k3: all checks passed\n");
    return 0;
}
