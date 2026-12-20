/*
 * test_basins_k3_4c.c - the bookkeeping of nuclei and basins of CONVENTIONS.md K3 for four-component states.
 *
 * A Dirac-Coulomb state of He (Z = 2) with a proton (Z = 1) 1.5 bohr away on the slope of its maximum: one attractor, on He,
 * so the proton owns no basin. The three places that write the rows of a four-component state agree:
 *   1. aim_wfx_4c_bie: the basin of He carries Z = 3 and the whole nuclear repulsion of the pair, the row of the proton
 *      is empty and names its host, the run closes and returns AIM_OK (a held nucleus is a state to report, not a
 *      failure), and the sum of the rows is the molecular energy.
 *   2. aim_h5_run_project with the BIE: the same rows in the project file.
 *   3. aim_h5_run_project without it: the charge of the proton goes to the basin that holds it, and the run is not a
 *      warning.
 * The multi-nuclear basin is named; a four-component state has no Kato cusp to test, so the cusp test is not evaluated.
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
    (void)snprintf(out, cap, "%s/k3_4c_%d_%s", AIM_BINARY_DIR, AIM_TEST_PID(), name);
}

static void rows_of_the_bie(aim_ctx *ctx, const char *wfx)
{
    int32_t st = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(wfx, 1, "CI_UNRELAXED", &st);
    CHECK(d && st == AIM_OK, "load the four-component state");
    if (!d) return;
    aim_4c_atom_bie atoms[4];
    aim_4c_bie_report rep;
    memset(atoms, 0, sizeof(atoms));
    memset(&rep, 0, sizeof(rep));
    const int32_t rc = aim_wfx_4c_bie(ctx, d, NULL, 4, atoms, NULL, &rep);
    CHECK(rc == AIM_OK, "a nucleus held by another basin is a state to report, not a failed 4c BIE");
    CHECK(rep.n_atoms == 2 && rep.n_basins == 1 && rep.closure_verified == 1 && fabs(rep.sum_N - 2.0) < 1e-4,
          "one basin, one electron pair, and the closure verified");

    /* the basin: He, with the proton inside it */
    CHECK(atoms[0].atom_index == 0 && atoms[0].host_basin == 0, "row 0 is a basin");
    CHECK(fabs(atoms[0].nuclear_charge - 3.0) < 1e-12 && fabs(atoms[0].q - (3.0 - atoms[0].N)) < 1e-12,
          "the basin carries the charge of both nuclei");
    CHECK(fabs(atoms[0].V_nn_half - 2.0 * 1.0 / 1.5) < 1e-12 && fabs(rep.sum_V_nn - 2.0 * 1.0 / 1.5) < 1e-12,
          "the whole nuclear repulsion of the pair is on the basin");
    /* the nucleus: nothing */
    CHECK(atoms[1].atom_index == 1 && atoms[1].host_basin == 1, "row 1 is the proton, held by the basin of row 0");
    CHECK(atoms[1].N == 0.0 && atoms[1].nuclear_charge == 0.0 && atoms[1].q == 0.0 && atoms[1].V_nn_half == 0.0,
          "the held nucleus has no population, charge or nuclear repulsion");
    CHECK(atoms[1].E_coulomb == 0.0 && atoms[1].E_dcg == 0.0 && atoms[1].E_dcb == 0.0 && atoms[1].T_dirac == 0.0 &&
          atoms[1].V_ne_total == 0.0, "no empty basin carries energy");
    CHECK(atoms[1].converged == atoms[0].converged, "the held nucleus is as converged as its host");

    /* the sum over the rows is the energy of the molecule, computed from the state alone */
    double e_ref = NAN;
    const int32_t rc_e = aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_COULOMB, &e_ref);
    const double e_sum = atoms[0].E_coulomb + atoms[1].E_coulomb;
    printf("4c shoulder proton: sum E_coulomb=%.9f molecular=%.9f dE=%.2e\n", e_sum, e_ref, e_sum - e_ref);
    CHECK(rc_e == AIM_OK && isfinite(e_ref) && fabs(e_sum - e_ref) < 1e-3, "the sum over the rows is the molecular energy");
    aim_wfx_4c_density_destroy(d);
}

static void rows_of_the_project(aim_ctx *ctx, const char *wfx, int with_bie)
{
    char h5[1024];
    scratch(h5, sizeof(h5), with_bie ? "bie.aimh5" : "nobie.aimh5");
    (void)remove(h5);
    CHECK(aim_wfx_to_h5(wfx, h5) == AIM_OK, "convert the four-component state");
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition",
                                with_bie ? "topological_component_sum" : "auto", NULL, 0) == AIM_OK,
          with_bie ? "select the component sum for the four-component comparison"
                   : "restore automatic routing for the no-BIE run");
    int32_t n_cps = 0, n_rows = 0;
    const int32_t rc = aim_h5_run_project(ctx, h5, with_bie ? AIM_H5_BIE_ON : AIM_H5_BIE_OFF, 0, &n_cps, &n_rows);
    CHECK(rc == AIM_OK && n_cps == 1 && n_rows == 2,
          with_bie ? "the project run with the BIE: a held nucleus is not a warning"
                   : "the project run without the BIE: a held nucleus is not a warning");
    aim_atom_result row[2];
    memset(row, 0, sizeof(row));
    int32_t n = 0, has_bie = 0;
    CHECK(aim_h5_read_basins(h5, &n, &has_bie, 2, row, NULL) == AIM_OK && n == 2 && has_bie == (with_bie ? 1 : 0),
          "read the rows");
    CHECK(row[0].atom_index == 0 && row[0].host_basin == 0 && fabs(row[0].nuclear_charge - 3.0) < 1e-12 &&
          fabs(row[0].N - 2.0) < 1e-4 && fabs(row[0].q - (3.0 - row[0].N)) < 1e-12,
          "the basin carries the charge of both nuclei");
    CHECK(row[1].atom_index == 1 && row[1].host_basin == 1 && row[1].N == 0.0 && row[1].nuclear_charge == 0.0 &&
          row[1].q == 0.0, "the proton is held by the basin of row 0, with no population or charge");
    if (with_bie) {
        CHECK(row[1].V_BIE == 0.0 && row[1].E_BIE == 0.0 && isfinite(row[0].E_BIE), "no empty basin carries energy");
    }
    aim_multinuclear_basin mn[2];
    int32_t n_mn = -1;
    CHECK(aim_h5_read_multinuclear_basins(h5, 2, mn, &n_mn) == AIM_OK && n_mn == 1 && mn[0].basin_row == 0 &&
          mn[0].n_nuclei == 2 && strcmp(mn[0].name, "He1+H2") == 0 && fabs(mn[0].nuclear_charge - 3.0) < 1e-12,
          "the multi-nuclear basin is listed and named");
    CHECK(mn[0].cusp[0] == 0 && mn[0].cusp[1] == -1 && isnan(mn[0].rho[1]),
          "a four-component state has no Kato cusp: the test is not evaluated");
    (void)remove(h5);
}

int main(void)
{
    char wfx[1024];
    scratch(wfx, sizeof(wfx), "shoulder.wfx");
    CHECK(k3_write_shoulder_proton_4c(wfx), "write the four-component shoulder-proton fixture");
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) {
        fprintf(stderr, "FAIL: context\n");
        return 1;
    }
    rows_of_the_bie(ctx, wfx);
    if (aim_has_hdf5()) {
        rows_of_the_project(ctx, wfx, 1);
        rows_of_the_project(ctx, wfx, 0);
    }
    aim_ctx_destroy(ctx);
    (void)remove(wfx);
    if (g_failures) {
        fprintf(stderr, "basins_k3_4c: %d check(s) failed\n", g_failures);
        return 1;
    }
    printf("basins_k3_4c: all checks passed\n");
    return 0;
}
