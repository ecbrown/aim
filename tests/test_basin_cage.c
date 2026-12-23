/*
 * test_basin_cage.c - what the basin flow reports for a molecule with a cage critical point, and what a run that the
 * flow leaves unconverged reports of its error
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 *   flow, flow_c1  Tetrahedrane (RHF/def2-TZVP, Td) has a cage critical point (3,+3) at its centre: rho = 0.1897, the
 *                  Hessian eigenvalues 0.1985 three times. The descent lines of each carbon basin that run through the
 *                  inside of the cage settle there, with the tube of their neighbours closed (log J of -64 to -76).
 *                  The trace used to call such a line failed (status 8, "settles above cutoff at a non-attractor
 *                  stationary set"); the nodes of the failed lines added nothing to the rule or to either embedded
 *                  rule, and each carbon lacked 0.33 electron (5.777 against 6.110) with an estimate of 0.15, so that
 *                  the flow stopped refining at 130 patches, failed its closure test and left every basin unconverged
 *                  (26.667 of 28 electrons, status -6). A line that settles at a nondegenerate minimum with its tube
 *                  closed is complete. The flow of the fixture, with the symmetry of the run and in C1 (sym.mode
 *                  off), now ends every line, converges every basin, and closes to the electron count within what it
 *                  reports. The tolerances are loose (0.2 and 0.5 electron): the lines that failed fail on the first
 *                  mesh, whatever the tolerance, and the converged populations are checked at the default tolerance by
 *                  c_basin_cage_cli.
 *   error_floor    A basin that the flow leaves unconverged never reports less error than the closure residual of the
 *                  run. Water with a radial budget that no line can meet (basin.max_radial_panels 4) fails most
 *                  streams; the project run ends AIM_ERR_CONVERGE, short of its 10 electrons, and before the floor
 *                  every row reported an error of 0 to 8e-6, the failed streams having added nothing to what the
 *                  embedded rules compare.
 */

#include "aim.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int g_fail = 0;
#define CHECK(cond, ...)                                         \
    do {                                                         \
        if (!(cond)) {                                           \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
            fprintf(stderr, __VA_ARGS__);                        \
            fputc('\n', stderr);                                 \
            g_fail = 1;                                          \
        }                                                        \
    } while (0)

/* The converged populations of the fixture at the default tolerance of 1e-4: carbon 6.109858 with an estimate of
 * 5.0e-5, hydrogen 0.890059 with 6.9e-5. */
static const double CARBON_N = 6.109858;
static const double HYDROGEN_N = 0.890059;
static const double ELECTRONS = 28.0;

static int case_flow(int c1)
{
    const char *path = AIM_SOURCE_DIR "/tests/data/tetrahedrane_rhf_def2tzvp.wfx";
    aim_wfn *wfn = aim_wfn_load_file(path, NULL, NULL, NULL, NULL);
    CHECK(wfn != NULL, "cannot load %s", path);
    if (!wfn) return 1;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "cannot create a context");
    if (!ctx) {
        aim_wfn_destroy(wfn);
        return 1;
    }
    if (c1) CHECK(aim_ctx_set_param_str(ctx, "sym.mode", "off", NULL, 0) == AIM_OK, "set sym.mode off");

    const double tolerance = c1 ? 5e-1 : 2e-1;
    aim_basin_flow_options options = {1e-12, 2e-8, tolerance, 1024, 1024};
    aim_basin_flow_result basin[8];
    aim_density_basins_report report;
    memset(basin, 0, sizeof(basin));
    memset(&report, 0, sizeof(report));
    const int32_t rc = aim_integrate_density_basins_flow(ctx, wfn, NULL, &options, 8, basin, &report);
    CHECK(report.search.counts_nbrc[0] == 8 && report.search.counts_nbrc[1] == 10 && report.search.counts_nbrc[2] == 4 &&
              report.search.counts_nbrc[3] == 1 && report.search.euler == 1,
          "the fixture has its cage critical point: (n,b,r,c) = (%d,%d,%d,%d), chi = %d",
          (int)report.search.counts_nbrc[0], (int)report.search.counts_nbrc[1], (int)report.search.counts_nbrc[2],
          (int)report.search.counts_nbrc[3], (int)report.search.euler);
    CHECK(report.n_basins == 8, "eight basins, got %d", (int)report.n_basins);
    double err_sum = 0.0;
    for (int32_t a = 0; a < report.n_basins && a < 8; ++a) {
        const double expected = a < 4 ? CARBON_N : HYDROGEN_N;
        err_sum += basin[a].estimated_error[0];
        printf("%s basin %d: N = %.6f (estimate %.2e) patches %d failed streams %d converged %d status %d\n",
               c1 ? "C1" : "Td", (int)a, basin[a].N, basin[a].estimated_error[0], (int)basin[a].n_angular_patches,
               (int)basin[a].n_failed_streams, (int)basin[a].converged, (int)basin[a].status);
        CHECK(basin[a].n_failed_streams == 0,
              "basin %d: %d streams failed (a line that settles at the cage minimum with its tube closed is complete)",
              (int)a, (int)basin[a].n_failed_streams);
        CHECK(basin[a].converged && basin[a].status == AIM_OK, "basin %d is not converged (status %d)", (int)a,
              (int)basin[a].status);
        CHECK(fabs(basin[a].N - expected) <= tolerance + basin[a].estimated_error[0],
              "basin %d: N = %.6f against %.6f within a tolerance of %.1e and an estimate of %.2e", (int)a, basin[a].N,
              expected, tolerance, basin[a].estimated_error[0]);
        if (a > 0 && a < 4)
            CHECK(fabs(basin[a].N - basin[0].N) <= (c1 ? 1e-6 : 0.0),
                  "the carbon basins differ: %.12f and %.12f", basin[a].N, basin[0].N);
    }
    CHECK(fabs(report.sum_N - ELECTRONS) <= tolerance + err_sum + 1e-8 * ELECTRONS,
          "the populations add up to %.6f against %.0f electrons (estimates %.2e, tolerance %.1e)", report.sum_N,
          ELECTRONS, err_sum, tolerance);
    CHECK(rc == AIM_OK && report.n_unconverged_basins == 0, "flow rc %d with %d unconverged basins", (int)rc,
          (int)report.n_unconverged_basins);
    aim_ctx_destroy(ctx);
    aim_wfn_destroy(wfn);
    return g_fail;
}

static int case_error_floor(void)
{
    if (!aim_has_hdf5()) {
        aim_test_skip("test_basin_cage error_floor (libaim built without HDF5)");
        return 0;
    }
    char h5[1024];
    (void)snprintf(h5, sizeof(h5), "%s/test_basin_cage_water.aimh5", AIM_BINARY_DIR);
    (void)remove(h5);
    CHECK(aim_wfx_to_h5(AIM_SOURCE_DIR "/tests/data/h2o_rhf_631gs.wfx", h5) == AIM_OK, "import the water fixture");
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "cannot create a context");
    if (!ctx) return 1;
    CHECK(aim_ctx_set_param_i64(ctx, "basin.max_radial_panels", 4) == AIM_OK, "set the radial budget");

    aim_h5_project_options options;
    memset(&options, 0, sizeof(options));
    options.compute_bie = AIM_H5_BIE_OFF;
    options.scale_factor = 1.0;
    int32_t n_cps = 0, n_atoms = 0;
    const int32_t rc = aim_h5_run_project_ext(ctx, h5, &options, &n_cps, &n_atoms);
    CHECK(rc == AIM_ERR_CONVERGE && n_atoms == 3, "the run with no radial budget ends AIM_ERR_CONVERGE with 3 rows (rc %d, rows %d)",
          (int)rc, (int)n_atoms);

    int32_t nat = 0, has_bie = 1;
    aim_atom_result atoms[3];
    aim_basin_error errors[3];
    memset(atoms, 0, sizeof(atoms));
    memset(errors, 0, sizeof(errors));
    CHECK(aim_h5_read_basins(h5, &nat, &has_bie, 3, atoms, errors) == AIM_OK && nat == 3, "read the basin table");
    double sum_n = 0.0;
    for (int a = 0; a < nat && a < 3; ++a) sum_n += atoms[a].N;
    const double residual = fabs(sum_n - 10.0);
    printf("sum of the populations %.6f, closure residual %.6f\n", sum_n, residual);
    CHECK(residual > 1.0, "this case is meant to lack electrons (residual %.6f)", residual);
    for (int a = 0; a < nat && a < 3; ++a) {
        printf("row %d: N = %.6f, error %.6f, unconverged panels %d\n", a, atoms[a].N, errors[a].radial_error_N,
               (int)errors[a].n_unconverged_panels);
        CHECK(errors[a].n_unconverged_panels != 0, "row %d is not flagged unconverged", a);
        CHECK(errors[a].radial_error_N >= residual * (1.0 - 1e-12),
              "row %d reports an error of %.6f, less than the %.6f electrons the run lacks", a, errors[a].radial_error_N,
              residual);
    }
    aim_ctx_destroy(ctx);
    (void)remove(h5);
    return g_fail;
}

int main(int argc, char **argv)
{
    if (argc == 2 && strcmp(argv[1], "flow") == 0) return aim_test_status(case_flow(0));
    if (argc == 2 && strcmp(argv[1], "flow_c1") == 0) return aim_test_status(case_flow(1));
    if (argc == 2 && strcmp(argv[1], "error_floor") == 0) return aim_test_status(case_error_floor());
    if (argc != 1) return 2;
    int rc = case_flow(0);
    rc |= case_flow(1);
    rc |= case_error_floor();
    if (rc == 0) printf("PASS: basin_cage\n");
    return aim_test_status(rc);
}
