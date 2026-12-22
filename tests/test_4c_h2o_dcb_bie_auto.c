/*
 * test_4c_h2o_dcb_bie_auto.c -- the installed four-component Dirac-Coulomb-Breit water example through the public
 * automatic BIE project route: the punctured-Maxwell field partition of every basin, its convergence, its electron and
 * energy closure, the equivalence of the two hydrogen regions, and (modular build) the CLI audit.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#ifdef AIM_CLI_BIN_PATH
#include "aim_test_4c_field_cli.h"
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failed;
#define CHECK(ok, ...) do { if (!(ok)) { \
    fprintf(stderr, "FAIL line %d: ", __LINE__); \
    fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); failed = 1; \
} } while (0)

enum { MAX_REGIONS = 8 };

int main(void)
{
    const char *wfx = AIM_SOURCE_DIR "/tests/data/h2o_4c_dcb_sto3g.wfx";
    char path[1024];
    const int n = snprintf(path, sizeof(path), "%s/test_4c_h2o_dcb_bie_auto.aimh5", AIM_BINARY_DIR);
    if (n <= 0 || (size_t)n >= sizeof(path)) return 1;
    (void)remove(path);

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    if (!ctx) return 1;

    int32_t rc = aim_wfx_to_h5(wfx, path);
    CHECK(rc == AIM_OK, "convert the installed 4C-DCB water example (%d)", (int)rc);
    if (rc == AIM_OK) rc = aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);
    int32_t n_cps = 0, n_atoms = 0;
    if (rc == AIM_OK) rc = aim_h5_run_project(ctx, path, AIM_H5_BIE_AUTO, 0, &n_cps, &n_atoms);
    CHECK(rc == AIM_OK && n_atoms == 3, "automatic field project of water (rc=%d rows=%d): %s",
          (int)rc, (int)n_atoms, aim_last_error_detail());

    if (!failed) {
        aim_h5_4c_field_record record;
        rc = aim_h5_read_4c_field_record(path, &record);
        CHECK(rc == AIM_OK, "read the field record (%d)", (int)rc);
        if (rc == AIM_OK) {
            CHECK(record.closure_verified == 1, "stored field closure is verified");
            CHECK(fabs(record.electron_count - 10.0) < 1e-9, "ten electrons (%.12g)", record.electron_count);
            CHECK(fabs(record.value[AIM_H5_4C_FIELD_N] - 10.0) < 5e-3,
                  "the regions hold the ten electrons (%.12g)", record.value[AIM_H5_4C_FIELD_N]);
        }

        aim_h5_4c_adaptive_region regions[MAX_REGIONS];
        int32_t n_regions = 0;
        rc = aim_h5_read_4c_field_regions(path, MAX_REGIONS, regions, &n_regions);
        CHECK(rc == AIM_OK && n_regions == 3, "three field regions (rc=%d n=%d)", (int)rc, (int)n_regions);
        if (rc == AIM_OK && n_regions == 3) {
            double sum_N = 0.0;
            for (int32_t i = 0; i < n_regions; ++i) {
                const aim_h5_4c_adaptive_region *r = &regions[i];
                CHECK(r->active_region == 1 && r->convergence_status == AIM_H5_4C_FIELD_REGION_CONVERGED,
                      "region %d active and converged (status %d)", (int)i, (int)r->convergence_status);
                CHECK(isfinite(r->field.E_BIE) && isfinite(r->field.value[AIM_H5_4C_FIELD_N]),
                      "region %d finite", (int)i);
                sum_N += r->field.value[AIM_H5_4C_FIELD_N];
            }
            CHECK(fabs(sum_N - 10.0) < 5e-3, "region populations close to ten electrons (%.12g)", sum_N);
            /* the two hydrogens are images under the certified C2v group */
            CHECK(fabs(regions[1].field.value[AIM_H5_4C_FIELD_N] - regions[2].field.value[AIM_H5_4C_FIELD_N]) < 1e-9 &&
                  fabs(regions[1].field.E_BIE - regions[2].field.E_BIE) < 1e-9,
                  "equivalent hydrogen regions (N %.12g / %.12g)",
                  regions[1].field.value[AIM_H5_4C_FIELD_N], regions[2].field.value[AIM_H5_4C_FIELD_N]);
        }
    }

#ifdef AIM_CLI_BIN_PATH
    if (!failed) {
        char cli_output[65536];
        const int cli_status = aim_test_4c_verify_audit(path, cli_output, sizeof(cli_output));
        CHECK(cli_status == 0 && strstr(cli_output, "bie_partition=punctured_maxwell_field") &&
              strstr(cli_output, "field_region_mapping=passed") &&
              strstr(cli_output, "field_energy_closure=passed") &&
              strstr(cli_output, "native_terms=passed") && strstr(cli_output, "status=passed"),
              "CLI audit passes the field partition (rc=%d): %s", cli_status, cli_output);
    }
#endif

    puts("stationary 3D J0 selector M1=open signed Dirac K2=open clamped point nuclei joint=NA worldtube=NA");
    aim_ctx_destroy(ctx);
    (void)remove(path);
    return failed ? 1 : 0;
}
