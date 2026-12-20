/*
 * diagnostic_bie_shared_owner_cost.c - bounded exact ray or meridian profile of shared-owner regional sampling.
 *
 * This is an internal diagnostic executable, not a CTest target. It uses the production attractor field, exact owner
 * ODE, callbacks, radial tolerances and ray caps, then deliberately refuses to publish a basin result.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_internal.h"
#include "bie_partition_fixtures.h"

#include <stdio.h>
#include <string.h>

static void path_in_build(char *out, size_t cap, const char *leaf)
{
    (void)snprintf(out, cap, "%s/%s", AIM_BINARY_DIR, leaf);
}

int main(int argc, char **argv)
{
    const int32_t mode = argc == 2 && strcmp(argv[1], "meridian") == 0 ? 2 : 1;
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "ray") != 0 && strcmp(argv[1], "meridian") != 0)) return 2;
    char wfx[1024], h5[1024], detail[2048] = {0};
    path_in_build(wfx, sizeof(wfx), "h4_shared_owner_cost.wfx");
    path_in_build(h5, sizeof(h5), "h4_shared_owner_cost.aimh5");
    (void)remove(wfx);
    (void)remove(h5);

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) return 1;
    if (aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) != AIM_OK ||
        aim_ctx_set_param_f64(ctx, "basin.population_tolerance", 5e-3) != AIM_OK ||
        aim_ctx_set_param_f64(ctx, "basin.energy_tol", 1e-2) != AIM_OK ||
        aim_ctx_set_param_i64(ctx, "basin.max_rays", 512) != AIM_OK ||
        !bp_write_h4_tetra_nna(wfx) || aim_wfx_to_h5(wfx, h5) != AIM_OK) {
        aim_ctx_destroy(ctx);
        return 1;
    }

    int32_t n_cps = 0, n_rows = 0;
    if (aim_wfn_regional_cost_profile_set(mode) != AIM_OK) {
        aim_ctx_destroy(ctx);
        return 1;
    }
    const int32_t status = aim_h5_run_project(ctx, h5, AIM_H5_BIE_ON, 1, &n_cps, &n_rows);
    (void)aim_wfn_regional_cost_profile_set(0);
    (void)snprintf(detail, sizeof(detail), "%s", aim_last_error_detail());
    fprintf(stderr, "H4 shared-owner %s profile: status=%d cps=%d rows=%d %s\n",
            mode == 1 ? "one-ray" : "one-meridian",
            (int)status, (int)n_cps, (int)n_rows, detail);

    const int ok = status == AIM_ERR_CONVERGE && n_cps == 9 && n_rows == 5 &&
        strstr(detail, mode == 1 ? "shared-owner one-ray cost profile (not a basin integral)"
                                : "shared-owner one-meridian cost profile (not a basin integral)") != NULL &&
        strstr(detail, "row_sum_delta=") != NULL && strstr(detail, "owner=") != NULL &&
        strstr(detail, "probe=s") != NULL && strstr(detail, "bie=") != NULL &&
        (mode == 1 || (strstr(detail, "tN=") != NULL && strstr(detail, "rays=") != NULL));
    (void)remove(wfx);
    (void)remove(h5);
    aim_ctx_destroy(ctx);
    return ok ? 0 : 1;
}
