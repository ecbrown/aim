/*
 * test_h5_topology_count.c — Reject topology reads whose count changed after the sizing query.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

int main(void)
{
    const char *wfx_path = "g10_topology_count_guard.wfx";
    const char *h5_path = "g10_topology_count_guard.aimh5";
    (void)remove(wfx_path);
    (void)remove(h5_path);

    const double z[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    const int32_t centers[2] = {0, 1}, angular[2] = {1, 1};
    const double exponent = 1.5;
    const double exponents[2] = {exponent, exponent};
    const double r = 1.4;
    const double norm = pow(2.0 * exponent / 3.14159265358979323846, 0.75);
    const double overlap = exp(-0.5 * exponent * r * r);
    const double coefficient = norm / sqrt(2.0 * (1.0 + overlap));
    const double mo[2] = {coefficient, coefficient};
    const double occupancy[1] = {2.0};
    int32_t status = AIM_ERR_ARG;
    aim_wfn *wfn = aim_wfn_create_raw_prims(2, z, xyz, 2, centers, angular, NULL, exponents, 1,
                                             occupancy, mo, NULL, 1, NULL, NULL, &status);
    if (!wfn || status != AIM_OK || aim_wfn_set_rhf_exchange_cumulant(wfn) != AIM_OK ||
        aim_wfn_write_wfx3(wfn, wfx_path) != AIM_OK || aim_wfx_to_h5(wfx_path, h5_path) != AIM_OK) {
        fprintf(stderr, "FAIL: could not create the H2 AIM-H5 fixture (status %d)\n", (int)status);
        aim_wfn_destroy(wfn);
        (void)remove(wfx_path);
        (void)remove(h5_path);
        return 1;
    }
    aim_wfn_destroy(wfn);

    aim_cp cp;
    memset(&cp, 0, sizeof(cp));
    cp.rank = 3;
    cp.signature = -3;
    cp.type = AIM_CP_ATTRACTOR;
    cp.local_test_passed = 1;
    cp.rho = 0.5;
    if (aim_h5_write_topology(h5_path, 1, &cp, NULL) != AIM_OK) {
        fprintf(stderr, "FAIL: could not write the topology fixture\n");
        (void)remove(wfx_path);
        (void)remove(h5_path);
        return 1;
    }

    int32_t queried = 0;
    aim_cp cps[2];
    aim_cp_search_report report;
    if (aim_h5_read_topology(h5_path, &queried, 0, NULL, NULL) != AIM_OK || queried != 1 ||
        aim_h5_read_topology_checked(h5_path, 1, cps, &report) != AIM_OK || cps[0].signature != -3 ||
        aim_h5_read_topology_checked(h5_path, 0, NULL, &report) != AIM_ERR_RANGE ||
        aim_h5_read_topology_checked(h5_path, 2, cps, &report) != AIM_ERR_RANGE ||
        aim_h5_read_topology_checked(h5_path, -1, NULL, NULL) != AIM_ERR_ARG) {
        fprintf(stderr, "FAIL: checked topology reads did not reject stale capacities\n");
        (void)remove(wfx_path);
        (void)remove(h5_path);
        return 1;
    }

    (void)remove(wfx_path);
    (void)remove(h5_path);
    puts("PASS: topology count mismatch is rejected before callers use the CP array");
    return 0;
}
