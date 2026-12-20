/*
 * diagnostic_bie_shared_owner_cost.c - bounded or full diagnostic of shared-owner regional sampling.
 *
 * This is an internal diagnostic executable, not a CTest target. It uses the production attractor field, exact owner
 * ODE, callbacks, radial tolerances and ray caps. Modes `ray` and `meridian` stop before publishing a basin; mode `full`
 * exercises the actual bounded H4 project route and reports its exact convergence and row gates.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_internal.h"
#include "aim_test_threads.h"
#include "bie_partition_fixtures.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static void path_in_build(char *out, size_t cap, const char *leaf)
{
    (void)snprintf(out, cap, "%s/%s", AIM_BINARY_DIR, leaf);
}

int main(int argc, char **argv)
{
    const int full = argc == 2 && strcmp(argv[1], "full") == 0;
    const int32_t mode = argc == 2 && strcmp(argv[1], "meridian") == 0 ? 2 : 1;
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "ray") != 0 &&
                     strcmp(argv[1], "meridian") != 0 && !full)) return 2;
    char wfx[1024], h5[1024], detail[2048] = {0};
    path_in_build(wfx, sizeof(wfx), "h4_shared_owner_cost.wfx");
    path_in_build(h5, sizeof(h5), "h4_shared_owner_cost.aimh5");
    (void)remove(wfx);
    (void)remove(h5);

    aim_ctx *ctx = aim_ctx_create(full ? AIM_EXEC_OPENMP : AIM_EXEC_SERIAL,
                                  full ? AIM_TEST_THREAD_COUNT : 1);
    if (!ctx) return 1;
    if (aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) != AIM_OK ||
        aim_ctx_set_param_f64(ctx, "basin.population_tolerance", 5e-3) != AIM_OK ||
        aim_ctx_set_param_f64(ctx, "basin.energy_tol", 1e-2) != AIM_OK ||
        aim_ctx_set_param_i64(ctx, "basin.max_rays", full ? 400000 : 512) != AIM_OK ||
        !bp_write_h4_tetra_nna(wfx) || aim_wfx_to_h5(wfx, h5) != AIM_OK) {
        aim_ctx_destroy(ctx);
        return 1;
    }

    int32_t n_cps = 0, n_rows = 0;
    if (aim_wfn_regional_cost_profile_set(full ? 3 : mode) != AIM_OK) {
        aim_ctx_destroy(ctx);
        return 1;
    }
    const int32_t status = aim_h5_run_project(ctx, h5, AIM_H5_BIE_ON, 1, &n_cps, &n_rows);
    (void)aim_wfn_regional_cost_profile_set(0);
    (void)snprintf(detail, sizeof(detail), "%s", aim_last_error_detail());
    fprintf(stderr, "H4 shared-owner %s profile: status=%d cps=%d rows=%d %s\n",
            full ? "full" : (mode == 1 ? "one-ray" : "one-meridian"),
            (int)status, (int)n_cps, (int)n_rows, detail);

    if (full) {
        aim_atom_result rows[5];
        aim_basin_error row_errors[5];
        memset(rows, 0, sizeof(rows));
        memset(row_errors, 0, sizeof(row_errors));
        int32_t count = 0, has_bie = 0;
        const int32_t read_rows = aim_h5_read_basins(h5, &count, &has_bie, 5, rows, row_errors);
        char partition[64] = {0};
        int32_t partition_read = aim_h5_read_bie_partition(h5, partition, sizeof(partition), NULL);
        aim_h5_bie_status_record bie_status;
        memset(&bie_status, 0, sizeof(bie_status));
        const int32_t bie_status_read = aim_h5_read_bie_status(h5, &bie_status);
        fprintf(stderr,
                "H4 full result: row_read=%d row_count=%d has_bie=%d partition_read=%d partition=%s "
                "bie_status_read=%d bie_status=%s reason=%s\n",
                (int)read_rows, (int)count, (int)has_bie, (int)partition_read,
                partition_read == AIM_OK ? partition : "unavailable", (int)bie_status_read,
                bie_status_read == AIM_OK ? bie_status.status : "unavailable",
                bie_status_read == AIM_OK ? bie_status.reason : "");
        double sum_N = 0.0, sum_E = 0.0, sum_Z = 0.0;
        int32_t nna_count = 0, nuclear_count = 0;
        int rows_ok = read_rows == AIM_OK && count == 5 && has_bie == 1;
        for (int32_t row = 0; read_rows == AIM_OK && row < count && row < 5; ++row) {
            fprintf(stderr,
                    "H4 raw row %d atom=%d Z=%.12g N=%.12g E_BIE=%.12g G=%.12g K=%.12g "
                    "radial_N=%.6g unconverged=%d dipole=(%.6g,%.6g,%.6g)\n",
                    (int)row, (int)rows[row].atom_index, rows[row].nuclear_charge, rows[row].N,
                    rows[row].E_BIE, rows[row].G, rows[row].K, row_errors[row].radial_error_N,
                    (int)row_errors[row].n_unconverged_panels,
                    rows[row].dipole[0], rows[row].dipole[1], rows[row].dipole[2]);
            sum_N += rows[row].N;
            sum_E += rows[row].E_BIE;
            sum_Z += rows[row].nuclear_charge;
            if (rows[row].atom_index == -1) {
                ++nna_count;
                if (!(rows[row].N > 0.0) || rows[row].nuclear_charge != 0.0 ||
                    fabs(rows[row].dipole[0]) >= 1e-10 || fabs(rows[row].dipole[1]) >= 1e-10 ||
                    fabs(rows[row].dipole[2]) >= 1e-10) rows_ok = 0;
            } else {
                ++nuclear_count;
                if (rows[row].atom_index < 0 || rows[row].atom_index >= 4 || !(rows[row].N > 0.0)) rows_ok = 0;
            }
        }
        double max_H_delta = 0.0;
        if (read_rows == AIM_OK && count == 5) {
            int32_t first_H = -1;
            for (int32_t row = 0; row < 5; ++row) {
                if (rows[row].atom_index < 0) continue;
                if (first_H < 0) first_H = row;
                else {
                    max_H_delta = fmax(max_H_delta, fabs(rows[row].N - rows[first_H].N));
                    max_H_delta = fmax(max_H_delta, fabs(rows[row].E_BIE - rows[first_H].E_BIE));
                    max_H_delta = fmax(max_H_delta, fabs(rows[row].G - rows[first_H].G));
                    max_H_delta = fmax(max_H_delta, fabs(rows[row].K - rows[first_H].K));
                }
            }
        }
        int32_t fmt = 0, load_status = AIM_OK;
        aim_wfn *wfn = aim_wfn_load_file(h5, &fmt, NULL, NULL, &load_status);
        aim_energy_breakdown molecular;
        memset(&molecular, 0, sizeof(molecular));
        const double expected_nelec = wfn ? aim_wfn_nelec(wfn) : 1.0;
        const int32_t energy_status = wfn ? aim_recompute_total_energy(ctx, wfn, NULL, &molecular) : AIM_ERR_PARSE;
        fprintf(stderr,
                "H4 closure: N=%.12g expected=%.12g E_BIE=%.12g molecular=%.12g energy_status=%d "
                "sum_Z=%.12g NNA=%d nuclear=%d max_H_scalar_delta=%.6g\n",
                sum_N, expected_nelec, sum_E, molecular.e_total, (int)energy_status,
                sum_Z, (int)nna_count, (int)nuclear_count, max_H_delta);
        if (wfn) aim_wfn_destroy(wfn);
        const int ok = status == AIM_OK && n_cps == 9 && n_rows == 5 && rows_ok && count == 5 &&
            partition_read == AIM_OK && strcmp(partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY) == 0 &&
            bie_status_read == AIM_OK && strcmp(bie_status.status, "available") == 0 &&
            strcmp(bie_status.reason, "") == 0 && nna_count == 1 && nuclear_count == 4 &&
            fabs(sum_Z - 4.0) < 1e-12 && fabs(sum_N - 1.0) < 2e-2 && max_H_delta < 5e-8 &&
            energy_status == AIM_OK && fabs(sum_N - expected_nelec) < 2e-2 &&
            fabs(sum_E - molecular.e_total) < 2e-2;
        (void)remove(wfx);
        (void)remove(h5);
        aim_ctx_destroy(ctx);
        return ok ? 0 : 1;
    }
    const int ok = status == AIM_ERR_CONVERGE && n_cps == 9 && n_rows == 5 &&
        strstr(detail, mode == 1 ? "shared-owner one-ray cost profile (not a basin integral)"
                                : "shared-owner one-meridian cost profile (not a basin integral)") != NULL &&
        strstr(detail, "delta=") != NULL && strstr(detail, "owner=") != NULL &&
        strstr(detail, "probe=s") != NULL && strstr(detail, "bie=") != NULL &&
        (mode == 1 || (strstr(detail, "tN=") != NULL && strstr(detail, "rays=") != NULL));
    (void)remove(wfx);
    (void)remove(h5);
    aim_ctx_destroy(ctx);
    return ok ? 0 : 1;
}
