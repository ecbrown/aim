/* test_flow_scalar_field_volume.c -- optional scalar Maxwell volume is sidecar-only and fails closed on tail coverage.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int same_base_result(const aim_basin_flow_result *a, const aim_basin_flow_result *b)
{
    return memcmp(a, b, sizeof(*a)) == 0;
}

int main(void)
{
    const double charges[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 2.0};
    const int32_t shell_center[2] = {0, 1};
    const int32_t shell_l[2] = {0, 0};
    const int32_t shell_nprim[2] = {1, 1};
    const double exponent[2] = {0.65, 0.65};
    const double coefficient[2] = {1.0, 1.0};
    const double overlap = exp(-0.5 * 0.65 * 4.0);
    const double mo_coeff[2] = {1.0 / sqrt(2.0 * (1.0 + overlap)),
                                1.0 / sqrt(2.0 * (1.0 + overlap))};
    const double occupation[1] = {1.0};
    aim_wfn *wfn = aim_wfn_create_gto(2, charges, xyz, 2, shell_center, shell_l, shell_nprim,
                                       exponent, coefficient, 0, 1, 1, occupation, mo_coeff);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_ctx *ctx_disabled = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!wfn || !ctx || !ctx_disabled) {
        fprintf(stderr, "could not construct the H2+ scalar flow fixture\n");
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        aim_ctx_destroy(ctx_disabled);
        return 1;
    }
    const aim_basin_flow_options flow = {1e-8, 1e-4, 5e-2, 64, 32};
    if (aim_ctx_set_param_i64(ctx, "basin.max_angular_patches", 64) != AIM_OK ||
        aim_ctx_set_param_i64(ctx_disabled, "basin.max_angular_patches", 64) != AIM_OK) {
        fprintf(stderr, "could not cap the small flow diagnostic\n");
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        aim_ctx_destroy(ctx_disabled);
        return 1;
    }

    aim_basin_flow_result regular[2], disabled[2];
    aim_density_basins_report regular_report, disabled_report;
    const int32_t regular_status = aim_integrate_density_basins_flow(
        ctx, wfn, NULL, &flow, 2, regular, &regular_report);
    aim_flow_scalar_bie_result disabled_sidecar[2];
    aim_flow_scalar_bie_result disabled_initial[2];
    memset(disabled_sidecar, 0x5a, sizeof(disabled_sidecar));
    memcpy(disabled_initial, disabled_sidecar, sizeof(disabled_initial));
    aim_flow_scalar_bie_control disabled_control = {
        .enabled = 0, .absolute_tolerance = 1e-3, .tail_origin = {0.0, 0.0, 1.0}, .tail_radius = 32.0,
        .outer_field_abs_bound = NAN, .capacity = 2, .basins = disabled_sidecar
    };
    const int32_t disabled_status = aim_integrate_wfn_basins_flow_scalar_bie(
        ctx_disabled, wfn, NULL, &flow, 2, disabled, &disabled_report, &disabled_control);
    if (regular_status != AIM_OK || regular_report.n_basins != 2 || regular_report.n_unconverged_basins != 0 ||
        regular_status != disabled_status || memcmp(&regular_report, &disabled_report, sizeof(regular_report)) != 0 ||
        memcmp(disabled_sidecar, disabled_initial, sizeof(disabled_sidecar)) != 0 ||
        !same_base_result(&regular[0], &disabled[0]) || !same_base_result(&regular[1], &disabled[1])) {
        fprintf(stderr, "disabled scalar sidecar changed the existing flow result\n");
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        aim_ctx_destroy(ctx_disabled);
        return 1;
    }

    aim_basin_flow_result with_field[2];
    aim_density_basins_report field_report;
    aim_flow_scalar_bie_result field[2];
    aim_flow_scalar_bie_control enabled_control = {
        .enabled = 1, .absolute_tolerance = 5e-2, .tail_origin = {0.0, 0.0, 1.0}, .tail_radius = 32.0,
        .outer_field_abs_bound = NAN, .capacity = 2, .basins = field
    };
    const int32_t field_status = aim_integrate_wfn_basins_flow_scalar_bie(
        ctx, wfn, NULL, &flow, 2, with_field, &field_report, &enabled_control);
    if (field_status != AIM_ERR_CONVERGE) {
        fprintf(stderr, "flow field volume accepted density-cutoff termination (status %d)\n", (int)field_status);
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        aim_ctx_destroy(ctx_disabled);
        return 1;
    }
    if (field[0].finite_volume == 0.0 || field[1].finite_volume == 0.0 ||
        fabs(field[0].finite_volume - field[1].finite_volume) > 1e-12) {
        fprintf(stderr, "scalar field channel did not preserve the equal mirror basin values\n");
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        aim_ctx_destroy(ctx_disabled);
        return 1;
    }
    for (int32_t basin = 0; basin < 2; ++basin) {
        printf("H2+ flow basin %d: base status %d, N %.12g, finite U %.12g, errors r/a/t %.3e/%.3e/%.3e, finite convergence %d\n",
               (int)basin, (int)regular_status, regular[basin].N, field[basin].finite_volume,
               field[basin].radial_error_estimate, field[basin].angular_error_estimate,
               field[basin].trajectory_error_estimate, (int)field[basin].finite_converged);
        if (!isfinite(field[basin].finite_volume) || !field[basin].finite_converged ||
            field[basin].tail_covered || field[basin].converged ||
            field[basin].status != AIM_ERR_CONVERGE || !isinf(field[basin].tail_abs_bound) ||
            !isinf(field[basin].total_error_estimate)) {
            fprintf(stderr, "scalar sidecar did not expose its unresolved tail for basin %d\n", (int)basin);
            aim_wfn_destroy(wfn);
            aim_ctx_destroy(ctx);
            aim_ctx_destroy(ctx_disabled);
            return 1;
        }
    }

    /* A bound outside an arbitrary sphere alone cannot establish coverage by the density-cutoff flow. */
    enabled_control.outer_field_abs_bound = 1e-6;
    const int32_t bound_status = aim_integrate_wfn_basins_flow_scalar_bie(
        ctx_disabled, wfn, NULL, &flow, 2, with_field, &field_report, &enabled_control);
    for (int32_t basin = 0; basin < 2; ++basin) {
        if (bound_status != AIM_ERR_CONVERGE || !field[basin].finite_converged || field[basin].tail_covered ||
            field[basin].converged || field[basin].status != AIM_ERR_CONVERGE ||
            field[basin].tail_abs_bound != enabled_control.outer_field_abs_bound ||
            !isinf(field[basin].total_error_estimate)) {
            fprintf(stderr, "scalar sidecar mistook a supplied bound for covered tail geometry\n");
            aim_wfn_destroy(wfn);
            aim_ctx_destroy(ctx);
            aim_ctx_destroy(ctx_disabled);
            return 1;
        }
    }

    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    aim_ctx_destroy(ctx_disabled);
    puts("PASS: scalar field sidecar preserves legacy flow when off and refuses an uncovered tail when on");
    return 0;
}
