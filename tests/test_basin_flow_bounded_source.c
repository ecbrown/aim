/*
 * test_basin_flow_bounded_source.c - exercise the public finite-cell source flow contract.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

typedef struct bounded_gaussian_source_state {
    int32_t calls;
    double exponent;
} bounded_gaussian_source_state;

static int32_t bounded_gaussian_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch,
                                     double *rho, double grad[3], double hess[9])
{
    (void)scratch;
    bounded_gaussian_source_state *state = (bounded_gaussian_source_state *)user;
    if (!state || !xyz || !rho) return AIM_ERR_ARG;
    ++state->calls;
    const double pi = acos(-1.0);
    const double b = 2.0 * state->exponent;
    const double rho0 = 2.0 * pow(b / pi, 1.5);
    const double r2 = xyz[0] * xyz[0] + xyz[1] * xyz[1] + xyz[2] * xyz[2];
    const double value = rho0 * exp(-b * r2);
    *rho = value;
    if (deriv_order >= 1) {
        if (!grad) return AIM_ERR_ARG;
        for (int32_t d = 0; d < 3; ++d) grad[d] = -2.0 * b * xyz[d] * value;
    }
    if (deriv_order >= 2) {
        if (!hess) return AIM_ERR_ARG;
        for (int32_t i = 0; i < 3; ++i) {
            for (int32_t j = 0; j < 3; ++j) {
                hess[3 * i + j] = ((i == j ? -2.0 * b : 0.0) + 4.0 * b * b * xyz[i] * xyz[j]) * value;
            }
        }
    }
    return AIM_OK;
}

/* Two unit Gaussians in a cell of half width 7 bohr, with an upward step by one half where a coordinate passes 4.5 bohr, as a piecewise
 * density has at the faces of its boxes. A line of the flow cannot descend across the step, so the partition by a Becke grid takes
 * over, and the radial rule of that grid reaches far beyond the cell. */
static const double pair_z[2] = {-1.2, 1.2};

static double pair_step(const double xyz[3])
{
    return fmax(fabs(xyz[0]), fmax(fabs(xyz[1]), fabs(xyz[2]))) > 4.5 ? 1.5 : 1.0;
}

static int32_t pair_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch, double *rho, double grad[3],
                         double hess[9])
{
    (void)user; (void)scratch;
    const double scale = pair_step(xyz) * pow(acos(-1.0), -1.5);
    *rho = 0.0;
    if (deriv_order >= 1) for (int32_t d = 0; d < 3; ++d) grad[d] = 0.0;
    if (deriv_order >= 2) for (int32_t d = 0; d < 9; ++d) hess[d] = 0.0;
    for (int32_t a = 0; a < 2; ++a) {
        const double d[3] = {xyz[0], xyz[1], xyz[2] - pair_z[a]};
        const double value = scale * exp(-(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]));
        *rho += value;
        if (deriv_order >= 1) for (int32_t i = 0; i < 3; ++i) grad[i] -= 2.0 * d[i] * value;
        if (deriv_order >= 2) {
            for (int32_t i = 0; i < 3; ++i) {
                for (int32_t j = 0; j < 3; ++j) hess[3 * i + j] += ((i == j ? -2.0 : 0.0) + 4.0 * d[i] * d[j]) * value;
            }
        }
    }
    return AIM_OK;
}

static int32_t pair_kinetic(void *user, const double xyz[3], double *scratch, double *G, double *K)
{
    double rho = 0.0, g[3], h[9];
    (void)pair_eval(user, xyz, 2, scratch, &rho, g, h);
    *G = rho > 0.0 ? (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]) / (8.0 * rho) : 0.0;
    *K = *G - 0.25 * (h[0] + h[4] + h[8]);
    return AIM_OK;
}

static int check_pair_in_cell(aim_ctx *ctx)
{
    const double centers[6] = {0.0, 0.0, -1.2, 0.0, 0.0, 1.2};
    const double lo[3] = {-7.0, -7.0, -7.0}, hi[3] = {7.0, 7.0, 7.0};
    aim_density_source source;
    memset(&source, 0, sizeof(source));
    source.eval = pair_eval;
    source.n_centers = 2;
    source.center_xyz = centers;
    aim_cp_search_options cp;
    memset(&cp, 0, sizeof(cp));
    cp.box_margin = 5.5;
    const aim_basin_flow_options flow = {1e-10, 2e-8, 5e-5, 64, 128};
    /* where the sum is below the cutoff each Gaussian is, and the cell contains the sphere of either beyond which it is */
    const double pi = acos(-1.0);
    const double x = sqrt(log(pow(pi, -1.5) / flow.density_cutoff));
    const double tail = 1.5 * 2.0 * (erfc(x) + 2.0 * x * exp(-x * x) / sqrt(pi));
    aim_basin_flow_result basins[4];
    memset(basins, 0, sizeof(basins));
    aim_bounded_density_basins_report report;
    if (!(x < 5.8) || aim_ctx_set_basin_kinetic(ctx, pair_kinetic, NULL, 0) != AIM_OK) return 1;
    const int32_t rc = aim_integrate_density_basins_flow_bounded_source(ctx, &source, lo, hi, tail, &cp, &flow, 4, basins, &report);
    int failed = 0;
    if (rc != AIM_OK || report.source_cell_respected != 1 || report.population_error_budget_satisfied != 1 ||
        report.flow.n_basins != 2) failed = 1;
    for (int32_t a = 0; a < 2; ++a) {
        if (!basins[a].converged || !(fabs(basins[a].N - 1.0) < 5e-5) || !isfinite(basins[a].G) ||
            !(fabs(basins[a].K - basins[a].G) < 2e-4)) failed = 1;
    }
    if (failed) {
        fprintf(stderr, "the Becke partition did not stay in the cell (rc=%d basins=%d inside=%d N=%.9g %.9g G=%.9g K=%.9g)\n",
                rc, report.flow.n_basins, report.source_cell_respected, basins[0].N, basins[1].N, basins[0].G, basins[0].K);
    }
    (void)aim_ctx_set_basin_kinetic(ctx, NULL, NULL, 0);
    return failed;
}

int main(void)
{
    const double pi = acos(-1.0);
    const double center[3] = {0.0, 0.0, 0.0};
    const double cell_lo[3] = {-1.0, -1.0, -1.0};
    const double cell_hi[3] = {1.0, 1.0, 1.0};
    bounded_gaussian_source_state state = {0, 10.0};
    aim_density_source source;
    memset(&source, 0, sizeof(source));
    source.eval = bounded_gaussian_eval;
    source.user = &state;
    source.n_centers = 1;
    source.center_xyz = center;
    aim_cp_search_options cp;
    memset(&cp, 0, sizeof(cp));
    cp.box_margin = 1.0;
    aim_basin_flow_options flow = {1e-12, 2e-8, 1e-4, 64, 128};
    aim_basin_flow_result basins[2];
    aim_bounded_density_basins_report report;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) return 1;
    if (aim_ctx_set_param_str(ctx, "sym.mode", "off", NULL, 0) != AIM_OK) {
        aim_ctx_destroy(ctx);
        return 1;
    }

    int failed = 0;
    const double degenerate_cell_hi[3] = {-1.0, 1.0, 1.0};
    int32_t rc = aim_integrate_density_basins_flow_bounded_source(
        ctx, &source, cell_lo, degenerate_cell_hi, 0.0, &cp, &flow, 2, basins, &report);
    if (rc != AIM_ERR_ARG || state.calls != 0) {
        fprintf(stderr, "a zero-volume source cell was not refused before field evaluation (rc=%d calls=%d)\n",
                rc, (int)state.calls);
        failed = 1;
    }

    rc = aim_integrate_density_basins_flow_bounded_source(
        ctx, &source, cell_lo, cell_hi, 2e-4, &cp, &flow, 2, basins, &report);
    if (rc != AIM_ERR_CONVERGE || state.calls != 0 || report.population_error_budget_satisfied != 0 ||
        report.source_cell_respected != 1 || report.critical_point_search_box_fits_cell != 1 ||
        report.certified_omitted_population_abs_bound != 2e-4) {
        fprintf(stderr, "a tail bound beyond tolerance was not refused before field evaluation (rc=%d calls=%d)\n",
                rc, (int)state.calls);
        failed = 1;
    }

    /* For this normalized analytic Gaussian, the omitted mass outside the cube is bounded by the radial tail
     * beyond r=1. The density-cutoff sphere is farther out, so the analytic spherical tail is a certificate. */
    const double tail_x = sqrt(20.0);
    const double certified_tail_bound =
        2.0 * (erfc(tail_x) + 2.0 * tail_x * exp(-20.0) / sqrt(pi));
    const double rho_at_cell_face = 2.0 * pow(20.0 / pi, 1.5) * exp(-20.0);
    if (!(certified_tail_bound < 1e-6) || !(rho_at_cell_face > flow.density_cutoff)) {
        fprintf(stderr, "the analytic source-tail fixture does not establish its omitted-mass bound\n");
        aim_ctx_destroy(ctx);
        return 1;
    }
    cp.box_margin = 1.5;
    state.calls = 0;
    rc = aim_integrate_density_basins_flow_bounded_source(
        ctx, &source, cell_lo, cell_hi, certified_tail_bound, &cp, &flow, 2, basins, &report);
    if (rc != AIM_ERR_RANGE || state.calls != 0 || report.source_cell_respected != 1 ||
        report.critical_point_search_box_fits_cell != 0) {
        fprintf(stderr, "the bounded flow did not preflight an oversized critical-point box (rc=%d calls=%d)\n",
                rc, (int)state.calls);
        failed = 1;
    }

    cp.box_margin = 1.0;
    state.calls = 0;
    rc = aim_integrate_density_basins_flow_bounded_source(
        ctx, &source, cell_lo, cell_hi, certified_tail_bound, &cp, &flow, 2, basins, &report);
    if (rc != AIM_ERR_RANGE || report.source_cell_respected != 0 ||
        report.critical_point_search_box_fits_cell != 1 || report.population_error_budget_satisfied != 0 ||
        report.certified_omitted_population_abs_bound != certified_tail_bound || state.calls == 0) {
        fprintf(stderr, "the flow did not refuse a trajectory outside its finite source cell (rc=%d calls=%d)\n",
                rc, (int)state.calls);
        failed = 1;
    }

    /* The same exact Gaussian has a complete flow path when its cutoff sphere is inside the supplied cell.
     * Its analytic radial tail beyond rho=cutoff certifies every population omitted by the cutoff or cell. */
    const double large_cell_lo[3] = {-3.0, -3.0, -3.0};
    const double large_cell_hi[3] = {3.0, 3.0, 3.0};
    const double rho0 = 2.0 * pow(20.0 / pi, 1.5);
    const double cutoff_x = sqrt(log(rho0 / flow.density_cutoff));
    const double cutoff_radius = cutoff_x / sqrt(20.0);
    const double certified_cutoff_tail_bound =
        2.0 * (erfc(cutoff_x) + 2.0 * cutoff_x * exp(-cutoff_x * cutoff_x) / sqrt(pi));
    state.calls = 0;
    memset(basins, 0, sizeof(basins));
    rc = aim_integrate_density_basins_flow_bounded_source(
        ctx, &source, large_cell_lo, large_cell_hi, certified_cutoff_tail_bound, &cp, &flow, 2, basins, &report);
    if (rc != AIM_OK || !(cutoff_radius < 3.0) || report.source_cell_respected != 1 ||
        report.critical_point_search_box_fits_cell != 1 || report.population_error_budget_satisfied != 1 ||
        report.flow.n_basins != 1 || !basins[0].converged || !isfinite(basins[0].N) ||
        fabs(basins[0].N - 2.0) > flow.population_tolerance || state.calls == 0) {
        fprintf(stderr, "a fully covered Gaussian basin did not pass with its analytic tail bound (rc=%d N=%.17g)\n",
                rc, basins[0].N);
        failed = 1;
    }

    failed |= check_pair_in_cell(ctx);

    aim_ctx_destroy(ctx);
    return failed;
}
