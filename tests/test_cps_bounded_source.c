/* test_cps_bounded_source.c -- finite-cell admission for density-source CP searches.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

typedef struct bounded_gaussian {
    double lo[3];
    double hi[3];
    int enforce_cell;
    int calls;
    int outside_calls;
} bounded_gaussian;

static int32_t gaussian_eval(void *user, const double xyz[3], int32_t order, double *scratch, double *rho, double grad[3],
                             double hess[9])
{
    (void)scratch;
    bounded_gaussian *model = (bounded_gaussian *)user;
    ++model->calls;
    if (model->enforce_cell) {
        for (int i = 0; i < 3; ++i) {
            if (xyz[i] < model->lo[i] || xyz[i] > model->hi[i]) {
                ++model->outside_calls;
                return AIM_ERR_RANGE;
            }
        }
    }
    double r2 = 0.0;
    for (int i = 0; i < 3; ++i) r2 += xyz[i] * xyz[i];
    const double r = exp(-r2);
    *rho = r;
    if (order >= 1) {
        for (int i = 0; i < 3; ++i) grad[i] = -2.0 * xyz[i] * r;
    }
    if (order >= 2) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) hess[3 * i + j] = r * (4.0 * xyz[i] * xyz[j] - (i == j ? 2.0 : 0.0));
        }
    }
    return AIM_OK;
}

static int bounded_inside_cell_search(aim_ctx *ctx)
{
    bounded_gaussian model = {{-0.5, -0.5, -0.5}, {0.5, 0.5, 0.5}, 1, 0, 0};
    const double center[3] = {0.0, 0.0, 0.0};
    const double cell_lo[3] = {-0.5, -0.5, -0.5};
    const double cell_hi[3] = {0.5, 0.5, 0.5};
    const aim_density_source source = {.eval = gaussian_eval, .user = &model, .n_centers = 1, .center_xyz = center};
    const aim_cp_search_options options = {.rho_floor = 0.8, .box_margin = 0.5, .max_rounds = 8};
    aim_cp_search_report report;
    aim_cp cps[8];
    const int32_t rc = aim_search_critical_points_bounded_source(ctx, &source, cell_lo, cell_hi, &options, 8, cps,
                                                                 &report);
    CHECK(rc == AIM_OK && report.n_written == 1 && report.counts_nbrc[AIM_CP_ATTRACTOR - 1] == 1 && report.euler == 1,
          "finite-cell Gaussian search: rc %d, written %d, maxima %d, Euler %d", rc, report.n_written,
          report.counts_nbrc[AIM_CP_ATTRACTOR - 1], report.euler);
    CHECK(model.calls > 0 && model.outside_calls == 0, "callback calls %d, out-of-cell calls %d", model.calls,
          model.outside_calls);
    CHECK(fabs(cps[0].xyz[0]) < 1e-10 && fabs(cps[0].xyz[1]) < 1e-10 && fabs(cps[0].xyz[2]) < 1e-10,
          "Gaussian maximum is at origin: (%.3g, %.3g, %.3g)", cps[0].xyz[0], cps[0].xyz[1], cps[0].xyz[2]);
    return 0;
}

static int bounded_preflight(aim_ctx *ctx)
{
    bounded_gaussian model = {{-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0}, 1, 0, 0};
    const double center[3] = {0.0, 0.0, 0.0};
    const double source_lo[3] = {-1.0, -1.0, -1.0};
    const double source_hi[3] = {1.0, 1.0, 1.0};
    const aim_density_source source = {.eval = gaussian_eval, .user = &model, .n_centers = 1, .center_xyz = center};
    const aim_cp_search_options options = {.rho_floor = 0.8, .box_margin = 0.5, .max_rounds = 8};
    aim_cp_search_report report;
    aim_cp cps[8];

    const double narrow_lo[3] = {-0.25, -0.25, -0.25};
    const double narrow_hi[3] = {0.25, 0.25, 0.25};
    CHECK(aim_search_critical_points_bounded_source(ctx, &source, narrow_lo, narrow_hi, &options, 8, cps, &report) ==
                  AIM_ERR_RANGE && model.calls == 0,
          "a CP box outside the finite cell must be refused before callbacks (calls %d)", model.calls);

    const double extra_seed[3] = {0.75, 0.0, 0.0};
    aim_density_source named = source;
    named.n_extra_seeds = 1;
    named.extra_seed_xyz = extra_seed;
    model.calls = 0;
    CHECK(aim_search_critical_points_bounded_source(ctx, &named, source_lo, source_hi, &options, 8, cps, &report) ==
                  AIM_ERR_RANGE && model.calls == 0,
          "a named seed outside the CP box must be refused before callbacks (calls %d)", model.calls);
    return 0;
}

static int unbounded_source_unchanged(aim_ctx *ctx)
{
    bounded_gaussian model = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 0, 0, 0};
    const double center[3] = {0.0, 0.0, 0.0};
    const aim_density_source source = {.eval = gaussian_eval, .user = &model, .n_centers = 1, .center_xyz = center};
    const aim_cp_search_options options = {.rho_floor = 0.8, .box_margin = 0.5, .max_rounds = 8};
    aim_cp_search_report report;
    aim_cp cps[8];
    const int32_t rc = aim_search_critical_points_source(ctx, &source, &options, 8, cps, &report);
    CHECK(rc == AIM_OK && report.n_written == 1 && report.euler == 1 && model.calls > 0,
          "existing unrestricted search: rc %d, written %d, Euler %d, calls %d", rc, report.n_written, report.euler,
          model.calls);
    return 0;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 1);
    CHECK(ctx != NULL, "context allocation");
    const int rc = bounded_inside_cell_search(ctx) || bounded_preflight(ctx) || unbounded_source_unchanged(ctx);
    aim_ctx_destroy(ctx);
    return rc;
}
