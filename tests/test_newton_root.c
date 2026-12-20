/*
 * test_newton_root.c — deterministic analytic-HVP checks for indefinite root-target stationarity solves
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

typedef struct root_model {
    int32_t n;
    double H[9];
    uint8_t keep[3];
    int32_t calls;
} root_model;

static int32_t root_hvp(void *user, int32_t n, const double *v, double *Hv)
{
    root_model *m = (root_model *)user;
    if (!m || !v || !Hv || n != m->n) return AIM_ERR_ARG;
    ++m->calls;
    for (int32_t i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int32_t j = 0; j < n; ++j) sum += m->H[(size_t)i * (size_t)n + (size_t)j] * v[j];
        Hv[i] = sum;
    }
    return AIM_OK;
}

static int32_t root_project(void *user, int32_t n, double *v)
{
    root_model *m = (root_model *)user;
    if (!m || !v || n != m->n) return AIM_ERR_ARG;
    for (int32_t i = 0; i < n; ++i) if (!m->keep[i]) v[i] = 0.0;
    return AIM_OK;
}

static int close_to(double actual, double expected, double tol)
{
    return fabs(actual - expected) <= tol * (1.0 + fabs(expected));
}

static int check(int ok, const char *what)
{
    if (ok) return 1;
    fprintf(stderr, "FAIL: %s\n", what);
    return 0;
}

int main(void)
{
    int ok = 1;
    aim_newton_root_options opts = {2.0, 1e-12, 8};
    aim_newton_root_report rep;
    double step[3] = {0.0, 0.0, 0.0};
    double g[2];
    root_model model;
    memset(&model, 0, sizeof(model));
    model.n = 2;
    model.keep[0] = model.keep[1] = 1;

    /* Symmetric-indefinite Hessian: CGLS solves the exact root equation without minimizing energy curvature. */
    model.H[0] = -2.0;
    model.H[3] = 3.0;
    g[0] = 2.0;
    g[1] = 3.0;
    ok &= check(aim_newton_root_step(2, g, root_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "indefinite root solve status");
    ok &= check(rep.candidate_available && rep.linear_converged && !rep.radius_limited,
                "indefinite root solve classification");
    ok &= check(close_to(step[0], 1.0, 1e-12) && close_to(step[1], -1.0, 1e-12),
                "indefinite root exact step");
    ok &= check(rep.linearized_residual_norm <= opts.stationarity_tol &&
                rep.predicted_residual_reduction > 0.0, "indefinite root residual reduction");

    /* Rank-deficient but consistent equation: the minimum-norm Krylov step reaches a root. */
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 2.0;
    g[0] = 2.0;
    g[1] = 0.0;
    ok &= check(aim_newton_root_step(2, g, root_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "rank-deficient consistent status");
    ok &= check(rep.linear_converged && !rep.rank_deficient && close_to(step[0], -1.0, 1e-12) &&
                close_to(step[1], 0.0, 1e-12), "rank-deficient consistent root");

    /* Rank-deficient inconsistent equation: expose the best least-squares residual and refuse exact-root success. */
    g[0] = 2.0;
    g[1] = 1.0;
    ok &= check(aim_newton_root_step(2, g, root_hvp, NULL, &model, &opts, step, &rep) == AIM_ERR_CONVERGE,
                "rank-deficient inconsistent refusal");
    ok &= check(rep.candidate_available && rep.least_squares_stationary && rep.rank_deficient &&
                !rep.linear_converged, "rank-deficient inconsistent classification");
    ok &= check(close_to(step[0], -1.0, 1e-12) && close_to(step[1], 0.0, 1e-12) &&
                close_to(rep.linearized_residual_norm, 1.0, 1e-12) &&
                rep.predicted_residual_reduction > 0.0, "rank-deficient inconsistent residual report");

    /* A short radius truncates a CGLS line minimizer and reports the actual projected linear residual. */
    model.H[0] = -2.0;
    model.H[3] = 1.0;
    g[0] = 1.0;
    g[1] = 1.0;
    opts.radius = 0.1;
    ok &= check(aim_newton_root_step(2, g, root_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "radius-limited root status");
    ok &= check(rep.candidate_available && rep.radius_limited && !rep.linear_converged &&
                close_to(rep.step_norm, opts.radius, 1e-12), "radius-limited root classification");
    ok &= check(rep.predicted_residual_reduction > 0.0 &&
                rep.linearized_residual_norm < rep.initial_residual_norm,
                "radius-limited root residual decrease");

    /* A caller tangent projector removes a forbidden coordinate from the root equation and returned step. */
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 2.0;
    model.H[3] = 4.0;
    model.keep[0] = 1;
    model.keep[1] = 0;
    opts.radius = 2.0;
    g[0] = 2.0;
    g[1] = 99.0;
    ok &= check(aim_newton_root_step(2, g, root_hvp, root_project, &model, &opts, step, &rep) == AIM_OK,
                "projected root status");
    ok &= check(rep.linear_converged && close_to(step[0], -1.0, 1e-12) && step[1] == 0.0 &&
                close_to(rep.initial_residual_norm, 2.0, 1e-12), "projected root tangent step");

    /* Exact projected stationarity is a no-HVP return and remains a caller-validated candidate. */
    const int32_t before_zero = model.calls;
    g[0] = 0.0;
    g[1] = 0.0;
    step[0] = step[1] = 7.0;
    ok &= check(aim_newton_root_step(2, g, root_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "zero root-gradient status");
    ok &= check(model.calls == before_zero && rep.stationary_candidate && rep.linear_converged &&
                step[0] == 0.0 && step[1] == 0.0, "zero root-gradient no-HVP candidate");

    if (!ok) return 1;
    printf("PASS: analytic indefinite root-target stationarity step cases\n");
    return 0;
}
