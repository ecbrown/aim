/*
 * test_newton_trust.c — deterministic analytic-HVP checks for the projected trust-step core
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

typedef struct newton_model {
    int32_t n;
    double H[9];
    uint8_t keep[3];
    int32_t calls;
    int32_t fail_status;
} newton_model;

static int32_t model_hvp(void *user, int32_t n, const double *v, double *Hv)
{
    newton_model *m = (newton_model *)user;
    if (!m || !v || !Hv || n != m->n) return AIM_ERR_ARG;
    ++m->calls;
    if (m->fail_status != AIM_OK) return m->fail_status;
    for (int32_t i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int32_t j = 0; j < n; ++j) sum += m->H[(size_t)i * (size_t)n + (size_t)j] * v[j];
        Hv[i] = sum;
    }
    return AIM_OK;
}

static int32_t model_project(void *user, int32_t n, double *v)
{
    newton_model *m = (newton_model *)user;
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
    aim_newton_trust_options opts = {2.0, 1e-12, 1e-14, 8};
    aim_newton_trust_report rep;
    double step[3] = {0.0, 0.0, 0.0};
    double g2[2];
    newton_model model;
    memset(&model, 0, sizeof(model));
    model.n = 2;
    model.keep[0] = model.keep[1] = 1;

    /* Diagonal positive-definite Hessian: the exact Newton step lies inside the ball. */
    model.H[0] = 2.0;
    model.H[3] = 8.0;
    g2[0] = -2.0;
    g2[1] = 8.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "diagonal SPD solve status");
    ok &= check(rep.linear_converged && !rep.boundary_hit && rep.iterations == 2,
                "diagonal SPD solve classification");
    ok &= check(close_to(step[0], 1.0, 1e-13) && close_to(step[1], -1.0, 1e-13),
                "diagonal SPD exact step");
    ok &= check(close_to(rep.predicted_reduction, 5.0, 1e-13), "diagonal SPD predicted reduction");

    /* Off-diagonal positive-definite Hessian: exercise the full matrix-free CG recurrence. */
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 4.0; model.H[1] = 1.0;
    model.H[2] = 1.0; model.H[3] = 3.0;
    opts.radius = 1.0;
    g2[0] = -1.0;
    g2[1] = -2.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "off-diagonal SPD solve status");
    ok &= check(rep.linear_converged && !rep.boundary_hit, "off-diagonal SPD solve classification");
    ok &= check(close_to(step[0], 1.0 / 11.0, 1e-12) && close_to(step[1], 7.0 / 11.0, 1e-12),
                "off-diagonal SPD exact step");
    ok &= check(close_to(rep.predicted_reduction, 15.0 / 22.0, 1e-12),
                "off-diagonal SPD predicted reduction");

    /* Krylov budget exhaustion retains a validated in-ball model step for an outer trust-ratio test. */
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 1.0;
    model.H[3] = 3.0;
    model.fail_status = AIM_OK;
    opts.radius = 2.0;
    opts.max_iterations = 1;
    g2[0] = -1.0;
    g2[1] = -1.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, NULL, &model, &opts, step, &rep) == AIM_ERR_CONVERGE,
                "iteration-limited trust-step status remains explicit");
    ok &= check(rep.iteration_limited && !rep.linear_converged && rep.iterations == 1 &&
                rep.status == AIM_ERR_CONVERGE, "iteration-limit classification");
    ok &= check(close_to(step[0], 0.5, 1e-13) && close_to(step[1], 0.5, 1e-13) &&
                close_to(rep.step_norm, sqrt(0.5), 1e-13) &&
                close_to(rep.predicted_reduction, 0.5, 1e-13),
                "iteration-limited trust step retains a bounded positive model decrease");

    /* Strong scale separation still returns a directly checkable in-ball model iterate at the HVP budget. */
    model.n = 3;
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 1e-12;
    model.H[4] = 1.0;
    model.H[8] = 1e12;
    model.keep[0] = model.keep[1] = model.keep[2] = 1;
    const double g3[3] = {1.0, 1.0, 1.0};
    opts.radius = 4.0;
    opts.gradient_tol = 1e-16;
    opts.curvature_tol = 1e-14;
    opts.max_iterations = 2;
    ok &= check(aim_newton_trust_step(3, g3, model_hvp, NULL, &model, &opts, step, &rep) == AIM_ERR_CONVERGE,
                "ill-conditioned trust solve keeps iteration-limit status");
    double Hstep3[3] = {0.0, 0.0, 0.0};
    for (int32_t i = 0; i < 3; ++i) {
        for (int32_t j = 0; j < 3; ++j) Hstep3[i] += model.H[(size_t)i * 3u + (size_t)j] * step[j];
    }
    double direct_reduction = 0.0;
    for (int32_t i = 0; i < 3; ++i) direct_reduction -= g3[i] * step[i] + 0.5 * step[i] * Hstep3[i];
    ok &= check(rep.iteration_limited && rep.iterations == 2 && rep.step_norm <= opts.radius &&
                rep.predicted_reduction > 0.0,
                "ill-conditioned trust solve exposes a bounded model-decreasing iterate");
    ok &= check(fabs(rep.predicted_reduction - direct_reduction) <=
                1e-12 * fabs(direct_reduction) + 1e-25,
                "ill-conditioned trust model decrease matches independent HVP contraction");

    /* Exact stationarity is a no-HVP early return, not an implicit minimum/inertia claim. */
    const int32_t before_zero = model.calls;
    model.n = 2;
    opts.max_iterations = 1;
    g2[0] = 0.0;
    g2[1] = 0.0;
    step[0] = step[1] = 7.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "zero-gradient status");
    ok &= check(model.calls == before_zero && rep.stationary_candidate && rep.linear_converged,
                "zero-gradient no-HVP stationary candidate");
    ok &= check(step[0] == 0.0 && step[1] == 0.0 && rep.predicted_reduction == 0.0,
                "zero-gradient zero step");

    /* A rank-deficient Hessian uses the exact boundary step along a null direction. */
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 2.0;
    opts.radius = 0.5;
    opts.curvature_tol = 1e-12;
    g2[0] = 0.0;
    g2[1] = -1.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "rank-deficient status");
    ok &= check(rep.boundary_hit && rep.near_null_curvature && !rep.negative_curvature,
                "rank-deficient curvature classification");
    ok &= check(close_to(step[0], 0.0, 1e-14) && close_to(step[1], 0.5, 1e-14) &&
                close_to(rep.predicted_reduction, 0.5, 1e-13), "rank-deficient boundary model");

    /* Indefinite curvature is followed to the boundary; the step minimizes the model on both line endpoints. */
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = -2.0;
    model.H[3] = 1.0;
    opts.radius = 0.4;
    g2[0] = 1.0;
    g2[1] = 1.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, NULL, &model, &opts, step, &rep) == AIM_OK,
                "negative-curvature status");
    ok &= check(rep.boundary_hit && rep.negative_curvature && rep.predicted_reduction > 0.0,
                "negative-curvature boundary classification");
    ok &= check(close_to(rep.step_norm, opts.radius, 1e-12), "negative-curvature boundary norm");

    /* The caller projector removes a null coordinate from both gradient and HVP, preserving a reduced SPD model. */
    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 2.0; model.H[1] = 5.0;
    model.H[2] = 5.0; model.H[3] = 3.0;
    model.keep[0] = 1;
    model.keep[1] = 0;
    opts.radius = 0.2;
    g2[0] = 1.0;
    g2[1] = 10.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, model_project, &model, &opts, step, &rep) == AIM_OK,
                "projected null status");
    ok &= check(rep.boundary_hit && close_to(step[0], -0.2, 1e-12) && step[1] == 0.0,
                "projected null step");
    ok &= check(close_to(rep.predicted_reduction, 0.16, 1e-12), "projected null predicted reduction");

    /* Callback failures propagate and never leave a partial step looking usable. */
    model.fail_status = AIM_ERR_PRECISION;
    g2[0] = 1.0;
    g2[1] = 0.0;
    step[0] = step[1] = 9.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, model_project, &model, &opts, step, &rep) == AIM_ERR_PRECISION,
                "HVP failure status");
    ok &= check(rep.status == AIM_ERR_PRECISION && step[0] == 0.0 && step[1] == 0.0,
                "HVP failure clears step");

    model.fail_status = AIM_ERR_CONVERGE;
    step[0] = step[1] = 9.0;
    ok &= check(aim_newton_trust_step(2, g2, model_hvp, model_project, &model, &opts, step, &rep) == AIM_ERR_CONVERGE,
                "callback convergence status propagates");
    ok &= check(!rep.iteration_limited && step[0] == 0.0 && step[1] == 0.0,
                "callback convergence error is not mistaken for an iteration-limited step");

    if (!ok) return 1;
    printf("PASS: analytic projected trust-region Newton step cases\n");
    return 0;
}
