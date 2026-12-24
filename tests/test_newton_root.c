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

/* ---- Lanczos trust-region root step -------------------------------------------------------------------------------------- */

static int32_t lanczos_solve_once(
    int32_t n, const double *g, aim_newton_hvp_fn hvp, aim_newton_project_fn project, void *user,
    double radius, double tol, int32_t cap, double *step, aim_newton_root_report *rep)
{
    aim_newton_root_lanczos *model = NULL;
    aim_newton_root_options options = {radius, tol, cap};
    int32_t rc = aim_newton_root_lanczos_create(n, g, hvp, project, user, cap, &model);
    if (rc != AIM_OK) return rc;
    rc = aim_newton_root_lanczos_step(model, &options, step, rep);
    aim_newton_root_lanczos_destroy(model);
    return rc;
}

/* The cases of the CGLS step above, through the Lanczos step: the same roots, the same classifications. */
static int run_lanczos_small_cases(void)
{
    int ok = 1;
    aim_newton_root_report rep;
    double step[3] = {0.0, 0.0, 0.0};
    double g[2];
    root_model model;
    memset(&model, 0, sizeof(model));
    model.n = 2;
    model.keep[0] = model.keep[1] = 1;

    model.H[0] = -2.0;
    model.H[3] = 3.0;
    g[0] = 2.0;
    g[1] = 3.0;
    ok &= check(lanczos_solve_once(2, g, root_hvp, NULL, &model, 2.0, 1e-12, 8, step, &rep) == AIM_OK,
                "Lanczos indefinite root solve status");
    ok &= check(rep.candidate_available && rep.linear_converged && !rep.radius_limited &&
                close_to(step[0], 1.0, 1e-12) && close_to(step[1], -1.0, 1e-12) &&
                rep.linearized_residual_norm <= 1e-12 && rep.predicted_residual_reduction > 0.0,
                "Lanczos indefinite root exact step");

    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 2.0;
    g[0] = 2.0;
    g[1] = 0.0;
    ok &= check(lanczos_solve_once(2, g, root_hvp, NULL, &model, 2.0, 1e-12, 8, step, &rep) == AIM_OK,
                "Lanczos rank-deficient consistent status");
    ok &= check(rep.linear_converged && !rep.rank_deficient && close_to(step[0], -1.0, 1e-12) &&
                close_to(step[1], 0.0, 1e-12), "Lanczos rank-deficient consistent root");

    g[0] = 2.0;
    g[1] = 1.0;
    ok &= check(lanczos_solve_once(2, g, root_hvp, NULL, &model, 2.0, 1e-12, 8, step, &rep) == AIM_ERR_CONVERGE,
                "Lanczos rank-deficient inconsistent refusal");
    ok &= check(rep.candidate_available && rep.least_squares_stationary && rep.rank_deficient &&
                !rep.linear_converged && close_to(step[0], -1.0, 1e-12) && close_to(step[1], 0.0, 1e-12) &&
                close_to(rep.linearized_residual_norm, 1.0, 1e-12) && rep.predicted_residual_reduction > 0.0,
                "Lanczos rank-deficient inconsistent classification and residual");

    /* a gradient in the null space of H: no product moves it, the residual is final */
    g[0] = 0.0;
    g[1] = 5.0;
    ok &= check(lanczos_solve_once(2, g, root_hvp, NULL, &model, 2.0, 1e-12, 8, step, &rep) == AIM_ERR_CONVERGE &&
                rep.least_squares_stationary && rep.rank_deficient && step[0] == 0.0 && step[1] == 0.0 &&
                close_to(rep.linearized_residual_norm, 5.0, 1e-14), "Lanczos null-space gradient is least-squares stationary");

    model.H[0] = -2.0;
    model.H[3] = 1.0;
    g[0] = 1.0;
    g[1] = 1.0;
    ok &= check(lanczos_solve_once(2, g, root_hvp, NULL, &model, 0.1, 1e-12, 8, step, &rep) == AIM_OK,
                "Lanczos radius-limited status");
    ok &= check(rep.candidate_available && rep.radius_limited && !rep.linear_converged &&
                close_to(rep.step_norm, 0.1, 1e-9) && rep.predicted_residual_reduction > 0.0 &&
                rep.linearized_residual_norm < rep.initial_residual_norm, "Lanczos radius-limited classification");

    memset(&model.H, 0, sizeof(model.H));
    model.H[0] = 2.0;
    model.H[3] = 4.0;
    model.keep[0] = 1;
    model.keep[1] = 0;
    g[0] = 2.0;
    g[1] = 99.0;
    ok &= check(lanczos_solve_once(2, g, root_hvp, root_project, &model, 2.0, 1e-12, 8, step, &rep) == AIM_OK,
                "Lanczos projected root status");
    ok &= check(rep.linear_converged && close_to(step[0], -1.0, 1e-12) && step[1] == 0.0 &&
                close_to(rep.initial_residual_norm, 2.0, 1e-12), "Lanczos projected root tangent step");

    /* exact projected stationarity: no product, and a candidate for the caller to validate */
    const int32_t before = model.calls;
    g[0] = 0.0;
    g[1] = 0.0;
    step[0] = step[1] = 7.0;
    ok &= check(lanczos_solve_once(2, g, root_hvp, NULL, &model, 2.0, 1e-12, 8, step, &rep) == AIM_OK,
                "Lanczos zero root-gradient status");
    ok &= check(model.calls == before && rep.stationary_candidate && rep.linear_converged &&
                step[0] == 0.0 && step[1] == 0.0 && rep.hvp_applications == 0, "Lanczos zero root-gradient takes no product");

    /* the contract on its arguments */
    aim_newton_root_lanczos *none = NULL;
    ok &= check(aim_newton_root_lanczos_create(0, g, root_hvp, NULL, &model, 4, &none) == AIM_ERR_ARG && none == NULL,
                "Lanczos refuses an empty tangent");
    ok &= check(aim_newton_root_lanczos_create(2, g, NULL, NULL, &model, 4, &none) == AIM_ERR_ARG,
                "Lanczos refuses a missing product");
    g[0] = NAN;
    ok &= check(aim_newton_root_lanczos_create(2, g, root_hvp, NULL, &model, 4, &none) == AIM_ERR_PRECISION,
                "Lanczos refuses a non-finite gradient");
    g[0] = 1.0;
    g[1] = 1.0;
    ok &= check(aim_newton_root_lanczos_create(2, g, root_hvp, NULL, &model, 4, &none) == AIM_OK && none != NULL,
                "Lanczos model creation");
    aim_newton_root_options bad = {0.0, 1e-12, 4};
    ok &= check(aim_newton_root_lanczos_step(none, &bad, step, &rep) == AIM_ERR_ARG, "Lanczos refuses a nonpositive radius");
    aim_newton_root_lanczos_destroy(none);
    aim_newton_root_lanczos_destroy(NULL);
    return ok;
}

/* A symmetric indefinite model of 40 coordinates on a scale of 300 (H = S B S: soft modes, stiff modes, a tridiagonal B), for
 * which the exact trust-region residual is computed here from the eigensystem. */
#define LZ_N 40
typedef struct lz_model {
    int32_t n;
    double S[LZ_N], d[LZ_N], c;
    uint8_t keep[LZ_N];
    int32_t calls;
} lz_model;

static int32_t lz_hvp(void *user, int32_t n, const double *v, double *Hv)
{
    lz_model *m = (lz_model *)user;
    if (!m || !v || !Hv || n != m->n) return AIM_ERR_ARG;
    ++m->calls;
    double t[LZ_N];
    for (int32_t i = 0; i < n; ++i) t[i] = m->S[i] * v[i];
    for (int32_t i = 0; i < n; ++i) {
        double b = m->d[i] * t[i];
        if (i > 0) b += m->c * t[i - 1];
        if (i + 1 < n) b += m->c * t[i + 1];
        Hv[i] = m->S[i] * b;
    }
    return AIM_OK;
}

static int32_t lz_project(void *user, int32_t n, double *v)
{
    lz_model *m = (lz_model *)user;
    if (!m || !v || n != m->n) return AIM_ERR_ARG;
    for (int32_t i = 0; i < n; ++i) if (!m->keep[i]) v[i] = 0.0;
    return AIM_OK;
}

/* min ||g + H s|| over ||s|| <= radius in the eigenbasis of H: the multiplier of the ball by bisection */
static double lz_exact_residual(int32_t n, const double *w, const double *c, double radius, double *step_norm_out)
{
    double wmax = 0.0;
    for (int32_t i = 0; i < n; ++i) wmax = fmax(wmax, fabs(w[i]));
    const double floor_w = 1e-12 * wmax;
    double s0 = 0.0;
    for (int32_t i = 0; i < n; ++i) if (fabs(w[i]) > floor_w) s0 += (c[i] / w[i]) * (c[i] / w[i]);
    double mu = 0.0, ynorm = sqrt(s0);
    if (ynorm > radius) {
        double lo = 1e-30, hi = 1e12;
        for (int rep = 0; rep < 300; ++rep) {
            const double mid = sqrt(lo * hi);
            double ss = 0.0;
            for (int32_t i = 0; i < n; ++i) { const double t = w[i] * c[i] / (w[i] * w[i] + mid); ss += t * t; }
            if (sqrt(ss) > radius) lo = mid; else hi = mid;
        }
        mu = hi;
        ynorm = radius;
    }
    double r2 = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        const double y = fabs(w[i]) > floor_w || mu > 0.0 ? -w[i] * c[i] / (w[i] * w[i] + mu) : 0.0;
        const double r = c[i] + w[i] * y;
        r2 += r * r;
    }
    *step_norm_out = ynorm;
    return sqrt(r2);
}

static int run_lanczos_scaled_cases(void)
{
    int ok = 1;
    lz_model model;
    memset(&model, 0, sizeof(model));
    model.n = LZ_N;
    model.c = 0.25;
    for (int32_t i = 0; i < LZ_N; ++i) {
        model.S[i] = pow(10.0, 2.5 * (double)((i * 7) % LZ_N) / (double)(LZ_N - 1));
        model.d[i] = (i % 3 == 1 ? -1.0 : 1.0) * (1.0 + 0.5 * (double)(i % 4));
        model.keep[i] = 1;
    }
    double H[LZ_N * LZ_N], w[LZ_N], V[LZ_N * LZ_N], g[LZ_N], c[LZ_N], step[LZ_N];
    for (int32_t j = 0; j < LZ_N; ++j) {
        double unit[LZ_N] = {0.0}, col[LZ_N];
        unit[j] = 1.0;
        (void)lz_hvp(&model, LZ_N, unit, col);
        for (int32_t i = 0; i < LZ_N; ++i) H[(size_t)i * LZ_N + (size_t)j] = col[i];
    }
    for (int32_t i = 0; i < LZ_N; ++i) g[i] = sin(1.0 + 0.7 * (double)i) / (1.0 + 0.1 * (double)i);
    ok &= check(aim_dsyev(LZ_N, H, w, V) == AIM_OK, "scaled model eigensystem");
    double g0 = 0.0;
    for (int32_t j = 0; j < LZ_N; ++j) {
        double s = 0.0;
        for (int32_t i = 0; i < LZ_N; ++i) s += V[(size_t)i * LZ_N + (size_t)j] * g[i];
        c[j] = s;
        g0 += s * s;
    }
    g0 = sqrt(g0);

    /* each radius: the residual of the best step of the space is that of the exact trust-region problem to the optimality that the
     * stopping rule certifies (a few thousandths of the reduction), on the ball when the ball binds, and in fewer products than
     * the dimension when the ball is small */
    const double radii[5] = {0.02, 0.1, 0.5, 3.0, 1e4};
    for (int32_t k = 0; k < 5; ++k) {
        aim_newton_root_report rep;
        model.calls = 0;
        double exact_step = 0.0;
        const double exact = lz_exact_residual(LZ_N, w, c, radii[k], &exact_step);
        const int32_t rc = lanczos_solve_once(LZ_N, g, lz_hvp, NULL, &model, radii[k], 1e-10, LZ_N, step, &rep);
        const int bound = exact_step >= radii[k] * (1.0 - 1e-9);
        ok &= check((rc == AIM_OK || rc == AIM_ERR_CONVERGE) && rep.candidate_available,
                    "scaled model Lanczos step is a candidate");
        ok &= check(rep.linearized_residual_norm <= exact + 5e-3 * (g0 - exact) + 1e-12,
                    "scaled model Lanczos step reaches the exact trust-region residual");
        ok &= check(rep.linearized_residual_norm >= exact - 1e-9 * g0, "scaled model Lanczos residual is not below the exact optimum");
        ok &= check(bound ? (rep.radius_limited && close_to(rep.step_norm, radii[k], 1e-8))
                          : (!rep.radius_limited && rep.step_norm <= radii[k] * (1.0 + 1e-12)),
                    "scaled model Lanczos step lies on the ball exactly when the ball binds");
        ok &= check(rep.hvp_applications == model.calls, "scaled model Lanczos reports its products");
        if (radii[k] <= 0.5) ok &= check(rep.hvp_applications < LZ_N, "scaled model Lanczos stops before the whole space at a small radius");
        /* the small problem is solved by the singular values of T, not of T^T T, so the residual reaches the roundoff of the
         * largest singular value (the normal matrix gave 6e-7 here, at a condition number of 1.5e5) */
        if (k == 4) ok &= check(rc == AIM_OK && rep.linear_converged && rep.linearized_residual_norm <= 1e-10 &&
                                rep.hvp_applications <= LZ_N, "scaled model Lanczos solves the root equation without a ball");
    }

    /* a rejected trial at a smaller radius re-solves in the kept space */
    {
        aim_newton_root_lanczos *keep = NULL;
        aim_newton_root_report rep;
        model.calls = 0;
        ok &= check(aim_newton_root_lanczos_create(LZ_N, g, lz_hvp, NULL, &model, LZ_N, &keep) == AIM_OK, "kept Lanczos space");
        aim_newton_root_options o = {0.5, 1e-10, LZ_N};
        ok &= check(aim_newton_root_lanczos_step(keep, &o, step, &rep) == AIM_OK, "kept Lanczos space, first radius");
        const int32_t first = model.calls;
        o.radius = 0.125;
        double exact_step = 0.0;
        const double exact = lz_exact_residual(LZ_N, w, c, o.radius, &exact_step);
        ok &= check(aim_newton_root_lanczos_step(keep, &o, step, &rep) == AIM_OK, "kept Lanczos space, smaller radius");
        ok &= check(rep.hvp_applications <= 2 && model.calls - first <= 2,
                    "a smaller radius at the same point costs at most the products of the optimality check");
        ok &= check(rep.linearized_residual_norm <= exact + 5e-3 * (g0 - exact) + 1e-12 && rep.radius_limited,
                    "the smaller radius is solved in the kept space to the exact trust-region residual");
        aim_newton_root_lanczos_destroy(keep);
    }

    /* the budget: a cap below the space returns the best step of what it has, as a budget exhaustion */
    {
        aim_newton_root_report rep;
        const int32_t rc = lanczos_solve_once(LZ_N, g, lz_hvp, NULL, &model, 1e4, 1e-10, 4, step, &rep);
        ok &= check(rc == AIM_ERR_CONVERGE && rep.candidate_available && rep.iterations == 4 &&
                    rep.predicted_residual_reduction > 0.0 && rep.step_norm > 0.0 && !rep.linear_converged,
                    "a Lanczos budget below the space is a candidate with a refusal status");
    }

    /* the tangent projector: dropped coordinates stay exactly zero and the step still lowers the residual */
    {
        aim_newton_root_report rep;
        for (int32_t i = 0; i < LZ_N; ++i) model.keep[i] = (i % 3) != 0;
        const int32_t rc = lanczos_solve_once(LZ_N, g, lz_hvp, lz_project, &model, 0.5, 1e-10, LZ_N, step, &rep);
        int zero = 1;
        for (int32_t i = 0; i < LZ_N; ++i) if (!model.keep[i] && step[i] != 0.0) zero = 0;
        ok &= check((rc == AIM_OK || rc == AIM_ERR_CONVERGE) && zero && rep.predicted_residual_reduction > 0.0,
                    "the Lanczos step stays in the caller's tangent");
        for (int32_t i = 0; i < LZ_N; ++i) model.keep[i] = 1;
    }

    /* the second-order correction in the stiff Ritz modes of the kept space: it takes no product, never raises the linearized
     * residual of a step, is bounded by half of its limit, and a residual that the space does not hold is left alone */
    {
        aim_newton_root_lanczos *keep = NULL;
        aim_newton_root_report rep;
        ok &= check(aim_newton_root_lanczos_create(LZ_N, g, lz_hvp, NULL, &model, LZ_N, &keep) == AIM_OK, "correction model");
        aim_newton_root_options o = {0.5, 1e-10, LZ_N};
        ok &= check(aim_newton_root_lanczos_step(keep, &o, step, &rep) == AIM_OK, "correction model step");
        double r[LZ_N], Hs[LZ_N], delta[LZ_N], Hd[LZ_N];
        (void)lz_hvp(&model, LZ_N, step, Hs);
        double r0 = 0.0, r1 = 0.0, dn = 0.0;
        for (int32_t i = 0; i < LZ_N; ++i) { r[i] = g[i] + Hs[i]; r0 += r[i] * r[i]; }
        const int32_t calls_before = model.calls;
        ok &= check(aim_newton_root_lanczos_correct(keep, r, o.radius, delta) == AIM_OK, "the correction of a linearized residual");
        ok &= check(model.calls == calls_before, "the correction takes no product");
        (void)lz_hvp(&model, LZ_N, delta, Hd);
        for (int32_t i = 0; i < LZ_N; ++i) { const double t = r[i] + Hd[i]; r1 += t * t; dn += delta[i] * delta[i]; }
        ok &= check(sqrt(r1) <= sqrt(r0) * (1.0 + 1e-12) && sqrt(dn) <= 0.5 * o.radius * (1.0 + 1e-12),
                    "the correction does not raise the residual and is at most half of the radius");
        double zero[LZ_N] = {0.0};
        ok &= check(aim_newton_root_lanczos_correct(keep, zero, o.radius, delta) == AIM_OK, "the correction of a zero residual");
        double zn = 0.0;
        for (int32_t i = 0; i < LZ_N; ++i) zn += delta[i] * delta[i];
        ok &= check(zn == 0.0, "a zero residual is not corrected");
        ok &= check(aim_newton_root_lanczos_correct(keep, r, 0.0, delta) == AIM_ERR_ARG &&
                    aim_newton_root_lanczos_correct(NULL, r, 0.5, delta) == AIM_ERR_ARG,
                    "the correction refuses an empty model and a nonpositive limit");
        aim_newton_root_lanczos_destroy(keep);
    }

    /* an unconverged radius-limited step is still the best of its space: more room cannot make it worse */
    {
        aim_newton_root_report small, large;
        (void)lanczos_solve_once(LZ_N, g, lz_hvp, NULL, &model, 0.3, 1e-10, 6, step, &small);
        (void)lanczos_solve_once(LZ_N, g, lz_hvp, NULL, &model, 0.3, 1e-10, 12, step, &large);
        ok &= check(large.linearized_residual_norm <= small.linearized_residual_norm * (1.0 + 1e-12),
                    "a larger Lanczos space never gives a larger linearized residual");
    }
    return ok;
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

    ok &= run_lanczos_small_cases();
    ok &= run_lanczos_scaled_cases();
    if (!ok) return 1;
    printf("PASS: analytic indefinite root-target stationarity step cases\n");
    return 0;
}
