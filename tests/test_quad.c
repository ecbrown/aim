/*
 * test_quad.c - direct tests of the quadrature, Lebedev and unit-speed ODE engines (src/aim_quad.c, src/aim_lebedev.c,
 * src/aim_ode.c), which were reached only through the tests of their callers.
 *
 *  - aim_quad_sample_gauss_n: n-point Gauss rules, symmetric, positive, exact to degree 2 n - 1.
 *  - aim_quad_1d_vec and aim_quad_1d_mono on integrands with known integrals, a vector with components of very
 *    different size (the monotone integrator ends against the target its panels were accepted against), and the
 *    report of a rule that cannot converge.
 *  - aim_quad_build_rule_1d: the composite rule integrates what the probe describes, to its tolerance.
 *  - aim_lebedev_sphere and its selectors: the 32 rules have their point counts, positive weights where the selector
 *    promises them, total weight 4 pi, and integrate every monomial of their degree exactly.
 *  - aim_ode3_advance: the unit-speed ascent of an anisotropic Gaussian, whose flow lines are y = C x^4, stays within
 *    the position tolerance of the analytic curve and never lowers the density.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_internal.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int n_fail;

#define CHECK(cond, ...)                                    \
    do {                                                    \
        if (!(cond)) {                                      \
            ++n_fail;                                       \
            fprintf(stderr, "FAIL (line %d): ", __LINE__);  \
            fprintf(stderr, __VA_ARGS__);                   \
            fputc('\n', stderr);                            \
        }                                                   \
    } while (0)

/* ---- Gauss rules of fixed size ---- */

static void test_gauss_n(void)
{
    static const int32_t sizes[] = {1, 2, 3, 4, 5, 8, 13, 24, 37, 64};
    for (size_t s = 0; s < sizeof(sizes) / sizeof(sizes[0]); ++s) {
        const int32_t n = sizes[s];
        double *x = NULL, *w = NULL;
        CHECK(aim_quad_sample_gauss_n(n, &x, &w) == AIM_OK && x && w, "gauss rule of %d nodes", (int)n);
        if (!x || !w) continue;
        double sum = 0.0;
        int ordered = 1, symmetric = 1, positive = 1;
        for (int32_t i = 0; i < n; ++i) {
            sum += w[i];
            if (i > 0 && !(x[i] > x[i - 1])) ordered = 0;
            if (fabs(x[i] + x[n - 1 - i]) > 4e-15 || fabs(w[i] - w[n - 1 - i]) > 4e-15) symmetric = 0;
            if (!(w[i] > 0.0) || !(fabs(x[i]) < 1.0)) positive = 0;
        }
        CHECK(ordered && symmetric && positive && fabs(sum - 2.0) < 4e-15,
              "n=%d: ascending %d, symmetric %d, positive weights inside (-1,1) %d, sum %.17g", (int)n, ordered,
              symmetric, positive, sum);
        /* exact for x^k, k <= 2 n - 1: 2 / (k + 1) for even k, 0 for odd k */
        double worst = 0.0;
        for (int k = 0; k <= 2 * n - 1 && k <= 40; ++k) {
            double acc = 0.0;
            for (int32_t i = 0; i < n; ++i) acc += w[i] * pow(x[i], (double)k);
            worst = fmax(worst, fabs(acc - ((k % 2) ? 0.0 : 2.0 / (double)(k + 1))));
        }
        CHECK(worst < 2e-14, "n=%d: monomials to degree %d integrate to within %.3e", (int)n, (int)(2 * n - 1), worst);
        free(x);
        free(w);
    }
    double *x = NULL, *w = NULL;
    CHECK(aim_quad_sample_gauss_n(0, &x, &w) == AIM_ERR_ARG && aim_quad_sample_gauss_n(5000, &x, &w) == AIM_ERR_ARG &&
              aim_quad_sample_gauss_n(4, NULL, &w) == AIM_ERR_ARG,
          "sizes outside 1..4096 and NULL outputs are refused");
}

/* ---- adaptive integrators ---- */

typedef struct { int calls; } counter;

/* e^x, cos(10 x), x^7 on [0, 1]: e - 1, sin(10) / 10, 1 / 8 */
static int32_t fn_three(double x, double *f, void *user)
{
    if (user) ++((counter *)user)->calls;
    f[0] = exp(x);
    f[1] = cos(10.0 * x);
    f[2] = pow(x, 7.0);
    return AIM_OK;
}

/* sqrt(x): an endpoint singularity of the derivative, integral 2/3 */
static int32_t fn_sqrt(double x, double *f, void *user)
{
    (void)user;
    f[0] = sqrt(x);
    return AIM_OK;
}

/* (1 + x^2) exp(-x): the probe of a rule on [-1, 2], integral 2 e - 11 / e^2 */
static int32_t fn_probe(double x, double *f, void *user)
{
    (void)user;
    f[0] = (1.0 + x * x) * exp(-x);
    return AIM_OK;
}

/* a component of order 1 and one of order 1e-3 that is not smooth: 1 and 1e-3 |x - 1/3|^1.5 */
static int32_t fn_scales(double x, double *f, void *user)
{
    (void)user;
    f[0] = 1.0;
    f[1] = 1e-3 * pow(fabs(x - 1.0 / 3.0), 1.5);
    return AIM_OK;
}

static void test_adaptive(void)
{
    const aim_quad_1d_opts tight = {1e-13, 1e-13, 256, 20, 0, 0, NULL};
    /* the end point singularity of sqrt(x) needs panels down to (tolerance)^(2/3) wide */
    const aim_quad_1d_opts singular = {1e-10, 1e-10, 512, 40, 0, 0, NULL};
    double v[3];
    aim_quad_1d_report rep;
    counter c = {0};
    int32_t rc = aim_quad_1d_vec(NULL, 0.0, 1.0, 3, fn_three, &c, &tight, v, &rep);
    CHECK(rc == AIM_OK && fabs(v[0] - (exp(1.0) - 1.0)) < 1e-12 && fabs(v[1] - sin(10.0) / 10.0) < 1e-12 &&
              fabs(v[2] - 0.125) < 1e-12 && rep.unconverged == 0 && rep.n_evals > 0,
          "vector integral: rc %d, %.15g %.15g %.15g", (int)rc, v[0], v[1], v[2]);

    double s = 0.0;
    rc = aim_quad_1d_vec(NULL, 0.0, 1.0, 1, fn_sqrt, NULL, &singular, &s, &rep);
    CHECK(rc == AIM_OK && fabs(s - 2.0 / 3.0) < 1e-9 && rep.n_panels > 4,
          "sqrt(x), integral 2/3: rc %d, %.15g in %d panels (the singular end refines)", (int)rc, s, (int)rep.n_panels);

    /* reversed limits flip the sign */
    double r = 0.0;
    rc = aim_quad_1d_vec(NULL, 1.0, 0.0, 1, fn_sqrt, NULL, &singular, &r, NULL);
    CHECK(rc == AIM_OK && fabs(r + 2.0 / 3.0) < 1e-9, "reversed limits: %.15g", r);

    /* a tolerance that the budget cannot meet is reported, not hidden */
    const aim_quad_1d_opts starved = {1e-15, 1e-15, 4, 1, 0, 0, NULL};
    rc = aim_quad_1d_vec(NULL, 0.0, 1.0, 1, fn_sqrt, NULL, &starved, &s, &rep);
    CHECK(rc == AIM_ERR_CONVERGE && rep.unconverged == 1, "a starved budget returns AIM_ERR_CONVERGE (rc %d, flag %d)", (int)rc,
          (int)rep.unconverged);

    /* the monotone integrator, with no state, gives the same integrals */
    double m[3];
    rc = aim_quad_1d_mono(NULL, 0.0, 1.0, 3, 0u, NULL, NULL, fn_three, NULL, &tight, m, &rep);
    CHECK(rc == AIM_OK && fabs(m[0] - (exp(1.0) - 1.0)) < 1e-11 && fabs(m[1] - sin(10.0) / 10.0) < 1e-11 &&
              fabs(m[2] - 0.125) < 1e-11,
          "monotone integral: rc %d, %.15g %.15g %.15g", (int)rc, m[0], m[1], m[2]);

    /* Components of order 1 and 1e-3: the final test of the monotone integrator is the target its panels were accepted
     * against (one relative tolerance for the vector, no smaller than that of an integral of order one), so panels
     * that were all accepted do not add up to a failure on the small component. The exact integrals are 1 and
     * 1e-3 (2/5)((2/3)^2.5 + (1/3)^2.5). */
    const aim_quad_1d_opts mixed = {1e-12, 1e-8, 256, 20, 0, 0, NULL};
    double sc[2];
    rc = aim_quad_1d_mono(NULL, 0.0, 1.0, 2, 0u, NULL, NULL, fn_scales, NULL, &mixed, sc, &rep);
    const double exact1 = 1e-3 * 0.4 * (pow(2.0 / 3.0, 2.5) + pow(1.0 / 3.0, 2.5));
    CHECK(rc == AIM_OK && fabs(sc[0] - 1.0) < 1e-10 && fabs(sc[1] - exact1) < 1e-9,
          "mixed scales: rc %d, %.15g %.15g (exact 1 and %.15g)", (int)rc, sc[0], sc[1], exact1);

    /* a rule built from a probe integrates the function the probe describes, and smooth functions beyond it */
    int32_t n_pts = 0;
    double *xs = NULL, *ws = NULL;
    const aim_quad_1d_opts rule_opts = {1e-12, 1e-12, 64, 8, 1, 0, NULL};
    rc = aim_quad_build_rule_1d(NULL, -1.0, 2.0, 1, fn_probe, NULL, &rule_opts, &n_pts, &xs, &ws, NULL);
    CHECK(rc == AIM_OK && n_pts > 0 && xs && ws, "rule from a probe: rc %d, %d nodes", (int)rc, (int)n_pts);
    if (rc == AIM_OK && xs && ws) {
        double i_probe = 0.0, i_cubic = 0.0, i_one = 0.0;
        for (int32_t i = 0; i < n_pts; ++i) {
            i_probe += ws[i] * (1.0 + xs[i] * xs[i]) * exp(-xs[i]);
            i_cubic += ws[i] * xs[i] * xs[i] * xs[i];
            i_one += ws[i];
        }
        const double exact_probe = 2.0 * exp(1.0) - 11.0 * exp(-2.0);
        CHECK(fabs(i_probe - exact_probe) < 1e-10 && fabs(i_cubic - 3.75) < 1e-10 && fabs(i_one - 3.0) < 1e-13,
              "rule integrals: probe %.15g (exact %.15g), x^3 %.15g (3.75), total weight %.15g (3)", i_probe, exact_probe,
              i_cubic, i_one);
    }
    free(xs);
    free(ws);
}

/* ---- Lebedev rules ---- */

/* the integral over the unit sphere of x^a y^b z^c: 2 G((a+1)/2) G((b+1)/2) G((c+1)/2) / G((a+b+c+3)/2) for even
 * exponents, zero otherwise */
static double sphere_monomial(int a, int b, int c)
{
    if ((a | b | c) & 1) return 0.0;
    return 2.0 * exp(lgamma(0.5 * (a + 1)) + lgamma(0.5 * (b + 1)) + lgamma(0.5 * (c + 1)) - lgamma(0.5 * (a + b + c + 3)));
}

static double worst_monomial_error(const double *d3, const double *w, int32_t n, int degree, int exhaustive)
{
    double worst = 0.0;
    for (int a = 0; a <= degree; a += 2) {
        for (int b = 0; a + b <= degree; b += 2) {
            for (int c = 0; a + b + c <= degree; c += 2) {
                if (!exhaustive && !((a == degree) || (b == degree) || (c == degree) ||
                                     (a + b + c == degree && (a % 4 == 0)) || (a == b && b == c))) continue;
                double acc = 0.0;
                for (int32_t i = 0; i < n; ++i) {
                    acc += w[i] * pow(d3[3 * i], a) * pow(d3[3 * i + 1], b) * pow(d3[3 * i + 2], c);
                }
                const double ex = sphere_monomial(a, b, c);
                worst = fmax(worst, fabs(acc - ex) / fmax(ex, 1e-300) * (ex > 1e-300 ? 1.0 : 0.0));
                if (!(ex > 1e-300)) worst = fmax(worst, fabs(acc));
            }
        }
    }
    return worst;
}

static void test_lebedev(void)
{
    static const int32_t degrees[] = {3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 35, 41, 47, 53, 59, 65,
                                      71, 77, 83, 89, 95, 101, 107, 113, 119, 125, 131};
    int32_t previous = 0;
    for (size_t k = 0; k < sizeof(degrees) / sizeof(degrees[0]); ++k) {
        const int32_t L = degrees[k];
        const int32_t n = aim_lebedev_select_for_degree(L, 1);
        CHECK(n >= previous, "degree %d: %d points, fewer than the %d of the lower degree", (int)L, (int)n, (int)previous);
        CHECK(aim_lebedev_select_count(n, 1) == n, "degree %d: the rule of %d points is its own selection", (int)L, (int)n);
        previous = n;
        double *d3 = NULL, *w = NULL;
        int32_t np = 0;
        CHECK(aim_lebedev_sphere(n, 1, &d3, &w, &np) == AIM_OK && np == n && d3 && w, "degree %d: the rule of %d points", (int)L,
              (int)n);
        if (!d3 || !w) continue;
        double sum = 0.0, norm_err = 0.0;
        int positive = 1;
        for (int32_t i = 0; i < np; ++i) {
            sum += w[i];
            if (!(w[i] > 0.0)) positive = 0;
            norm_err = fmax(norm_err, fabs(d3[3 * i] * d3[3 * i] + d3[3 * i + 1] * d3[3 * i + 1] + d3[3 * i + 2] * d3[3 * i + 2] - 1.0));
        }
        CHECK(positive && fabs(sum - 4.0 * AIM_PI) < 1e-12 && norm_err < 1e-14,
              "degree %d: positive weights %d, total weight %.15g (4 pi), points on the unit sphere to %.2e", (int)L, positive, sum,
              norm_err);
        const double worst = worst_monomial_error(d3, w, np, (int)L, L <= 29);
        CHECK(worst < 1e-12, "degree %d (%d points): the worst monomial of degree <= %d is wrong by %.3e relative", (int)L, (int)np,
              (int)L, worst);
        free(d3);
        free(w);
    }
    /* the rules with negative weights come only where positive weights are not asked for */
    double *d3 = NULL, *w = NULL;
    int32_t np = 0;
    CHECK(aim_lebedev_select_count(74, 1) != 74 && aim_lebedev_select_count(230, 1) != 230 &&
              aim_lebedev_select_count(266, 1) != 266 && aim_lebedev_select_count(74, 0) == 74 &&
              aim_lebedev_select_count(230, 0) == 230 && aim_lebedev_select_count(266, 0) == 266,
          "the 74, 230 and 266 point rules carry negative weights and are selected only without positive_only");
    CHECK(aim_lebedev_sphere(74, 0, &d3, &w, &np) == AIM_OK && np == 74, "the 74 point rule");
    if (w) {
        double sum = 0.0;
        int negative = 0;
        for (int32_t i = 0; i < np; ++i) {
            sum += w[i];
            if (w[i] < 0.0) negative = 1;
        }
        CHECK(negative && fabs(sum - 4.0 * AIM_PI) < 1e-12, "the 74 point rule has a negative weight (%d) and total weight 4 pi (%.15g)",
              negative, sum);
    }
    free(d3);
    free(w);
    CHECK(aim_lebedev_sphere(6, 1, NULL, &w, &np) == AIM_ERR_ARG, "NULL output is refused");
}

/* ---- unit-speed gradient flow ---- */

typedef struct { double a; } aniso_model;

/* rho = exp(-(x^2 + a y^2 + z^2) / 2): the flow lines of grad rho are y = C x^a */
static int32_t aniso_jet(void *user, const double xyz[3], int32_t order, double *val, double grad[3], double hess[9])
{
    const double a = ((const aniso_model *)user)->a;
    const double rho = exp(-0.5 * (xyz[0] * xyz[0] + a * xyz[1] * xyz[1] + xyz[2] * xyz[2]));
    const double k[3] = {1.0, a, 1.0};
    if (val) *val = rho;
    if (grad) for (int i = 0; i < 3; ++i) grad[i] = -rho * k[i] * xyz[i];
    if (order >= 2 && hess) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) hess[3 * i + j] = rho * k[i] * k[j] * xyz[i] * xyz[j] - ((i == j) ? rho * k[i] : 0.0);
        }
    }
    return AIM_OK;
}

static double ode_lateral_deviation(double pos_tol, int *monotone, int *steps_out)
{
    aniso_model model = {4.0};
    const aim_ode3_problem prob = {aniso_jet, NULL, &model, +1, 1e-13};
    const aim_ode3_ctrl ctrl = {pos_tol, 0.0, 0.25, 1e-9, 0.1, 64.0 * DBL_EPSILON, 64.0 * DBL_EPSILON, 3.0, 3, 2, 0, 1, 0};
    double x[3] = {1.2, 0.8, 0.0}, rho = 0.0, g[3], gn = 0.0, u[3], h = 0.02;
    aniso_jet(&model, x, 1, &rho, g, NULL);
    gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
    for (int i = 0; i < 3; ++i) u[i] = g[i] / gn;
    const double c = x[1] / pow(x[0], 4.0);
    int32_t rej = 0, rleft = 0;
    double worst = 0.0;
    int steps = 0;
    *monotone = 1;
    while (x[0] > 0.15 && steps < 20000) {
        const double rho_before = rho;
        const int32_t rc = aim_ode3_advance(&prob, &ctrl, x, x, &rho, g, &gn, u, &h, &rej, &rleft, NULL, NULL, NULL, NULL);
        if (rc != AIM_OK) {
            *monotone = 0;
            break;
        }
        ++steps;
        if (rho < rho_before - 1e-14) *monotone = 0;
        const double slope = 4.0 * c * pow(x[0], 3.0);
        worst = fmax(worst, fabs(x[1] - c * pow(x[0], 4.0)) / sqrt(1.0 + slope * slope));
        worst = fmax(worst, fabs(x[2]));
    }
    *steps_out = steps;
    return worst;
}

static void test_ode(void)
{
    int mono[3], steps[3];
    const double tol[3] = {1e-4, 1e-6, 1e-8};
    double dev[3];
    for (int i = 0; i < 3; ++i) {
        dev[i] = ode_lateral_deviation(tol[i], &mono[i], &steps[i]);
        CHECK(mono[i] && steps[i] > 5 && steps[i] < 20000, "pos_tol %.0e: %d steps, density never lowered %d", tol[i], steps[i], mono[i]);
        CHECK(dev[i] < 50.0 * tol[i], "pos_tol %.0e: the path stays within %.3e of the analytic flow line y = C x^4", tol[i], dev[i]);
    }
    CHECK(dev[2] < dev[0] && steps[2] > steps[0],
          "a tighter tolerance follows the curve more closely (%.3e against %.3e) with more steps (%d against %d)", dev[2], dev[0],
          steps[2], steps[0]);
}

int main(void)
{
    test_gauss_n();
    test_adaptive();
    test_lebedev();
    test_ode();
    printf("test_quad: %d failure(s)\n", n_fail);
    return n_fail ? 1 : 0;
}
