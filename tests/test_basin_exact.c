/*
 * test_basin_exact.c -- basin integrals of the explicit ray entries against references that do not come from this
 * integrator
 *
 * Model densities (a few s Gaussians with one orbital each; not molecules).
 *
 *  - Collinear Gaussians of one common exponent: rho = exp(-b (x^2 + y^2)) f(z), so every interatomic surface is a
 *    plane z = const at a minimum of f, the basin populations are differences of error functions, and L = 0 exactly.
 *    Used in three units of length, which leave every population unchanged.
 *  - Two unequal Gaussians, 0.983589 electron on the first: the surface of revolution traced in the meridian plane and
 *    the density integrated by an independent program (two step sizes agree to the digits given). Used with the lengths
 *    scaled so that the centers are 2, 0.12, 0.044 and 0.012 bohr apart.
 *  - Three Gaussians just after a pitchfork, whose small central basin has saddles 0.0011 to 0.036 bohr from its
 *    maximum: references by the same independent surface trace.
 *  - Listed points that are no maximum must not be reported converged.
 *
 * The calls are aim_integrate_attractor_basin_ray and aim_integrate_atom_adaptive, the ray integrator itself: the
 * default entries compare it with the flow and refuse where the two disagree, which hides what the ray gives.
 *
 * Each case is its own CTest test, c_basin_exact_<case>, with the case named on the command line; with no
 * argument every case runs in turn.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(cond, ...)                      \
    do {                                      \
        if (!(cond)) {                        \
            fprintf(stderr, "FAIL: ");        \
            fprintf(stderr, __VA_ARGS__);     \
            fprintf(stderr, "\n");            \
            return 1;                         \
        }                                     \
    } while (0)

static const double pi = 3.14159265358979323846;

/* n <= 3 s Gaussians c[i] exp(-alpha[i] |r - z[i] u|^2), one orbital of occupation 1 each; a nucleus on each */
static aim_wfn *model(int n, const double *z, const double *alpha, const double *c, const double u[3])
{
    double Z[3] = {1.0, 1.0, 1.0}, X[9], occ[3] = {1.0, 1.0, 1.0}, C[9] = {0.0}, ortho = 0.0;
    int32_t center[3] = {0, 1, 2}, type[3] = {1, 1, 1}, repaired = 0, status = 0;
    for (int a = 0; a < n; ++a) {
        for (int q = 0; q < 3; ++q) X[3 * a + q] = z[a] * u[q];
        C[a * n + a] = c[a];
    }
    return aim_wfn_create_raw_prims(n, Z, X, n, center, type, NULL, alpha, n, occ, C, NULL, 0, &ortho, &repaired,
                                      &status);
}

/* ---- planar surfaces ---- */

/* f(z) = sum w exp(-b (z - z_i)^2) */
static double slope(int n, const double *w, const double *z, double b, double x)
{
    double s = 0.0;
    for (int i = 0; i < n; ++i) s -= 2.0 * b * (x - z[i]) * w[i] * exp(-b * (x - z[i]) * (x - z[i]));
    return s;
}

static double root(int n, const double *w, const double *z, double b, double lo, double hi)
{
    int rising = slope(n, w, z, b, lo) > 0.0;
    for (int it = 0; it < 200; ++it) {
        double mid = 0.5 * (lo + hi);
        if ((slope(n, w, z, b, mid) > 0.0) == rising) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

static double slab(int n, const double *w, const double *z, double b, double lo, double hi)
{
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += w[i] * 0.5 * (erf(sqrt(b) * (hi - z[i])) - erf(sqrt(b) * (lo - z[i])));
    return s * pow(pi / b, 1.5);
}

/* two unequal weights, centers 2 bohr apart, lengths times lambda with the electrons kept: two basins */
static int test_planar_pair(aim_ctx *ctx, double lambda)
{
    const double u[3] = {0.48, 0.36, 0.8};
    double z[2] = {0.0, 2.0 * lambda}, alpha[2], c[2] = {0.6, 0.45}, w[2], b = 2.0 * 0.8 / (lambda * lambda);
    for (int i = 0; i < 2; ++i) {
        c[i] *= pow(lambda, -1.5);
        alpha[i] = 0.8 / (lambda * lambda);
        w[i] = c[i] * c[i];
    }
    aim_wfn *wfn = model(2, z, alpha, c, u);
    CHECK(wfn, "planar pair: no wavefunction");
    double top0 = root(2, w, z, b, -0.5 * lambda, 0.5 * lambda);
    double top1 = root(2, w, z, b, 1.5 * lambda, 2.5 * lambda);
    double cut = root(2, w, z, b, 0.4 * lambda, 1.6 * lambda);
    double exact[2] = {slab(2, w, z, b, -40.0 * lambda, cut), slab(2, w, z, b, cut, 40.0 * lambda)};
    double att[6];
    for (int q = 0; q < 3; ++q) {
        att[q] = top0 * u[q];
        att[3 + q] = top1 * u[q];
    }
    for (int a = 0; a < 2; ++a) {
        aim_atom_result r;
        aim_basin_report rep;
        int32_t rc = aim_integrate_attractor_basin_ray(ctx, wfn, 2, att, a, 1e-5, 400000, &r, &rep);
        CHECK(rc == AIM_OK, "planar pair %g: rc=%d", lambda, rc);
        printf("planar pair, lengths x %g, basin %d: N=%.9f exact %.9f L=%.1e converged=%d\n", lambda, a, r.N,
               exact[a], r.L, rep.converged);
        /* L carries 1 / length^2 */
        CHECK(rep.converged && fabs(r.N - exact[a]) < 2e-5 && fabs(r.L) * lambda * lambda < 5e-5,
              "planar pair %g basin %d: N=%.9f exact %.9f L=%.3e", lambda, a, r.N, exact[a], r.L);
    }
    aim_wfn_destroy(wfn);
    return 0;
}

/* three equal exponents just after a pitchfork along the line: the central basin is a slab between two planes */
static int test_planar_pitchfork(aim_ctx *ctx, double delta)
{
    const double u[3] = {0.0, 0.0, 1.0};
    const double a = 0.5, b = 1.0;
    double z[3] = {-2.0, 2.0, 0.0}, alpha[3] = {a, a, a}, w[3] = {0.2, 0.2, 0.0}, c[3];
    w[2] = 2.0 * w[0] * (2.0 * b * 4.0 - 1.0) * exp(-b * 4.0) * (1.0 + delta); /* f''(0) = 0 at delta = 0 */
    for (int i = 0; i < 3; ++i) c[i] = sqrt(w[i]);
    aim_wfn *wfn = model(3, z, alpha, c, u);
    CHECK(wfn, "planar pitchfork: no wavefunction");
    double cut = root(3, w, z, b, 1e-7, 1.0), top = root(3, w, z, b, 1.0, 2.5);
    double exact = slab(3, w, z, b, -cut, cut);
    double att[9] = {0.0, 0.0, -top, 0.0, 0.0, top, 0.0, 0.0, 0.0};
    aim_atom_result r;
    aim_basin_report rep;
    int32_t rc = aim_integrate_attractor_basin_ray(ctx, wfn, 3, att, 2, 1e-5, 400000, &r, &rep);
    CHECK(rc == AIM_OK, "planar pitchfork: rc=%d", rc);
    printf("planar pitchfork delta %g (saddles at %.4g): N=%.9f exact %.9f L=%.1e converged=%d\n", delta, cut, r.N,
           exact, r.L, rep.converged);
    /* an honest refusal is acceptable here, a converged wrong number is not */
    CHECK(!rep.converged || fabs(r.N - exact) < 2e-5, "planar pitchfork %g: N=%.9f exact %.9f converged", delta, r.N,
          exact);
    aim_wfn_destroy(wfn);
    return 0;
}

/* ---- curved surfaces ---- */

static int test_unequal_pair(aim_ctx *ctx, double distance)
{
    const double u[3] = {0.0, 0.0, 1.0};
    double lambda = distance / 2.0, f = pow(lambda, -1.5);
    double z[2] = {0.0, distance}, alpha[2] = {0.8 / (lambda * lambda), 1.2 / (lambda * lambda)};
    double c[2] = {sqrt(pow(2.0 * 0.8 / pi, 1.5)) * f, sqrt(0.8 * pow(2.0 * 1.2 / pi, 1.5)) * f};
    aim_wfn *wfn = model(2, z, alpha, c, u);
    CHECK(wfn, "unequal pair: no wavefunction");
    double sum = 0.0, first = 0.0;
    int all = 1;
    for (int a = 0; a < 2; ++a) {
        aim_atom_result r;
        aim_basin_report rep;
        int32_t rc = aim_integrate_atom_adaptive(ctx, wfn, a, 1e-5, 3e-3, 400000, 0, &r, &rep);
        CHECK(rc == AIM_OK, "unequal pair %g: rc=%d", distance, rc);
        printf("unequal pair %g bohr, atom %d: N=%.7f L=%.1e converged=%d\n", distance, a, r.N, r.L, rep.converged);
        double exact = a ? 1.8 - 0.983589 : 0.983589;
        CHECK(!rep.converged || fabs(r.N - exact) < 3e-5, "unequal pair %g atom %d: N=%.7f exact %.6f converged",
              distance, a, r.N, exact);
        if (a == 0) first = r.N;
        sum += r.N;
        all &= rep.converged;
    }
    /* L is held in hartree whatever the unit of the structure; at 0.012 bohr, with energies 3e4 times those at 2 bohr,
     * the refusal that this gives is accepted */
    CHECK((all || distance < 0.02) && fabs(sum - 1.8) < 3e-5, "unequal pair %g bohr: converged=%d sum=%.7f", distance,
          all, sum);
    CHECK(fabs(first - 0.983589) < 3e-5, "unequal pair %g bohr: N=%.7f exact 0.983589", distance, first);
    aim_wfn_destroy(wfn);
    return 0;
}

/* The three-Gaussian model of tests/data/toy_nna_*.wfn at distance delta from its pitchfork, lengths times lambda,
 * the axis tilted. Entry 0: aim_integrate_attractor_basin_ray, 1: aim_integrate_atom_adaptive. */
static int test_pitchfork(aim_ctx *ctx, double delta, double lambda, double tilt_degrees, int entry, double exact)
{
    double t = tilt_degrees * pi / 180.0, u[3] = {0.8 * sin(t), 0.6 * sin(t), cos(t)};
    double c3 = 0.163229491 + 0.163181 * (delta - 0.0003), f = pow(lambda, -1.5);
    double z[3] = {-2.0 * lambda, 2.0 * lambda, 0.0};
    double alpha[3] = {0.81 / (lambda * lambda), 0.81 / (lambda * lambda), 0.2025 / (lambda * lambda)};
    double c[3] = {0.425963019 * f, 0.425963019 * f, c3 * f};
    aim_wfn *wfn = model(3, z, alpha, c, u);
    CHECK(wfn, "pitchfork: no wavefunction");
    double w0 = 0.425963019 * 0.425963019, w2 = c3 * c3, lo = 1.5, hi = 2.5; /* the outer maximum on the axis */
    for (int it = 0; it < 200; ++it) {
        double m = 0.5 * (lo + hi);
        double d = -3.24 * w0 * ((m - 2.0) * exp(-1.62 * (m - 2.0) * (m - 2.0)) +
                                 (m + 2.0) * exp(-1.62 * (m + 2.0) * (m + 2.0))) -
                   0.81 * w2 * m * exp(-0.405 * m * m);
        if (d > 0.0) lo = m; else hi = m;
    }
    double att[9] = {0.0};
    for (int q = 0; q < 3; ++q) {
        att[q] = -lo * lambda * u[q];
        att[3 + q] = lo * lambda * u[q];
    }
    aim_atom_result r;
    aim_basin_report rep;
    int32_t rc = entry == 0 ? aim_integrate_attractor_basin_ray(ctx, wfn, 3, att, 2, 1e-5, 400000, &r, &rep)
                            : aim_integrate_atom_adaptive(ctx, wfn, 2, 1e-5, 3e-3, 400000, 0, &r, &rep);
    CHECK(rc == AIM_OK, "pitchfork %g: rc=%d", delta, rc);
    printf("pitchfork delta %g, lengths x %g, tilt %g, entry %d: N=%.7f reference %.7f converged=%d\n", delta, lambda,
           tilt_degrees, entry, r.N, exact, rep.converged);
    fflush(stdout);
    CHECK(rep.converged && fabs(r.N - exact) < 3e-5, "pitchfork %g x %g: N=%.7f reference %.7f converged=%d", delta,
          lambda, r.N, exact, rep.converged);
    aim_wfn_destroy(wfn);
    return 0;
}

/* ---- listed points that are no maximum ---- */

static int test_no_maximum(aim_ctx *ctx)
{
    const double u[3] = {0.0, 0.0, 1.0};
    double z[2] = {0.0, 4.0}, alpha[2] = {0.8, 0.8}, c[2] = {0.6, 0.6};
    aim_wfn *one = model(1, z, alpha, c, u), *two = model(2, z, alpha, c, u);
    CHECK(one && two, "no-maximum models");
    aim_atom_result r;
    aim_basin_report rep;
    double on[3] = {0.0, 0.0, 0.0}, off[3] = {0.3, 0.0, 0.0};
    CHECK(aim_integrate_attractor_basin_ray(ctx, one, 1, on, 0, 1e-5, 400000, &r, &rep) == AIM_OK &&
              rep.converged,
          "one maximum, listed: converged=%d", rep.converged);
    CHECK(aim_integrate_attractor_basin_ray(ctx, one, 1, off, 0, 1e-5, 400000, &r, &rep) == AIM_OK &&
              !rep.converged,
          "a point 0.3 bohr off the only maximum: converged=%d", rep.converged);
    double lists[4][9] = {{0.3, 0.0, 0.0, 0.0, 0.0, 4.0},                                /* one entry off its maximum */
                          {0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 2.0},                 /* the bond point listed */
                          {0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 6.0, 0.0, 2.0},                 /* a point in the vacuum */
                          {0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 2e-4, 0.0, 0.0}};               /* one maximum twice */
    int count[4] = {2, 3, 3, 3};
    for (int l = 0; l < 4; ++l) {
        for (int a = 0; a < 2; ++a) {
            int32_t rc = aim_integrate_attractor_basin_ray(ctx, two, count[l], lists[l], a, 1e-4, 400000, &r,
                                                             &rep);
            CHECK(rc == AIM_OK && !rep.converged, "bad list %d, basin %d: rc=%d N=%.7f converged=%d", l, a, rc, r.N,
                  rep.converged);
        }
    }
    aim_wfn_destroy(one);
    aim_wfn_destroy(two);
    return 0;
}

/* The default single-attractor wrapper must reject a caller list whose length disagrees with the density's maxima and
 * write its outputs on every successful return. The third point is deliberately unrelated to the maxima. */
static int test_attractor_wrapper_count(aim_ctx *ctx)
{
    const double u[3] = {0.0, 0.0, 1.0};
    double z[2] = {0.0, 4.0}, alpha[2] = {0.8, 0.8}, c[2] = {0.6, 0.6};
    aim_wfn *w = model(2, z, alpha, c, u);
    CHECK(w, "attractor-wrapper model");
    const double correct[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 4.0};
    const double overlong[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 4.0, 6.0, 0.0, 0.0};
    aim_atom_result atom;
    aim_basin_report report;
    memset(&atom, 0xab, sizeof(atom));
    memset(&report, 0xab, sizeof(report));
    unsigned char atom_before[sizeof(atom)], report_before[sizeof(report)];
    memcpy(atom_before, &atom, sizeof(atom));
    memcpy(report_before, &report, sizeof(report));
    const int32_t bad_status = aim_integrate_attractor_basin(ctx, w, 3, overlong, 0, 1e-4, 400000, &atom, &report);
    CHECK(bad_status == AIM_ERR_ARG && memcmp(&atom, atom_before, sizeof(atom)) == 0 &&
              memcmp(&report, report_before, sizeof(report)) == 0,
          "overlong attractor list: rc=%d N=%.7g", (int)bad_status, atom.N);
    const int32_t good_status = aim_integrate_attractor_basin(ctx, w, 2, correct, 0, 1e-4, 400000, &atom, &report);
    CHECK((good_status == AIM_OK || good_status == AIM_ERR_CONVERGE) && isfinite(atom.N) &&
              isfinite(report.angular_error_N) && report.n_rays > 0,
          "valid attractor list must write results: rc=%d N=%.7g", (int)good_status, atom.N);
    aim_wfn_destroy(w);
    return 0;
}

int main(int argc, char **argv)
{
    /* a real size: the C runtime of MSVC stops the program (0xC0000409) for _IOLBF with size 0 */
    (void)setvbuf(stdout, NULL, _IOLBF, BUFSIZ);
    const char *only = argc > 1 ? argv[1] : NULL;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx, "context");
    int rc = 0, ran = 0;
#define CASE(label, call)                                              \
    do {                                                               \
        if (rc == 0 && (only == NULL || strcmp(only, (label)) == 0)) { \
            ++ran;                                                     \
            rc = (call);                                               \
        }                                                              \
    } while (0)
    CASE("no_maximum", test_no_maximum(ctx));
    CASE("attractor_wrapper_count", test_attractor_wrapper_count(ctx));
    CASE("planar_pair_1", test_planar_pair(ctx, 1.0));
    CASE("planar_pair_0.015625", test_planar_pair(ctx, 0.015625));
    CASE("planar_pair_8", test_planar_pair(ctx, 8.0));
    CASE("planar_pitchfork_0.001", test_planar_pitchfork(ctx, 1e-3));
    CASE("unequal_pair_2", test_unequal_pair(ctx, 2.0));
    CASE("unequal_pair_0.12", test_unequal_pair(ctx, 0.12));
    CASE("unequal_pair_0.044", test_unequal_pair(ctx, 0.044));
    CASE("unequal_pair_0.012", test_unequal_pair(ctx, 0.012));
    /* saddles 0.036 bohr from the maximum, off every fixed sample direction, the other maxima beyond 6 bohr */
    CASE("pitchfork_2.5e-4_x3.5_tilted", test_pitchfork(ctx, 2.5e-4, 3.5, 27.5, 1, 0.009175));
    CASE("pitchfork_3e-5", test_pitchfork(ctx, 3e-5, 1.0, 0.0, 0, 0.003178)); /* saddles 0.0036 bohr */
    CASE("pitchfork_3e-6", test_pitchfork(ctx, 3e-6, 1.0, 0.0, 0, 0.001005)); /* saddles 0.0011 bohr */
    CASE("pitchfork_3e-6_x10", test_pitchfork(ctx, 3e-6, 10.0, 0.0, 0, 0.001005));
#undef CASE
    aim_ctx_destroy(ctx);
    if (rc == 0 && ran == 0) {
        fprintf(stderr, "FAIL: no case named %s\n", only);
        return 1;
    }
    if (rc == 0) printf("PASS: basin integrals against independent references\n");
    return rc;
}
