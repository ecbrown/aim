/*
 * test_multipole_approx_density.c -- the multipole approximate density, and the critical-point search it seeds
 *
 * The multipole approximate density is checked against densities that it should and should not reproduce: an analytic density with angular
 * content up to l = 2 (exact derivatives), and its own derivatives against finite differences of its values. The
 * seeded search is checked against the exact search on every wavefunction file of tests/data: the same points (type,
 * rank, signature, position, density; the count of degenerate zeros that the sampling reaches may differ, and only
 * its being zero or not is compared), and the number of density calls of each recorded in the output. Two files
 * (the three-Gaussian models of toy_nna_*.wfn) have a pair of non-nuclear points that the multipole approximate density at lmax 0 does not
 * contain, persistence 4e-10 and 2e-8: the danger zone has to find them. Two others (He2 at 34 bohr and He3, default
 * floor) have a Poincare-Hopf sum of 2 and 3 because their bond points lie below the floor: the seeded search has to
 * give up and return the exact search's result, bit for bit.
 *
 * Each case is its own CTest test, c_multipole_approx_density_<case>, with the case named on the command line.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* the layouts that wolfram/AIMC.wl assumes for the report of the multipole approximate density and for a critical point */
_Static_assert(sizeof(aim_multipole_approx_density_report) == 160 && offsetof(aim_multipole_approx_density_report, n_eval_build) == 48 &&
                   offsetof(aim_multipole_approx_density_report, error_rho) == 112,
               "aim_multipole_approx_density_report: twelve int32, eight int64, six doubles");
_Static_assert(sizeof(aim_cp) == 96 && offsetof(aim_cp, rank) == 80 && offsetof(aim_cp, type) == 88,
               "aim_cp: ten doubles, then four int32");

#define MAXCP 128

/* the running maximum of a difference, which must be a number: fmax would drop one that is not */
#define ACCUM(var, expr, what)                                  \
    do {                                                        \
        const double acc_ = (expr);                             \
        CHECK(isfinite(acc_), "%s is not a number", (what));    \
        if (acc_ > (var)) (var) = acc_;                         \
    } while (0)

#define CHECK(cond, ...)                      \
    do {                                      \
        if (!(cond)) {                        \
            fprintf(stderr, "FAIL: ");        \
            fprintf(stderr, __VA_ARGS__);     \
            fprintf(stderr, "\n");            \
            return 1;                         \
        }                                     \
    } while (0)

static aim_wfn *load(const char *name)
{
    char path[1024];
    int32_t fmt = 0, rep = 0, st = 0;
    double oerr = 1.0;
    snprintf(path, sizeof(path), "%s/tests/data/%s", AIM_SOURCE_DIR, name);
    return aim_wfn_load_file(path, &fmt, &oerr, &rep, &st);
}

/* ---------------------------------------------------------------------------------------------------------------- *
 * An analytic density with angular content l <= 2: exp(-alpha r^2) times a quadratic form in x, y, z                *
 * ---------------------------------------------------------------------------------------------------------------- */

typedef struct quad_model {
    double alpha;
    double c[10]; /* 1, x, y, z, xx, xy, xz, yy, yz, zz */
} quad_model;

static const quad_model QUAD = {0.9, {2.0, 0.3, -0.2, 0.5, 0.4, 0.25, -0.3, 0.2, 0.35, 0.6}};

static int32_t quad_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3],
                         double H[9])
{
    const quad_model *m = (const quad_model *)user;
    (void)scratch;
    const double a = m->alpha, X = x[0], Y = x[1], Z = x[2];
    const double E = exp(-a * (X * X + Y * Y + Z * Z)), *c = m->c;
    const double Q = c[0] + c[1] * X + c[2] * Y + c[3] * Z + c[4] * X * X + c[5] * X * Y + c[6] * X * Z + c[7] * Y * Y +
                     c[8] * Y * Z + c[9] * Z * Z;
    *rho = E * Q;
    if (order < 2) return AIM_OK;
    const double dQ[3] = {c[1] + 2 * c[4] * X + c[5] * Y + c[6] * Z, c[2] + c[5] * X + 2 * c[7] * Y + c[8] * Z,
                          c[3] + c[6] * X + c[8] * Y + 2 * c[9] * Z};
    const double ddQ[9] = {2 * c[4], c[5], c[6], c[5], 2 * c[7], c[8], c[6], c[8], 2 * c[9]};
    const double dE[3] = {-2 * a * X * E, -2 * a * Y * E, -2 * a * Z * E};
    for (int i = 0; i < 3; ++i) g[i] = E * dQ[i] + Q * dE[i];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            const double ddE = (4 * a * a * x[i] * x[j] - (i == j ? 2 * a : 0.0)) * E;
            H[3 * i + j] = E * ddQ[3 * i + j] + dE[i] * dQ[j] + dQ[i] * dE[j] + Q * ddE;
        }
    }
    return AIM_OK;
}

/* a fixed set of points: radii from 0.05 to 4 bohr in every direction, from a linear congruential sequence */
static void points(int n, double *xyz)
{
    unsigned long s = 12345UL;
    for (int i = 0; i < n; ++i) {
        double u[3];
        for (int k = 0; k < 3; ++k) {
            s = (s * 1103515245UL + 12345UL) & 0x7fffffffUL;
            u[k] = (double)s / 2147483648.0;
        }
        const double r = 0.05 + 4.0 * u[0], z = 2.0 * u[1] - 1.0, ph = 6.283185307179586 * u[2], sn = sqrt(1.0 - z * z);
        xyz[3 * i] = r * sn * cos(ph);
        xyz[3 * i + 1] = r * sn * sin(ph);
        xyz[3 * i + 2] = r * z;
    }
}

/* lmax 2 reproduces the density, to the accuracy of the radial splines; lmax 0 and 1 cannot: the harmonics of degree 1
 * and 2 are in the density, and the build projects on the ones it has */
static int test_analytic(void)
{
    const double ctr[3] = {0.0, 0.0, 0.0};
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = quad_eval;
    src.user = (void *)&QUAD;
    src.n_centers = 1;
    src.center_xyz = ctr;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    enum { N = 1000 };
    static double xyz[3 * N];
    points(N, xyz);
    static const double tol_rho[5] = {-1.0, -1.0, 1e-4, 1e-4, 1e-4};
    static const double tol_grad[5] = {-1.0, -1.0, 5e-4, 5e-4, 5e-4};
    static const double tol_hess[5] = {-1.0, -1.0, 1e-2, 1e-2, 1e-2};
    for (int lmax = 0; lmax <= 4; ++lmax) {
        aim_multipole_approx_density_options o = {lmax, 0, 0.0, 0.0, 0.0};
        int32_t st = -99;
        aim_multipole_approx_density *c = aim_multipole_approx_density_build_source(ctx, &src, &o, &st);
        CHECK(c && st == AIM_OK, "analytic: build at lmax %d: status %d", lmax, (int)st);
        double e0 = 0.0, e1 = 0.0, e2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double rho, g[3], H[9], rc, gc[3], Hc[9];
            quad_eval((void *)&QUAD, &xyz[3 * i], 2, NULL, &rho, g, H);
            CHECK(aim_multipole_approx_density_eval(c, 1, &xyz[3 * i], 2, &rc, gc, Hc) == AIM_OK, "analytic: evaluation");
            ACCUM(e0, fabs(rho - rc), "analytic: the error of the value");
            for (int k = 0; k < 3; ++k) ACCUM(e1, fabs(g[k] - gc[k]), "analytic: the error of the gradient");
            for (int k = 0; k < 9; ++k) ACCUM(e2, fabs(H[k] - Hc[k]), "analytic: the error of the Hessian");
        }
        printf("analytic lmax %d: sup |rho err| %.2e, |grad err| %.2e, |hess err| %.2e\n", lmax, e0, e1, e2);
        if (lmax >= 2) {
            CHECK(e0 <= tol_rho[lmax] && e1 <= tol_grad[lmax] && e2 <= tol_hess[lmax],
                  "analytic: lmax %d errors %.2e %.2e %.2e above %.0e %.0e %.0e", lmax, e0, e1, e2, tol_rho[lmax],
                  tol_grad[lmax], tol_hess[lmax]);
        } else {
            CHECK(e0 > 0.05, "analytic: lmax %d cannot reproduce the l = 1 and 2 content (error %.2e)", lmax, e0);
        }
        aim_multipole_approx_density_destroy(c);
    }
    aim_ctx_destroy(ctx);
    return 0;
}

/* the derivatives of the multipole approximate density against central differences of its own values and gradients (water), and its
 * values and gradients against the density of the wavefunction: the error falls with lmax, as the density's angular
 * structure is taken up, and the bounds are those the points of the sequence show with some margin */
static int test_derivatives(aim_ctx *ctx)
{
    aim_wfn *w = load("h2o_rhf_631gs.wfx");
    CHECK(w, "derivatives: no wavefunction");
    enum { N = 150 };
    static double xyz[3 * N];
    points(N, xyz);
    for (int i = 0; i < N; ++i) { /* the sequence is centered on the origin; the oxygen is at z = 0.2217 */
        xyz[3 * i + 2] += 0.2217;
    }
    static const double bound_rho[4] = {0.3, 0.25, 0.1, 0.07};
    static const double bound_grad[4] = {25.0, 4.0, 5.0, 3.0};
    double rho_exact[N], grad_exact[3 * N];
    CHECK(aim_eval_density_batch(ctx, w, N, xyz, 1, 0, rho_exact, grad_exact, NULL, NULL, NULL, NULL) == AIM_OK, "derivatives: density");
    double previous = 1e300;
    for (int lmax = 0; lmax <= 3; ++lmax) {
        aim_multipole_approx_density_options o = {lmax, 0, 0.0, 0.0, 0.0};
        aim_multipole_approx_density *c = aim_multipole_approx_density_build_wfn(ctx, w, &o, NULL);
        CHECK(c, "derivatives: build at lmax %d", lmax);
        double er = 0.0, egrad = 0.0;
        for (int i = 0; i < N; ++i) {
            double rc, gc[3];
            CHECK(aim_multipole_approx_density_eval(c, 1, &xyz[3 * i], 1, &rc, gc, NULL) == AIM_OK, "derivatives: evaluation");
            ACCUM(er, fabs(rc - rho_exact[i]), "derivatives: the error of the value");
            for (int k = 0; k < 3; ++k) ACCUM(egrad, fabs(gc[k] - grad_exact[3 * i + k]), "derivatives: the error of the gradient");
        }
        printf("water lmax %d: sup |rho - rho~| %.3e, sup |grad rho - grad rho~| %.3e\n", lmax, er, egrad);
        CHECK(er <= bound_rho[lmax] && egrad <= bound_grad[lmax], "derivatives: lmax %d error %.3e %.3e above %.2f %.1f", lmax, er, egrad,
              bound_rho[lmax], bound_grad[lmax]);
        CHECK(er < previous, "derivatives: the error of the value does not fall from lmax %d", lmax);
        previous = er;
        double eg = 0.0, eh = 0.0;
        const double h = 1e-5;
        for (int i = 0; i < N; ++i) {
            double rho, g[3], H[9];
            CHECK(aim_multipole_approx_density_eval(c, 1, &xyz[3 * i], 2, &rho, g, H) == AIM_OK, "derivatives: evaluation");
            for (int k = 0; k < 3; ++k) {
                double xp[3] = {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]}, xm[3] = {xp[0], xp[1], xp[2]};
                xp[k] += h;
                xm[k] -= h;
                double rp, rm, gp[3], gm[3];
                aim_multipole_approx_density_eval(c, 1, xp, 1, &rp, gp, NULL);
                aim_multipole_approx_density_eval(c, 1, xm, 1, &rm, gm, NULL);
                ACCUM(eg, fabs((rp - rm) / (2 * h) - g[k]) / fmax(1e-3, fabs(g[k])), "derivatives: the difference of the gradient");
                for (int j = 0; j < 3; ++j) {
                    ACCUM(eh, fabs((gp[j] - gm[j]) / (2 * h) - H[3 * j + k]) / fmax(1e-3, fabs(H[3 * j + k])),
                          "derivatives: the difference of the Hessian");
                }
            }
        }
        printf("derivatives lmax %d: relative difference from central differences: gradient %.1e, Hessian %.1e\n", lmax, eg, eh);
        CHECK(eg < 1e-5 && eh < 1e-4, "derivatives: lmax %d gradient %.1e Hessian %.1e", lmax, eg, eh);
        aim_multipole_approx_density_destroy(c);
    }
    aim_wfn_destroy(w);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- *
 * The seeded search against the exact search                                                                        *
 * ---------------------------------------------------------------------------------------------------------------- */

static int same_point(const aim_cp *a, const aim_cp *b)
{
    const double dx = a->xyz[0] - b->xyz[0], dy = a->xyz[1] - b->xyz[1], dz = a->xyz[2] - b->xyz[2];
    return a->type == b->type && a->rank == b->rank && a->signature == b->signature &&
           sqrt(dx * dx + dy * dy + dz * dz) < 2e-5 && fabs(a->rho - b->rho) <= 1e-6 * fmax(a->rho, 1e-300) + 1e-300;
}

/* every point of one list once in the other, and the lists as long as each other */
static int same_inventory(const aim_cp *a, int32_t na, const aim_cp *b, int32_t nb)
{
    if (na != nb) return 0;
    for (int32_t i = 0; i < na; ++i) {
        int hits = 0;
        for (int32_t j = 0; j < nb; ++j) hits += same_point(&a[i], &b[j]);
        if (hits != 1) return 0;
    }
    return 1;
}

static void print_counts(const char *name, const aim_multipole_approx_density_report *e, const aim_multipole_approx_density_report *s)
{
    printf("%-26s density calls: exact search %lld; seeded %lld (build %lld, validation %lld, refinement %lld, zone %lld, fallback %lld)"
           " = %.2fx; candidates %d refined %d, found by the zone %d, pairs %d guaranteed %d matched %d, seeds refused %lld, face points refused %lld\n",
           name, (long long)e->n_eval_total, (long long)s->n_eval_total, (long long)s->n_eval_build,
           (long long)s->n_eval_validation, (long long)s->n_eval_refine, (long long)s->n_eval_zone,
           (long long)s->n_eval_fallback, (double)e->n_eval_total / (double)s->n_eval_total, s->n_candidates,
           s->n_candidates_refined, s->n_zone_found, s->n_pairs, s->n_pairs_guaranteed, s->n_pairs_matched,
           (long long)s->n_seeds_refused, (long long)s->n_face_points_refused);
}

/* The seeded search of one file at degree lmax. expect_reason: the fallback it must take (or
 * AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_NONE); min_zone: the least number of points that the zone search, not a candidate, must find;
 * saving: whether it must use fewer density calls than the exact search (not asked of the degrees whose multipole approximate densities are
 * dearer to build and sample, which save little where the density's tail is what the search spends its calls on); 2: at most a tenth
 * more (a diatomic, whose exact search takes the 16 operations of C_inf_v and has a seeded search that saves 4 to 13 percent
 * without them: the build, the validation and the refinement cost what the seeded zone search then saves) */
static int search_case(aim_ctx *ctx, const char *file, double rho_floor, int32_t lmax, int32_t expect_reason, int32_t min_zone,
                       int saving)
{
    aim_wfn *w = load(file);
    CHECK(w, "%s: no wavefunction", file);
    static aim_cp ex[MAXCP], ex2[MAXCP], sd[MAXCP];
    aim_cp_search_report rex, rex2, rsd;
    aim_multipole_approx_density_report cex, csd;
    const aim_cp_search_options so = {rho_floor, 0.0, 0, 0};
    const int32_t rc_ex = aim_search_critical_points(ctx, w, &so, MAXCP, ex, &rex);
    /* without multipole approximate density options the same search, and the count of its density calls */
    const int32_t rc_ex2 = aim_search_critical_points_multipole_approx_density(ctx, w, &so, NULL, MAXCP, ex2, &rex2, &cex);
    CHECK(rc_ex2 == rc_ex && memcmp(&rex, &rex2, sizeof(rex)) == 0 && memcmp(ex, ex2, sizeof(aim_cp) * (size_t)rex.n_written) == 0,
          "%s: no multipole approximate density options must be the exact search (rc %d, %d)", file, (int)rc_ex, (int)rc_ex2);
    CHECK(cex.used == 0 && cex.fallback == 0 && cex.n_eval_total > 0 && cex.n_eval_total == cex.n_eval_fallback,
          "%s: report of the exact search alone", file);
    const aim_multipole_approx_density_options co = {lmax, 0, 0.0, 0.0, 0.0};
    const int32_t rc_sd = aim_search_critical_points_multipole_approx_density(ctx, w, &so, &co, MAXCP, sd, &rsd, &csd);
    printf("lmax %d: ", (int)lmax);
    print_counts(file, &cex, &csd);
    CHECK(rc_sd == rc_ex, "%s: status %d against %d of the exact search", file, (int)rc_sd, (int)rc_ex);
    CHECK(csd.fallback_reason == expect_reason && csd.fallback == (expect_reason != AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_NONE) &&
              csd.used == (expect_reason == AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_NONE),
          "%s: fallback %d reason %d, expected reason %d", file, (int)csd.fallback, (int)csd.fallback_reason, (int)expect_reason);
    CHECK(csd.n_eval_total == csd.n_eval_build + csd.n_eval_validation + csd.n_eval_refine + csd.n_eval_zone + csd.n_eval_fallback,
          "%s: the counts of the phases do not add up", file);
    if (expect_reason != AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_NONE) {
        /* the exact search ran: its result, bit for bit, and its count */
        CHECK(memcmp(&rex, &rsd, sizeof(rex)) == 0 && memcmp(ex, sd, sizeof(aim_cp) * (size_t)rex.n_written) == 0,
              "%s: the fallback is not the exact search", file);
        CHECK(csd.n_eval_fallback == cex.n_eval_total, "%s: fallback count %lld against %lld", file,
              (long long)csd.n_eval_fallback, (long long)cex.n_eval_total);
    } else {
        CHECK(rsd.n_found == rex.n_found && rsd.n_written == rex.n_written && rsd.euler == rex.euler &&
                  memcmp(rsd.counts_nbrc, rex.counts_nbrc, sizeof(rex.counts_nbrc)) == 0 &&
                  (rsd.n_degenerate > 0) == (rex.n_degenerate > 0) && rsd.n_local_test_failed == rex.n_local_test_failed &&
                  rsd.status_flags == rex.status_flags,
              "%s: report differs: found %d/%d flags %d/%d degenerate %d/%d", file, (int)rsd.n_found, (int)rex.n_found,
              (int)rsd.status_flags, (int)rex.status_flags, (int)rsd.n_degenerate, (int)rex.n_degenerate);
        CHECK(same_inventory(ex, rex.n_written, sd, rsd.n_written), "%s: the seeded search lists other points", file);
        for (int32_t i = 0; i < rsd.n_written; ++i) {
            for (int32_t j = 0; j < rex.n_written; ++j) {
                if (same_point(&sd[i], &ex[j])) {
                    CHECK(sd[i].local_test_passed == ex[j].local_test_passed, "%s: local test differs at point %d", file, (int)i);
                }
            }
        }
        CHECK(csd.n_zone_found >= min_zone, "%s: the zone search found %d points, at least %d expected", file,
              (int)csd.n_zone_found, (int)min_zone);
        CHECK(csd.n_pairs_matched == csd.n_pairs_guaranteed, "%s: %d of %d guaranteed pairs matched", file,
              (int)csd.n_pairs_matched, (int)csd.n_pairs_guaranteed);
        CHECK(saving != 1 || csd.n_eval_total < cex.n_eval_total, "%s: %lld density calls, not fewer than the %lld of the exact search", file,
              (long long)csd.n_eval_total, (long long)cex.n_eval_total);
        CHECK(saving != 2 || csd.n_eval_total * 10 <= cex.n_eval_total * 11, "%s: %lld density calls, more than a tenth above the %lld of the exact search",
              file, (long long)csd.n_eval_total, (long long)cex.n_eval_total);
    }
    CHECK(csd.lmax == lmax && csd.n_candidates >= 1 && csd.error_rho > 0.0 && csd.zone_length > 0.0, "%s: report of the multipole approximate density", file);
    aim_wfn_destroy(w);
    return 0;
}

/* LiH with a floor that cuts the density tail between its points (as test_cps.c): the Poincare-Hopf sum of the
 * exact search is 2, so the seeded one gives up, and says why */
static int test_fallback_floor(aim_ctx *ctx)
{
    return search_case(ctx, "lih_rhf_631gs.wfx", 2e-7, 0, AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_SUM, 0, 0);
}

/* the same result, bit for bit, for every backend and thread count (1 against the processor count and one fewer) */
static int test_determinism(void)
{
    aim_wfn *w = load("h2o_rhf_631gs.wfx");
    CHECK(w, "determinism: no wavefunction");
    static const int32_t backend[3] = {AIM_EXEC_SERIAL, AIM_EXEC_OSTHREAD, AIM_EXEC_OPENMP};
    static const int32_t threads[3] = {1, AIM_TEST_THREAD_COUNT, AIM_TEST_THREAD_COUNT_ALT};
    static aim_cp cps[3][MAXCP];
    aim_cp_search_report rep[3];
    aim_multipole_approx_density_report crep[3];
    const aim_multipole_approx_density_options co = {1, 0, 0.0, 0.0, 0.0};
    for (int k = 0; k < 3; ++k) {
        aim_ctx *ctx = aim_ctx_create(backend[k], threads[k]);
        memset(cps[k], 0, sizeof(cps[k]));
        memset(&rep[k], 0, sizeof(rep[k]));
        memset(&crep[k], 0, sizeof(crep[k]));
        const int32_t rc = aim_search_critical_points_multipole_approx_density(ctx, w, NULL, &co, MAXCP, cps[k], &rep[k], &crep[k]);
        aim_ctx_destroy(ctx);
        CHECK(rc == AIM_OK && crep[k].used == 1, "determinism: backend %d: rc %d", (int)backend[k], (int)rc);
    }
    for (int k = 1; k < 3; ++k) {
        CHECK(memcmp(&rep[0], &rep[k], sizeof(rep[0])) == 0 && memcmp(cps[0], cps[k], sizeof(cps[0])) == 0,
              "determinism: points or report differ with %d threads", (int)threads[k]);
        CHECK(memcmp(&crep[0], &crep[k], sizeof(crep[0])) == 0, "determinism: the report of the multipole approximate density differs with %d threads",
              (int)threads[k]);
    }
    /* the multipole approximate density itself */
    aim_multipole_approx_density *c[3];
    static double v[3][40], g[3][3 * 40], H[3][9 * 40];
    double x[3 * 40];
    points(40, x);
    for (int k = 0; k < 3; ++k) {
        aim_ctx *ctx = aim_ctx_create(backend[k], threads[k]);
        c[k] = aim_multipole_approx_density_build_wfn(ctx, w, &co, NULL);
        aim_ctx_destroy(ctx);
        CHECK(c[k], "determinism: build");
        CHECK(aim_multipole_approx_density_eval(c[k], 40, x, 2, v[k], g[k], H[k]) == AIM_OK, "determinism: evaluation");
        aim_multipole_approx_density_destroy(c[k]);
    }
    for (int k = 1; k < 3; ++k) {
        CHECK(memcmp(v[0], v[k], sizeof(v[0])) == 0 && memcmp(g[0], g[k], sizeof(g[0])) == 0 && memcmp(H[0], H[k], sizeof(H[0])) == 0,
              "determinism: the values, gradients or Hessians of the multipole approximate density depend on the thread count (%d)", (int)threads[k]);
    }
    aim_wfn_destroy(w);
    return 0;
}

static int test_args(aim_ctx *ctx)
{
    aim_wfn *w = load("h2o_rhf_631gs.wfx");
    CHECK(w, "args: no wavefunction");
    aim_cp cps[MAXCP];
    aim_cp_search_report rep;
    aim_multipole_approx_density_report crep;
    aim_multipole_approx_density_options co = {0, 0, 0.0, 0.0, 0.0};
    int32_t st = 0;
    co.lmax = 17;
    CHECK(aim_search_critical_points_multipole_approx_density(ctx, w, NULL, &co, MAXCP, cps, &rep, &crep) == AIM_ERR_ARG, "args: lmax 17");
    CHECK(aim_multipole_approx_density_build_wfn(ctx, w, &co, &st) == NULL && st == AIM_ERR_ARG, "args: build, lmax 17");
    co.lmax = 0;
    co.radial_ratio = 0.5;
    CHECK(aim_multipole_approx_density_build_wfn(ctx, w, &co, &st) == NULL && st == AIM_ERR_ARG, "args: ratio 0.5");
    co.radial_ratio = 5.0;
    CHECK(aim_multipole_approx_density_build_wfn(ctx, w, &co, &st) == NULL && st == AIM_ERR_ARG, "args: ratio 5");
    co.radial_ratio = 0.0;
    CHECK(aim_multipole_approx_density_build_wfn(ctx, NULL, &co, &st) == NULL && st == AIM_ERR_ARG, "args: no wavefunction");
    CHECK(aim_search_critical_points_multipole_approx_density(ctx, NULL, NULL, &co, MAXCP, cps, &rep, &crep) == AIM_ERR_ARG, "args: search, no wavefunction");
    CHECK(aim_search_critical_points_multipole_approx_density(ctx, w, NULL, &co, MAXCP, cps, NULL, &crep) == AIM_ERR_ARG, "args: no report");
    CHECK(aim_search_critical_points_multipole_approx_density(ctx, w, NULL, &co, MAXCP, NULL, &rep, &crep) == AIM_ERR_ARG, "args: no output");
    CHECK(aim_search_critical_points_multipole_approx_density(ctx, w, NULL, &co, -1, cps, &rep, &crep) == AIM_ERR_ARG, "args: negative size");
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    CHECK(aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, &co, MAXCP, cps, &rep, &crep) == AIM_ERR_ARG, "args: empty source");
    CHECK(aim_multipole_approx_density_build_source(ctx, &src, &co, &st) == NULL && st == AIM_ERR_ARG, "args: build, empty source");
    CHECK(aim_multipole_approx_density_eval(NULL, 1, cps[0].xyz, 0, &rep.rho_floor, NULL, NULL) == AIM_ERR_ARG, "args: evaluation, no multipole approximate density");
    aim_multipole_approx_density *c = aim_multipole_approx_density_build_wfn(ctx, w, NULL, &st);
    CHECK(c && st == AIM_OK, "args: default options");
    double x[3] = {0.0, 0.0, 1.0}, rho, g[3], H[9];
    CHECK(aim_multipole_approx_density_eval(c, 1, x, 3, &rho, g, H) == AIM_ERR_ARG, "args: order 3");
    CHECK(aim_multipole_approx_density_eval(c, 1, x, 1, &rho, NULL, NULL) == AIM_ERR_ARG, "args: no gradient array");
    CHECK(aim_multipole_approx_density_eval(c, 1, x, 2, &rho, g, NULL) == AIM_ERR_ARG, "args: no Hessian array");
    x[1] = NAN;
    CHECK(aim_multipole_approx_density_eval(c, 1, x, 0, &rho, NULL, NULL) == AIM_ERR_ARG, "args: point that is not a number");
    CHECK(aim_multipole_approx_density_eval(c, 0, NULL, 0, NULL, NULL, NULL) == AIM_OK, "args: no points");
    CHECK(aim_multipole_approx_density_as_source(c, NULL) == AIM_ERR_ARG, "args: no source");
    aim_multipole_approx_density_destroy(c);
    aim_multipole_approx_density_destroy(NULL);
    aim_wfn_destroy(w);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- *
 * The search of a density source: eight Gaussians at the corners of a cube (27 critical points), with the callback    *
 * counted. The count is made with a serial context, so that no two calls overlap, and must equal the one the report  *
 * gives, in the seeded search, in the fallback and in the exact search alone.                                        *
 * ---------------------------------------------------------------------------------------------------------------- */

enum { CUBE_OK = 0, CUBE_FAIL_ALL, CUBE_FAIL_SHELLS, CUBE_FAIL_ORDER2, CUBE_FAIL_AT, CUBE_NAN_ORDER0 };

typedef struct cube_model {
    double  xyz[24];
    double  alpha;
    long    calls;
    int     count;       /* count the calls (atomically: they run on several threads at once) */
    int     mode;        /* what fails, if anything */
    int32_t code;        /* the status of a failure */
    double  fail_xyz[3]; /* for CUBE_FAIL_AT: the point at which the order 2 call fails */
} cube_model;

static int32_t cube_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double grad[3],
                         double hess[9])
{
    cube_model *m = (cube_model *)user;
    (void)scratch;
    if (m->count) AIM_TEST_COUNT(m->calls);
    if (m->mode != CUBE_OK) {
        int at_center = 0;
        for (int a = 0; a < 8; ++a) at_center |= (memcmp(x, &m->xyz[3 * a], 3 * sizeof(double)) == 0);
        if (m->mode == CUBE_FAIL_ALL) return m->code;
        if (m->mode == CUBE_FAIL_SHELLS && order == 0 && !at_center) return m->code;
        if (m->mode == CUBE_FAIL_ORDER2 && order == 2) return m->code;
        /* at the point, to 1e-9: the multipole approximate density that a search builds with the group of the density is the one
         * that a build without it samples, rotated, to rounding, so that its first point is the same to a few ulps */
        if (m->mode == CUBE_FAIL_AT && order == 2 && fabs(x[0] - m->fail_xyz[0]) <= 1e-9 && fabs(x[1] - m->fail_xyz[1]) <= 1e-9 &&
            fabs(x[2] - m->fail_xyz[2]) <= 1e-9) return m->code;
        if (m->mode == CUBE_NAN_ORDER0 && order == 0 && !at_center) {
            *rho = NAN;
            return AIM_OK;
        }
    }
    *rho = 0.0;
    if (order >= 2) {
        memset(grad, 0, 3 * sizeof(double));
        memset(hess, 0, 9 * sizeof(double));
    }
    const double k = 2.0 * m->alpha;
    for (int a = 0; a < 8; ++a) {
        double d[3], r2 = 0.0;
        for (int i = 0; i < 3; ++i) {
            d[i] = x[i] - m->xyz[3 * a + i];
            r2 += d[i] * d[i];
        }
        const double v = pow(k / 3.14159265358979323846, 1.5) * exp(-k * r2);
        *rho += v;
        if (order < 2) continue;
        for (int i = 0; i < 3; ++i) {
            grad[i] += -2.0 * k * d[i] * v;
            for (int j = 0; j < 3; ++j) hess[3 * i + j] += (4.0 * k * k * d[i] * d[j] - (i == j ? 2.0 * k : 0.0)) * v;
        }
    }
    return AIM_OK;
}

static void cube_setup(cube_model *m, aim_density_source *src)
{
    memset(m, 0, sizeof(*m));
    for (int i = 0; i < 8; ++i) {
        m->xyz[3 * i] = (i & 4) ? 1.3 : -1.3;
        m->xyz[3 * i + 1] = (i & 2) ? 1.3 : -1.3;
        m->xyz[3 * i + 2] = (i & 1) ? 1.3 : -1.3;
    }
    m->alpha = 0.6;
    m->code = AIM_ERR_RANGE;
    memset(src, 0, sizeof(*src));
    src->eval = cube_eval;
    src->user = m;
    src->n_centers = 8;
    src->center_xyz = m->xyz;
}

static int test_counts(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    cube_model m;
    aim_density_source src;
    cube_setup(&m, &src);
    m.count = 1;
    static aim_cp ex[MAXCP], sd[MAXCP];
    aim_cp_search_report rex, rsd;
    aim_multipole_approx_density_report cex, csd;
    /* the exact search alone */
    m.calls = 0;
    int32_t rc = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, NULL, MAXCP, ex, &rex, &cex);
    CHECK(rc == AIM_OK && rex.n_written == 27 && rex.euler == 1, "counts: exact search: rc %d, %d points", (int)rc, (int)rex.n_written);
    CHECK(cex.n_eval_total == m.calls, "counts: exact search counted %lld, callback called %ld", (long long)cex.n_eval_total, m.calls);
    /* the seeded search */
    const aim_multipole_approx_density_options co = {0, 0, 0.0, 0.0, 0.0};
    m.calls = 0;
    rc = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, &co, MAXCP, sd, &rsd, &csd);
    print_counts("cube of Gaussians", &cex, &csd);
    CHECK(rc == AIM_OK && csd.n_eval_total == m.calls, "counts: seeded search counted %lld, callback called %ld", (long long)csd.n_eval_total, m.calls);
    CHECK(csd.fallback == 0 && csd.used == 1 && same_inventory(ex, rex.n_written, sd, rsd.n_written), "counts: seeded search: fallback %d, other points", (int)csd.fallback);
    CHECK(csd.n_eval_total < cex.n_eval_total, "counts: the seeded search used %lld calls, the exact one %lld", (long long)csd.n_eval_total, (long long)cex.n_eval_total);
    /* a floor above the saddles and the ring points: the sum is not 1, the exact search is run after the seeded one, and
     * the calls of both are in the count */
    const aim_cp_search_options high = {0.3, 0.0, 0, 0};
    m.calls = 0;
    rc = aim_search_critical_points_multipole_approx_density_source(ctx, &src, &high, &co, MAXCP, sd, &rsd, &csd);
    CHECK(rc == AIM_ERR_CONVERGE && csd.fallback == 1 && csd.fallback_reason == AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_SUM,
          "counts: high floor: rc %d fallback %d reason %d", (int)rc, (int)csd.fallback, (int)csd.fallback_reason);
    CHECK(csd.n_eval_total == m.calls && csd.n_eval_fallback > 0 && csd.n_eval_zone > 0,
          "counts: high floor: counted %lld, callback called %ld", (long long)csd.n_eval_total, m.calls);
    /* a callback that fails: the status, and the flag of a failed source, as the exact search gives them */
    m.mode = CUBE_FAIL_ALL;
    rc = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, &co, MAXCP, sd, &rsd, &csd);
    CHECK(rc == AIM_ERR_RANGE && rsd.status_flags == AIM_CPS_SOURCE_FAILED && rsd.source_status == AIM_ERR_RANGE &&
              rsd.n_written == 0,
          "counts: failing callback: rc %d flags %d status %d", (int)rc, (int)rsd.status_flags, (int)rsd.source_status);
    aim_ctx_destroy(ctx);
    return 0;
}

/* the same cube on the threaded context: the 27 points */
static int test_source(aim_ctx *ctx)
{
    cube_model m;
    aim_density_source src;
    cube_setup(&m, &src);
    static aim_cp ex[MAXCP], sd[MAXCP];
    aim_cp_search_report rex, rsd;
    aim_multipole_approx_density_report csd;
    CHECK(aim_search_critical_points_source(ctx, &src, NULL, MAXCP, ex, &rex) == AIM_OK, "source: exact search");
    for (int lmax = 0; lmax <= 3; ++lmax) {
        const aim_multipole_approx_density_options co = {lmax, 0, 0.0, 0.0, 0.0};
        const int32_t rc = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, &co, MAXCP, sd, &rsd, &csd);
        printf("cube of Gaussians, lmax %d: %lld density calls, fallback %d, pairs %d guaranteed %d\n", lmax,
               (long long)csd.n_eval_total, (int)csd.fallback, (int)csd.n_pairs, (int)csd.n_pairs_guaranteed);
        CHECK(rc == AIM_OK && rsd.n_written == 27 && same_inventory(ex, rex.n_written, sd, rsd.n_written),
              "source: lmax %d: rc %d, %d points", lmax, (int)rc, (int)rsd.n_written);
        CHECK(csd.lmax == lmax, "source: lmax %d reported as %d", lmax, (int)csd.lmax);
    }
    /* the multipole approximate density of the cube as a density source of its own: the same evaluation, and a search that finds the 27 points of
     * the cube (the multipole approximate density of eight equal Gaussians at lmax 0 has them all) */
    {
        const aim_multipole_approx_density_options co1 = {0, 0, 0.0, 0.0, 0.0};
        int32_t st = -99;
        aim_multipole_approx_density *mad = aim_multipole_approx_density_build_source(ctx, &src, &co1, &st);
        CHECK(mad && st == AIM_OK, "source: multipole approximate density of the cube: status %d", (int)st);
        aim_density_source csrc;
        CHECK(aim_multipole_approx_density_as_source(mad, &csrc) == AIM_OK && csrc.n_centers == 8 && csrc.eval != NULL, "source: as a source");
        const double probe[3] = {0.4, -0.9, 1.1};
        double rho_a, g_a[3], H_a[9], rho_b, g_b[3], H_b[9];
        CHECK(csrc.eval(csrc.user, probe, 2, NULL, &rho_a, g_a, H_a) == AIM_OK &&
                  aim_multipole_approx_density_eval(mad, 1, probe, 2, &rho_b, g_b, H_b) == AIM_OK && rho_a == rho_b &&
                  memcmp(g_a, g_b, sizeof(g_a)) == 0 && memcmp(H_a, H_b, sizeof(H_a)) == 0,
              "source: the source and aim_multipole_approx_density_eval give different values");
        aim_cp cps[MAXCP];
        aim_cp_search_report rep;
        const int32_t rc = aim_search_critical_points_source(ctx, &csrc, NULL, MAXCP, cps, &rep);
        CHECK(rc == AIM_OK && rep.n_written == 27 && rep.euler == 1, "source: the multipole approximate density's own critical points: rc %d, %d points", (int)rc,
              (int)rep.n_written);
        aim_multipole_approx_density_destroy(mad);
    }
    /* a list that max_cps cuts off is the exact search's list cut off, with the status of a truncation */
    const aim_multipole_approx_density_options co0 = {0, 0, 0.0, 0.0, 0.0};
    aim_cp few[5];
    aim_cp_search_report rfew;
    const int32_t rc = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, &co0, 5, few, &rfew, &csd);
    CHECK(rc == AIM_ERR_RANGE && (rfew.status_flags & AIM_CPS_TRUNCATED) && rfew.n_written == 5 && rfew.n_found == 27 &&
              rfew.euler == 1,
          "source: truncation: rc %d written %d found %d", (int)rc, (int)rfew.n_written, (int)rfew.n_found);
    for (int i = 0; i < 5; ++i) {
        int in_exact = 0, repeated = 0;
        for (int j = 0; j < rex.n_written; ++j) in_exact += same_point(&few[i], &ex[j]);
        for (int j = 0; j < i; ++j) repeated += same_point(&few[i], &few[j]);
        CHECK(in_exact == 1 && repeated == 0, "source: truncation: point %d is %d times in the exact inventory, %d times before", i,
              in_exact, repeated);
    }
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- *
 * Failures of the density callback: the status and the flag that the exact search gives, and the count of calls      *
 * ---------------------------------------------------------------------------------------------------------------- */

/* the search of the cube with a callback that fails in one way, on a serial context: the status of the search is the
 * callback's (AIM_ERR_ARG for a positive one), the report says that the source failed and with which status, and the
 * calls counted are the calls made, whichever phase failed and whatever the callback returned (a callback may return
 * AIM_ERR_NOMEM: that is its status, not an allocation of the library) */
static int failure_case(aim_ctx *ctx, cube_model *m, const aim_density_source *src, const char *label, int mode,
                        int32_t code, const aim_multipole_approx_density_options *co)
{
    static aim_cp cps[MAXCP];
    aim_cp_search_report rep;
    aim_multipole_approx_density_report crep;
    memset(&rep, 0, sizeof(rep));
    memset(&crep, 0, sizeof(crep));
    m->mode = mode;
    m->code = code;
    m->calls = 0;
    const int32_t rc = aim_search_critical_points_multipole_approx_density_source(ctx, src, NULL, co, MAXCP, cps, &rep, &crep);
    m->mode = 0;
    const int32_t want = (code < 0) ? code : AIM_ERR_ARG;
    CHECK(rc == want, "failures: %s, status %d: returned %d, not %d", label, (int)code, (int)rc, (int)want);
    CHECK((rep.status_flags & AIM_CPS_SOURCE_FAILED) && rep.source_status == code && rep.n_written == 0,
          "failures: %s, status %d: flags %d, source status %d, %d points", label, (int)code, (int)rep.status_flags,
          (int)rep.source_status, (int)rep.n_written);
    CHECK(crep.n_eval_total == m->calls, "failures: %s, status %d: counted %lld calls, the callback made %ld", label, (int)code,
          (long long)crep.n_eval_total, m->calls);
    CHECK(crep.used == 0, "failures: %s: the report says that the multipole approximate density was used", label);
    return 0;
}

static int test_failures(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    cube_model m;
    aim_density_source src;
    cube_setup(&m, &src);
    m.count = 1;
    const aim_multipole_approx_density_options co = {0, 0, 0.0, 0.0, 0.0};
    /* the first point of the multipole approximate density's own critical points: the refinement of the first candidate fails there */
    {
        int32_t st = 0;
        aim_multipole_approx_density *mad = aim_multipole_approx_density_build_source(ctx, &src, &co, &st);
        CHECK(mad && st == AIM_OK, "failures: multipole approximate density");
        aim_density_source csrc;
        CHECK(aim_multipole_approx_density_as_source(mad, &csrc) == AIM_OK, "failures: as a source");
        aim_cp cps[MAXCP];
        aim_cp_search_report rep;
        CHECK(aim_search_critical_points_source(ctx, &csrc, NULL, MAXCP, cps, &rep) == AIM_OK && rep.n_written >= 2,
              "failures: critical points of the multipole approximate density");
        memcpy(m.fail_xyz, cps[0].xyz, sizeof(m.fail_xyz));
        aim_multipole_approx_density_destroy(mad);
    }
    static const int32_t codes[3] = {AIM_ERR_RANGE, AIM_ERR_NOMEM, 7};
    for (int k = 0; k < 3; ++k) {
        /* every call fails: in the exact search alone (the callback is first called in its first round of seeds) */
        if (failure_case(ctx, &m, &src, "exact search", CUBE_FAIL_ALL, codes[k], NULL) != 0) return 1;
        /* the shells of the build fail (the centers do not) */
        if (failure_case(ctx, &m, &src, "build", CUBE_FAIL_SHELLS, codes[k], &co) != 0) return 1;
        /* the gradient and the Hessian fail everywhere, which the validation is the first to ask for */
        if (failure_case(ctx, &m, &src, "validation", CUBE_FAIL_ORDER2, codes[k], &co) != 0) return 1;
        /* the refinement of the first candidate fails */
        if (failure_case(ctx, &m, &src, "refinement", CUBE_FAIL_AT, codes[k], &co) != 0) return 1;
    }
    /* a callback that gives a value that is not a number fails the build as it fails the exact search */
    m.mode = CUBE_NAN_ORDER0;
    m.calls = 0;
    aim_cp cps[MAXCP];
    aim_cp_search_report rep;
    aim_multipole_approx_density_report crep;
    CHECK(aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, &co, MAXCP, cps, &rep, &crep) == AIM_ERR_RANGE &&
              (rep.status_flags & AIM_CPS_SOURCE_FAILED) && rep.source_status == AIM_ERR_RANGE && crep.n_eval_total == m.calls,
          "failures: a value that is not a number: flags %d, counted %lld, called %ld", (int)rep.status_flags, (long long)crep.n_eval_total,
          m.calls);
    aim_ctx_destroy(ctx);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- *
 * Arguments of the source that the exact search refuses, and that the multipole approximate density must refuse as well                    *
 * ---------------------------------------------------------------------------------------------------------------- */

static int test_invalid_source(aim_ctx *ctx)
{
    aim_cp cps[MAXCP];
    aim_cp_search_report rep;
    aim_multipole_approx_density_report crep;
    const aim_multipole_approx_density_options co = {0, 0, 0.0, 0.0, 0.0};
    for (int k = 0; k < 5; ++k) {
        cube_model m;
        aim_density_source src;
        cube_setup(&m, &src);
        const double normal[3] = {0.0, 0.0, 1.0};
        switch (k) {
        case 0: src.n_extra_seeds = -1; break;
        case 1: src.n_extra_seeds = 1; src.extra_seed_xyz = NULL; break;
        case 2: src.n_mirror_planes = 1; src.mirror_point = NULL; src.mirror_normals = normal; break;
        case 3: src.n_mirror_planes = -1; break;
        default: m.xyz[5] = NAN; break;
        }
        int32_t st = 0;
        CHECK(aim_search_critical_points_source(ctx, &src, NULL, MAXCP, cps, &rep) == AIM_ERR_ARG, "invalid source %d: exact search", k);
        CHECK(aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, NULL, MAXCP, cps, &rep, &crep) == AIM_ERR_ARG,
              "invalid source %d: no multipole approximate density options", k);
        CHECK(aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, &co, MAXCP, cps, &rep, &crep) == AIM_ERR_ARG,
              "invalid source %d: seeded search", k);
        CHECK(aim_multipole_approx_density_build_source(ctx, &src, &co, &st) == NULL && st == AIM_ERR_ARG, "invalid source %d: build", k);
    }
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- *
 * Densities that the construction cannot or should not hold                                                         *
 * ---------------------------------------------------------------------------------------------------------------- */

/* rho = x^2 exp(-r^2): zero on the plane x = 0, so at a center placed on it */
static int32_t node_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3], double H[9])
{
    (void)user;
    (void)scratch;
    const double E = exp(-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])), f = x[0] * x[0];
    *rho = f * E;
    if (order < 2) return AIM_OK;
    const double fi[3] = {2.0 * x[0], 0.0, 0.0};
    for (int i = 0; i < 3; ++i) {
        const double Ei = -2.0 * x[i] * E;
        g[i] = fi[i] * E + f * Ei;
        for (int j = 0; j < 3; ++j) {
            const double fij = (i == 0 && j == 0) ? 2.0 : 0.0, Ej = -2.0 * x[j] * E;
            const double Eij = (4.0 * x[i] * x[j] - (i == j ? 2.0 : 0.0)) * E;
            H[3 * i + j] = fij * E + fi[i] * Ej + fi[j] * Ei + f * Eij;
        }
    }
    return AIM_OK;
}

/* the density at the center is zero: no multipole approximate density is built (a ratio to it is meaningless), and the search says so and
 * gives the result of the exact search */
static int test_nodal(aim_ctx *ctx)
{
    const double ctr[3] = {0.0, 0.0, 0.0};
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = node_eval;
    src.n_centers = 1;
    src.center_xyz = ctr;
    int32_t st = 0;
    for (int lmax = 0; lmax <= 2; lmax += 2) {
        const aim_multipole_approx_density_options co = {lmax, 0, 0.0, 0.0, 0.0};
        CHECK(aim_multipole_approx_density_build_source(ctx, &src, &co, &st) == NULL && st == AIM_ERR_RANGE, "nodal: lmax %d: build status %d", lmax,
              (int)st);
        static aim_cp ex[MAXCP], sd[MAXCP];
        aim_cp_search_report rex, rsd;
        aim_multipole_approx_density_report csd;
        const int32_t rc_ex = aim_search_critical_points_source(ctx, &src, NULL, MAXCP, ex, &rex);
        const int32_t rc_sd = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, &co, MAXCP, sd, &rsd, &csd);
        CHECK(rc_sd == rc_ex && csd.fallback == 1 && csd.fallback_reason == AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_BUILD && csd.used == 0 &&
                  memcmp(&rex, &rsd, sizeof(rex)) == 0 && memcmp(ex, sd, sizeof(aim_cp) * (size_t)rex.n_written) == 0,
              "nodal: lmax %d: the search did not fall back to the exact one (status %d, %d, reason %d)", lmax, (int)rc_sd, (int)rc_ex,
              (int)csd.fallback_reason);
    }
    return 0;
}

/* a callback that notes the farthest coordinate it is asked about */
typedef struct reach_model {
    double seen;
} reach_model;

static int32_t reach_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3], double H[9])
{
    reach_model *m = (reach_model *)user;
    (void)scratch;
    for (int i = 0; i < 3; ++i) m->seen = fmax(m->seen, fabs(x[i]));
    const double a = 0.001, r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2], E = exp(-a * r2);
    *rho = E;
    if (order < 2) return AIM_OK;
    for (int i = 0; i < 3; ++i) {
        g[i] = -2.0 * a * x[i] * E;
        for (int j = 0; j < 3; ++j) H[3 * i + j] = (4.0 * a * a * x[i] * x[j] - (i == j ? 2.0 * a : 0.0)) * E;
    }
    return AIM_OK;
}

/* the build asks for the density at no point farther from the center than the nearest face of the search box, and
 * builds in a box that holds only a few shells, and refuses a box smaller than its innermost shell */
static int test_box(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    const double ctr[3] = {0.0, 0.0, 0.0};
    reach_model m;
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = reach_eval;
    src.user = &m;
    src.n_centers = 1;
    src.center_xyz = ctr;
    static const double margin[3] = {0.0, 0.01, 0.001};
    for (int k = 0; k < 3; ++k) {
        for (int lmax = 0; lmax <= 4; lmax += 4) {
            m.seen = 0.0;
            const aim_multipole_approx_density_options co = {lmax, 0, 0.0, margin[k], 0.0};
            int32_t st = 0;
            aim_multipole_approx_density *c = aim_multipole_approx_density_build_source(ctx, &src, &co, &st);
            const double box = (k == 0) ? 12.0 : margin[k];
            if (k < 2) {
                CHECK(c && st == AIM_OK, "box: margin %g, lmax %d: status %d", box, lmax, (int)st);
                CHECK(m.seen <= box, "box: margin %g, lmax %d: the density was asked for at %.17g, beyond the box", box, lmax, m.seen);
                double rho, g[3], H[9];
                const double p[3] = {0.5 * box, 0.1 * box, -0.2 * box};
                CHECK(aim_multipole_approx_density_eval(c, 1, p, 2, &rho, g, H) == AIM_OK && rho > 0.0 && isfinite(g[0]) && isfinite(H[0]),
                      "box: margin %g, lmax %d: evaluation", box, lmax);
            } else {
                CHECK(c == NULL && st == AIM_ERR_RANGE, "box: margin %g is smaller than the innermost shell: status %d", box, (int)st);
            }
            aim_multipole_approx_density_destroy(c);
        }
    }
    /* a box whose face lies a hair beyond a node (the ratio is 2 and the innermost radius 1e-3, so that 0.032 is a node): the
     * last shell of the build is then a hair from the one before, and the multipole approximate density is still the multipole approximate density of the box of 0.032 */
    {
        const aim_multipole_approx_density_options base = {0, 0, 0.0, 0.032, 2.0}, nearby = {0, 0, 0.0, 0.032 * (1.0 + 1.4e-10), 2.0};
        int32_t st0 = 0, st1 = 0;
        aim_multipole_approx_density *c0 = aim_multipole_approx_density_build_source(ctx, &src, &base, &st0), *c1 = aim_multipole_approx_density_build_source(ctx, &src, &nearby, &st1);
        CHECK(c0 && c1 && st0 == AIM_OK && st1 == AIM_OK, "box: a face a hair beyond a node: build status %d, %d", (int)st0, (int)st1);
        double worst = 0.0;
        for (int i = 1; i <= 100; ++i) {
            const double p[3] = {0.0003 * i, 0.0, 0.0};
            double r0, r1, g[3], H[9];
            CHECK(aim_multipole_approx_density_eval(c0, 1, p, 2, &r0, g, H) == AIM_OK && aim_multipole_approx_density_eval(c1, 1, p, 2, &r1, g, H) == AIM_OK && r0 > 0.0,
                  "box: a face a hair beyond a node: evaluation");
            ACCUM(worst, fabs(r1 - r0) / r0, "box: the difference of the two multipole approximate densities");
        }
        CHECK(worst < 1e-5, "box: a face a hair beyond a node changes the multipole approximate density by %.2e", worst);
        aim_multipole_approx_density_destroy(c0);
        aim_multipole_approx_density_destroy(c1);
    }
    aim_ctx_destroy(ctx);
    return 0;
}

/* a point so far out that its square overflows has no values: the evaluation says so, instead of giving numbers that
 * are not numbers with the status of success */
static int test_huge(aim_ctx *ctx)
{
    const double ctr[3] = {0.0, 0.0, 0.0};
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = quad_eval;
    src.user = (void *)&QUAD;
    src.n_centers = 1;
    src.center_xyz = ctr;
    const aim_multipole_approx_density_options co = {1, 0, 0.0, 0.0, 0.0};
    int32_t st = 0;
    aim_multipole_approx_density *c = aim_multipole_approx_density_build_source(ctx, &src, &co, &st);
    CHECK(c && st == AIM_OK, "huge: build");
    double rho, g[3], H[9];
    const double far_pt[3] = {1e200, 0.0, 0.0}, mid[3] = {1e100, 1.0, 0.0};
    CHECK(aim_multipole_approx_density_eval(c, 1, far_pt, 2, &rho, g, H) == AIM_ERR_RANGE, "huge: a point at 1e200 bohr");
    CHECK(aim_multipole_approx_density_eval(c, 1, mid, 2, &rho, g, H) == AIM_OK && isfinite(rho) && isfinite(H[0]) && isfinite(g[0]),
          "huge: a point at 1e100 bohr");
    aim_multipole_approx_density_destroy(c);
    return 0;
}

/* a charge of 130.5, which the constructor of a wavefunction takes, rounds to an index one past the table of radii */
static int test_bragg(aim_ctx *ctx)
{
    static const double charges[4] = {130.5, 131.0, 200.0, 1e300};
    for (int k = 0; k < 4; ++k) {
        const double z[2] = {charges[k], 1.0}, xyz[6] = {0.0, 0.0, 0.0, 2.0, 0.0, 0.0}, alpha[2] = {1.0, 1.0}, occ[1] = {1.0},
                     coeff[2] = {1.0, 0.0};
        const int32_t centers[2] = {0, 1}, types[2] = {1, 1};
        int32_t st = 0;
        aim_wfn *w = aim_wfn_create_raw_prims(2, z, xyz, 2, centers, types, NULL, alpha, 1, occ, coeff, NULL, 0, NULL, NULL, &st);
        if (!w) continue; /* a constructor that refuses the charge is not what is tested */
        aim_multipole_approx_density *c = aim_multipole_approx_density_build_wfn(ctx, w, NULL, &st);
        CHECK(c && st == AIM_OK, "bragg: charge %g: status %d", charges[k], (int)st);
        aim_multipole_approx_density_destroy(c);
        aim_wfn_destroy(w);
    }
    return 0;
}

/* a flat but nondegenerate point initially fails the sampled test, then passes after its box is reduced */
static int32_t flat_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3], double H[9])
{
    (void)user;
    (void)scratch;
    const double a = 1e-6, b = 1e8, z = x[2], z2 = z * z;
    *rho = exp(-x[0] * x[0] - x[1] * x[1] - a * z2 - b * z2 * z2);
    if (order < 2) return AIM_OK;
    const double d[3] = {-2.0 * x[0], -2.0 * x[1], -2.0 * a * z - 4.0 * b * z * z2};
    const double dd[3] = {-2.0, -2.0, -2.0 * a - 12.0 * b * z2};
    for (int i = 0; i < 3; ++i) {
        g[i] = d[i] * (*rho);
        for (int j = 0; j < 3; ++j) H[3 * i + j] = (d[i] * d[j] + (i == j ? dd[i] : 0.0)) * (*rho);
    }
    return AIM_OK;
}

static int test_local_flag(aim_ctx *ctx)
{
    const double ctr[3] = {0.0, 0.0, 0.0};
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = flat_eval;
    src.n_centers = 1;
    src.center_xyz = ctr;
    static aim_cp ex[MAXCP], sd[MAXCP];
    aim_cp_search_report rex, rsd;
    aim_multipole_approx_density_report csd;
    const aim_multipole_approx_density_options co = {0, 0, 0.0, 0.0, 0.0};
    const int32_t rc_ex = aim_search_critical_points_source(ctx, &src, NULL, MAXCP, ex, &rex);
    const int32_t rc_sd = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, &co, MAXCP, sd, &rsd, &csd);
    CHECK(rc_ex == AIM_OK && rex.n_written == 1 && ex[0].local_test_passed == 1 && rex.n_local_test_failed == 0 &&
              !(rex.status_flags & AIM_CPS_LOCAL_TEST_FAILED),
          "local flag: the exact search adaptively certifies the flat maximum: %d points, flags %d", (int)rex.n_written,
          (int)rex.status_flags);
    CHECK(rc_sd == rc_ex && rsd.n_written == 1 && sd[0].local_test_passed == 1 && rsd.n_local_test_failed == 0 &&
              rsd.status_flags == rex.status_flags && same_inventory(ex, rex.n_written, sd, rsd.n_written),
          "local flag: the seeded search lists it with the same flag and local result (status %d, flags %d)",
          (int)rc_sd, (int)rsd.status_flags);
    return 0;
}

/* a density with a narrow bump that no center is near: the multipole approximate density, which expands about the centers, does not see it, and
 * its sampled error may not either. With the bump's center listed, the seeded search finds what the exact search finds;
 * with only the one center the outcome is printed, not asserted: a feature that no center expands is outside what the
 * multipole approximate density represents, and the report cannot be relied on to say that (the manual says to list every center). */
typedef struct bump_model {
    double c[3], beta, amp;
} bump_model;

static int32_t bump_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3], double H[9])
{
    const bump_model *m = (const bump_model *)user;
    (void)scratch;
    *rho = 0.0;
    if (order >= 2) {
        memset(g, 0, 3 * sizeof(double));
        memset(H, 0, 9 * sizeof(double));
    }
    for (int a = 0; a < 2; ++a) {
        const double b = a ? m->beta : 1.0, amp = a ? m->amp : 1.0;
        double d[3], r2 = 0.0;
        for (int i = 0; i < 3; ++i) {
            d[i] = x[i] - (a ? m->c[i] : 0.0);
            r2 += d[i] * d[i];
        }
        const double v = amp * exp(-b * r2);
        *rho += v;
        if (order < 2) continue;
        for (int i = 0; i < 3; ++i) {
            g[i] += -2.0 * b * d[i] * v;
            for (int j = 0; j < 3; ++j) H[3 * i + j] += (4.0 * b * b * d[i] * d[j] - (i == j ? 2.0 * b : 0.0)) * v;
        }
    }
    return AIM_OK;
}

static int test_hidden_bump(aim_ctx *ctx)
{
    bump_model m = {{1.0, 0.6, 0.4}, 10.0, 1.0};
    const double one[3] = {0.0, 0.0, 0.0}, two[6] = {0.0, 0.0, 0.0, 1.0, 0.6, 0.4};
    static aim_cp ex[MAXCP], sd[MAXCP];
    aim_cp_search_report rex, rsd;
    aim_multipole_approx_density_report csd;
    const aim_cp_search_options so = {0.0, 6.0, 0, 0};
    const aim_multipole_approx_density_options co = {0, 0, 0.0, 0.0, 0.0};
    for (int n = 1; n <= 2; ++n) {
        aim_density_source src;
        memset(&src, 0, sizeof(src));
        src.eval = bump_eval;
        src.user = &m;
        src.n_centers = n;
        src.center_xyz = (n == 1) ? one : two;
        const int32_t rc_ex = aim_search_critical_points_source(ctx, &src, &so, MAXCP, ex, &rex);
        const int32_t rc_sd = aim_search_critical_points_multipole_approx_density_source(ctx, &src, &so, &co, MAXCP, sd, &rsd, &csd);
        CHECK(rc_ex == AIM_OK && rex.n_written == 3 && rex.euler == 1, "bump: %d center(s): the exact search finds %d points", n,
              (int)rex.n_written);
        printf("bump, %d center(s): exact search %d points; seeded %d points, used %d, fallback %d, consistent %d\n", n, (int)rex.n_written,
               (int)rsd.n_written, (int)csd.used, (int)csd.fallback, (int)csd.multipole_approx_consistent);
        if (n == 2) {
            CHECK(rc_sd == rc_ex && same_inventory(ex, rex.n_written, sd, rsd.n_written),
                  "bump: with both centers the seeded search lists other points (status %d, %d points)", (int)rc_sd, (int)rsd.n_written);
        }
    }
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- *
 * A fallback because a guaranteed pair of the multipole approximate density has no counterpart among the points found                      *
 * ---------------------------------------------------------------------------------------------------------------- */

/* three anisotropic Gaussians (one of a family of random models: at lmax 1 the multipole approximate density has a bond point and a maximum
 * that it holds with persistence 1.57, more than twice its sampled error 0.22, and one of them is not where the
 * refinement goes); the density is a sum of w exp(-sum_i a_i (x_i - c_i)^2) */
typedef struct gmix_model {
    double c[3][3], a[3][3], w[3];
    long   calls;
} gmix_model;

static int32_t gmix_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3], double H[9])
{
    gmix_model *m = (gmix_model *)user;
    (void)scratch;
    AIM_TEST_COUNT(m->calls);
    *rho = 0.0;
    if (order >= 2) {
        memset(g, 0, 3 * sizeof(double));
        memset(H, 0, 9 * sizeof(double));
    }
    for (int k = 0; k < 3; ++k) {
        double d[3], e = 0.0;
        for (int i = 0; i < 3; ++i) {
            d[i] = x[i] - m->c[k][i];
            e += m->a[k][i] * d[i] * d[i];
        }
        const double T = m->w[k] * exp(-e);
        *rho += T;
        if (order < 2) continue;
        for (int i = 0; i < 3; ++i) {
            g[i] += -2.0 * m->a[k][i] * d[i] * T;
            for (int j = 0; j < 3; ++j) H[3 * i + j] += (4.0 * m->a[k][i] * m->a[k][j] * d[i] * d[j] - (i == j ? 2.0 * m->a[k][i] : 0.0)) * T;
        }
    }
    return AIM_OK;
}

static int test_pair_fallback(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    gmix_model m = {{{1.3931065429661438, -0.51296911178116655, -1.5914975191579446},
                     {-2.0694232198524034, -1.2932280279678918, 1.8110963992997386},
                     {-1.1034515057795578, 1.946708162767917, 1.8429102174542464}},
                    {{0.76972497147646757, 0.76972497147646757, 0.76972497147646757},
                     {1.0246151034355953, 0.75318356504958928, 1.3813572407388546},
                     {2.1834944894924329, 2.1834944894924329, 2.1834944894924329}},
                    {1.5857906581145698, 1.8602652842085512, 0.32986381381519958},
                    0};
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = gmix_eval;
    src.user = &m;
    src.n_centers = 3;
    src.center_xyz = &m.c[0][0];
    static aim_cp ex[MAXCP], sd[MAXCP];
    aim_cp_search_report rex, rsd;
    aim_multipole_approx_density_report cex, csd;
    const aim_multipole_approx_density_options co = {1, 0, 0.0, 0.0, 0.0};
    m.calls = 0;
    const int32_t rc_ex = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, NULL, MAXCP, ex, &rex, &cex);
    CHECK(rc_ex == AIM_OK && rex.euler == 1 && cex.n_eval_total == m.calls, "pair fallback: the exact search: status %d, sum %d",
          (int)rc_ex, (int)rex.euler);
    m.calls = 0;
    const int32_t rc_sd = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, &co, MAXCP, sd, &rsd, &csd);
    printf("pair fallback model: density calls: exact search %lld; seeded %lld (build %lld, validation %lld, refinement %lld, zone %lld, "
           "fallback %lld); pairs %d guaranteed %d matched %d\n",
           (long long)cex.n_eval_total, (long long)csd.n_eval_total, (long long)csd.n_eval_build, (long long)csd.n_eval_validation,
           (long long)csd.n_eval_refine, (long long)csd.n_eval_zone, (long long)csd.n_eval_fallback, (int)csd.n_pairs,
           (int)csd.n_pairs_guaranteed, (int)csd.n_pairs_matched);
    CHECK(csd.fallback == 1 && csd.fallback_reason == AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_PAIR && csd.used == 0 &&
              csd.n_pairs_guaranteed > csd.n_pairs_matched,
          "pair fallback: fallback %d, reason %d, pairs %d guaranteed %d matched %d (the model no longer falls back for this reason)",
          (int)csd.fallback, (int)csd.fallback_reason, (int)csd.n_pairs, (int)csd.n_pairs_guaranteed, (int)csd.n_pairs_matched);
    CHECK(rc_sd == rc_ex && memcmp(&rex, &rsd, sizeof(rex)) == 0 && memcmp(ex, sd, sizeof(aim_cp) * (size_t)rex.n_written) == 0,
          "pair fallback: the result is not the exact search's");
    CHECK(csd.n_eval_total == m.calls && csd.n_eval_fallback == cex.n_eval_total && csd.n_eval_zone > 0,
          "pair fallback: counted %lld, called %ld, fallback %lld against %lld", (long long)csd.n_eval_total, m.calls,
          (long long)csd.n_eval_fallback, (long long)cex.n_eval_total);
    aim_ctx_destroy(ctx);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- *
 * Random models: sums of anisotropic Gaussians, the seeded search against the exact search                           *
 *                                                                                                                    *
 * For each model the exact search (default rounds), and the seeded search at lmax 0 and 1. A seeded search that does  *
 * not fall back must list every point that the exact search lists; one that falls back must give the exact search's   *
 * result, bit for bit. The counts of density calls and of fallbacks are printed: `test_multipole_approx_density_c random 600` runs the *
 * sweep that the manual quotes (the default is a short one).                                                         *
 * ---------------------------------------------------------------------------------------------------------------- */

#define RMAXK 8

typedef struct rmodel {
    int    K;
    double c[RMAXK][3], a[RMAXK][3], w[RMAXK];
} rmodel;

static int32_t rmodel_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3], double H[9])
{
    const rmodel *m = (const rmodel *)user;
    (void)scratch;
    *rho = 0.0;
    if (order >= 1 && g) memset(g, 0, 3 * sizeof(double));
    if (order >= 2 && H) memset(H, 0, 9 * sizeof(double));
    for (int k = 0; k < m->K; ++k) {
        double d[3], e = 0.0;
        for (int i = 0; i < 3; ++i) {
            d[i] = x[i] - m->c[k][i];
            e += m->a[k][i] * d[i] * d[i];
        }
        const double T = m->w[k] * exp(-e);
        *rho += T;
        if (order < 1 || !g) continue;
        for (int i = 0; i < 3; ++i) {
            g[i] += -2.0 * m->a[k][i] * d[i] * T;
        }
        if (order < 2 || !H) continue;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) H[3 * i + j] += (4.0 * m->a[k][i] * m->a[k][j] * d[i] * d[j] - (i == j ? 2.0 * m->a[k][i] : 0.0)) * T;
        }
    }
    return AIM_OK;
}

static double rnd01(unsigned long long *s)
{
    *s ^= *s >> 12;
    *s ^= *s << 25;
    *s ^= *s >> 27;
    return (double)((*s * 2685821657736338717ULL) >> 11) / 9007199254740992.0;
}

/* every point of a in b */
static int included(const aim_cp *a, int32_t na, const aim_cp *b, int32_t nb)
{
    for (int32_t i = 0; i < na; ++i) {
        int found = 0;
        for (int32_t j = 0; j < nb && !found; ++j) found = same_point(&a[i], &b[j]);
        if (!found) return 0;
    }
    return 1;
}

static int test_random(aim_ctx *ctx, int n_models)
{
    static aim_cp ex[512], sd[512];
    long silent = 0, fb_differs = 0, n_fb[2][4] = {{0, 0, 0, 0}, {0, 0, 0, 0}}, n_run = 0;
    double calls_exact = 0.0, calls_seed[2] = {0.0, 0.0}, worst[2] = {0.0, 0.0};
    for (int cs = 0; cs < n_models; ++cs) {
        unsigned long long st = (5000ULL + (unsigned long long)cs) * 0x9E3779B97F4A7C15ULL + 88172645463325252ULL;
        for (int k = 0; k < 5; ++k) (void)rnd01(&st);
        rmodel m;
        memset(&m, 0, sizeof(m));
        m.K = 2 + (int)(rnd01(&st) * 7.0);
        if (m.K > RMAXK) m.K = RMAXK;
        const double box = 1.5 + 2.5 * rnd01(&st);
        for (int k = 0; k < m.K; ++k) {
            for (int i = 0; i < 3; ++i) m.c[k][i] = (2.0 * rnd01(&st) - 1.0) * box;
            const double iso = 0.4 + 2.2 * rnd01(&st), aniso = rnd01(&st) < 0.5 ? 0.0 : 0.8;
            for (int i = 0; i < 3; ++i) m.a[k][i] = iso * (1.0 + aniso * (2.0 * rnd01(&st) - 1.0));
            m.w[k] = 0.3 + 1.7 * rnd01(&st);
        }
        aim_density_source src;
        memset(&src, 0, sizeof(src));
        src.eval = rmodel_eval;
        src.user = &m;
        src.n_centers = m.K;
        double ctr[3 * RMAXK];
        for (int k = 0; k < m.K; ++k) memcpy(&ctr[3 * k], m.c[k], 3 * sizeof(double));
        src.center_xyz = ctr;
        aim_cp_search_report rex;
        aim_multipole_approx_density_report cex;
        const int32_t rc_ex = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, NULL, 512, ex, &rex, &cex);
        if (rc_ex != AIM_OK && rc_ex != AIM_ERR_CONVERGE) continue;
        ++n_run;
        calls_exact += (double)cex.n_eval_total;
        for (int k = 0; k < 2; ++k) {
            const aim_multipole_approx_density_options co = {k, 0, 0.0, 0.0, 0.0};
            aim_cp_search_report rsd;
            aim_multipole_approx_density_report csd;
            const int32_t rc = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, &co, 512, sd, &rsd, &csd);
            CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "random: model %d, lmax %d: status %d", cs, k, (int)rc);
            calls_seed[k] += (double)csd.n_eval_total;
            const double ratio = (double)csd.n_eval_total / (double)cex.n_eval_total;
            if (ratio > worst[k]) worst[k] = ratio;
            if (csd.fallback) {
                ++n_fb[k][csd.fallback_reason];
                if (!(rc == rc_ex && memcmp(&rex, &rsd, sizeof(rex)) == 0 && memcmp(ex, sd, sizeof(aim_cp) * (size_t)rex.n_written) == 0)) {
                    ++fb_differs;
                }
            } else if (!included(ex, rex.n_written, sd, rsd.n_written)) {
                ++silent;
                printf("random: model %d, lmax %d: the seeded search lacks points of the exact search without a fallback\n", cs, k);
            }
        }
    }
    printf("random models: %ld searched; exact search %.0f density calls\n", n_run, calls_exact);
    for (int k = 0; k < 2; ++k) {
        printf("  lmax %d: seeded %.0f calls (%.2fx fewer in all), the worst search %.2fx the exact one's; fallbacks %ld (sum %ld, pair %ld, build %ld)\n",
               k, calls_seed[k], calls_exact / (calls_seed[k] > 0.0 ? calls_seed[k] : 1.0), worst[k], n_fb[k][1] + n_fb[k][2] + n_fb[k][3],
               n_fb[k][2], n_fb[k][3], n_fb[k][1]);
    }
    CHECK(silent == 0, "random: %ld seeded searches without a fallback lack points of the exact search", silent);
    CHECK(fb_differs == 0, "random: %ld fallbacks differ from the exact search", fb_differs);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- *
 * The join of the exponential tail                                                                                  *
 * ---------------------------------------------------------------------------------------------------------------- */

/* The last radial node of a density that does not fall below the stopping level lies on the face of the box, at
 * `margin` from the single center. The multipole approximate density is continuous there; at lmax 0 its gradient is as well (the slope of the
 * log of the l = 0 function is carried on); with harmonics above 0 the ratios stay at their last values beyond the
 * node, so their slopes jump, and the gradient with them (documented, so not asserted here). */
static int test_tail(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    const double ctr[3] = {0.0, 0.0, 0.0};
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = quad_eval;
    src.user = (void *)&QUAD;
    src.n_centers = 1;
    src.center_xyz = ctr;
    const double margin = 1.0, u[3] = {0.6, -0.48, 0.64}; /* a unit vector */
    for (int lmax = 0; lmax <= 2; ++lmax) {
        const aim_multipole_approx_density_options co = {lmax, 0, 0.0, margin, 0.0};
        int32_t st = 0;
        aim_multipole_approx_density *c = aim_multipole_approx_density_build_source(ctx, &src, &co, &st);
        CHECK(c && st == AIM_OK, "tail: lmax %d: build, status %d", lmax, (int)st);
        double xl[3], xr[3], rl, rr, gl[3], gr[3], H[9];
        for (int i = 0; i < 3; ++i) {
            xl[i] = (margin - 1e-7) * u[i];
            xr[i] = (margin + 1e-7) * u[i];
        }
        CHECK(aim_multipole_approx_density_eval(c, 1, xl, 2, &rl, gl, H) == AIM_OK && aim_multipole_approx_density_eval(c, 1, xr, 2, &rr, gr, H) == AIM_OK,
              "tail: lmax %d: evaluation", lmax);
        const double gn = sqrt(gl[0] * gl[0] + gl[1] * gl[1] + gl[2] * gl[2]);
        const double dg = sqrt((gl[0] - gr[0]) * (gl[0] - gr[0]) + (gl[1] - gr[1]) * (gl[1] - gr[1]) + (gl[2] - gr[2]) * (gl[2] - gr[2]));
        printf("tail, lmax %d: value %.9g to %.9g, gradient jump %.2e of %.3e\n", lmax, rl, rr, dg, gn);
        CHECK(rl > 0.0 && fabs(rr - rl) <= 1e-6 * rl, "tail: lmax %d: the value jumps from %.12g to %.12g", lmax, rl, rr);
        if (lmax == 0) CHECK(dg <= 1e-5 * gn, "tail: lmax 0: the gradient jumps by %.3e of %.3e", dg, gn);
        aim_multipole_approx_density_destroy(c);
    }
    aim_ctx_destroy(ctx);
    return 0;
}

static int test_persistence_superbasins(aim_ctx *ctx)
{
    /* 2 dominant core attractors at x = +-2.0, plus 2 shallow field ripples at x = +-0.85 */
    rmodel m;
    memset(&m, 0, sizeof(m));
    m.K = 4;
    const double xs[4] = {-3.0, 3.0, -0.8, 0.8};
    const double ws[4] = {4.0, 4.0, 0.5, 0.5};
    const double as[4] = {1.5, 1.5, 6.0, 6.0};
    for (int k = 0; k < 4; ++k) {
        m.c[k][0] = xs[k]; m.c[k][1] = 0.0; m.c[k][2] = 0.0;
        m.w[k] = ws[k];
        m.a[k][0] = m.a[k][1] = m.a[k][2] = as[k];
    }
    double ctr[12];
    for (int k = 0; k < 4; ++k) memcpy(&ctr[3 * k], m.c[k], 3 * sizeof(double));
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = rmodel_eval;
    src.user = &m;
    src.n_centers = 4;
    src.center_xyz = ctr;

    aim_multipole_approx_density_options co = {4, 0, 0.0, 0.0, 0.0};
    aim_cp cps[32];
    aim_cp_search_report rep;
    aim_multipole_approx_density_report crep;
    int32_t rc = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, &co, 32, cps, &rep, &crep);
    CHECK(rc == AIM_OK && rep.counts_nbrc[0] == 4, "persistence model: rc=%d nmax=%d", (int)rc, (int)rep.counts_nbrc[0]);

    aim_persistence_peak peaks[16];
    aim_persistence_report prep;
    rc = aim_persistence_superbasins(
        ctx, &src, NULL, &co, NULL, rep.n_written, cps, 1e-4, 0.0, 16, peaks, &prep);
    printf("persistence fine: rc=%d cons=%d peaks=%d superbasin maxima=%d folded=%d\n",
           (int)rc, (int)prep.graph_consistent, (int)prep.n_peaks, (int)prep.n_superbasin_maxima, (int)prep.n_folded_ripples);
    for (int32_t j = 0; j < prep.n_peaks; ++j) {
        printf("  pk %d: xyz=(%.3f,%.3f,%.3f) rho=%.4f pers=%.4f parent=%d saddle=%d superbasin maximum=%d\n",
               (int)j, peaks[j].xyz[0], peaks[j].xyz[1], peaks[j].xyz[2], peaks[j].rho, peaks[j].persistence,
               (int)peaks[j].parent_peak, (int)peaks[j].saddle_cp_index, (int)peaks[j].superbasin_maximum_peak);
    }
    CHECK(rc == AIM_OK && prep.n_peaks == 4 && prep.n_superbasin_maxima == 4 && prep.n_folded_ripples == 0,
          "persistence fine tol: peaks=%d superbasin maxima=%d folded=%d",
          (int)prep.n_peaks, (int)prep.n_superbasin_maxima, (int)prep.n_folded_ripples);

    rc = aim_persistence_superbasins(
        ctx, &src, NULL, &co, NULL, rep.n_written, cps, 1.0, 0.0, 16, peaks, &prep);
    printf("persistence fold: rc=%d cons=%d peaks=%d superbasin maxima=%d folded=%d\n",
           (int)rc, (int)prep.graph_consistent, (int)prep.n_peaks, (int)prep.n_superbasin_maxima, (int)prep.n_folded_ripples);
    CHECK(rc == AIM_OK && prep.graph_consistent == 1 && prep.n_peaks == 4 &&
              prep.n_superbasin_maxima == 2 && prep.n_folded_ripples == 2,
          "persistence folded ripples: rc=%d cons=%d superbasin maxima=%d folded=%d",
          (int)rc, (int)prep.graph_consistent, (int)prep.n_superbasin_maxima, (int)prep.n_folded_ripples);
    for (int32_t j = 0; j < prep.n_peaks; ++j) {
        if (!peaks[j].is_superbasin_maximum) {
            int32_t m_idx = peaks[j].superbasin_maximum_peak;
            CHECK(m_idx >= 0 && m_idx < prep.n_peaks && peaks[m_idx].is_superbasin_maximum == 1 &&
                      peaks[j].saddle_cp_index >= 0 && peaks[j].xyz[0] * peaks[m_idx].xyz[0] > 0.0,
                  "ripple peak %d (x=%.3f) did not connect to same-side superbasin maximum %d (x=%.3f)",
                  (int)j, peaks[j].xyz[0], (int)m_idx, m_idx >= 0 ? peaks[m_idx].xyz[0] : 0.0);
        }
    }
    return 0;
}

static int test_superbasin_pair_op(aim_ctx *ctx)
{
    aim_wfn *w = load("h2o_rhf_631gs.wfx");
    aim_multipole_approx_density_options co = {3, 0, 0.0, 0.0, 0.0};
    aim_basin_flow_options fo = {1e-8, 1e-6, 1e-3, 128, 256};
    aim_superbasin_op_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.op_kind = AIM_PAIR_OP_COULOMB;
    opt.persistence_tol = 1e-3;
    opt.atom_capture_bohr = 0.35;
    opt.compute_exact = 1;
    opt.approx_options = &co;
    opt.flow_options = &fo;

    aim_superbasin_op_pair pairs[8];
    int32_t n_sb = 0, n_pairs = 0;
    int32_t rc = aim_superbasin_pair_operator(ctx, w, NULL, &opt, 8, pairs, &n_sb, &n_pairs);
    CHECK(rc == AIM_OK && n_sb == 3 && n_pairs == 6,
          "superbasin Coulomb pair op: rc=%d n_sb=%d n_pairs=%d", (int)rc, (int)n_sb, (int)n_pairs);

    const aim_superbasin_op_pair *p01 = &pairs[1];
    CHECK(p01->superbasin_maximum_a == 0 && p01->superbasin_maximum_b == 1, "pair (0,1) ordering");
    const double tot_n = pairs[0].n_elec_a + pairs[3].n_elec_a + pairs[5].n_elec_a;
    CHECK(fabs(tot_n - 10.0) < 2e-2, "H2O total N=%.6f", tot_n);
    const double rel_cc = fabs(p01->approx_approx_val - p01->exact_val) / fabs(p01->exact_val);
    CHECK(isfinite(p01->approx_poisson_val) && p01->approx_poisson_val > 0.0 && rel_cc < 0.03,
          "H2O <0|1/r12|1> approx_approx=%.6f approx_poisson=%.6f exact=%.6f rel_cc=%.3e",
          p01->approx_approx_val, p01->approx_poisson_val, p01->exact_val, rel_cc);

    opt.op_kind = AIM_PAIR_OP_ERF_COULOMB;
    opt.op_param = 0.5;
    aim_superbasin_op_pair erf_pairs[8];
    rc = aim_superbasin_pair_operator(ctx, w, NULL, &opt, 8, erf_pairs, &n_sb, &n_pairs);
    CHECK(rc == AIM_OK && erf_pairs[1].exact_val < p01->exact_val && erf_pairs[1].exact_val > 0.0 &&
              fabs(erf_pairs[1].approx_approx_val - erf_pairs[1].exact_val) / erf_pairs[1].exact_val < 0.03,
          "H2O <0|erf(r/1)/r|1> approx_approx=%.6f exact=%.6f", erf_pairs[1].approx_approx_val, erf_pairs[1].exact_val);
    aim_wfn_destroy(w);

    /* NNA persistence collapse on toy_nna_0.002: with atom_capture_bohr=0.0 (center 3 is a model Gaussian,
     * not an atomic cusp), keeps 3 basins at 1e-9 (< pers=1.87e-8) and folds NNA into 2 superbasin maxima at 1e-6. */
    aim_wfn *nna = load("toy_nna_0.002.wfx");
    opt.op_kind = AIM_PAIR_OP_COULOMB;
    opt.compute_exact = 0;
    opt.atom_capture_bohr = 0.0;
    opt.persistence_tol = 1e-9;
    rc = aim_superbasin_pair_operator(ctx, nna, NULL, &opt, 8, pairs, &n_sb, &n_pairs);
    CHECK(rc == AIM_OK && n_sb == 3 && n_pairs == 6, "toy_nna fine tol: rc=%d n_sb=%d", (int)rc, (int)n_sb);
    opt.persistence_tol = 1e-6;
    rc = aim_superbasin_pair_operator(ctx, nna, NULL, &opt, 8, pairs, &n_sb, &n_pairs);
    CHECK(rc == AIM_OK && n_sb == 2 && n_pairs == 3 && fabs(pairs[1].n_elec_a + pairs[1].n_elec_b - 1.5221) < 0.05,
          "toy_nna folded NNA: rc=%d n_sb=%d Ntot=%.6f", (int)rc, (int)n_sb, pairs[1].n_elec_a + pairs[1].n_elec_b);
    aim_wfn_destroy(nna);
    return 0;
}

/* DIRAC's in-memory AIM bridge attaches its active 1-/2-RDM through
 * aim_wfn_set_active_2rdm. Exercise that same path through the two-particle
 * superbasin operator and require a nonzero cumulant contribution. */
static int test_superbasin_pair_2rdm(aim_ctx *ctx)
{
    const double z[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, -1.4, 0.0, 0.0, 1.4};
    const int32_t prim_center[2] = {0, 1};
    const int32_t prim_lxyz[6] = {0, 0, 0, 0, 0, 0};
    const double prim_exp[2] = {2.0, 2.0};
    const double overlap = exp(-2.0 * 2.8 * 2.8 / 2.0);
    const double norm = pow(4.0 / 3.14159265358979323846, 0.75);
    const double bonding = norm / sqrt(2.0 * (1.0 + overlap));
    const double antibonding = norm / sqrt(2.0 * (1.0 - overlap));
    const double mo_coeff[4] = {bonding, bonding, antibonding, -antibonding};
    const double mo_occ[2] = {1.0, 1.0};
    double ortho_err = 0.0;
    int32_t perm_repaired = 0, status = AIM_OK;
    aim_wfn *w = aim_wfn_create_raw_prims(
        2, z, xyz, 2, prim_center, NULL, prim_lxyz, prim_exp, 2, mo_occ, mo_coeff,
        NULL, 1, &ortho_err, &perm_repaired, &status);
    CHECK(w != NULL, "DIRAC 2-RDM acceptance: create H2 reference");
    if (!w) return 1;

    /* One alpha and one beta electron in orthonormal active orbitals. This
     * spin-summed determinant 2-RDM differs from its 1-RDM Hartree product. */
    const double rdm1[4] = {1.0, 0.0, 0.0, 1.0};
    const double rdm2[16] = {
        0.0, 0.0, 0.0, 1.0,
        0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0,
        1.0, 0.0, 0.0, 0.0
    };
    int32_t rc = aim_wfn_set_active_2rdm(w, 0, NULL, 2, NULL, NULL, rdm1, rdm2);
    CHECK(rc == AIM_OK, "DIRAC 2-RDM acceptance: attach active 2-RDM, rc=%d", (int)rc);
    if (rc != AIM_OK) {
        aim_wfn_destroy(w);
        return 1;
    }
    int32_t tier = AIM_XC_UNAVAILABLE;
    CHECK(aim_wfn_xc_info(w, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_EXACT_2RDM,
          "DIRAC 2-RDM acceptance: exact pair-density tier=%d", (int)tier);

    aim_multipole_approx_density_options co = {3, 0, 0.0, 0.0, 0.0};
    aim_basin_flow_options fo = {1e-8, 1e-6, 1e-3, 128, 256};
    aim_superbasin_op_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.op_kind = AIM_PAIR_OP_COULOMB;
    opt.persistence_tol = 1e-3;
    opt.atom_capture_bohr = 0.35;
    opt.compute_exact = 1;
    opt.compute_2rdm = 1;
    opt.approx_options = &co;
    opt.flow_options = &fo;
    aim_superbasin_op_pair pairs[8];
    int32_t n_sb = 0, n_pairs = 0;
    rc = aim_superbasin_pair_operator(ctx, w, NULL, &opt, 8, pairs, &n_sb, &n_pairs);
    CHECK(rc == AIM_OK && n_sb > 0 && n_pairs == n_sb * (n_sb + 1) / 2,
          "DIRAC 2-RDM acceptance: pair integral rc=%d maxima=%d pairs=%d",
          (int)rc, (int)n_sb, (int)n_pairs);
    double max_cumulant_effect = 0.0;
    for (int32_t i = 0; i < n_pairs; ++i) {
        CHECK(isfinite(pairs[i].exact_val) && isfinite(pairs[i].pair_2rdm_val),
              "DIRAC 2-RDM acceptance: pair %d values exact=%g 2-RDM=%g",
              (int)i, pairs[i].exact_val, pairs[i].pair_2rdm_val);
        const double effect = fabs(pairs[i].pair_2rdm_val - pairs[i].exact_val);
        if (effect > max_cumulant_effect) max_cumulant_effect = effect;
    }
    CHECK(max_cumulant_effect > 1e-6,
          "DIRAC 2-RDM acceptance: active cumulant changed no pair integral (max delta=%.3e)",
          max_cumulant_effect);
    aim_wfn_destroy(w);
    return 0;
}

static int test_superbasin_screened_pair(aim_ctx *ctx)
{
    const int32_t center = 0, s_shell = 0, n_prim = 1;
    const double z = 2.0, xyz[3] = {0.0, 0.0, 0.0};
    const double exponent = 1.0, coefficient = 1.0, occupation = 2.0;
    aim_wfn *wfn = aim_wfn_create_gto(1, &z, xyz, 1, &center, &s_shell, &n_prim,
        &exponent, &coefficient, 0, 1, 1, &occupation, &coefficient);
    CHECK(wfn, "screened pair: create a closed-shell s Gaussian");

    aim_basin_flow_options flow = {1e-11, 1e-6, 1e-4, 48, 64};
    const double sigma = 100.0;
    aim_superbasin_op_options opt = {0};
    opt.op_kind = AIM_PAIR_OP_ERF_COULOMB;
    opt.op_param = sigma;
    opt.atom_capture_bohr = 0.35;
    opt.compute_exact = 1;
    opt.compute_2rdm = 1;
    opt.flow_options = &flow;
    int32_t rc = aim_superbasin_pair_operator(ctx, wfn, NULL, &opt, 0, NULL, NULL, NULL);
    if (rc != AIM_ERR_UNSUPPORTED) {
        aim_wfn_destroy(wfn);
        CHECK(0, "screened pair: a bare 1-RDM does not qualify as an ordered pair (rc=%d)", (int)rc);
    }
    rc = aim_wfn_set_rhf_exchange_cumulant(wfn);
    if (rc != AIM_OK) {
        aim_wfn_destroy(wfn);
        CHECK(0, "screened pair: attach the closed-shell determinant pair (rc=%d)", (int)rc);
    }
    aim_superbasin_op_pair pair = {0};
    int32_t n_basins = 0, n_pairs = 0;
    rc = aim_superbasin_pair_operator(ctx, wfn, NULL, &opt, 1, &pair, &n_basins, &n_pairs);
    aim_wfn_destroy(wfn);

    CHECK(rc == AIM_OK && n_basins == 1 && n_pairs == 1 && fabs(pair.n_elec_a - 2.0) < 2e-4,
          "screened pair: expect one converged two-electron basin, rc=%d N=%.12g", (int)rc, pair.n_elec_a);
    /* The relative position of two unit-exponent normalized s-density samples
     * is exp(-r^2)/pi^(3/2). Its erf-screened Coulomb integral is
     * 1/sqrt(pi*(sigma^2+1/4)). Normalize by the sampled population to isolate
     * the kernel quadrature from the small radial truncation of that population. */
    const double expected = pair.n_elec_a * pair.n_elec_a /
                            sqrt(3.14159265358979323846 * (sigma * sigma + 0.25));
    CHECK(fabs(pair.exact_val / expected - 1.0) < 2e-5 &&
          fabs(2.0 * pair.pair_2rdm_val / expected - 1.0) < 2e-5,
          "screened pair: retain the finite coincident-node contribution (J=%.12g pair=%.12g expected=%.12g)",
          pair.exact_val, pair.pair_2rdm_val, expected);
    return 0;
}

int main(int argc, char **argv)
{
    (void)setvbuf(stdout, NULL, _IOLBF, BUFSIZ);
    const char *only = argc > 1 ? argv[1] : NULL;
    const int n_random = (argc > 2 && atoi(argv[2]) > 0) ? atoi(argv[2]) : 30; /* models of the case `random` */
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
    const int32_t none = AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_NONE, sum = AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_SUM;
    CASE("analytic", test_analytic());
    CASE("derivatives", test_derivatives(ctx));
    CASE("ethane", search_case(ctx, "ethane_pyscf.wfx", 0.0, 0, none, 0, 1));
    CASE("h2co", search_case(ctx, "h2co_pbe0_def2tzvp.wfx", 0.0, 0, none, 0, 1));
    CASE("h2o", search_case(ctx, "h2o_rhf_631gs.wfx", 0.0, 0, none, 0, 1));
    CASE("he2_8bohr", search_case(ctx, "he2_8bohr_631g.wfx", 0.0, 0, none, 0, 1));
    CASE("he2_34bohr", search_case(ctx, "he2_34bohr_631g.wfx", 0.0, 0, sum, 0, 0));
    CASE("he2_34bohr_floor", search_case(ctx, "he2_34bohr_631g.wfx", 1e-100, 0, none, 0, 1));
    CASE("he3_far", search_case(ctx, "he3_far_631g.wfx", 0.0, 0, sum, 0, 0));
    CASE("he3_far_floor", search_case(ctx, "he3_far_631g.wfx", 1e-100, 0, none, 0, 1));
    CASE("li2", search_case(ctx, "li2_rhf_def2tzvp.wfx", 0.0, 0, none, 0, 1));
    CASE("lif", search_case(ctx, "lif_rhf_631gd.wfx", 0.0, 0, none, 0, 2));
    CASE("lih_631gs", search_case(ctx, "lih_rhf_631gs.wfx", 0.0, 0, none, 0, 2));
    CASE("lih_def2tzvp", search_case(ctx, "lih_rhf_def2tzvp.wfx", 0.0, 0, none, 0, 2));
    CASE("tetrahedrane", search_case(ctx, "tetrahedrane_rhf_def2tzvp.wfx", 0.0, 0, none, 0, 1));
    CASE("zone_toy_0.0003", search_case(ctx, "toy_nna_0.0003.wfx", 0.0, 0, none, 2, 1));
    CASE("zone_toy_0.002", search_case(ctx, "toy_nna_0.002.wfx", 0.0, 0, none, 2, 1));
    /* degrees above 0: the multipole approximate density is negative where the density is small, and the magnitude screen must not take
     * that for a density below the floor (it did, and LiH lost its far points, the Poincare-Hopf sum staying 1) */
    CASE("lih_631gs_lmax2", search_case(ctx, "lih_rhf_631gs.wfx", 0.0, 2, none, 0, 0));
    CASE("lih_def2tzvp_lmax2", search_case(ctx, "lih_rhf_def2tzvp.wfx", 0.0, 2, none, 0, 0));
    CASE("h2o_lmax3", search_case(ctx, "h2o_rhf_631gs.wfx", 0.0, 3, none, 0, 0));
    CASE("tetrahedrane_lmax1", search_case(ctx, "tetrahedrane_rhf_def2tzvp.wfx", 0.0, 1, none, 0, 0));
    CASE("he3_far_floor_lmax1", search_case(ctx, "he3_far_631g.wfx", 1e-100, 1, none, 0, 0));
    CASE("fallback_floor", test_fallback_floor(ctx));
    CASE("determinism", test_determinism());
    CASE("args", test_args(ctx));
    CASE("counts", test_counts());
    CASE("source", test_source(ctx));
    CASE("failures", test_failures());
    CASE("invalid_source", test_invalid_source(ctx));
    CASE("nodal", test_nodal(ctx));
    CASE("box", test_box());
    CASE("huge", test_huge(ctx));
    CASE("bragg", test_bragg(ctx));
    CASE("local_flag", test_local_flag(ctx));
    CASE("hidden_bump", test_hidden_bump(ctx));
    CASE("pair_fallback", test_pair_fallback());
    CASE("tail", test_tail());
    CASE("persistence_superbasins", test_persistence_superbasins(ctx));
    CASE("superbasin_pair_op", test_superbasin_pair_op(ctx));
    CASE("superbasin_pair_2rdm", test_superbasin_pair_2rdm(ctx));
    CASE("superbasin_screened_pair", test_superbasin_screened_pair(ctx));
    CASE("random", test_random(ctx, n_random));
#undef CASE
    aim_ctx_destroy(ctx);
    CHECK(ran > 0, "no case named %s", only);
    if (rc == 0) printf("PASS: multipole approximate density and the multipole-approximate-density-seeded critical-point search (%s)\n", only ? only : "every case");
    return rc;
}
