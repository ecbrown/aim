/*
 * test_4c_fast_fields.c -- the fast exact transition-field engine against the legacy engine
 *
 * The 18 spinor-pair transition matrices of a point (aim_4c_pair_transition_fields) by the engine of aim_wfx_4c_fast.c,
 * compared element by element with the legacy dense path on the two four-component states of the tests directory that
 * the legacy path handles, at points on and off the molecular axes and from 1e-6 bohr to far field; the engine
 * policy (AIM_4C_FIELD_ENGINE: legacy, auto, fast), the unchanged results of `auto` below 512 primitives, and the twelve
 * channels of aim_4c_field_point under both engines; the double-double evaluator of the same matrices (the double engine against
 * it, its exact Hermiticity, and the policy of AIM_4C_FIELD_DD: certify, primary, off, a refused value). The heavy-element evidence (AuH: refusal of the legacy engine within
 * 0.065 bohr of the Au nucleus, agreement of the 12 channels at 24 radii, 1e-8 to 6 bohr) is in the lane report; it needs
 * a state of 827 primitives that is not part of the tree.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_fail;

/* environment variables: POSIX setenv, the CRT's _putenv_s on Windows (an empty value reads as unset, as the engine's getenv code treats it) */
#if defined(_WIN32)
static int test_setenv(const char *name, const char *value) { return _putenv_s(name, value); }
static void test_unsetenv(const char *name) { (void)_putenv_s(name, ""); }
#else
static int test_setenv(const char *name, const char *value) { return setenv(name, value, 1); }
static void test_unsetenv(const char *name) { (void)unsetenv(name); }
#endif

#define CHECK(cond, ...)                                               \
    do {                                                               \
        if (!(cond)) {                                                 \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);       \
            fprintf(stderr, __VA_ARGS__);                              \
            fputc('\n', stderr);                                       \
            g_fail = 1;                                                \
        }                                                              \
    } while (0)

/* Points around the atom `centre`: distance r along a few directions (generic, along each axis, in a coordinate plane). */
static const double k_dirs[6][3] = {
    {0.31, -0.27, 0.91}, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 1.0}, {0.0, 1.0, 1.0}};
static const double k_radii[6] = {1e-6, 1e-3, 0.05, 0.3, 1.2, 6.0};

static void point_at(const aim_wfx_4c_density *d, int atom, int dir, int radius, double x[3])
{
    const double *c = d->atom_xyz + 3 * atom;
    const double *u = k_dirs[dir];
    const double nrm = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
    for (int k = 0; k < 3; ++k) x[k] = c[k] + k_radii[radius] * u[k] / nrm;
}

/* Element-by-element comparison of the 18 matrices; the fast upper triangles are mirrored the way the caller does. */
static void compare_state(const char *label, aim_wfx_4c_density *d)
{
    aim_4c_pair_transition_basis basis;
    memset(&basis, 0, sizeof(basis));
    int32_t rc = aim_4c_pair_transition_basis_build(d, &basis);
    CHECK(rc == AIM_OK, "%s: transition basis (%d)", label, (int)rc);
    if (rc != AIM_OK) return;
    aim_4c_pair_transition_basis_prepare(&basis, SIZE_MAX);
    struct aim_4c_fast_plan *plan = NULL;
    rc = aim_4c_fast_plan_build(d, &basis, &plan);
    CHECK(rc == AIM_OK && plan != NULL, "%s: fast plan (%d) %s", label, (int)rc, aim_last_error_detail());
    struct aim_4c_fast_work *work = NULL;
    if (rc == AIM_OK) rc = aim_4c_fast_work_create(plan, &work);
    aim_4c_pair_transition_fields legacy;
    memset(&legacy, 0, sizeof(legacy));
    const int32_t rl = aim_4c_pair_transition_fields_init(d->n_active_spinors, &legacy);
    CHECK(rl == AIM_OK, "%s: legacy workspace", label);
    if (rc != AIM_OK || rl != AIM_OK) goto done;
    aim_4c_pair_transition_fields_prepare_radial(&legacy, d);
    const size_t n = (size_t)d->n_active_spinors, nn = n * n;
    aim_4c_pair_complex *fast = (aim_4c_pair_complex *)calloc(18u * nn, sizeof(*fast));
    CHECK(fast != NULL, "%s: allocation", label);
    if (!fast) goto done;
    int compared = 0, skipped = 0;
    double worst = 0.0, worst_gate = 0.0;
    for (int atom = 0; atom < d->n_atoms; ++atom) {
        for (int dir = 0; dir < 6; ++dir) {
            for (int radius = 0; radius < 6; ++radius) {
                double x[3];
                point_at(d, atom, dir, radius, x);
                const int32_t r_leg = aim_4c_pair_transition_fields_at(d, &basis, x, &legacy);
                const int32_t r_fast = aim_4c_fast_fields_at(plan, work, x, fast);
                CHECK(r_fast == AIM_OK, "%s: fast engine at atom %d dir %d r %g (%d)", label, atom, dir, k_radii[radius], (int)r_fast);
                if (r_fast != AIM_OK) continue;
                for (int f = 0; f < 18; ++f) {
                    aim_4c_pair_complex *m = fast + (size_t)f * nn;
                    /* exactly Hermitian by construction: a zero imaginary diagonal, tested before the mirror */
                    for (size_t p = 0; p < n; ++p) CHECK(m[p * n + p].im == 0.0, "%s: field %d diagonal %zu is not real (%g)", label, f, p, m[p * n + p].im);
                    for (size_t p = 0; p < n; ++p)
                        for (size_t q = p + 1u; q < n; ++q) { m[q * n + p].re = m[p * n + q].re; m[q * n + p].im = -m[p * n + q].im; }
                }
                if (r_leg != AIM_OK) { ++skipped; continue; } /* the legacy engine refused the point (its own gate) */
                ++compared;
                for (int f = 0; f < 18; ++f) {
                    const aim_4c_pair_complex *a = legacy.values + (size_t)f * nn, *b = fast + (size_t)f * nn;
                    double scale = 0.0, err = 0.0;
                    for (size_t i = 0; i < nn; ++i) {
                        const double mag = fmax(fabs(a[i].re), fabs(a[i].im));
                        if (mag > scale) scale = mag;
                        const double e = fmax(fabs(a[i].re - b[i].re), fabs(a[i].im - b[i].im));
                        if (e > err) err = e;
                        const double g = e / (256.0 * DBL_EPSILON * fmax(1.0, mag));
                        if (g > worst_gate) worst_gate = g;
                    }
                    const double rel = scale > 0.0 ? err / scale : err;
                    if (rel > worst) worst = rel;
                    CHECK(rel <= 1e-11, "%s: field %d at atom %d dir %d r %g: relative difference %.3e", label, f, atom, dir, k_radii[radius], rel);
                }
            }
        }
    }
    CHECK(compared >= 40, "%s: only %d points compared (%d refused by the legacy gate)", label, compared, skipped);
    printf("%s: %d points compared, %d refused by the legacy gate, worst relative difference %.3e, worst difference in gate units %.3e\n",
           label, compared, skipped, worst, worst_gate);
    free(fast);
done:
    aim_4c_pair_transition_fields_free(&legacy);
    aim_4c_fast_work_free(work);
    aim_4c_pair_transition_basis_free(&basis);
    if (plan) aim_4c_fast_plan_free(plan);
}

static int bitwise_equal(const double *a, const double *b, int n)
{
    return memcmp(a, b, (size_t)n * sizeof(double)) == 0;
}

/* The engine policy and the twelve channels under each engine. */
static void policy_and_channels(const char *label, aim_wfx_4c_density *d)
{
    static const char *modes[3] = {"legacy", "auto", "fast"};
    double value[3][6][AIM_4C_ALLSPACE_N_VALUES];
    double nn_val[3][6];
    int have[3] = {0, 0, 0};
    for (int m = 0; m < 3; ++m) {
        CHECK(test_setenv("AIM_4C_FIELD_ENGINE", modes[m]) == 0, "setenv");
        aim_4c_field_plan plan;
        memset(&plan, 0, sizeof(plan));
        int32_t rc = aim_4c_field_plan_init(&plan, d);
        if (rc != AIM_OK) { fprintf(stderr, "note %s: field plan under %s refused (%d)\n", label, modes[m], (int)rc); continue; }
        if (m == 0) CHECK(plan.basis.fast == NULL, "%s: legacy mode builds no fast plan", label);
        if (m == 1) CHECK(plan.basis.fast != NULL && plan.basis.fast_primary == 0, "%s: auto below 512 primitives keeps the legacy engine primary", label);
        if (m == 2) CHECK(plan.basis.fast != NULL && plan.basis.fast_primary == 1, "%s: fast mode makes the fast engine primary", label);
        aim_4c_field_workspace work;
        memset(&work, 0, sizeof(work));
        rc = aim_4c_field_workspace_init(&work, &plan);
        CHECK(rc == AIM_OK, "%s: workspace under %s", label, modes[m]);
        if (rc == AIM_OK) {
            have[m] = 1;
            for (int k = 0; k < 6; ++k) {
                double x[3];
                point_at(d, 0, k, 2 + (k % 3), x);
                rc = aim_4c_field_point(&plan, &work, x, value[m][k], &nn_val[m][k]);
                if (rc != AIM_OK) { fprintf(stderr, "note %s: field point %d under %s refused (%d)\n", label, k, modes[m], (int)rc); have[m] = 0; break; }
            }
        }
        aim_4c_field_workspace_free(&work);
        aim_4c_field_plan_free(&plan);
    }
    if (have[0] && have[1])
        for (int k = 0; k < 6; ++k)
            CHECK(bitwise_equal(value[0][k], value[1][k], AIM_4C_ALLSPACE_N_VALUES) && nn_val[0][k] == nn_val[1][k],
                  "%s: auto differs from legacy at point %d (results below 512 primitives must be unchanged to the bit)", label, k);
    if (have[0] && have[2]) {
        double worst = 0.0;
        for (int k = 0; k < 6; ++k)
            for (int c = 0; c < AIM_4C_ALLSPACE_N_VALUES; ++c) {
                const double a = value[0][k][c], b = value[2][k][c];
                const double rel = fabs(a - b) / fmax(fabs(a), 1e-12 * fmax(fabs(value[0][k][0]), 1.0));
                if (rel > worst) worst = rel;
                CHECK(rel <= 1e-9, "%s: channel %d of point %d: legacy %.15e fast %.15e", label, c, k, a, b);
            }
        printf("%s: 12 channels at 6 points, fast against legacy, worst relative difference %.3e\n", label, worst);
    }
    CHECK(test_setenv("AIM_4C_FIELD_ENGINE", "slow") == 0, "setenv");
    {
        aim_4c_field_plan plan;
        memset(&plan, 0, sizeof(plan));
        CHECK(aim_4c_field_plan_init(&plan, d) == AIM_ERR_ARG, "%s: an unknown engine name is refused", label);
        aim_4c_field_plan_free(&plan);
    }
    test_unsetenv("AIM_4C_FIELD_ENGINE");
}


/* The double-double evaluator against the double engine, and its structure. */
static void dd_vs_double(const char *label, aim_wfx_4c_density *d)
{
    aim_4c_pair_transition_basis basis;
    memset(&basis, 0, sizeof(basis));
    int32_t rc = aim_4c_pair_transition_basis_build(d, &basis);
    CHECK(rc == AIM_OK, "%s: transition basis (%d)", label, (int)rc);
    if (rc != AIM_OK) return;
    aim_4c_pair_transition_basis_prepare(&basis, SIZE_MAX);
    struct aim_4c_fast_plan *plan = NULL;
    struct aim_4c_fast_work *work = NULL;
    aim_4c_pair_complex *dbl = NULL, *hi = NULL, *lo = NULL;
    rc = aim_4c_fast_plan_build(d, &basis, &plan);
    if (rc == AIM_OK) rc = aim_4c_fast_dd_enable(plan);
    CHECK(rc == AIM_OK, "%s: DD data (%d) %s", label, (int)rc, aim_last_error_detail());
    if (rc == AIM_OK) rc = aim_4c_fast_work_create(plan, &work);
    const size_t n = (size_t)d->n_active_spinors, nn = n * n;
    if (rc == AIM_OK) {
        dbl = (aim_4c_pair_complex *)calloc(18u * nn, sizeof(*dbl));
        hi = (aim_4c_pair_complex *)calloc(18u * nn, sizeof(*hi));
        lo = (aim_4c_pair_complex *)calloc(18u * nn, sizeof(*lo));
        if (!dbl || !hi || !lo) rc = AIM_ERR_NOMEM;
    }
    if (rc != AIM_OK) goto done;
    {
        double worst = 0.0;
        int points = 0;
        for (int atom = 0; atom < d->n_atoms; ++atom) {
            for (int dir = 0; dir < 6; dir += 2) {
                for (int radius = 0; radius < 6; radius += 2) {
                    double x[3];
                    point_at(d, atom, dir, radius, x);
                    const int32_t r1 = aim_4c_fast_fields_at(plan, work, x, dbl);
                    const int32_t r2 = aim_4c_fast_fields_at_dd(plan, work, x, hi, lo);
                    CHECK(r1 == AIM_OK && r2 == AIM_OK, "%s: engines at atom %d dir %d r %g (%d, %d)", label, atom, dir, k_radii[radius], (int)r1, (int)r2);
                    if (r1 != AIM_OK || r2 != AIM_OK) continue;
                    ++points;
                    for (int f = 0; f < 18; ++f) {
                        const aim_4c_pair_complex *a = dbl + (size_t)f * nn, *h = hi + (size_t)f * nn, *l = lo + (size_t)f * nn;
                        double scale = 0.0, err = 0.0;
                        for (size_t p = 0; p < n; ++p) {
                            CHECK(h[p * n + p].im == 0.0 && l[p * n + p].im == 0.0, "%s: DD field %d diagonal %zu is not exactly real", label, f, p);
                            for (size_t q = p; q < n; ++q) {
                                const size_t i = p * n + q, j = q * n + p;
                                CHECK(h[j].re == h[i].re && h[j].im == -h[i].im && l[j].re == l[i].re && l[j].im == -l[i].im,
                                      "%s: DD field %d is not exactly Hermitian at (%zu, %zu)", label, f, p, q);
                                scale = fmax(scale, fmax(fabs(h[i].re), fabs(h[i].im)));
                                err = fmax(err, fmax(fabs(a[i].re - h[i].re), fabs(a[i].im - h[i].im)));
                            }
                        }
                        const double rel = scale > 0.0 ? err / scale : err;
                        if (rel > worst) worst = rel;
                        CHECK(rel <= 1e-12, "%s: field %d at atom %d dir %d r %g: |double - DD| = %.3e of the scale", label, f, atom, dir, k_radii[radius], rel);
                    }
                }
            }
        }
        printf("%s: DD evaluator at %d points, worst |double - DD| %.3e of the matrix scale\n", label, points, worst);
    }
done:
    free(dbl); free(hi); free(lo);
    aim_4c_fast_work_free(work);
    aim_4c_pair_transition_basis_free(&basis);
    if (plan) aim_4c_fast_plan_free(plan);
}

/* Value of the first number after `key` in a report line. */
static double report_value(const char *report, const char *key)
{
    const char *at = strstr(report, key);
    return at ? strtod(at + strlen(key), NULL) : NAN;
}

/* The policy of AIM_4C_FIELD_DD through aim_4c_field_point. */
static void dd_policy(const char *label, aim_wfx_4c_density *d)
{
    static const char *modes[4] = {"off", "certify:1:1", "primary:10", "certify:1"};
    double ref[6][AIM_4C_ALLSPACE_N_VALUES], got[6][AIM_4C_ALLSPACE_N_VALUES];
    int have_ref = 0;
    CHECK(test_setenv("AIM_4C_FIELD_ENGINE", "fast") == 0, "setenv");
    for (int m = 0; m < 4; ++m) {
        CHECK(test_setenv("AIM_4C_FIELD_DD", modes[m]) == 0, "setenv");
        aim_4c_field_plan plan;
        memset(&plan, 0, sizeof(plan));
        int32_t rc = aim_4c_field_plan_init(&plan, d);
        CHECK(rc == AIM_OK && plan.basis.fast != NULL, "%s: plan under AIM_4C_FIELD_DD=%s (%d)", label, modes[m], (int)rc);
        if (rc != AIM_OK || !plan.basis.fast) continue;
        aim_4c_field_workspace work;
        memset(&work, 0, sizeof(work));
        rc = aim_4c_field_workspace_init(&work, &plan);
        int ok = rc == AIM_OK;
        for (int k = 0; k < 6 && ok; ++k) {
            double x[3], nn;
            point_at(d, 0, k, 1 + (k % 4), x);
            rc = aim_4c_field_point(&plan, &work, x, m == 0 ? ref[k] : got[k], &nn);
            ok = rc == AIM_OK;
            CHECK(ok, "%s: field point %d under %s (%d)", label, k, modes[m], (int)rc);
        }
        if (m == 0 && ok) have_ref = 1;
        char report[512];
        aim_4c_fast_dd_report(plan.basis.fast, report, sizeof(report));
        if (m == 0) CHECK(strstr(report, "double-double check off") != NULL, "%s: off is reported: '%s'", label, report);
        if (m == 1 && ok) {
            CHECK((int)report_value(report, "DD check: ") == 6, "%s: certify:1:1 certifies all 6 points: '%s'", label, report);
            CHECK(report_value(report, "worst relative |double - DD| ") <= 1e-12, "%s: certified difference: '%s'", label, report);
        }
        if (m == 2 && ok) {
            CHECK(strstr(report, "6 points evaluated in DD") != NULL, "%s: primary:10 evaluates all points in DD: '%s'", label, report);
            if (have_ref) {
                double worst = 0.0;
                for (int k = 0; k < 6; ++k)
                    for (int c = 0; c < AIM_4C_ALLSPACE_N_VALUES; ++c) {
                        const double a = ref[k][c], b = got[k][c];
                        const double rel = fabs(a - b) / fmax(fabs(a), 1e-12 * fmax(fabs(ref[k][0]), 1.0));
                        if (rel > worst) worst = rel;
                        CHECK(rel <= 1e-9, "%s: channel %d of point %d: double %.15e DD %.15e", label, c, k, a, b);
                    }
                printf("%s: 12 channels at 6 points, DD-primary against double, worst relative difference %.3e\n", label, worst);
            }
        }
        aim_4c_field_workspace_free(&work);
        aim_4c_field_plan_free(&plan);
    }
    CHECK(test_setenv("AIM_4C_FIELD_DD", "sometimes") == 0, "setenv");
    {
        aim_4c_field_plan plan;
        memset(&plan, 0, sizeof(plan));
        CHECK(aim_4c_field_plan_init(&plan, d) == AIM_ERR_ARG, "%s: an unknown AIM_4C_FIELD_DD value is refused", label);
        aim_4c_field_plan_free(&plan);
    }
    test_unsetenv("AIM_4C_FIELD_DD");
    test_unsetenv("AIM_4C_FIELD_ENGINE");
}


/* The named retry: a plan whose legacy engine is primary and whose legacy Hermiticity gate refuses a point (AuH within 0.065 bohr of the Au
 * nucleus) evaluates that point by the fast engine and counts it. The plan is made with the fast engine forced and then demoted, which is
 * the state an `auto` plan of a small basis is in; only a state whose legacy engine refuses points shows it. */
static void retry_on_refusal(const char *label, aim_wfx_4c_density *d)
{
    CHECK(test_setenv("AIM_4C_FIELD_ENGINE", "fast") == 0, "setenv");
    CHECK(test_setenv("AIM_4C_FIELD_DD", "off") == 0, "setenv");
    aim_4c_field_plan plan;
    memset(&plan, 0, sizeof(plan));
    const int32_t rc = aim_4c_field_plan_init(&plan, d);
    CHECK(rc == AIM_OK && plan.basis.fast != NULL, "%s: plan (%d)", label, (int)rc);
    if (rc == AIM_OK && plan.basis.fast) {
        aim_4c_field_workspace work;
        memset(&work, 0, sizeof(work));
        const int32_t wrc = aim_4c_field_workspace_init(&work, &plan);
        CHECK(wrc == AIM_OK, "%s: workspace (%d)", label, (int)wrc);
        if (wrc == AIM_OK) {
            double x[3], fast_values[AIM_4C_ALLSPACE_N_VALUES], retried_values[AIM_4C_ALLSPACE_N_VALUES], nn;
            x[0] = d->atom_xyz[0] + 0.01 * 0.31; x[1] = d->atom_xyz[1] - 0.01 * 0.27; x[2] = d->atom_xyz[2] + 0.01 * 0.91;
            const int32_t r1 = aim_4c_field_point(&plan, &work, x, fast_values, &nn);
            CHECK(r1 == AIM_OK, "%s: the fast engine evaluates a point 0.01 bohr from the nucleus (%d)", label, (int)r1);
            CHECK(aim_4c_fast_retry_count(plan.basis.fast) == 0, "%s: no retry while the fast engine is primary", label);
            plan.basis.fast_primary = 0; /* the legacy engine primary, the fast one its retry */
            plan.basis.fast_retry = 1;   /* as the regional driver, which counts and names a retry, sets it */
            const int32_t r2 = aim_4c_field_point(&plan, &work, x, retried_values, &nn);
            CHECK(r2 == AIM_OK, "%s: the legacy gate refuses and the fast retry evaluates the point (%d)", label, (int)r2);
            CHECK(aim_4c_fast_retry_count(plan.basis.fast) == 1, "%s: the retry is counted (%lld)", label, (long long)aim_4c_fast_retry_count(plan.basis.fast));
            if (r1 == AIM_OK && r2 == AIM_OK)
                for (int c = 0; c < AIM_4C_ALLSPACE_N_VALUES; ++c)
                    CHECK(fast_values[c] == retried_values[c], "%s: channel %d differs between the primary and the retried evaluation", label, c);
            printf("%s: legacy-primary plan, point 0.01 bohr from the nucleus: retry count %lld\n", label, (long long)aim_4c_fast_retry_count(plan.basis.fast));
        }
        aim_4c_field_workspace_free(&work);
    }
    aim_4c_field_plan_free(&plan);
    test_unsetenv("AIM_4C_FIELD_DD");
    test_unsetenv("AIM_4C_FIELD_ENGINE");
}


/* The consequence of a DD check: a point whose double matrices are off by more than 1e-11 takes the DD matrices and is counted. */
static void dd_replacement(const char *label, aim_wfx_4c_density *d)
{
    CHECK(test_setenv("AIM_4C_FIELD_ENGINE", "fast") == 0, "setenv");
    CHECK(test_setenv("AIM_4C_FIELD_DD", "certify:1:1") == 0, "setenv");
    aim_4c_field_plan plan;
    memset(&plan, 0, sizeof(plan));
    int32_t rc = aim_4c_field_plan_init(&plan, d);
    CHECK(rc == AIM_OK && plan.basis.fast != NULL, "%s: plan (%d)", label, (int)rc);
    struct aim_4c_fast_work *work = NULL;
    if (rc == AIM_OK && plan.basis.fast) rc = aim_4c_fast_work_create(plan.basis.fast, &work);
    const size_t n = (size_t)d->n_active_spinors, nn = n * n;
    aim_4c_pair_complex *good = (aim_4c_pair_complex *)calloc(18u * nn, sizeof(*good));
    aim_4c_pair_complex *bad = (aim_4c_pair_complex *)calloc(18u * nn, sizeof(*bad));
    if (rc == AIM_OK && work && good && bad) {
        double x[3];
        point_at(d, 0, 2, 3, x);
        CHECK(aim_4c_fast_fields_at(plan.basis.fast, work, x, good) == AIM_OK, "%s: double matrices", label);
        memcpy(bad, good, 18u * nn * sizeof(*bad));
        aim_4c_fast_dd_certify(plan.basis.fast, work, x, good, 0);
        char report[512];
        aim_4c_fast_dd_report(plan.basis.fast, report, sizeof(report));
        CHECK(strstr(report, "replaced") == NULL, "%s: an honest point is not replaced: '%s'", label, report);
        /* a matrix element off by 1e-6 of its matrix */
        double scale = 0.0;
        for (size_t i = 0; i < nn; ++i) scale = fmax(scale, fabs(bad[2u * nn + i].re));
        bad[2u * nn + 1u].re += 1e-6 * fmax(1.0, scale);
        aim_4c_fast_dd_certify(plan.basis.fast, work, x, bad, 0);
        aim_4c_fast_dd_report(plan.basis.fast, report, sizeof(report));
        CHECK(strstr(report, "1 above 1e-11 replaced by DD") != NULL, "%s: the corrupted point is replaced and counted: '%s'", label, report);
        CHECK(aim_4c_fast_dd_events(plan.basis.fast) == 1, "%s: the replacement is an event that calls for attention", label);
        double worst = 0.0;
        for (size_t f = 0; f < 18u; ++f)
            for (size_t p = 0; p < n; ++p)
                for (size_t q = p; q < n; ++q) {
                    const aim_4c_pair_complex a = bad[f * nn + p * n + q], b = good[f * nn + p * n + q];
                    worst = fmax(worst, fmax(fabs(a.re - b.re), fabs(a.im - b.im)));
                }
        CHECK(worst <= 1e-12, "%s: the replaced matrices are the DD ones (worst difference %.3e)", label, worst);
        printf("%s: DD replacement of a point off by 1e-6: %s\n", label, report);
    }
    free(good); free(bad);
    aim_4c_fast_work_free(work);
    aim_4c_field_plan_free(&plan);
    test_unsetenv("AIM_4C_FIELD_DD");
    test_unsetenv("AIM_4C_FIELD_ENGINE");
}

/* ---- progress of the exact molecular references ------------------------------------------------------------------------------ */

typedef struct ref_progress_log {
    int n_events, bad_order, closed;
    double last_fraction;
    char phase[48];
    int32_t last_done, last_total;
} ref_progress_log;

static void ref_progress_callback(const aim_progress_event *ev, void *user)
{
    ref_progress_log *log = (ref_progress_log *)user;
    ++log->n_events;
    if (ev->fraction + 1e-12 < log->last_fraction) log->bad_order = 1;
    log->last_fraction = ev->fraction;
    if (ev->fraction >= 1.0) log->closed = 1;
    (void)snprintf(log->phase, sizeof(log->phase), "%s", ev->phase ? ev->phase : "");
    log->last_done = ev->step_done;
    log->last_total = ev->step_total;
}

/* The exact Dirac-Coulomb and Dirac-Coulomb-Breit references of a state in one parallel loop (no progress callback), in one round with a callback and
 * in several rounds (AIM_4C_REF_PROGRESS_ROUNDS): the energies agree to rounding of the changed order of the sums, and the callback receives a stream
 * of fractions that never decreases, ends at one with all the blocks done, under the phase of the operator. */
static void reference_progress(const char *label, aim_wfx_4c_density *d)
{
    static const uint32_t ops[2] = {AIM_4C_BIE_COULOMB, AIM_4C_BIE_BREIT};
    static const char *const names[2] = {"ref DC", "ref DCB"};
    static const long rounds_list[3] = {0, 1, 7};
    for (int o = 0; o < 2; ++o) {
        double e_plain = 0.0;
        for (int k = 0; k < 3; ++k) {
            aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 3);
            CHECK(ctx != NULL, "%s: context", label);
            if (!ctx) return;
            ref_progress_log log;
            memset(&log, 0, sizeof(log));
            if (k > 0) {
                char buf[16];
                (void)snprintf(buf, sizeof(buf), "%ld", rounds_list[k]);
                CHECK(test_setenv("AIM_4C_REF_PROGRESS_ROUNDS", buf) == 0, "setenv");
                CHECK(aim_ctx_set_progress(ctx, ref_progress_callback, &log) == AIM_OK, "%s: set progress", label);
            }
            double e = 0.0;
            const int32_t rc = aim_4c_mol_ref_energy(ctx, d, ops[o], &e);
            CHECK(rc == AIM_OK && isfinite(e), "%s, %s, %ld rounds: reference (%d)", label, names[o], rounds_list[k], (int)rc);
            if (k == 0) {
                e_plain = e;
                CHECK(log.n_events == 0, "%s: a context without a progress callback gets no events", label);
            } else {
                CHECK(fabs(e - e_plain) <= 1e-11 * fmax(1.0, fabs(e_plain)), "%s, %s, %ld rounds: %.15e against %.15e in one loop", label, names[o], rounds_list[k], e, e_plain);
                CHECK(log.n_events >= 2 + (rounds_list[k] > 1 ? 1 : 0), "%s, %s, %ld rounds: %d events", label, names[o], rounds_list[k], log.n_events);
                CHECK(!log.bad_order, "%s, %s, %ld rounds: the fraction decreased", label, names[o], rounds_list[k]);
                CHECK(log.closed && log.last_fraction == 1.0, "%s, %s, %ld rounds: the stream does not end at one (%g)", label, names[o], rounds_list[k], log.last_fraction);
                CHECK(strcmp(log.phase, names[o]) == 0, "%s, %s: phase '%s'", label, names[o], log.phase);
                CHECK(log.last_done == log.last_total && log.last_total > 0, "%s, %s, %ld rounds: %d of %d blocks at the end", label, names[o], rounds_list[k], (int)log.last_done, (int)log.last_total);
                printf("%s, %s, %ld round(s): %d events, E = %.12f (one loop %.12f), %d blocks\n", label, names[o], rounds_list[k], log.n_events, e, e_plain, (int)log.last_total);
            }
            test_unsetenv("AIM_4C_REF_PROGRESS_ROUNDS");
            aim_ctx_destroy(ctx);
        }
    }
}

int main(void)
{
    test_unsetenv("AIM_4C_FIELD_ENGINE");
    test_unsetenv("AIM_4C_FIELD_DD");
    int32_t status = AIM_OK;
    aim_wfx_4c_density *water = aim_wfx_4c_density_load_project_state(AIM_SOURCE_DIR "/tests/data/h2o_4c_dcb_sto3g.wfx", &status);
    CHECK(water != NULL && status == AIM_OK, "water 4C-DCB STO-3G loads (%d)", (int)status);
    if (water) {
        compare_state("water 4C-DCB STO-3G", water);
        policy_and_channels("water 4C-DCB STO-3G", water);
        dd_vs_double("water 4C-DCB STO-3G", water);
        dd_policy("water 4C-DCB STO-3G", water);
        dd_replacement("water 4C-DCB STO-3G", water);
        reference_progress("water 4C-DCB STO-3G", water);
        aim_wfx_4c_density_destroy(water);
    }
    status = AIM_OK;
    aim_wfx_4c_density *pair = aim_wfx_4c_density_load_state(AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", 1, "CI_UNRELAXED", &status);
    CHECK(pair != NULL && status == AIM_OK, "two-electron correlated state loads (%d)", (int)status);
    if (pair) {
        compare_state("tilted two-electron CI state", pair);
        dd_vs_double("tilted two-electron CI state", pair);
        aim_wfx_4c_density_destroy(pair);
    }
    {
        /* a heavy-element state, when its path is given (the evidence of the lane; AuH, 827 primitives, is not part of the tree) */
        const char *auh = getenv("AIM_TEST_AUH_DC_WFX");
        if (auh && auh[0]) {
            status = AIM_OK;
            aim_wfx_4c_density *heavy = aim_wfx_4c_density_load_project_state(auh, &status);
            CHECK(heavy != NULL && status == AIM_OK, "heavy state loads (%d)", (int)status);
            if (heavy) {
                retry_on_refusal("heavy-element state", heavy);
                aim_wfx_4c_density_destroy(heavy);
            }
        }
    }
    if (g_fail) { fprintf(stderr, "test_4c_fast_fields FAILED\n"); return 1; }
    printf("test_4c_fast_fields passed\n");
    return 0;
}
