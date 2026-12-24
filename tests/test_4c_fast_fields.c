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

/* |difference| of two evaluations of a matrix of largest element `scale`: 1e-11 of the scale plus an absolute 1e-14, the floor of rounding in
 * matrices that are numerically zero (the retardation fields of H2 have scale 1e-10 or less) */
static int within_tolerance(double err, double scale) { return err <= 1e-11 * scale + 1e-14; }
static double relative_to_floor(double err, double scale) { return err / fmax(scale, 1e-3); }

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
                    const double rel = relative_to_floor(err, scale);
                    if (rel > worst) worst = rel;
                    CHECK(within_tolerance(err, scale), "%s: field %d at atom %d dir %d r %g: difference %.3e of the scale %.3e", label, f, atom, dir, k_radii[radius], err, scale);
                }
            }
        }
    }
    CHECK(compared >= 40, "%s: only %d points compared (%d refused by the legacy gate)", label, compared, skipped);
    printf("%s: %d points compared, %d refused by the legacy gate, worst difference %.3e of max(1e-3, the matrix scale), worst difference in gate units %.3e\n",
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
                        const double rel = relative_to_floor(err, scale);
                        if (rel > worst) worst = rel;
                        CHECK(within_tolerance(err, scale), "%s: field %d at atom %d dir %d r %g: |double - DD| = %.3e of the scale %.3e", label, f, atom, dir, k_radii[radius], err, scale);
                    }
                }
            }
        }
        printf("%s: DD evaluator at %d points, worst |double - DD| %.3e of max(1e-3, the matrix scale)\n", label, points, worst);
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

/* The block-structured Kramers evaluation (kr) against the dense double evaluation of the same plan data: two plans of one state, one with
 * AIM_4C_FIELD_KRAMERS=on and one with off. The state must carry the structure (exact Kramers pairing with phase one and the four
 * primitive types), which `require_kr` states. */
static void kr_vs_dense(const char *label, aim_wfx_4c_density *d, int require_kr)
{
    CHECK(test_setenv("AIM_4C_FIELD_ENGINE", "fast") == 0, "setenv");
    CHECK(test_setenv("AIM_4C_FIELD_DD", "off") == 0, "setenv");
    aim_4c_field_plan pk, pd;
    memset(&pk, 0, sizeof(pk));
    memset(&pd, 0, sizeof(pd));
    CHECK(test_setenv("AIM_4C_FIELD_KRAMERS", "on") == 0, "setenv");
    int32_t rc = aim_4c_field_plan_init(&pk, d);
    CHECK(rc == AIM_OK && pk.basis.fast != NULL, "%s: kr plan (%d)", label, (int)rc);
    CHECK(test_setenv("AIM_4C_FIELD_KRAMERS", "off") == 0, "setenv");
    const int32_t rd = aim_4c_field_plan_init(&pd, d);
    CHECK(rd == AIM_OK && pd.basis.fast != NULL, "%s: dense plan (%d)", label, (int)rd);
    struct aim_4c_fast_work *wk = NULL, *wd = NULL;
    if (rc == AIM_OK && rd == AIM_OK) {
        const int kr_used = (aim_4c_fast_structure(pk.basis.fast) & 1) != 0;
        CHECK(!require_kr || kr_used, "%s: the Kramers block structure was not recognised", label);
        CHECK((aim_4c_fast_structure(pd.basis.fast) & 1) == 0, "%s: AIM_4C_FIELD_KRAMERS=off still uses the structure", label);
        rc = aim_4c_fast_work_create(pk.basis.fast, &wk);
        if (rc == AIM_OK) rc = aim_4c_fast_work_create(pd.basis.fast, &wd);
        const size_t n = (size_t)d->n_active_spinors, nn = n * n;
        aim_4c_pair_complex *vk = (aim_4c_pair_complex *)calloc(18u * nn, sizeof(*vk));
        aim_4c_pair_complex *vd = (aim_4c_pair_complex *)calloc(18u * nn, sizeof(*vd));
        if (rc == AIM_OK && vk && vd) {
            double worst = 0.0;
            int points = 0;
            for (int atom = 0; atom < d->n_atoms; ++atom)
                for (int dir = 0; dir < 6; ++dir)
                    for (int radius = 0; radius < 6; ++radius) {
                        double x[3];
                        point_at(d, atom, dir, radius, x);
                        const int32_t r1 = aim_4c_fast_fields_at(pk.basis.fast, wk, x, vk);
                        const int32_t r2 = aim_4c_fast_fields_at(pd.basis.fast, wd, x, vd);
                        CHECK(r1 == AIM_OK && r2 == AIM_OK, "%s: engines at atom %d dir %d r %g", label, atom, dir, k_radii[radius]);
                        if (r1 != AIM_OK || r2 != AIM_OK) continue;
                        ++points;
                        for (int f = 0; f < 18; ++f) {
                            double scale = 0.0, err = 0.0;
                            for (size_t p = 0; p < n; ++p) {
                                CHECK(vk[(size_t)f * nn + p * n + p].im == 0.0, "%s: kr field %d diagonal %zu is not exactly real", label, f, p);
                                for (size_t q = p; q < n; ++q) {
                                    const aim_4c_pair_complex a = vk[(size_t)f * nn + p * n + q], b = vd[(size_t)f * nn + p * n + q];
                                    scale = fmax(scale, fmax(fabs(b.re), fabs(b.im)));
                                    err = fmax(err, fmax(fabs(a.re - b.re), fabs(a.im - b.im)));
                                }
                            }
                            const double rel = relative_to_floor(err, scale);
                            if (rel > worst) worst = rel;
                            CHECK(within_tolerance(err, scale), "%s: field %d atom %d dir %d r %g: |kr - dense| = %.3e of the scale %.3e", label, f, atom, dir, k_radii[radius], err, scale);
                        }
                    }
            printf("%s: kr %s; %d points, worst |kr - dense| %.3e of max(1e-3, the matrix scale)\n", label, (aim_4c_fast_structure(pk.basis.fast) & 1) ? "active" : "inactive", points, worst);
        }
        free(vk); free(vd);
    }
    aim_4c_fast_work_free(wk);
    aim_4c_fast_work_free(wd);
    aim_4c_field_plan_free(&pk);
    aim_4c_field_plan_free(&pd);
    test_unsetenv("AIM_4C_FIELD_KRAMERS");
    test_unsetenv("AIM_4C_FIELD_DD");
    test_unsetenv("AIM_4C_FIELD_ENGINE");
}

/* The fast order-1 ownership jet against the legacy one, wherever the plan has it. The jet is asked the way the regional driver asks it: with the
 * scratch that the driver grants (the larger of the legacy contract, 80 n_active, and the jet's own need), poisoned with NaN before every call
 * (a double that the call reads without having written it spoils the result), and the fast jet must answer every point that the legacy one does. */
static void jet_vs_legacy(const char *label, aim_wfx_4c_density *d, int require_jet)
{
    CHECK(test_setenv("AIM_4C_FIELD_ENGINE", "fast") == 0, "setenv");
    CHECK(test_setenv("AIM_4C_FIELD_DD", "off") == 0, "setenv");
    aim_4c_field_plan plan;
    memset(&plan, 0, sizeof(plan));
    const int32_t rc = aim_4c_field_plan_init(&plan, d);
    CHECK(rc == AIM_OK && plan.basis.fast != NULL, "%s: plan (%d)", label, (int)rc);
    if (rc == AIM_OK && plan.basis.fast) {
        const int has = (aim_4c_fast_structure(plan.basis.fast) & 2) != 0;
        CHECK(!require_jet || has, "%s: the fast jet is not enabled", label);
        size_t scratch_n = 80u * (size_t)d->n_active_spinors + 64u;
        if (aim_4c_fast_jet_scratch(plan.basis.fast) > scratch_n) scratch_n = aim_4c_fast_jet_scratch(plan.basis.fast);
        aim_4c_fast_jet_grant(plan.basis.fast, scratch_n);
        double *scratch_l = (double *)calloc(scratch_n, sizeof(double));
        double *scratch_f = (double *)malloc(scratch_n * sizeof(double));
        int points = 0, tested = 0;
        double worst_ln = 0.0, worst_g = 0.0;
        for (int atom = 0; atom < d->n_atoms && has && scratch_l && scratch_f; ++atom)
            for (int dir = 0; dir < 6; ++dir)
                for (int radius = 0; radius < 6; ++radius) {
                    double x[3], ln_l, g_l[3], ln_f, g_f[3];
                    point_at(d, atom, dir, radius, x);
                    const int32_t r1 = aim_wfx_4c_log_density_jet(d, x, 1, scratch_l, &ln_l, g_l, NULL);
                    for (size_t i = 0; i < scratch_n; ++i) scratch_f[i] = NAN;
                    const int32_t r2 = aim_4c_fast_log_density_jet1(plan.basis.fast, x, scratch_f, &ln_f, g_f);
                    ++tested;
                    if (r1 != AIM_OK) continue; /* the legacy jet itself has no answer here */
                    CHECK(r2 == AIM_OK, "%s: the fast jet answers %d where the legacy one answers at atom %d dir %d r %g", label, (int)r2, atom, dir, k_radii[radius]);
                    if (r2 != AIM_OK) continue;
                    ++points;
                    double gs = 0.0, dg = 0.0;
                    for (int q = 0; q < 3; ++q) { gs = fmax(gs, fabs(g_l[q])); dg = fmax(dg, fabs(g_l[q] - g_f[q])); }
                    worst_ln = fmax(worst_ln, fabs(ln_l - ln_f));
                    if (gs > 0.0) worst_g = fmax(worst_g, dg / gs);
                    CHECK(fabs(ln_l - ln_f) <= 1e-11 * fmax(1.0, fabs(ln_l)), "%s: ln rho %.15e against %.15e at atom %d dir %d r %g", label, ln_f, ln_l, atom, dir, k_radii[radius]);
                    CHECK(gs == 0.0 || dg <= 1e-10 * gs, "%s: grad ln rho differs by %.3e of %.3e", label, dg, gs);
                }
        if (has) {
            CHECK(points >= 20, "%s: only %d of %d jets compared", label, points, tested);
            printf("%s: fast ownership jet at %d points, worst |d ln rho| %.3e, worst relative |d grad ln rho| %.3e\n", label, points, worst_ln, worst_g);
        } else {
            printf("%s: no fast ownership jet for this state (not exactly Kramers paired, a density matrix that is not the identity, or a two-electron density)\n", label);
        }
        free(scratch_l);
        free(scratch_f);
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

/* ---- Kramers pairs beyond one: synthetic states on the primitives of a real one --------------------------------------------------- */

typedef struct synth_state {
    aim_wfx_4c_density d;           /* the real state's density, with the spinor count of the synthetic state (the primitives are shared) */
    aim_4c_pair_transition_basis b; /* the synthetic coefficients: only what the plan builder reads */
} synth_state;

static void synth_free(synth_state *s)
{
    free(s->b.coef_re);
    free(s->b.coef_im);
    free(s->b.prim_comp_mask);
    memset(s, 0, sizeof(*s));
}

/* `pairs` Kramers pairs on the primitives of the one-pair state `real`: the even spinor of pair k >= 1 is the real even spinor with every
 * coefficient multiplied by a factor of modulus 0.5 to 1.5 and a phase (so the zero pattern, hence the class structure, is the real state's),
 * the odd spinor of every pair is the exactly time-reversed image of the even one. The spinors are not orthonormal: two evaluations of the same
 * bilinear forms must agree whatever the spinors are. */
static int synth_build(const aim_wfx_4c_density *real, int pairs, synth_state *s)
{
    static const int src[4] = {1, 0, 3, 2};
    static const double sgn[4] = {-1.0, 1.0, -1.0, 1.0};
    memset(s, 0, sizeof(*s));
    aim_4c_pair_transition_basis base;
    memset(&base, 0, sizeof(base));
    if (aim_4c_pair_transition_basis_build(real, &base) != AIM_OK) return 0;
    const size_t m = (size_t)real->n_prims, n = 2u * (size_t)pairs;
    int ok = base.n_spinors == 2 && (size_t)base.n_prims == m;
    if (ok) {
        s->d = *real;
        s->d.n_active_spinors = (int32_t)n;
        s->b.density = &s->d;
        s->b.n_prims = (int32_t)m;
        s->b.n_spinors = (int32_t)n;
        s->b.coef_re = (double *)calloc(m * 4u * n, sizeof(double));
        s->b.coef_im = (double *)calloc(m * 4u * n, sizeof(double));
        s->b.prim_comp_mask = (uint8_t *)malloc(m);
        ok = s->b.coef_re && s->b.coef_im && s->b.prim_comp_mask;
    }
    if (ok) {
        memcpy(s->b.prim_comp_mask, base.prim_comp_mask, m);
        for (size_t mu = 0; mu < m; ++mu)
            for (int c = 0; c < 4; ++c) {
                const size_t i0 = (mu * 4u + (size_t)c) * 2u;
                for (int k = 0; k < pairs; ++k) {
                    const size_t ie = (mu * 4u + (size_t)c) * n + 2u * (size_t)k;
                    const double mod = k == 0 ? 1.0 : 0.5 + (double)((mu * 7u + (size_t)c * 13u + (size_t)k * 29u) % 17u) / 17.0;
                    const double ph = k == 0 ? 0.0 : 0.37 * (double)(mu % 11u) + 0.61 * (double)c + 1.3 * (double)k;
                    const double fr = mod * cos(ph), fi = mod * sin(ph), er = base.coef_re[i0], ei = base.coef_im[i0];
                    s->b.coef_re[ie] = fr * er - fi * ei;
                    s->b.coef_im[ie] = fr * ei + fi * er;
                }
            }
        for (size_t mu = 0; mu < m; ++mu)
            for (int c = 0; c < 4; ++c)
                for (int k = 0; k < pairs; ++k) {
                    const size_t ip = (mu * 4u + (size_t)src[c]) * n + 2u * (size_t)k, iq = (mu * 4u + (size_t)c) * n + 2u * (size_t)k + 1u;
                    s->b.coef_re[iq] = sgn[c] * s->b.coef_re[ip];
                    s->b.coef_im[iq] = -sgn[c] * s->b.coef_im[ip];
                }
    }
    aim_4c_pair_transition_basis_free(&base);
    if (!ok) synth_free(s);
    return ok;
}

/* the block-structured evaluation against the dense one on states of 2, 3 and 5 Kramers pairs (n = 4, 6, 10: h = n / 2 even and odd, n not
 * a multiple of 4), at points around both nuclei */
static void synth_kr_vs_dense(const char *label, const aim_wfx_4c_density *real)
{
    static const int pairs_list[3] = {2, 3, 5};
    CHECK(test_setenv("AIM_4C_FIELD_DD", "off") == 0, "setenv");
    for (int t = 0; t < 3; ++t) {
        const int pairs = pairs_list[t];
        synth_state s;
        if (!synth_build(real, pairs, &s)) { CHECK(0, "%s: synthetic state of %d pairs", label, pairs); continue; }
        const size_t n = (size_t)s.b.n_spinors, nn = n * n;
        struct aim_4c_fast_plan *pk = NULL, *pd = NULL;
        struct aim_4c_fast_work *wk = NULL, *wd = NULL;
        CHECK(test_setenv("AIM_4C_FIELD_KRAMERS", "on") == 0, "setenv");
        int32_t rk = aim_4c_fast_plan_build(&s.d, &s.b, &pk);
        CHECK(test_setenv("AIM_4C_FIELD_KRAMERS", "off") == 0, "setenv");
        int32_t rd = aim_4c_fast_plan_build(&s.d, &s.b, &pd);
        CHECK(rk == AIM_OK && rd == AIM_OK, "%s, %d pairs: plans (%d, %d)", label, pairs, (int)rk, (int)rd);
        if (rk == AIM_OK && rd == AIM_OK) {
            CHECK((aim_4c_fast_structure(pk) & 1) != 0, "%s, %d pairs: the block structure was not recognised", label, pairs);
            CHECK((aim_4c_fast_structure(pd) & 1) == 0, "%s, %d pairs: AIM_4C_FIELD_KRAMERS=off still uses it", label, pairs);
            rk = aim_4c_fast_work_create(pk, &wk);
            rd = aim_4c_fast_work_create(pd, &wd);
            aim_4c_pair_complex *vk = (aim_4c_pair_complex *)calloc(18u * nn, sizeof(*vk));
            aim_4c_pair_complex *vd = (aim_4c_pair_complex *)calloc(18u * nn, sizeof(*vd));
            if (rk == AIM_OK && rd == AIM_OK && vk && vd) {
                double worst = 0.0;
                int points = 0;
                for (int atom = 0; atom < real->n_atoms; ++atom)
                    for (int dir = 0; dir < 6; ++dir)
                        for (int radius = 0; radius < 6; ++radius) {
                            double x[3];
                            point_at(real, atom, dir, radius, x);
                            const int32_t r1 = aim_4c_fast_fields_at(pk, wk, x, vk);
                            const int32_t r2 = aim_4c_fast_fields_at(pd, wd, x, vd);
                            CHECK(r1 == AIM_OK && r2 == AIM_OK, "%s, %d pairs: engines at atom %d dir %d r %g (%d, %d)", label, pairs, atom, dir, k_radii[radius], (int)r1, (int)r2);
                            if (r1 != AIM_OK || r2 != AIM_OK) continue;
                            ++points;
                            for (int f = 0; f < 18; ++f) {
                                double scale = 0.0, err = 0.0;
                                for (size_t p = 0; p < n; ++p) {
                                    CHECK(vk[(size_t)f * nn + p * n + p].im == 0.0, "%s, %d pairs: field %d diagonal %zu is not exactly real", label, pairs, f, p);
                                    for (size_t q = p; q < n; ++q) {
                                        const aim_4c_pair_complex a = vk[(size_t)f * nn + p * n + q], b = vd[(size_t)f * nn + p * n + q];
                                        scale = fmax(scale, fmax(fabs(b.re), fabs(b.im)));
                                        err = fmax(err, fmax(fabs(a.re - b.re), fabs(a.im - b.im)));
                                    }
                                }
                                worst = fmax(worst, relative_to_floor(err, scale));
                                CHECK(within_tolerance(err, scale), "%s, %d pairs: field %d atom %d dir %d r %g: |kr - dense| = %.3e of the scale %.3e", label, pairs, f, atom, dir, k_radii[radius], err, scale);
                            }
                        }
                CHECK(points == 2 * 6 * 6 || real->n_atoms != 2, "%s, %d pairs: %d points", label, pairs, points);
                printf("%s, %d Kramers pairs (n = %zu): kr against dense at %d points, worst difference %.3e of max(1e-3, the matrix scale)\n", label, pairs, n, points, worst);
            }
            free(vk); free(vd);
        }
        aim_4c_fast_work_free(wk);
        aim_4c_fast_work_free(wd);
        if (pk) aim_4c_fast_plan_free(pk);
        if (pd) aim_4c_fast_plan_free(pd);
        synth_free(&s);
    }
    test_unsetenv("AIM_4C_FIELD_KRAMERS");
    test_unsetenv("AIM_4C_FIELD_DD");
}

/* rho and grad ln rho of a synthetic state by direct summation over its primitives (double, no shift: for moderate points) */
static void synth_direct_jet(const synth_state *s, const double x[3], double *ln_rho, double grad[3])
{
    const size_t n = (size_t)s->b.n_spinors, m = (size_t)s->d.n_prims;
    double rho = 0.0, g[3] = {0.0, 0.0, 0.0};
    for (size_t p = 0; p < n; ++p)
        for (int c = 0; c < 4; ++c) {
            double re = 0.0, im = 0.0, dre[3] = {0.0, 0.0, 0.0}, dim[3] = {0.0, 0.0, 0.0};
            for (size_t mu = 0; mu < m; ++mu) {
                const double cr = s->b.coef_re[(mu * 4u + (size_t)c) * n + p], ci = s->b.coef_im[(mu * 4u + (size_t)c) * n + p];
                if (cr == 0.0 && ci == 0.0) continue;
                const aim_prim_term *t = &s->d.terms[mu];
                double dv[3], pw[3], dpw[3];
                for (int k = 0; k < 3; ++k) {
                    dv[k] = x[k] - t->center[k];
                    const int l = t->exp_xyz[k];
                    pw[k] = pow(dv[k], l);
                    dpw[k] = (l > 0 ? (double)l * pow(dv[k], l - 1) : 0.0) - 2.0 * t->alpha * pow(dv[k], l + 1); /* d/dx [x^l exp(-a x^2)] without the exponential */
                }
                const double e = exp(-t->alpha * (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]));
                const double gv = pw[0] * pw[1] * pw[2] * e;
                const double gd[3] = {dpw[0] * pw[1] * pw[2] * e, pw[0] * dpw[1] * pw[2] * e, pw[0] * pw[1] * dpw[2] * e};
                re += cr * gv; im += ci * gv;
                for (int k = 0; k < 3; ++k) { dre[k] += cr * gd[k]; dim[k] += ci * gd[k]; }
            }
            rho += re * re + im * im;
            for (int k = 0; k < 3; ++k) g[k] += 2.0 * (re * dre[k] + im * dim[k]);
        }
    *ln_rho = log(rho);
    for (int k = 0; k < 3; ++k) grad[k] = g[k] / rho;
}

/* the fast ownership jet on synthetic states of 1, 2 and 3 Kramers pairs against the direct sum, with a poisoned scratch; the contract of the
 * grant; and the refusal of states that are not exactly paired */
static void synth_jet_and_gates(const char *label, const aim_wfx_4c_density *real)
{
    static const int pairs_list[3] = {1, 2, 3};
    CHECK(test_setenv("AIM_4C_FIELD_DD", "off") == 0, "setenv");
    for (int t = 0; t < 3; ++t) {
        const int pairs = pairs_list[t];
        synth_state s;
        if (!synth_build(real, pairs, &s)) { CHECK(0, "%s: synthetic state of %d pairs", label, pairs); continue; }
        struct aim_4c_fast_plan *plan = NULL;
        int32_t rc = aim_4c_fast_plan_build(&s.d, &s.b, &plan);
        if (rc == AIM_OK) rc = aim_4c_fast_jet_enable(plan, &s.b, 1);
        CHECK(rc == AIM_OK && plan != NULL, "%s, %d pairs: plan and jet (%d)", label, pairs, (int)rc);
        if (rc == AIM_OK && plan) {
            CHECK((aim_4c_fast_structure(plan) & 2) != 0, "%s, %d pairs: the jet was not enabled", label, pairs);
            const size_t need = aim_4c_fast_jet_scratch(plan);
            double *scratch = (double *)malloc((need + 8u) * sizeof(double));
            int points = 0, tested = 0;
            double worst_ln = 0.0, worst_g = 0.0;
            if (scratch && need > 0u) {
                for (size_t i = 0; i < need + 8u; ++i) scratch[i] = NAN;
                const double guard_ref = NAN; /* eight doubles past what the jet may use stay untouched */
                double ln_f, g_f[3];
                double x0[3];
                point_at(real, 0, 0, 3, x0);
                CHECK(aim_4c_fast_log_density_jet1(plan, x0, scratch, &ln_f, g_f) == 1, "%s, %d pairs: without a grant the jet defers to the legacy one", label, pairs);
                aim_4c_fast_jet_grant(plan, need - 1u);
                CHECK(aim_4c_fast_log_density_jet1(plan, x0, scratch, &ln_f, g_f) == 1, "%s, %d pairs: with one double too little the jet defers", label, pairs);
                aim_4c_fast_jet_grant(plan, need);
                for (int atom = 0; atom < real->n_atoms; ++atom)
                    for (int dir = 0; dir < 6; ++dir)
                        for (int radius = 0; radius < 6; ++radius) {
                            double x[3], ln_r, g_r[3];
                            point_at(real, atom, dir, radius, x);
                            for (size_t i = 0; i < need; ++i) scratch[i] = NAN; /* a read of a double that the call did not write poisons the result */
                            const int32_t r2 = aim_4c_fast_log_density_jet1(plan, x, scratch, &ln_f, g_f);
                            for (size_t i = need; i < need + 8u; ++i)
                                CHECK(memcmp(&scratch[i], &guard_ref, sizeof(double)) == 0, "%s, %d pairs: the jet wrote past its scratch (double %zu)", label, pairs, i - need);
                            ++tested;
                            CHECK(r2 == AIM_OK, "%s, %d pairs: the jet answers %d at atom %d dir %d r %g", label, pairs, (int)r2, atom, dir, k_radii[radius]);
                            if (r2 != AIM_OK) continue;
                            synth_direct_jet(&s, x, &ln_r, g_r);
                            ++points;
                            double gs = 0.0, dg = 0.0;
                            for (int q = 0; q < 3; ++q) { gs = fmax(gs, fabs(g_r[q])); dg = fmax(dg, fabs(g_r[q] - g_f[q])); }
                            worst_ln = fmax(worst_ln, fabs(ln_r - ln_f));
                            if (gs > 0.0) worst_g = fmax(worst_g, dg / gs);
                            CHECK(fabs(ln_r - ln_f) <= 1e-11 * fmax(1.0, fabs(ln_r)), "%s, %d pairs: ln rho %.15e against the direct sum %.15e at atom %d dir %d r %g", label, pairs, ln_f, ln_r, atom, dir, k_radii[radius]);
                            CHECK(gs == 0.0 || dg <= 1e-10 * gs, "%s, %d pairs: grad ln rho differs by %.3e of %.3e", label, pairs, dg, gs);
                        }
            }
            CHECK(points == tested && points >= 20, "%s, %d pairs: %d of %d jets compared", label, pairs, points, tested);
            printf("%s, %d Kramers pairs: fast ownership jet against the direct sum at %d points, worst |d ln rho| %.3e, worst relative |d grad ln rho| %.3e\n", label, pairs, points, worst_ln, worst_g);
            free(scratch);
        }
        if (plan) aim_4c_fast_plan_free(plan);
        synth_free(&s);
    }
    /* a state whose pairing is not exact is not given either structure, whatever the size of the deviation: one unit in the last place of one
     * coefficient, a partner scaled by two (the phase fit of the jet used to accept it), a coefficient where the even spinor has none */
    for (int bad = 0; bad < 3; ++bad) {
        synth_state s;
        if (!synth_build(real, 2, &s)) { CHECK(0, "%s: synthetic state for the gate test", label); continue; }
        const size_t n = (size_t)s.b.n_spinors, m = (size_t)s.d.n_prims;
        size_t mu_hit = m, c_hit = 0u;
        for (size_t mu = 0; mu < m && mu_hit == m; ++mu)
            for (size_t c = 0; c < 4u; ++c)
                if (s.b.coef_re[(mu * 4u + c) * n + 3u] != 0.0) { mu_hit = mu; c_hit = c; break; } /* an entry of the odd spinor of the second pair */
        CHECK(mu_hit < m, "%s: a nonzero coefficient of the second odd spinor", label);
        if (mu_hit < m) {
            if (bad == 0) {
                double *v = &s.b.coef_re[(mu_hit * 4u + c_hit) * n + 3u];
                *v = nextafter(*v, INFINITY);
            } else if (bad == 1) {
                for (size_t mu = 0; mu < m; ++mu)
                    for (size_t c = 0; c < 4u; ++c) { s.b.coef_re[(mu * 4u + c) * n + 3u] *= 2.0; s.b.coef_im[(mu * 4u + c) * n + 3u] *= 2.0; }
            } else {
                const size_t c_other = c_hit ^ 1u; /* the partner component: the even spinor has none there (class structure) */
                s.b.coef_re[(mu_hit * 4u + c_other) * n + 3u] = 1e-30;
            }
            struct aim_4c_fast_plan *plan = NULL;
            CHECK(test_setenv("AIM_4C_FIELD_KRAMERS", "on") == 0, "setenv");
            int32_t rc = aim_4c_fast_plan_build(&s.d, &s.b, &plan);
            if (rc == AIM_OK) rc = aim_4c_fast_jet_enable(plan, &s.b, 1);
            CHECK(rc == AIM_OK && plan != NULL, "%s: plan of the deviating state %d (%d)", label, bad, (int)rc);
            if (rc == AIM_OK && plan) CHECK(aim_4c_fast_structure(plan) == 0, "%s: deviating state %d (%s) is given a structure (%d)", label, bad,
                                            bad == 0 ? "one ulp" : bad == 1 ? "scaled by two" : "a stray coefficient", (int)aim_4c_fast_structure(plan));
            if (plan) aim_4c_fast_plan_free(plan);
            test_unsetenv("AIM_4C_FIELD_KRAMERS");
        }
        synth_free(&s);
    }
    test_unsetenv("AIM_4C_FIELD_DD");
}

/* the two switches refuse a value that they do not understand, in every mode */
static void switch_values(const char *label, aim_wfx_4c_density *d)
{
    static const char *const names[2] = {"AIM_4C_FIELD_KRAMERS", "AIM_4C_FIELD_JET"};
    static const char *const modes[2] = {"auto", "fast"};
    for (int k = 0; k < 2; ++k)
        for (int m = 0; m < 2; ++m) {
            CHECK(test_setenv("AIM_4C_FIELD_ENGINE", modes[m]) == 0, "setenv");
            CHECK(test_setenv(names[k], "sometimes") == 0, "setenv");
            aim_4c_field_plan plan;
            memset(&plan, 0, sizeof(plan));
            CHECK(aim_4c_field_plan_init(&plan, d) == AIM_ERR_ARG, "%s: %s=sometimes is refused under engine %s", label, names[k], modes[m]);
            aim_4c_field_plan_free(&plan);
            test_unsetenv(names[k]);
        }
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
        jet_vs_legacy("tilted two-electron CI state", pair, 0);
        aim_wfx_4c_density_destroy(pair);
    }
    status = AIM_OK;
    aim_wfx_4c_density *h2 = aim_wfx_4c_density_load_project_state(AIM_SOURCE_DIR "/tests/data/h2_dc_4c_dirac.wfx", &status);
    CHECK(h2 != NULL && status == AIM_OK, "H2 Dirac-Coulomb state loads (%d)", (int)status);
    if (h2) {
        compare_state("H2 Dirac-Coulomb (DIRAC)", h2);
        kr_vs_dense("H2 Dirac-Coulomb (DIRAC)", h2, 1);
        jet_vs_legacy("H2 Dirac-Coulomb (DIRAC)", h2, 1);
        synth_kr_vs_dense("H2 Dirac-Coulomb (DIRAC)", h2);
        synth_jet_and_gates("H2 Dirac-Coulomb (DIRAC)", h2);
        switch_values("H2 Dirac-Coulomb (DIRAC)", h2);
        dd_vs_double("H2 Dirac-Coulomb (DIRAC)", h2);
        aim_wfx_4c_density_destroy(h2);
    }
    {
        /* a heavy-element state, when its path is given: the evidence of the lane (AuH, 827 primitives) is not part of the tree */
        const char *auh = getenv("AIM_TEST_AUH_DC_WFX");
        if (auh && auh[0]) {
            status = AIM_OK;
            aim_wfx_4c_density *heavy = aim_wfx_4c_density_load_project_state(auh, &status);
            CHECK(heavy != NULL && status == AIM_OK, "heavy state loads (%d)", (int)status);
            if (heavy) {
                kr_vs_dense("heavy-element state", heavy, 1);
                jet_vs_legacy("heavy-element state", heavy, 1);
                retry_on_refusal("heavy-element state", heavy);
                aim_wfx_4c_density_destroy(heavy);
            }
        }
    }
    if (g_fail) { fprintf(stderr, "test_4c_fast_fields FAILED\n"); return 1; }
    printf("test_4c_fast_fields passed\n");
    return 0;
}
