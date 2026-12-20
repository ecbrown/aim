/*
 * test_cps_regions_scale.c -- the report of separate regions does not depend on the scale of the density.
 *   rho = C exp(-F),  F = A (x^2 - b^2)^2 + y^2 / 2 + eps (z^2 - a^2)^2
 * has four maxima, four bond points and one ring point, and above the floor C / 2 it is one ball, with a density that
 * differs between a maximum and its bond point along z by less than one rounding error. The search must list the same
 * nine points and report the same flags at C = 1, 1e-150 and 1e-300, and must not report separate regions
 * (AIM_CPS_SEPARATE_REGIONS): at 1e-150 and below the product of two gradients, which decides whether a step still
 * rises at rounding level, underflowed, and a path to a maximum was lost. The same density with the exponent F scaled
 * by k = 1e-6 is flat enough that, at C = 1e-300, its gradient is a few multiples of the smallest subnormal: the report
 * must still be that of C = 1 (the displacement of a step is formed from the gradient divided by its length, not
 * multiplied by the step first). A second density, two Gaussian maxima with the floor above the bond point between
 * them, is truly separate; it is reported so at the same scales. A third, a single maximum whose Hessian varies by a
 * factor 12 over the initial sampled box, then passes after adaptive shrinking at C = 1 and at C = 1e-290, where the
 * reciprocals of the eigenvalues overflow if they are not scaled; and a source that declares a scratch of more doubles than the
 * address space holds is refused with AIM_ERR_NOMEM before it is called.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

/* the count of doubles whose byte size wraps size_t, used as n_scratch below, must be representable in aim_int */
_Static_assert((uint64_t)(SIZE_MAX / sizeof(double)) < (uint64_t)INT64_MAX, "SIZE_MAX / sizeof(double) + 1 fits aim_int");

typedef struct { double C, A, b, a, eps, k; } quartic;

static int32_t quartic_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3],
                            double H[9])
{
    (void)scratch;
    const quartic *m = (const quartic *)user;
    const double u = x[0] * x[0] - m->b * m->b, w = x[2] * x[2] - m->a * m->a;
    const double F = m->A * u * u + 0.5 * x[1] * x[1] + m->eps * w * w;
    const double r = m->C * exp(-m->k * F);
    *rho = r;
    if (order >= 2) {
        const double dF[3] = {4.0 * m->A * x[0] * u, x[1], 4.0 * m->eps * x[2] * w};
        const double d2[3] = {4.0 * m->A * (3.0 * x[0] * x[0] - m->b * m->b), 1.0,
                              4.0 * m->eps * (3.0 * x[2] * x[2] - m->a * m->a)};
        for (int i = 0; i < 3; ++i) {
            g[i] = -r * (m->k * dF[i]);
            for (int j = 0; j < 3; ++j) H[3 * i + j] = r * (m->k * (m->k * dF[i] * dF[j] - (i == j ? d2[i] : 0.0)));
        }
    }
    return AIM_OK;
}

/* C (exp(-|r - R1|^2) + exp(-|r - R2|^2)), R = (0, 0, -/+ 2) */
typedef struct { double C; } pair;

static int32_t pair_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3],
                         double H[9])
{
    (void)scratch;
    const double C = ((const pair *)user)->C;
    double e[2], z0[2] = {-2.0, 2.0};
    for (int k = 0; k < 2; ++k) e[k] = exp(-(x[0] * x[0] + x[1] * x[1] + (x[2] - z0[k]) * (x[2] - z0[k])));
    *rho = C * (e[0] + e[1]);
    if (order >= 2) {
        for (int i = 0; i < 3; ++i) g[i] = 0.0;
        for (int i = 0; i < 9; ++i) H[i] = 0.0;
        for (int k = 0; k < 2; ++k) {
            const double d[3] = {x[0], x[1], x[2] - z0[k]};
            for (int i = 0; i < 3; ++i) {
                g[i] += -2.0 * C * e[k] * d[i];
                for (int j = 0; j < 3; ++j) H[3 * i + j] += C * e[k] * (4.0 * d[i] * d[j] - (i == j ? 2.0 : 0.0));
            }
        }
    }
    return AIM_OK;
}

/* C exp(-k sum_i (x_i^2 / 2 + M x_i^4)): one maximum at the origin; along x the curvature of the exponent is
 * k (1 + 12 M x^2), which grows by a factor 12 at x = 1e-4 when M = 1e8 */
typedef struct { double C, k, M; } bump;

static int32_t bump_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3],
                         double H[9])
{
    (void)scratch;
    const bump *m = (const bump *)user;
    double F = 0.0, d[3], d2[3];
    for (int i = 0; i < 3; ++i) F += m->k * (0.5 * x[i] * x[i] + m->M * x[i] * x[i] * x[i] * x[i]);
    const double r = m->C * exp(-F);
    *rho = r;
    if (order >= 2) {
        for (int i = 0; i < 3; ++i) {
            d[i] = m->k * (x[i] + 4.0 * m->M * x[i] * x[i] * x[i]);
            d2[i] = m->k * (1.0 + 12.0 * m->M * x[i] * x[i]);
        }
        for (int i = 0; i < 3; ++i) {
            g[i] = -r * d[i];
            for (int j = 0; j < 3; ++j) H[3 * i + j] = r * (d[i] * d[j] - (i == j ? d2[i] : 0.0));
        }
    }
    return AIM_OK;
}

typedef struct { int calls; } counter;

static int32_t counting_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double g[3],
                             double H[9])
{
    (void)scratch;
    ++((counter *)user)->calls;
    *rho = exp(-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]));
    if (order >= 2) {
        for (int i = 0; i < 3; ++i) {
            g[i] = -2.0 * x[i] * (*rho);
            for (int j = 0; j < 3; ++j) H[3 * i + j] = (*rho) * (4.0 * x[i] * x[j] - (i == j ? 2.0 : 0.0));
        }
    }
    return AIM_OK;
}

static int search(aim_ctx *ctx, aim_density_jet_fn fn, void *user, int32_t n_centers, const double *centers, double floor,
                  aim_cp_search_report *rep, aim_cp *cps)
{
    aim_density_source src = {fn, user, 0, n_centers, 0, 0, 0, centers, NULL, NULL, NULL};
    aim_cp_search_options opt = {floor, 0.0, 0, 0};
    return aim_search_critical_points_source(ctx, &src, &opt, 64, cps, rep);
}

/* the quartic at the given exponent factor and scales: nine points, one region, and the flags of scale 1 at every scale */
static int check_quartic(aim_ctx *ctx, double k, const double *scale, int n_scales)
{
    int32_t flags_at_one = -1;
    for (int s = 0; s < n_scales; ++s) {
        quartic m = {scale[s], 3.125e6, 2e-4, 1e-3, 4e-5, k};
        double centers[27];
        int n = 0;
        for (int ix = -1; ix <= 1; ++ix)
            for (int iz = -1; iz <= 1; ++iz) {
                centers[3 * n] = ix * m.b;
                centers[3 * n + 1] = 0.0;
                centers[3 * n + 2] = iz * m.a;
                ++n;
            }
        aim_cp_search_report rep;
        aim_cp cps[64];
        const int rc = search(ctx, quartic_eval, &m, 9, centers, 0.5 * m.C, &rep, cps);
        CHECK(rc == AIM_OK, "k %g, scale %g: status %d", m.k, m.C, rc);
        CHECK(rep.counts_nbrc[0] == 4 && rep.counts_nbrc[1] == 4 && rep.counts_nbrc[2] == 1 && rep.counts_nbrc[3] == 0 &&
                  rep.euler == 1 && rep.n_written == 9,
              "k %g, scale %g: %d maxima, %d bond, %d ring, %d cage points, sum %d", m.k, m.C, rep.counts_nbrc[0],
              rep.counts_nbrc[1], rep.counts_nbrc[2], rep.counts_nbrc[3], rep.euler);
        CHECK((rep.status_flags & AIM_CPS_SEPARATE_REGIONS) == 0,
              "k %g, scale %g: a region that is one ball is reported as separate regions (flags %d)", m.k, m.C,
              rep.status_flags);
        if (s == 0) flags_at_one = rep.status_flags;
        CHECK(rep.status_flags == flags_at_one, "k %g, scale %g: flags %d, at scale 1 they are %d", m.k, m.C,
              rep.status_flags, flags_at_one);
    }
    return 0;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    static const double scale[3] = {1.0, 1e-150, 1e-300};

    /* one ball at every scale, and the same report at every scale: k = 1 is the density of the first review, k = 1e-6 the
     * flat one whose gradient is subnormal at C = 1e-300 */
    static const double flat_scale[2] = {1.0, 1e-300};
    if (check_quartic(ctx, 1.0, scale, 3) || check_quartic(ctx, 1e-6, flat_scale, 2)) return 1;

    /* two maxima with the floor above the bond point between them: separate regions, at every scale */
    for (int s = 0; s < 3; ++s) {
        pair m = {scale[s]};
        const double centers[6] = {0.0, 0.0, -2.0, 0.0, 0.0, 2.0};
        aim_cp_search_report rep;
        aim_cp cps[64];
        const int rc = search(ctx, pair_eval, &m, 2, centers, 0.1 * m.C, &rep, cps);
        CHECK(rc == AIM_ERR_CONVERGE && rep.counts_nbrc[0] == 2 && rep.counts_nbrc[1] == 0 &&
                  (rep.status_flags & AIM_CPS_SEPARATE_REGIONS) != 0,
              "scale %g, two maxima with no bond point above the floor: status %d, %d maxima, flags %d", m.C, rc,
              rep.counts_nbrc[0], rep.status_flags);
    }

    /* A unique maximum whose Hessian grows by a factor 12 over the initial 1e-4-bohr trial. Adaptive shrinking must
     * pass at both scales. At 1e-290 the eigenvalues, 1e-310, are subnormal and their reciprocals overflow without
     * scaling; the normalized inverse keeps the sampled test finite. */
    static const double bump_scale[2] = {1.0, 1e-290};
    for (int s = 0; s < 2; ++s) {
        bump m = {bump_scale[s], 1e-20, 1e8};
        const double centers[3] = {0.0, 0.0, 0.0};
        aim_density_source src = {bump_eval, &m, 0, 1, 0, 0, 0, centers, NULL, NULL, NULL};
        aim_cp_search_options opt = {0.5 * m.C, 0.01, 1, 0};
        aim_cp_search_report rep;
        aim_cp cps[64];
        const int rc = aim_search_critical_points_source(ctx, &src, &opt, 64, cps, &rep);
        CHECK(rc == AIM_OK && rep.n_written == 1 && cps[0].type == AIM_CP_ATTRACTOR,
              "bump at scale %g: status %d, %d points", m.C, rc, rep.n_written);
        CHECK(cps[0].local_test_passed == 1 && rep.n_local_test_failed == 0,
              "bump at scale %g: adaptive sampled contraction test failed (local_test_passed %d, failed %d), though "
              "the Hessian varies by a factor 12 over the initial box",
              m.C, cps[0].local_test_passed, rep.n_local_test_failed);
    }

    /* a scratch whose byte size wraps is refused, and the source is not called */
    {
        counter c = {0};
        const double centers[3] = {0.0, 0.0, 0.0};
        const aim_int too_many = (aim_int)(SIZE_MAX / sizeof(double)) + 1;
        aim_density_source src = {counting_eval, &c, too_many, 1, 0, 0, 0, centers, NULL, NULL, NULL};
        aim_cp_search_report rep;
        aim_cp cps[8];
        const int rc = aim_search_critical_points_source(ctx, &src, NULL, 8, cps, &rep);
        CHECK(rc == AIM_ERR_NOMEM && c.calls == 0,
              "a scratch of SIZE_MAX / 8 + 1 doubles: status %d, %d calls of the source", rc, c.calls);
    }
    aim_ctx_destroy(ctx);
    printf("regions: one ball at scales 1, 1e-150 and 1e-300 (also a flat density), two separate maxima, the sampled "
           "contraction test at scales 1 and 1e-290, an oversized scratch refused\n");
    return 0;
}
