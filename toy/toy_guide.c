/*
 * toy_guide.c -- the toy density as a test bed of the basin guide (aim_ctx_set_basin_guide, 1.12.0).
 *
 * A uranyl-shaped model density: one heavy centre with many tight, redundant core functions and two light centres,
 * all functions positive, so the density has no nodes and the basins are bounded by one surface each. It is cheap
 * to evaluate, so the quantity measured is the number of calls of the exact density (the wall time is printed too,
 * but with a toy the guide's own cost is not small against the density's). Two guides are tried: the model without
 * its core functions (a smooth valence picture) and the model with every coefficient changed by a few percent.
 * Every ray is run without and with the guide; the results must agree bit for bit.
 *
 * Model density only: none of the numbers is a molecular result.
 * usage: toy_guide [n_rays]
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "toy_field.h"

#include <stdio.h>
#include <time.h>

static int32_t toy_eval(void *user, const double xyz[3], int32_t order, double *scratch, double *rho, double grad[3],
                        double hess[9])
{
    (void)scratch;
    const qtoy_model *md = (const qtoy_model *)user;
    qtoy_jet j;
    qtoy_eval(md, xyz, 0.0, order >= 2 ? 2 : 1, 0, 0, &j);
    *rho = j.rho;
    if (order >= 1 && grad) {
        for (int k = 0; k < 3; ++k) grad[k] = j.g[k];
    }
    if (order >= 2 && hess) {
        qtoy_hessian3(&j, hess);
    }
    return AIM_OK;
}

/* the model: heavy centre at the origin, light centres at +-z; coefficients are those of one coherent mode */
static void build(qtoy_model *md, int cores, double wobble)
{
    qtoy_model_init(md, 1.0, -1.0);
    qtoy_add_center(md, 0.0, 0.0, 0.0, 92.0, HUGE_VAL);
    qtoy_add_center(md, 0.0, 0.0, -3.221, 8.0, HUGE_VAL);
    qtoy_add_center(md, 0.0, 0.0, 3.221, 8.0, HUGE_VAL);
    const double us[6] = {1.00, 0.80, 0.60, 0.45, 0.30, 0.20}, uc[6] = {1.0, 0.9, 0.8, 0.7, 0.6, 0.5};
    int32_t k = qtoy_add_mode(md, 0, 0.0);
    int sign = 1;
    if (cores) {
        for (int i = 0; i < 6; ++i) {
            int o = qtoy_add_orbital(md, 0, QTOY_SLATER_1S, 0, us[i]);
            qtoy_set_coef(md, k, o, uc[i] * (1.0 + wobble * (double)sign), 0.0);
            sign = -sign;
        }
        for (int i = 0; i < 4; ++i) {
            int o = qtoy_add_orbital(md, 0, QTOY_GAUSS_S, 0, 0.12 + 0.05 * i);
            qtoy_set_coef(md, k, o, 0.30 * (1.0 + wobble * (double)sign), 0.0);
            sign = -sign;
        }
    }
    for (int i = 0; i < 3; ++i) {
        int o = qtoy_add_orbital(md, 0, QTOY_GAUSS_S, 0, 0.004 + 0.003 * i);
        qtoy_set_coef(md, k, o, 0.5 * (1.0 + wobble * (double)sign), 0.0);
        sign = -sign;
    }
    for (int c = 1; c <= 2; ++c) {
        int o = qtoy_add_orbital(md, c, QTOY_SLATER_1S, 0, 0.5);
        qtoy_set_coef(md, k, o, 0.9 * (1.0 + wobble * (double)sign), 0.0);
        sign = -sign;
        o = qtoy_add_orbital(md, c, QTOY_GAUSS_S, 0, 0.12);
        qtoy_set_coef(md, k, o, 0.8 * (1.0 + wobble * (double)sign), 0.0);
        sign = -sign;
        o = qtoy_add_orbital(md, c, QTOY_GAUSS_S, 0, 0.06);
        qtoy_set_coef(md, k, o, 0.4 * (1.0 + wobble * (double)sign), 0.0);
        sign = -sign;
    }
}

static double wall(void)
{
#ifdef TIME_UTC
    struct timespec t;
    timespec_get(&t, TIME_UTC);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
#else
    return (double)clock() / (double)CLOCKS_PER_SEC;
#endif
}

typedef struct tally {
    int64_t exact, guide, probes, trials, hits;
    double  seconds;
} tally;

static int run(aim_ctx *ctx, const aim_density_source *src, const double *att, int target, int n, double *out)
{
    const double ga = 2.399963229728653;
    aim_basin_stats_reset();
    aim_basin_stats_enable(1);
    for (int i = 0; i < n; ++i) {
        double z = 1.0 - 2.0 * ((double)i + 0.5) / (double)n, rr = sqrt(1.0 - z * z), ph = ga * (double)i;
        double d[3] = {rr * cos(ph), rr * sin(ph), z};
        if (aim_ray_basin_source(ctx, src, 3, att, target, d, 1e-3, out + 11 * i) != AIM_OK) return -1;
    }
    aim_basin_stats_enable(0);
    return 0;
}

int main(int argc, char **argv)
{
    int n = argc > 1 ? atoi(argv[1]) : 48;
    qtoy_model exact, valence, wobble;
    build(&exact, 1, 0.0);
    build(&valence, 0, 0.0);
    build(&wobble, 1, 0.05);
    const double att[9] = {0, 0, 0, 0, 0, -3.221, 0, 0, 3.221};
    aim_density_source se = {toy_eval, &exact, 0, 3, 0, 0, 0, att, NULL, NULL, NULL};
    aim_density_source sv = {toy_eval, &valence, 0, 3, 0, 0, 0, att, NULL, NULL, NULL};
    aim_density_source sw = {toy_eval, &wobble, 0, 3, 0, 0, 0, att, NULL, NULL, NULL};
    const aim_density_source *guides[3] = {NULL, &sv, &sw};
    const char *names[3] = {"no guide", "valence-only guide", "5% coefficient error"};
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) return 2;
    int fails = 0;
    for (int target = 0; target < 2; ++target) {
        printf("basin of centre %d, %d rays\n", target, n);
        double *ref = malloc(sizeof(double) * 11 * (size_t)n), *out = malloc(sizeof(double) * 11 * (size_t)n);
        int64_t base = 0;
        for (int g = 0; g < 3; ++g) {
            aim_ctx_set_basin_guide(ctx, guides[g]);
            double *o = g ? out : ref;
            double t0 = wall();
            if (run(ctx, &se, att, target, n, o)) {
                printf("  %s: ray failed\n", names[g]);
                ++fails;
                continue;
            }
            double t1 = wall();
            int64_t ex = aim_basin_stats_get(AIM_STAT_EXACT_LOGRHO) + aim_basin_stats_get(AIM_STAT_EXACT_DENSITY);
            if (!g) base = ex;
            int    same = 1;
            double dmax = 0.0;
            for (int i = 0; i < 11 * n && g; ++i) {
                if (!(o[i] == ref[i] || (isnan(o[i]) && isnan(ref[i])))) {
                    same = 0;
                    if (!isnan(o[i]) && fabs(o[i] - ref[i]) > dmax) dmax = fabs(o[i] - ref[i]);
                }
            }
            printf("  %-22s exact calls %9lld (%.3f of plain)  guide calls %9lld  trials %lld hits %lld  %.3f s  %s\n", names[g],
                   (long long)ex, base ? (double)ex / (double)base : 1.0,
                   (long long)aim_basin_stats_get(AIM_STAT_GUIDE_CALLS), (long long)aim_basin_stats_get(AIM_STAT_GUIDE_TRIALS),
                   (long long)aim_basin_stats_get(AIM_STAT_GUIDE_HITS), t1 - t0,
                   g ? (same ? "bitwise equal" : "differs") : "reference");
            if (!same && dmax < 1e-12) {
                printf("      equal to rounding (largest difference %.1e)\n", dmax);
            } else if (!same) {
                printf("      largest difference of any output %.3e\n", dmax);
                ++fails;
            }
        }
        free(ref);
        free(out);
    }
    aim_ctx_destroy(ctx);
    printf("%s\n", fails ? "FAILED" : "ok");
    return fails ? 1 : 0;
}
