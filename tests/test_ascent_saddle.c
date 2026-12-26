/* An ascent that stops on a saddle of the density must not be reported as a maximum missing from the list, however the bond is turned to
 * the axes. The density is two equal Gaussians; ascents from the plane between them end on the bond critical point, whose curvatures of
 * ln rho (-2.5, -2.5, +0.48) are those of a C-H bond. With the bond along x the density rises along x; along (1,1,1) it falls along x, y
 * and z alike and only the principal curvatures tell the saddle from a maximum. The control is a third centre that is left out of the list:
 * an ascent that ends there must still be reported.
 *
 * An ascent beside a maximum that has just left a pitchfork must arrive, from every azimuth: the density falls 2e5 times faster across the
 * axis than along it, and an explicit integrator bounces across the axis until its steps are spent.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

typedef struct gaussians {
    int    n;
    double alpha;
    double xyz[9];
} gaussians;

static void log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const gaussians *p = (const gaussians *)user;
    double e[3], top = -INFINITY, sum = 0.0;
    (void)scratch;
    for (int a = 0; a < p->n; ++a) {
        const double *c = &p->xyz[3 * a];
        e[a] = -p->alpha * ((x[0] - c[0]) * (x[0] - c[0]) + (x[1] - c[1]) * (x[1] - c[1]) + (x[2] - c[2]) * (x[2] - c[2]));
        if (e[a] > top) top = e[a];
    }
    g[0] = g[1] = g[2] = 0.0;
    for (int a = 0; a < p->n; ++a) {
        const double w = exp(e[a] - top);
        sum += w;
        for (int q = 0; q < 3; ++q) g[q] -= 2.0 * p->alpha * w * (x[q] - p->xyz[3 * a + q]);
    }
    for (int q = 0; q < 3; ++q) g[q] /= sum;
    *ln_rho = top + log(sum);
}

static int32_t log_hessian(const void *user, const double x[3], double *scratch, double H[9])
{
    const double h = 1e-4;
    for (int j = 0; j < 3; ++j) {
        double p[3] = {x[0], x[1], x[2]}, m[3] = {x[0], x[1], x[2]}, gp[3], gm[3], v;
        p[j] += h;
        m[j] -= h;
        log_density(user, p, scratch, &v, gp);
        log_density(user, m, scratch, &v, gm);
        for (int i = 0; i < 3; ++i) H[3 * i + j] = (gp[i] - gm[i]) / (2.0 * h);
    }
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < i; ++j) H[3 * i + j] = H[3 * j + i] = 0.5 * (H[3 * i + j] + H[3 * j + i]);
    return AIM_OK;
}

/* Three Gaussians on z just after a pitchfork (test_basin_exact.c, pitchfork_3e-6_x10), density sum w exp(-b (r - z)^2) */
static const double pf_w[3] = {0.425963019 * 0.425963019e-3, 0.425963019 * 0.425963019e-3,
                               (0.163229491 + 0.163181 * (3e-6 - 0.0003)) * (0.163229491 + 0.163181 * (3e-6 - 0.0003)) * 1e-3};
static const double pf_b[3] = {0.0162, 0.0162, 0.00405};
static const double pf_z[3] = {-20.0, 20.0, 0.0};

static double pitchfork_terms(const double x[3], double p[3], double d[3][3])
{
    double sum = 0.0;
    for (int a = 0; a < 3; ++a) {
        const double z = x[2] - pf_z[a];
        p[a] = pf_w[a] * exp(-pf_b[a] * (x[0] * x[0] + x[1] * x[1] + z * z));
        d[a][0] = -2.0 * pf_b[a] * x[0];
        d[a][1] = -2.0 * pf_b[a] * x[1];
        d[a][2] = -2.0 * pf_b[a] * z;
        sum += p[a];
    }
    return sum;
}

static void pitchfork_log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    double p[3], d[3][3];
    (void)user;
    (void)scratch;
    const double sum = pitchfork_terms(x, p, d);
    for (int q = 0; q < 3; ++q) g[q] = (p[0] * d[0][q] + p[1] * d[1][q] + p[2] * d[2][q]) / sum;
    *ln_rho = log(sum);
}

static int32_t pitchfork_log_hessian(const void *user, const double x[3], double *scratch, double H[9])
{
    double p[3], d[3][3], v, g[3];
    const double sum = pitchfork_terms(x, p, d);
    pitchfork_log_density(user, x, scratch, &v, g);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double h = 0.0;
            for (int a = 0; a < 3; ++a) h += p[a] * (d[a][i] * d[a][j] - (i == j ? 2.0 * pf_b[a] : 0.0));
            H[3 * i + j] = h / sum - g[i] * g[j];
        }
    }
    return AIM_OK;
}

static int test_beside_pitchfork(void)
{
    double lo = 15.0, hi = 25.0; /* the outer maximum */
    for (int it = 0; it < 200; ++it) {
        double x[3] = {0.0, 0.0, 0.5 * (lo + hi)}, v, g[3];
        pitchfork_log_density(NULL, x, NULL, &v, g);
        if (g[2] > 0.0) lo = x[2]; else hi = x[2];
    }
    const double attr[9] = {0.0, 0.0, -lo, 0.0, 0.0, lo, 0.0, 0.0, 0.0}, cap[3] = {0.04, 0.04, 0.0025};
    aim_basin_field fd;
    memset(&fd, 0, sizeof(fd));
    fd.n_scratch = 1;
    fd.log_density = pitchfork_log_density;
    fd.log_hessian = pitchfork_log_hessian;
    fd.n_attr = 3;
    fd.target = 2;
    fd.attr_xyz = attr;
    fd.attr_cap = cap;
    fd.unit = 1.0;
    double scratch[1] = {0.0};
    int bad = 0;
    for (int k = 0; k < 512; ++k) {
        const double phi = 6.283185307179586 * (k + 0.5) / 512.0, r = (k % 2) ? 2.4 : 9.0, z = (k % 2) ? 0.0026843737717505696 : 0.0038102242280274733;
        const double x[3] = {r * cos(phi), r * sin(phi), (k % 4 < 2) ? z : -z};
        int unlisted = 0, captured = 0;
        const int32_t owner = aim_basin_owner(&fd, x, 1.2e-4, scratch, NULL, &unlisted, &captured);
        if (unlisted || !captured || owner < 0) {
            if (++bad <= 5) fprintf(stderr, "FAIL beside a pitchfork, azimuth %.4f: owner %d captured %d flag %d\n", phi, (int)owner, captured, unlisted);
        }
    }
    if (bad) fprintf(stderr, "FAIL beside a pitchfork: %d of 512 ascents did not arrive\n", bad);
    else puts("ascents beside a maximum just after a pitchfork: 512 of 512 arrive");
    return bad;
}

int main(void)
{
    static const double bonds[4][3] = {{1, 0, 0}, {1, 1, 0}, {1, 1, 1}, {1, -2, 2}};
    static const double across[4][3] = {{0, 1, 0}, {1, -1, 0}, {1, -1, 0}, {0, 1, 1}};
    static const double cap[2] = {0.05, 0.05};
    int bad = test_beside_pitchfork();
    for (int k = 0; k < 4; ++k) {
        gaussians rho = {.n = 2, .alpha = 1.25};
        const double len = sqrt(bonds[k][0] * bonds[k][0] + bonds[k][1] * bonds[k][1] + bonds[k][2] * bonds[k][2]);
        for (int q = 0; q < 3; ++q) {
            rho.xyz[q] = 0.69 * bonds[k][q] / len;
            rho.xyz[3 + q] = -rho.xyz[q];
            rho.xyz[6 + q] = 6.0 * across[k][q];
        }
        aim_basin_field fd;
        memset(&fd, 0, sizeof(fd));
        fd.user = &rho;
        fd.n_scratch = 1;
        fd.log_density = log_density;
        fd.log_hessian = log_hessian;
        fd.n_attr = 2;
        fd.attr_xyz = rho.xyz;
        fd.attr_cap = cap;
        fd.unit = 1.0;
        double scratch[1] = {0.0};
        for (int s = 1; s <= 4; ++s) {
            const double x[3] = {0.25 * s * across[k][0], 0.25 * s * across[k][1], 0.25 * s * across[k][2]};
            int unlisted = 0, captured = 0;
            const int32_t owner = aim_basin_owner(&fd, x, 3e-9, scratch, NULL, &unlisted, &captured);
            if (unlisted || captured || owner < 0 || owner > 1) {
                fprintf(stderr, "FAIL bond (%g,%g,%g) start %d: owner %d captured %d flag %d, expected the saddle and no flag\n",
                        bonds[k][0], bonds[k][1], bonds[k][2], s, (int)owner, captured, unlisted);
                ++bad;
            }
        }
        rho.n = 3;
        const double x[3] = {rho.xyz[6] + 0.3, rho.xyz[7] - 0.2, rho.xyz[8] + 0.1};
        int unlisted = 0, captured = 0;
        (void)aim_basin_owner(&fd, x, 3e-9, scratch, NULL, &unlisted, &captured);
        if (!(unlisted & AIM_ASCENT_UNLISTED) || captured) {
            fprintf(stderr, "FAIL bond %d: the maximum left out of the list was not reported (flag %d captured %d)\n", k, unlisted, captured);
            ++bad;
        }
    }
    if (!bad)
        puts("ascents that stop on a saddle: no missing maximum reported in 4 bond directions; the hidden maximum is reported");
    return bad != 0;
}
