/*
 * test_ao_jets.c -- aim_eval_ao_jet to derivative order 6: statuses and component indices; orders 0 to 2 the same
 * bits for every order asked; every component of orders 3 to 6 against a fourth-order central difference of the order
 * below (order 3 on the order-2 code), for contracted shells s to i, spherical and Cartesian, and a wavefunction file;
 * and, for single Cartesian primitives of every power the constructors accept, against derivatives built from the
 * polynomial recursion P' - 2 a x P.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

_Static_assert(AIM_AO_JET_MAX_ORDER == 64 &&
               AIM_AO_JET_NCOMP(0) == 1 && AIM_AO_JET_NCOMP(2) == 10 &&
               AIM_AO_JET_NCOMP(6) == 84 && AIM_AO_JET_NCOMP(64) == 47905,
               "component counts");

#define N6   AIM_AO_JET_NCOMP(6)
#define NMAX AIM_AO_JET_NCOMP(AIM_AO_JET_MAX_ORDER)

static int check_indices(void)
{
    int k = 0;
    for (int n = 0; n <= AIM_AO_JET_MAX_ORDER; ++n)
        for (int lx = n; lx >= 0; --lx)
            for (int ly = n - lx; ly >= 0; --ly, ++k)
                CHECK(AIM_AO_JET_INDEX(lx, ly, n - lx - ly) == k, "index of (%d, %d, %d)", lx, ly, n - lx - ly);
    CHECK(AIM_AO_JET_INDEX(2, 0, 0) == 4 && AIM_AO_JET_INDEX(1, 0, 1) == 6 && AIM_AO_JET_INDEX(0, 1, 1) == 8,
          "second derivatives");
    return 0;
}

static int check_status(const aim_wfn *w)
{
    int32_t nao = aim_wfn_nao(w);
    double *a = malloc((size_t)NMAX * (size_t)nao * sizeof(double));
    CHECK(a != NULL, "memory");
    const double r[3] = {0.4, -0.3, 0.2};
    for (int i = 0; i < NMAX * nao; ++i) a[i] = 7.25;
    CHECK(aim_eval_ao_jet(w, r, -1, a) == AIM_ERR_ARG &&
              aim_eval_ao_jet(w, r, AIM_AO_JET_MAX_ORDER + 1, a) == AIM_ERR_ARG &&
              aim_eval_ao_jet(NULL, r, 0, a) == AIM_ERR_ARG && aim_eval_ao_jet(w, NULL, 0, a) == AIM_ERR_ARG &&
              aim_eval_ao_jet(w, r, 3, NULL) == AIM_ERR_ARG,
          "refusals");
    for (int i = 0; i < NMAX * nao; ++i) CHECK(a[i] == 7.25, "a refused call wrote output");
    if (nao == 1) {
        for (int d = 0; d <= AIM_AO_JET_MAX_ORDER; ++d) CHECK(aim_eval_ao_jet(w, r, d, a) == AIM_OK, "order %d", d);
    } else {
        static const int probe[4] = {7, 16, 32, AIM_AO_JET_MAX_ORDER};
        for (int d = 0; d <= 6; ++d) CHECK(aim_eval_ao_jet(w, r, d, a) == AIM_OK, "order %d", d);
        for (int k = 0; k < 4; ++k) CHECK(aim_eval_ao_jet(w, r, probe[k], a) == AIM_OK, "order %d", probe[k]);
    }
    free(a);
    return 0;
}

/* components shared between the orders asked for are the same bits */
static int check_bits(const aim_wfn *w, const double r[3], const char *what)
{
    int32_t nao = aim_wfn_nao(w);
    double *full = malloc((size_t)N6 * (size_t)nao * sizeof(double)), *part = malloc((size_t)N6 * (size_t)nao * sizeof(double));
    CHECK(full && part, "memory");
    CHECK(aim_eval_ao_jet(w, r, 6, full) == AIM_OK, "%s: order 6", what);
    for (int d = 0; d <= 5; ++d) {
        CHECK(aim_eval_ao_jet(w, r, d, part) == AIM_OK, "%s: order %d", what, d);
        CHECK(memcmp(part, full, (size_t)AIM_AO_JET_NCOMP(d) * (size_t)nao * sizeof(double)) == 0,
              "%s: components to order %d differ from those of order 6", what, d);
    }
    free(full);
    free(part);
    return 0;
}

/* every component of orders 3 to 6 against a fourth-order central difference of the order below */
static int check_differences(const aim_wfn *w, const double r[3], double h, double *worst, const char *what)
{
    int32_t nao = aim_wfn_nao(w);
    double *a = malloc((size_t)N6 * (size_t)nao * sizeof(double)),
           *b = malloc(12u * (size_t)N6 * (size_t)nao * sizeof(double));
    CHECK(a && b, "memory");
    static const double off[4] = {-2.0, -1.0, 1.0, 2.0};
    for (int n = 3; n <= 6; ++n) {
        CHECK(aim_eval_ao_jet(w, r, n, a) == AIM_OK, "%s: order %d", what, n);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 4; ++j) {
                double q[3] = {r[0], r[1], r[2]};
                q[i] += off[j] * h;
                CHECK(aim_eval_ao_jet(w, q, n - 1, b + (size_t)(4 * i + j) * N6 * (size_t)nao) == AIM_OK, "%s", what);
            }
        double largest = 0.0;
        for (int k = AIM_AO_JET_NCOMP(n - 1); k < AIM_AO_JET_NCOMP(n); ++k)
            for (int mu = 0; mu < nao; ++mu) largest = fmax(largest, fabs(a[k * nao + mu]));
        for (int mu = 0; mu < nao; ++mu) {
            double scale = 0.0;
            for (int k = AIM_AO_JET_NCOMP(n - 1); k < AIM_AO_JET_NCOMP(n); ++k) scale = fmax(scale, fabs(a[k * nao + mu]));
            if (!(scale > 1e-6 * largest)) continue; /* a function negligible here */
            for (int lx = 0; lx <= n; ++lx)
                for (int ly = 0; ly <= n - lx; ++ly) {
                    int e[3] = {lx, ly, n - lx - ly};
                    for (int i = 0; i < 3; ++i) {
                        if (!e[i]) continue;
                        --e[i];
                        int low = AIM_AO_JET_INDEX(e[0], e[1], e[2]);
                        ++e[i];
                        const double *p = b + (size_t)(4 * i) * N6 * (size_t)nao + (size_t)low * (size_t)nao + mu;
                        size_t step = (size_t)N6 * (size_t)nao;
                        double fd = (p[0] - 8.0 * p[step] + 8.0 * p[2 * step] - p[3 * step]) / (12.0 * h);
                        double err = fabs(fd - a[(size_t)AIM_AO_JET_INDEX(e[0], e[1], e[2]) * (size_t)nao + mu]) / scale;
                        *worst = fmax(*worst, err);
                    }
                }
        }
    }
    free(a);
    free(b);
    return 0;
}

static aim_wfn *shells(int32_t l, int32_t cart)
{
    const double Z[2] = {8.0, 1.0}, xyz[6] = {0.1, -0.2, 0.3, 1.2, 0.8, -0.7}, ex[4] = {2.9, 0.47, 1.7, 0.31},
                 cf[4] = {0.6, 0.5, 0.8, -0.3}, occ = 2.0;
    const int32_t at[2] = {0, 1}, ls[2] = {l, l}, np[2] = {2, 2};
    double C[56];
    for (int k = 0; k < 56; ++k) C[k] = sin(1.7 * k + 0.3);
    return aim_wfn_create_gto(2, Z, xyz, 2, at, ls, np, ex, cf, cart, 0, 1, &occ, C);
}

/* one primitive per power x^kx y^ky z^kz with kx + ky + kz <= 8, the occupied orbital on those up to 6 */
#define NRAW 165
static aim_wfn *primitives(int32_t lxyz[3 * NRAW], double ex[NRAW], const double X[3])
{
    const double Z = 6.0;
    static double C[NRAW];
    static int32_t cen[NRAW];
    int n = 0;
    for (int kx = 0; kx <= 8; ++kx)
        for (int ky = 0; ky <= 8 - kx; ++ky)
            for (int kz = 0; kz <= 8 - kx - ky; ++kz, ++n) {
                lxyz[3 * n] = kx;
                lxyz[3 * n + 1] = ky;
                lxyz[3 * n + 2] = kz;
                ex[n] = 0.3 + 0.013 * n;
                C[n] = kx + ky + kz <= 6 ? 0.01 : 0.0;
                cen[n] = 0;
            }
    double occ = 2.0;
    return n == NRAW ? aim_wfn_create_raw_prims(1, &Z, X, NRAW, cen, NULL, lxyz, ex, 1, &occ, C, NULL, 0, NULL, NULL, NULL)
                     : NULL;
}

/* d^n/dx^n x^k exp(-a x^2) = P_n(x) exp(-a x^2), P_0 = x^k, P_(n+1) = P_n' - 2 a x P_n, in long double */
static long double poly_derivative(int k, double a, double x, int n)
{
    long double c[80] = {0.0L}, d[80];
    c[k] = 1.0L;
    for (int m = 0; m < n; ++m) {
        memset(d, 0, sizeof d);
        for (int i = 0; i < 79; ++i) {
            if (i > 0) d[i - 1] += i * c[i];
            d[i + 1] += -2.0L * (long double)a * c[i];
        }
        memcpy(c, d, sizeof c);
    }
    long double s = 0.0L;
    for (int i = 79; i >= 0; --i) s = s * (long double)x + c[i];
    return s * expl(-(long double)a * (long double)x * (long double)x);
}

static int check_primitives(void)
{
    static int32_t lxyz[3 * NRAW];
    static double ex[NRAW];
    const double X[3] = {0.2, -0.1, 0.15};
    aim_wfn *w = primitives(lxyz, ex, X);
    CHECK(w != NULL && aim_wfn_nao(w) == NRAW, "raw primitives");
    double *a = malloc((size_t)N6 * NRAW * sizeof(double));
    CHECK(a != NULL, "memory");
    const double pts[3][3] = {{0.9, 0.55, -0.45}, {-0.6, 0.8, 1.05}, {1.3, -1.1, 0.7}};
    double worst = 0.0, norm_spread = 0.0, N[NRAW];
    for (int p = 0; p < 3; ++p) {
        CHECK(aim_eval_ao_jet(w, pts[p], 6, a) == AIM_OK, "primitives");
        double d[3] = {pts[p][0] - X[0], pts[p][1] - X[1], pts[p][2] - X[2]};
        for (int mu = 0; mu < NRAW; ++mu) {
            long double v = 1.0L;
            for (int i = 0; i < 3; ++i) v *= poly_derivative(lxyz[3 * mu + i], ex[mu], d[i], 0);
            double n = (double)((long double)a[mu] / v); /* the normalization, from the value */
            if (p == 0) N[mu] = n;
            else norm_spread = fmax(norm_spread, fabs(n / N[mu] - 1.0));
            for (int order = 1; order <= 6; ++order) {
                long double ref[28], scale = 0.0L;
                int m = 0;
                for (int lx = order; lx >= 0; --lx)
                    for (int ly = order - lx; ly >= 0; --ly, ++m) {
                        ref[m] = (long double)N[mu] * poly_derivative(lxyz[3 * mu], ex[mu], d[0], lx) *
                                 poly_derivative(lxyz[3 * mu + 1], ex[mu], d[1], ly) *
                                 poly_derivative(lxyz[3 * mu + 2], ex[mu], d[2], order - lx - ly);
                        if (fabsl(ref[m]) > scale) scale = fabsl(ref[m]);
                    }
                for (int k = 0; k < m; ++k) {
                    double got = a[(size_t)(AIM_AO_JET_NCOMP(order - 1) + k) * NRAW + mu];
                    worst = fmax(worst, (double)(fabsl((long double)got - ref[k]) / scale));
                }
            }
        }
    }
    CHECK(norm_spread < 1e-13, "primitive normalizations differ between points: %.2e", norm_spread);
    CHECK(worst < 1e-11, "primitives against the polynomial recursion: %.2e", worst);
    printf("ok: every power to total 8, orders 1 to 6, against the polynomial recursion: %.1e\n", worst);
    free(a);
    aim_wfn_destroy(w);
    return 0;
}

static int check_large_order_zero_cache(void)
{
    enum { n_prims = 64 * (AIM_AO_JET_MAX_ORDER + 1) + 1 };
    const double z = 1.0, center[3] = {0.0, 0.0, 0.0};
    const int32_t atom = 0, angular = 1, n = n_prims;
    const double occupation = 1.0, orbital[3] = {1.0, 0.0, 0.0};
    double exponents[n_prims], weights[n_prims];
    for (int i = 0; i < n_prims; ++i) {
        exponents[i] = 0.5 + (double)i / n_prims;
        weights[i] = 1.0 / n_prims;
    }
    aim_wfn *wfn = aim_wfn_create_gto(1, &z, center, 1, &atom, &angular, &n,
                                      exponents, weights, 1, 1, 1, &occupation, orbital);
    CHECK(wfn, "contracted shell with a heap-sized Gaussian cache");
    const double point[3] = {0.29, -0.17, 0.39};
    double value[3], jet[12];
    int32_t value_rc = aim_eval_ao_jet(wfn, point, 0, value);
    int32_t jet_rc = aim_eval_ao_jet(wfn, point, 1, jet);
    aim_wfn_destroy(wfn);
    CHECK(value_rc == AIM_OK && jet_rc == AIM_OK && isfinite(value[0]) && value[0] != 0.0 &&
          memcmp(value, jet, sizeof(value)) == 0,
          "the heap-backed value-only cache agrees with the gradient evaluation");
    return 0;
}

static int check_high_orders(void)
{
    aim_wfn *wsh = shells(2, 1);
    CHECK(wsh != NULL, "high-order d shell");
    int32_t nao = aim_wfn_nao(wsh);
    double *a64 = malloc((size_t)NMAX * (size_t)nao * sizeof(double));
    double *aprt = malloc((size_t)AIM_AO_JET_NCOMP(16) * (size_t)nao * sizeof(double));
    CHECK(a64 && aprt, "high-order shell memory");
    const double pt[3] = {0.37, -0.21, 0.19};
    CHECK(aim_eval_ao_jet(wsh, pt, AIM_AO_JET_MAX_ORDER, a64) == AIM_OK, "d-shell order 64");
    static const int prefix_orders[4] = {0, 2, 6, 16};
    for (int k = 0; k < 4; ++k) {
        int ord = prefix_orders[k];
        CHECK(aim_eval_ao_jet(wsh, pt, ord, aprt) == AIM_OK, "d-shell order %d", ord);
        CHECK(memcmp(aprt, a64, (size_t)AIM_AO_JET_NCOMP(ord) * (size_t)nao * sizeof(double)) == 0,
              "d-shell prefix mismatch at order %d", ord);
    }
    free(aprt);
    free(a64);
    aim_wfn_destroy(wsh);

    const double Z = 6.0, X[3] = {0.1, -0.2, 0.3}, ex[2] = {0.42, 0.37}, occ[2] = {1.0, 1.0};
    const int32_t cen[2] = {0, 0}, lxyz[6] = {1, 0, 0, 0, 1, 1};
    const double C[4] = {1.0, 0.0, 0.0, 1.0};
    aim_wfn *wp = aim_wfn_create_raw_prims(1, &Z, X, 2, cen, NULL, lxyz, ex, 2, occ, C, NULL, 0, NULL, NULL, NULL);
    CHECK(wp != NULL, "high-order raw p/d primitives");
    double *raw = malloc((size_t)NMAX * 2u * sizeof(double));
    CHECK(raw != NULL, "high-order raw memory");
    const double r[3] = {0.45, -0.35, 0.25};
    CHECK(aim_eval_ao_jet(wp, r, AIM_AO_JET_MAX_ORDER, raw) == AIM_OK, "raw order 64");
    double d[3] = {r[0] - X[0], r[1] - X[1], r[2] - X[2]};
    double worst = 0.0;
    static const int hi[3] = {7, 16, 64};
    for (int mu = 0; mu < 2; ++mu) {
        long double v0 = 1.0L;
        for (int i = 0; i < 3; ++i) v0 *= poly_derivative(lxyz[3 * mu + i], ex[mu], d[i], 0);
        long double norm = (long double)raw[mu] / v0;
        for (int hi_i = 0; hi_i < 3; ++hi_i) {
            int ord = hi[hi_i];
            int probes[3][3] = {{ord, 0, 0}, {ord / 2, ord - ord / 2, 0}, {ord - 2, 1, 1}};
            for (int pi = 0; pi < 3; ++pi) {
                int lx = probes[pi][0], ly = probes[pi][1], lz = probes[pi][2];
                long double ref = norm * poly_derivative(lxyz[3 * mu], ex[mu], d[0], lx) *
                                  poly_derivative(lxyz[3 * mu + 1], ex[mu], d[1], ly) *
                                  poly_derivative(lxyz[3 * mu + 2], ex[mu], d[2], lz);
                double got = raw[(size_t)AIM_AO_JET_INDEX(lx, ly, lz) * 2u + (size_t)mu];
                long double den = fabsl(ref) > 1e-30L ? fabsl(ref) : 1.0L;
                worst = fmax(worst, (double)(fabsl((long double)got - ref) / den));
            }
        }
    }
    CHECK(worst < 1e-10, "high-order AO jet vs polynomial recursion: %.2e", worst);
    free(raw);
    aim_wfn_destroy(wp);
    return 0;
}

int main(void)
{
    CHECK(check_indices() == 0, "indices");
    CHECK(check_large_order_zero_cache() == 0, "large order-zero Gaussian cache");
    const double pts[3][3] = {{0.55, 0.35, -0.2}, {-0.9, 0.4, 0.75}, {1.7, -1.2, 0.3}};
    double worst = 0.0;
    for (int cart = 0; cart <= 1; ++cart)
        for (int32_t l = 0; l <= 6; ++l) {
            aim_wfn *w = shells(l, cart);
            char what[48];
            snprintf(what, sizeof what, "l = %d, %s", (int)l, cart ? "Cartesian" : "spherical");
            CHECK(w != NULL, "%s", what);
            CHECK(check_status(w) == 0, "%s", what);
            for (int p = 0; p < 3; ++p) {
                CHECK(check_bits(w, pts[p], what) == 0, "%s", what);
                CHECK(check_differences(w, pts[p], 1e-3, &worst, what) == 0, "%s", what);
            }
            aim_wfn_destroy(w);
        }
    CHECK(worst < 1e-8, "shells s to i against differences of the order below: %.2e", worst);
    printf("ok: shells s to i, orders 3 to 6 against differences of the order below: %.1e\n", worst);
    {
        char path[1024];
        snprintf(path, sizeof path, "%s/tests/data/h2co_pbe0_def2tzvp.wfx", AIM_SOURCE_DIR);
        int32_t fmt = 0, perm = 0, st = 0;
        double ortho = 0.0;
        aim_wfn *w = aim_wfn_load_file(path, &fmt, &ortho, &perm, &st);
        CHECK(w != NULL, "h2co: %d", (int)st);
        const double far[3][3] = {{3.0, 2.0, 1.0}, {-2.5, 2.2, 0.5}, {1.8, -2.1, -2.4}};
        double wf = 0.0;
        for (int p = 0; p < 3; ++p) {
            CHECK(check_bits(w, far[p], "h2co") == 0, "h2co");
            CHECK(check_differences(w, far[p], 3e-4, &wf, "h2co") == 0, "h2co");
        }
        CHECK(wf < 1e-7, "h2co against differences: %.2e", wf);
        printf("ok: h2co def2-TZVP, orders 3 to 6 against differences of the order below: %.1e\n", wf);
        aim_wfn_destroy(w);
    }
    CHECK(check_primitives() == 0, "primitives");
    CHECK(check_high_orders() == 0, "high orders");
    return 0;
}
