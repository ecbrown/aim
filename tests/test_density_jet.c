/*
 * test_density_jet.c -- aim_eval_density_jet: statuses; the same bits for every order and output asked for, and for
 * orders 0 to 2 the bits of aim_eval_density_batch; orders 3 to 6 against differences; the imprecision mask as
 * CONVENTIONS.md 4.6 defines it, recomputed here; a cancellation in the orbital coefficients, flagged, its errors within
 * the bound against a closed form; orders that vanish as a whole (a critical point, an inversion center, a node) and
 * symmetry zeros, not flagged; core densities, far points and points that are not finite.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

#define N6   AIM_AO_JET_NCOMP(6)
#define NMAX AIM_AO_JET_NCOMP(AIM_AO_JET_MAX_ORDER)

static int first_of(int n) { return n ? AIM_AO_JET_NCOMP(n - 1) : 0; }

/* the criterion of CONVENTIONS.md 4.6, from the derivatives and bounds to order 6 */
static double order_norm(const double *D, int n)
{
    double fact[7] = {1, 1, 2, 6, 24, 120, 720}, s = 0.0, big = 0.0;
    for (int c = first_of(n); c < AIM_AO_JET_NCOMP(n); ++c) big = fmax(big, fabs(D[c]));
    if (!(big > 0.0) || !isfinite(big)) return big;
    int c = first_of(n);
    for (int lx = n; lx >= 0; --lx)
        for (int ly = n - lx; ly >= 0; --ly, ++c) {
            double q = D[c] / big;
            s += fact[n] / (fact[lx] * fact[ly] * fact[n - lx - ly]) * q * q;
        }
    return big * sqrt(s);
}
static int order_fails(const double *D, const double *E, int n, double size)
{
    for (int c = first_of(n); c < AIM_AO_JET_NCOMP(n); ++c)
        if (!isfinite(D[c]) || !isfinite(E[c]) || (E[c] > sqrt(DBL_EPSILON) * size && E[c] > AIM_DENSITY_JET_FLOOR))
            return 1;
    return 0;
}
static int32_t spec_mask(const double *D, const double *E)
{
    double T[7];
    int own[7];
    for (int n = 0; n <= 6; ++n) {
        T[n] = order_norm(D, n);
        own[n] = order_fails(D, E, n, T[n]);
    }
    int32_t mask = 0;
    for (int n = 0; n <= 6; ++n) {
        if (!own[n]) continue;
        if (T[n] <= order_norm(E, n)) { /* it vanishes as a whole */
            double size = T[n];
            for (int m = n + 1; m <= 6; ++m)
                if (!own[m]) size = fmax(size, T[m] * pow(AIM_DENSITY_JET_LENGTH, m - n));
            if (!order_fails(D, E, n, size)) continue;
        }
        mask |= (int32_t)1 << n;
    }
    return mask;
}

/* one point: every order and choice of outputs give the same bits; orders 0 to 2 are the batch's; the mask is the
 * criterion's; the estimate does not exceed the bound. Returns the mask of order 6. */
static int check_point(const aim_wfn *w, const double r[3], int32_t *mask_out, const char *what)
{
    double D[N6], E[N6], S[N6], d[N6], e[N6], s[N6];
    int32_t mask = -1;
    int32_t st = aim_eval_density_jet(w, r, 6, D, E, S, &mask);
    CHECK(st == (mask ? AIM_ERR_PRECISION : AIM_OK), "%s: status %d with mask 0x%02x", what, (int)st, (unsigned)mask);
    CHECK(mask == spec_mask(D, E), "%s: mask 0x%02x, criterion 0x%02x", what, (unsigned)mask, (unsigned)spec_mask(D, E));
    for (int c = 0; c < N6; ++c) CHECK(!(S[c] > E[c]), "%s: estimate above bound at %d", what, c);
    for (int n = 0; n <= 6; ++n) {
        int32_t m = -1;
        st = aim_eval_density_jet(w, r, n, d, e, s, &m);
        CHECK(m == (mask & ((2 << n) - 1)) && st == (m ? AIM_ERR_PRECISION : AIM_OK), "%s: order %d: mask 0x%02x of 0x%02x",
              what, n, (unsigned)m, (unsigned)mask);
        size_t sz = (size_t)AIM_AO_JET_NCOMP(n) * sizeof(double);
        CHECK(!memcmp(d, D, sz) && !memcmp(e, E, sz) && !memcmp(s, S, sz), "%s: order %d: other bits", what, n);
        double only[N6];
        CHECK(aim_eval_density_jet(w, r, n, only, NULL, NULL, NULL) == st && !memcmp(only, D, sz), "%s: order %d: no outputs",
              what, n);
    }
    double rho, g[3], H[9];
    CHECK(aim_eval_density_batch(NULL, w, 1, r, 2, 0, &rho, g, H, NULL, NULL, NULL) == AIM_OK, "%s: batch", what);
    const double batch[10] = {rho, g[0], g[1], g[2], H[0], H[1], H[2], H[4], H[5], H[8]};
    CHECK(!memcmp(batch, D, sizeof batch), "%s: orders 0 to 2 differ from the batch", what);
    if (mask_out) *mask_out = mask;
    return 0;
}

/* orders 3 to 6 against fourth-order central differences of the order below, relative to the largest of the order */
static int check_differences(const aim_wfn *w, const double r[3], double h, double *worst, const char *what)
{
    static const double off[4] = {-2.0, -1.0, 1.0, 2.0};
    double D[N6], q[12][N6];
    CHECK(aim_eval_density_jet(w, r, 6, D, NULL, NULL, NULL) == AIM_OK, "%s", what);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 4; ++j) {
            double x[3] = {r[0], r[1], r[2]};
            x[i] += off[j] * h;
            CHECK(aim_eval_density_jet(w, x, 5, q[4 * i + j], NULL, NULL, NULL) == AIM_OK, "%s", what);
        }
    for (int n = 3; n <= 6; ++n) {
        double big = 0.0;
        for (int c = first_of(n); c < AIM_AO_JET_NCOMP(n); ++c) big = fmax(big, fabs(D[c]));
        for (int lx = 0; lx <= n; ++lx)
            for (int ly = 0; ly <= n - lx; ++ly) {
                int e[3] = {lx, ly, n - lx - ly};
                for (int i = 0; i < 3; ++i) {
                    if (!e[i]) continue;
                    --e[i];
                    int low = AIM_AO_JET_INDEX(e[0], e[1], e[2]);
                    ++e[i];
                    double fd = (q[4 * i][low] - 8.0 * q[4 * i + 1][low] + 8.0 * q[4 * i + 2][low] - q[4 * i + 3][low]) /
                                (12.0 * h);
                    *worst = fmax(*worst, fabs(fd - D[AIM_AO_JET_INDEX(e[0], e[1], e[2])]) / big);
                }
            }
    }
    return 0;
}

static aim_wfn *load(const char *name)
{
    char path[1024];
    snprintf(path, sizeof path, "%s/tests/data/%s", AIM_SOURCE_DIR, name);
    int32_t fmt = 0, perm = 0, st = 0;
    double ortho = 0.0;
    return aim_wfn_load_file(path, &fmt, &ortho, &perm, &st);
}

/* two centers with contracted shells s to f and three orbitals */
static aim_wfn *shells(int32_t cart)
{
    const double Z[2] = {8.0, 1.0}, xyz[6] = {0.1, -0.2, 0.3, 1.2, 0.8, -0.7};
    const int32_t at[4] = {0, 0, 1, 1}, l[4] = {0, 2, 1, 3}, np[4] = {2, 1, 2, 1};
    const double ex[6] = {2.9, 0.47, 0.8, 1.7, 0.31, 0.9}, cf[6] = {0.6, 0.5, 1.0, 0.8, -0.3, 1.0}, occ[3] = {2.0, 1.3, 0.4};
    double C[3 * 24];
    for (int k = 0; k < 3 * 24; ++k) C[k] = 0.3 * sin(1.7 * k + 0.3);
    return aim_wfn_create_gto(2, Z, xyz, 4, at, l, np, ex, cf, cart, 0, 3, occ, C);
}

/* raw primitives (s, p, d) on two centers, with a core density */
static aim_wfn *raw_with_core(void)
{
    const double Z[2] = {6.0, 1.0}, xyz[6] = {0.0, 0.0, 0.0, 0.9, 0.5, -0.3};
    const int32_t cen[5] = {0, 0, 1, 0, 1};
    const int32_t lxyz[15] = {0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 2};
    const double ex[5] = {2.1, 0.8, 0.9, 1.2, 0.6}, occ[2] = {2.0, 1.0};
    const double C[10] = {0.7, 0.3, 0.2, 0.1, -0.2, 0.1, -0.5, 0.6, 0.3, 0.2};
    aim_wfn *w = aim_wfn_create_raw_prims(2, Z, xyz, 5, cen, NULL, lxyz, ex, 2, occ, C, NULL, 0, NULL, NULL, NULL);
    const int32_t ea[2] = {0, 1}, et[2] = {1, 1};
    const double ee[2] = {30.0, 5.0}, ec[2] = {1.5, 0.2};
    if (w && aim_wfn_set_edf_primitives(w, 2, ea, et, ee, ec) != AIM_OK) {
        aim_wfn_destroy(w);
        w = NULL;
    }
    return w;
}

static int check_statuses(const aim_wfn *w)
{
    double D[N6], E[N6], S[N6];
    int32_t m = 99;
    const double r[3] = {0.3, 0.2, -0.1}, bad[2][3] = {{NAN, 0.0, 0.0}, {0.0, INFINITY, 0.0}};
    for (int c = 0; c < N6; ++c) D[c] = E[c] = S[c] = 7.25;
    CHECK(aim_eval_density_jet(NULL, r, 0, D, E, S, &m) == AIM_ERR_ARG &&
              aim_eval_density_jet(w, NULL, 0, D, E, S, &m) == AIM_ERR_ARG &&
              aim_eval_density_jet(w, r, 0, NULL, E, S, &m) == AIM_ERR_ARG &&
              aim_eval_density_jet(w, r, -1, D, E, S, &m) == AIM_ERR_ARG &&
              aim_eval_density_jet(w, r, AIM_AO_JET_MAX_ORDER + 1, D, E, S, &m) == AIM_ERR_ARG &&
              aim_eval_density_jet(w, bad[0], 2, D, E, S, &m) == AIM_ERR_ARG &&
              aim_eval_density_jet(w, bad[1], 2, D, E, S, &m) == AIM_ERR_ARG,
          "refusals");
    for (int c = 0; c < N6; ++c) CHECK(D[c] == 7.25 && E[c] == 7.25 && S[c] == 7.25, "a refused call wrote output");
    CHECK(m == 99, "a refused call wrote the mask");
    return 0;
}

/* d^g/dr exp(-c r^2), one axis: the polynomial factor */
static double hermite(double c, double x, int n)
{
    double h0 = 1.0, h1 = -2.0 * c * x;
    if (!n) return h0;
    for (int m = 1; m < n; ++m) {
        double h2 = -2.0 * c * (x * h1 + m * h0);
        h0 = h1;
        h1 = h2;
    }
    return h1;
}
static double gauss_deriv(double c, const double r[3], const int a[3])
{
    return hermite(c, r[0], a[0]) * hermite(c, r[1], a[1]) * hermite(c, r[2], a[2]) *
           exp(-c * (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]));
}
static const double binom[7][7] = {{1}, {1, 1}, {1, 2, 1}, {1, 3, 3, 1}, {1, 4, 6, 4, 1}, {1, 5, 10, 10, 5, 1},
                                   {1, 6, 15, 20, 15, 6, 1}};
/* psi = exp(-a r^2) - exp(-(a + d) r^2) = exp(-a r^2) (-expm1(-d r^2)): by Leibniz with the second factor's value from
 * expm1 and its derivatives -d^g exp(-d r^2), which are of order d, so that nothing cancels as d goes to 0 */
static double psi_deriv(double a, double d, const double r[3], const int al[3])
{
    double s = 0.0, r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
    for (int x = 0; x <= al[0]; ++x)
        for (int y = 0; y <= al[1]; ++y)
            for (int z = 0; z <= al[2]; ++z) {
                int b[3] = {x, y, z}, g[3] = {al[0] - x, al[1] - y, al[2] - z};
                double second = g[0] + g[1] + g[2] ? -gauss_deriv(d, r, g) : -expm1(-d * r2);
                s += binom[al[0]][x] * binom[al[1]][y] * binom[al[2]][z] * gauss_deriv(a, r, b) * second;
            }
    return s;
}

/* the review's cancellation in the orbital coefficients: two raw s primitives, exponents a and a (1 + delta), the
 * orbital their difference. The batch calls it precise (it cannot see it); the jet flags every order, and its errors
 * stay within the bound, against the closed form. */
static int check_cancellation(void)
{
    static const double dl[3] = {1e-8, 1e-10, 1e-12}, rad[6] = {0.01, 0.05, 0.1, 0.2, 0.3, 0.4};
    static const double dir[3] = {0.48, 0.6, 0.64};
    double worst = 0.0;
    for (int m = 0; m < 3; ++m) {
        const double Z = 1.0, X[3] = {0.0, 0.0, 0.0}, a = 50.0, ex[2] = {50.0, 50.0 * (1.0 + dl[m])}, occ = 1.0,
                     C[2] = {1.0, -1.0};
        const int32_t cen[2] = {0, 0}, lxyz[6] = {0};
        aim_wfn *w = aim_wfn_create_raw_prims(1, &Z, X, 2, cen, NULL, lxyz, ex, 1, &occ, C, NULL, 0, NULL, NULL, NULL);
        CHECK(w != NULL, "the cancelling pair");
        double d = ex[1] - ex[0];
        for (int p = 0; p < 6; ++p) {
            double r[3] = {rad[p] * dir[0], rad[p] * dir[1], rad[p] * dir[2]}, D[N6], E[N6], psi[N6], rho;
            int32_t mask = 0;
            char what[64];
            snprintf(what, sizeof what, "delta %.0e at %.2f", dl[m], rad[p]);
            CHECK(check_point(w, r, &mask, what) == 0, "%s", what);
            CHECK(mask == 0x7f, "%s: mask 0x%02x", what, (unsigned)mask);
            CHECK(aim_eval_density_batch(NULL, w, 1, r, 0, 0, &rho, NULL, NULL, NULL, NULL, NULL) == AIM_OK, "%s", what);
            CHECK(aim_eval_density_jet(w, r, 6, D, E, NULL, NULL) == AIM_ERR_PRECISION, "%s", what);
            int ax[N6][3], c = 0;
            for (int n = 0; n <= 6; ++n)
                for (int lx = n; lx >= 0; --lx)
                    for (int ly = n - lx; ly >= 0; --ly, ++c) {
                        ax[c][0] = lx;
                        ax[c][1] = ly;
                        ax[c][2] = n - lx - ly;
                        psi[c] = psi_deriv(a, d, r, ax[c]);
                    }
            for (int n = 0; n <= 6; ++n) {
                double ref[28], big = 0.0;
                for (int k = first_of(n); k < AIM_AO_JET_NCOMP(n); ++k) {
                    double s = 0.0;
                    for (int x = 0; x <= ax[k][0]; ++x)
                        for (int y = 0; y <= ax[k][1]; ++y)
                            for (int z = 0; z <= ax[k][2]; ++z)
                                s += binom[ax[k][0]][x] * binom[ax[k][1]][y] * binom[ax[k][2]][z] *
                                     psi[AIM_AO_JET_INDEX(x, y, z)] *
                                     psi[AIM_AO_JET_INDEX(ax[k][0] - x, ax[k][1] - y, ax[k][2] - z)];
                    ref[k - first_of(n)] = s;
                    big = fmax(big, fabs(s));
                }
                for (int k = first_of(n); k < AIM_AO_JET_NCOMP(n); ++k) {
                    double err = fabs(D[k] - ref[k - first_of(n)]);
                    CHECK(err <= E[k] + 1e-11 * big, "%s: error %.2e above the bound %.2e (order %d)", what, err, E[k], n);
                    worst = fmax(worst, err / E[k]);
                }
            }
        }
        aim_wfn_destroy(w);
    }
    printf("ok: cancellation in the orbital coefficients flagged at every order; largest error over bound %.2f\n", worst);
    return 0;
}

/* orders that vanish as a whole, and components that symmetry zeroes, are not flagged; real loss beside a critical
 * point is */
static int check_zeros(void)
{
    {
        /* two equal s functions, one bonding orbital: every odd derivative vanishes at the midpoint */
        const double Z[2] = {1.0, 1.0}, xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7}, ex[2] = {0.9, 0.9}, occ = 2.0,
                     C[2] = {0.6, 0.6}, mid[3] = {0.0, 0.0, 0.0};
        const int32_t cen[2] = {0, 1}, lxyz[6] = {0};
        aim_wfn *w = aim_wfn_create_raw_prims(2, Z, xyz, 2, cen, NULL, lxyz, ex, 1, &occ, C, NULL, 0, NULL, NULL, NULL);
        CHECK(w != NULL, "the pair");
        int32_t mask = -1;
        CHECK(check_point(w, mid, &mask, "midpoint") == 0 && mask == 0, "midpoint: mask 0x%02x", (unsigned)mask);
        aim_wfn_destroy(w);
    }
    {
        /* one spherical d shell: closed, and a single orbital (function 2) on its node */
        const double Z = 8.0, X[3] = {0.0, 0.0, 0.0}, ex = 1.2, cf = 1.0;
        const int32_t at = 0, l = 2, np = 1;
        const double pts[3][3] = {{0.7, 0.7, 0.7}, {-0.4, 0.4, -0.4}, {0.9, 0.9, 0.31}};
        double occ[5] = {2, 2, 2, 2, 2}, C[25] = {0};
        for (int i = 0; i < 5; ++i) C[6 * i] = 1.0;
        aim_wfn *w = aim_wfn_create_gto(1, &Z, X, 1, &at, &l, &np, &ex, &cf, 0, 0, 5, occ, C);
        CHECK(w != NULL, "d shell");
        for (int p = 0; p < 3; ++p) {
            int32_t mask = -1;
            CHECK(check_point(w, pts[p], &mask, "closed d shell") == 0 && mask == 0, "closed d shell %d: 0x%02x", p,
                  (unsigned)mask);
        }
        aim_wfn_destroy(w);
        memset(C, 0, sizeof C);
        C[2] = 1.0;
        w = aim_wfn_create_gto(1, &Z, X, 1, &at, &l, &np, &ex, &cf, 0, 0, 1, occ, C);
        CHECK(w != NULL, "d orbital");
        for (int p = 0; p < 3; ++p) {
            int32_t mask = -1;
            CHECK(check_point(w, pts[p], &mask, "d orbital") == 0 && mask == 0, "d orbital %d: 0x%02x", p, (unsigned)mask);
        }
        aim_wfn_destroy(w);
    }
    {
        /* a refined bond point of water, and a point 1e-9 bohr from it, where the gradient is real but half lost */
        aim_wfn *w = load("h2o_rhf_631gs.wfx");
        CHECK(w != NULL, "h2o");
        const double O[3] = {0.0, 0.0, 0.22166487}, H[3] = {0.0, 1.43090062, -0.88665950}; /* from the file */
        double seed[3] = {0.5 * (O[0] + H[0]), 0.5 * (O[1] + H[1]), 0.5 * (O[2] + H[2])};
        aim_cp cp;
        CHECK(aim_refine_and_certify_cp(w, seed, 0.0, &cp) == AIM_OK && cp.signature == -1, "h2o bond point");
        int32_t mask = -1;
        CHECK(check_point(w, cp.xyz, &mask, "bond point") == 0 && mask == 0, "bond point: mask 0x%02x", (unsigned)mask);
        double u[3] = {H[0] - O[0], H[1] - O[1], H[2] - O[2]};
        double n = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
        double near_point[3] = {cp.xyz[0] + 1e-9 * u[0] / n, cp.xyz[1] + 1e-9 * u[1] / n, cp.xyz[2] + 1e-9 * u[2] / n};
        CHECK(check_point(w, near_point, &mask, "beside the bond point") == 0 && (mask & 2), "beside the bond point: 0x%02x",
              (unsigned)mask);
        aim_wfn_destroy(w);
    }
    return 0;
}

static int check_files_and_core(void)
{
    static const char *const files[3] = {"h2o_rhf_631gs.wfx", "h2co_pbe0_def2tzvp.wfx", "lif_rhf_631gd.wfx"};
    const double pts[3][3] = {{0.55, 0.35, -0.2}, {-0.9, 0.4, 0.75}, {1.7, -1.2, 0.3}};
    double worst = 0.0;
    for (int f = 0; f < 3; ++f) {
        aim_wfn *w = load(files[f]);
        CHECK(w != NULL, "%s", files[f]);
        for (int p = 0; p < 3; ++p) {
            int32_t mask = -1;
            CHECK(check_point(w, pts[p], &mask, files[f]) == 0 && mask == 0, "%s: mask 0x%02x", files[f], (unsigned)mask);
            CHECK(check_differences(w, pts[p], 3e-4, &worst, files[f]) == 0, "%s", files[f]);
        }
        const double huge[3] = {1e200, 0.0, 0.0};
        double D[N6];
        CHECK(aim_eval_density_jet(w, huge, 6, D, NULL, NULL, NULL) == AIM_ERR_PRECISION || isfinite(D[0]),
              "%s: a value that is not finite is not precise", files[f]);
        aim_wfn_destroy(w);
    }
    for (int cart = 0; cart <= 1; ++cart) {
        aim_wfn *w = shells(cart);
        CHECK(w != NULL, "shells");
        for (int p = 0; p < 3; ++p) {
            CHECK(check_point(w, pts[p], NULL, "shells") == 0, "shells");
            CHECK(check_differences(w, pts[p], 1e-3, &worst, "shells") == 0, "shells");
        }
        aim_wfn_destroy(w);
    }
    aim_wfn *w = raw_with_core();
    CHECK(w != NULL, "raw primitives with a core density");
    for (int p = 0; p < 3; ++p) {
        CHECK(check_point(w, pts[p], NULL, "core density") == 0, "core density");
        CHECK(check_differences(w, pts[p], 1e-3, &worst, "core density") == 0, "core density");
    }
    {
        const double far[3] = {1e3, -2e3, 3e3};
        double D[N6];
        int32_t mask = -1;
        CHECK(aim_eval_density_jet(w, far, 6, D, NULL, NULL, &mask) == AIM_OK && mask == 0, "far point: 0x%02x",
              (unsigned)mask);
        for (int c = 0; c < N6; ++c) CHECK(D[c] == 0.0, "far point: not zero");
    }
    CHECK(check_statuses(w) == 0, "statuses");
    aim_wfn_destroy(w);
    CHECK(worst < 1e-7, "orders 3 to 6 against differences of the order below: %.2e", worst);
    printf("ok: orders 3 to 6 against differences of the order below: %.1e\n", worst);
    return 0;
}

static int check_multiple_orbital_batches(void)
{
    enum { n_orbitals = 33 };
    const double z = n_orbitals, center[3] = {0.0, 0.0, 0.0};
    int32_t atoms[n_orbitals] = {0}, angular[n_orbitals] = {0}, n_prims[n_orbitals];
    double exponents[n_orbitals], weights[n_orbitals], occupations[n_orbitals];
    double coefficients[n_orbitals * n_orbitals] = {0.0};
    for (int i = 0; i < n_orbitals; ++i) {
        n_prims[i] = 1;
        exponents[i] = 0.4 + 0.1 * i;
        weights[i] = 1.0;
        occupations[i] = 1.0;
        coefficients[i * n_orbitals + i] = 1.0;
    }
    aim_wfn *wfn = aim_wfn_create_gto(1, &z, center, n_orbitals, atoms, angular, n_prims,
                                      exponents, weights, 1, 1, n_orbitals, occupations, coefficients);
    CHECK(wfn, "wavefunction with orbitals in two contraction batches");
    const double point[3] = {0.21, -0.57, 0.33};
    int status = check_point(wfn, point, NULL, "33 orbitals");
    aim_wfn_destroy(wfn);
    return status;
}

static int check_high_orders(void)
{
    double *D = malloc((size_t)NMAX * sizeof(double));
    double *E = malloc((size_t)NMAX * sizeof(double));
    double *S = malloc((size_t)NMAX * sizeof(double));
    double *D16 = malloc((size_t)AIM_AO_JET_NCOMP(16) * sizeof(double));
    CHECK(D && E && S && D16, "high-order density jet memory");

    const double Z = 1.0, X[3] = {0.0, 0.0, 0.0}, alpha = 0.35, occ = 1.0, C = 1.0;
    const int32_t cen = 0, lxyz[3] = {0, 0, 0};
    aim_wfn *ws = aim_wfn_create_raw_prims(1, &Z, X, 1, &cen, NULL, lxyz, &alpha, 1, &occ, &C, NULL, 0, NULL, NULL, NULL);
    CHECK(ws != NULL, "high-order single s-Gaussian");
    const double rs[3] = {0.37, -0.21, 0.19};
    int32_t mask = -1;
    CHECK(aim_eval_density_jet(ws, rs, 16, D16, NULL, NULL, &mask) == AIM_OK && mask == 0, "single Gaussian order 16");
    CHECK(aim_eval_density_jet(ws, rs, AIM_AO_JET_MAX_ORDER, D, E, S, &mask) == AIM_OK && mask == 0,
          "single Gaussian order 64 (mask 0x%x)", (unsigned)mask);
    CHECK(!memcmp(D16, D, (size_t)AIM_AO_JET_NCOMP(16) * sizeof(double)), "order 16 prefix inside order 64");
    for (int c = 0; c < NMAX; ++c) CHECK(!(S[c] > E[c]), "order 64 estimate exceeds bound");
    int c64x = AIM_AO_JET_INDEX(64, 0, 0);
    double ref64 = hermite(2.0 * alpha, rs[0], 64) *
                   exp(-2.0 * alpha * (rs[0] * rs[0] + rs[1] * rs[1] + rs[2] * rs[2]));
    CHECK(fabs(D[c64x] - ref64) <= E[c64x] + 1e-12 * fabs(ref64), "order 64 exact Hermite check");
    aim_wfn_destroy(ws);

    aim_wfn *wsh = shells(0);
    CHECK(wsh != NULL, "shells(0) for high orders");
    const double pts[3] = {0.42, -0.31, 0.27};
    CHECK(aim_eval_density_jet(wsh, pts, 7, D, E, S, &mask) == AIM_OK && mask == 0, "shells order 7");
    CHECK(aim_eval_density_jet(wsh, pts, 16, D16, NULL, NULL, &mask) == AIM_OK && mask == 0, "shells order 16");
    CHECK(aim_eval_density_jet(wsh, pts, AIM_AO_JET_MAX_ORDER, D, E, S, &mask) != AIM_ERR_ARG, "shells order 64");
    CHECK(!memcmp(D16, D, (size_t)AIM_AO_JET_NCOMP(16) * sizeof(double)), "shells order 16 prefix matches order 64");
    aim_wfn_destroy(wsh);

    free(D);
    free(E);
    free(S);
    free(D16);
    return 0;
}

int main(void)
{
    CHECK(check_cancellation() == 0, "cancellation");
    CHECK(check_zeros() == 0, "zeros");
    CHECK(check_multiple_orbital_batches() == 0, "multiple orbital batches");
    CHECK(check_files_and_core() == 0, "files");
    CHECK(check_high_orders() == 0, "high orders");
    return 0;
}
