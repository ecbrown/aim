/*
 * test_toy.c -- the toy density model (toy/aim_toy.h): derivatives against differences, one-centre exact
 * solutions, closed-form integrals against independent quadrature, and known topology.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_toy.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846

static int failures = 0, checks = 0;

static void expect(int ok, const char *what, double got, double want)
{
    ++checks;
    if (!ok) {
        ++failures;
        printf("FAIL %s: got %.15g, want %.15g\n", what, got, want);
    }
}

static void close_to(double got, double want, double tol, const char *what)
{
    expect(fabs(got - want) <= tol, what, got, want);
}

static const int i2[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}};
static const int i3[10][3] = {{0, 0, 0}, {1, 1, 1}, {2, 2, 2}, {0, 0, 1}, {0, 0, 2},
                              {0, 1, 1}, {1, 1, 2}, {0, 2, 2}, {1, 2, 2}, {0, 1, 2}};

/* every function kind, complex coefficients, an incoherent group, a moving and a smoothed centre */
static void mixed_model(qtoy_model *md)
{
    qtoy_model_init(md, 1.3, -0.9);
    qtoy_add_center(md, -0.7, 0.2, 0.1, 1.2, 40.0);
    qtoy_add_center(md, 0.8, -0.3, 0.4, 0.8, HUGE_VAL);
    qtoy_add_center(md, 0.1, 0.9, -0.5, 1.0, 5.0);
    md->center[0].amp[0] = 0.3;
    md->center[0].amp[2] = -0.2;
    md->center[0].omega = qtoy_vibration_frequency(8.0, 40.0);
    md->center[0].phase = 0.4;
    md->center[1].smooth = 0.2;
    for (int kind = 0; kind < 5; ++kind) qtoy_add_orbital(md, kind % 3, kind, kind % 3, 0.8 + 0.1 * kind);
    qtoy_add_orbital(md, 0, QTOY_SLATER_2P, 1, 1.0);
    qtoy_add_orbital(md, 1, QTOY_SLATER_1S, 0, 1.1);
    qtoy_add_mode(md, 0, -0.9);
    qtoy_add_mode(md, 0, -0.35);
    qtoy_add_mode(md, 1, 0.2);
    md->weight[1] = 0.4;
    for (int m = 0; m < 3; ++m) {
        for (int i = 0; i < md->n_orbital; ++i) {
            qtoy_set_coef(md, m, i, 0.5 * cos(1.7 * m + 0.9 * i), 0.4 * sin(0.6 * m + 2.3 * i));
        }
    }
}

static void test_derivatives(void)
{
    qtoy_model md;
    mixed_model(&md);
    expect(qtoy_check(&md) == 0, "mixed model is valid", 0, 0);
    double worst = 0.0;
    for (int s = 0; s < 40; ++s) {
        double x[3] = {1.7 * sin(1.0 + s), 1.3 * cos(2.0 * s), 1.1 * sin(0.7 * s + 2.0)}, t = 0.37 * s;
        qtoy_jet j, p, m;
        const double h = 1e-5;
        qtoy_eval(&md, x, t, 3, 1, 0, &j);
        double scale = j.abs_rho + 1e-30;
        for (int a = 0; a < 4; ++a) {
            double y[3] = {x[0], x[1], x[2]}, z[3] = {x[0], x[1], x[2]}, tp = t, tm = t;
            if (a < 3) { y[a] += h; z[a] -= h; }
            else { tp += h; tm -= h; }
            qtoy_eval(&md, y, tp, 3, 1, 0, &p);
            qtoy_eval(&md, z, tm, 3, 1, 0, &m);
            double d1 = (p.rho - m.rho) / (2 * h);
            worst = fmax(worst, fabs(d1 - (a < 3 ? j.g[a] : j.rt)) / scale);
            for (int b = 0; b < 3; ++b) {
                double d2 = (p.g[b] - m.g[b]) / (2 * h);
                double want = j.gt[b];
                if (a < 3) {
                    for (int k = 0; k < 6; ++k) {
                        if ((i2[k][0] == a && i2[k][1] == b) || (i2[k][0] == b && i2[k][1] == a)) want = j.h[k];
                    }
                }
                worst = fmax(worst, fabs(d2 - want) / scale);
            }
            if (a == 3) {
                worst = fmax(worst, fabs((p.rt - m.rt) / (2 * h) - j.rtt) / scale);
                for (int k = 0; k < 6; ++k) worst = fmax(worst, fabs((p.h[k] - m.h[k]) / (2 * h) - j.ht[k]) / scale);
            } else {
                for (int k = 0; k < 6; ++k) {
                    double d3 = (p.h[k] - m.h[k]) / (2 * h);
                    worst = fmax(worst, fabs(d3 - qtoy_third(&j, i2[k][0], i2[k][1], a)) / scale);
                }
            }
        }
        for (int k = 0; k < 10; ++k) close_to(j.d3[k], qtoy_third(&j, i3[k][2], i3[k][1], i3[k][0]), 0.0, "third order symmetry");
        /* K - G = -(1/4m) lap rho for any amplitudes */
        close_to(j.K - j.G, -0.25 * (j.h[0] + j.h[1] + j.h[2]) / md.m, 1e-12 * (fabs(j.K) + j.G), "K - G identity");
        qtoy_jet sc;
        qtoy_eval(&md, x, t, 2, 0, 1, &sc);
        close_to(sc.rho * exp(sc.log_shift), j.rho, 1e-12 * j.abs_rho, "scaled jet");
    }
    expect(worst < 3e-7, "analytic derivatives against central differences", worst, 0.0);
}

/* a single hydrogenic mode obeys -(1/2 mu) lap psi - |q Z| psi / r = E psi */
static void test_one_centre_exact(void)
{
    for (int kind = QTOY_SLATER_1S; kind <= QTOY_SLATER_2P; ++kind) {
        qtoy_model md;
        qtoy_model_init(&md, 2.0, -1.5);
        qtoy_add_center(&md, 0.1, -0.2, 0.3, 3.0, 11.0);
        qtoy_add_orbital(&md, 0, kind, 2, 1.0);
        int n = kind == QTOY_SLATER_1S ? 1 : 2;
        qtoy_set_coef(&md, qtoy_add_mode(&md, 0, qtoy_level(&md, 0, n)), 0, 1.0, 0.0);
        double mu = qtoy_reduced_mass(&md, 0), a = qtoy_length(&md, 0);
        for (int s = 1; s < 12; ++s) {
            double d[3] = {0.3 * a * s, 0.17 * a * (s % 3), -0.21 * a * s};
            double x[3] = {0.1 + d[0], -0.2 + d[1], 0.3 + d[2]}, r = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            qtoy_jet j;
            qtoy_eval(&md, x, 1.3, 2, 0, 0, &j);
            close_to(j.K * md.m / mu, (qtoy_level(&md, 0, n) + 1.5 * 3.0 / r) * j.rho, 1e-11 * j.rho * (1.5 * 3.0 / r + 10.0),
                     "hydrogenic Schroedinger equation");
        }
        double N, G;
        expect(qtoy_whole_space(&md, 0.0, &N, &G) == 0, "one-centre closed form", 0, 0);
        close_to(N, 1.0, 1e-13, "hydrogenic norm");
        close_to(G * md.m / mu, -qtoy_level(&md, 0, n), 1e-12 * fabs(qtoy_level(&md, 0, n)), "virial theorem of one hydrogenic state");
    }
}

/* the axial density of the 1s + 2p0 superposition, written out independently */
static double axial_1s2p(double z, double t)
{
    double r = fabs(z);
    double a = exp(-r) / sqrt(PI), b = z * exp(-0.5 * r) / (4.0 * sqrt(2.0 * PI));
    return 0.5 * (a * a + b * b) + a * b * cos(0.375 * t);
}

static int axial_extrema(double (*f)(double, double), double t, double lo, double hi)
{
    int n = 0;
    double prev = f(lo, t), dprev = 0.0;
    const int M = 200000;
    for (int i = 1; i <= M; ++i) {
        double v = f(lo + (hi - lo) * i / M, t), d = v - prev;
        if (i > 1 && d * dprev < 0.0) ++n;
        if (d != 0.0) dprev = d;
        prev = v;
    }
    return n;
}

static void test_exact_folds(void)
{
    qtoy_model md;
    double t0, t1;
    qtoy_preset(qtoy_preset_index("hyd-1s2pz"), &md, &t0, &t1);
    for (int s = 0; s < 20; ++s) {
        double x[3] = {0.0, 0.0, -5.0 + 0.53 * s};
        qtoy_jet j;
        qtoy_eval(&md, x, 0.7 * s, 1, 0, 0, &j);
        close_to(j.rho, axial_1s2p(x[2], 0.7 * s), 1e-14, "1s + 2p0 against its closed form");
    }
    qtoy_search s;
    qtoy_search_default(&md, &s);
    s.t1 = t1;
    qtoy_fold f[16];
    int n = qtoy_find_folds(&md, &s, f, 16);
    expect(n == 4, "four folds of the 1s + 2p0 swing", n, 4);
    for (int i = 0; i < n && i < 16; ++i) {
        double lo = f[i].x[2] > 0 ? 1.0 : -6.0, hi = f[i].x[2] > 0 ? 6.0 : -1.0;
        int before = axial_extrema(axial_1s2p, f[i].t - 1e-3, lo, hi);
        int after = axial_extrema(axial_1s2p, f[i].t + 1e-3, lo, hi);
        expect(after - before == (f[i].birth ? 2 : -2), "a fold changes the axial extrema by two", after - before, f[i].birth ? 2 : -2);
        expect(f[i].sig_lo == -3 && f[i].sig_hi == -1, "maximum and bond point pair", f[i].sig_lo, -3);
    }
}

static void test_rotating(void)
{
    qtoy_model md;
    double t0, t1;
    qtoy_preset(qtoy_preset_index("hyd-rotating"), &md, &t0, &t1);
    double w = 0.375;
    for (int s = 0; s < 25; ++s) {
        double x[3] = {1.9 * sin(s + 1.0), 1.7 * cos(3.0 * s), 0.9 * sin(0.3 * s)};
        qtoy_jet j;
        qtoy_eval(&md, x, 0.4 * s, 1, 1, 0, &j);
        close_to(j.rt, -w * (x[0] * j.g[1] - x[1] * j.g[0]), 1e-13 * j.abs_rho, "rigid rotation");
    }
    qtoy_search s;
    qtoy_search_default(&md, &s);
    s.t1 = t1;
    qtoy_cp cp[192];
    int n = qtoy_find_spacetime_cps(&md, &s, cp, 192), full = 0;
    for (int i = 0; i < n; ++i) full += cp[i].rank == 4;
    expect(n > 0 && full == 0, "a rotating density has no spacetime point of rank 4", full, 0);
}

static double simpson(int i, int n) { return (i == 0 || i == n) ? 1.0 : ((i % 2) ? 4.0 : 2.0); }

static void test_integrals(void)
{
    /* Gaussians with p functions: the trapezoidal rule converges exponentially */
    qtoy_model md;
    qtoy_model_init(&md, 1.5, -1.0);
    qtoy_add_center(&md, -0.4, 0.1, 0.0, 1.0, HUGE_VAL);
    qtoy_add_center(&md, 0.5, -0.2, 0.3, 1.2, HUGE_VAL);
    qtoy_add_orbital(&md, 0, QTOY_GAUSS_S, 0, 0.6);
    qtoy_add_orbital(&md, 1, QTOY_GAUSS_S, 0, 0.45);
    qtoy_add_orbital(&md, 0, QTOY_GAUSS_P, 2, 0.5);
    qtoy_add_orbital(&md, 1, QTOY_GAUSS_P, 0, 0.55);
    qtoy_add_orbital(&md, 1, QTOY_GAUSS_P, 2, 0.55);
    qtoy_add_mode(&md, 0, -1.0);
    qtoy_add_mode(&md, 0, -0.2);
    for (int i = 0; i < 5; ++i) {
        qtoy_set_coef(&md, 0, i, 0.5 - 0.15 * i, 0.1 * i);
        qtoy_set_coef(&md, 1, i, 0.1 * i, 0.3 - 0.1 * i);
    }
    double N, G, Nq = 0.0, Gq = 0.0;
    expect(qtoy_whole_space(&md, 0.8, &N, &G) == 0, "Gaussian closed form", 0, 0);
    const double h = 0.2, L = 9.0;
    int M = (int)(2 * L / h);
    for (int a = 0; a <= M; ++a) {
        for (int b = 0; b <= M; ++b) {
            for (int c = 0; c <= M; ++c) {
                double x[3] = {-L + h * a, -L + h * b, -L + h * c};
                qtoy_jet j;
                qtoy_eval(&md, x, 0.8, 1, 0, 0, &j);
                Nq += j.rho * h * h * h;
                Gq += j.G * h * h * h;
            }
        }
    }
    close_to(N, Nq, 1e-9, "Gaussian overlap against quadrature");
    close_to(G, Gq, 1e-9, "Gaussian kinetic energy against quadrature");

    /* two 1s Slaters, unequal and equal exponents, in prolate spheroidal coordinates */
    for (int k = 0; k < 2; ++k) {
        const double R = 1.7;
        qtoy_model_init(&md, 1.0, -1.0);
        qtoy_add_center(&md, 0.0, 0.0, -0.5 * R, 1.0, HUGE_VAL);
        qtoy_add_center(&md, 0.0, 0.0, 0.5 * R, k ? 1.0 : 1.9, HUGE_VAL);
        qtoy_add_orbital(&md, 0, QTOY_SLATER_1S, 0, 1.0);
        qtoy_add_orbital(&md, 1, QTOY_SLATER_1S, 0, 1.0);
        qtoy_add_mode(&md, 0, 0.0);
        qtoy_set_coef(&md, 0, 0, 0.7, 0.0);
        qtoy_set_coef(&md, 0, 1, 0.4, 0.2);
        expect(qtoy_whole_space(&md, 0.0, &N, &G) == 0, "two-centre Slater closed form", 0, 0);
        Nq = Gq = 0.0;
        const int Mx = 1200, Me = 400;
        for (int a = 0; a <= Mx; ++a) {
            double u = (double)a / Mx, xi = 1.0 + 30.0 * u * u, dxi = 60.0 * u;
            for (int b = 0; b <= Me; ++b) {
                double eta = -cos(PI * b / Me), deta = PI * sin(PI * b / Me);
                double s = sqrt(fmax((xi * xi - 1.0) * (1.0 - eta * eta), 0.0));
                double x[3] = {0.5 * R * s, 0.0, 0.5 * R * xi * eta};
                double w = simpson(a, Mx) * simpson(b, Me) / 9.0 / Mx / Me * dxi * deta * 2.0 * PI * R * R * R / 8.0 * (xi * xi - eta * eta);
                if (w == 0.0) continue;
                qtoy_jet j;
                qtoy_eval(&md, x, 0.0, 1, 0, 0, &j);
                Nq += w * j.rho;
                Gq += w * j.G;
            }
        }
        close_to(N, Nq, 2e-8, "Slater overlap against quadrature");
        close_to(G, Gq, 2e-8, "Slater kinetic energy against quadrature");
    }

    double t0, t1;
    qtoy_preset(qtoy_preset_index("hyd-shells"), &md, &t0, &t1);
    for (int k = 0; k < 3; ++k) {
        double R = k == 0 ? 0.3 : (k == 1 ? 2.0 : 9.0);
        expect(qtoy_ball_population(&md, 0.0, R, &N) == 0, "ball closed form", 0, 0);
        Nq = 0.0;
        const int Mr = 4000;
        for (int a = 1; a <= Mr; ++a) {
            double r = R * a / Mr, x[3] = {r, 0.0, 0.0};
            qtoy_jet j;
            qtoy_eval(&md, x, 0.0, 1, 0, 0, &j);
            Nq += simpson(a, Mr) * R / Mr / 3.0 * 4.0 * PI * r * r * j.rho;
        }
        close_to(N, Nq, 1e-11, "ball population against quadrature");
    }
}

static void test_scaling(void)
{
    qtoy_model a, b;
    double t0, t1;
    qtoy_preset(qtoy_preset_index("h2plus-swing"), &a, &t0, &t1);
    b = a;
    /* m -> 207 m, q -> 2 q, Z -> 3 Z: lengths shrink and energies grow by the stated factors */
    double len = 1.0 / (207.0 * 2.0 * 3.0), en = 207.0 * 4.0 * 9.0;
    b.m *= 207.0;
    b.q *= 2.0;
    for (int c = 0; c < 2; ++c) {
        b.center[c].Z *= 3.0;
        for (int k = 0; k < 3; ++k) b.center[c].R0[k] *= len;
    }
    for (int m = 0; m < 2; ++m) b.mode[m].energy *= en;
    double norm = pow(len, -3.0);
    for (int s = 0; s < 20; ++s) {
        double x[3] = {0.3 * sin(s), 0.4 * cos(s), -2.0 + 0.21 * s}, y[3] = {x[0] * len, x[1] * len, x[2] * len};
        qtoy_jet j, k;
        qtoy_eval(&a, x, 0.9 * s, 1, 1, 0, &j);
        qtoy_eval(&b, y, 0.9 * s / en, 1, 1, 0, &k);
        close_to(k.rho / norm, j.rho, 1e-12 * j.abs_rho, "length scaling of the density");
        close_to(k.rt / (norm * en), j.rt, 1e-12 * j.abs_rho, "time scaling of the density");
    }
}

static void test_topology(void)
{
    qtoy_model md;
    double t0, t1;
    qtoy_search s;
    qtoy_cp cp[192];
    struct {
        const char *name;
        double      frac;
        int         n, b, r, c;
    } want[] = {{"h2-bond", 0.0, 2, 1, 0, 0},     {"h3-ring", 0.25, 3, 3, 1, 0},     {"h4-cage", 0.25, 4, 6, 4, 1},
                {"umbilic", 0.0, 3, 3, 1, 0},     {"path-switch", 0.0, 3, 3, 1, 0},  {"h2plus-swing", 1.0 / 6, 2, 1, 0, 0},
                {"hyd-1s2pz", 1.0 / 6, 1, 0, 0, 0}};
    for (size_t i = 0; i < sizeof(want) / sizeof(want[0]); ++i) {
        qtoy_preset(qtoy_preset_index(want[i].name), &md, &t0, &t1);
        qtoy_search_default(&md, &s);
        int n = qtoy_find_cps(&md, &s, t0 + want[i].frac * (t1 - t0), cp, 192), c[4];
        int ph = qtoy_poincare_hopf(cp, n, c);
        expect(ph == 1, want[i].name, ph, 1);
        expect(c[0] == want[i].n && c[1] == want[i].b && c[2] == want[i].r && c[3] == want[i].c, want[i].name,
               1000 * c[0] + 100 * c[1] + 10 * c[2] + c[3], 1000 * want[i].n + 100 * want[i].b + 10 * want[i].r + want[i].c);
    }
    /* zeros of a density are minima: rank and signature agree */
    qtoy_preset(qtoy_preset_index("node-point"), &md, &t0, &t1);
    qtoy_search_default(&md, &s);
    int n = qtoy_find_cps(&md, &s, 0.0, cp, 192), isolated = 0;
    for (int i = 0; i < n; ++i) {
        if (cp[i].flags & QTOY_CP_NODE) {
            expect(cp[i].rank == cp[i].signature, "a zero of rho is a minimum", cp[i].signature, cp[i].rank);
            isolated += cp[i].rank == 3;
        }
    }
    expect(isolated == 2, "two isolated zeros of three incoherent p states", isolated, 2);
    /* deterministic */
    qtoy_cp again[192];
    int m = qtoy_find_cps(&md, &s, 0.0, again, 192);
    expect(m == n && memcmp(cp, again, (size_t)n * sizeof(qtoy_cp)) == 0, "repeated search is bit identical", m, n);
}

/* the H2+ swing: spacetime points at the turning instants and at the midpoint a quarter period later, folds in two
 * mirror sets */
static void test_swing(void)
{
    qtoy_model md;
    double t0, t1;
    qtoy_preset(qtoy_preset_index("h2plus-smooth"), &md, &t0, &t1);
    qtoy_search s;
    qtoy_search_default(&md, &s);
    s.t1 = t1;
    qtoy_cp cp[192];
    int n = qtoy_find_spacetime_cps(&md, &s, cp, 192), mid = 0, max4 = 0;
    for (int i = 0; i < n; ++i) {
        if (cp[i].flags) continue;
        double u = cp[i].t / t1;
        if (fabs(cp[i].x[2]) < 1e-6) {
            ++mid;
            expect(cp[i].signature == -2 && (fabs(u - 0.25) < 1e-8 || fabs(u - 0.75) < 1e-8), "midpoint at a quarter period", u, 0.25);
        } else {
            expect(fabs(u) < 1e-8 || fabs(u - 0.5) < 1e-8, "other points at the turning instants", u, 0.0);
            max4 += cp[i].signature == -4;
        }
    }
    expect(mid == 2 && max4 == 2, "two midpoint events and two spacetime maxima", 10 * mid + max4, 22);
    qtoy_fold f[32];
    int nf = qtoy_find_folds(&md, &s, f, 32);
    expect(nf == 8, "eight folds per period", nf, 8);
    for (int i = 0; i < nf; ++i) {
        int mirrored = 0;
        for (int k = 0; k < nf; ++k) {
            mirrored |= fabs(f[k].t - (t1 - f[i].t)) < 1e-7 && fabs(f[k].x[2] - f[i].x[2]) < 1e-6 && f[k].birth != f[i].birth;
        }
        expect(mirrored, "time reversal turns a birth into a death", f[i].t, t1 - f[i].t);
    }
}

static void test_inertia(void)
{
    const double heavy[16] = {-1e9, 0, 0, 0, 0, -1e9, 0, 0, 0, 0, -1e9, 0, 0, 0, 0, -1e-2};
    int p, m;
    double w[4];
    qtoy_inertia(4, heavy, NULL, 1e-12, &p, &m, w);
    expect(p == 0 && m == 4, "heavy-atom curvatures keep rank 4", p + m, 4);
    const double stationary[16] = {-2, 0, 0, 0, 0, -2, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0};
    qtoy_inertia(4, stationary, NULL, 1e-7, &p, &m, w);
    expect(p == 1 && m == 2, "a zero time row gives rank 3", p + m, 3);
    double re[4], im[4];
    const double diag[16] = {-1, 0, 0, 0, 0, -2, 0, 0, 0, 0, -3, 0, 0, 0, 0, -4};
    qtoy_flow4_spectrum(diag, QTOY_LORENTZIAN, 2.0, re, im);
    int up = 0;
    for (int i = 0; i < 4; ++i) up += re[i] > 0.0;
    expect(up == 1, "a spacetime maximum is a saddle of the Lorentzian flow", up, 1);
    qtoy_flow4_spectrum(diag, QTOY_EUCLIDEAN, 2.0, re, im);
    up = 0;
    for (int i = 0; i < 4; ++i) up += re[i] > 0.0;
    expect(up == 0, "and an attractor of the Euclidean one", up, 0);
}

static void test_text(void)
{
    qtoy_model md, back;
    mixed_model(&md);
    FILE *f = tmpfile();
    expect(f != NULL, "tmpfile for the text round trip", 0, 1);
    if (!f) return;
    fprintf(f, "# a comment\n");
    qtoy_model_write(&md, f);
    rewind(f);
    expect(qtoy_model_read(&back, f) == 0, "model reads back", 0, 0);
    fclose(f);
    qtoy_jet a, b;
    double x[3] = {0.3, 0.2, -0.4};
    qtoy_eval(&md, x, 0.6, 3, 1, 0, &a);
    qtoy_eval(&back, x, 0.6, 3, 1, 0, &b);
    expect(a.rho == b.rho && a.rtt == b.rtt && a.d3[9] == b.d3[9], "text form is exact", b.rho, a.rho);
}

int main(void)
{
    test_derivatives();
    test_one_centre_exact();
    test_exact_folds();
    test_rotating();
    test_integrals();
    test_scaling();
    test_topology();
    test_swing();
    test_inertia();
    test_text();
    printf("%d checks, %d failures\n", checks, failures);
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
