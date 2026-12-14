/*
 * toy_scan.c -- command line over the toy density: topology of a preset, coverage of critical-point types over
 * presets and random parameter sets, catastrophe search, timings, and the JSON export the web explorer is checked
 * against. Model results only.
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_toy.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXCP 160
#define PI 3.14159265358979323846

static uint64_t rng_next(uint64_t *s)
{
    uint64_t z = (*s += 0x9E3779B97F4A7C15u);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9u;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBu;
    return z ^ (z >> 31);
}

static double rng(uint64_t *s, double a, double b) { return a + (b - a) * ((double)(rng_next(s) >> 11) / 9007199254740992.0); }

static void flags_text(int32_t f, char *out)
{
    out[0] = 0;
    if (f & QTOY_CP_NODE) strcat(out, " node");
    if (f & QTOY_CP_CUSP) strcat(out, " cusp");
    if (f & QTOY_CP_DEGENERATE) strcat(out, " degenerate");
}

static void print_cp(const qtoy_cp *c)
{
    char f[48];
    flags_text(c->flags, f);
    printf("  (%d,%+d) x % .6f % .6f % .6f t %.6f rho %.6e%s\n", (int)c->rank, (int)c->signature, c->x[0], c->x[1],
           c->x[2], c->t, c->rho, f);
}

static void print_fold(const qtoy_fold *f)
{
    printf("  fold t %.8f x % .6f % .6f % .6f %s pair (3,%+d)(3,%+d) nullity %d rho %.5e a %.3e b %.3e\n", f->t,
           f->x[0], f->x[1], f->x[2], f->birth == 1 ? "birth" : (f->birth == 0 ? "death" : "higher"), (int)f->sig_lo,
           (int)f->sig_hi, (int)f->nullity, f->rho, f->a, f->b);
}

static int report(int32_t p, int n_slices)
{
    qtoy_model md;
    double t0, t1;
    if (qtoy_preset(p, &md, &t0, &t1) != 0) return 1;
    qtoy_search s;
    qtoy_search_default(&md, &s);
    s.t0 = t0;
    s.t1 = t1;
    printf("== %s: %s\n", qtoy_preset_name(p), qtoy_preset_about(p));
    qtoy_cp cp[MAXCP];
    for (int k = 0; k < n_slices; ++k) {
        double t = t0 + (t1 - t0) * k / (2.0 * n_slices);
        int32_t n = qtoy_find_cps(&md, &s, t, cp, MAXCP), cnt[4];
        int ndeg = 0;
        for (int i = 0; i < n; ++i) ndeg += (cp[i].flags & QTOY_CP_DEGENERATE) != 0;
        int ph = qtoy_poincare_hopf(cp, n, cnt);
        printf(" t = %.5f: %d points, n %d b %d r %d c %d, n-b+r-c = %d, degenerate samples %d\n", t, (int)n,
               (int)cnt[0], (int)cnt[1], (int)cnt[2], (int)cnt[3], ph, ndeg);
        for (int i = 0; i < n && i < 24; ++i) print_cp(&cp[i]);
        int nb = 0;
        for (int i = 0; i < n && nb < 12; ++i) {
            if (cp[i].signature != -1 || cp[i].flags) continue;
            int32_t e[2];
            qtoy_bond_path(&md, t, cp, n, i, e);
            printf("   path through point %d joins maxima %d and %d\n", i, (int)e[0], (int)e[1]);
            ++nb;
        }
    }
    int32_t n = qtoy_find_spacetime_cps(&md, &s, cp, MAXCP);
    printf(" spacetime points in one period [%.4f, %.4f): %d\n", t0, t1, (int)n);
    for (int i = 0; i < n && i < 30; ++i) print_cp(&cp[i]);
    qtoy_fold f[64];
    int32_t nf = qtoy_find_folds(&md, &s, f, 64);
    printf(" folds: %d\n", (int)nf);
    for (int i = 0; i < nf && i < 24; ++i) print_fold(&f[i]);
    /* events of the cusp class: a saddle running into (or out of) a point nucleus */
    for (int c = 0; c < md.n_center; ++c) {
        double rho, m0 = 0.0, m1;
        int k0 = qtoy_cusp_kind(&md, c, t0 + 1e-4 * (t1 - t0), NULL, NULL);
        double prev = t0 + 1e-4 * (t1 - t0);
        for (int it = 1; it <= 200; ++it) {
            double t = t0 + (t1 - t0) * (it + 1e-4) / 200.0;
            int k1 = qtoy_cusp_kind(&md, c, t, &rho, &m1);
            if (k1 != k0) {
                double lo = prev, hi = t;
                for (int h = 0; h < 50; ++h) {
                    double mid = 0.5 * (lo + hi);
                    if (qtoy_cusp_kind(&md, c, mid, &rho, &m0) == k0) lo = mid;
                    else hi = mid;
                }
                printf("  cusp event: centre %d at t %.8f, cusp signature %+d -> %+d\n", c, lo, k0, k1);
            }
            k0 = k1;
            prev = t;
        }
    }
    return 0;
}

/* ---- coverage ---- */

typedef struct tally {
    int  count;
    char first[96];
} tally;

typedef struct coverage {
    tally s3[4], node[4], deg3[4], cusp[2], nna, st4[5], stnode, stdeg[4], fold[3], high[3];
} coverage;

static void hit(tally *t, const char *who)
{
    if (t->count++ == 0) snprintf(t->first, sizeof(t->first), "%s", who);
}

static int is_nna(const qtoy_model *md, const qtoy_cp *c)
{
    if (c->signature != -3 || (c->flags & (QTOY_CP_DEGENERATE | QTOY_CP_CUSP))) return 0;
    double L = qtoy_extent(md);
    for (int i = 0; i < md->n_center; ++i) {
        double R[3];
        qtoy_center_position(md, i, c->t, R);
        if (hypot(hypot(c->x[0] - R[0], c->x[1] - R[1]), c->x[2] - R[2]) < 0.6 * L) return 0;
    }
    return 1;
}

static void cover(coverage *cv, const qtoy_model *md, const qtoy_search *s, const char *who, int do_folds)
{
    qtoy_cp cp[MAXCP];
    for (int k = 0; k < 4; ++k) {
        double t = s->t0 + (s->t1 - s->t0) * (k == 0 ? 0.0 : 0.173 * k);
        int32_t n = qtoy_find_cps(md, s, t, cp, MAXCP);
        for (int i = 0; i < n; ++i) {
            const qtoy_cp *c = &cp[i];
            if (c->flags & QTOY_CP_CUSP) hit(&cv->cusp[c->signature > 0], who);
            else if (c->flags & QTOY_CP_DEGENERATE) {
                if (c->rank >= 0 && c->rank < 3) hit(&cv->deg3[c->rank], who);
            } else {
                int q = (c->signature + 3) / 2;
                if (c->flags & QTOY_CP_NODE) hit(&cv->node[q], who);
                else hit(&cv->s3[q], who);
                if (is_nna(md, c)) hit(&cv->nna, who);
            }
        }
    }
    int32_t n = qtoy_find_spacetime_cps(md, s, cp, MAXCP);
    for (int i = 0; i < n; ++i) {
        const qtoy_cp *c = &cp[i];
        if (c->flags & QTOY_CP_DEGENERATE) {
            if (c->rank >= 0 && c->rank < 4) hit(&cv->stdeg[c->rank], who);
        } else {
            if (c->flags & QTOY_CP_NODE) hit(&cv->stnode, who);
            hit(&cv->st4[(c->signature + 4) / 2], who);
        }
    }
    if (do_folds) {
        qtoy_fold f[48];
        int32_t nf = qtoy_find_folds(md, s, f, 48);
        for (int i = 0; i < nf; ++i) {
            if (f[i].nullity > 1) hit(&cv->high[1], who);
            else if (f[i].birth < 0) hit(&cv->high[0], who);
            else if (f[i].sig_lo >= -3 && f[i].sig_hi <= 3) hit(&cv->fold[(f[i].sig_lo + 3) / 2], who);
        }
    }
}

static void line(const char *what, const tally *t)
{
    printf("%-34s %7d  %s\n", what, t->count, t->count ? t->first : "-");
}

/* a random model: 2 to 4 Gaussian or smoothed Slater centres, two real or complex modes, optional incoherent third */
static void random_model(qtoy_model *md, uint64_t *s, int family, double *t1)
{
    qtoy_model_init(md, 1.0, -1.0);
    int nc = 2 + (int)(rng_next(s) % 3);
    int slater = family == 1;
    for (int c = 0; c < nc; ++c) {
        qtoy_add_center(md, rng(s, -1.6, 1.6), rng(s, -1.6, 1.6), nc > 3 ? rng(s, -1.6, 1.6) : 0.0, rng(s, 0.8, 1.4),
                        HUGE_VAL);
        if (slater) md->center[c].smooth = 0.2;
        qtoy_add_orbital(md, c, slater ? QTOY_SLATER_1S : QTOY_GAUSS_S, 0, rng(s, 0.6, 1.2));
        qtoy_add_orbital(md, c, slater ? QTOY_SLATER_2P : QTOY_GAUSS_P, (int)(rng_next(s) % 3), rng(s, 0.6, 1.2));
    }
    qtoy_add_mode(md, 0, -1.0);
    qtoy_add_mode(md, 0, -0.5);
    int cplx = family == 2;
    for (int k = 0; k < 2; ++k) {
        for (int i = 0; i < md->n_orbital; ++i) {
            double amp = (i % 2) ? 0.4 : 0.7;
            qtoy_set_coef(md, k, i, rng(s, -amp, amp), cplx ? rng(s, -0.3, 0.3) : 0.0);
        }
    }
    *t1 = 2.0 * PI / 0.5;
}

static int coverage_run(int n_random, uint64_t seed)
{
    coverage cv;
    memset(&cv, 0, sizeof(cv));
    for (int32_t p = 0; p < qtoy_preset_count(); ++p) {
        qtoy_model md;
        double t0, t1;
        qtoy_preset(p, &md, &t0, &t1);
        qtoy_search s;
        qtoy_search_default(&md, &s);
        s.t0 = t0;
        s.t1 = t1;
        s.n_grid = 7;
        s.n_time = 8;
        cover(&cv, &md, &s, qtoy_preset_name(p), 1);
        fprintf(stderr, "preset %s done\n", qtoy_preset_name(p));
    }
    uint64_t st = seed;
    for (int i = 0; i < n_random; ++i) {
        qtoy_model md;
        double t1;
        random_model(&md, &st, i % 3, &t1);
        qtoy_search s;
        qtoy_search_default(&md, &s);
        s.t1 = t1;
        s.n_grid = 6;
        s.n_time = 6;
        char who[96];
        snprintf(who, sizeof(who), "random %d (seed %llu)", i, (unsigned long long)seed);
        cover(&cv, &md, &s, who, i < n_random / 2);
        if (i % 20 == 19) fprintf(stderr, "random %d done\n", i + 1);
    }
    printf("coverage over %d presets and %d random models (seed %llu)\n", (int)qtoy_preset_count(), n_random,
           (unsigned long long)seed);
    printf("%-34s %7s  %s\n", "type", "count", "first found in");
    line("(3,-3) maximum, smooth", &cv.s3[0]);
    line("(3,-1) bond point", &cv.s3[1]);
    line("(3,+1) ring point", &cv.s3[2]);
    line("(3,+3) cage point, rho > 0", &cv.s3[3]);
    line("cusp maximum at a point nucleus", &cv.cusp[0]);
    line("non-nuclear maximum", &cv.nna);
    line("isolated zero of rho, (3,+3)", &cv.node[3]);
    line("degenerate set, rank 0", &cv.deg3[0]);
    line("degenerate set, rank 1", &cv.deg3[1]);
    line("degenerate set, rank 2", &cv.deg3[2]);
    line("(4,-4)", &cv.st4[0]);
    line("(4,-2)", &cv.st4[1]);
    line("(4, 0)", &cv.st4[2]);
    line("(4,+2)", &cv.st4[3]);
    line("(4,+4)", &cv.st4[4]);
    line("isolated spacetime zero, rank 4", &cv.stnode);
    line("spacetime degenerate, rank 1", &cv.stdeg[1]);
    line("spacetime degenerate, rank 2", &cv.stdeg[2]);
    line("spacetime degenerate, rank 3", &cv.stdeg[3]);
    line("fold: pair (-3,-1)", &cv.fold[0]);
    line("fold: pair (-1,+1)", &cv.fold[1]);
    line("fold: pair (+1,+3)", &cv.fold[2]);
    line("cusp or pitchfork (a or b = 0)", &cv.high[0]);
    line("two null directions (umbilic)", &cv.high[1]);
    return 0;
}

/* ---- swallowtail and cusp search on the axis of three collinear Gaussians ----
 * f(z; t, p, q) = rho(0, 0, z); a swallowtail has f' = f'' = f''' = f'''' = 0 and f''''' != 0, with three controls:
 * time, the position p of the third centre and the amplitude q on it. */
static void axis_model(qtoy_model *md, double p, double q)
{
    qtoy_model_init(md, 1.0, -1.0);
    qtoy_add_center(md, 0.0, 0.0, -1.0, 1.0, HUGE_VAL);
    qtoy_add_center(md, 0.0, 0.0, 1.0, 1.0, HUGE_VAL);
    qtoy_add_center(md, 0.0, 0.0, p, 1.0, HUGE_VAL);
    for (int c = 0; c < 3; ++c) qtoy_add_orbital(md, c, QTOY_GAUSS_S, 0, 1.0);
    qtoy_add_mode(md, 0, -1.0);
    qtoy_add_mode(md, 0, -0.6);
    qtoy_set_coef(md, 0, 0, 0.6, 0.0);
    qtoy_set_coef(md, 0, 1, 0.6, 0.0);
    qtoy_set_coef(md, 0, 2, q, 0.0);
    qtoy_set_coef(md, 1, 0, 0.15, 0.0);
    qtoy_set_coef(md, 1, 1, -0.15, 0.0);
}

/* d[k] = f^(k+1); returns rho */
static double axis_derivs(double z, double t, double p, double q, double d[5])
{
    qtoy_model md;
    axis_model(&md, p, q);
    qtoy_jet j, a, b;
    double x[3] = {0.0, 0.0, z}, h = 1e-4;
    qtoy_eval(&md, x, t, 3, 0, 0, &j);
    d[0] = j.g[2];
    d[1] = j.h[2];
    d[2] = j.d3[2];
    x[2] = z + h;
    qtoy_eval(&md, x, t, 3, 0, 0, &a);
    x[2] = z - h;
    qtoy_eval(&md, x, t, 3, 0, 0, &b);
    d[3] = (a.d3[2] - b.d3[2]) / (2.0 * h);
    d[4] = (a.d3[2] - 2.0 * j.d3[2] + b.d3[2]) / (h * h);
    return j.rho;
}

static int solve4(double A[16], double b[4])
{
    for (int c = 0; c < 4; ++c) {
        int p = c;
        for (int r = c + 1; r < 4; ++r) {
            if (fabs(A[4 * r + c]) > fabs(A[4 * p + c])) p = r;
        }
        if (!(fabs(A[4 * p + c]) > 1e-14)) return -1;
        for (int k = 0; k < 4; ++k) { double t = A[4 * c + k]; A[4 * c + k] = A[4 * p + k]; A[4 * p + k] = t; }
        double tb = b[c]; b[c] = b[p]; b[p] = tb;
        for (int r = c + 1; r < 4; ++r) {
            double f = A[4 * r + c] / A[4 * c + c];
            for (int k = c; k < 4; ++k) A[4 * r + k] -= f * A[4 * c + k];
            b[r] -= f * b[c];
        }
    }
    for (int r = 3; r >= 0; --r) {
        for (int k = r + 1; k < 4; ++k) b[r] -= A[4 * r + k] * b[k];
        b[r] /= A[4 * r + r];
    }
    return 0;
}

static int swallowtail_run(int n_try)
{
    uint64_t s = 5;
    int found = 0, n_conv = 0;
    double seen[4][4];
    const double period = 2.0 * PI / 0.4;
    for (int it = 0; it < n_try && found < 4; ++it) {
        double u[4] = {rng(&s, -1.5, 1.5), rng(&s, 0.0, period), rng(&s, -2.5, 2.5), rng(&s, -1.0, 1.0)};
        int ok = 0;
        double lambda = 1e-2;
        for (int n = 0; n < 120 && !ok; ++n) {
            double d[5], J[16], F[4], A[16], g[4];
            double rho = axis_derivs(u[0], u[1], u[2], u[3], d);
            if (!(rho > 1e-7)) break;
            double norm = 0.0;
            for (int k = 0; k < 4; ++k) { F[k] = d[k] / rho; norm += F[k] * F[k]; }
            if (sqrt(norm) < 1e-8) { ok = 1; break; }
            for (int v = 0; v < 4; ++v) {
                double w[4] = {u[0], u[1], u[2], u[3]}, e[5];
                w[v] += 1e-5;
                double r1 = axis_derivs(w[0], w[1], w[2], w[3], e);
                for (int k = 0; k < 4; ++k) J[4 * k + v] = (e[k] / r1 - F[k]) / 1e-5;
            }
            /* Levenberg-Marquardt */
            for (int a = 0; a < 4; ++a) {
                g[a] = 0.0;
                for (int k = 0; k < 4; ++k) g[a] += J[4 * k + a] * F[k];
                for (int b = 0; b < 4; ++b) {
                    A[4 * a + b] = 0.0;
                    for (int k = 0; k < 4; ++k) A[4 * a + b] += J[4 * k + a] * J[4 * k + b];
                }
            }
            for (int a = 0; a < 4; ++a) A[5 * a] += lambda * (1.0 + A[5 * a]);
            if (solve4(A, g) != 0) break;
            double w[4], e[5], after = 0.0;
            for (int k = 0; k < 4; ++k) w[k] = u[k] - g[k];
            double r1 = axis_derivs(w[0], w[1], w[2], w[3], e);
            for (int k = 0; k < 4; ++k) after += (e[k] / r1) * (e[k] / r1);
            if (after < norm && r1 > 1e-7 && fabs(w[0]) < 4.0 && fabs(w[2]) < 5.0 && fabs(w[3]) < 3.0) {
                memcpy(u, w, sizeof(u));
                lambda *= 0.3;
            } else {
                lambda *= 8.0;
                if (lambda > 1e8) break;
            }
        }
        if (!ok) continue;
        ++n_conv;
        double d[5];
        double rho = axis_derivs(u[0], u[1], u[2], u[3], d);
        qtoy_model md;
        axis_model(&md, u[2], u[3]);
        qtoy_jet j;
        double x[3] = {0.0, 0.0, u[0]};
        qtoy_eval(&md, x, u[1], 2, 0, 0, &j);
        /* reject the degenerate families: the third centre switched off or on top of another, a flat transverse
         * plane, a time-reversal instant */
        if (!(fabs(d[4]) > 1e-1 * rho) || !(fabs(j.h[0]) > 1e-2 * rho) || fabs(u[3]) < 0.03 ||
            fabs(fabs(u[2]) - 1.0) < 0.05) {
            continue;
        }
        u[1] -= period * floor(u[1] / period);
        int dup = 0;
        for (int k = 0; k < found; ++k) {
            if (fabs(seen[k][0] - u[0]) < 1e-2 && fabs(seen[k][2] - u[2]) < 1e-2 && fabs(seen[k][3] - u[3]) < 1e-2) dup = 1;
        }
        if (dup) continue;
        memcpy(seen[found], u, sizeof(u));
        ++found;
        printf("swallowtail: z %.8f t %.8f third centre at %.8f amplitude %.8f | f'/rho %.1e f2/rho %.1e f3/rho %.1e "
               "f4/rho %.1e f5/rho %.3e transverse/rho %.3e rho %.3e\n", u[0], u[1], u[2], u[3], d[0] / rho, d[1] / rho,
               d[2] / rho, d[3] / rho, d[4] / rho, j.h[0] / rho, rho);
    }
    printf("%d distinct nondegenerate swallowtail points (%d converged solutions before the filter)\n", found, n_conv);
    return 0;
}

/* ---- spacetime basins under two metric choices ---- */
static int flow_run(void)
{
    qtoy_model md;
    double t0, t1;
    qtoy_preset(qtoy_preset_index("h2plus-smooth"), &md, &t0, &t1);
    qtoy_search s;
    qtoy_search_default(&md, &s);
    s.t0 = t0 - 0.2;
    s.t1 = t1 - 0.2;
    qtoy_cp cp[MAXCP];
    int32_t n = qtoy_find_spacetime_cps(&md, &s, cp, MAXCP);
    const double cs[3] = {0.1, 1.0, 10.0};
    printf("linearised spacetime flows at the spacetime points of h2plus-smooth\n");
    for (int i = 0; i < n; ++i) {
        if (cp[i].flags) continue;
        print_cp(&cp[i]);
        qtoy_jet j;
        double H[16];
        qtoy_eval(&md, cp[i].x, cp[i].t, 2, 1, 0, &j);
        qtoy_hessian4(&j, H);
        for (int m = 0; m < 2; ++m) {
            for (int k = 0; k < 3; ++k) {
                double re[4], im[4];
                int up = 0, spiral = 0;
                qtoy_flow4_spectrum(H, m, cs[k], re, im);
                for (int a = 0; a < 4; ++a) {
                    up += re[a] > 0.0;
                    spiral += im[a] != 0.0;
                }
                printf("     %s c=%-5g unstable directions %d, complex eigenvalues %d\n",
                       m ? "lorentzian" : "euclidean ", cs[k], up, spiral);
            }
        }
    }
    /* basins of the Euclidean ascent on the invariant (z, t) plane of the axis, for three time scales */
    enum { NZ = 48, NT = 48 };
    static const double cc[3] = {0.3, 1.0, 3.0};
    unsigned char label[3][NZ * NT];
    double period = t1 - t0;
    for (int k = 0; k < 3; ++k) {
        int count[4] = {0};
        for (int a = 0; a < NZ; ++a) {
            for (int b = 0; b < NT; ++b) {
                double X[4] = {0.0, 0.0, -2.8 + 5.6 * (a + 0.5) / (double)NZ, t0 + period * (b + 0.5) / (double)NT};
                int got = 0;
                for (int step = 0; step < 60000 && !got; ++step) {
                    double F[4], M[4], G[4];
                    qtoy_flow4_rhs(&md, QTOY_EUCLIDEAN, cc[k], X, F);
                    double v = sqrt(F[2] * F[2] + cc[k] * cc[k] * F[3] * F[3]);
                    if (!(v > 0.0)) break;
                    qtoy_jet j;
                    qtoy_eval(&md, X, X[3], 2, 1, 0, &j);
                    /* at most a fixed length in the metric, and inside the stability limit of the stiff direction */
                    double stiff = fabs(j.h[2]) + fabs(j.gt[2]) / cc[k] + fabs(j.rtt) / (cc[k] * cc[k]);
                    double h = fmin(0.04 / v, 0.7 / stiff);
                    for (int q = 2; q < 4; ++q) M[q] = X[q] + 0.5 * h * F[q];
                    M[0] = M[1] = 0.0;
                    qtoy_flow4_rhs(&md, QTOY_EUCLIDEAN, cc[k], M, G);
                    X[2] += h * G[2];
                    X[3] += h * G[3];
                    for (int i = 0; i < n; ++i) {
                        if (cp[i].signature != -4 || cp[i].flags) continue;
                        double dt = X[3] - cp[i].t;
                        dt -= period * floor(dt / period + 0.5);
                        if (hypot(X[2] - cp[i].x[2], cc[k] * dt) < 0.06) got = cp[i].x[2] > 0.0 ? 1 : 2;
                    }
                    if (fabs(X[2]) > 6.0) got = 3;
                }
                label[k][a * NT + b] = (unsigned char)got;
                ++count[got];
            }
        }
        printf("euclidean c=%-5g (z,t) grid %d: to the maximum at +z %d, at -z %d, left |z| < 6 %d, undecided %d\n", cc[k],
               NZ * NT, count[1], count[2], count[3], count[0]);
    }
    int d01 = 0, d12 = 0, d02 = 0;
    for (int i = 0; i < NZ * NT; ++i) {
        d01 += label[0][i] != label[1][i];
        d12 += label[1][i] != label[2][i];
        d02 += label[0][i] != label[2][i];
    }
    printf("grid points whose basin differs between c = 0.3 and 1: %d, between 1 and 3: %d, between 0.3 and 3: %d\n", d01, d12, d02);
    return 0;
}

/* ---- the symmetric point of the three-fold preset: where both in-plane curvatures vanish together ---- */
static double centre_curvature(const qtoy_model *md, double t, qtoy_jet *j)
{
    double x[3] = {0.0, 0.0, 0.0};
    qtoy_eval(md, x, t, 3, 1, 0, j);
    return j->h[0];
}

static int umbilic_run(void)
{
    qtoy_model md;
    double t0, t1;
    qtoy_preset(qtoy_preset_index("umbilic"), &md, &t0, &t1);
    qtoy_jet j;
    double prev = centre_curvature(&md, t0, &j);
    int found = 0;
    for (int it = 1; it <= 400; ++it) {
        double t = t0 + (t1 - t0) * it / 400.0, cur = centre_curvature(&md, t, &j);
        if ((cur > 0.0) != (prev > 0.0)) {
            double lo = t0 + (t1 - t0) * (it - 1) / 400.0, hi = t;
            for (int h = 0; h < 60; ++h) {
                double mid = 0.5 * (lo + hi);
                if ((centre_curvature(&md, mid, &j) > 0.0) == (prev > 0.0)) lo = mid;
                else hi = mid;
            }
            centre_curvature(&md, lo, &j);
            printf("umbilic at t %.10f: hxx %.2e hyy %.2e hxy %.2e hzz %.4e fxxx %.4e fxyy %.4e (fxxx + fxyy = %.1e) rho %.4e, "
                   "d hxx/dt %.3e, centre goes %s\n", lo, j.h[0], j.h[1], j.h[3], j.h[2], j.d3[0], j.d3[5],
                   j.d3[0] + j.d3[5], j.rho, j.ht[0], j.ht[0] > 0 ? "(3,-3) -> (3,+1)" : "(3,+1) -> (3,-3)");
            ++found;
        }
        prev = cur;
    }
    printf("%d events\n", found);
    return 0;
}

/* ---- the clearest example of each type among the presets ---- */
typedef struct example {
    double  score;
    int32_t preset;
    qtoy_cp cp;
} example;

static void best(example *e, double score, int32_t p, const qtoy_cp *c)
{
    if (score > e->score) {
        e->score = score;
        e->preset = p;
        e->cp = *c;
    }
}

static int showcase_run(void)
{
    example st[5], node;
    memset(st, 0, sizeof(st));
    memset(&node, 0, sizeof(node));
    for (int32_t p = 0; p < qtoy_preset_count(); ++p) {
        qtoy_model md;
        double t0, t1;
        qtoy_preset(p, &md, &t0, &t1);
        qtoy_search s;
        qtoy_search_default(&md, &s);
        s.t0 = t0;
        s.t1 = t1;
        qtoy_cp cp[MAXCP];
        int32_t n = qtoy_find_spacetime_cps(&md, &s, cp, MAXCP);
        for (int i = 0; i < n; ++i) {
            if (cp[i].flags & (QTOY_CP_DEGENERATE | QTOY_CP_CUSP)) continue;
            double l = qtoy_extent(&md), r2 = cp[i].x[0] * cp[i].x[0] + cp[i].x[1] * cp[i].x[1] + cp[i].x[2] * cp[i].x[2];
            if (cp[i].flags & QTOY_CP_NODE) best(&node, 1.0 / (1.0 + r2 / (l * l)), p, &cp[i]);
            else best(&st[(cp[i].signature + 4) / 2], cp[i].rho, p, &cp[i]);
        }
    }
    for (int k = 0; k <= 5; ++k) {
        const example *e = k < 5 ? &st[k] : &node;
        if (!(e->score > 0.0)) {
            printf("%s: none among the presets\n", k < 5 ? "spacetime type" : "isolated spacetime zero");
            continue;
        }
        double t0, t1;
        qtoy_model md;
        qtoy_preset(e->preset, &md, &t0, &t1);
        printf("%s (4,%+d) preset %s t/T %.10f x %.10f %.10f %.10f rho %.6e eig %.4e %.4e %.4e %.4e\n", k < 5 ? "point" : "zero ",
               (int)e->cp.signature, qtoy_preset_name(e->preset), (e->cp.t - t0) / (t1 - t0), e->cp.x[0], e->cp.x[1], e->cp.x[2],
               e->cp.rho, e->cp.eig[0], e->cp.eig[1], e->cp.eig[2], e->cp.eig[3]);
    }
    return 0;
}

/* ---- JSON export: the presets, and reference values the web explorer is checked against ---- */
static void json_model(const qtoy_model *md)
{
    printf("{\"m\":%.17g,\"q\":%.17g,\"weight\":[", md->m, md->q);
    for (int g = 0; g < md->n_group; ++g) printf("%s%.17g", g ? "," : "", md->weight[g]);
    printf("],\"center\":[");
    for (int i = 0; i < md->n_center; ++i) {
        const qtoy_center *c = &md->center[i];
        printf("%s{\"R0\":[%.17g,%.17g,%.17g],\"Z\":%.17g,\"M\":%.17g,\"amp\":[%.17g,%.17g,%.17g],\"omega\":%.17g,\"phase\":%.17g,\"smooth\":%.17g}",
               i ? "," : "", c->R0[0], c->R0[1], c->R0[2], c->Z, isinf(c->M) ? 0.0 : c->M, c->amp[0], c->amp[1], c->amp[2], c->omega,
               c->phase, c->smooth);
    }
    printf("],\"orbital\":[");
    for (int i = 0; i < md->n_orbital; ++i) {
        const qtoy_orbital *o = &md->orbital[i];
        printf("%s[%d,%d,%d,%.17g]", i ? "," : "", (int)o->center, (int)o->kind, (int)o->axis, o->scale);
    }
    printf("],\"mode\":[");
    for (int k = 0; k < md->n_mode; ++k) {
        printf("%s{\"g\":%d,\"E\":%.17g,\"c\":[", k ? "," : "", (int)md->mode[k].group, md->mode[k].energy);
        int first = 1;
        for (int i = 0; i < md->n_orbital; ++i) {
            if (md->mode[k].re[i] == 0.0 && md->mode[k].im[i] == 0.0) continue;
            printf("%s[%d,%.17g,%.17g]", first ? "" : ",", i, md->mode[k].re[i], md->mode[k].im[i]);
            first = 0;
        }
        printf("]}");
    }
    printf("]}");
}

static int export_run(void)
{
    printf("{\"presets\":[");
    for (int32_t p = 0; p < qtoy_preset_count(); ++p) {
        qtoy_model md;
        double t0, t1;
        qtoy_preset(p, &md, &t0, &t1);
        printf("%s\n{\"name\":\"%s\",\"about\":\"%s\",\"t0\":%.17g,\"t1\":%.17g,\"model\":", p ? "," : "", qtoy_preset_name(p),
               qtoy_preset_about(p), t0, t1);
        json_model(&md);
        printf(",\"jets\":[");
        for (int k = 0; k < 6; ++k) {
            double x[3] = {1.3 * sin(1.0 + k), 0.9 * cos(2.0 * k + p), 1.1 * sin(0.7 * k + 2.0)}, t = t0 + (t1 - t0) * 0.137 * (k + 1);
            qtoy_jet j;
            qtoy_eval(&md, x, t, 2, 1, 0, &j);
            printf("%s{\"x\":[%.17g,%.17g,%.17g],\"t\":%.17g,\"v\":[%.17g", k ? "," : "", x[0], x[1], x[2], t, j.rho);
            for (int a = 0; a < 3; ++a) printf(",%.17g", j.g[a]);
            for (int a = 0; a < 6; ++a) printf(",%.17g", j.h[a]);
            printf(",%.17g,%.17g", j.rt, j.rtt);
            for (int a = 0; a < 3; ++a) printf(",%.17g", j.gt[a]);
            printf("]}");
        }
        qtoy_search s;
        qtoy_search_default(&md, &s);
        qtoy_cp cp[MAXCP];
        double t = t0 + (t1 - t0) * 0.23;
        int32_t n = qtoy_find_cps(&md, &s, t, cp, MAXCP);
        printf("],\"slice\":{\"t\":%.17g,\"cps\":[", t);
        int first = 1;
        for (int i = 0; i < n; ++i) {
            if (cp[i].flags & QTOY_CP_DEGENERATE) continue;
            printf("%s[%.17g,%.17g,%.17g,%d,%d]", first ? "" : ",", cp[i].x[0], cp[i].x[1], cp[i].x[2], (int)cp[i].signature, (int)cp[i].flags);
            first = 0;
        }
        printf("]}}");
    }
    printf("\n]}\n");
    return 0;
}

/* ---- data of the static figures: a planar slice with basins, and the points of every time slice ---- */
static int slice_data(int32_t p, double frac, double half, int n_cell)
{
    qtoy_model md;
    double t0, t1;
    if (qtoy_preset(p, &md, &t0, &t1) != 0) return 1;
    qtoy_search s;
    qtoy_search_default(&md, &s);
    double t = t0 + frac * (t1 - t0);
    qtoy_cp cp[MAXCP];
    int32_t n = qtoy_find_cps(&md, &s, t, cp, MAXCP);
    printf("t %.10f half %.6f n %d\n", t, half, n_cell);
    for (int i = 0; i < n; ++i) {
        if (cp[i].flags & QTOY_CP_DEGENERATE) continue;
        printf("cp %.8f %.8f %.8f %d %d\n", cp[i].x[0], cp[i].x[1], cp[i].x[2], (int)cp[i].signature, (int)cp[i].flags);
        if (cp[i].signature != -1 || cp[i].flags) continue;
        /* the bond path, both branches, as points */
        qtoy_jet j;
        double H[9], ev[3], V[9], L = qtoy_extent(&md);
        qtoy_eval(&md, cp[i].x, t, 2, 0, 0, &j);
        qtoy_hessian3(&j, H);
        qtoy_sym_eig(3, H, ev, V);
        for (int side = 0; side < 2; ++side) {
            double x[3];
            for (int k = 0; k < 3; ++k) x[k] = cp[i].x[k] + (side ? -1.0 : 1.0) * 2e-3 * L * V[3 * k + 2];
            printf("path %.5f %.5f", x[0], x[1]);
            for (int step = 0; step < 600; ++step) {
                qtoy_eval(&md, x, t, 1, 0, 1, &j);
                double g = sqrt(j.g[0] * j.g[0] + j.g[1] * j.g[1] + j.g[2] * j.g[2]), nearest = 1e300;
                for (int a = 0; a < n; ++a) {
                    if (cp[a].signature == -3) nearest = fmin(nearest, hypot(hypot(x[0] - cp[a].x[0], x[1] - cp[a].x[1]), x[2] - cp[a].x[2]));
                }
                if (nearest < 0.03 || !(g > 0.0)) break;
                for (int k = 0; k < 3; ++k) x[k] += fmin(0.03, nearest) * j.g[k] / g;
                printf(" %.5f %.5f", x[0], x[1]);
            }
            printf("\n");
        }
    }
    for (int b = 0; b < n_cell; ++b) {
        printf("row");
        for (int a = 0; a < n_cell; ++a) {
            double x[3] = {-half + 2.0 * half * (a + 0.5) / n_cell, -half + 2.0 * half * (b + 0.5) / n_cell, 0.0};
            qtoy_jet j;
            qtoy_eval(&md, x, t, 1, 0, 0, &j);
            printf(" %d %.5e", (int)qtoy_ascend(&md, t, x, cp, n, NULL), j.rho);
        }
        printf("\n");
    }
    return 0;
}

static int trajectory_data(int32_t p, int n_t)
{
    qtoy_model md;
    double t0, t1;
    if (qtoy_preset(p, &md, &t0, &t1) != 0) return 1;
    qtoy_search s;
    qtoy_search_default(&md, &s);
    s.t0 = t0;
    s.t1 = t1;
    qtoy_cp cp[MAXCP];
    printf("period %.10f\n", t1 - t0);
    for (int it = 0; it <= n_t; ++it) {
        double t = t0 + (t1 - t0) * (it + 0.5) / (n_t + 1.0);
        int32_t n = qtoy_find_cps(&md, &s, t, cp, MAXCP);
        for (int i = 0; i < n; ++i) {
            if (!(cp[i].flags & QTOY_CP_DEGENERATE)) printf("cp %.8f %.8f %d %d\n", t, cp[i].x[2], (int)cp[i].signature, (int)cp[i].flags);
        }
    }
    int32_t n = qtoy_find_spacetime_cps(&md, &s, cp, MAXCP);
    for (int i = 0; i < n; ++i) {
        if (!(cp[i].flags & QTOY_CP_DEGENERATE)) printf("st %.8f %.8f %d %d\n", cp[i].t, cp[i].x[2], (int)cp[i].signature, (int)cp[i].flags);
    }
    qtoy_fold f[64];
    int32_t nf = qtoy_find_folds(&md, &s, f, 64);
    for (int i = 0; i < nf; ++i) printf("fold %.8f %.8f %d\n", f[i].t, f[i].x[2], (int)f[i].birth);
    return 0;
}

/* ---- timings ---- */
static double cpu_now(void) { return (double)clock() / CLOCKS_PER_SEC; }

static int speed_run(void)
{
    const char *names[4] = {"h2plus-swing", "h2plus-smooth", "h4-cage", "node-point"};
    printf("%-16s %12s %12s %12s %14s %16s %12s\n", "preset", "jet1 us", "jet2+t us", "jet3+t us", "slice CPs ms",
           "spacetime ms", "folds ms");
    for (int q = 0; q < 4; ++q) {
        qtoy_model md;
        double t0, t1;
        qtoy_preset(qtoy_preset_index(names[q]), &md, &t0, &t1);
        qtoy_search s;
        qtoy_search_default(&md, &s);
        s.t0 = t0;
        s.t1 = t1;
        double jet[3] = {1e300, 1e300, 1e300}, sink = 0.0;
        for (int o = 0; o < 3; ++o) {
            for (int rep = 0; rep < 5; ++rep) {
                double a = cpu_now();
                for (int i = 0; i < 100000; ++i) {
                    double x[3] = {0.3 + 1e-6 * i, -0.2, 0.4};
                    qtoy_jet j;
                    qtoy_eval(&md, x, 0.7, o + 1, o > 0, 0, &j);
                    sink += j.rho;
                }
                jet[o] = fmin(jet[o], (cpu_now() - a) * 10.0);
            }
        }
        qtoy_cp cp[MAXCP];
        qtoy_fold f[48];
        double slice = 1e300, st = 1e300, fo = 1e300;
        for (int rep = 0; rep < 3; ++rep) {
            double a = cpu_now();
            qtoy_find_cps(&md, &s, 0.7, cp, MAXCP);
            slice = fmin(slice, (cpu_now() - a) * 1e3);
        }
        double a = cpu_now();
        qtoy_find_spacetime_cps(&md, &s, cp, MAXCP);
        st = (cpu_now() - a) * 1e3;
        a = cpu_now();
        qtoy_find_folds(&md, &s, f, 48);
        fo = (cpu_now() - a) * 1e3;
        printf("%-16s %12.3f %12.3f %12.3f %14.2f %16.1f %12.1f%s\n", names[q], jet[0], jet[1], jet[2], slice, st, fo,
               sink > 0.0 ? "" : " ");
    }
    return 0;
}

int main(int argc, char **argv)
{
    if (argc >= 2 && !strcmp(argv[1], "list")) {
        for (int32_t i = 0; i < qtoy_preset_count(); ++i) printf("%-16s %s\n", qtoy_preset_name(i), qtoy_preset_about(i));
        return 0;
    }
    if (argc >= 3 && !strcmp(argv[1], "report")) {
        int32_t p = qtoy_preset_index(argv[2]);
        return p < 0 ? 2 : report(p, argc > 3 ? atoi(argv[3]) : 3);
    }
    if (argc >= 2 && !strcmp(argv[1], "coverage")) {
        return coverage_run(argc > 2 ? atoi(argv[2]) : 120, argc > 3 ? strtoull(argv[3], NULL, 10) : 1u);
    }
    if (argc >= 2 && !strcmp(argv[1], "swallowtail")) return swallowtail_run(argc > 2 ? atoi(argv[2]) : 4000);
    if (argc >= 2 && !strcmp(argv[1], "flow")) return flow_run();
    if (argc >= 2 && !strcmp(argv[1], "umbilic")) return umbilic_run();
    if (argc >= 2 && !strcmp(argv[1], "showcase")) return showcase_run();
    if (argc >= 2 && !strcmp(argv[1], "export")) return export_run();
    if (argc >= 6 && !strcmp(argv[1], "slice")) return slice_data(qtoy_preset_index(argv[2]), atof(argv[3]), atof(argv[4]), atoi(argv[5]));
    if (argc >= 4 && !strcmp(argv[1], "trajectory")) return trajectory_data(qtoy_preset_index(argv[2]), atoi(argv[3]));
    if (argc >= 2 && !strcmp(argv[1], "speed")) return speed_run();
    fprintf(stderr, "usage: toy_scan list | report PRESET [slices] | coverage [n_random seed] | swallowtail [tries] | umbilic | showcase | export | slice PRESET t/T half cells | trajectory PRESET samples | flow | speed\n");
    return 2;
}
