/*
 * toy_testbed.c -- the toy model density as a test bed for the basin integrator of src/aim_basin.c, which sees a
 * density only through aim_basin_field. Nothing here changes the integrator; faults are reported and the
 * parameter sets are written out as reproducers. Model densities only: none of the numbers is a molecular result.
 *
 * Identities that hold for every model, solution of a Schroedinger equation or not, because G and K are taken from
 * the same amplitudes: K - G = -(1/4m) lap rho, so L(basin) = 0 and int K = int G on every zero-flux basin. They
 * test the integrator, not any physics.
 *
 * usage: toy_testbed [-j threads] [-o reproducer_dir] exact [sections] | random N SEED | repro FILE...
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "toy_field.h"

#include <time.h>

static void toy_log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const toy_snapshot *s = (const toy_snapshot *)user;
    (void)scratch;
    qtoy_jet j;
    qtoy_eval(s->md, x, s->t, 1, 0, 1, &j);
    if (j.rho > 1e-280) {
        *ln_rho = log(j.rho) + j.log_shift;
        for (int k = 0; k < 3; ++k) g[k] = j.g[k] / j.rho;
    } else {
        *ln_rho = -645.0 + j.log_shift;
        g[0] = g[1] = g[2] = 0.0;
    }
}

static int32_t toy_log_hessian(const void *user, const double x[3], double *scratch, double H[9])
{
    const toy_snapshot *s = (const toy_snapshot *)user;
    (void)scratch;
    qtoy_jet j;
    qtoy_eval(s->md, x, s->t, 2, 0, 1, &j);
    if (!(j.rho > 1e-280) || !isfinite(j.rho)) return AIM_ERR_RANGE;
    double Hrho[9];
    qtoy_hessian3(&j, Hrho);
    for (int a = 0; a < 3; ++a) {
        const double ga = j.g[a] / j.rho;
        for (int b = 0; b < 3; ++b) {
            H[3 * a + b] = Hrho[3 * a + b] / j.rho - ga * (j.g[b] / j.rho);
        }
    }
    return AIM_OK;
}

static double toy_density(const void *user, const double x[3], double *scratch)
{
    const toy_snapshot *s = (const toy_snapshot *)user;
    (void)scratch;
    qtoy_jet j;
    qtoy_eval(s->md, x, s->t, 1, 0, 0, &j);
    return j.rho;
}

static void toy_sample(const void *user, const double x[3], double *scratch, double out4[4])
{
    const toy_snapshot *s = (const toy_snapshot *)user;
    (void)scratch;
    qtoy_jet j;
    qtoy_eval(s->md, x, s->t, 2, 0, 0, &j);
    out4[0] = j.rho;
    out4[1] = j.G;
    out4[2] = j.K;
    out4[3] = 0.0;
}

typedef struct basin {
    double  N, G, K, est, est_L;
    double  at[3];
    int     converged, unconverged;
    int64_t rays;
    double  seconds;
} basin;

typedef struct run {
    int    n;
    basin  b[24];
    int    ph, n_cp, status;
    double seconds, N_sum, G_sum, est_sum;
    int64_t rays;
    int    converged;
} run;

typedef struct bed {
    aim_ctx  *ctx;
    const char *dir;
    int         n_cases, n_basins, n_silent, n_silent_tol, n_L, n_unconv, n_incomplete, n_fail, n_flagged_cases;
    double      worst_ratio;
    double      seconds;
    int64_t     rays;
} bed;

static double wall(void)
{
#ifdef TIME_UTC
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
#else
    return (double)clock() / (double)CLOCKS_PER_SEC;
#endif
}

typedef struct opts {
    double  t, tol;
    int64_t max_rays;
    int     n_mirror;
    double  cap_max; /* > 0: capture radii no larger than this, instead of the library's rule alone */
    int     nearest_origin; /* 0: the rule of aim_integrate_attractor_basin (the last nucleus within 0.3 bohr);
                             * 1: a nucleus only when it is the nearest one and closer than half the attractor spacing */
    double  mirror_normals[6];
    double  mirror_point[3];
    const qtoy_cp *attractors; /* NULL: from the critical-point search of the model */
    int     n_attractors;
} opts;

static opts default_opts(void)
{
    opts o;
    memset(&o, 0, sizeof(o));
    o.tol = 1e-5;
    o.max_rays = 100000;
    return o;
}

/* integrates every basin of the snapshot */
static void integrate(bed *B, const qtoy_model *md, const opts *o, run *r)
{
    memset(r, 0, sizeof(*r));
    qtoy_search s;
    qtoy_search_default(md, &s);
    qtoy_cp cp[TOY_MAXCP];
    int n_cp = qtoy_find_cps(md, &s, o->t, cp, TOY_MAXCP);
    r->n_cp = n_cp;
    r->ph = qtoy_poincare_hopf(cp, n_cp, NULL);
    double att[3 * 24], cap[24], weight[24], centers[3 * QTOY_MAX_CENTERS];
    int n = 0;
    if (o->attractors) {
        for (int i = 0; i < o->n_attractors && n < 24; ++i) memcpy(&att[3 * n++], o->attractors[i].x, 3 * sizeof(double));
    } else {
        for (int i = 0; i < n_cp && n < 24; ++i) {
            if (cp[i].signature == -3 && !(cp[i].flags & QTOY_CP_DEGENERATE)) memcpy(&att[3 * n++], cp[i].x, 3 * sizeof(double));
        }
    }
    r->n = n;
    if (n == 0) { r->status = -1; return; }
    for (int c = 0; c < md->n_center; ++c) qtoy_center_position(md, c, o->t, &centers[3 * c]);
    int origin_center[24];
    for (int a = 0; a < n; ++a) {
        /* the rules of aim_integrate_attractor_basin: capture radius, weight and ray origin */
        double nn = 1e30;
        for (int b = 0; b < n; ++b) {
            if (b == a) continue;
            double d = hypot(hypot(att[3 * a] - att[3 * b], att[3 * a + 1] - att[3 * b + 1]), att[3 * a + 2] - att[3 * b + 2]);
            if (d < nn) nn = d;
        }
        double rr = 0.12 * nn;
        cap[a] = rr > 0.04 ? 0.04 : (rr < 0.008 ? 0.008 : rr);
        if (o->cap_max > 0.0 && cap[a] > o->cap_max) cap[a] = o->cap_max;
        weight[a] = 1.0;
        origin_center[a] = -1;
        double reach = 0.3, best = 1e30;
        if (o->nearest_origin && 0.5 * nn < reach) reach = 0.5 * nn;
        for (int c = 0; c < md->n_center; ++c) {
            double d = hypot(hypot(att[3 * a] - centers[3 * c], att[3 * a + 1] - centers[3 * c + 1]), att[3 * a + 2] - centers[3 * c + 2]);
            if (d < reach && (!o->nearest_origin || d < best)) { weight[a] = md->center[c].Z; origin_center[a] = c; best = d; }
        }
    }
    toy_snapshot snap = {md, o->t};
    r->converged = 1;
    double t0 = wall();
    for (int a = 0; a < n; ++a) {
        aim_basin_field fd;
        memset(&fd, 0, sizeof(fd));
        fd.user = &snap;
        fd.n_scratch = 1;
        fd.log_density = toy_log_density;
        fd.log_hessian = toy_log_hessian;
        fd.density = toy_density;
        fd.sample = toy_sample;
        fd.n_attr = n;
        fd.target = a;
        fd.attr_xyz = att;
        fd.attr_cap = cap;
        fd.attr_weight = weight;
        const double *org = origin_center[a] >= 0 ? &centers[3 * origin_center[a]] : &att[3 * a];
        memcpy(fd.origin, org, 3 * sizeof(double));
        fd.origin_Z = origin_center[a] >= 0 ? md->center[origin_center[a]].Z : 0.0;
        fd.n_center = md->n_center;
        fd.center_xyz = centers;
        fd.n_mirror = o->n_mirror;
        fd.mirror_normals = o->mirror_normals;
        fd.mirror_point = o->mirror_point;
        aim_ray_tol tol = {.N = o->tol, .L = o->tol < 1e-5 ? o->tol : 1e-5, .E = 3e-3};
        aim_ray_accum tot;
        aim_basin_report rep;
        memset(&rep, 0, sizeof(rep));
        double a0 = wall();
        int32_t rc = aim_basin_cubature(B->ctx, &fd, &tol, o->max_rays, &tot, &rep);
        basin *b = &r->b[a];
        b->seconds = wall() - a0;
        memcpy(b->at, &att[3 * a], 3 * sizeof(double));
        if (rc != AIM_OK) { r->status = rc; r->converged = 0; continue; }
        b->N = tot.N;
        b->G = tot.G;
        b->K = tot.K;
        b->est = rep.radial_error_N + rep.angular_error_N;
        b->est_L = rep.radial_error_L;
        b->converged = rep.converged;
        b->unconverged = rep.n_unconverged_panels;
        b->rays = rep.n_rays;
        r->N_sum += b->N;
        r->G_sum += b->G;
        r->est_sum += b->est;
        r->rays += b->rays;
        r->converged &= b->converged;
        ++B->n_basins;
    }
    r->seconds = wall() - t0;
    B->seconds += r->seconds;
    B->rays += r->rays;
}

static void save(const bed *B, const char *name, const qtoy_model *md, const opts *o, const char *why)
{
    char path[512], safe[128];
    size_t k = 0;
    for (; name[k] && k + 1 < sizeof(safe); ++k) safe[k] = (name[k] == ' ' || name[k] == '/' || name[k] == '=') ? '_' : name[k];
    safe[k] = 0;
    if (!B->dir) return;
    snprintf(path, sizeof(path), "%s/%s.toy", B->dir, safe);
    FILE *f = fopen(path, "w");
    if (!f) return;
    fprintf(f, "# reproducer: %s\n# %s\n# t %.17g tol %.3g max_rays %lld nearest_origin %d cap_max %g\n", name, why, o->t, o->tol, (long long)o->max_rays,
            o->nearest_origin, o->cap_max);
    qtoy_model_write(md, f);
    fclose(f);
}

/* One quantity against its reference: err the true error, est the integrator's estimate, unc the uncertainty of the
 * reference. Returns 1 for a failure reported as success. */
static int judge(bed *B, const run *r, const char *what, double err, double est, double unc, double tol, char *why, size_t nwhy)
{
    double excess = fabs(err) - unc;
    if (!(excess > est) && isfinite(err)) return 0;
    if (!r->converged) return 0; /* reported as not converged: honest */
    ++B->n_silent;
    int beyond = !(excess <= tol);
    B->n_silent_tol += beyond;
    double ratio = excess / (est > 0.0 ? est : 1e-300);
    if (beyond && ratio > B->worst_ratio) B->worst_ratio = ratio;
    size_t n = strlen(why);
    snprintf(why + n, nwhy - n, "%s %s err %.2e est %.2e%s;", beyond ? "SILENT-BEYOND-TOL" : "silent", what, err, est,
             unc > 0.0 ? " (ref unc)" : "");
    return beyond;
}

/* the checks every case gets; ref_group >= 2: the first ref_group basins are equivalent by symmetry */
static void check(bed *B, const char *name, const qtoy_model *md, const opts *o, const run *r, int equal_all, char *why,
                  size_t nwhy, int verbose)
{
    why[0] = 0;
    ++B->n_cases;
    int bad = 0, flagged = 0;
    double N = 0.0, G = 0.0;
    int have = qtoy_whole_space(md, o->t, &N, &G) == 0;
    double maxL = 0.0, dN = have ? r->N_sum - N : 0.0, dG = have ? r->G_sum - G : 0.0;
    if (r->status != 0) {
        ++B->n_fail;
        flagged = 1;
        snprintf(why, nwhy, "status %d;", r->status);
    } else {
        if (r->ph != 1) ++B->n_incomplete;
        if (!r->converged) ++B->n_unconv;
        if (have && r->ph == 1) bad += judge(B, r, "closure", dN, r->est_sum, 1e-12 * N, o->tol * r->n, why, nwhy);
        if (have && r->ph == 1 && r->converged && fabs(dG) > 1e-4 * fabs(G) + 1e-5) {
            snprintf(why + strlen(why), nwhy - strlen(why), "G closure %.2e of %.3e;", dG, G);
            ++bad;
        }
        for (int a = 0; a < r->n; ++a) {
            double L = r->b[a].K - r->b[a].G;
            if (fabs(L) > maxL) maxL = fabs(L);
            double Ls = qtoy_extent(md) < 1.0 ? 1.0 / (qtoy_extent(md) * qtoy_extent(md)) : 1.0;
            if (r->b[a].converged && fabs(L) > r->b[a].est_L + 1e-5 * Ls) {
                ++B->n_L;
                snprintf(why + strlen(why), nwhy - strlen(why), "L basin %d %.2e (radial est %.2e);", a, L, r->b[a].est_L);
                if (fabs(L) > 1e-4 * Ls) ++bad;
            }
            if (equal_all && r->n >= equal_all && a < equal_all && have) {
                double share = N;
                for (int c = equal_all; c < r->n; ++c) share -= r->b[c].N;
                share /= equal_all;
                double unc = 0.0;
                for (int c = equal_all; c < r->n; ++c) unc += r->b[c].est / equal_all;
                char tag[32];
                snprintf(tag, sizeof(tag), "symmetry basin %d", a);
                bad += judge(B, r, tag, r->b[a].N - share, r->b[a].est, unc + 1e-12 * N, o->tol, why, nwhy);
            }
        }
    }
    if (why[0]) flagged = 1;
    if (verbose || flagged || !r->converged) {
        printf("%-40s basins %d ph %d conv %d closure %s%.2e est %.2e maxL %.2e rays %lld time %.2fs %s%s\n", name, r->n,
               r->ph, r->converged, have ? "" : "(no ref) ", dN, r->est_sum, maxL, (long long)r->rays, r->seconds,
               r->ph != 1 ? "[attractor list may be incomplete] " : "", why);
        fflush(stdout);
    }
    if (flagged) ++B->n_flagged_cases;
    if (bad || r->status != 0) save(B, name, md, o, why);
}

static void one(bed *B, const char *name, const qtoy_model *md, const opts *o, int equal_all, run *r)
{
    char why[1024];
    integrate(B, md, o, r);
    check(B, name, md, o, r, equal_all, why, sizeof(why), 1);
}

/* ---- model families ---- */

/* n identical centres, one s function each; coherent (one real state) or incoherent */
static void symmetric_cluster(qtoy_model *md, int n, int kind, double size, int coherent)
{
    qtoy_model_init(md, 1.0, -1.0);
    const double h = sqrt(3.0);
    double P[4][3] = {{0}};
    if (n == 2) { P[0][2] = -0.5 * size; P[1][2] = 0.5 * size; }
    if (n == 3) {
        double R = size / h;
        P[0][0] = R; P[1][0] = -0.5 * R; P[1][1] = 0.5 * h * R; P[2][0] = -0.5 * R; P[2][1] = -0.5 * h * R;
    }
    if (n == 4) {
        double a = size / (2.0 * sqrt(2.0));
        const double T[4][3] = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
        for (int i = 0; i < 4; ++i) {
            for (int k = 0; k < 3; ++k) P[i][k] = a * T[i][k];
        }
    }
    for (int c = 0; c < n; ++c) {
        qtoy_add_center(md, P[c][0], P[c][1], P[c][2], 1.0, HUGE_VAL);
        qtoy_add_orbital(md, c, kind, 0, 1.0);
    }
    for (int c = 0; c < n; ++c) {
        int m = coherent ? (c == 0 ? qtoy_add_mode(md, 0, 0.0) : 0) : qtoy_add_mode(md, c, 0.0);
        qtoy_set_coef(md, m, c, coherent ? sqrt(1.0 / n) : 1.0, 0.0);
    }
}

static void two_center(qtoy_model *md, int kind, double R, double Za, double Zb, double wa, double wb)
{
    qtoy_model_init(md, 1.0, -1.0);
    qtoy_add_center(md, 0.0, 0.0, 0.0, Za, HUGE_VAL);
    qtoy_add_center(md, 0.0, 0.0, R, Zb, HUGE_VAL);
    qtoy_add_orbital(md, 0, kind, 0, 1.0);
    qtoy_add_orbital(md, 1, kind, 0, 1.0);
    qtoy_set_coef(md, qtoy_add_mode(md, 0, 0.0), 0, 1.0, 0.0);
    qtoy_set_coef(md, qtoy_add_mode(md, 1, 0.0), 1, 1.0, 0.0);
    md->weight[0] = wa;
    md->weight[1] = wb;
}

/* two Gaussians at +-2 and a diffuse one of amplitude c at the midpoint: the midpoint saddle turns into a
 * non-nuclear maximum between two saddles */
static void nna_model(qtoy_model *md, double c)
{
    qtoy_model_init(md, 1.0, -1.0);
    qtoy_add_center(md, 0.0, 0.0, -2.0, 1.0, HUGE_VAL);
    qtoy_add_center(md, 0.0, 0.0, 2.0, 1.0, HUGE_VAL);
    qtoy_add_center(md, 0.0, 0.0, 0.0, 1.0, HUGE_VAL);
    qtoy_add_orbital(md, 0, QTOY_GAUSS_S, 0, 0.9);
    qtoy_add_orbital(md, 1, QTOY_GAUSS_S, 0, 0.9);
    qtoy_add_orbital(md, 2, QTOY_GAUSS_S, 0, 0.45);
    qtoy_set_coef(md, qtoy_add_mode(md, 0, 0.0), 0, 0.7, 0.0);
    qtoy_set_coef(md, qtoy_add_mode(md, 1, 0.0), 1, 0.7, 0.0);
    qtoy_set_coef(md, qtoy_add_mode(md, 2, 0.0), 2, c, 0.0);
}

static double nna_curvature(double c)
{
    qtoy_model md;
    nna_model(&md, c);
    qtoy_jet j;
    double x[3] = {0.0, 0.0, 0.0};
    qtoy_eval(&md, x, 0.0, 2, 0, 0, &j);
    return j.h[2];
}

/* hydrogenic 1s and 2s shells, incoherent (real_node: one real state, with a nodal sphere), with a small 2p_z of
 * amplitude eps that turns the degenerate outer shell of maxima into one maximum */
static void shell_model(qtoy_model *md, double eps, int real_node)
{
    qtoy_model_init(md, 1.0, -1.0);
    qtoy_add_center(md, 0.0, 0.0, 0.0, 1.0, HUGE_VAL);
    qtoy_add_orbital(md, 0, QTOY_SLATER_1S, 0, 1.0);
    qtoy_add_orbital(md, 0, QTOY_SLATER_2S, 0, 1.0);
    qtoy_add_orbital(md, 0, QTOY_SLATER_2P, 2, 1.0);
    int a = qtoy_add_mode(md, 0, 0.0);
    if (real_node) {
        qtoy_set_coef(md, a, 0, 0.5, 0.0);
        qtoy_set_coef(md, a, 1, 0.8660254037844386, 0.0);
        qtoy_set_coef(md, a, 2, eps, 0.0);
    } else {
        qtoy_set_coef(md, a, 0, 1.0, 0.0);
        int b = qtoy_add_mode(md, 1, 0.0);
        qtoy_set_coef(md, b, 1, 1.0, 0.0);
        qtoy_set_coef(md, b, 2, eps, 0.0);
        md->weight[0] = 0.1;
        md->weight[1] = 0.9;
    }
}

/* radius of the spherical zero-flux surface of the unperturbed shells: the first minimum of rho(r) */
static double shell_radius(int real_node)
{
    qtoy_model md;
    shell_model(&md, 0.0, real_node);
    double lo = 0.0, hi = 0.0, prev = -1.0;
    for (double r = 0.05; r < 20.0; r += 0.01) {
        qtoy_jet j;
        double x[3] = {r, 0.0, 0.0};
        qtoy_eval(&md, x, 0.0, 1, 0, 0, &j);
        if (j.g[0] > 0.0 && prev < 0.0) { lo = r - 0.01; hi = r; break; }
        prev = j.g[0];
    }
    for (int i = 0; i < 80; ++i) {
        double m = 0.5 * (lo + hi), x[3] = {m, 0.0, 0.0};
        qtoy_jet j;
        qtoy_eval(&md, x, 0.0, 1, 0, 0, &j);
        if (j.g[0] > 0.0) hi = m;
        else lo = m;
    }
    return lo;
}

static int want(const char *list, const char *name) { return !list || strstr(list, name) != NULL; }

static void exact_suite(bed *B, const char *list)
{
    qtoy_model md;
    run r, r2;
    opts o = default_opts();
    char name[96];
    if (want(list, "symmetry")) {
    printf("== one centre: all of space\n");
    two_center(&md, QTOY_SLATER_1S, 0.0, 1.0, 1.0, 1.0, 0.0);
    md.n_center = md.n_orbital = md.n_mode = md.n_group = 1;
    one(B, "single-1s", &md, &o, 0, &r);

    printf("== symmetry-forced fractions, planar surfaces (N_i = N / n), without and with mirror planes\n");
    const double R2[3] = {1.4, 2.5, 5.0};
    for (int kind = 0; kind < 2; ++kind) {
        for (int k = 0; k < 3; ++k) {
            for (int mirror = 0; mirror < 2; ++mirror) {
                symmetric_cluster(&md, 2, kind ? QTOY_GAUSS_S : QTOY_SLATER_1S, kind ? R2[k] + 0.6 : R2[k], 0);
                o = default_opts();
                if (mirror) { o.n_mirror = 1; o.mirror_normals[2] = 1.0; }
                snprintf(name, sizeof(name), "pair-%s-R%.1f%s", kind ? "gauss" : "slater", kind ? R2[k] + 0.6 : R2[k], mirror ? "-mirror" : "");
                one(B, name, &md, &o, 2, &r);
            }
        }
    }
    o = default_opts();
    for (int coh = 0; coh < 2; ++coh) {
        symmetric_cluster(&md, 3, QTOY_GAUSS_S, 2.6, coh);
        snprintf(name, sizeof(name), "triangle-gauss-%s", coh ? "coherent" : "incoherent");
        one(B, name, &md, &o, 3, &r);
        symmetric_cluster(&md, 3, QTOY_SLATER_1S, 2.2, coh);
        snprintf(name, sizeof(name), "triangle-slater-%s", coh ? "coherent" : "incoherent");
        one(B, name, &md, &o, 3, &r);
        symmetric_cluster(&md, 4, QTOY_GAUSS_S, 2.8, coh);
        snprintf(name, sizeof(name), "tetrahedron-gauss-%s", coh ? "coherent" : "incoherent");
        one(B, name, &md, &o, 4, &r);
    }
    }

    if (want(list, "rigid")) {
    printf("== rotation and translation invariance (rigid motion of an asymmetric three-centre model)\n");
    double t0, t1;
    qtoy_preset(qtoy_preset_index("h3-ring"), &md, &t0, &t1);
    o = default_opts();
    o.t = 3.9;
    one(B, "rigid-base", &md, &o, 0, &r);
    uint64_t st = 11;
    for (int k = 0; k < 4; ++k) {
        qtoy_model mv = md;
        double ang[3] = {toy_rng(&st, 0, 6.28), toy_rng(&st, -1.5, 1.5), toy_rng(&st, 0, 6.28)};
        double sh[3] = {toy_rng(&st, -1, 1), toy_rng(&st, -1, 1), toy_rng(&st, -1, 1)}, Rm[9];
        if (k == 3) { sh[0] = 1000.0; sh[1] = -2000.0; sh[2] = 500.0; }
        toy_rigid_motion(&mv, ang, sh, Rm);
        snprintf(name, sizeof(name), "rigid-moved-%d%s", k, k == 3 ? "-far" : "");
        one(B, name, &mv, &o, 0, &r2);
        for (int a = 0; a < r.n; ++a) {
            double p[3];
            for (int q = 0; q < 3; ++q) p[q] = Rm[3 * q] * r.b[a].at[0] + Rm[3 * q + 1] * r.b[a].at[1] + Rm[3 * q + 2] * r.b[a].at[2] + sh[q];
            for (int b = 0; b < r2.n; ++b) {
                if (hypot(hypot(p[0] - r2.b[b].at[0], p[1] - r2.b[b].at[1]), p[2] - r2.b[b].at[2]) > 1e-3) continue;
                double d = r2.b[b].N - r.b[a].N, est = r.b[a].est + r2.b[b].est;
                printf("    basin %d: N %.10f moved %+.2e (estimates together %.2e)%s\n", a, r.b[a].N, d, est,
                       fabs(d) > est ? "  EXCEEDS" : "");
                if (fabs(d) > est && r.converged && r2.converged) {
                    ++B->n_silent;
                    if (fabs(d) > 2.0 * o.tol) { ++B->n_silent_tol; save(B, name, &mv, &o, "rigid motion changes a basin"); }
                }
            }
        }
    }
    }

    if (want(list, "scaling")) {
    printf("== exact scaling: all lengths scale with 1 / (mu |q| Z); N invariant, G with mu q^2 Z^2 (m in 1/m)\n");
    const double scales[][3] = {{1.0, 1.0, 1.0}, {1.0, 1.0, 0.1}, {1.0, 1.0, 6.0}, {1.0, 1.0, 20.0}, {1.0, 1.0, 54.0},
                                {206.768283, 1.0, 1.0}, {1.0, 2.0, 1.0}, {0.05, 1.0, 1.0}};
    double base_N[4] = {0.0}, base_G = 0.0;
    int base_n = 0;
    for (size_t k = 0; k < sizeof(scales) / sizeof(scales[0]); ++k) {
        double m = scales[k][0], q = scales[k][1], Z = scales[k][2];
        double f = 1.0 / (m * q * Z); /* length factor */
        two_center(&md, QTOY_SLATER_1S, 2.4 * f, Z, 1.6 * Z, 1.0, 1.0);
        md.m = m;
        md.q = -q;
        o = default_opts();
        snprintf(name, sizeof(name), "scaled-m%g-q%g-Z%g", m, q, Z);
        one(B, name, &md, &o, 0, &r);
        if (2.4 * f < 0.3) {
            /* the same with the ray origin on the nearest nucleus */
            run r3;
            char with[128];
            o.nearest_origin = 1;
            snprintf(with, sizeof(with), "scaled-m%g-q%g-Z%g-nearest-origin", m, q, Z);
            one(B, with, &md, &o, 0, &r3);
            printf("    nearest-origin rule:");
            for (int a = 0; a < r3.n && a < 4; ++a) printf(" N - N(unit) %+.2e (estimate %.2e)", r3.b[a].N - base_N[a], r3.b[a].est);
            printf("\n");
            o.nearest_origin = 0;
        }
        double Gred = r.G_sum / (m * q * q * Z * Z);
        if (k == 0) {
            base_n = r.n;
            base_G = Gred;
            for (int a = 0; a < r.n && a < 4; ++a) base_N[a] = r.b[a].N;
            continue;
        }
        for (int a = 0; a < r.n && a < 4 && r.n == base_n; ++a) {
            double d = r.b[a].N - base_N[a];
            printf("    basin %d: N - N(unit) = %+.2e (estimate %.2e)%s\n", a, d, r.b[a].est, fabs(d) > r.b[a].est + 1e-5 ? "  EXCEEDS" : "");
            if (fabs(d) > r.b[a].est + 1e-5 && r.converged) { ++B->n_silent; ++B->n_silent_tol; save(B, name, &md, &o, "scaling law broken"); }
        }
        printf("    attractors %d (unit %d), sum G / (mu q^2 Z^2) - unit = %+.2e of %.4f\n", r.n, base_n, Gred - base_G, base_G);
    }
    }

    if (want(list, "separated")) {
    printf("== separated fragments: unequal 1s densities far apart, N_A -> w_A\n");
    const double apart[5] = {8.0, 14.0, 24.0, 48.0, 100.0};
    for (int k = 0; k < 5; ++k) {
        two_center(&md, QTOY_SLATER_1S, apart[k], 1.0, 1.7, 1.0, 0.6);
        o = default_opts();
        snprintf(name, sizeof(name), "separated-R%g", apart[k]);
        one(B, name, &md, &o, 0, &r);
        /* the surface lies where the two tails cross, d from A: 2 d = 3.4 (R - d) up to logarithms; what lies beyond
         * it of either fragment bounds |N_A - w_A| */
        double d = 3.4 * apart[k] / 5.4, unc = exp(-2.0 * d) * (1.0 + 2.0 * d + 2.0 * d * d) * 4.0;
        for (int a = 0; a < r.n; ++a) {
            double want = fabs(r.b[a].at[2]) < 0.5 * apart[k] ? 1.0 : 0.6;
            char why[256] = "";
            printf("    basin at z %.3f: N - w = %+.2e (tail bound %.1e, estimate %.2e)\n", r.b[a].at[2], r.b[a].N - want, unc, r.b[a].est);
            if (judge(B, &r, "fragment", r.b[a].N - want, r.b[a].est, unc, o.tol, why, sizeof(why))) save(B, name, &md, &o, why);
        }
    }
    }

    if (want(list, "shells")) {
    printf("== spherical zero-flux surfaces: nuclear basin of perturbed hydrogenic shells against the closed-form ball\n");
    for (int node = 0; node < 2; ++node) {
        double rs = shell_radius(node), ball = 0.0;
        shell_model(&md, 0.0, node);
        md.n_orbital = 2; /* the p function carries no amplitude at eps = 0 */
        if (qtoy_ball_population(&md, 0.0, rs, &ball) != 0) { printf("  no closed form\n"); continue; }
        printf("  %s: sphere radius %.10f, population %.10f\n", node ? "real 1s+2s state (nodal sphere)" : "incoherent shells", rs, ball);
        const double eps[4] = {0.1, 0.03, 0.01, 0.001};
        for (int k = 0; k < 4; ++k) {
            shell_model(&md, eps[k], node);
            o = default_opts();
            snprintf(name, sizeof(name), "shells-%s-eps%g", node ? "node" : "mixed", eps[k]);
            one(B, name, &md, &o, 0, &r);
            for (int a = 0; a < r.n; ++a) {
                if (hypot(hypot(r.b[a].at[0], r.b[a].at[1]), r.b[a].at[2]) > 0.3) continue;
                double d = r.b[a].N - ball;
                printf("    nuclear basin N %.12f ball(eps = 0) %.12f difference %+.4e over eps^2 %+.5f (estimate %.2e, converged %d)\n",
                       r.b[a].N, ball, d, d / (eps[k] * eps[k]), r.b[a].est, r.b[a].converged);
            }
        }
        shell_model(&md, 0.0, node);
        o = default_opts();
        snprintf(name, sizeof(name), "shells-%s-unperturbed", node ? "node" : "mixed");
        one(B, name, &md, &o, 0, &r);
        printf("    (one listed attractor and one centre: the integrator documents this as all of space; the sphere is a\n"
               "     degenerate attractor set and is outside its contract)\n");
    }
    }

    if (want(list, "slivers")) {
    printf("== thin slivers and small basins\n");
    const double w[4] = {1e-1, 1e-2, 1e-3, 1e-4};
    for (int k = 0; k < 4; ++k) {
        two_center(&md, QTOY_SLATER_1S, 3.0, 3.0, 1.0, 1.0, w[k]);
        o = default_opts();
        snprintf(name, sizeof(name), "sliver-weight%g", w[k]);
        one(B, name, &md, &o, 0, &r);
        for (int a = 0; a < r.n; ++a) printf("    basin at z %.3f N %.10f\n", r.b[a].at[2], r.b[a].N);
    }
    two_center(&md, QTOY_SLATER_1S, 1.6, 12.0, 1.0, 1.0, 1.0);
    o = default_opts();
    one(B, "sliver-Z12-beside-H", &md, &o, 0, &r);
    for (int a = 0; a < r.n; ++a) printf("    basin at z %.3f N %.10f\n", r.b[a].at[2], r.b[a].N);
    }

    if (want(list, "nna")) {
    printf("== non-nuclear attractor born in a pitchfork: its basin vanishes continuously\n");
    double lo = 0.0, hi = 1.0;
    int sign0 = nna_curvature(0.001) > 0.0;
    for (double c = 0.01; c <= 1.0; c += 0.01) {
        if ((nna_curvature(c) > 0.0) != sign0) { hi = c; lo = c - 0.01; break; }
    }
    for (int i = 0; i < 80; ++i) {
        double m = 0.5 * (lo + hi);
        if ((nna_curvature(m) > 0.0) == sign0) lo = m;
        else hi = m;
    }
    printf("  midpoint curvature along the axis vanishes at central amplitude %.12f\n", lo);
    const double del[6] = {0.5, 0.2, 0.05, 0.01, 0.002, 0.0003};
    for (int k = 0; k < 6; ++k) {
        nna_model(&md, lo * (1.0 + del[k]));
        o = default_opts();
        snprintf(name, sizeof(name), "nna-pitchfork-delta%g", del[k]);
        one(B, name, &md, &o, 0, &r);
        for (int a = 0; a < r.n; ++a) {
            if (hypot(hypot(r.b[a].at[0], r.b[a].at[1]), r.b[a].at[2]) < 0.5) {
                printf("    non-nuclear basin N %.10f  N / sqrt(delta) %.6f  (estimate %.2e converged %d)\n", r.b[a].N,
                       r.b[a].N / sqrt(del[k]), r.b[a].est, r.b[a].converged);
            }
        }
        if (r.n == 3) {
            /* the two outer basins are mirror images */
            double d = 0.0, est = 0.0;
            for (int a = 0; a < 3; ++a) {
                if (r.b[a].at[2] > 0.5) { d += r.b[a].N; est += r.b[a].est; }
                if (r.b[a].at[2] < -0.5) { d -= r.b[a].N; est += r.b[a].est; }
            }
            printf("    mirror difference of the outer basins %+.2e (estimates %.2e)\n", d, est);
        }
        /* the two saddles move as sqrt(delta) away from the maximum between them; the capture radius of the library
         * does not know about them */
        qtoy_search s;
        qtoy_cp cp[TOY_MAXCP];
        qtoy_search_default(&md, &s);
        int n_cp = qtoy_find_cps(&md, &s, 0.0, cp, TOY_MAXCP);
        double zs = 1e30;
        for (int a = 0; a < n_cp; ++a) {
            double d = hypot(hypot(cp[a].x[0], cp[a].x[1]), cp[a].x[2]);
            if (cp[a].signature == -1 && d < zs) zs = d;
        }
        printf("    saddles at %.5f bohr from the non-nuclear maximum; capture radius of the library rule 0.04\n", zs);
        if (zs < 0.4) {
            run r4;
            o.cap_max = 0.1 * zs;
            snprintf(name, sizeof(name), "nna-pitchfork-delta%g-small-capture", del[k]);
            one(B, name, &md, &o, 0, &r4);
            for (int a = 0; a < r4.n; ++a) {
                if (hypot(hypot(r4.b[a].at[0], r4.b[a].at[1]), r4.b[a].at[2]) < 0.5) {
                    printf("    capture radius %.2e: non-nuclear basin N %.10f  N / sqrt(delta) %.6f  (estimate %.2e converged %d)\n",
                           o.cap_max, r4.b[a].N, r4.b[a].N / sqrt(del[k]), r4.b[a].est, r4.b[a].converged);
                }
            }
        }
    }
    }

    if (want(list, "fold")) {
    printf("== annihilation in a fold: the weaker basin stays finite up to the fold and then jumps to zero\n");
    for (int k = 0; k < 5; ++k) {
        const double R[5] = {1.9, 1.75, 1.65, 1.6, 1.57};
        two_center(&md, QTOY_GAUSS_S, R[k], 1.0, 1.0, 1.0, 0.45);
        md.orbital[0].scale = md.orbital[1].scale = 0.9;
        o = default_opts();
        snprintf(name, sizeof(name), "fold-pair-R%g", R[k]);
        one(B, name, &md, &o, 0, &r);
        for (int a = 0; a < r.n; ++a) printf("    basin at z %.4f N %.8f\n", r.b[a].at[2], r.b[a].N);
    }
    }
}

/* ---- randomized scan ---- */
static void random_model(qtoy_model *md, uint64_t *s, int family)
{
    qtoy_model_init(md, 1.0, -1.0);
    int nc = 2 + (int)(toy_rng_next(s) % 3);
    static const double Zs[7] = {0.7, 1.0, 1.4, 2.0, 3.0, 5.0, 9.0};
    int planar = nc < 4;
    for (int c = 0; c < nc; ++c) {
        double Z = family == 0 ? Zs[toy_rng_next(s) % 7] : 1.0;
        double R[3];
        for (;;) {
            R[0] = toy_rng(s, -2.2, 2.2);
            R[1] = toy_rng(s, -2.2, 2.2);
            R[2] = planar ? 0.0 : toy_rng(s, -2.2, 2.2);
            int ok = 1;
            for (int d = 0; d < c; ++d) {
                ok &= hypot(hypot(R[0] - md->center[d].R0[0], R[1] - md->center[d].R0[1]), R[2] - md->center[d].R0[2]) > 0.9;
            }
            if (ok) break;
        }
        qtoy_add_center(md, R[0], R[1], R[2], Z, HUGE_VAL);
        if (family == 0) {
            qtoy_add_orbital(md, c, QTOY_SLATER_1S, 0, 1.0);
        } else {
            qtoy_add_orbital(md, c, QTOY_GAUSS_S, 0, toy_rng(s, 0.55, 1.3));
            if (family == 2) {
                double sc = toy_rng(s, 0.45, 1.0);
                for (int a = 0; a < 3; ++a) qtoy_add_orbital(md, c, QTOY_GAUSS_P, a, sc);
            }
        }
    }
    int coherent = (int)(toy_rng_next(s) % 2);
    if (coherent) {
        int a = qtoy_add_mode(md, 0, 0.0);
        for (int i = 0; i < md->n_orbital; ++i) {
            int p = md->orbital[i].kind == QTOY_GAUSS_P;
            qtoy_set_coef(md, a, i, p ? toy_rng(s, -0.35, 0.35) : toy_rng(s, 0.3, 0.9), family == 2 ? toy_rng(s, -0.2, 0.2) : 0.0);
        }
    } else {
        for (int c = 0; c < nc; ++c) {
            int a = qtoy_add_mode(md, c, 0.0);
            md->weight[c] = toy_rng(s, 0.3, 1.5);
            for (int i = 0; i < md->n_orbital; ++i) {
                if (md->orbital[i].center != c) continue;
                int p = md->orbital[i].kind == QTOY_GAUSS_P;
                qtoy_set_coef(md, a, i, p ? toy_rng(s, -0.5, 0.5) : 1.0, 0.0);
            }
        }
    }
}

static void random_suite(bed *B, int n, uint64_t seed)
{
    static const char *const fam[3] = {"slater", "gauss-s", "gauss-sp"};
    uint64_t st = seed;
    for (int i = 0; i < n; ++i) {
        qtoy_model md;
        int family = i % 3;
        random_model(&md, &st, family);
        opts o = default_opts();
        o.max_rays = 60000;
        char name[96], why[1024];
        snprintf(name, sizeof(name), "random-%llu-%d-%s", (unsigned long long)seed, i, fam[family]);
        run r;
        integrate(B, &md, &o, &r);
        check(B, name, &md, &o, &r, 0, why, sizeof(why), 1);
    }
}

static int reproduce(bed *B, const char *path)
{
    FILE *f = fopen(path, "r");
    if (!f) return 1;
    opts o = default_opts();
    char line[512];
    while (fgets(line, sizeof(line), f)) {
        if (!strncmp(line, "# t ", 4)) {
            char *p = line + 4, *q;
            o.t = strtod(p, &q);
            if ((p = strstr(q, "tol ")) != NULL) o.tol = strtod(p + 4, &q);
            if ((p = strstr(q, "max_rays ")) != NULL) o.max_rays = strtoll(p + 9, NULL, 10);
            if ((p = strstr(q, "nearest_origin ")) != NULL) o.nearest_origin = atoi(p + 15);
            if ((p = strstr(q, "cap_max ")) != NULL) o.cap_max = strtod(p + 8, NULL);
        }
    }
    rewind(f);
    qtoy_model md;
    int rc = qtoy_model_read(&md, f);
    fclose(f);
    if (rc != 0) return 1;
    run r;
    one(B, path, &md, &o, 0, &r);
    for (int a = 0; a < r.n; ++a) {
        printf("    basin at % .4f % .4f % .4f: N %.10f L %+.2e est %.2e conv %d unconverged %d rays %lld\n", r.b[a].at[0],
               r.b[a].at[1], r.b[a].at[2], r.b[a].N, r.b[a].K - r.b[a].G, r.b[a].est, r.b[a].converged,
               r.b[a].unconverged, (long long)r.b[a].rays);
    }
    return 0;
}

int main(int argc, char **argv)
{
    bed B;
    memset(&B, 0, sizeof(B));
    int threads = 2, i = 1;
    for (; i + 1 < argc && argv[i][0] == '-'; i += 2) {
        if (!strcmp(argv[i], "-j")) threads = atoi(argv[i + 1]);
        else if (!strcmp(argv[i], "-o")) B.dir = argv[i + 1];
    }
    if (i >= argc) {
        fprintf(stderr, "usage: toy_testbed [-j threads] [-o dir] exact | random N SEED | repro FILE...\n");
        return 2;
    }
    B.ctx = aim_ctx_create(threads > 1 ? AIM_EXEC_OPENMP : AIM_EXEC_SERIAL, threads);
    if (!B.ctx) return 1;
    if (!strcmp(argv[i], "exact")) {
        exact_suite(&B, i + 1 < argc ? argv[i + 1] : NULL);
    } else if (!strcmp(argv[i], "random")) {
        random_suite(&B, i + 1 < argc ? atoi(argv[i + 1]) : 30, i + 2 < argc ? strtoull(argv[i + 2], NULL, 10) : 1u);
    } else if (!strcmp(argv[i], "model") && i + 2 < argc) {
        /* writes the random parameter set IDX of seed SEED as a reproducer, without integrating */
        uint64_t st = strtoull(argv[i + 1], NULL, 10);
        int idx = atoi(argv[i + 2]);
        qtoy_model md;
        for (int k = 0; k <= idx; ++k) random_model(&md, &st, k % 3);
        opts o = default_opts();
        o.max_rays = 60000;
        char name[96];
        static const char *const fam[3] = {"slater", "gauss-s", "gauss-sp"};
        snprintf(name, sizeof(name), "random-%s-%d-%s", argv[i + 1], idx, fam[idx % 3]);
        save(&B, name, &md, &o, "random scan");
        B.n_cases = 0;
    } else if (!strcmp(argv[i], "repro")) {
        for (int k = i + 1; k < argc; ++k) {
            if (reproduce(&B, argv[k]) != 0) fprintf(stderr, "cannot read %s\n", argv[k]);
        }
    }
    printf("summary: cases %d basins %d | failures reported as success: %d checks beyond their estimate, %d of them beyond "
           "the requested tolerance | L(basin) beyond radial estimate %d | cases not converged %d | incomplete attractor "
           "lists %d | errors %d | flagged cases %d | rays %lld | integration time %.1f s\n",
           B.n_cases, B.n_basins, B.n_silent, B.n_silent_tol, B.n_L, B.n_unconv, B.n_incomplete, B.n_fail,
           B.n_flagged_cases, (long long)B.rays, B.seconds);
    aim_ctx_destroy(B.ctx);
    return 0;
}
