/*
 * toy_cps.c -- the toy model density as a test bed for aim_search_critical_points_source (branch cpfinder), which
 * sees a density through a callback. Missed points are counted against references that do not come from that
 * search: counts forced by symmetry and the model's own multistart on a much denser seed set, each of whose points
 * is a converged Newton solution. Model densities only. Nothing here changes the search.
 *
 * usage: toy_cps [-j threads] [-o reproducer_dir] [n_random [seed]] | repro FILE...
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "toy_field.h"

#include <time.h>

static int32_t toy_jet_fn(void *user, const double xyz[3], int32_t order, double *scratch, double *rho,
                          double grad[3], double hess[9])
{
    const toy_snapshot *s = (const toy_snapshot *)user;
    (void)scratch;
    qtoy_jet j;
    qtoy_eval(s->md, xyz, s->t, order >= 2 ? 2 : 1, 0, 0, &j);
    *rho = j.rho;
    if (order >= 2) {
        for (int k = 0; k < 3; ++k) grad[k] = j.g[k];
        qtoy_hessian3(&j, hess);
    }
    return AIM_OK;
}

typedef struct tally {
    int         cases, refs, found, missed, missed_cases, silent_cases, extra_real, extra_unconfirmed, seeded, seeded_listed;
    double      seconds, ref_seconds;
    const char *dir;
    aim_ctx  *ctx;
} tally;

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

static double dist(const double *a, const double *b) { return hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]); }

/* expect: counts n b r c forced by symmetry, or NULL */
static void run_case(tally *T, const char *name, const qtoy_model *md, double t, const int *expect, int verbose)
{
    const double floor_rho = 1e-8;
    qtoy_search s;
    qtoy_search_default(md, &s);
    s.n_grid = 21;
    s.rho_floor = floor_rho;
    static const int cap = TOY_MAXCP;
    qtoy_cp ref[TOY_MAXCP];
    double a0 = wall();
    int n_ref = qtoy_find_cps(md, &s, t, ref, cap), cnt[4];
    T->ref_seconds += wall() - a0;
    int n_deg = 0;
    for (int i = 0; i < n_ref; ++i) n_deg += (ref[i].flags & (QTOY_CP_DEGENERATE | QTOY_CP_NODE)) != 0;
    int ph_ref = qtoy_poincare_hopf(ref, n_ref, cnt);

    toy_snapshot snap = {md, t};
    double centers[3 * QTOY_MAX_CENTERS];
    for (int c = 0; c < md->n_center; ++c) qtoy_center_position(md, c, t, &centers[3 * c]);
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = toy_jet_fn;
    src.user = &snap;
    src.n_scratch = 1;
    src.n_centers = md->n_center;
    src.center_xyz = centers;
    aim_cp_search_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.rho_floor = floor_rho;
    aim_cp lib[TOY_MAXCP];
    aim_cp_search_report rep;
    a0 = wall();
    int32_t rc = aim_search_critical_points_source(T->ctx, &src, &opt, cap, lib, &rep);
    double dt = wall() - a0;
    T->seconds += dt;
    ++T->cases;

    int used[TOY_MAXCP] = {0}, missed = 0, refs = 0, near_fold = 0, n_seed = 0, seed_sig[TOY_MAXCP];
    double seed_xyz[3 * TOY_MAXCP];
    char detail[1200] = "";
    for (int i = 0; i < n_ref; ++i) {
        if (ref[i].flags & (QTOY_CP_DEGENERATE | QTOY_CP_NODE)) continue;
        if ((ref[i].flags & QTOY_CP_CUSP) && ref[i].signature != -3) continue;
        ++refs;
        int hit = -1;
        double tol = (ref[i].flags & QTOY_CP_CUSP) ? 1e-2 : 1e-4;
        for (int k = 0; k < rep.n_written; ++k) {
            if (!used[k] && lib[k].signature == ref[i].signature && dist(lib[k].xyz, ref[i].x) < tol) { hit = k; break; }
        }
        if (hit >= 0) {
            used[hit] = 1;
        } else {
            ++missed;
            if (!(ref[i].flags & QTOY_CP_CUSP)) {
                memcpy(&seed_xyz[3 * n_seed], ref[i].x, 3 * sizeof(double));
                seed_sig[n_seed++] = ref[i].signature;
                double m = 1e300;
                for (int k = 0; k < 3; ++k) m = fmin(m, fabs(ref[i].eig[k]));
                near_fold += m < 1e-3 * ref[i].rho;
            }
            size_t n = strlen(detail);
            if (n + 120 < sizeof(detail)) {
                snprintf(detail + n, sizeof(detail) - n, " missed (3,%+d)%s at %.4f %.4f %.4f rho %.2e;", (int)ref[i].signature,
                         (ref[i].flags & QTOY_CP_CUSP) ? " cusp" : "", ref[i].x[0], ref[i].x[1], ref[i].x[2], ref[i].rho);
            }
        }
    }
    /* does the search itself list a missed smooth point when it is given as a seed? */
    int listed = 0;
    if (n_seed) {
        aim_density_source with = src;
        with.n_extra_seeds = n_seed;
        with.extra_seed_xyz = seed_xyz;
        aim_cp again[TOY_MAXCP];
        aim_cp_search_report rep2;
        aim_search_critical_points_source(T->ctx, &with, &opt, cap, again, &rep2);
        for (int i = 0; i < n_seed; ++i) {
            for (int k = 0; k < rep2.n_written; ++k) {
                if (again[k].signature == seed_sig[i] && dist(again[k].xyz, &seed_xyz[3 * i]) < 1e-4) { ++listed; break; }
            }
        }
        T->seeded += n_seed;
        T->seeded_listed += listed;
    }
    int extra_real = 0, extra_un = 0;
    for (int k = 0; k < rep.n_written; ++k) {
        if (used[k] || lib[k].type == AIM_CP_DEGENERATE) continue;
        double x[4] = {lib[k].xyz[0], lib[k].xyz[1], lib[k].xyz[2], t};
        qtoy_cp c;
        if (qtoy_newton(md, &s, 3, x, &c) == 0 && dist(c.x, lib[k].xyz) < 1e-4 && c.signature == lib[k].signature) ++extra_real;
        else ++extra_un;
    }
    int sym_missed = 0;
    if (expect) {
        for (int k = 0; k < 4; ++k) sym_missed += expect[k] > rep.counts_nbrc[k] ? expect[k] - rep.counts_nbrc[k] : 0;
    }
    T->refs += refs;
    T->found += refs - missed;
    T->missed += missed;
    T->extra_real += extra_real;
    T->extra_unconfirmed += extra_un;
    int any = missed > 0 || sym_missed > 0;
    T->missed_cases += any;
    /* success reported although points are missing: sum 1 and no flag that says the result is unfinished */
    int silent = any && rc == AIM_OK && rep.euler == 1 &&
                 !(rep.status_flags & (AIM_CPS_TRUNCATED | AIM_CPS_DEGENERATE_POINTS | AIM_CPS_STILL_FINDING |
                                       AIM_CPS_DENSITY_AT_BOX | AIM_CPS_SOURCE_FAILED));
    T->silent_cases += silent;
    if (verbose || any || extra_un) {
        printf("%-36s rc %d flags %d lib n %d b %d r %d c %d (sum %d) ref n %d b %d r %d c %d (sum %d%s) missed %d/%d extra %d+%d time %.2fs%s%s%s\n",
               name, (int)rc, (int)rep.status_flags, (int)rep.counts_nbrc[0], (int)rep.counts_nbrc[1], (int)rep.counts_nbrc[2],
               (int)rep.counts_nbrc[3], (int)rep.euler, cnt[0], cnt[1], cnt[2], cnt[3], ph_ref, n_deg ? ", degenerate or nodal sets present" : "",
               missed, refs, extra_real, extra_un, dt, silent ? " SILENT" : "", near_fold ? " (near a fold)" : "", detail);
        if (n_seed) printf("    with the missed smooth points as extra seeds the search lists %d of %d\n", listed, n_seed);
        if (sym_missed) printf("    symmetry-forced counts %d %d %d %d: short by %d\n", expect[0], expect[1], expect[2], expect[3], sym_missed);
        fflush(stdout);
    }
    if (any && T->dir) {
        char path[512];
        snprintf(path, sizeof(path), "%s/cps-%s.toy", T->dir, name);
        FILE *f = fopen(path, "w");
        if (f) {
            fprintf(f, "# reproducer for aim_search_critical_points_source: %s\n# t %.17g rho_floor %g\n#%s\n", name, t, floor_rho, detail);
            qtoy_model_write(md, f);
            fclose(f);
        }
    }
}

static void symmetric(qtoy_model *md, int kind, int n, const double (*P)[3])
{
    qtoy_model_init(md, 1.0, -1.0);
    for (int c = 0; c < n; ++c) {
        qtoy_add_center(md, P[c][0], P[c][1], P[c][2], 1.0, HUGE_VAL);
        qtoy_add_orbital(md, c, kind, 0, 1.0);
        qtoy_set_coef(md, qtoy_add_mode(md, c < QTOY_MAX_GROUPS ? c : 0, 0.0), c, 1.0, 0.0);
    }
}

static void symmetric_cases(tally *T)
{
    qtoy_model md;
    const double h = sqrt(3.0);
    for (int k = 0; k < 4; ++k) {
        const double d[4] = {1.8, 2.4, 3.6, 5.0};
        const double P2[2][3] = {{0, 0, -0.5 * d[k]}, {0, 0, 0.5 * d[k]}};
        const double R = d[k] / h;
        const double P3[3][3] = {{R, 0, 0}, {-0.5 * R, 0.5 * h * R, 0}, {-0.5 * R, -0.5 * h * R, 0}};
        const double a = d[k] / (2.0 * sqrt(2.0));
        const double P4[4][3] = {{a, a, a}, {a, -a, -a}, {-a, a, -a}, {-a, -a, a}};
        const int e2[4] = {2, 1, 0, 0}, e3[4] = {3, 3, 1, 0}, e4[4] = {4, 6, 4, 1};
        for (int kind = 0; kind < 2; ++kind) {
            int kk = kind ? QTOY_GAUSS_S : QTOY_SLATER_1S;
            char name[64];
            const char *kn = kind ? "gauss" : "slater";
            /* the forced counts hold where the centres are resolved as maxima: checked against the reference */
            symmetric(&md, kk, 2, P2);
            snprintf(name, sizeof(name), "pair-%s-d%.1f", kn, d[k]);
            run_case(T, name, &md, 0.0, (kind == 0 || d[k] > 2.0) ? e2 : NULL, 1);
            symmetric(&md, kk, 3, P3);
            snprintf(name, sizeof(name), "triangle-%s-d%.1f", kn, d[k]);
            run_case(T, name, &md, 0.0, (kind == 0 || d[k] > 3.0) ? e3 : NULL, 1);
            symmetric(&md, kk, 4, P4);
            snprintf(name, sizeof(name), "tetrahedron-%s-d%.1f", kn, d[k]);
            run_case(T, name, &md, 0.0, (kind == 0 || d[k] > 3.0) ? e4 : NULL, 1);
        }
    }
}

static void preset_cases(tally *T)
{
    for (int32_t p = 0; p < qtoy_preset_count(); ++p) {
        qtoy_model md;
        double t0, t1;
        qtoy_preset(p, &md, &t0, &t1);
        for (int k = 1; k <= 3; ++k) {
            char name[64];
            snprintf(name, sizeof(name), "%s-t%d", qtoy_preset_name(p), k);
            run_case(T, name, &md, t0 + 0.23 * k * (t1 - t0), NULL, k == 1);
        }
    }
    /* close to the folds of the exact one-centre superposition and of the three-centre ring */
    const char *which[3] = {"hyd-1s2pz", "h3-ring", "nna-birth"};
    for (int w = 0; w < 3; ++w) {
        qtoy_model md;
        double t0, t1;
        qtoy_preset(qtoy_preset_index(which[w]), &md, &t0, &t1);
        qtoy_search s;
        qtoy_search_default(&md, &s);
        s.t1 = t1;
        qtoy_fold f[48];
        int nf = qtoy_find_folds(&md, &s, f, 48);
        for (int i = 0; i < nf && i < 3; ++i) {
            const double off[3] = {1e-2, 1e-4, 1e-6};
            for (int k = 0; k < 3; ++k) {
                char name[64];
                snprintf(name, sizeof(name), "%s-fold%d-off%.0e", which[w], i, off[k]);
                run_case(T, name, &md, f[i].t + (f[i].birth == 1 ? off[k] : -off[k]) * (t1 - t0), NULL, 1);
            }
        }
    }
}

static void random_cases(tally *T, int n, uint64_t seed)
{
    uint64_t st = seed;
    for (int i = 0; i < n; ++i) {
        qtoy_model md;
        qtoy_model_init(&md, 1.0, -1.0);
        int nc = 2 + (int)(toy_rng_next(&st) % 5), family = i % 3;
        for (int c = 0; c < nc; ++c) {
            static const double Zs[5] = {0.7, 1.0, 2.0, 5.0, 12.0};
            double Z = family == 0 ? Zs[toy_rng_next(&st) % 5] : 1.0;
            qtoy_add_center(&md, toy_rng(&st, -2.5, 2.5), toy_rng(&st, -2.5, 2.5), toy_rng(&st, -2.5, 2.5), Z, HUGE_VAL);
            if (family == 0) {
                qtoy_add_orbital(&md, c, QTOY_SLATER_1S, 0, 1.0);
            } else {
                qtoy_add_orbital(&md, c, QTOY_GAUSS_S, 0, toy_rng(&st, 0.6, 1.2));
                if (family == 2) qtoy_add_orbital(&md, c, QTOY_GAUSS_P, (int)(toy_rng_next(&st) % 3), toy_rng(&st, 0.5, 1.0));
            }
        }
        int a = qtoy_add_mode(&md, 0, 0.0);
        for (int k = 0; k < md.n_orbital; ++k) {
            qtoy_set_coef(&md, a, k, md.orbital[k].kind == QTOY_GAUSS_P ? toy_rng(&st, -0.5, 0.5) : toy_rng(&st, 0.3, 0.9),
                          family == 2 ? toy_rng(&st, -0.3, 0.3) : 0.0);
        }
        char name[64];
        snprintf(name, sizeof(name), "random-%llu-%d-%s", (unsigned long long)seed, i,
                 family == 0 ? "slater" : (family == 1 ? "gauss-s" : "gauss-sp"));
        run_case(T, name, &md, 0.0, NULL, 0);
        if (i % 25 == 24) printf("... %d random cases\n", i + 1);
    }
}

/* reruns the case of a reproducer file */
static int reproduce(tally *T, const char *path)
{
    FILE *f = fopen(path, "r");
    if (!f) return 1;
    char line[512];
    double t = 0.0;
    while (fgets(line, sizeof(line), f)) {
        if (!strncmp(line, "# t ", 4)) t = strtod(line + 4, NULL);
    }
    rewind(f);
    qtoy_model md;
    int rc = qtoy_model_read(&md, f);
    fclose(f);
    if (rc != 0) return 1;
    run_case(T, path, &md, t, NULL, 1);
    return 0;
}

int main(int argc, char **argv)
{
    tally T;
    memset(&T, 0, sizeof(T));
    int threads = 2, i = 1;
    for (; i + 1 < argc && argv[i][0] == '-'; i += 2) {
        if (!strcmp(argv[i], "-j")) threads = atoi(argv[i + 1]);
        else if (!strcmp(argv[i], "-o")) T.dir = argv[i + 1];
    }
    if (i < argc && !strcmp(argv[i], "repro")) {
        T.dir = NULL;
        T.ctx = aim_ctx_create(threads > 1 ? AIM_EXEC_OPENMP : AIM_EXEC_SERIAL, threads);
        if (!T.ctx) return 1;
        for (int k = i + 1; k < argc; ++k) {
            if (reproduce(&T, argv[k]) != 0) fprintf(stderr, "cannot read %s\n", argv[k]);
        }
        aim_ctx_destroy(T.ctx);
        return 0;
    }
    int n = i < argc ? atoi(argv[i]) : 60;
    uint64_t seed = i + 1 < argc ? strtoull(argv[i + 1], NULL, 10) : 1u;
    T.ctx = aim_ctx_create(threads > 1 ? AIM_EXEC_OPENMP : AIM_EXEC_SERIAL, threads);
    if (!T.ctx) return 1;
    printf("== symmetry-forced cases\n");
    symmetric_cases(&T);
    printf("== presets and points close to folds\n");
    preset_cases(&T);
    printf("== random models, seed %llu (only cases with a difference are listed)\n", (unsigned long long)seed);
    random_cases(&T, n, seed);
    printf("summary: cases %d | reference points %d found %d missed %d in %d cases, %d of those cases reported as success "
           "(sum 1, no unfinished flag) | library-only points confirmed %d, unconfirmed %d | library time %.1f s, "
           "reference time %.1f s | missed smooth points given back as extra seeds %d, then listed %d\n", T.cases, T.refs, T.found, T.missed, T.missed_cases, T.silent_cases, T.extra_real,
           T.extra_unconfirmed, T.seconds, T.ref_seconds, T.seeded, T.seeded_listed);
    aim_ctx_destroy(T.ctx);
    return 0;
}
