/*
 * test_ints_store.c -- the store of shell-quartet blocks and the screening statistics of the direct J/K build
 * (src/aim_ints_md.c).
 *
 * The native SCF forms one J/K build with tau = 0 per Hessian-vector product of its Newton solver, dozens per
 * iteration, and a build with tau = 0 evaluates every canonical shell quartet whatever the density. The handle therefore
 * keeps the blocks: the first tau = 0 build only counts, the C1 build after it evaluates and keeps them, and every later
 * build (C1, group-reduced, any thread count) digests the kept blocks. The test counts work, never time:
 *   - the number of shell quartets that the engine evaluates is 2 NQ however many builds follow (NQ: the canonical
 *     quartets), and every later build replays NQ of them (reduced builds: the representatives of the orbits);
 *   - J and K are the same bits from the direct build, the build that fills the store and the builds that read it, for a
 *     symmetric density, one that is a rounding off symmetric and several densities at once, at one thread and at several,
 *     and the reduced builds equal the C1 build to 1e-11 and the reduced builds without the store to the bit;
 *   - a budget too small for the blocks leaves the handle direct (state OFF) and the builds exact;
 *   - a build with tau > 0 never reads the store, and the quartets that it screens are counted: the screened fraction at
 *     the default threshold stays above its floor (a build that stops screening costs 2 to 3 times the work of the
 *     C1 builds of the Newton solver), grows with the threshold, and the error of the screened build stays within
 *     the bound of aim/ints.h;
 *   - the response build (aim_ints_jk_response) screens relative to the density, so the same quartets are skipped for a
 *     density a million times smaller; it fills the store when it is the second build and reads it afterwards, in C1
 *     and on the group, within its bound of the exact build, and its bits are the same whether the engine evaluates the
 *     blocks, fills the store or reads it (a handle without a store included);
 *   - builds from several threads on one handle (POSIX): one fill, every quartet digested once per build, the same bits.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if !defined(_WIN32)
#  include <pthread.h>
#endif

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

#define MAXATOM 8

typedef struct mol {
    int32_t n;
    double  Z[MAXATOM];
    double  xyz[3 * MAXATOM];
} mol;

static void add_atom(mol *m, double z, double x, double y, double zc)
{
    m->Z[m->n] = z;
    m->xyz[3 * m->n] = x;
    m->xyz[3 * m->n + 1] = y;
    m->xyz[3 * m->n + 2] = zc;
    ++m->n;
}

static mol ethylene(void)
{
    mol m;
    memset(&m, 0, sizeof(m));
    add_atom(&m, 6.0, 0.0, 0.0, 1.2565);
    add_atom(&m, 6.0, 0.0, 0.0, -1.2565);
    add_atom(&m, 1.0, 0.0, 1.7437, 2.3205);
    add_atom(&m, 1.0, 0.0, -1.7437, 2.3205);
    add_atom(&m, 1.0, 0.0, 1.7437, -2.3205);
    add_atom(&m, 1.0, 0.0, -1.7437, -2.3205);
    return m;
}

/* A basis of the kind of the built-in one (aim_wfn_from_geometry): a contracted s core, split valence s and p, and a d
 * on the heavy atoms; spherical shells, one contraction each (no SCF is run, the orbital is a placeholder). */
static aim_wfn *make_wfn(const mol *m)
{
    enum { MAXSH = 16 * MAXATOM };
    int32_t sh_a[MAXSH], sh_l[MAXSH], sh_n[MAXSH], n_sh = 0, ip = 0;
    double exps[4 * MAXSH], cfs[4 * MAXSH];
    for (int32_t a = 0; a < m->n; ++a) {
        const double z = m->Z[a], z2 = z * z;
        if (z <= 2.5) {
            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 3;
            exps[ip] = 260.0 * z2; cfs[ip++] = 0.0062;
            exps[ip] = 39.0 * z2; cfs[ip++] = 0.0460;
            exps[ip] = 8.8 * z2; cfs[ip++] = 0.2200;
            ++n_sh;
            const double val_s[3] = {2.10 * z2, 0.58 * z2, 0.165 * z2};
            for (int k = 0; k < 3; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1; exps[ip] = val_s[k]; cfs[ip++] = 1.0; ++n_sh;
            }
            sh_a[n_sh] = a; sh_l[n_sh] = 1; sh_n[n_sh] = 1; exps[ip] = 0.85 * z2; cfs[ip++] = 1.0; ++n_sh;
        } else {
            const double zeff = 0.35 * (z - 2.0) + 0.65, zv2 = zeff * zeff;
            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 4;
            exps[ip] = 180.0 * z2; cfs[ip++] = 0.0045;
            exps[ip] = 27.0 * z2; cfs[ip++] = 0.0340;
            exps[ip] = 5.8 * z2; cfs[ip++] = 0.1850;
            exps[ip] = 1.4 * z2; cfs[ip++] = 0.5600;
            ++n_sh;
            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1; exps[ip] = 0.45 * z2; cfs[ip++] = 1.0; ++n_sh;
            const double vs[2] = {0.52 * zv2, 0.14 * zv2}, vp[2] = {1.15 * zv2, 0.26 * zv2};
            for (int k = 0; k < 2; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1; exps[ip] = vs[k]; cfs[ip++] = 1.0; ++n_sh;
            }
            for (int k = 0; k < 2; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 1; sh_n[n_sh] = 1; exps[ip] = vp[k]; cfs[ip++] = 1.0; ++n_sh;
            }
            sh_a[n_sh] = a; sh_l[n_sh] = 2; sh_n[n_sh] = 1; exps[ip] = 0.55 * zv2; cfs[ip++] = 1.0; ++n_sh;
        }
    }
    int32_t nao = 0;
    for (int32_t s = 0; s < n_sh; ++s) nao += 2 * sh_l[s] + 1;
    double occ[1] = {1.0};
    double *orb = (double *)calloc((size_t)nao, sizeof(double));
    if (!orb) return NULL;
    orb[0] = 1.0;
    aim_wfn *w = aim_wfn_create_gto(m->n, m->Z, m->xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs, 0, 1, 1, occ, orb);
    free(orb);
    return w;
}

static uint64_t g_rng = 88172645463325252ull;
static double rnd(void)
{
    g_rng ^= g_rng << 13; g_rng ^= g_rng >> 7; g_rng ^= g_rng << 17;
    return (double)(g_rng >> 11) / 9007199254740992.0 - 0.5;
}

static int same_bits(const double *a, const double *b, size_t n)
{
    return memcmp(a, b, n * sizeof(double)) == 0;
}

static double max_diff(const double *a, const double *b, size_t n)
{
    double d = 0.0;
    for (size_t i = 0; i < n; ++i) d = fmax(d, fabs(a[i] - b[i]));
    return d;
}

static int64_t n_canonical(const aim_ints *in)
{
    const int64_t ns = aim_ints_nshells(in), np = ns * (ns + 1) / 2;
    return np * (np + 1) / 2;
}

/* one build with tau = 0 on a handle: J and K of the n_dm densities in D */
static int build(aim_ctx *ctx, const aim_ints *in, int32_t n_dm, const double *D, size_t nn, double *J, double *K)
{
    memset(J, 0, (size_t)n_dm * nn * sizeof(double));
    memset(K, 0, (size_t)n_dm * nn * sizeof(double));
    return aim_ints_jk(ctx, in, n_dm, D, 0.0, J, K, NULL) == AIM_OK;
}

#if !defined(_WIN32)
/* three threads that build on one handle at the same time: the second build that any of them makes fills the store (once),
 * the builds that meet the store being filled evaluate, and the later ones read it */
typedef struct conc_job {
    aim_ctx       *ctx;
    const aim_ints *in;
    const double  *D;
    double        *J, *K;
    int            ok;
} conc_job;

static void *conc_run(void *arg)
{
    conc_job *j = (conc_job *)arg;
    j->ok = 1;
    for (int rep = 0; rep < 4; ++rep) {
        if (aim_ints_jk(j->ctx, j->in, 1, j->D, 0.0, j->J, j->K, NULL) != AIM_OK) j->ok = 0;
    }
    return NULL;
}
#endif

int main(void)
{
    const mol m = ethylene();
    aim_wfn *w = make_wfn(&m);
    CHECK(w != NULL, "the wavefunction");
    const int32_t nao = w->nao;
    const size_t nn = (size_t)nao * (size_t)nao;
    const int32_t nt = AIM_TEST_THREAD_COUNT;
    aim_ctx *c1 = aim_ctx_create(AIM_EXEC_OSTHREAD, 1);
    aim_ctx *cn = aim_ctx_create(AIM_EXEC_OSTHREAD, nt > 1 ? nt : 2);
    CHECK(c1 && cn, "contexts");

    /* densities: a symmetric one, one that is a few roundings off symmetric (as the density of a Hessian-vector product
     * is), and two that are plainly not symmetric, for the batched builds */
    double *Dsym = (double *)calloc(nn, sizeof(double)), *Dnear = (double *)calloc(nn, sizeof(double));
    double *Dgen = (double *)calloc(2 * nn, sizeof(double)), *Dtwo = (double *)calloc(2 * nn, sizeof(double));
    for (int32_t i = 0; i < nao; ++i) {
        for (int32_t j = 0; j <= i; ++j) {
            const double v = 0.2 * rnd() / (1.0 + 0.3 * (double)abs(i - j));
            Dsym[(size_t)i * (size_t)nao + (size_t)j] = Dsym[(size_t)j * (size_t)nao + (size_t)i] = v;
        }
    }
    memcpy(Dnear, Dsym, nn * sizeof(double));
    for (int32_t i = 1; i < nao; ++i) Dnear[(size_t)i * (size_t)nao] *= (1.0 + 2.2e-16);
    for (size_t i = 0; i < 2 * nn; ++i) Dgen[i] = 0.2 * rnd();
    for (int32_t d = 0; d < 2; ++d) {
        memcpy(Dtwo + (size_t)d * nn, Dsym, nn * sizeof(double));
        for (size_t i = 0; i < nn; ++i) Dtwo[(size_t)d * nn + i] *= (d == 0) ? 1.0 : 0.5;
    }
    double *J[6], *K[6];
    for (int i = 0; i < 6; ++i) {
        J[i] = (double *)calloc(2 * nn, sizeof(double));
        K[i] = (double *)calloc(2 * nn, sizeof(double));
        CHECK(J[i] && K[i], "memory");
    }
    CHECK(Dsym && Dnear && Dgen && Dtwo, "memory");

    /* --- 1. the life of the store: count, fill, replay; the same bits throughout ------------------------------------ */
    {
        aim_ints *in = aim_ints_create(w), *ref = aim_ints_create(w);
        CHECK(in && ref, "integral handles");
        CHECK(aim_ints_store_set_limit(ref, 0) == AIM_OK, "no store for the reference handle");
        const int64_t nq = n_canonical(in);
        aim_ints_store_report r;
        CHECK(aim_ints_store_info(in, &r) == AIM_OK && r.state == AIM_INTS_STORE_EMPTY && r.n_builds == 0 &&
              r.n_evaluated == 0 && r.n_replayed == 0 && r.limit_bytes > 0, "a new handle holds nothing");
        const double *dens[3] = {Dsym, Dnear, Dgen};
        const int32_t ndm[3] = {1, 1, 2};
        for (int t = 0; t < 3; ++t) {
            /* the reference: a handle without a store, every build evaluates */
            CHECK(build(c1, ref, ndm[t], dens[t], nn, J[0], K[0]), "reference build");
            for (int rep = 0; rep < 5; ++rep) {
                CHECK(build(c1, in, ndm[t], dens[t], nn, J[1], K[1]), "build %d of density %d", rep, t);
                CHECK(same_bits(J[0], J[1], (size_t)ndm[t] * nn) && same_bits(K[0], K[1], (size_t)ndm[t] * nn),
                      "density %d: build %d (direct, filling or replayed) differs from the build without a store", t, rep);
            }
        }
        /* 15 builds so far: the first counted, the second filled, thirteen replayed */
        CHECK(aim_ints_store_info(in, &r) == AIM_OK, "report");
        CHECK(r.state == AIM_INTS_STORE_READY && r.n_fills == 1 && r.n_builds == 15, "store state %d, %d fills, %lld builds",
              (int)r.state, (int)r.n_fills, (long long)r.n_builds);
        CHECK(r.n_evaluated == 2 * nq, "the engine evaluated %lld shell quartets over 15 builds, expected 2 x %lld (the first "
              "build and the filling one)", (long long)r.n_evaluated, (long long)nq);
        CHECK(r.n_replayed == 13 * nq, "the store replayed %lld shell quartets, expected 13 x %lld", (long long)r.n_replayed,
              (long long)nq);
        CHECK(r.bytes > 0 && r.bytes <= r.limit_bytes, "the store holds %llu bytes of a budget of %llu",
              (unsigned long long)r.bytes, (unsigned long long)r.limit_bytes);
        printf("store: %d AO, %lld canonical quartets, %.1f MB; 15 builds evaluated %lld quartets and replayed %lld\n",
               (int)nao, (long long)nq, (double)r.bytes / 1048576.0, (long long)r.n_evaluated, (long long)r.n_replayed);
        aim_ints_destroy(ref);

        /* a build with tau > 0 does not read the store, and counts the quartets that it screens */
        aim_ints_stats st;
        CHECK(aim_ints_jk(cn, in, 1, Dsym, 1e-10, J[2], K[2], &st) == AIM_OK, "screened build");
        const int64_t e0 = r.n_evaluated, p0 = r.n_replayed;
        CHECK(aim_ints_store_info(in, &r) == AIM_OK && r.n_replayed == p0 && r.n_evaluated == e0 + (st.n_quartets - st.n_screened),
              "a build with tau > 0 evaluated %lld quartets and replayed %lld (stats: %lld visited, %lld screened)",
              (long long)(r.n_evaluated - e0), (long long)(r.n_replayed - p0), (long long)st.n_quartets,
              (long long)st.n_screened);
        aim_ints_destroy(in);
    }

    /* --- 2. the thread count does not matter: the same bits for the direct, filling and replayed builds --------------- */
    {
        aim_ints *a = aim_ints_create(w), *b = aim_ints_create(w);
        CHECK(a && b, "handles");
        for (int rep = 0; rep < 3; ++rep) {
            CHECK(build(c1, a, 2, Dgen, nn, J[0], K[0]) && build(cn, b, 2, Dgen, nn, J[1], K[1]), "builds");
            CHECK(same_bits(J[0], J[1], 2 * nn) && same_bits(K[0], K[1], 2 * nn),
                  "build %d: %d threads and one thread differ (store state %d)", rep, (int)(nt > 1 ? nt : 2), rep);
        }
        aim_ints_destroy(a);
        aim_ints_destroy(b);
    }

    /* --- 3. a budget that is too small leaves the handle direct ------------------------------------------------------ */
    {
        aim_ints *in = aim_ints_create(w), *ref = aim_ints_create(w);
        CHECK(in && ref, "handles");
        CHECK(aim_ints_store_set_limit(in, 4096) == AIM_OK && aim_ints_store_set_limit(ref, 0) == AIM_OK, "budgets");
        const int64_t nq = n_canonical(in);
        aim_ints_store_report r;
        for (int rep = 0; rep < 4; ++rep) {
            CHECK(build(c1, in, 1, Dnear, nn, J[0], K[0]) && build(c1, ref, 1, Dnear, nn, J[1], K[1]), "builds");
            CHECK(same_bits(J[0], J[1], nn) && same_bits(K[0], K[1], nn), "build %d under a small budget differs", rep);
        }
        CHECK(aim_ints_store_info(in, &r) == AIM_OK && r.state == AIM_INTS_STORE_OFF && r.bytes == 0 && r.n_replayed == 0 &&
              r.n_evaluated == 4 * nq, "a budget of 4096 bytes: state %d, %lld bytes, %lld replayed, %lld evaluated",
              (int)r.state, (long long)r.bytes, (long long)r.n_replayed, (long long)r.n_evaluated);
        CHECK(aim_ints_store_info(ref, &r) == AIM_OK && r.state == AIM_INTS_STORE_EMPTY && r.n_replayed == 0 &&
              r.n_evaluated == 4 * nq, "no budget: the engine evaluates every build");
        aim_ints_destroy(in);
        aim_ints_destroy(ref);
    }

    /* --- 4. the group-reduced builds read the store and give the bits of the ones that evaluate -------------------- */
    {
        aim_ints *in = aim_ints_create(w), *ref = aim_ints_create(w);
        CHECK(in && ref && aim_ints_store_set_limit(ref, 0) == AIM_OK, "handles");
        double *S = (double *)calloc(nn, sizeof(double)), *T = (double *)calloc(nn, sizeof(double));
        double *V = (double *)calloc(nn, sizeof(double)), *Dp = (double *)malloc(nn * sizeof(double));
        CHECK(S && T && V && Dp, "memory");
        CHECK(aim_ints_int1e(in, S, T, V) == AIM_OK, "one-electron integrals");
        for (size_t i = 0; i < nn; ++i) T[i] += V[i];
        aim_sym_group grp;
        CHECK(aim_sym_detect_atoms(w->atomic_Z, NULL, NULL, NULL, w->n_atoms, w->atom_xyz, 1e-7, 1e-8, &grp) == AIM_OK, "group");
        aim_ints_sym *sy = NULL;
        aim_scf_sym_report rep;
        memset(&rep, 0, sizeof(rep));
        CHECK(aim_ints_sym_create(in, &grp, w->atom_xyz, S, T, 1e-10, &sy, &rep) == AIM_OK && sy != NULL,
              "the group of the integrals of ethylene (%s)", rep.note);
        memcpy(Dp, Dsym, nn * sizeof(double));
        CHECK(aim_ints_sym_project_density(sy, NULL, 1, Dp) == AIM_OK, "invariant density");
        uint8_t act[AIM_SYM_MAX_OPS];
        double defect = 0.0;
        const int32_t n_act = aim_ints_sym_select(sy, 1, Dp, 1e-12, act, &defect);
        CHECK(n_act == aim_ints_sym_n_ops(sy) && n_act > 1, "the projected density is invariant under %d of %d operations",
              (int)n_act, (int)aim_ints_sym_n_ops(sy));
        aim_ints_sym_counts cnt_in, cnt_ref;
        /* a C1 build and a reduced one (counts the second call), then the store is filled by the C1 build that follows */
        CHECK(build(c1, in, 1, Dp, nn, J[0], K[0]), "C1 build");
        CHECK(aim_ints_jk_sym(cn, in, sy, act, 1, Dp, 0.0, J[1], K[1], &cnt_in) == AIM_OK, "reduced build, direct");
        CHECK(build(c1, in, 1, Dp, nn, J[2], K[2]), "C1 build that fills");
        aim_ints_store_report r;
        CHECK(aim_ints_store_info(in, &r) == AIM_OK && r.state == AIM_INTS_STORE_READY, "store state %d", (int)r.state);
        const int64_t e0 = r.n_evaluated;
        CHECK(aim_ints_jk_sym(c1, in, sy, act, 1, Dp, 0.0, J[3], K[3], &cnt_ref) == AIM_OK, "reduced build, replayed");
        CHECK(aim_ints_jk_sym(cn, in, sy, act, 1, Dp, 0.0, J[4], K[4], NULL) == AIM_OK, "reduced build, replayed, threads");
        CHECK(aim_ints_store_info(in, &r) == AIM_OK && r.n_evaluated == e0 && r.n_replayed >= 2 * cnt_ref.n_computed,
              "the reduced builds evaluated %lld quartets, expected none", (long long)(r.n_evaluated - e0));
        CHECK(same_bits(J[1], J[3], nn) && same_bits(K[1], K[3], nn) && same_bits(J[1], J[4], nn) && same_bits(K[1], K[4], nn),
              "the reduced builds that read the store differ from the one that evaluates");
        CHECK(cnt_in.n_computed == cnt_ref.n_computed && cnt_in.n_equivalent == cnt_ref.n_equivalent &&
              cnt_in.n_images == cnt_ref.n_images, "the counts of the reduced builds differ (%lld, %lld)",
              (long long)cnt_in.n_computed, (long long)cnt_ref.n_computed);
        /* the same reduced build on a handle without a store: the bits of the evaluating builds */
        CHECK(aim_ints_jk_sym(c1, ref, sy, act, 1, Dp, 0.0, J[5], K[5], NULL) == AIM_OK, "reduced build, no store");
        CHECK(same_bits(J[1], J[5], nn) && same_bits(K[1], K[5], nn), "a handle without a store gives other bits");
        CHECK(same_bits(J[0], J[2], nn) && same_bits(K[0], K[2], nn), "the filling C1 build differs from the direct one");
        const double jmax = fmax(1.0, max_diff(J[0], J[5], nn) + 1.0);
        CHECK(max_diff(J[0], J[1], nn) / jmax < 1e-11 && max_diff(K[0], K[1], nn) / jmax < 1e-11,
              "the reduced J and K differ from the C1 build by %.2e and %.2e", max_diff(J[0], J[1], nn), max_diff(K[0], K[1], nn));
        printf("reduced builds: %d operations; %lld of %lld canonical quartets evaluated per build, x%.1f; read the store, "
               "same bits\n", (int)n_act, (long long)cnt_ref.n_computed, (long long)cnt_ref.n_quartets,
               (double)cnt_ref.n_equivalent / (double)cnt_ref.n_computed);
        /* the response build on the group: the representatives, screened relative to the density, from the store (the list of
         * representatives that the reduced builds above made is the one it reads) */
        {
            const double eps = 1e-12;
            double dmax = 0.0;
            for (size_t i = 0; i < nn; ++i) dmax = fmax(dmax, fabs(Dp[i]));
            aim_ints_sym_counts cr;
            CHECK(aim_ints_jk_response(cn, in, sy, act, 1, Dp, eps, J[2], K[2], &cr) == AIM_OK, "reduced response build");
            const double bound = 1e3 * eps * dmax;
            CHECK(max_diff(J[1], J[2], nn) <= bound && max_diff(K[1], K[2], nn) <= bound,
                  "the reduced response build is off by %.2e and %.2e, bound %.2e", max_diff(J[1], J[2], nn),
                  max_diff(K[1], K[2], nn), bound);
            CHECK(cr.n_quartets == cnt_ref.n_quartets && cr.n_images == cnt_ref.n_images && cr.n_screened > 0 &&
                  cr.n_computed + cr.n_screened + cr.n_images == cr.n_quartets,
                  "the counts of the reduced response build: %lld visited, %lld images, %lld screened, %lld digested",
                  (long long)cr.n_quartets, (long long)cr.n_images, (long long)cr.n_screened, (long long)cr.n_computed);
            CHECK(aim_ints_store_info(in, &r) == AIM_OK && r.n_evaluated == e0, "the reduced response build evaluated quartets");
        }
        free(S); free(T); free(V); free(Dp);
        aim_ints_sym_destroy(sy);
        aim_sym_group_free(&grp);
        aim_ints_destroy(in);
        aim_ints_destroy(ref);
    }

    /* --- 5. screening: the statistics of the tau > 0 build ----------------------------------------------------------- */
    {
        aim_ints *in = aim_ints_create(w);
        CHECK(in != NULL, "handle");
        CHECK(aim_ints_store_set_limit(in, 0) == AIM_OK, "no store: these are the direct builds");
        /* the exact build, and the screened ones at thresholds from loose to tight */
        aim_ints_stats s0;
        CHECK(aim_ints_jk(c1, in, 1, Dsym, 0.0, J[0], K[0], &s0) == AIM_OK, "build");
        CHECK(s0.n_screened == 0 && s0.n_prim_screened == 0 && s0.n_quartets == n_canonical(in),
              "tau = 0 screened %lld quartets and %lld primitive quartets of %lld", (long long)s0.n_screened,
              (long long)s0.n_prim_screened, (long long)s0.n_quartets);
        static const double taus[4] = {1e-8, 1e-10, AIM_INTS_TAU_DEFAULT, 1e-16};
        int64_t last = INT64_MAX;
        for (int t = 0; t < 4; ++t) {
            aim_ints_stats s;
            CHECK(aim_ints_jk(c1, in, 1, Dsym, taus[t], J[1], K[1], &s) == AIM_OK, "screened build");
            const double frac = (double)s.n_screened / (double)s.n_quartets;
            const double err = fmax(max_diff(J[0], J[1], nn), max_diff(K[0], K[1], nn));
            printf("tau %.0e: %lld of %lld shell quartets screened (%.1f%%), %lld primitive quartets, error %.1e\n", taus[t],
                   (long long)s.n_screened, (long long)s.n_quartets, 100.0 * frac, (long long)s.n_prim_screened, err);
            CHECK(s.n_quartets == s0.n_quartets && s.n_screened <= last, "the screened count must fall with the threshold");
            CHECK(err <= 2.0e3 * taus[t] + 1e-14, "tau %.0e: error %.2e exceeds the bound of aim/ints.h", taus[t], err);
            if (taus[t] == AIM_INTS_TAU_DEFAULT) {
                CHECK(frac > 0.10, "at the default threshold only %.1f%% of the shell quartets are screened (a build that "
                      "stops screening costs 2 to 3 times the work)", 100.0 * frac);
                CHECK(s.n_prim_screened > 0, "no primitive quartet screened at the default threshold");
            }
            last = s.n_screened;
        }
        aim_ints_destroy(in);
    }

    /* --- 6. the response build: screening relative to the density, the store filled and read all the same --------------- */
    {
        aim_ints *in = aim_ints_create(w), *ref = aim_ints_create(w);
        CHECK(in && ref && aim_ints_store_set_limit(ref, 0) == AIM_OK, "handles");
        const int64_t nq = n_canonical(in);
        const double eps = 1e-12;
        double dmax = 0.0;
        for (size_t i = 0; i < nn; ++i) dmax = fmax(dmax, fabs(Dnear[i]));
        CHECK(build(c1, ref, 1, Dnear, nn, J[0], K[0]), "the exact build");
        aim_ints_sym_counts c[4];
        aim_ints_store_report r;
        /* build 1 counts and evaluates the quartets that it does not screen; build 2 fills the store with all of them */
        CHECK(aim_ints_jk_response(c1, in, NULL, NULL, 1, Dnear, eps, J[1], K[1], &c[0]) == AIM_OK, "response build 1");
        CHECK(aim_ints_store_info(in, &r) == AIM_OK && r.state == AIM_INTS_STORE_EMPTY && r.n_evaluated == c[0].n_computed &&
              c[0].n_screened > 0, "response build 1: state %d, %lld evaluated, %lld screened", (int)r.state,
              (long long)r.n_evaluated, (long long)c[0].n_screened);
        const int64_t e1 = r.n_evaluated;
        CHECK(aim_ints_jk_response(cn, in, NULL, NULL, 1, Dnear, eps, J[2], K[2], &c[1]) == AIM_OK, "response build 2");
        CHECK(aim_ints_store_info(in, &r) == AIM_OK && r.state == AIM_INTS_STORE_READY && r.n_evaluated == e1 + nq,
              "response build 2 filled the store (state %d) and evaluated %lld quartets, expected all %lld", (int)r.state,
              (long long)(r.n_evaluated - e1), (long long)nq);
        CHECK(c[1].n_screened == c[0].n_screened && c[1].n_computed == c[0].n_computed,
              "the filling response build screened %lld and digested %lld quartets, the first %lld and %lld",
              (long long)c[1].n_screened, (long long)c[1].n_computed, (long long)c[0].n_screened, (long long)c[0].n_computed);
        const int64_t p1 = r.n_replayed;
        CHECK(aim_ints_jk_response(c1, in, NULL, NULL, 1, Dnear, eps, J[3], K[3], &c[2]) == AIM_OK, "response build 3");
        CHECK(aim_ints_store_info(in, &r) == AIM_OK && r.n_evaluated == e1 + nq && r.n_replayed == p1 + c[2].n_computed &&
              c[2].n_computed == c[1].n_computed, "response build 3 evaluated %lld quartets and replayed %lld, expected none and %lld",
              (long long)(r.n_evaluated - e1 - nq), (long long)(r.n_replayed - p1), (long long)c[1].n_computed);
        CHECK(same_bits(J[2], J[3], nn) && same_bits(K[2], K[3], nn),
              "the build that fills the store and the one that reads it differ (any thread count)");
        CHECK(same_bits(J[1], J[2], nn) && same_bits(K[1], K[2], nn),
              "the response build that evaluates (the first) and the one that fills the store differ");
        const double bound = 1e3 * eps * dmax;
        double e_direct = fmax(max_diff(J[0], J[1], nn), max_diff(K[0], K[1], nn));
        double e_store = fmax(max_diff(J[0], J[3], nn), max_diff(K[0], K[3], nn));
        CHECK(e_direct <= bound && e_store <= bound, "the response builds are off by %.2e (direct) and %.2e (store), bound %.2e",
              e_direct, e_store, bound);
        /* the decisions and the error scale with the density: the same quartets are screened for a density a million times
         * smaller, and the response is a million times smaller */
        double *Dsmall = (double *)malloc(nn * sizeof(double));
        CHECK(Dsmall != NULL, "memory");
        for (size_t i = 0; i < nn; ++i) Dsmall[i] = 1e-6 * Dnear[i];
        CHECK(aim_ints_jk_response(c1, in, NULL, NULL, 1, Dsmall, eps, J[4], K[4], &c[3]) == AIM_OK, "response build, small density");
        CHECK(c[3].n_screened == c[2].n_screened && c[3].n_computed == c[2].n_computed,
              "a density a million times smaller screens %lld quartets, not %lld", (long long)c[3].n_screened,
              (long long)c[2].n_screened);
        double rel = 0.0;
        for (size_t i = 0; i < nn; ++i) rel = fmax(rel, fabs(1e6 * J[4][i] - J[3][i]) + fabs(1e6 * K[4][i] - K[3][i]));
        CHECK(rel <= 1e-12 * (1.0 + max_diff(J[3], J[5], nn)), "the response does not scale with the density (%.2e)", rel);
        /* eps = 0 is the build with tau = 0, bit for bit */
        CHECK(aim_ints_jk_response(c1, in, NULL, NULL, 1, Dnear, 0.0, J[4], K[4], &c[3]) == AIM_OK, "response build, eps = 0");
        CHECK(c[3].n_screened == 0 && same_bits(J[0], J[4], nn) && same_bits(K[0], K[4], nn),
              "eps = 0 screened %lld quartets or differs from the build with tau = 0", (long long)c[3].n_screened);
        /* a handle without a store evaluates every response build: the same bits as the builds that fill and read the store */
        CHECK(aim_ints_jk_response(cn, ref, NULL, NULL, 1, Dnear, eps, J[4], K[4], &c[3]) == AIM_OK, "response build, no store");
        CHECK(same_bits(J[3], J[4], nn) && same_bits(K[3], K[4], nn),
              "the response build of a handle without a store differs from the one that reads the store");
        printf("response builds: eps %.0e screens %lld of %lld shell quartets, error %.1e (engine) and %.1e (store), the same bits "
               "from the engine, the filling build and the store, which the second build filled and the third read\n", eps,
               (long long)c[2].n_screened, (long long)c[2].n_quartets, e_direct, e_store);
        free(Dsmall);
        aim_ints_destroy(in);
        aim_ints_destroy(ref);
    }

#if !defined(_WIN32)
    /* --- 8. builds on one handle from several threads at once ---------------------------------------------------------- */
    {
        aim_ints *in = aim_ints_create(w), *ref = aim_ints_create(w);
        CHECK(in && ref && aim_ints_store_set_limit(ref, 0) == AIM_OK, "handles");
        const int64_t nq = n_canonical(in);
        CHECK(build(c1, ref, 1, Dnear, nn, J[0], K[0]), "the reference build");
        enum { NT = 3 };
        conc_job job[NT];
        pthread_t th[NT];
        int created[NT] = {0}, started = 0;
        for (int t = 0; t < NT; ++t) {
            job[t].ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 1);
            job[t].in = in;
            job[t].D = Dnear;
            job[t].J = (double *)calloc(nn, sizeof(double));
            job[t].K = (double *)calloc(nn, sizeof(double));
            job[t].ok = 0;
            CHECK(job[t].ctx && job[t].J && job[t].K, "memory");
        }
        for (int t = 0; t < NT; ++t) {
            if (pthread_create(&th[t], NULL, conc_run, &job[t]) == 0) { created[t] = 1; ++started; }
        }
        for (int t = 0; t < NT; ++t) if (created[t]) pthread_join(th[t], NULL);
        CHECK(started == NT, "only %d of %d threads started", started, (int)NT);
        aim_ints_store_report r;
        for (int t = 0; t < NT; ++t) {
            CHECK(job[t].ok == 1, "a build of thread %d failed", t);
            CHECK(same_bits(J[0], job[t].J, nn) && same_bits(K[0], job[t].K, nn),
                  "thread %d: the builds that overlapped differ from the reference", t);
        }
        CHECK(aim_ints_store_info(in, &r) == AIM_OK && r.state == AIM_INTS_STORE_READY && r.n_fills == 1 &&
              r.n_builds == 4 * NT, "after %d overlapping builds the store is in state %d with %d fills and %lld builds", 4 * (int)NT,
              (int)r.state, (int)r.n_fills, (long long)r.n_builds);
        CHECK(r.n_evaluated + r.n_replayed == 4 * (int64_t)NT * nq, "the %d builds digested %lld quartets (%lld evaluated, %lld replayed), "
              "expected %lld", 4 * (int)NT, (long long)(r.n_evaluated + r.n_replayed), (long long)r.n_evaluated,
              (long long)r.n_replayed, (long long)(4 * (int64_t)NT * nq));
        CHECK(r.n_evaluated >= 2 * nq, "fewer quartets evaluated (%lld) than the first build and the fill need", (long long)r.n_evaluated);
        printf("overlapping builds: %d threads x 4 builds, one fill, %lld quartets evaluated and %lld replayed, the same bits as the reference\n",
               (int)NT, (long long)r.n_evaluated, (long long)r.n_replayed);
        for (int t = 0; t < NT; ++t) { aim_ctx_destroy(job[t].ctx); free(job[t].J); free(job[t].K); }
        aim_ints_destroy(in);
        aim_ints_destroy(ref);
    }
#endif

    /* --- 7. the whole SCF: the engine evaluates the canonical quartets twice at most, however many builds its solver forms --- */
    {
        mol wm;
        memset(&wm, 0, sizeof(wm));
        const double hx = 1.81 * 0.7922, hz = -1.81 * 0.6103;
        add_atom(&wm, 8.0, 0.0, 0.0, 0.2);
        add_atom(&wm, 1.0, hx, 0.0, 0.2 + hz);
        add_atom(&wm, 1.0, -hx, 0.0, 0.2 + hz);
        double e = 0.0;
        aim_wfn *sw = aim_wfn_from_geometry(cn, wm.n, wm.Z, wm.xyz, 0, 1, &e);
        CHECK(sw != NULL, "the SCF of water");
        aim_ints *si = aim_ints_create(sw);
        CHECK(si != NULL, "the handle of the SCF basis");
        const int64_t nq = n_canonical(si);
        const aim_scf_sym_report *sr = &sw->scf_sym;
        /* the solver forms a build per Hessian-vector product (hundreds for water) and reads the blocks of its first two
         * builds from then on: the quartets evaluated are bounded by the first, group-reduced build and the filling one */
        CHECK(sr->ints_builds >= 30 && sr->ints_store_state == AIM_INTS_STORE_READY,
              "the SCF of water formed %lld J/K builds and its store is in state %d", (long long)sr->ints_builds,
              (int)sr->ints_store_state);
        CHECK(sr->ints_evaluated <= 2 * nq, "the SCF of water evaluated %lld shell quartets over %lld builds, the bound is 2 x %lld",
              (long long)sr->ints_evaluated, (long long)sr->ints_builds, (long long)nq);
        CHECK(sr->ints_replayed > 4 * sr->ints_evaluated, "the SCF of water replayed %lld shell quartets and evaluated %lld",
              (long long)sr->ints_replayed, (long long)sr->ints_evaluated);
        printf("SCF of water: %lld J/K builds evaluated %lld shell quartets (%.2f x the %lld canonical ones) and replayed %lld\n",
               (long long)sr->ints_builds, (long long)sr->ints_evaluated, (double)sr->ints_evaluated / (double)nq,
               (long long)nq, (long long)sr->ints_replayed);
        aim_ints_destroy(si);
        aim_wfn_destroy(sw);
    }

    printf("PASS: store of quartet blocks and screening statistics\n");
    for (int i = 0; i < 6; ++i) { free(J[i]); free(K[i]); }
    free(Dsym); free(Dnear); free(Dgen); free(Dtwo);
    aim_ctx_destroy(c1);
    aim_ctx_destroy(cn);
    aim_wfn_destroy(w);
    return 0;
}
