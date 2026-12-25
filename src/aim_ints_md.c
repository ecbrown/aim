/*
 * aim_ints_md.c — Native Analytical McMurchie-Davidson 1e & 2e GTO Integrals
 *
 * Shell-based evaluation of overlap S, kinetic T, nuclear attraction V_ne and electron repulsion integrals
 * (mu nu | kappa lambda) in Spherical Harmonic (cart = 0) and Cartesian (cart = 1) GTO bases.
 *
 * AOs sharing a centre, an angular momentum and an exponent list form a shell. Each primitive pair of a shell pair
 * is expanded once in Hermite Gaussians already transformed to the contracted AO pair; a quartet is then a sum over
 * primitive quartets of two matrix products with the Hermite Coulomb tensor R_{t+tau,u+nu,v+phi}.
 *
 * Implements CONVENTIONS.md Principle 2 in pure ISO C17 (zero VLAs, zero globals).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#if !defined(__wasm__) && !defined(AIM_DISABLE_PTHREADS)
#  if defined(_MSC_VER) && !defined(__clang__)
#    include <intrin.h>
#  else
#    include <stdatomic.h>
#  endif
#endif

#define QINTS_LMAX_MAX AIM_MAX_ANGULAR_MOMENTUM /* max angular momentum per shell */
#define QINTS_LTOT_MAX (4 * QINTS_LMAX_MAX)
#define QINTS_NCART_MAX (((QINTS_LMAX_MAX + 1) * (QINTS_LMAX_MAX + 2)) / 2)
#define QINTS_PAIR_EXP_MAX 120.0             /* primitive pairs with exp(-more) vanish in double precision */
#define QINTS_BOYS_STEP 0.1                  /* grid of the tabulated Boys function */
#define QINTS_BOYS_TAYLOR 8                  /* terms: remainder <= (STEP/2)^8 / 8! = 9.7e-16 relative */
#define QINTS_NH(L) ((((L) + 1) * ((L) + 2) * ((L) + 3)) / 6)

typedef struct qints_shell {
    double   center[3];
    int32_t  l, ncart, nfunc, nprim;
    int32_t *ao;        /* [nfunc] */
    double  *alpha;     /* [nprim] */
    double  *W;         /* [nprim * nfunc * ncart] */
} qints_shell;

typedef struct qints_pair {
    int32_t A, B;       /* B = -1: single auxiliary shell A (density fitting) */
    int32_t L, nh, na, nb, nab, npp;
    double *p;          /* [npp] */
    double *P;          /* [npp * 3] */
    double *H;          /* [npp * nh * nab] */
    double *qp;         /* [npp] sqrt(max over AO pairs |(ab|ab)|) of each primitive pair */
    double  Q;          /* the same for the contracted pair: |(ab|cd)| <= Q_ab Q_cd */
} qints_pair;

/* A flag that threads may read and change at the same time (single-threaded builds: a plain int) */
#if defined(__wasm__) || defined(AIM_DISABLE_PTHREADS)
typedef int qints_flag;
static int  qints_flag_load(const qints_flag *f) { return *f; }
static void qints_flag_store(qints_flag *f, int v) { *f = v; }
static int  qints_flag_cas(qints_flag *f, int expected, int desired)
{
    if (*f != expected) return 0;
    *f = desired;
    return 1;
}
#elif defined(_MSC_VER) && !defined(__clang__)
typedef volatile long qints_flag;
static int  qints_flag_load(const qints_flag *f) { return (int)_InterlockedCompareExchange((volatile long *)f, 0, 0); }
static void qints_flag_store(qints_flag *f, int v) { (void)_InterlockedExchange(f, (long)v); }
static int  qints_flag_cas(qints_flag *f, int expected, int desired)
{
    return _InterlockedCompareExchange(f, (long)desired, (long)expected) == (long)expected;
}
#else
typedef atomic_int qints_flag;
static int  qints_flag_load(const qints_flag *f) { return atomic_load_explicit((qints_flag *)f, memory_order_acquire); }
static void qints_flag_store(qints_flag *f, int v) { atomic_store_explicit(f, v, memory_order_release); }
static int  qints_flag_cas(qints_flag *f, int expected, int desired)
{
    return atomic_compare_exchange_strong_explicit(f, &expected, desired, memory_order_acq_rel, memory_order_acquire);
}
#endif

/* Quartets are dealt into this fixed number of batches, whatever the thread count. Each batch sums into its own
 * J and K; the batches of one wave (one per thread) run concurrently and are then added in batch order, so the
 * result does not depend on the number of threads. Memory: threads x (2 n_dm nao^2 + one quartet workspace). */
#define QINTS_NBATCH 61

/* The store of the shell-quartet blocks of a handle (aim_ints_store_info in aim_internal.h). A J/K build with tau = 0
 * evaluates every canonical quartet (ab|cd) = pair pb >= pair pk whatever the density, so the blocks can be kept and the
 * builds that follow only digest them: the Newton solver of the native SCF forms one such build per Hessian-vector
 * product, dozens per iteration. A block is the engine's own output, nab x ncd doubles in [ij * ncd + kl] order. The blocks
 * of a batch (the quartets that the walk of one batch meets, in increasing quartet number) follow each other in the order
 * of that walk, so that a build reads the store from the front to the back, a batch at a time: the segment of batch b
 * starts at base[b], and a block is found by adding the sizes of the blocks that precede it.
 * The store is filled by the second C1 build that is eligible (a build with tau = 0, or a response build, which screens but
 * whose blocks are all kept; the first only counts), in parallel (every quartet owns its block), published with a release
 * store of state and read-only once READY, so any number of concurrent builds may read it. It is bounded: over its
 * budget, or without the memory, the handle stays direct. */

enum { QINTS_STORE_EMPTY = 0, QINTS_STORE_FILLING = 1, QINTS_STORE_READY = 2, QINTS_STORE_OFF = 3 };
#define QINTS_STORE_DEFAULT_BYTES ((uint64_t)2 << 30)   /* 2 GiB: about 215 AOs of the compact code-test basis */
#define QINTS_STORE_WASM_BYTES ((uint64_t)128 << 20)

typedef struct qints_store {
    qints_flag state;         /* QINTS_STORE_*; READY publishes the fields below */
    qints_flag lock;          /* protects the counters and the decision to fill */
    int64_t    n_builds;      /* builds planned: with tau = 0, or response builds */
    int64_t    n_evaluated;   /* canonical shell quartets evaluated by builds of the handle (every kind of build) */
    int64_t    n_replayed;    /* canonical shell quartets digested from the store */
    int32_t    n_fills;
    uint64_t   limit;         /* budget in bytes (blocks and tables); 0: no store */
    uint64_t   bytes;         /* what the store holds now */
    double    *data;
    uint64_t   base[QINTS_NBATCH + 1]; /* the segment of batch b is data[base[b] .. base[b + 1] - 1] */
    struct qints_reps *reps;  /* the representatives of the quartet orbits of the group last used (see qints_reps) */
    int32_t    reps_refs;     /* builds reading reps */
} qints_store;

struct aim_ints {
    int32_t      nao, nsh, natom, lmax;
    double      *Z, *xyz;
    double      *zeta;       /* nullable [natom]: Gaussian nuclear exponents, NULL = every nucleus a point */
    qints_shell *sh;
    int32_t      npair;      /* nsh (nsh + 1) / 2, pair (A >= B) at A (A + 1) / 2 + B */
    qints_pair  *pair;
    qints_store *store;      /* nullable: the quartet blocks of the tau = 0 builds (see above) */
    /* Hermite Coulomb recursion up to total order 4 lmax */
    int32_t      Ltab;
    int32_t     *rec_i1, *rec_i2;
    int8_t      *rec_axis;
    double      *rec_c;
    /* index of h1 + h2 for Hermite orders up to 2 lmax */
    int32_t      nhp;
    int32_t     *sumidx;     /* [nhp * nhp] */
    double      *sgn;        /* (-1)^(t+u+v) [nhp] */
    double       boys_switch;
    int32_t      boys_points;
    double      *boys;       /* [boys_points * (Ltab + QINTS_BOYS_TAYLOR)] F_m at the grid points */
    /* external provider of the shell integrals; pstate == NULL: the internal engine */
    aim_ints_provider prov;
    void        *pstate;
    char         provider[40];
};

/* -------------------------------------------------------------------------
 * Boys function and Hermite Coulomb tensor
 * ------------------------------------------------------------------------- */

/* The all-positive series F_m = exp(-T) sum_k (2T)^k / ((2m+1)(2m+3)...(2m+2k+1)), summed until its terms drop
 * below one ulp (adaptive: the number of terms follows T). Used to tabulate. */
static double qints_boys_series(int m, double T)
{
    double two_T = 2.0 * T, denom = (double)(2 * m + 1);
    double term = 1.0 / denom, sum = term;
    for (int k = 1; k < 600; ++k) {
        denom += 2.0;
        term *= two_T / denom;
        sum += term;
        if (term <= 1e-17 * sum && denom > two_T) break;
    }
    return exp(-T) * sum;
}

static int qints_boys_table(aim_ints *in)
{
    in->boys_switch = (double)(in->Ltab > 24 ? in->Ltab + 12 : 36);
    in->boys_points = (int32_t)(in->boys_switch / QINTS_BOYS_STEP + 0.5) + 1;
    int nm = in->Ltab + QINTS_BOYS_TAYLOR;
    in->boys = (double *)malloc((size_t)in->boys_points * (size_t)nm * sizeof(double));
    if (!in->boys) return 0;
    for (int i = 0; i < in->boys_points; ++i) {
        double T = QINTS_BOYS_STEP * (double)i, ex = exp(-T);
        double *F = in->boys + (size_t)i * nm;
        F[nm - 1] = qints_boys_series(nm - 1, T);
        for (int m = nm - 2; m >= 0; --m) F[m] = (2.0 * T * F[m + 1] + ex) / (double)(2 * m + 1);
    }
    return 1;
}

/* F_0..F_mmax(T), T >= 0, mmax <= in->Ltab, to a few 1e-15 relative: below boys_switch an eight-term Taylor expansion
 * of F_mmax about the nearest grid point (dF_m/dT = -F_{m+1}) followed by downward recursion; above, F_0 from erf and
 * upward recursion, which damps errors because T > mmax. */
static void qints_boys(const aim_ints *in, int mmax, double T, double *F)
{
    if (T < in->boys_switch) {
        int i = (int)(T / QINTS_BOYS_STEP + 0.5);
        if (i >= in->boys_points) i = in->boys_points - 1;
        double h = QINTS_BOYS_STEP * (double)i - T;
        const double *g = in->boys + (size_t)i * (in->Ltab + QINTS_BOYS_TAYLOR) + mmax;
        double v = g[7];
        v = g[6] + v * h * (1.0 / 7.0);
        v = g[5] + v * h * (1.0 / 6.0);
        v = g[4] + v * h * (1.0 / 5.0);
        v = g[3] + v * h * 0.25;
        v = g[2] + v * h * (1.0 / 3.0);
        v = g[1] + v * h * 0.5;
        v = g[0] + v * h;
        F[mmax] = v;
        if (mmax > 0) {
            double ex = exp(-T), two_T = 2.0 * T;
            for (int m = mmax - 1; m >= 0; --m) F[m] = (two_T * F[m + 1] + ex) / (double)(2 * m + 1);
        }
    } else {
        double sT = sqrt(T), inv_2T = 0.5 / T, ex = exp(-T);
        F[0] = (0.5 * AIM_SQRT_PI / sT) * erf(sT);
        for (int m = 0; m < mmax; ++m) F[m + 1] = ((double)(2 * m + 1) * F[m] - ex) * inv_2T;
    }
}

/* R[h] = pref R^0_{tuv}(theta, X) for t+u+v <= L, h = aim_tuv_idx(t,u,v). The buffer is updated in place from
 * order n+1 to order n, highest index first, because every entry depends only on lower indices. */
static void qints_hermite_R(const aim_ints *in, int L, double theta, const double X[3], double pref, double *R)
{
    double F[QINTS_LTOT_MAX + 1], seed[QINTS_LTOT_MAX + 1] = {0.0};
    qints_boys(in, L, theta * (X[0] * X[0] + X[1] * X[1] + X[2] * X[2]), F);
    double f = pref;
    for (int n = 0; n <= L; ++n) {
        seed[n] = f * F[n];
        f *= -2.0 * theta;
    }
    R[0] = seed[L];
    for (int n = L - 1; n >= 0; --n) {
        for (int h = QINTS_NH(L - n) - 1; h > 0; --h) {
            R[h] = X[in->rec_axis[h]] * R[in->rec_i1[h]] + in->rec_c[h] * R[in->rec_i2[h]];
        }
        R[0] = seed[n];
    }
}

/* Hermite expansion E[i][j][t] of one Cartesian direction, stored as E[(i * (lb+1) + j) * nt + t] */
static void qints_e1d(int la, int lb, double p, double PA, double PB, double k0, double *E)
{
    int nj = lb + 1, nt = la + lb + 2;
    memset(E, 0, (size_t)(la + 1) * (size_t)nj * (size_t)nt * sizeof(double));
    double inv_2p = 0.5 / p;
    E[0] = k0;
    for (int i = 0; i < la; ++i) {
        const double *s = E + (size_t)i * nj * nt;
        double *d = E + (size_t)(i + 1) * nj * nt;
        for (int t = 0; t <= i + 1; ++t) {
            double v = PA * s[t] + (double)(t + 1) * s[t + 1];
            if (t > 0) v += inv_2p * s[t - 1];
            d[t] = v;
        }
    }
    for (int i = 0; i <= la; ++i) {
        for (int j = 0; j < lb; ++j) {
            const double *s = E + (size_t)(i * nj + j) * nt;
            double *d = E + (size_t)(i * nj + j + 1) * nt;
            for (int t = 0; t <= i + j + 1; ++t) {
                double v = PB * s[t] + (double)(t + 1) * s[t + 1];
                if (t > 0) v += inv_2p * s[t - 1];
                d[t] = v;
            }
        }
    }
}

static void qints_cart_exps(int l, int c, int e[3])
{
    int k = 0;
    e[0] = e[1] = e[2] = 0;
    for (int ix = l; ix >= 0; --ix) {
        for (int iy = l - ix; iy >= 0; --iy, ++k) {
            if (k == c) {
                e[0] = ix; e[1] = iy; e[2] = l - ix - iy;
                return;
            }
        }
    }
}

static int qints_cart_index(int l, const int32_t e[3])
{
    int rem = l - e[0];
    return rem * (rem + 1) / 2 + (rem - e[1]);
}

/* -------------------------------------------------------------------------
 * Shells from the AO term table
 * ------------------------------------------------------------------------- */

typedef struct qints_aoinfo {
    int32_t  l, nalpha, cap;
    double  *alpha;
} qints_aoinfo;

static void qints_aoinfo_free(qints_aoinfo *info)
{
    if (!info) return;
    free(info->alpha);
    info->alpha = NULL;
    info->cap = 0;
    info->nalpha = 0;
}

static int qints_ao_info(int32_t nao, const int32_t *ao_term_off, const aim_prim_term *terms,
                         int32_t mu, qints_aoinfo *info)
{
    if (!ao_term_off || !terms || mu < 0 || mu >= nao) return 0;
    int32_t i0 = ao_term_off[mu], i1 = ao_term_off[mu + 1];
    if (i1 <= i0) return 0;
    const aim_prim_term *t0 = &terms[i0];
    info->l = t0->exp_xyz[0] + t0->exp_xyz[1] + t0->exp_xyz[2];
    info->nalpha = 0;
    if (info->l < 0 || info->l > QINTS_LMAX_MAX) return 0;
    int32_t max_terms = i1 - i0;
    if (max_terms > info->cap) {
        double *na = (double *)realloc(info->alpha, (size_t)max_terms * sizeof(double));
        if (!na) return 0;
        info->alpha = na;
        info->cap = max_terms;
    }
    for (int32_t i = i0; i < i1; ++i) {
        const aim_prim_term *t = &terms[i];
        if (t->exp_xyz[0] + t->exp_xyz[1] + t->exp_xyz[2] != info->l || t->center[0] != t0->center[0] ||
            t->center[1] != t0->center[1] || t->center[2] != t0->center[2]) {
            return 0;
        }
        int k = 0;
        while (k < info->nalpha && info->alpha[k] != t->alpha) ++k;
        if (k == info->nalpha) {
            info->alpha[info->nalpha++] = t->alpha;
        }
    }
    return 1;
}

static void qints_free_shells(aim_ints *in)
{
    if (in->sh) {
        for (int32_t s = 0; s < in->nsh; ++s) {
            free(in->sh[s].ao);
            free(in->sh[s].alpha);
            free(in->sh[s].W);
        }
    }
    free(in->sh);
}

static void qints_pair_free(qints_pair *pr)
{
    free(pr->p);
    free(pr->P);
    free(pr->H);
    free(pr->qp);
}

static void qints_reps_free(struct qints_reps *rp);

static void qints_store_free(qints_store *st)
{
    if (!st) return;
    qints_reps_free(st->reps);
    free(st->data);
    free(st);
}

void aim_ints_destroy(aim_ints *in)
{
    if (!in) return;
    if (in->pair) {
        for (int32_t k = 0; k < in->npair; ++k) qints_pair_free(&in->pair[k]);
    }
    free(in->pair);
    qints_store_free(in->store);
    if (in->pstate) in->prov.destroy(in->pstate);
    qints_free_shells(in);
    free(in->Z); free(in->xyz); free(in->zeta);
    free(in->rec_i1); free(in->rec_i2); free(in->rec_axis); free(in->rec_c);
    free(in->sumidx); free(in->sgn); free(in->boys);
    free(in);
}

/* Shells only (enough for one-electron integrals) */
static aim_ints *qints_create_shells_raw(int32_t n_atoms, int32_t nao, const int32_t *ao_term_off,
                                         const aim_prim_term *terms, const double *atomic_Z,
                                         const double *atom_xyz, const double *nuclear_zeta)
{
    if (n_atoms <= 0 || (size_t)n_atoms > SIZE_MAX / (3u * sizeof(double)) || nao <= 0 ||
        !ao_term_off || !terms || !atomic_Z || !atom_xyz || ao_term_off[0] != 0 || ao_term_off[nao] <= 0) return NULL;
    for (int32_t mu = 0; mu < nao; ++mu) {
        if (ao_term_off[mu] < 0 || ao_term_off[mu + 1] <= ao_term_off[mu]) return NULL;
    }
    aim_ints *in = (aim_ints *)calloc(1, sizeof(aim_ints));
    int32_t *owner = (int32_t *)malloc((size_t)nao * sizeof(int32_t));
    int32_t *first = (int32_t *)malloc((size_t)nao * sizeof(int32_t));
    int32_t *count = (int32_t *)calloc((size_t)nao, sizeof(int32_t));
    qints_aoinfo a = {0}, b = {0};
    if (!in || !owner || !first || !count) goto fail;
    in->nao = nao;
    in->natom = n_atoms;
    snprintf(in->provider, sizeof(in->provider), "internal");
    for (int32_t mu = 0; mu < nao; ++mu) {
        if (!qints_ao_info(nao, ao_term_off, terms, mu, &a)) goto fail;
        const aim_prim_term *ta = &terms[ao_term_off[mu]];
        int32_t found = -1;
        for (int32_t s = in->nsh - 1; s >= 0 && found < 0; --s) {
            const aim_prim_term *tb = &terms[ao_term_off[first[s]]];
            if (tb->center[0] != ta->center[0] || tb->center[1] != ta->center[1] ||
                tb->center[2] != ta->center[2]) {
                continue;
            }
            if (!qints_ao_info(nao, ao_term_off, terms, first[s], &b) || b.l != a.l || b.nalpha != a.nalpha) continue;
            int same = 1;
            for (int i = 0; i < a.nalpha && same; ++i) {
                int k = 0;
                while (k < b.nalpha && b.alpha[k] != a.alpha[i]) ++k;
                same = (k < b.nalpha);
            }
            if (same) found = s;
        }
        if (found < 0) {
            found = in->nsh++;
            first[found] = mu;
        }
        owner[mu] = found;
        ++count[found];
    }
    in->sh = (qints_shell *)calloc((size_t)in->nsh, sizeof(qints_shell));
    if (!in->sh) goto fail;
    for (int32_t s = 0; s < in->nsh; ++s) {
        qints_shell *sh = &in->sh[s];
        if (!qints_ao_info(nao, ao_term_off, terms, first[s], &a)) goto fail;
        sh->l = a.l;
        sh->ncart = (a.l + 1) * (a.l + 2) / 2;
        sh->nprim = a.nalpha;
        memcpy(sh->center, terms[ao_term_off[first[s]]].center, sizeof(sh->center));
        sh->ao = (int32_t *)malloc((size_t)count[s] * sizeof(int32_t));
        sh->alpha = (double *)malloc((size_t)a.nalpha * sizeof(double));
        sh->W = (double *)calloc((size_t)a.nalpha * (size_t)count[s] * (size_t)sh->ncart, sizeof(double));
        if (!sh->ao || !sh->alpha || !sh->W) goto fail;
        memcpy(sh->alpha, a.alpha, (size_t)a.nalpha * sizeof(double));
        if (a.l > in->lmax) in->lmax = a.l;
    }
    for (int32_t mu = 0; mu < nao; ++mu) {
        qints_shell *sh = &in->sh[owner[mu]];
        int32_t f = sh->nfunc++;
        sh->ao[f] = mu;
    }
    for (int32_t s = 0; s < in->nsh; ++s) {
        qints_shell *sh = &in->sh[s];
        for (int32_t f = 0; f < sh->nfunc; ++f) {
            int32_t mu = sh->ao[f];
            for (int32_t i = ao_term_off[mu]; i < ao_term_off[mu + 1]; ++i) {
                const aim_prim_term *t = &terms[i];
                int k = 0;
                while (sh->alpha[k] != t->alpha) ++k;
                sh->W[((size_t)k * sh->nfunc + f) * sh->ncart + qints_cart_index(sh->l, t->exp_xyz)] += t->weight;
            }
        }
    }
    in->Z = (double *)malloc((size_t)n_atoms * sizeof(double));
    in->xyz = (double *)malloc((size_t)n_atoms * 3 * sizeof(double));
    if (!in->Z || !in->xyz) goto fail;
    memcpy(in->Z, atomic_Z, (size_t)n_atoms * sizeof(double));
    memcpy(in->xyz, atom_xyz, (size_t)n_atoms * 3 * sizeof(double));
    if (nuclear_zeta) {
        in->zeta = (double *)malloc((size_t)n_atoms * sizeof(double));
        if (!in->zeta) goto fail;
        memcpy(in->zeta, nuclear_zeta, (size_t)n_atoms * sizeof(double));
    }
    qints_aoinfo_free(&a); qints_aoinfo_free(&b);
    free(owner); free(first); free(count);
    return in;
fail:
    qints_aoinfo_free(&a); qints_aoinfo_free(&b);
    free(owner); free(first); free(count);
    aim_ints_destroy(in);
    return NULL;
}

/* One AO per shell for the local sparse route. This keeps the shell core O(nao + nterm) and avoids searching a dense
 * shell-pair grid just to identify the small set of AO pairs supplied by the fixed support mask. */
static aim_ints *qints_create_ao_shells_raw(int32_t n_atoms, int32_t nao, const int32_t *ao_term_off,
                                            const aim_prim_term *terms, const double *atomic_Z,
                                            const double *atom_xyz, const double *nuclear_zeta)
{
    if (n_atoms <= 0 || (size_t)n_atoms > SIZE_MAX / (3u * sizeof(double)) || nao <= 0 ||
        !ao_term_off || !terms || !atomic_Z || !atom_xyz ||
        ao_term_off[0] != 0 || ao_term_off[nao] <= 0 ||
        (size_t)nao > SIZE_MAX / sizeof(qints_shell)) return NULL;
    for (int32_t mu = 0; mu < nao; ++mu) {
        if (ao_term_off[mu] < 0 || ao_term_off[mu + 1] <= ao_term_off[mu]) return NULL;
    }
    aim_ints *in = (aim_ints *)calloc(1, sizeof(*in));
    qints_aoinfo info = {0};
    if (!in) return NULL;
    in->nao = nao;
    in->natom = n_atoms;
    in->nsh = nao;
    snprintf(in->provider, sizeof(in->provider), "internal");
    in->sh = (qints_shell *)calloc((size_t)nao, sizeof(*in->sh));
    in->Z = (double *)malloc((size_t)n_atoms * sizeof(*in->Z));
    in->xyz = (double *)malloc((size_t)n_atoms * 3u * sizeof(*in->xyz));
    if (!in->sh || !in->Z || !in->xyz) goto fail;
    memcpy(in->Z, atomic_Z, (size_t)n_atoms * sizeof(*in->Z));
    memcpy(in->xyz, atom_xyz, (size_t)n_atoms * 3u * sizeof(*in->xyz));
    if (nuclear_zeta) {
        in->zeta = (double *)malloc((size_t)n_atoms * sizeof(*in->zeta));
        if (!in->zeta) goto fail;
        memcpy(in->zeta, nuclear_zeta, (size_t)n_atoms * sizeof(*in->zeta));
    }
    for (int32_t mu = 0; mu < nao; ++mu) {
        qints_shell *sh = &in->sh[mu];
        if (!qints_ao_info(nao, ao_term_off, terms, mu, &info)) goto fail;
        sh->l = info.l;
        sh->ncart = (info.l + 1) * (info.l + 2) / 2;
        sh->nfunc = 1;
        sh->nprim = info.nalpha;
        sh->ao = (int32_t *)malloc(sizeof(*sh->ao));
        sh->alpha = (double *)malloc((size_t)sh->nprim * sizeof(*sh->alpha));
        sh->W = (double *)calloc((size_t)sh->nprim * (size_t)sh->ncart, sizeof(*sh->W));
        if (!sh->ao || !sh->alpha || !sh->W) goto fail;
        sh->ao[0] = mu;
        memcpy(sh->center, terms[ao_term_off[mu]].center, sizeof(sh->center));
        memcpy(sh->alpha, info.alpha, (size_t)sh->nprim * sizeof(*sh->alpha));
        for (int32_t t = ao_term_off[mu]; t < ao_term_off[mu + 1]; ++t) {
            int32_t k = 0;
            while (k < sh->nprim && sh->alpha[k] != terms[t].alpha) ++k;
            if (k == sh->nprim) goto fail;
            sh->W[(size_t)k * (size_t)sh->ncart +
                  (size_t)qints_cart_index(sh->l, terms[t].exp_xyz)] += terms[t].weight;
        }
        if (sh->l > in->lmax) in->lmax = sh->l;
    }
    qints_aoinfo_free(&info);
    return in;
fail:
    qints_aoinfo_free(&info);
    aim_ints_destroy(in);
    return NULL;
}

/* The local sparse route consumes the same primitive-term view as aim_wfn without requiring the dense all-pair grid. */
static aim_ints *qints_create_shells(const aim_wfn *w)
{
    if (!w) return NULL;
    return qints_create_shells_raw(w->n_atoms, w->nao, w->ao_term_off, w->terms,
                                   w->atomic_Z, w->atom_xyz, w->nuclear_zeta);
}

/* A cached handle owns its basis independently of the wavefunction from
 * which it was created. Compare each contracted AO in the cached shell's
 * primitive order so another electronic state can reuse those integrals. */
AIM_INTERNAL int aim_ints_matches_wfn(const aim_ints *in, const aim_wfn *w)
{
    if (!in || !w || in->nao != w->nao || in->natom != w->n_atoms) return 0;
    for (int32_t a = 0; a < w->n_atoms; ++a) {
        if (in->Z[a] != w->atomic_Z[a]) return 0;
        if ((in->zeta ? in->zeta[a] : 0.0) != aim_wfn_nuclear_zeta(w, a)) return 0;
        for (int d = 0; d < 3; ++d) if (in->xyz[3*a+d] != w->atom_xyz[3*a+d]) return 0;
    }
    size_t max_w = 1;
    for (int32_t s = 0; s < in->nsh; ++s) {
        size_t n = (size_t)in->sh[s].nprim * (size_t)in->sh[s].ncart;
        if (n > max_w) max_w = n;
    }
    double *weights = (double *)malloc(max_w * sizeof(double));
    if (!weights) return 0;
    int match = 1;
    for (int32_t s = 0; s < in->nsh && match; ++s) {
        const qints_shell *sh = &in->sh[s];
        const size_t n = (size_t)sh->nprim * (size_t)sh->ncart;
        for (int32_t f = 0; f < sh->nfunc && match; ++f) {
            const int32_t mu = sh->ao[f];
            memset(weights, 0, n * sizeof(*weights));
            for (int32_t t = w->ao_term_off[mu]; t < w->ao_term_off[mu+1]; ++t) {
                const aim_prim_term *p = &w->terms[t];
                if (p->exp_xyz[0] + p->exp_xyz[1] + p->exp_xyz[2] != sh->l) { match = 0; break; }
                for (int d = 0; d < 3; ++d) if (p->center[d] != sh->center[d]) { match = 0; break; }
                if (!match) break;
                int32_t k = 0;
                while (k < sh->nprim && sh->alpha[k] != p->alpha) ++k;
                if (k == sh->nprim) { match = 0; break; }
                weights[(size_t)k*sh->ncart + qints_cart_index(sh->l, p->exp_xyz)] += p->weight;
            }
            if (!match) break;
            for (int32_t k = 0; k < sh->nprim && match; ++k)
                for (int32_t j = 0; j < sh->ncart; ++j)
                    if (weights[(size_t)k*sh->ncart+j] != sh->W[((size_t)k*sh->nfunc+f)*sh->ncart+j]) { match = 0; break; }
        }
    }
    free(weights);
    return match;
}

static int qints_build_tables(aim_ints *in, int Ltab, int Lpair)
{
    in->Ltab = Ltab;
    int n = QINTS_NH(Ltab);
    in->nhp = QINTS_NH(Lpair);
    in->rec_i1 = (int32_t *)calloc((size_t)n, sizeof(int32_t));
    in->rec_i2 = (int32_t *)calloc((size_t)n, sizeof(int32_t));
    in->rec_axis = (int8_t *)calloc((size_t)n, sizeof(int8_t));
    in->rec_c = (double *)calloc((size_t)n, sizeof(double));
    in->sumidx = (int32_t *)malloc((size_t)in->nhp * (size_t)in->nhp * sizeof(int32_t));
    in->sgn = (double *)malloc((size_t)in->nhp * sizeof(double));
    int32_t *tuv = (int32_t *)malloc((size_t)n * 3 * sizeof(int32_t));
    if (!in->rec_i1 || !in->rec_i2 || !in->rec_axis || !in->rec_c || !in->sumidx || !in->sgn || !tuv) {
        free(tuv);
        return 0;
    }
    for (int t = 0; t <= Ltab; ++t) {
        for (int u = 0; u <= Ltab - t; ++u) {
            for (int v = 0; v <= Ltab - t - u; ++v) {
                int h = aim_tuv_idx(t, u, v);
                int e[3] = {t, u, v};
                tuv[3 * h] = t; tuv[3 * h + 1] = u; tuv[3 * h + 2] = v;
                if (h == 0) continue;
                int ax = (t > 0) ? 0 : ((u > 0) ? 1 : 2);
                int k = e[ax];
                e[ax] = k - 1;
                in->rec_axis[h] = (int8_t)ax;
                in->rec_i1[h] = aim_tuv_idx(e[0], e[1], e[2]);
                if (k > 1) {
                    e[ax] = k - 2;
                    in->rec_i2[h] = aim_tuv_idx(e[0], e[1], e[2]);
                    in->rec_c[h] = (double)(k - 1);
                }
            }
        }
    }
    for (int a = 0; a < in->nhp; ++a) {
        in->sgn[a] = ((tuv[3 * a] + tuv[3 * a + 1] + tuv[3 * a + 2]) & 1) ? -1.0 : 1.0;
        for (int b = 0; b < in->nhp; ++b) {
            in->sumidx[(size_t)a * in->nhp + b] = aim_tuv_idx(
                tuv[3 * a] + tuv[3 * b], tuv[3 * a + 1] + tuv[3 * b + 1], tuv[3 * a + 2] + tuv[3 * b + 2]);
        }
    }
    free(tuv);
    return qints_boys_table(in);
}

static int qints_prepare_core(aim_ints *in)
{
    return in && qints_build_tables(in, 4 * in->lmax, 2 * in->lmax);
}

/* -------------------------------------------------------------------------
 * Primitive-pair data
 * ------------------------------------------------------------------------- */

/* sb == NULL builds the one-centre "pair" of sa with the constant function 1 */
static int qints_pair_build(const qints_shell *sa, const qints_shell *sb, qints_pair *pr)
{
    static const double unit_w = 1.0, unit_alpha = 0.0;
    /* Callers free a partially built pair even when a range check fails before allocation. */
    pr->p = NULL;
    pr->P = NULL;
    pr->H = NULL;
    pr->qp = NULL;
    qints_shell unit;
    if (!sb) {
        memset(&unit, 0, sizeof(unit));
        memcpy(unit.center, sa->center, sizeof(unit.center));
        unit.ncart = unit.nfunc = unit.nprim = 1;
        unit.alpha = (double *)&unit_alpha;
        unit.W = (double *)&unit_w;
        sb = &unit;
    }
    int la = sa->l, lb = sb->l, L = la + lb;
    /* These exponent triples depend only on l and Cartesian component. Build them once per shell pair instead of
     * re-enumerating them for every primitive pair in the contracted shell. */
    int ea_table[QINTS_NCART_MAX][3], eb_table[QINTS_NCART_MAX][3];
    for (int ca = 0; ca < sa->ncart; ++ca) qints_cart_exps(la, ca, ea_table[ca]);
    for (int cb = 0; cb < sb->ncart; ++cb) qints_cart_exps(lb, cb, eb_table[cb]);
    pr->L = L;
    pr->nh = QINTS_NH(L);
    pr->na = sa->nfunc;
    pr->nb = sb->nfunc;
    pr->nab = sa->nfunc * sb->nfunc;
    pr->npp = 0;
    /* npp and its loop indices are int32_t; reject an unrepresentable primitive-pair capacity before multiplying. */
    if (sa->nprim <= 0 || sb->nprim <= 0 ||
        (int64_t)sa->nprim * (int64_t)sb->nprim > INT32_MAX) return 0;
    size_t nmax = (size_t)sa->nprim * (size_t)sb->nprim;
    size_t blk = (size_t)pr->nh * (size_t)pr->nab;
    if (blk == 0 || nmax > SIZE_MAX / sizeof(double) / 3u || nmax > SIZE_MAX / blk / sizeof(double)) return 0;
    size_t e1d_doubles = (size_t)(la + 1) * (size_t)(lb + 1) * (size_t)(L + 2);
    pr->p = (double *)malloc(nmax * sizeof(double));
    pr->P = (double *)malloc(nmax * 3u * sizeof(double));
    pr->H = (double *)calloc(nmax * blk, sizeof(double));
    double *E = (double *)malloc(3u * e1d_doubles * sizeof(double));
    double *g = (double *)malloc((size_t)pr->nh * (size_t)sb->nfunc * sizeof(double));
    if (!pr->p || !pr->P || !pr->H || !E || !g) {
        free(E); free(g);
        return 0;
    }
    double *Ex = E, *Ey = E + e1d_doubles, *Ez = E + 2u * e1d_doubles;
    double AB[3] = {sa->center[0] - sb->center[0], sa->center[1] - sb->center[1], sa->center[2] - sb->center[2]};
    double R2 = AB[0] * AB[0] + AB[1] * AB[1] + AB[2] * AB[2];
    int nt = L + 2;
    for (int a = 0; a < sa->nprim; ++a) {
        for (int b = 0; b < sb->nprim; ++b) {
            double al = sa->alpha[a], be = sb->alpha[b], p = al + be;
            double arg = al * be / p * R2;
            if (arg > QINTS_PAIR_EXP_MAX) continue;
            int k = pr->npp++;
            double *P = pr->P + 3 * k, *H = pr->H + (size_t)k * blk;
            pr->p[k] = p;
            for (int ax = 0; ax < 3; ++ax) P[ax] = (al * sa->center[ax] + be * sb->center[ax]) / p;
            qints_e1d(la, lb, p, P[0] - sa->center[0], P[0] - sb->center[0], exp(-arg), Ex);
            qints_e1d(la, lb, p, P[1] - sa->center[1], P[1] - sb->center[1], 1.0, Ey);
            qints_e1d(la, lb, p, P[2] - sa->center[2], P[2] - sb->center[2], 1.0, Ez);
            for (int ca = 0; ca < sa->ncart; ++ca) {
                const double *Wa = sa->W + (size_t)a * sa->nfunc * sa->ncart;
                int used = 0;
                for (int i = 0; i < sa->nfunc; ++i) used |= (Wa[i * sa->ncart + ca] != 0.0);
                if (!used) continue;
                const int *ea = ea_table[ca];
                memset(g, 0, (size_t)pr->nh * (size_t)sb->nfunc * sizeof(double));
                for (int cb = 0; cb < sb->ncart; ++cb) {
                    const double *Wb = sb->W + (size_t)b * sb->nfunc * sb->ncart;
                    const int *eb = eb_table[cb];
                    for (int j = 0; j < sb->nfunc; ++j) {
                        double wb = Wb[j * sb->ncart + cb];
                        if (wb == 0.0) continue;
                        const double *x = Ex + (size_t)(ea[0] * (lb + 1) + eb[0]) * nt;
                        const double *y = Ey + (size_t)(ea[1] * (lb + 1) + eb[1]) * nt;
                        const double *z = Ez + (size_t)(ea[2] * (lb + 1) + eb[2]) * nt;
                        for (int t = 0; t <= ea[0] + eb[0]; ++t) {
                            for (int u = 0; u <= ea[1] + eb[1]; ++u) {
                                double xy = wb * x[t] * y[u];
                                for (int v = 0; v <= ea[2] + eb[2]; ++v) {
                                    g[(size_t)aim_tuv_idx(t, u, v) * sb->nfunc + j] += xy * z[v];
                                }
                            }
                        }
                    }
                }
                for (int i = 0; i < sa->nfunc; ++i) {
                    double wa = Wa[i * sa->ncart + ca];
                    if (wa == 0.0) continue;
                    for (int h = 0; h < pr->nh; ++h) {
                        double *d = H + (size_t)h * pr->nab + (size_t)i * sb->nfunc;
                        for (int j = 0; j < sb->nfunc; ++j) d[j] += wa * g[(size_t)h * sb->nfunc + j];
                    }
                }
            }
        }
    }
    free(E); free(g);
    return 1;
}

/* -------------------------------------------------------------------------
 * Shell-quartet kernel
 * ------------------------------------------------------------------------- */

typedef struct qints_work {
    double *R, *I, *out, *tmp;
    int64_t n_prim_skipped;
    int32_t err;                /* first failure reported by a provider */
} qints_work;

static void qints_work_free(qints_work *w)
{
    free(w->R); free(w->I); free(w->out); free(w->tmp);
}

/* nab_max: largest AO-pair count of a shell pair */
static int qints_work_alloc(const aim_ints *in, size_t nab_max, qints_work *w)
{
    if (in->pstate) {
        /* The provider owns primitive/quartet work; AIM only needs one returned shell block. */
        w->out = (double *)malloc(nab_max * nab_max * sizeof(double));
        return w->out != NULL;
    }
    w->R = (double *)malloc((size_t)QINTS_NH(in->Ltab) * sizeof(double));
    w->I = (double *)malloc((size_t)in->nhp * nab_max * sizeof(double));
    w->out = (double *)malloc(nab_max * nab_max * sizeof(double));
    w->tmp = (double *)malloc(nab_max * nab_max * sizeof(double));
    return w->R && w->I && w->out && w->tmp;
}

static size_t qints_nab_max(const aim_ints *in)
{
    size_t m = 1;
    for (int32_t s = 0; s < in->nsh; ++s) {
        if ((size_t)in->sh[s].nfunc > m) m = (size_t)in->sh[s].nfunc;
    }
    return m * m;
}

/* Primitive quartets with qp_bra qp_ket < tau_prim are skipped (tau_prim <= 0: none) */
static void qints_quartet_oriented(
    const aim_ints *in, const qints_pair *bra, const qints_pair *ket, double tau_prim, qints_work *w, double *out)
{
    int nh1 = bra->nh, nh2 = ket->nh, nab = bra->nab, ncd = ket->nab, L = bra->L + ket->L;
    double *R = w->R, *I = w->I;
    memset(out, 0, (size_t)nab * (size_t)ncd * sizeof(double));
    for (int i = 0; i < bra->npp; ++i) {
        double p = bra->p[i];
        const double *P = bra->P + 3 * i;
        const double *H1 = bra->H + (size_t)i * nh1 * nab;
        memset(I, 0, (size_t)nh1 * (size_t)ncd * sizeof(double));
        int used = 0;
        for (int k = 0; k < ket->npp; ++k) {
            if (tau_prim > 0.0 && bra->qp[i] * ket->qp[k] < tau_prim) {
                ++w->n_prim_skipped;
                continue;
            }
            used = 1;
            double q = ket->p[k];
            const double *Q = ket->P + 3 * k;
            const double *H2 = ket->H + (size_t)k * nh2 * ncd;
            double X[3] = {P[0] - Q[0], P[1] - Q[1], P[2] - Q[2]};
            double pref = 2.0 * AIM_PI * AIM_PI * AIM_SQRT_PI / (p * q * sqrt(p + q));
            qints_hermite_R(in, L, p * q / (p + q), X, pref, R);
            for (int a = 0; a < nh1; ++a) {
                const int32_t *idx = in->sumidx + (size_t)a * in->nhp;
                double *restrict d = I + (size_t)a * ncd;
                if (ncd == 1) {
                    double s = 0.0;
                    for (int b = 0; b < nh2; ++b) s += in->sgn[b] * R[idx[b]] * H2[b];
                    d[0] += s;
                    continue;
                }
                int b = 0;
                for (; b + 4 <= nh2; b += 4) {
                    double r0 = in->sgn[b] * R[idx[b]], r1 = in->sgn[b + 1] * R[idx[b + 1]];
                    double r2 = in->sgn[b + 2] * R[idx[b + 2]], r3 = in->sgn[b + 3] * R[idx[b + 3]];
                    const double *restrict s0 = H2 + (size_t)b * ncd, *restrict s1 = s0 + ncd;
                    const double *restrict s2 = s1 + ncd, *restrict s3 = s2 + ncd;
                    for (int c = 0; c < ncd; ++c) d[c] += r0 * s0[c] + r1 * s1[c] + r2 * s2[c] + r3 * s3[c];
                }
                for (; b < nh2; ++b) {
                    double r = in->sgn[b] * R[idx[b]];
                    const double *restrict s = H2 + (size_t)b * ncd;
                    for (int c = 0; c < ncd; ++c) d[c] += r * s[c];
                }
            }
        }
        if (!used) continue;
        for (int a = 0; a < nh1; ++a) {
            const double *s = I + (size_t)a * ncd;
            for (int m = 0; m < nab; ++m) {
                double h = H1[(size_t)a * nab + m];
                if (h == 0.0) continue;
                double *restrict d = out + (size_t)m * ncd;
                for (int c = 0; c < ncd; ++c) d[c] += h * s[c];
            }
        }
    }
}

static double qints_quartet_cost(const qints_pair *bra, const qints_pair *ket)
{
    return (double)bra->npp * (double)bra->nh * (double)ket->nab *
           ((double)ket->npp * (double)ket->nh + (double)bra->nab);
}

/* (ab|cd) into out[nab * ncd]; evaluates the cheaper of the two bra/ket orientations. With tau > 0 primitive
 * quartets are dropped whose Cauchy-Schwarz bounds sum to less than tau per integral. */
static void qints_quartet(
    const aim_ints *in, const qints_pair *bra, const qints_pair *ket, double tau, qints_work *w, double *out)
{
    if (in->pstate) {
        /* shell-level screening only: a provider applies its own primitive cutoffs */
        int32_t rc = in->prov.eri_shells(in->pstate, bra->A, bra->B, ket->A, ket->B, out);
        if (rc != AIM_OK) {
            if (w->err == AIM_OK) w->err = rc;
            memset(out, 0, (size_t)bra->nab * (size_t)ket->nab * sizeof(double));
        }
        return;
    }
    double tau_prim = (tau > 0.0 && bra->npp && ket->npp) ? tau / ((double)bra->npp * (double)ket->npp) : 0.0;
    if (qints_quartet_cost(ket, bra) < qints_quartet_cost(bra, ket)) {
        qints_quartet_oriented(in, ket, bra, tau_prim, w, w->tmp);
        for (int m = 0; m < bra->nab; ++m) {
            for (int c = 0; c < ket->nab; ++c) {
                out[(size_t)m * ket->nab + c] = w->tmp[(size_t)c * bra->nab + m];
            }
        }
    } else {
        qints_quartet_oriented(in, bra, ket, tau_prim, w, out);
    }
}

/* -------------------------------------------------------------------------
 * Cauchy-Schwarz factors
 * ------------------------------------------------------------------------- */

static double qints_diag_max(const aim_ints *in, const qints_pair *pr, qints_work *w)
{
    double m = 0.0;
    qints_quartet(in, pr, pr, 0.0, w, w->out);
    for (int i = 0; i < pr->nab; ++i) {
        double v = fabs(w->out[(size_t)i * pr->nab + i]);
        if (v > m) m = v;
    }
    return m;
}

static int qints_pair_schwarz(const aim_ints *in, qints_pair *pr, qints_work *w)
{
    pr->qp = (double *)malloc((size_t)(pr->npp ? pr->npp : 1) * sizeof(double));
    if (!pr->qp) return 0;
    for (int k = 0; k < pr->npp; ++k) {
        qints_pair one = *pr;
        one.npp = 1;
        one.p = pr->p + k;
        one.P = pr->P + 3 * k;
        one.H = pr->H + (size_t)k * pr->nh * pr->nab;
        pr->qp[k] = sqrt(qints_diag_max(in, &one, w));
    }
    pr->Q = (pr->npp == 1) ? pr->qp[0] : sqrt(qints_diag_max(in, pr, w));
    return 1;
}

/* -------------------------------------------------------------------------
 * Public handle
 * ------------------------------------------------------------------------- */

static int32_t qints_pair_id(int32_t A, int32_t B)
{
    return A * (A + 1) / 2 + B;
}

/* Completes a shell-only handle: tables, shell pairs and Schwarz factors */
static int32_t qints_finish(aim_ints *in)
{
    in->npair = in->nsh * (in->nsh + 1) / 2;
    in->pair = (qints_pair *)calloc((size_t)in->npair, sizeof(qints_pair));
    /* Provider handles keep shell-pair metadata and provider-built Schwarz factors, not native Hermite tables. */
    if (!in->pair || (!in->pstate && !qints_prepare_core(in))) return AIM_ERR_NOMEM;
    qints_work w = {0};
    int32_t rc = qints_work_alloc(in, qints_nab_max(in), &w) ? AIM_OK : AIM_ERR_NOMEM;
    for (int32_t A = 0; A < in->nsh && rc == AIM_OK; ++A) {
        for (int32_t B = 0; B <= A && rc == AIM_OK; ++B) {
            qints_pair *pr = &in->pair[qints_pair_id(A, B)];
            pr->A = A;
            pr->B = B;
            if (in->pstate) {
                pr->L = in->sh[A].l + in->sh[B].l;
                pr->na = in->sh[A].nfunc;
                pr->nb = in->sh[B].nfunc;
                pr->nab = pr->na * pr->nb;
            } else if (!qints_pair_build(&in->sh[A], &in->sh[B], pr)) {
                rc = AIM_ERR_NOMEM;
                break;
            }
            if (!qints_pair_schwarz(in, pr, &w)) rc = AIM_ERR_NOMEM;
            if (w.err != AIM_OK) rc = w.err;
        }
    }
    qints_work_free(&w);
    /* A handle that cannot get its store control block simply never stores. */
    if (rc == AIM_OK) {
        in->store = (qints_store *)calloc(1, sizeof(qints_store));
        if (in->store) {
#if defined(__wasm__)
            in->store->limit = QINTS_STORE_WASM_BYTES;
#else
            in->store->limit = QINTS_STORE_DEFAULT_BYTES;
#endif
        }
    }
    return rc;
}

aim_ints *aim_ints_create(const aim_wfn *wfn)
{
    aim_ints *in = qints_create_shells(wfn);
    if (in && qints_finish(in) != AIM_OK) {
        aim_ints_destroy(in);
        return NULL;
    }
    return in;
}

aim_ints *aim_ints_create_with_provider(
    const aim_wfn *wfn, const aim_ints_provider *provider, int32_t *status_out)
{
    int32_t rc = AIM_ERR_ARG;
    aim_ints *in = NULL;
    if (wfn && provider && provider->abi_version == AIM_INTS_PROVIDER_ABI && provider->name && provider->version &&
        provider->create && provider->destroy && provider->pair_1e && provider->eri_shells) {
        in = qints_create_shells(wfn);
        if (in && in->zeta) {
            /* The provider ABI carries point charges only; its nuclear attraction would silently ignore the
             * Gaussian nuclei the handle declares. */
            aim_ints_destroy(in);
            in = NULL;
            rc = AIM_ERR_UNSUPPORTED;
        }
    }
    if (in) {
        aim_ints_shell_view *view = (aim_ints_shell_view *)calloc((size_t)in->nsh, sizeof(*view));
        rc = AIM_ERR_NOMEM;
        if (view) {
            for (int32_t i = 0; i < in->nsh; ++i) {
                const qints_shell *sh = &in->sh[i];
                view[i].l = sh->l;
                view[i].nfunc = sh->nfunc;
                view[i].nprim = sh->nprim;
                memcpy(view[i].center, sh->center, sizeof(view[i].center));
                view[i].exponents = sh->alpha;
                view[i].weights = sh->W;
            }
            in->prov = *provider;
            snprintf(in->provider, sizeof(in->provider), "%s %s", provider->name, provider->version);
            rc = AIM_OK;
            in->pstate = provider->create(in->nsh, view, in->natom, in->Z, in->xyz, &rc);
            if (!in->pstate && rc == AIM_OK) rc = AIM_ERR_ARG;
            if (in->pstate) rc = qints_finish(in);
        }
        free(view);
        if (rc != AIM_OK) {
            aim_ints_destroy(in);
            in = NULL;
        }
    }
    if (status_out) *status_out = rc;
    return in;
}

const char *aim_ints_provider_name(const aim_ints *in)
{
    return in ? in->provider : "";
}

int32_t aim_ints_nao(const aim_ints *in)
{
    return in ? in->nao : 0;
}

int32_t aim_ints_nshells(const aim_ints *in)
{
    return in ? in->nsh : 0;
}

int32_t aim_ints_shell(
    const aim_ints *in, int32_t ish, int32_t *l_out, int32_t *nfunc_out, int32_t *nprim_out, int32_t *ao_out)
{
    if (!in || ish < 0 || ish >= in->nsh) return AIM_ERR_ARG;
    const qints_shell *sh = &in->sh[ish];
    if (l_out) *l_out = sh->l;
    if (nfunc_out) *nfunc_out = sh->nfunc;
    if (nprim_out) *nprim_out = sh->nprim;
    if (ao_out) memcpy(ao_out, sh->ao, (size_t)sh->nfunc * sizeof(int32_t));
    return AIM_OK;
}

int32_t aim_ints_schwarz(const aim_ints *in, double *Q_out)
{
    if (!in || !Q_out) return AIM_ERR_ARG;
    for (int32_t k = 0; k < in->npair; ++k) {
        const qints_pair *pr = &in->pair[k];
        Q_out[(size_t)pr->A * in->nsh + pr->B] = pr->Q;
        Q_out[(size_t)pr->B * in->nsh + pr->A] = pr->Q;
    }
    return AIM_OK;
}

int32_t aim_ints_boys(const aim_ints *in, int32_t m_max, double T, double *F_out)
{
    if (!in || !F_out || m_max < 0 || !(T >= 0.0) || !isfinite(T)) return AIM_ERR_ARG;
    if (in->pstate) return AIM_ERR_UNSUPPORTED;
    if (m_max > in->Ltab) return AIM_ERR_ARG;
    qints_boys(in, m_max, T, F_out);
    return AIM_OK;
}

int32_t aim_ints_eri_shells(
    const aim_ints *in, int32_t a, int32_t b, int32_t c, int32_t d, double *out)
{
    if (!in || !out || a < 0 || b < 0 || c < 0 || d < 0 || a >= in->nsh || b >= in->nsh || c >= in->nsh ||
        d >= in->nsh) {
        return AIM_ERR_ARG;
    }
    const qints_pair *bra = &in->pair[a >= b ? qints_pair_id(a, b) : qints_pair_id(b, a)];
    const qints_pair *ket = &in->pair[c >= d ? qints_pair_id(c, d) : qints_pair_id(d, c)];
    int na = in->sh[a].nfunc, nb = in->sh[b].nfunc, nc = in->sh[c].nfunc, nd = in->sh[d].nfunc;
    qints_work w = {0};
    if (!qints_work_alloc(in, qints_nab_max(in), &w)) {
        qints_work_free(&w);
        return AIM_ERR_NOMEM;
    }
    qints_quartet(in, bra, ket, 0.0, &w, w.out);
    int32_t rc = w.err;
    for (int i = 0; i < na; ++i) {
        for (int j = 0; j < nb; ++j) {
            int ij = (a >= b) ? i * nb + j : j * na + i;
            for (int k = 0; k < nc; ++k) {
                for (int l = 0; l < nd; ++l) {
                    int kl = (c >= d) ? k * nd + l : l * nc + k;
                    out[(((size_t)i * nb + j) * nc + k) * nd + l] = w.out[(size_t)ij * ket->nab + kl];
                }
            }
        }
    }
    qints_work_free(&w);
    return rc;
}

/* -------------------------------------------------------------------------
 * One-electron integrals
 * ------------------------------------------------------------------------- */

/* S, T, V of one shell pair, each [nfunc_a * nfunc_b] and zeroed by the caller */
static int qints_pair_1e(
    const aim_ints *in, const qints_shell *sa, const qints_shell *sb, double *S, double *T, double *V)
{
    qints_pair pr;
    memset(&pr, 0, sizeof(pr));
    if (!qints_pair_build(sa, sb, &pr)) {
        qints_pair_free(&pr);
        return 0;
    }
    int la = sa->l, lb = sb->l, nab = pr.nab, k = 0;
    size_t e1d_doubles = (size_t)(la + 1) * (size_t)(lb + 3) * (size_t)(la + lb + 4);
    double *R = (double *)malloc((size_t)pr.nh * sizeof(double));
    double *E = T ? (double *)malloc(3u * e1d_doubles * sizeof(double)) : NULL;
    double *g = (double *)malloc((size_t)sb->nfunc * sizeof(double));
    if (!R || (T && !E) || !g) {
        free(R); free(E); free(g);
        qints_pair_free(&pr);
        return 0;
    }
    double R2 = 0.0;
    for (int ax = 0; ax < 3; ++ax) R2 += (sa->center[ax] - sb->center[ax]) * (sa->center[ax] - sb->center[ax]);
    for (int a = 0; a < sa->nprim; ++a) {
        for (int b = 0; b < sb->nprim; ++b) {
            double al = sa->alpha[a], be = sb->alpha[b], p = al + be;
            double arg = al * be / p * R2;
            if (arg > QINTS_PAIR_EXP_MAX) continue;
            const double *H = pr.H + (size_t)k * pr.nh * nab;
            const double *P = pr.P + 3 * k;
            ++k;
            double sp = sqrt(AIM_PI / p), sp3 = sp * sp * sp;
            if (S) {
                for (int m = 0; m < nab; ++m) S[m] += sp3 * H[m];
            }
            if (V) {
                for (int c = 0; c < in->natom; ++c) {
                    if (in->Z[c] == 0.0) continue;
                    double X[3] = {P[0] - in->xyz[3 * c], P[1] - in->xyz[3 * c + 1], P[2] - in->xyz[3 * c + 2]};
                    const double zeta = in->zeta ? in->zeta[c] : 0.0;
                    if (zeta > 0.0) {
                        /* A Gaussian nucleus (zeta/pi)^(3/2) exp(-zeta r^2): the potential Z erf(sqrt(zeta) r)/r
                         * replaces Z/r, which turns the point-charge Hermite tensor into the same tensor at the
                         * Boys exponent p zeta/(p + zeta) with the prefactor scaled by sqrt(zeta/(p + zeta)). */
                        qints_hermite_R(in, pr.L, p * zeta / (p + zeta), X,
                                        -in->Z[c] * AIM_TWO_PI / p * sqrt(zeta / (p + zeta)), R);
                    } else {
                        qints_hermite_R(in, pr.L, p, X, -in->Z[c] * AIM_TWO_PI / p, R);
                    }
                    for (int h = 0; h < pr.nh; ++h) {
                        for (int m = 0; m < nab; ++m) V[m] += R[h] * H[(size_t)h * nab + m];
                    }
                }
            }
            if (T) {
                double *Ex = E, *Ey = E + e1d_doubles, *Ez = E + 2u * e1d_doubles;
                for (int ax = 0; ax < 3; ++ax) {
                    qints_e1d(la, lb + 2, p, P[ax] - sa->center[ax], P[ax] - sb->center[ax],
                              ax == 0 ? exp(-arg) : 1.0, E + (size_t)ax * e1d_doubles);
                }
                int nj = lb + 3, nt = la + lb + 4;
                for (int ca = 0; ca < sa->ncart; ++ca) {
                    int ea[3];
                    qints_cart_exps(la, ca, ea);
                    memset(g, 0, (size_t)sb->nfunc * sizeof(double));
                    for (int cb = 0; cb < sb->ncart; ++cb) {
                        int eb[3];
                        qints_cart_exps(lb, cb, eb);
                        const double *line[3] = {Ex + (size_t)ea[0] * nj * nt, Ey + (size_t)ea[1] * nj * nt,
                                                 Ez + (size_t)ea[2] * nj * nt};
                        double s1[3], t1[3];
                        for (int ax = 0; ax < 3; ++ax) {
                            int j = eb[ax];
                            s1[ax] = line[ax][(size_t)j * nt];
                            t1[ax] = be * (double)(2 * j + 1) * s1[ax] -
                                     2.0 * be * be * line[ax][(size_t)(j + 2) * nt] -
                                     ((j >= 2) ? 0.5 * (double)(j * (j - 1)) * line[ax][(size_t)(j - 2) * nt] : 0.0);
                        }
                        double kin = sp3 * (t1[0] * s1[1] * s1[2] + s1[0] * t1[1] * s1[2] + s1[0] * s1[1] * t1[2]);
                        for (int j = 0; j < sb->nfunc; ++j) {
                            g[j] += sb->W[((size_t)b * sb->nfunc + j) * sb->ncart + cb] * kin;
                        }
                    }
                    for (int i = 0; i < sa->nfunc; ++i) {
                        double wa = sa->W[((size_t)a * sa->nfunc + i) * sa->ncart + ca];
                        for (int j = 0; j < sb->nfunc; ++j) T[i * sb->nfunc + j] += wa * g[j];
                    }
                }
            }
        }
    }
    free(R); free(E); free(g);
    qints_pair_free(&pr);
    return 1;
}

/* S, T, V (nullable) of all shell pairs of a handle, internal or provider */
static int32_t qints_int1e(const aim_ints *in, double *S_out, double *T_out, double *Vnuc_out)
{
    size_t nao = (size_t)in->nao, nab = qints_nab_max(in);
    double *blk = (double *)malloc(3 * nab * sizeof(double));
    if (!blk) return AIM_ERR_NOMEM;
    double *out[3] = {S_out, T_out, Vnuc_out};
    int32_t rc = AIM_OK;
    for (int32_t A = 0; A < in->nsh && rc == AIM_OK; ++A) {
        for (int32_t B = 0; B <= A; ++B) {
            const qints_shell *sa = &in->sh[A], *sb = &in->sh[B];
            double *S = S_out ? blk : NULL, *T = T_out ? blk + nab : NULL, *V = Vnuc_out ? blk + 2 * nab : NULL;
            memset(blk, 0, 3 * nab * sizeof(double));
            if (in->pstate) {
                rc = in->prov.pair_1e(in->pstate, A, B, S, T, V);
            } else if (!qints_pair_1e(in, sa, sb, S, T, V)) {
                rc = AIM_ERR_NOMEM;
            }
            if (rc != AIM_OK) break;
            for (int m = 0; m < 3; ++m) {
                if (!out[m]) continue;
                for (int i = 0; i < sa->nfunc; ++i) {
                    for (int j = 0; j < sb->nfunc; ++j) {
                        size_t mu = (size_t)sa->ao[i], nu = (size_t)sb->ao[j];
                        if (A == B && mu < nu) continue;
                        double v = blk[(size_t)m * nab + (size_t)i * sb->nfunc + j];
                        out[m][mu * nao + nu] = v;
                        out[m][nu * nao + mu] = v;
                    }
                }
            }
        }
    }
    free(blk);
    return rc;
}

int32_t aim_ints_int1e(const aim_ints *in, double *S_out, double *T_out, double *Vnuc_out)
{
    return in ? qints_int1e(in, S_out, T_out, Vnuc_out) : AIM_ERR_ARG;
}

int32_t aim_md_int1e(
    const aim_wfn *wfn,
    double *S_out,
    double *T_out,
    double *Vnuc_out)
{
    if (!wfn) return AIM_ERR_ARG;
    aim_ints *in = qints_create_shells(wfn);
    if (!in) return AIM_ERR_ARG;
    int32_t rc = qints_build_tables(in, 2 * in->lmax, 0) ? qints_int1e(in, S_out, T_out, Vnuc_out) : AIM_ERR_NOMEM;
    aim_ints_destroy(in);
    return rc;
}

/* -------------------------------------------------------------------------
 * Dense electron repulsion integrals
 * ------------------------------------------------------------------------- */

typedef struct qints_tally {
    aim_ints_stats st;
    int32_t          fail;      /* AIM_OK or the first error */
    int64_t          n_images;  /* quartets that a representative of the group's orbit stands for */
    int64_t          n_computed;/* evaluated quartets: the ones that were digested, from the engine or from the store */
    int64_t          n_equivalent; /* the sum of their orbit sizes: what the build in C1 evaluates */
    int64_t          n_replayed;/* of the digested quartets, the ones that came from the store */
    int64_t          n_evaluated;/* quartets that the engine evaluated (digested or not: a filling build keeps the blocks that it screens) */
} qints_tally;

static void qints_tally_sum(const qints_tally *t, int32_t n, aim_ints_stats *out)
{
    memset(out, 0, sizeof(*out));
    for (int32_t i = 0; i < n; ++i) {
        out->n_quartets += t[i].st.n_quartets;
        out->n_screened += t[i].st.n_screened;
        out->n_prim_screened += t[i].st.n_prim_screened;
        out->screened_bound = fmax(out->screened_bound, t[i].st.screened_bound);
    }
}

typedef struct qints_dense_job {
    const aim_ints *in;
    double           *eri;
    double            tau;
    int32_t           nbin;
    qints_tally      *tally;    /* [nbin] */
} qints_dense_job;

/* Writes the symmetry orbit of every unique AO quartet of a canonical shell quartet exactly once */
static void qints_scatter_dense(const aim_ints *in, const qints_pair *bra, const qints_pair *ket,
                                const double *blk, double *eri)
{
    const qints_shell *sa = &in->sh[bra->A], *sb = &in->sh[bra->B];
    const qints_shell *sc = &in->sh[ket->A], *sd = &in->sh[ket->B];
    size_t n = (size_t)in->nao;
    for (int ij = 0; ij < bra->nab; ++ij) {
        int i = ij / sb->nfunc, j = ij % sb->nfunc;
        if (bra->A == bra->B && i < j) continue;
        for (int kl = 0; kl < ket->nab; ++kl) {
            int k = kl / sd->nfunc, l = kl % sd->nfunc;
            if (ket->A == ket->B && k < l) continue;
            if (bra == ket && ij < kl) continue;
            size_t m = (size_t)sa->ao[i], q = (size_t)sb->ao[j], r = (size_t)sc->ao[k], s = (size_t)sd->ao[l];
            double v = blk ? blk[(size_t)ij * ket->nab + kl] : 0.0;
            eri[((m * n + q) * n + r) * n + s] = v;
            eri[((q * n + m) * n + r) * n + s] = v;
            eri[((m * n + q) * n + s) * n + r] = v;
            eri[((q * n + m) * n + s) * n + r] = v;
            eri[((r * n + s) * n + m) * n + q] = v;
            eri[((s * n + r) * n + m) * n + q] = v;
            eri[((r * n + s) * n + q) * n + m] = v;
            eri[((s * n + r) * n + q) * n + m] = v;
        }
    }
}

/* every quartet has one owner, so any distribution of bins over threads gives identical results */
static void qints_dense_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_dense_job *jb = (qints_dense_job *)arg;
    const aim_ints *in = jb->in;
    for (aim_int bin = begin; bin < end; ++bin) {
        qints_tally *t = &jb->tally[bin];
        qints_work w = {0};
        if (!qints_work_alloc(in, qints_nab_max(in), &w)) {
            t->fail = AIM_ERR_NOMEM;
            qints_work_free(&w);
            continue;
        }
        int64_t count = 0;
        for (int32_t pb = 0; pb < in->npair; ++pb) {
            for (int32_t pk = 0; pk <= pb; ++pk, ++count) {
                if (count % jb->nbin != bin) continue;
                const qints_pair *bra = &in->pair[pb], *ket = &in->pair[pk];
                ++t->st.n_quartets;
                double bound = bra->Q * ket->Q;
                if (jb->tau > 0.0 && bound < jb->tau) {
                    ++t->st.n_screened;
                    t->st.screened_bound = fmax(t->st.screened_bound, bound);
                    qints_scatter_dense(in, bra, ket, NULL, jb->eri);
                    continue;
                }
                qints_quartet(in, bra, ket, jb->tau, &w, w.out);
                qints_scatter_dense(in, bra, ket, w.out, jb->eri);
            }
        }
        t->st.n_prim_screened = w.n_prim_skipped;
        t->fail = w.err;
        qints_work_free(&w);
    }
}

int32_t aim_ints_eri_dense(
    aim_ctx *ctx, const aim_ints *in, double tau, double *eri_out, aim_ints_stats *stats_out)
{
    if (!in || !eri_out || !(tau >= 0.0)) return AIM_ERR_ARG;
    if (ctx && aim_ctx_param_is_set_key(ctx, "ints.max_angular_momentum")) {
        int32_t max_l = (int32_t)aim_ctx_param_i64_or(ctx, "ints.max_angular_momentum", AIM_MAX_ANGULAR_MOMENTUM);
        if (in->lmax > max_l) return AIM_ERR_UNSUPPORTED;
    }
    if (ctx && aim_ctx_param_is_set_key(ctx, "ints.eri_threshold") && tau > 0.0) {
        tau = aim_ctx_param_f64_or(ctx, "ints.eri_threshold", tau);
    }
    int32_t nbin = (ctx && ctx->n_threads > 1) ? ctx->n_threads : 1;
    qints_tally *tally = (qints_tally *)calloc((size_t)nbin, sizeof(qints_tally));
    if (!tally) return AIM_ERR_NOMEM;
    qints_dense_job jb = {in, eri_out, tau, nbin, tally};
    aim_parallel_for(ctx, (aim_int)nbin, qints_dense_worker, &jb);
    int32_t rc = AIM_OK;
    for (int32_t i = 0; i < nbin; ++i) {
        if (tally[i].fail != AIM_OK) rc = tally[i].fail;
    }
    if (stats_out) {
        qints_tally_sum(tally, nbin, stats_out);
        memcpy(stats_out->provider, in->provider, sizeof(stats_out->provider));
    }
    free(tally);
    return rc;
}

int32_t aim_md_int2e_full(aim_ctx *ctx, const aim_wfn *wfn, double *eri_out)
{
    if (!wfn || !eri_out) return AIM_ERR_ARG;
    aim_ints *in = aim_ints_create(wfn);
    if (!in) return AIM_ERR_ARG;
    int32_t rc = aim_ints_eri_dense(ctx, in, 0.0, eri_out, NULL);
    aim_ints_destroy(in);
    return rc;
}

/* -------------------------------------------------------------------------
 * Direct Coulomb and exchange builds
 * ------------------------------------------------------------------------- */

/* The slots of the threads sit side by side in one array and their counters change with every quartet: the padding keeps the
 * fields that a thread writes off the cache lines of the neighbours' (a line is 64 bytes on x86 and 128 on Apple silicon) */
#define QINTS_CACHE_PAD 128

typedef struct qints_jk_slot {
    char        pad_head[QINTS_CACHE_PAD];
    qints_work  w;
    double     *J, *K;
    qints_tally t;
    double     *cursor;   /* the block of the next quartet of the batch in the store (NULL: no store) */
    char        pad_tail[QINTS_CACHE_PAD];
} qints_jk_slot;

enum { QINTS_PLAN_DIRECT = 0, QINTS_PLAN_FILL = 1, QINTS_PLAN_REPLAY = 2 };

typedef struct qints_jk_job {
    const aim_ints *in;
    int32_t           n_dm, want_j, want_k, batch0;
    int32_t           symmetric;
    int32_t           plan;    /* QINTS_PLAN_*: where the blocks of the quartets come from (tau = 0 builds only) */
    int32_t           response; /* a response build: its blocks are exact (no primitive screening) in every plan */
    const double     *D;       /* [n_dm * nao * nao] */
    const double     *Ds;      /* [nsh * nsh] largest |D| of a shell block, both triangles, all densities */
    double            tau;
    qints_jk_slot    *slot;
    const aim_ints_sym_view *sv; /* the group in use (point-group reduction of the quartets), or NULL: C1 */
    const qints_store *store;    /* the store being filled (plan FILL) or read (plan REPLAY) */
    const struct qints_reps *reps; /* with a group and a store: the representatives of the orbits, found once (nullable) */
} qints_jk_job;

/* The representatives of the quartet orbits of a group, found once. With the blocks in the store a group-reduced build is
 * mostly the orbit test of the quartets that are images: this is the list of the others, batch by batch and in the order
 * that the walk of a batch meets them, so that a build that reads the list adds the same terms in the same order. The key
 * is the table of the permutations of the shells of the active operations; a handle keeps the list of the last group. */
struct qints_reps {
    int32_t   n_act, nsh;
    int32_t  *sperm;                          /* [n_act * nsh]: the key */
    int32_t  *pb, *pk, *orbit;                /* [n]: the representatives */
    uint64_t *off;                            /* [n]: and their blocks in the store (doubles from its start) */
    int64_t   start[QINTS_NBATCH + 1];        /* the representatives of batch b are start[b] .. start[b + 1] - 1 */
    int64_t   n_visited[QINTS_NBATCH];        /* the canonical quartets of batch b */
};

/* The same for four different shells: no integral is its own image, no two of the blocks that it updates overlap (the
 * blocks (A,B), (C,D) and the K blocks (A,C), (B,C), (A,D), (B,D) with their transposes are eight different sets of
 * elements), so the elements that do not change with the inner AO index can be summed in registers: each of them then
 * receives the same additions in the same order, only without the trip to memory between them. The quartets of a shell
 * with itself (a diagonal pair, a shell on both sides) keep the loops of qints_digest. */
static void qints_digest_distinct(const qints_jk_job *jb, const qints_pair *bra, const qints_pair *ket, const double *blk,
                                  qints_jk_slot *sl, double wq)
{
    const aim_ints *in = jb->in;
    const qints_shell *sa = &in->sh[bra->A], *sb = &in->sh[bra->B];
    const qints_shell *sc = &in->sh[ket->A], *sd = &in->sh[ket->B];
    const size_t n = (size_t)in->nao;
    const int na = sa->nfunc, nb = sb->nfunc, nc = sc->nfunc, nd = sd->nfunc;
    const size_t ncd = (size_t)ket->nab;
    const int32_t *aoa = sa->ao, *aob = sb->ao, *aoc = sc->ao, *aod = sd->ao;
    const int scaled = (wq != 1.0);
    const int want_j = jb->want_j, want_k = jb->want_k, symmetric = jb->symmetric;
    for (int32_t d = 0; d < jb->n_dm; ++d) {
        const double *D = jb->D + (size_t)d * n * n;
        double *J = want_j ? sl->J + (size_t)d * n * n : NULL;
        double *K = want_k ? sl->K + (size_t)d * n * n : NULL;
        for (int i = 0; i < na; ++i) {
            const size_t m = (size_t)aoa[i];
            for (int j = 0; j < nb; ++j) {
                const size_t q = (size_t)aob[j];
                const double *row = blk + (size_t)(i * nb + j) * ncd;
                const double d_mq = D[m * n + q], d_qm = D[q * n + m];
                double a_mq = want_j ? J[m * n + q] : 0.0, a_qm = (want_j && !symmetric) ? J[q * n + m] : 0.0;
                for (int k = 0; k < nc; ++k) {
                    const size_t r = (size_t)aoc[k];
                    const double d_qr = D[q * n + r], d_mr = D[m * n + r], d_rq = D[r * n + q], d_rm = D[r * n + m];
                    double k_mr = want_k ? K[m * n + r] : 0.0, k_qr = want_k ? K[q * n + r] : 0.0;
                    double k_rm = (want_k && !symmetric) ? K[r * n + m] : 0.0, k_rq = (want_k && !symmetric) ? K[r * n + q] : 0.0;
                    const double *rkl = row + (size_t)k * (size_t)nd;
                    for (int l = 0; l < nd; ++l) {
                        const size_t s = (size_t)aod[l];
                        double v = rkl[l];
                        if (scaled) v *= wq;
                        if (symmetric) {
                            if (want_j) {
                                a_mq += 2.0 * v * D[r * n + s];
                                J[r * n + s] += 2.0 * v * d_mq;
                            }
                            if (want_k) {
                                k_mr += v * D[q * n + s];
                                k_qr += v * D[m * n + s];
                                K[m * n + s] += v * d_qr;
                                K[q * n + s] += v * d_mr;
                            }
                            continue;
                        }
                        if (want_j) {
                            const double jab = v * (D[r * n + s] + D[s * n + r]), jcd = v * (d_mq + d_qm);
                            a_mq += jab;
                            a_qm += jab;
                            J[r * n + s] += jcd;
                            J[s * n + r] += jcd;
                        }
                        if (want_k) {
                            k_mr += v * D[q * n + s];
                            k_qr += v * D[m * n + s];
                            K[m * n + s] += v * d_qr;
                            K[q * n + s] += v * d_mr;
                            k_rm += v * D[s * n + q];
                            K[s * n + m] += v * d_rq;
                            k_rq += v * D[s * n + m];
                            K[s * n + q] += v * d_rm;
                        }
                    }
                    if (want_k) {
                        K[m * n + r] = k_mr;
                        K[q * n + r] = k_qr;
                        if (!symmetric) {
                            K[r * n + m] = k_rm;
                            K[r * n + q] = k_rq;
                        }
                    }
                }
                if (want_j) {
                    J[m * n + q] = a_mq;
                    if (!symmetric) J[q * n + m] = a_qm;
                }
            }
        }
    }
}

/* The contribution of one canonical shell quartet, blk[nab * ncd] in [ij * ncd + kl] order, to J and K (or to their
 * upper halves, for a symmetric density, which the caller completes). The AO quartets are walked in the order of ij, kl
 * and the updates of each integral are applied in the same order whatever the block, so that the sum that each element
 * of J and K receives is the same sequence of additions for every thread count, for the engine and for the store alike.
 * The loops carry the shell structure (the AO table of each shell, the diagonal pairs i >= j and k >= l, the
 * bra = ket half) and no division. */
static void qints_digest(const qints_jk_job *jb, const qints_pair *bra, const qints_pair *ket, const double *blk,
                         qints_jk_slot *sl, double wq)
{
    if (bra->A != bra->B && ket->A != ket->B && bra->A != ket->A && bra->A != ket->B && bra->B != ket->A &&
        bra->B != ket->B) {
        qints_digest_distinct(jb, bra, ket, blk, sl, wq);
        return;
    }
    const aim_ints *in = jb->in;
    const qints_shell *sa = &in->sh[bra->A], *sb = &in->sh[bra->B];
    const qints_shell *sc = &in->sh[ket->A], *sd = &in->sh[ket->B];
    const size_t n = (size_t)in->nao;
    const int na = sa->nfunc, nb = sb->nfunc, nc = sc->nfunc, nd = sd->nfunc;
    const size_t ncd = (size_t)ket->nab;
    const int32_t *aoa = sa->ao, *aob = sb->ao, *aoc = sc->ao, *aod = sd->ao;
    const int ab_same = (bra->A == bra->B), cd_same = (ket->A == ket->B), same_pair = (bra == ket);
    const int scaled = (wq != 1.0);
    const int want_j = jb->want_j, want_k = jb->want_k, symmetric = jb->symmetric;
    for (int32_t d = 0; d < jb->n_dm; ++d) {
        const double *D = jb->D + (size_t)d * n * n;
        double *J = want_j ? sl->J + (size_t)d * n * n : NULL;
        double *K = want_k ? sl->K + (size_t)d * n * n : NULL;
        for (int i = 0; i < na; ++i) {
            const size_t m = (size_t)aoa[i];
            const int jn = ab_same ? i + 1 : nb;
            for (int j = 0; j < jn; ++j) {
                const size_t q = (size_t)aob[j];
                const int ij = i * nb + j;
                const double *row = blk + (size_t)ij * ncd;
                const double d_mq = D[m * n + q], d_qm = D[q * n + m];
                for (int k = 0; k < nc; ++k) {
                    const size_t r = (size_t)aoc[k];
                    int ln = cd_same ? k + 1 : nd;
                    if (same_pair) {
                        /* kl <= ij: the AO quartets of the other half are the images of these */
                        const int room = ij - k * nd;
                        if (room < 0) break;
                        if (room + 1 < ln) ln = room + 1;
                    }
                    const double d_qr = D[q * n + r], d_mr = D[m * n + r], d_rq = D[r * n + q], d_rm = D[r * n + m];
                    for (int l = 0; l < ln; ++l) {
                        const size_t s = (size_t)aod[l];
                        double v = row[k * nd + l];
                        if (scaled) v *= wq;
                        if (m == q) v *= 0.5;
                        if (r == s) v *= 0.5;
                        if (same_pair && ij == k * nd + l) v *= 0.5;
                        if (symmetric) {
                            /* half of the images; the caller adds the transpose */
                            if (want_j) {
                                J[m * n + q] += 2.0 * v * D[r * n + s];
                                J[r * n + s] += 2.0 * v * d_mq;
                            }
                            if (want_k) {
                                K[m * n + r] += v * D[q * n + s];
                                K[q * n + r] += v * D[m * n + s];
                                K[m * n + s] += v * d_qr;
                                K[q * n + s] += v * d_mr;
                            }
                            continue;
                        }
                        if (want_j) {
                            const double jab = v * (D[r * n + s] + D[s * n + r]), jcd = v * (d_mq + d_qm);
                            J[m * n + q] += jab;
                            J[q * n + m] += jab;
                            J[r * n + s] += jcd;
                            J[s * n + r] += jcd;
                        }
                        if (want_k) {
                            K[m * n + r] += v * D[q * n + s];
                            K[q * n + r] += v * D[m * n + s];
                            K[m * n + s] += v * d_qr;
                            K[q * n + s] += v * d_mr;
                            K[r * n + m] += v * D[s * n + q];
                            K[s * n + m] += v * d_rq;
                            K[r * n + q] += v * D[s * n + m];
                            K[s * n + q] += v * d_rm;
                        }
                    }
                }
            }
        }
    }
}

/* The larger of two finite numbers, without the call that fmax makes in this loop */
static inline double qints_dmax(double a, double b) { return a > b ? a : b; }

/* One canonical quartet per orbit of the group: a quartet stands for its images when no operation takes it to a canonical
 * quartet that comes before it, and then for as many as the orbit holds. 0: this quartet is the image of an earlier one. */
static int qints_orbit_rep(const aim_ints_sym_view *sv, const qints_pair *bra, const qints_pair *ket, int32_t pb,
                           int32_t pk, int32_t *orbit_out)
{
    int32_t stab = 1;
    for (int32_t op = 1; op < sv->n_act; ++op) {
        const int32_t *sp = sv->sperm + (size_t)op * (size_t)sv->nsh;
        int32_t a = sp[bra->A], b = sp[bra->B], c = sp[ket->A], e = sp[ket->B];
        int32_t p1 = a >= b ? qints_pair_id(a, b) : qints_pair_id(b, a);
        int32_t p2 = c >= e ? qints_pair_id(c, e) : qints_pair_id(e, c);
        if (p1 < p2) { const int32_t t = p1; p1 = p2; p2 = t; }
        if (p1 < pb || (p1 == pb && p2 < pk)) return 0;
        if (p1 == pb && p2 == pk) ++stab;
    }
    *orbit_out = sv->n_act / stab;
    return 1;
}

/* A representative (orbit = its orbit size, 1 without a group): screening, then the integrals and their digestion; stored
 * is its block in the store (plans FILL and REPLAY) */
static void qints_jk_body(const qints_jk_job *jb, qints_jk_slot *sl, int32_t pb, int32_t pk, int32_t orbit,
                          double *stored)
{
    const aim_ints *in = jb->in;
    const size_t ns = (size_t)in->nsh;
    const qints_pair *bra = &in->pair[pb], *ket = &in->pair[pk];
    const double wq = jb->sv ? (double)orbit : 1.0;
    double tau = 0.0, bound = 0.0;
    int skip = 0;
    if (jb->tau > 0.0) {
        size_t A = (size_t)bra->A, B = (size_t)bra->B, C = (size_t)ket->A, E = (size_t)ket->B;
        double dm = 0.0;
        if (jb->want_j) dm = qints_dmax(jb->Ds[A * ns + B], jb->Ds[C * ns + E]);
        if (jb->want_k) {
            dm = qints_dmax(dm, qints_dmax(qints_dmax(jb->Ds[A * ns + C], jb->Ds[A * ns + E]),
                                           qints_dmax(jb->Ds[B * ns + C], jb->Ds[B * ns + E])));
        }
        bound = bra->Q * ket->Q * dm;
        skip = (bound < jb->tau);
        tau = skip ? 0.0 : jb->tau / dm;
    }
    if (skip && jb->plan != QINTS_PLAN_FILL) {
        ++sl->t.st.n_screened;
        sl->t.st.screened_bound = qints_dmax(sl->t.st.screened_bound, bound);
        return;
    }
    if (jb->plan == QINTS_PLAN_REPLAY) {
        ++sl->t.n_replayed;
        ++sl->t.n_computed;
        sl->t.n_equivalent += orbit;
        qints_digest(jb, bra, ket, stored, sl, wq);
    } else if (jb->plan == QINTS_PLAN_FILL) {
        /* the engine writes the block where it is kept, and the digestion reads it from there; the blocks of every
         * quartet are kept, so that a quartet that this density screens is still evaluated */
        double *blk = stored;
        qints_quartet(in, bra, ket, 0.0, &sl->w, blk);
        ++sl->t.n_evaluated;
        if (skip) {
            ++sl->t.st.n_screened;
            sl->t.st.screened_bound = qints_dmax(sl->t.st.screened_bound, bound);
            return;
        }
        ++sl->t.n_computed;
        sl->t.n_equivalent += orbit;
        qints_digest(jb, bra, ket, blk, sl, wq);
    } else {
        ++sl->t.n_computed;
        sl->t.n_equivalent += orbit;
        /* a response build takes the exact block whether it evaluates or reads the store, so that its bits do not depend on
         * the store (its budget, the build that fills it): the screening is that of the quartets */
        qints_quartet(in, bra, ket, jb->response ? 0.0 : tau, &sl->w, sl->w.out);
        ++sl->t.n_evaluated;
        qints_digest(jb, bra, ket, sl->w.out, sl, wq);
    }
}

/* One canonical shell quartet of the direct build: with a group the orbit test (most quartets are the image of another
 * and go no further), then the body. */
static void qints_jk_quartet(const qints_jk_job *jb, qints_jk_slot *sl, int32_t pb, int32_t pk)
{
    const aim_ints *in = jb->in;
    ++sl->t.st.n_quartets;
    double *stored = sl->cursor;
    if (stored) sl->cursor += (size_t)in->pair[pb].nab * (size_t)in->pair[pk].nab;
    int32_t orbit = 1;
    if (jb->sv && !qints_orbit_rep(jb->sv, &in->pair[pb], &in->pair[pk], pb, pk, &orbit)) {
        ++sl->t.n_images;
        return;
    }
    qints_jk_body(jb, sl, pb, pk, orbit, stored);
}

/* The quartets are numbered count = pb (pb + 1) / 2 + pk (pk <= pb) and dealt to the batches by count modulo
 * QINTS_NBATCH; a batch walks its own numbers, in increasing order, and not all of them. */
static void qints_jk_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_jk_job *jb = (qints_jk_job *)arg;
    const aim_ints *in = jb->in;
    for (aim_int is = begin; is < end; ++is) {
        qints_jk_slot *sl = &jb->slot[is];
        if (jb->reps) {
            /* the quartets of this batch that are representatives, in the order of the walk below */
            const int32_t batch = jb->batch0 + (int32_t)is;
            const struct qints_reps *rp = jb->reps;
            sl->t.st.n_quartets += rp->n_visited[batch];
            sl->t.n_images += rp->n_visited[batch] - (rp->start[batch + 1] - rp->start[batch]);
            for (int64_t r = rp->start[batch]; r < rp->start[batch + 1]; ++r) {
                qints_jk_body(jb, sl, rp->pb[r], rp->pk[r], rp->orbit[r], jb->store->data + rp->off[r]);
            }
            continue;
        }
        sl->cursor = (jb->plan == QINTS_PLAN_DIRECT) ? NULL : jb->store->data + jb->store->base[jb->batch0 + is];
        int64_t pb = 0, pk = jb->batch0 + is;
        while (pk > pb) { pk -= pb + 1; ++pb; }
        while (pb < (int64_t)in->npair) {
            qints_jk_quartet(jb, sl, (int32_t)pb, (int32_t)pk);
            pk += QINTS_NBATCH;
            while (pk > pb) { pk -= pb + 1; ++pb; }
        }
    }
}

/* M <- M + M^T for each of n_dm square matrices */
static void qints_add_transpose(double *M, int32_t n_dm, size_t n)
{
    for (int32_t d = 0; d < n_dm; ++d) {
        double *A = M + (size_t)d * n * n;
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j <= i; ++j) {
                double v = A[i * n + j] + A[j * n + i];
                A[i * n + j] = v;
                A[j * n + i] = v;
            }
        }
    }
}

static void qints_lock(qints_flag *f)
{
    while (!qints_flag_cas(f, 0, 1)) { /* the sections are a few additions long */ }
}

static void qints_unlock(qints_flag *f)
{
    qints_flag_store(f, 0);
}

static void qints_reps_free(struct qints_reps *rp)
{
    if (!rp) return;
    free(rp->sperm); free(rp->pb); free(rp->pk); free(rp->orbit); free(rp->off);
    free(rp);
}

static int qints_reps_match(const struct qints_reps *rp, const aim_ints_sym_view *sv)
{
    return rp->n_act == sv->n_act && rp->nsh == sv->nsh &&
           memcmp(rp->sperm, sv->sperm, (size_t)sv->n_act * (size_t)sv->nsh * sizeof(int32_t)) == 0;
}

/* One walk over the canonical quartets in the order of the batches (the order of qints_jk_worker). NULL when the
 * memory is not there or the list would be too large to keep (limit: bytes). */
static struct qints_reps *qints_reps_build(const aim_ints *in, const aim_ints_sym_view *sv, const qints_store *st,
                                           uint64_t limit)
{
    struct qints_reps *rp = (struct qints_reps *)calloc(1, sizeof(*rp));
    if (!rp) return NULL;
    const size_t key = (size_t)sv->n_act * (size_t)sv->nsh;
    rp->sperm = (int32_t *)malloc(key * sizeof(int32_t));
    if (!rp->sperm) { qints_reps_free(rp); return NULL; }
    memcpy(rp->sperm, sv->sperm, key * sizeof(int32_t));
    rp->n_act = sv->n_act;
    rp->nsh = sv->nsh;
    size_t cap = 1024, n = 0;
    rp->pb = (int32_t *)malloc(cap * sizeof(int32_t));
    rp->pk = (int32_t *)malloc(cap * sizeof(int32_t));
    rp->orbit = (int32_t *)malloc(cap * sizeof(int32_t));
    rp->off = (uint64_t *)malloc(cap * sizeof(uint64_t));
    if (!rp->pb || !rp->pk || !rp->orbit || !rp->off) { qints_reps_free(rp); return NULL; }
    for (int32_t b = 0; b < QINTS_NBATCH; ++b) {
        rp->start[b] = (int64_t)n;
        int64_t pb = 0, pk = b, visited = 0;
        uint64_t off = st->base[b];
        while (pk > pb) { pk -= pb + 1; ++pb; }
        while (pb < (int64_t)in->npair) {
            int32_t orbit = 1;
            ++visited;
            if (qints_orbit_rep(sv, &in->pair[pb], &in->pair[pk], (int32_t)pb, (int32_t)pk, &orbit)) {
                if (n == cap) {
                    cap *= 2;
                    int32_t *a = (int32_t *)realloc(rp->pb, cap * sizeof(int32_t)); if (a) rp->pb = a;
                    int32_t *c = (int32_t *)realloc(rp->pk, cap * sizeof(int32_t)); if (c) rp->pk = c;
                    int32_t *d = (int32_t *)realloc(rp->orbit, cap * sizeof(int32_t)); if (d) rp->orbit = d;
                    uint64_t *e = (uint64_t *)realloc(rp->off, cap * sizeof(uint64_t)); if (e) rp->off = e;
                    if (!a || !c || !d || !e || (uint64_t)cap * 20u > limit) { qints_reps_free(rp); return NULL; }
                }
                rp->pb[n] = (int32_t)pb;
                rp->pk[n] = (int32_t)pk;
                rp->orbit[n] = orbit;
                rp->off[n] = off;
                ++n;
            }
            off += (uint64_t)in->pair[pb].nab * (uint64_t)in->pair[pk].nab;
            pk += QINTS_NBATCH;
            while (pk > pb) { pk -= pb + 1; ++pb; }
        }
        rp->n_visited[b] = visited;
    }
    rp->start[QINTS_NBATCH] = (int64_t)n;
    return rp;
}

/* The list for this group, from the handle or made now. *shared: kept by the handle (release it with
 * qints_reps_release), else it belongs to the caller. NULL: no list (the build walks all the quartets). */
static const struct qints_reps *qints_reps_acquire(const aim_ints *in, const aim_ints_sym_view *sv, int *shared)
{
    qints_store *st = in->store;
    *shared = 0;
    if (!st || sv->n_act < 2) return NULL;
    qints_lock(&st->lock);
    if (st->reps && qints_reps_match(st->reps, sv)) {
        const struct qints_reps *hit = st->reps;
        ++st->reps_refs;
        qints_unlock(&st->lock);
        *shared = 1;
        return hit;
    }
    const uint64_t limit = st->limit / 4u;
    qints_unlock(&st->lock);
    struct qints_reps *rp = qints_reps_build(in, sv, st, limit);
    if (!rp) return NULL;
    qints_lock(&st->lock);
    if (st->reps_refs == 0) {
        qints_reps_free(st->reps);
        st->reps = rp;
        ++st->reps_refs;
        *shared = 1;
    }
    qints_unlock(&st->lock);
    return rp;
}

static void qints_reps_release(const aim_ints *in, const struct qints_reps *rp, int shared)
{
    if (!rp) return;
    if (shared) {
        qints_lock(&in->store->lock);
        --in->store->reps_refs;
        qints_unlock(&in->store->lock);
    } else {
        qints_reps_free((struct qints_reps *)rp);
    }
}

/* Offsets of the blocks and memory for them, within the budget: 1 when the store can be filled, 0 when it would not
 * fit (or the memory is not there) and the handle stays direct. Called with the lock held. */
static int qints_store_reserve(const aim_ints *in, qints_store *st)
{
    const uint64_t cap = st->limit / (uint64_t)sizeof(double);
    uint64_t base[QINTS_NBATCH + 1];
    base[0] = 0;
    /* the segment of each batch: the sizes of the blocks that its walk meets, in the order of the walk */
    for (int32_t b = 0; b < QINTS_NBATCH; ++b) {
        uint64_t total = 0;
        int64_t pb = 0, pk = b;
        while (pk > pb) { pk -= pb + 1; ++pb; }
        while (pb < (int64_t)in->npair) {
            const uint64_t nab = (uint64_t)in->pair[pb].nab, ncd = (uint64_t)in->pair[pk].nab;
            if (nab == 0 || ncd == 0) return 0;
            total += nab * ncd;
            if (total > cap || base[b] > cap - total) return 0;
            pk += QINTS_NBATCH;
            while (pk > pb) { pk -= pb + 1; ++pb; }
        }
        base[b + 1] = base[b] + total;
    }
    const uint64_t all = base[QINTS_NBATCH];
    if (all == 0 || all > SIZE_MAX / sizeof(double)) return 0;
    double *data = (double *)malloc((size_t)all * sizeof(double));
    if (!data) return 0;
    st->data = data;
    memcpy(st->base, base, sizeof(base));
    st->bytes = all * (uint64_t)sizeof(double);
    return 1;
}

/* Where the blocks of a build with tau = 0 come from. A handle that has only seen one such build stays direct (a
 * single build gains nothing from a store); the first C1 build after that evaluates every quartet anyway, so it fills the
 * store as it goes, and every later build digests the blocks. A group-reduced build evaluates part of the quartets and
 * cannot fill it, but reads it. A build that finds the store being filled by another thread is direct. */
static int32_t qints_store_plan(const aim_ints *in, int reduced)
{
    qints_store *st = in->store;
    if (!st || st->limit == 0) return QINTS_PLAN_DIRECT;
    int32_t plan = QINTS_PLAN_DIRECT;
    qints_lock(&st->lock);
    ++st->n_builds;
    const int state = qints_flag_load(&st->state);
    if (state == QINTS_STORE_READY) {
        plan = QINTS_PLAN_REPLAY;
    } else if (state == QINTS_STORE_EMPTY && !reduced && st->n_builds >= 2) {
        if (qints_store_reserve(in, st)) {
            qints_flag_store(&st->state, QINTS_STORE_FILLING);
            plan = QINTS_PLAN_FILL;
        } else {
            qints_flag_store(&st->state, QINTS_STORE_OFF);
        }
    }
    qints_unlock(&st->lock);
    return plan;
}

/* The end of a fill: publish the blocks, or give the memory back (an error of the provider leaves them incomplete) */
static void qints_store_resolve(qints_store *st, int ok)
{
    qints_lock(&st->lock);
    if (ok) {
        ++st->n_fills;
    } else {
        free(st->data);
        st->data = NULL;
        st->bytes = 0;
    }
    qints_unlock(&st->lock);
    qints_flag_store(&st->state, ok ? QINTS_STORE_READY : QINTS_STORE_OFF);
}

static void qints_store_count(qints_store *st, int64_t evaluated, int64_t replayed)
{
    qints_lock(&st->lock);
    st->n_evaluated += evaluated;
    st->n_replayed += replayed;
    qints_unlock(&st->lock);
}

/* The direct build; sv (nullable) is the group in use: only the representatives of the orbits of its operations on the
 * shell quartets are evaluated, each with the weight of its orbit, and the caller projects the result (aim_ints_jk_sym).
 * counts_out (nullable) receives what the build did. */
static int32_t qints_jk_run(
    aim_ctx *ctx,
    const aim_ints *in,
    const aim_ints_sym_view *sv,
    int32_t n_dm,
    const double *D,
    double tau,
    double *J_out,
    double *K_out,
    aim_ints_stats *stats_out,
    aim_ints_sym_counts *counts_out,
    int32_t response)
{
    if (!in || n_dm < 1 || !D || !(tau >= 0.0) || (!J_out && !K_out)) return AIM_ERR_ARG;
    if (sv && (sv->nsh != in->nsh || sv->n_act < 1 || !sv->sperm)) return AIM_ERR_ARG;
    if (ctx && aim_ctx_param_is_set_key(ctx, "ints.max_angular_momentum")) {
        int32_t max_l = (int32_t)aim_ctx_param_i64_or(ctx, "ints.max_angular_momentum", AIM_MAX_ANGULAR_MOMENTUM);
        if (in->lmax > max_l) return AIM_ERR_UNSUPPORTED;
    }
    if (!response && ctx && aim_ctx_param_is_set_key(ctx, "ints.eri_threshold") && tau > 0.0) {
        tau = aim_ctx_param_f64_or(ctx, "ints.eri_threshold", tau);
    }
    size_t n = (size_t)in->nao, ns = (size_t)in->nsh, len = (size_t)n_dm * n * n;
    for (size_t i = 0; i < len; ++i) {
        if (!isfinite(D[i])) return AIM_ERR_ARG;
    }
    /* exactly symmetric densities need half of the updates */
    int32_t symmetric = 1;
    for (int32_t d = 0; d < n_dm && symmetric; ++d) {
        const double *Dd = D + (size_t)d * n * n;
        for (size_t i = 0; i < n && symmetric; ++i) {
            for (size_t j = 0; j < i; ++j) {
                if (Dd[i * n + j] != Dd[j * n + i]) {
                    symmetric = 0;
                    break;
                }
            }
        }
    }
    int32_t nslot = (ctx && ctx->n_threads > 1) ? ctx->n_threads : 1;
    if (nslot > QINTS_NBATCH) nslot = QINTS_NBATCH;
    double *Ds = (double *)calloc(ns * ns, sizeof(double));
    qints_jk_slot *slot = (qints_jk_slot *)calloc((size_t)nslot, sizeof(qints_jk_slot));
    qints_tally *tally = (qints_tally *)calloc(QINTS_NBATCH, sizeof(qints_tally));
    int32_t rc = (Ds && slot && tally) ? AIM_OK : AIM_ERR_NOMEM;
    for (int32_t s = 0; s < nslot && rc == AIM_OK; ++s) {
        if (!qints_work_alloc(in, qints_nab_max(in), &slot[s].w)) rc = AIM_ERR_NOMEM;
        if (J_out && !(slot[s].J = (double *)malloc(len * sizeof(double)))) rc = AIM_ERR_NOMEM;
        if (K_out && !(slot[s].K = (double *)malloc(len * sizeof(double)))) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK) {
        for (size_t A = 0; A < ns; ++A) {
            for (size_t B = 0; B < ns; ++B) {
                const qints_shell *sa = &in->sh[A], *sb = &in->sh[B];
                double m = 0.0;
                for (int32_t d = 0; d < n_dm; ++d) {
                    const double *Dd = D + (size_t)d * n * n;
                    for (int i = 0; i < sa->nfunc; ++i) {
                        for (int j = 0; j < sb->nfunc; ++j) {
                            size_t mu = (size_t)sa->ao[i], nu = (size_t)sb->ao[j];
                            m = fmax(m, fmax(fabs(Dd[mu * n + nu]), fabs(Dd[nu * n + mu])));
                        }
                    }
                }
                Ds[A * ns + B] = m;
            }
        }
        if (J_out) memset(J_out, 0, len * sizeof(double));
        if (K_out) memset(K_out, 0, len * sizeof(double));
        /* tau = 0 skips nothing: every canonical quartet is evaluated, whatever the density, and the blocks can be kept; a
         * response build screens, but takes its integrals from the store (and fills it) all the same */
        const int32_t plan = (tau == 0.0 || response) ? qints_store_plan(in, sv != NULL) : QINTS_PLAN_DIRECT;
        /* with the blocks in hand the orbit test is most of what a group-reduced build does: take the list of the
         * representatives that the handle keeps for this group */
        int reps_shared = 0;
        const struct qints_reps *reps = (sv && plan == QINTS_PLAN_REPLAY) ? qints_reps_acquire(in, sv, &reps_shared) : NULL;
        for (int32_t b0 = 0; b0 < QINTS_NBATCH; b0 += nslot) {
            int32_t nw = (QINTS_NBATCH - b0 < nslot) ? QINTS_NBATCH - b0 : nslot;
            for (int32_t s = 0; s < nw; ++s) {
                if (J_out) memset(slot[s].J, 0, len * sizeof(double));
                if (K_out) memset(slot[s].K, 0, len * sizeof(double));
                memset(&slot[s].t, 0, sizeof(slot[s].t));
                slot[s].w.n_prim_skipped = 0;
            }
            qints_jk_job jb = {.in = in, .n_dm = n_dm, .want_j = J_out != NULL, .want_k = K_out != NULL, .batch0 = b0,
                               .symmetric = symmetric, .plan = plan, .response = response, .D = D, .Ds = Ds, .tau = tau, .slot = slot,
                               .sv = sv, .store = in->store, .reps = reps};
            aim_parallel_for(ctx, (aim_int)nw, qints_jk_worker, &jb);
            for (int32_t s = 0; s < nw; ++s) {
                if (J_out) {
                    for (size_t i = 0; i < len; ++i) J_out[i] += slot[s].J[i];
                }
                if (K_out) {
                    for (size_t i = 0; i < len; ++i) K_out[i] += slot[s].K[i];
                }
                tally[b0 + s] = slot[s].t;
                tally[b0 + s].st.n_prim_screened = slot[s].w.n_prim_skipped;
                if (slot[s].w.err != AIM_OK) rc = slot[s].w.err;
            }
        }
        qints_reps_release(in, reps, reps_shared);
        if (plan == QINTS_PLAN_FILL) qints_store_resolve(in->store, rc == AIM_OK);
        if (in->store) {
            int64_t evaluated = 0, replayed = 0;
            for (int32_t b = 0; b < QINTS_NBATCH; ++b) {
                evaluated += tally[b].n_evaluated;
                replayed += tally[b].n_replayed;
            }
            qints_store_count(in->store, evaluated, replayed);
        }
        if (symmetric) {
            if (J_out) qints_add_transpose(J_out, n_dm, n);
            if (K_out) qints_add_transpose(K_out, n_dm, n);
        }
        if (stats_out) {
            qints_tally_sum(tally, QINTS_NBATCH, stats_out);
            memcpy(stats_out->provider, in->provider, sizeof(stats_out->provider));
        }
        if (counts_out) {
            memset(counts_out, 0, sizeof(*counts_out));
            for (int32_t b = 0; b < QINTS_NBATCH; ++b) {
                counts_out->n_quartets += tally[b].st.n_quartets;
                counts_out->n_screened += tally[b].st.n_screened;
                counts_out->n_images += tally[b].n_images;
                counts_out->n_computed += tally[b].n_computed;
                counts_out->n_equivalent += tally[b].n_equivalent;
            }
        }
    }
    for (int32_t s = 0; slot && s < nslot; ++s) {
        qints_work_free(&slot[s].w);
        free(slot[s].J);
        free(slot[s].K);
    }
    free(Ds); free(slot); free(tally);
    return rc;
}

int32_t aim_ints_jk(
    aim_ctx *ctx,
    const aim_ints *in,
    int32_t n_dm,
    const double *D,
    double tau,
    double *J_out,
    double *K_out,
    aim_ints_stats *stats_out)
{
    return qints_jk_run(ctx, in, NULL, n_dm, D, tau, J_out, K_out, stats_out, NULL, 0);
}

AIM_INTERNAL int32_t aim_ints_jk_sym(
    aim_ctx *ctx, const aim_ints *in, const aim_ints_sym *sy, const uint8_t *active, int32_t n_dm, const double *D,
    double tau, double *J_out, double *K_out, aim_ints_sym_counts *counts_out)
{
    if (!in || !sy) return AIM_ERR_ARG;
    aim_ints_sym_view view;
    int32_t rc = aim_ints_sym_view_make(sy, active, &view);
    if (rc != AIM_OK) return rc;
    rc = qints_jk_run(ctx, in, &view, n_dm, D, tau, J_out, K_out, NULL, counts_out, 0);
    if (rc == AIM_OK && view.n_act > 1) {
        if (J_out) rc = aim_ints_sym_project(sy, active, n_dm, J_out);
        if (rc == AIM_OK && K_out) rc = aim_ints_sym_project(sy, active, n_dm, K_out);
    }
    aim_ints_sym_view_free(&view);
    return rc;
}

/* aim_ints_jk_sym for Coulomb matrices of densities that transform as one-dimensional representations of the active
 * group: the quartets are the orbits of the active operations as before (the reduction does not depend on the density),
 * and the sums are projected onto the part that transforms as the density does, P_chi[X] = (1/|H|) sum_g chi(g) T(g)^t X T(g).
 * chi[d * n_ops + k] = +-1: the character of density d under operation k of the object (aim_ints_sym_defect_chi measures it). */
AIM_INTERNAL int32_t aim_ints_jk_sym_chi(
    aim_ctx *ctx, const aim_ints *in, const aim_ints_sym *sy, const uint8_t *active, const int8_t *chi, int32_t n_dm,
    const double *D, double tau, double *J_out, aim_ints_sym_counts *counts_out)
{
    if (!in || !sy || !chi || !J_out) return AIM_ERR_ARG;
    aim_ints_sym_view view;
    int32_t rc = aim_ints_sym_view_make(sy, active, &view);
    if (rc != AIM_OK) return rc;
    rc = qints_jk_run(ctx, in, &view, n_dm, D, tau, J_out, NULL, NULL, counts_out, 0);
    if (rc == AIM_OK && view.n_act > 1) rc = aim_ints_sym_project_chi(sy, active, chi, n_dm, J_out);
    aim_ints_sym_view_free(&view);
    return rc;
}

/* J and K of a response density (the trial density of a Hessian-vector product: linear in the vector that makes it, so its
 * scale means nothing), screened relative to that scale. A shell quartet is skipped when its Cauchy-Schwarz bound
 * Q_ab Q_cd times the largest density element it multiplies is below eps_rel times the largest element of D, so the
 * decisions, and the error, scale with D: every element of J and K is off by at most the number of quartets it loses
 * times eps_rel times max|D| times the largest integral, which is relative to the response itself. eps_rel = 0 skips
 * nothing and gives the build with tau = 0. The blocks are exact (no primitive screening) whether the build reads them
 * from the store of the handle, fills the store as the builds with tau = 0 do, or evaluates them, so J and K are the same
 * bits whatever the state and the budget of the store, and for any number of threads. sy and active (both nullable)
 * reduce the quartets to the orbits of the active group, which D must be invariant under (the caller measures it:
 * aim_ints_sym_select), as for aim_ints_jk_sym. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_ints_jk_response(
    aim_ctx *ctx, const aim_ints *in, const aim_ints_sym *sy, const uint8_t *active, int32_t n_dm, const double *D,
    double eps_rel, double *J_out, double *K_out, aim_ints_sym_counts *counts_out)
{
    if (!in || !D || n_dm < 1 || !(eps_rel >= 0.0) || !isfinite(eps_rel) || (!J_out && !K_out)) return AIM_ERR_ARG;
    const size_t len = (size_t)n_dm * (size_t)in->nao * (size_t)in->nao;
    double dscale = 0.0;
    for (size_t i = 0; i < len; ++i) {
        if (!isfinite(D[i])) return AIM_ERR_ARG;
        dscale = fmax(dscale, fabs(D[i]));
    }
    const double tau = eps_rel * dscale;
    if (!sy) return qints_jk_run(ctx, in, NULL, n_dm, D, tau, J_out, K_out, NULL, counts_out, 1);
    aim_ints_sym_view view;
    int32_t rc = aim_ints_sym_view_make(sy, active, &view);
    if (rc != AIM_OK) return rc;
    rc = qints_jk_run(ctx, in, &view, n_dm, D, tau, J_out, K_out, NULL, counts_out, 1);
    if (rc == AIM_OK && view.n_act > 1) {
        if (J_out) rc = aim_ints_sym_project(sy, active, n_dm, J_out);
        if (rc == AIM_OK && K_out) rc = aim_ints_sym_project(sy, active, n_dm, K_out);
    }
    aim_ints_sym_view_free(&view);
    return rc;
}

/* The store of the quartet blocks of a handle: its state, what it holds, and what the builds on the handle have done
 * (cumulative: shell quartets evaluated by the engine, shell quartets digested from the store). */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_ints_store_info(const aim_ints *in, aim_ints_store_report *out)
{
    if (!in || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    const qints_store *st = in->store;
    if (!st) {
        out->state = AIM_INTS_STORE_OFF;
        return AIM_OK;
    }
    qints_store *w = (qints_store *)st;
    qints_lock(&w->lock);
    out->state = qints_flag_load(&w->state);
    out->limit_bytes = st->limit;
    out->bytes = (out->state == QINTS_STORE_READY || out->state == QINTS_STORE_FILLING) ? st->bytes : 0;
    out->n_builds = st->n_builds;
    out->n_evaluated = st->n_evaluated;
    out->n_replayed = st->n_replayed;
    out->n_fills = st->n_fills;
    qints_unlock(&w->lock);
    return AIM_OK;
}

/* The budget of the store in bytes (0: no store). Set it between builds, not during one: a store that is larger than the
 * new budget is freed, and the handle evaluates from then on (a budget of 0) or counts again towards a new store. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_ints_store_set_limit(aim_ints *in, uint64_t bytes)
{
    if (!in || !in->store) return AIM_ERR_ARG;
    qints_store *st = in->store;
    qints_lock(&st->lock);
    st->limit = bytes;
    const int state = qints_flag_load(&st->state);
    if (state != QINTS_STORE_FILLING && (state == QINTS_STORE_OFF || st->bytes > bytes)) {
        qints_reps_free(st->reps);
        st->reps = NULL;
        free(st->data);
        st->data = NULL;
        st->bytes = 0;
        st->n_builds = 0;
        qints_flag_store(&st->state, QINTS_STORE_EMPTY);
    }
    qints_unlock(&st->lock);
    return AIM_OK;
}

typedef struct qints_warm_slot {
    char       pad_head[QINTS_CACHE_PAD];
    qints_work w;
    int64_t    n_evaluated;
    char       pad_tail[QINTS_CACHE_PAD];
} qints_warm_slot;

typedef struct qints_warm_job {
    const aim_ints  *in;
    qints_store     *store;
    int32_t          batch0;
    qints_warm_slot *slot;
} qints_warm_job;

static void qints_warm_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_warm_job *jb = (qints_warm_job *)arg;
    const aim_ints *in = jb->in;
    for (aim_int is = begin; is < end; ++is) {
        qints_warm_slot *sl = &jb->slot[is];
        const int32_t batch = jb->batch0 + (int32_t)is;
        double *cursor = jb->store->data + jb->store->base[batch];
        int64_t pb = 0, pk = batch;
        while (pk > pb) { pk -= pb + 1; ++pb; }
        while (pb < (int64_t)in->npair) {
            const qints_pair *bra = &in->pair[pb], *ket = &in->pair[pk];
            qints_quartet(in, bra, ket, 0.0, &sl->w, cursor);
            cursor += (size_t)bra->nab * (size_t)ket->nab;
            ++sl->n_evaluated;
            pk += QINTS_NBATCH;
            while (pk > pb) { pk -= pb + 1; ++pb; }
        }
    }
}

/* Pre-populate the canonical shell-quartet store in parallel for multi-build callers (such as
 * symmetry-reduced GASSCF, where every J/K build enters with sv != NULL and would otherwise never
 * trigger QINTS_PLAN_FILL). Leaves the store untouched if it is already non-empty or disabled. */
AIM_INTERNAL int32_t aim_ints_store_warm(aim_ctx *ctx, const aim_ints *in)
{
    if (!in) return AIM_ERR_ARG;
    qints_store *st = in->store;
    if (!st || st->limit == 0) return AIM_OK;
    qints_lock(&st->lock);
    const int state = qints_flag_load(&st->state);
    if (state != QINTS_STORE_EMPTY) {
        qints_unlock(&st->lock);
        return AIM_OK;
    }
    if (!qints_store_reserve(in, st)) {
        qints_flag_store(&st->state, QINTS_STORE_OFF);
        qints_unlock(&st->lock);
        return AIM_OK;
    }
    qints_flag_store(&st->state, QINTS_STORE_FILLING);
    qints_unlock(&st->lock);

    int32_t nslot = (ctx && ctx->n_threads > 1) ? ctx->n_threads : 1;
    if (nslot > QINTS_NBATCH) nslot = QINTS_NBATCH;
    qints_warm_slot *slot = (qints_warm_slot *)calloc((size_t)nslot, sizeof(qints_warm_slot));
    int32_t rc = slot ? AIM_OK : AIM_ERR_NOMEM;
    for (int32_t s = 0; s < nslot && rc == AIM_OK; ++s) {
        if (!qints_work_alloc(in, qints_nab_max(in), &slot[s].w)) rc = AIM_ERR_NOMEM;
    }
    int64_t evaluated = 0;
    if (rc == AIM_OK) {
        for (int32_t b0 = 0; b0 < QINTS_NBATCH; b0 += nslot) {
            const int32_t nw = (QINTS_NBATCH - b0 < nslot) ? QINTS_NBATCH - b0 : nslot;
            for (int32_t s = 0; s < nw; ++s) {
                slot[s].w.err = AIM_OK;
                slot[s].n_evaluated = 0;
            }
            qints_warm_job jb = {.in = in, .store = st, .batch0 = b0, .slot = slot};
            aim_parallel_for(ctx, (aim_int)nw, qints_warm_worker, &jb);
            for (int32_t s = 0; s < nw; ++s) {
                evaluated += slot[s].n_evaluated;
                if (slot[s].w.err != AIM_OK) rc = slot[s].w.err;
            }
        }
    }
    qints_store_resolve(st, rc == AIM_OK);
    if (rc == AIM_OK) qints_store_count(st, evaluated, 0);
    for (int32_t s = 0; slot && s < nslot; ++s) qints_work_free(&slot[s].w);
    free(slot);
    return rc;
}

/* What the symmetry code reads of a shell. */
AIM_INTERNAL int32_t aim_ints_shell_data_get(const aim_ints *in, int32_t shell, aim_ints_shell_data *out)
{
    if (!in || !out || shell < 0 || shell >= in->nsh) return AIM_ERR_ARG;
    const qints_shell *sh = &in->sh[shell];
    out->l = sh->l;
    out->ncart = sh->ncart;
    out->nfunc = sh->nfunc;
    out->nprim = sh->nprim;
    out->center = sh->center;
    out->alpha = sh->alpha;
    out->W = sh->W;
    out->ao = sh->ao;
    return AIM_OK;
}

/* -------------------------------------------------------------------------
 * Two- and three-centre integrals and density fitting
 * ------------------------------------------------------------------------- */

/* Tables large enough for (mu nu | P) and (P | Q), and one single-shell pair per auxiliary shell */
typedef struct qints_aux {
    aim_ints  tab;
    qints_pair *pair;     /* [aux->nsh] */
    int32_t     n;
    size_t      nab_max;
} qints_aux;

static void qints_aux_free(qints_aux *x)
{
    if (x->pair) {
        for (int32_t s = 0; s < x->n; ++s) qints_pair_free(&x->pair[s]);
    }
    free(x->pair);
    free(x->tab.rec_i1); free(x->tab.rec_i2); free(x->tab.rec_axis); free(x->tab.rec_c);
    free(x->tab.sumidx); free(x->tab.sgn); free(x->tab.boys);
}

static int qints_aux_init(const aim_ints *orb, const aim_ints *aux, int need_contracted_bound, qints_aux *x)
{
    memset(x, 0, sizeof(*x));
    int lo = orb ? orb->lmax : 0, la = aux->lmax;
    int Lpair = (2 * lo > la) ? 2 * lo : la;
    int Ltab = (2 * lo + la > 2 * la) ? 2 * lo + la : 2 * la;
    x->n = aux->nsh;
    x->nab_max = orb ? qints_nab_max(orb) : 1;
    for (int32_t s = 0; s < aux->nsh; ++s) {
        if ((size_t)aux->sh[s].nfunc > x->nab_max) x->nab_max = (size_t)aux->sh[s].nfunc;
    }
    x->pair = (qints_pair *)calloc((size_t)aux->nsh, sizeof(qints_pair));
    if (!x->pair || !qints_build_tables(&x->tab, Ltab, Lpair)) return 0;
    qints_work w = {0};
    int ok = !need_contracted_bound || qints_work_alloc(&x->tab, x->nab_max, &w);
    for (int32_t s = 0; s < aux->nsh && ok; ++s) {
        x->pair[s].A = s;
        x->pair[s].B = -1;
        ok = qints_pair_build(&aux->sh[s], NULL, &x->pair[s]);
        /* The contracted 3c density path uses Q for its shell-pair pre-screen, not primitive qp factors. */
        if (ok && need_contracted_bound) x->pair[s].Q = sqrt(qints_diag_max(&x->tab, &x->pair[s], &w));
    }
    qints_work_free(&w);
    return ok;
}

int32_t aim_ints_2c(const aim_ints *aux, double *V_out)
{
    if (!aux || !V_out || aux->pstate) return AIM_ERR_ARG;
    qints_aux x;
    qints_work w = {0};
    if (!qints_aux_init(NULL, aux, 0, &x) || !qints_work_alloc(&x.tab, x.nab_max, &w)) {
        qints_work_free(&w);
        qints_aux_free(&x);
        return AIM_ERR_NOMEM;
    }
    size_t n = (size_t)aux->nao;
    for (int32_t A = 0; A < aux->nsh; ++A) {
        for (int32_t B = 0; B <= A; ++B) {
            qints_quartet(&x.tab, &x.pair[A], &x.pair[B], 0.0, &w, w.out);
            for (int i = 0; i < aux->sh[A].nfunc; ++i) {
                for (int j = 0; j < aux->sh[B].nfunc; ++j) {
                    size_t p = (size_t)aux->sh[A].ao[i], q = (size_t)aux->sh[B].ao[j];
                    if (A == B && p < q) continue;
                    double v = w.out[(size_t)i * aux->sh[B].nfunc + j];
                    V_out[p * n + q] = v;
                    V_out[q * n + p] = v;
                }
            }
        }
    }
    qints_work_free(&w);
    qints_aux_free(&x);
    return AIM_OK;
}

typedef struct qints_3c_job {
    const aim_ints *orb, *aux;
    const qints_aux  *x;
    double           *out;      /* [nao * nao * naux] */
    double           *diag;     /* nullable [nao * nao]: (mu nu | mu nu) */
    int32_t           nbin;
    int              *fail;
} qints_3c_job;

/* orbital shell pairs are owned by one bin each */
static void qints_3c_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_3c_job *jb = (qints_3c_job *)arg;
    const aim_ints *orb = jb->orb, *aux = jb->aux;
    size_t n = (size_t)orb->nao, naux = (size_t)aux->nao;
    for (aim_int bin = begin; bin < end; ++bin) {
        qints_work w = {0}, wd = {0};
        if (!qints_work_alloc(&jb->x->tab, jb->x->nab_max, &w) ||
            !qints_work_alloc(orb, qints_nab_max(orb), &wd)) {
            jb->fail[bin] = 1;
            qints_work_free(&w);
            qints_work_free(&wd);
            continue;
        }
        for (int32_t pb = (int32_t)bin; pb < orb->npair; pb += jb->nbin) {
            const qints_pair *bra = &orb->pair[pb];
            const qints_shell *sa = &orb->sh[bra->A], *sb = &orb->sh[bra->B];
            for (int32_t P = 0; P < aux->nsh; ++P) {
                qints_quartet(&jb->x->tab, bra, &jb->x->pair[P], 0.0, &w, w.out);
                const qints_shell *sp = &aux->sh[P];
                for (int ij = 0; ij < bra->nab; ++ij) {
                    size_t m = (size_t)sa->ao[ij / sb->nfunc], q = (size_t)sb->ao[ij % sb->nfunc];
                    if (bra->A == bra->B && m < q) continue;
                    for (int k = 0; k < sp->nfunc; ++k) {
                        double v = w.out[(size_t)ij * sp->nfunc + k];
                        jb->out[(m * n + q) * naux + (size_t)sp->ao[k]] = v;
                        jb->out[(q * n + m) * naux + (size_t)sp->ao[k]] = v;
                    }
                }
            }
            if (jb->diag) {
                qints_quartet(orb, bra, bra, 0.0, &wd, wd.out);
                for (int ij = 0; ij < bra->nab; ++ij) {
                    size_t m = (size_t)sa->ao[ij / sb->nfunc], q = (size_t)sb->ao[ij % sb->nfunc];
                    if (bra->A == bra->B && m < q) continue;
                    jb->diag[m * n + q] = jb->diag[q * n + m] = wd.out[(size_t)ij * bra->nab + ij];
                }
            }
        }
        qints_work_free(&w);
        qints_work_free(&wd);
    }
}

static int32_t qints_3c(aim_ctx *ctx, const aim_ints *orb, const aim_ints *aux, double *out, double *diag)
{
    qints_aux x;
    int32_t nbin = (ctx && ctx->n_threads > 1) ? ctx->n_threads : 1;
    int *fail = (int *)calloc((size_t)nbin, sizeof(int));
    int32_t rc = AIM_ERR_NOMEM;
    if (qints_aux_init(orb, aux, 0, &x) && fail) {
        qints_3c_job jb = {orb, aux, &x, out, diag, nbin, fail};
        aim_parallel_for(ctx, (aim_int)nbin, qints_3c_worker, &jb);
        rc = AIM_OK;
        for (int32_t i = 0; i < nbin; ++i) {
            if (fail[i]) rc = AIM_ERR_NOMEM;
        }
    }
    free(fail);
    qints_aux_free(&x);
    return rc;
}

int32_t aim_ints_3c(aim_ctx *ctx, const aim_ints *orb, const aim_ints *aux, double *out)
{
    if (!orb || !aux || !out || orb->pstate || aux->pstate) return AIM_ERR_ARG;
    return qints_3c(ctx, orb, aux, out, NULL);
}

typedef struct qints_3c_dms_job {
    const aim_ints *orb, *aux;
    const qints_aux *x;
    int32_t          n_dms;
    const double    *dms_sym;
    double          *b_bins;
    double          *diag_max_bin;
    int32_t          nbin;
    int             *fail;
} qints_3c_dms_job;

static void qints_3c_dms_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_3c_dms_job *jb = (qints_3c_dms_job *)arg;
    const aim_ints *orb = jb->orb, *aux = jb->aux;
    size_t n = (size_t)orb->nao, naux = (size_t)aux->nao;
    size_t b_stride = (size_t)jb->n_dms * naux;
    for (aim_int bin = begin; bin < end; ++bin) {
        qints_work w = {0}, wd = {0};
        if (!qints_work_alloc(&jb->x->tab, jb->x->nab_max, &w) ||
            (jb->diag_max_bin && !qints_work_alloc(orb, qints_nab_max(orb), &wd))) {
            jb->fail[bin] = 1;
            qints_work_free(&w);
            qints_work_free(&wd);
            continue;
        }
        double *b_loc = jb->b_bins + (size_t)bin * b_stride;
        double dmax_local = 0.0;
        for (int32_t pb = (int32_t)bin; pb < orb->npair; pb += jb->nbin) {
            const qints_pair *bra = &orb->pair[pb];
            const qints_shell *sa = &orb->sh[bra->A], *sb = &orb->sh[bra->B];
            double dm_pair_max = 0.0;
            for (int32_t d = 0; d < jb->n_dms; ++d) {
                const double *Dd = jb->dms_sym + (size_t)d * n * n;
                for (int ij = 0; ij < bra->nab; ++ij) {
                    size_t m = (size_t)sa->ao[ij / sb->nfunc], q = (size_t)sb->ao[ij % sb->nfunc];
                    if (bra->A == bra->B && m < q) continue;
                    double v = fabs(Dd[m * n + q]);
                    if (v > dm_pair_max) dm_pair_max = v;
                }
            }
            if (jb->diag_max_bin) {
                qints_quartet(orb, bra, bra, 0.0, &wd, wd.out);
                for (int ij = 0; ij < bra->nab; ++ij) {
                    size_t m = (size_t)sa->ao[ij / sb->nfunc], q = (size_t)sb->ao[ij % sb->nfunc];
                    if (bra->A == bra->B && m < q) continue;
                    double dv = wd.out[(size_t)ij * bra->nab + ij];
                    if (dv > dmax_local) dmax_local = dv;
                }
            }
            if (dm_pair_max == 0.0) continue;
            for (int32_t P = 0; P < aux->nsh; ++P) {
                if (dm_pair_max * bra->Q * jb->x->pair[P].Q < 1e-18) continue;
                qints_quartet(&jb->x->tab, bra, &jb->x->pair[P], 0.0, &w, w.out);
                const qints_shell *sp = &aux->sh[P];
                for (int ij = 0; ij < bra->nab; ++ij) {
                    size_t m = (size_t)sa->ao[ij / sb->nfunc], q = (size_t)sb->ao[ij % sb->nfunc];
                    if (bra->A == bra->B && m < q) continue;
                    double sym = (bra->A == bra->B && m == q) ? 1.0 : 2.0;
                    for (int32_t d = 0; d < jb->n_dms; ++d) {
                        double dm_mq = sym * jb->dms_sym[(size_t)d * n * n + m * n + q];
                        if (dm_mq == 0.0) continue;
                        double *dst = b_loc + (size_t)d * naux;
                        const double *wrow = w.out + (size_t)ij * sp->nfunc;
                        for (int k = 0; k < sp->nfunc; ++k) {
                            dst[(size_t)sp->ao[k]] += dm_mq * wrow[k];
                        }
                    }
                }
            }
        }
        if (jb->diag_max_bin) jb->diag_max_bin[bin] = dmax_local;
        qints_work_free(&w);
        qints_work_free(&wd);
    }
}

AIM_INTERNAL int32_t aim_ints_3c_contract_dms(
    aim_ctx *ctx,
    const aim_ints *orb,
    const aim_ints *aux,
    int32_t n_dms,
    const double *dms_sym,
    double *b_out,
    double *max_pair_diag_out)
{
    if (!orb || !aux || n_dms < 1 || !dms_sym || !b_out || orb->pstate || aux->pstate) return AIM_ERR_ARG;
    qints_aux x;
    /* The shell pairs are dealt into bins that do not depend on the number of threads: pair pb goes to bin pb mod nbin, each bin
     * adds its pairs in order, and the bins are added in bin order, so that the contraction is the same, bit for bit, for every
     * number of threads and under every schedule (a bin per thread adds the pairs in an order that the number of threads
     * chooses, and the least squares fits that solve with these sums amplify that to 1e-9 of a coefficient). nbin is a function
     * of the size of the problem alone: at most 256, and fewer when the bins would take more than 256 MiB. */
    size_t b_stride = (size_t)n_dms * (size_t)aux->nao;
    if (b_stride > SIZE_MAX / sizeof(double) / 2u) return AIM_ERR_RANGE;
    size_t nbin_z = 256u;
    if (nbin_z > (size_t)orb->npair) nbin_z = orb->npair > 0 ? (size_t)orb->npair : 1u;
    {
        const size_t cap = ((size_t)256u << 20) / (b_stride > 0 ? b_stride : 1u) / sizeof(double);
        if (nbin_z > cap) nbin_z = cap > 0u ? cap : 1u;
    }
    const int32_t nbin = (int32_t)nbin_z;
    double *b_bins = (double *)calloc((size_t)nbin * b_stride, sizeof(double));
    double *dmax_bin = max_pair_diag_out ? (double *)calloc((size_t)nbin, sizeof(double)) : NULL;
    int *fail = (int *)calloc((size_t)nbin, sizeof(int));
    int32_t rc = AIM_ERR_NOMEM;
    if (b_bins && (!max_pair_diag_out || dmax_bin) && fail && qints_aux_init(orb, aux, 1, &x)) {
        qints_3c_dms_job jb = {orb, aux, &x, n_dms, dms_sym, b_bins, dmax_bin, nbin, fail};
        aim_parallel_for(ctx, (aim_int)nbin, qints_3c_dms_worker, &jb);
        rc = AIM_OK;
        memset(b_out, 0, b_stride * sizeof(double));
        for (int32_t bin = 0; bin < nbin; ++bin) {
            if (fail[bin]) { rc = AIM_ERR_NOMEM; break; }
            const double *src = b_bins + (size_t)bin * b_stride;
            for (size_t i = 0; i < b_stride; ++i) b_out[i] += src[i];
        }
        if (rc == AIM_OK && max_pair_diag_out) {
            double dm = 0.0;
            for (int32_t bin = 0; bin < nbin; ++bin) {
                if (dmax_bin[bin] > dm) dm = dmax_bin[bin];
            }
            *max_pair_diag_out = dm;
        }
        qints_aux_free(&x);
    } else if (fail && b_bins) {
        qints_aux_free(&x);
    }
    free(b_bins);
    free(dmax_bin);
    free(fail);
    return rc;
}

struct aim_df {
    int32_t nao, nfit;
    double *B;          /* [nao * nao * nfit]: (mu nu | kl) ~ sum_Q B[mu nu Q] B[kl Q] */
    double *residual;   /* [nao * nao] */
};

void aim_df_destroy(aim_df *df)
{
    if (!df) return;
    free(df->B);
    free(df->residual);
    free(df);
}

typedef struct qints_fit_job {
    int32_t        nao, naux, nfit;
    const double  *T;        /* [nao * nao * naux] */
    const double  *L;        /* [naux * nfit], rows in auxiliary order, of the diagonally scaled metric */
    const int32_t *piv;      /* [nfit] */
    const double  *scale;    /* [naux] */
    const double  *diag;
    aim_df      *df;
} qints_fit_job;

static void qints_fit_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_fit_job *jb = (qints_fit_job *)arg;
    size_t n = (size_t)jb->nao, na = (size_t)jb->naux, r = (size_t)jb->nfit;
    for (aim_int m = begin; m < end; ++m) {
        for (size_t q = 0; q < n; ++q) {
            const double *t = jb->T + ((size_t)m * n + q) * na;
            double *b = jb->df->B + ((size_t)m * n + q) * r;
            double sum = 0.0;
            for (size_t k = 0; k < r; ++k) {
                size_t p = (size_t)jb->piv[k];
                const double *row = jb->L + p * r;
                double v = t[p] * jb->scale[p];
                for (size_t j = 0; j < k; ++j) v -= row[j] * b[j];
                b[k] = v / row[k];
                sum += b[k] * b[k];
            }
            jb->df->residual[(size_t)m * n + q] = jb->diag[(size_t)m * n + q] - sum;
        }
    }
}

aim_df *aim_df_create(
    aim_ctx *ctx, const aim_ints *orb, const aim_ints *aux, double lindep, aim_df_report *report)
{
    if (!orb || !aux || !(lindep > 0.0) || orb->pstate || aux->pstate) return NULL;
    size_t n = (size_t)orb->nao, na = (size_t)aux->nao;
    aim_df *df = (aim_df *)calloc(1, sizeof(aim_df));
    double *V = (double *)malloc(na * na * sizeof(double));
    double *L = (double *)calloc(na * na, sizeof(double));
    double *scale = (double *)malloc(na * sizeof(double));
    double *d = (double *)malloc(na * sizeof(double));
    int32_t *piv = (int32_t *)malloc(na * sizeof(int32_t));
    char *used = (char *)calloc(na, 1);
    double *T = (double *)malloc(n * n * na * sizeof(double));
    double *diag = (double *)malloc(n * n * sizeof(double));
    int ok = df && V && L && scale && d && piv && used && T && diag && aim_ints_2c(aux, V) == AIM_OK &&
             qints_3c(ctx, orb, aux, T, diag) == AIM_OK;
    size_t r = 0;
    double smallest = 0.0, dropped = 0.0;
    if (ok) {
        for (size_t p = 0; p < na && ok; ++p) {
            ok = V[p * na + p] > 0.0;
            if (ok) scale[p] = 1.0 / sqrt(V[p * na + p]);
            d[p] = 1.0;
        }
    }
    if (ok) {
        /* pivoted Cholesky of the metric scaled to unit diagonal; a pivot is the squared Coulomb norm of what a
         * function adds to the span of those already taken */
        while (r < na) {
            size_t best = na;
            for (size_t p = 0; p < na; ++p) {
                if (!used[p] && (best == na || d[p] > d[best])) best = p;
            }
            if (!(d[best] > lindep)) {
                dropped = d[best];
                break;
            }
            double piv_root = sqrt(d[best]);
            smallest = d[best];
            used[best] = 1;
            piv[r] = (int32_t)best;
            L[best * na + r] = piv_root;
            for (size_t p = 0; p < na; ++p) {
                if (used[p]) continue;
                double v = V[p * na + best] * scale[p] * scale[best];
                for (size_t j = 0; j < r; ++j) v -= L[p * na + j] * L[best * na + j];
                L[p * na + r] = v / piv_root;
                d[p] -= L[p * na + r] * L[p * na + r];
            }
            ++r;
        }
        ok = r > 0;
    }
    if (ok) {
        /* compact L to r columns */
        for (size_t p = 0; p < na; ++p) memmove(L + p * r, L + p * na, r * sizeof(double));
        df->nao = orb->nao;
        df->nfit = (int32_t)r;
        df->B = (double *)malloc(n * n * r * sizeof(double));
        df->residual = (double *)malloc(n * n * sizeof(double));
        ok = df->B && df->residual;
    }
    if (ok) {
        qints_fit_job jb = {orb->nao, aux->nao, (int32_t)r, T, L, piv, scale, diag, df};
        aim_parallel_for(ctx, (aim_int)n, qints_fit_worker, &jb);
        if (report) {
            report->n_aux = aux->nao;
            report->n_fit = (int32_t)r;
            report->smallest_pivot = smallest;
            report->largest_dropped_pivot = dropped;
            report->max_residual = df->residual[0];
            report->min_residual = df->residual[0];
            for (size_t i = 1; i < n * n; ++i) {
                report->max_residual = fmax(report->max_residual, df->residual[i]);
                report->min_residual = fmin(report->min_residual, df->residual[i]);
            }
        }
    }
    free(V); free(L); free(scale); free(d); free(piv); free(used); free(T); free(diag);
    if (!ok) {
        aim_df_destroy(df);
        return NULL;
    }
    return df;
}

int32_t aim_df_residual(const aim_df *df, double *residual_out)
{
    if (!df || !residual_out) return AIM_ERR_ARG;
    memcpy(residual_out, df->residual, (size_t)df->nao * (size_t)df->nao * sizeof(double));
    return AIM_OK;
}

typedef struct qints_dfjk_job {
    const aim_df *df;
    const double   *D, *gamma;     /* gamma[n_dm * nfit] */
    double         *J, *K;
    int32_t         n_dm;
    int            *fail;          /* [nao] */
} qints_dfjk_job;

/* each row of J and K has one owner */
static void qints_dfjk_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_dfjk_job *jb = (qints_dfjk_job *)arg;
    size_t n = (size_t)jb->df->nao, r = (size_t)jb->df->nfit;
    const double *B = jb->df->B;
    double *half = (double *)malloc(n * r * sizeof(double));
    if (!half) {
        for (aim_int m = begin; m < end; ++m) jb->fail[m] = 1;
        return;
    }
    for (aim_int m = begin; m < end; ++m) {
        for (int32_t d = 0; d < jb->n_dm; ++d) {
            const double *D = jb->D + (size_t)d * n * n;
            if (jb->J) {
                double *J = jb->J + (size_t)d * n * n + (size_t)m * n;
                for (size_t q = 0; q < n; ++q) {
                    double v = 0.0;
                    for (size_t Q = 0; Q < r; ++Q) v += B[((size_t)m * n + q) * r + Q] * jb->gamma[(size_t)d * r + Q];
                    J[q] = v;
                }
            }
            if (jb->K) {
                /* half[l Q] = sum_k B[m k Q] D[k l];  K[m q] = sum_{l Q} half[l Q] B[q l Q] */
                memset(half, 0, n * r * sizeof(double));
                for (size_t k = 0; k < n; ++k) {
                    const double *b = B + ((size_t)m * n + k) * r;
                    for (size_t l = 0; l < n; ++l) {
                        double v = D[k * n + l];
                        for (size_t Q = 0; Q < r; ++Q) half[l * r + Q] += v * b[Q];
                    }
                }
                double *K = jb->K + (size_t)d * n * n + (size_t)m * n;
                for (size_t q = 0; q < n; ++q) {
                    const double *b = B + q * n * r;
                    double v = 0.0;
                    for (size_t i = 0; i < n * r; ++i) v += half[i] * b[i];
                    K[q] = v;
                }
            }
        }
    }
    free(half);
}

int32_t aim_df_jk(aim_ctx *ctx, const aim_df *df, int32_t n_dm, const double *D, double *J_out, double *K_out)
{
    if (!df || n_dm < 1 || !D || (!J_out && !K_out)) return AIM_ERR_ARG;
    size_t n = (size_t)df->nao, r = (size_t)df->nfit;
    double *gamma = (double *)calloc((size_t)n_dm * r, sizeof(double));
    int *fail = (int *)calloc(n, sizeof(int));
    if (!gamma || !fail) {
        free(gamma); free(fail);
        return AIM_ERR_NOMEM;
    }
    for (int32_t d = 0; d < n_dm; ++d) {
        for (size_t k = 0; k < n * n; ++k) {
            double v = D[(size_t)d * n * n + k];
            for (size_t Q = 0; Q < r; ++Q) gamma[(size_t)d * r + Q] += v * df->B[k * r + Q];
        }
    }
    qints_dfjk_job jb = {df, D, gamma, J_out, K_out, n_dm, fail};
    aim_parallel_for(ctx, (aim_int)n, qints_dfjk_worker, &jb);
    int32_t rc = AIM_OK;
    for (size_t m = 0; m < n; ++m) {
        if (fail[m]) rc = AIM_ERR_NOMEM;
    }
    free(gamma);
    free(fail);
    return rc;
}

/* -------------------------------------------------------------------------
 * Fixed-support sparse exchange action
 * ------------------------------------------------------------------------- */

typedef struct qints_sparse_neighbor {
    int32_t ao;
    int64_t pair;
} qints_sparse_neighbor;

typedef struct qints_sparse_k_candidate {
    int64_t out_pair, density_pair;
    int64_t bra_pair, ket_pair;
    double eri;
} qints_sparse_k_candidate;

struct aim_ints_sparse_exchange_plan {
    int64_t n_pair, n_terms, n_shell_quartets;
    int32_t max_neighbors;
    int64_t *out_offset;     /* [n_pair + 1] */
    int64_t *density_pair;   /* [n_terms] */
    double *eri;             /* [n_terms] */
};

static int qints_sparse_neighbor_order(const void *va, const void *vb)
{
    const qints_sparse_neighbor *a = (const qints_sparse_neighbor *)va;
    const qints_sparse_neighbor *b = (const qints_sparse_neighbor *)vb;
    if (a->ao != b->ao) return (a->ao > b->ao) - (a->ao < b->ao);
    return (a->pair > b->pair) - (a->pair < b->pair);
}

static int qints_sparse_candidate_quartet_order(const void *va, const void *vb)
{
    const qints_sparse_k_candidate *a = (const qints_sparse_k_candidate *)va;
    const qints_sparse_k_candidate *b = (const qints_sparse_k_candidate *)vb;
    if (a->bra_pair != b->bra_pair) return (a->bra_pair > b->bra_pair) - (a->bra_pair < b->bra_pair);
    if (a->ket_pair != b->ket_pair) return (a->ket_pair > b->ket_pair) - (a->ket_pair < b->ket_pair);
    if (a->out_pair != b->out_pair) return (a->out_pair > b->out_pair) - (a->out_pair < b->out_pair);
    if (a->density_pair != b->density_pair)
        return (a->density_pair > b->density_pair) - (a->density_pair < b->density_pair);
    return 0;
}

static int qints_sparse_candidate_output_order(const void *va, const void *vb)
{
    const qints_sparse_k_candidate *a = (const qints_sparse_k_candidate *)va;
    const qints_sparse_k_candidate *b = (const qints_sparse_k_candidate *)vb;
    if (a->out_pair != b->out_pair) return (a->out_pair > b->out_pair) - (a->out_pair < b->out_pair);
    if (a->density_pair != b->density_pair)
        return (a->density_pair > b->density_pair) - (a->density_pair < b->density_pair);
    if (a->bra_pair != b->bra_pair) return (a->bra_pair > b->bra_pair) - (a->bra_pair < b->bra_pair);
    if (a->ket_pair != b->ket_pair) return (a->ket_pair > b->ket_pair) - (a->ket_pair < b->ket_pair);
    return 0;
}

static int64_t qints_sparse_neighbor_find(const qints_sparse_neighbor *neighbors, const int64_t *offset,
                                           int32_t row, int32_t col)
{
    int64_t lo = offset[row], hi = offset[row + 1];
    while (lo < hi) {
        int64_t mid = lo + (hi - lo) / 2;
        if (neighbors[mid].ao < col) lo = mid + 1;
        else hi = mid;
    }
    return (lo < offset[row + 1] && neighbors[lo].ao == col) ? neighbors[lo].pair : -1;
}

static int qints_sparse_candidate_append(qints_sparse_k_candidate **items, size_t *count, size_t *capacity,
                                         const qints_sparse_k_candidate *candidate)
{
    if (*count >= (size_t)INT64_MAX) return -2;
    if (*count == *capacity) {
        if (*capacity > SIZE_MAX / 2u) return -2;
        size_t next = (*capacity == 0) ? 256u : 2u * *capacity;
        if (next <= *capacity || next > SIZE_MAX / sizeof(**items)) return -2;
        qints_sparse_k_candidate *grown = (qints_sparse_k_candidate *)realloc(*items, next * sizeof(**items));
        if (!grown) return -1;
        *items = grown;
        *capacity = next;
    }
    (*items)[(*count)++] = *candidate;
    return 1;
}

static void qints_sparse_pair_arrays_free(qints_pair *pairs, size_t n_pair)
{
    if (pairs) for (size_t p = 0; p < n_pair; ++p) qints_pair_free(&pairs[p]);
    free(pairs);
}

int32_t aim_ints_sparse_exchange_plan_create(
    int32_t nao, int32_t n_atoms, const int32_t *ao_term_off, const aim_prim_term *terms,
    const double *Z, const double *xyz, const double *zeta, int64_t n_pair,
    const int32_t *mu, const int32_t *nu, aim_ints_sparse_exchange_plan **out,
    aim_ints_sparse_exchange_report *report)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (report) {
        memset(report, 0, sizeof(*report));
        report->full_support_abs_bound = NAN;
    }
    if (nao <= 0 || (size_t)nao > SIZE_MAX / sizeof(int64_t) - 1u || n_atoms <= 0 || !ao_term_off || !terms ||
        !Z || !xyz || n_pair <= 0 || !mu || !nu ||
        (uint64_t)n_pair > SIZE_MAX / sizeof(int64_t) || (uint64_t)n_pair > (uint64_t)INT64_MAX - 1u) return AIM_ERR_ARG;
    if (report) report->n_support_pair = n_pair;

    int32_t prev_mu = -1, prev_nu = -1;
    int64_t n_adj = n_pair;
    for (int64_t p = 0; p < n_pair; ++p) {
        if (mu[p] < nu[p] || nu[p] < 0 || mu[p] >= nao ||
            (p > 0 && (mu[p] < prev_mu || (mu[p] == prev_mu && nu[p] <= prev_nu)))) return AIM_ERR_ARG;
        prev_mu = mu[p];
        prev_nu = nu[p];
        if (mu[p] != nu[p]) {
            if (n_adj == INT64_MAX) return AIM_ERR_RANGE;
            ++n_adj;
        }
    }
    if ((uint64_t)n_adj > SIZE_MAX / sizeof(qints_sparse_neighbor) ||
        (uint64_t)n_pair > SIZE_MAX / sizeof(qints_pair) ||
        (uint64_t)n_pair + 1u > SIZE_MAX / sizeof(int64_t)) return AIM_ERR_RANGE;

    aim_ints *core = NULL;
    int64_t *offset = NULL, *degree = NULL;
    qints_sparse_neighbor *neighbors = NULL;
    qints_pair *pair_cache = NULL;
    qints_sparse_k_candidate *candidate = NULL;
    size_t n_candidate = 0, candidate_capacity = 0;
    aim_ints_sparse_exchange_plan *plan = NULL;
    int32_t max_neighbors = 0;
    int64_t n_quartets = 0;
    int32_t rc = AIM_ERR_NOMEM;

    core = qints_create_ao_shells_raw(n_atoms, nao, ao_term_off, terms, Z, xyz, zeta);
    if (!core || !qints_prepare_core(core)) goto done;
    offset = (int64_t *)calloc((size_t)nao + 1u, sizeof(*offset));
    degree = (int64_t *)calloc((size_t)nao, sizeof(*degree));
    if (!offset || !degree) goto done;
    for (int64_t p = 0; p < n_pair; ++p) {
        ++degree[mu[p]];
        if (mu[p] != nu[p]) ++degree[nu[p]];
    }
    for (int32_t ao = 0; ao < nao; ++ao) {
        if (degree[ao] > INT32_MAX) { rc = AIM_ERR_RANGE; goto done; }
        if (degree[ao] > max_neighbors) max_neighbors = (int32_t)degree[ao];
        offset[ao + 1] = offset[ao] + degree[ao];
    }
    if (report) report->max_neighbors = max_neighbors;
    neighbors = (qints_sparse_neighbor *)malloc((size_t)n_adj * sizeof(*neighbors));
    pair_cache = (qints_pair *)calloc((size_t)n_pair, sizeof(*pair_cache));
    if (!neighbors || !pair_cache) goto done;
    int64_t *cursor = (int64_t *)malloc((size_t)nao * sizeof(*cursor));
    if (!cursor) goto done;
    memcpy(cursor, offset, (size_t)nao * sizeof(*cursor));
    for (int64_t p = 0; p < n_pair; ++p) {
        neighbors[cursor[mu[p]]++] = (qints_sparse_neighbor){nu[p], p};
        if (mu[p] != nu[p]) neighbors[cursor[nu[p]]++] = (qints_sparse_neighbor){mu[p], p};
    }
    free(cursor);
    for (int32_t ao = 0; ao < nao; ++ao) {
        qsort(neighbors + offset[ao], (size_t)degree[ao], sizeof(*neighbors), qints_sparse_neighbor_order);
    }
    for (int64_t p = 0; p < n_pair; ++p) {
        if (!qints_pair_build(&core->sh[mu[p]], &core->sh[nu[p]], &pair_cache[p])) goto done;
    }

    for (int64_t p = 0; p < n_pair; ++p) {
        const int32_t out_mu = mu[p], out_nu = nu[p];
        for (int64_t km = offset[out_mu]; km < offset[out_mu + 1]; ++km) {
            const int32_t k = neighbors[km].ao;
            for (int64_t ln = offset[out_nu]; ln < offset[out_nu + 1]; ++ln) {
                const int32_t l = neighbors[ln].ao;
                int32_t row = (k >= l) ? k : l;
                int32_t col = (k >= l) ? l : k;
                int64_t d_pair = qints_sparse_neighbor_find(neighbors, offset, row, col);
                if (d_pair < 0) continue;
                qints_sparse_k_candidate c;
                c.out_pair = p;
                c.density_pair = d_pair;
                c.bra_pair = neighbors[km].pair;
                c.ket_pair = neighbors[ln].pair;
                if (c.bra_pair > c.ket_pair) {
                    int64_t temp = c.bra_pair;
                    c.bra_pair = c.ket_pair;
                    c.ket_pair = temp;
                }
                c.eri = 0.0;
                int append_rc = qints_sparse_candidate_append(&candidate, &n_candidate, &candidate_capacity, &c);
                if (append_rc != 1) {
                    rc = (append_rc == -1) ? AIM_ERR_NOMEM : AIM_ERR_RANGE;
                    goto done;
                }
            }
        }
    }
    if (n_candidate == 0) { rc = AIM_ERR_UNSUPPORTED; goto done; }
    qsort(candidate, n_candidate, sizeof(*candidate), qints_sparse_candidate_quartet_order);
    qints_work work = {0};
    if (!qints_work_alloc(core, qints_nab_max(core), &work)) {
        qints_work_free(&work);
        goto done;
    }
    size_t first = 0;
    while (first < n_candidate) {
        size_t end = first + 1u;
        while (end < n_candidate && candidate[end].bra_pair == candidate[first].bra_pair &&
               candidate[end].ket_pair == candidate[first].ket_pair) ++end;
        qints_quartet(core, &pair_cache[candidate[first].bra_pair],
                      &pair_cache[candidate[first].ket_pair], 0.0, &work, work.out);
        for (size_t t = first; t < end; ++t) candidate[t].eri = work.out[0];
        ++n_quartets;
        first = end;
    }
    qints_work_free(&work);
    qsort(candidate, n_candidate, sizeof(*candidate), qints_sparse_candidate_output_order);

    plan = (aim_ints_sparse_exchange_plan *)calloc(1, sizeof(*plan));
    if (!plan) goto done;
    plan->n_pair = n_pair;
    plan->n_terms = (int64_t)n_candidate;
    plan->n_shell_quartets = n_quartets;
    plan->max_neighbors = max_neighbors;
    plan->out_offset = (int64_t *)calloc((size_t)n_pair + 1u, sizeof(*plan->out_offset));
    plan->density_pair = (int64_t *)malloc(n_candidate * sizeof(*plan->density_pair));
    plan->eri = (double *)malloc(n_candidate * sizeof(*plan->eri));
    if (!plan->out_offset || !plan->density_pair || !plan->eri) goto done;
    for (size_t t = 0; t < n_candidate; ++t) ++plan->out_offset[(size_t)candidate[t].out_pair + 1u];
    for (int64_t p = 0; p < n_pair; ++p) plan->out_offset[p + 1] += plan->out_offset[p];
    for (size_t t = 0; t < n_candidate; ++t) {
        plan->density_pair[t] = candidate[t].density_pair;
        plan->eri[t] = candidate[t].eri;
    }
    if (report) {
        report->n_support_pair = n_pair;
        report->n_terms = (int64_t)n_candidate;
        report->n_shell_quartets = n_quartets;
        report->max_neighbors = max_neighbors;
        report->projected_support_only = 1;
        report->full_support_bound_available = 0;
        report->projected_action_abs_bound = 0.0;
        report->full_support_abs_bound = NAN;
    }
    *out = plan;
    plan = NULL;
    rc = AIM_OK;

done:
    if (report) {
        report->n_support_pair = n_pair;
        report->n_terms = (int64_t)n_candidate;
        report->n_shell_quartets = n_quartets;
        report->max_neighbors = max_neighbors;
        report->projected_support_only = 1;
        report->full_support_bound_available = 0;
        report->projected_action_abs_bound = 0.0;
        report->full_support_abs_bound = NAN;
    }
    if (plan) aim_ints_sparse_exchange_plan_destroy(plan);
    qints_sparse_pair_arrays_free(pair_cache, (size_t)n_pair);
    free(candidate);
    free(neighbors); free(offset); free(degree);
    aim_ints_destroy(core);
    return rc;
}

void aim_ints_sparse_exchange_plan_destroy(aim_ints_sparse_exchange_plan *plan)
{
    if (!plan) return;
    free(plan->out_offset);
    free(plan->density_pair);
    free(plan->eri);
    free(plan);
}

typedef struct qints_sparse_apply_job {
    const aim_ints_sparse_exchange_plan *plan;
    const double *D_pair;
    double *K_pair;
} qints_sparse_apply_job;

static void qints_sparse_apply_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_sparse_apply_job *job = (qints_sparse_apply_job *)arg;
    for (aim_int ip = begin; ip < end; ++ip) {
        int64_t p = (int64_t)ip;
        double sum = 0.0;
        for (int64_t t = job->plan->out_offset[p]; t < job->plan->out_offset[p + 1]; ++t)
            sum += job->plan->eri[t] * job->D_pair[job->plan->density_pair[t]];
        job->K_pair[p] = sum;
    }
}

int32_t aim_ints_sparse_exchange_apply(aim_ctx *ctx, const aim_ints_sparse_exchange_plan *plan,
                                       const double *D_pair, double *K_pair,
                                       aim_ints_sparse_exchange_report *report)
{
    if (!plan || !D_pair || !K_pair || D_pair == K_pair) return AIM_ERR_ARG;
    if (report) {
        report->n_support_pair = plan->n_pair;
        report->n_terms = plan->n_terms;
        report->n_shell_quartets = plan->n_shell_quartets;
        report->max_neighbors = plan->max_neighbors;
        report->projected_support_only = 1;
        report->full_support_bound_available = 0;
        report->projected_action_abs_bound = 0.0;
        report->full_support_abs_bound = NAN;
    }
    for (int64_t p = 0; p < plan->n_pair; ++p) {
        if (!isfinite(D_pair[p])) return AIM_ERR_ARG;
    }
    qints_sparse_apply_job job = {plan, D_pair, K_pair};
    aim_parallel_for(ctx, (aim_int)plan->n_pair, qints_sparse_apply_worker, &job);
    return AIM_OK;
}

/* -------------------------------------------------------------------------
 * External integral providers loaded at run time (never used unless the caller passes the table to
 * aim_ints_create_with_provider)
 * ------------------------------------------------------------------------- */

struct aim_ints_provider_dso {
    void *handle;
};

aim_ints_provider_dso *aim_ints_provider_load(
    const char *dso_path, const char *init_symbol, aim_ints_provider *provider_out, int32_t *status_out)
{
    int32_t rc = AIM_ERR_ARG;
    aim_ints_provider_dso *dso = NULL;
    if (dso_path && provider_out) {
        const char *sym = init_symbol ? init_symbol : "aim_ints_provider_init";
        aim_ints_provider_init_fn init = NULL;
        void *h = NULL;
        memset(provider_out, 0, sizeof(*provider_out));
        rc = AIM_ERR_IO;
#if defined(_WIN32)
        HMODULE m = LoadLibraryA(dso_path);
        h = (void *)m;
        if (m) {
            FARPROC f = GetProcAddress(m, sym);
            memcpy(&init, &f, sizeof(init));
        }
#elif !defined(AIM_DISABLE_DLOPEN)
        h = dlopen(dso_path, RTLD_NOW | RTLD_LOCAL);
        if (h) {
            void *f = dlsym(h, sym);
            memcpy(&init, &f, sizeof(init));
        }
#else
        (void)sym;
#endif
        if (h && !init) rc = AIM_ERR_PARSE;
        if (init) {
            rc = init(provider_out);
            if (rc == AIM_OK && provider_out->abi_version != AIM_INTS_PROVIDER_ABI) rc = AIM_ERR_ARG;
        }
        if (rc == AIM_OK) {
            dso = (aim_ints_provider_dso *)malloc(sizeof(*dso));
            if (dso) dso->handle = h;
            else rc = AIM_ERR_NOMEM;
        }
        if (!dso) {
            memset(provider_out, 0, sizeof(*provider_out));
#if defined(_WIN32)
            if (h) FreeLibrary((HMODULE)h);
#elif !defined(AIM_DISABLE_DLOPEN)
            if (h) dlclose(h);
#endif
        }
    }
    if (status_out) *status_out = rc;
    return dso;
}

void aim_ints_provider_unload(aim_ints_provider_dso *dso)
{
    if (!dso) return;
#if defined(_WIN32)
    if (dso->handle) FreeLibrary((HMODULE)dso->handle);
#elif !defined(AIM_DISABLE_DLOPEN)
    if (dso->handle) dlclose(dso->handle);
#endif
    free(dso);
}
