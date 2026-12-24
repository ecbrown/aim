/*
 * aim_wfx_4c_fast.c -- the fast, exact evaluation of the spinor-pair transition fields of a large four-component basis
 *
 * The 18 transition fields of aim_4c_pair_transition_fields (aim_4c_internal.h) are Hermitian n x n matrices of a point,
 * built from primitive-pair kernels K(x) = sum_tuv E R_tuv (Hermite expansion of a Gaussian product, Coulomb and |r|
 * kernels) and the spinor coefficients C. The generic path of aim_4c_pair_transition_fields_at, used when the basis
 * has more than 512 primitives, recomputes the R tensor of every ordered primitive pair and scatters the spinor
 * transform with scalar loops. Here:
 *
 *   plan (once, shared, read-only): the radial groups (centre, exponent), every unordered primitive pair of the blocks
 *     LL, SS and SL with its nonzero Hermite terms, the dense coefficient blocks [Re C | Im C];
 *   per point (one worker): chi, psi, the R tensors of ONE radial-group pair at a time (no radial cache; two
 *     buffers sized by the largest l_pair of the basis: 364 and 455 doubles for l_pair = 10), the dense kernel blocks, the
 *     spinor transform by aim_dgemm, the 18 matrices.
 *
 * Nothing is dropped: the products summed are the products of the generic path, up to floating-point reassociation.
 * The local sources (fields 0, 5, 6, 7) use the exactly Hermitian block formulas of the dense path; the current-type
 * matrices are computed in one orientation M and completed as M + M^+ (the other orientation of the generic loop is the
 * conjugate transpose). The Hermiticity and contraction gates of the caller are unchanged and run on the result.
 *
 * The second part of the file evaluates the same matrices in double-double arithmetic (aim_dd.h): a deterministic sample of the points
 * (a hash of the coordinates; AIM_4C_FIELD_DD, CONVENTIONS.md) is evaluated both ways and the difference is recorded, and a point that
 * is off by more than 1e-11 takes the DD values; the points within a radius of a nucleus can be evaluated in DD throughout. Counters
 * are per worker (slots) and summed after the workers have finished; the file has no system-layer code (CONVENTIONS 1.6).
 *
 * Plans of a state with the exact block structure of a Kramers-restricted Dirac calculation (two classes of spinors without a shared
 * coefficient row, every odd spinor the time-reversed partner of the even one before it; plan time, verified) take the "kr" path:
 * only the even spinors' blocks are multiplied and the other class blocks are read off by sign and conjugation, a quarter of the GEMM
 * work, the same matrices. The order-1 ownership jet of the zero-flux surface search has the same pairing as its only requirement.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"
#include "aim_dd.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Explicit, documented bounds of this engine (CONVENTIONS.md). They are not the per-worker radial cache
 * (AIM_4C_PAIR_RADIAL_WORKSPACE_MAX_BYTES) or the prepared-pair cache (AIM_4C_PAIR_PREPARE_MAX_BYTES), which are
 * not used here and not changed. */
#define AIM_4C_FAST_PLAN_MAX_BYTES (UINT64_C(256) * UINT64_C(1048576)) /* shared, read-only, built once per plan */
#define AIM_4C_FAST_WORK_MAX_BYTES (UINT64_C(192) * UINT64_C(1048576)) /* per worker */
#define AIM_4C_FAST_E_CAP ((AIM_MAX_PRIM_L + 1) * (AIM_MAX_PRIM_L + 1) * (2 * AIM_MAX_PRIM_L + 2))

enum { AIM_4C_FAST_LL = 0, AIM_4C_FAST_SS = 1, AIM_4C_FAST_SL = 2 };

/* Hermite terms of one pair: the product e = (E_x E_y) E_z and the layout indices of the R tensor entries that the
 * kernels need (i000, i100, i010 and, with +1, i001 / i011... of the tetrahedral layout of aim_tuv_idx). */
typedef struct aim_4c_fast_term16 {
    double e;
    uint16_t i000, i100, i010;
} aim_4c_fast_term16;

typedef struct aim_4c_fast_term24 {
    double e;
    uint16_t i000, i100, i010, i200, i110, i020;
} aim_4c_fast_term24;

typedef struct aim_4c_fast_pair {
    uint32_t term_beg;
    uint16_t row, col; /* LL, SS: row <= col, local indices of the class; SL: row = small, col = large */
    uint16_t n_terms;
    uint8_t block;
    uint8_t pad;
} aim_4c_fast_pair;

typedef struct aim_4c_fast_rgpair {
    double p;
    double P[3];
    int32_t lmax;    /* largest lpair of its pairs */
    int32_t lmax_sl; /* largest lpair of its SL pairs, -1 if it has none */
    uint32_t pair_beg, pair_end;
} aim_4c_fast_rgpair;

/* Counters: the points that the legacy engine refused and this one evaluated (a retry), and the double-double check. A worker updates only
 * its own slot (the plan has one per worker id of the integrator, plus slot 0 for the serial callers, which are never concurrent with
 * the workers), so no lock and no atomic is needed (the integrator's rule: mutable callback state lives in the workspace or in disjoint,
 * worker-indexed slots); the slots are summed after the workers have finished. */
typedef struct aim_4c_fast_stats {
    int64_t retries;
    int64_t points, points_in[3]; /* the points evaluated while the DD policy is on, and those within AIM_4C_FAST_POINT_RADII of a nucleus */
    int64_t dd_certified, dd_near, dd_primary, dd_failed, dd_replaced;
    double dd_worst_rel, dd_worst_gate, dd_worst_r;
    int32_t dd_worst_field;
} aim_4c_fast_stats;

#define AIM_4C_FAST_SLOTS 257 /* slot 0 and one per worker id 0..255 (a larger id shares the last slot) */
#define AIM_4C_FAST_POINT_RADII { 0.01, 0.03, 0.1 } /* bohr; the cost of DD-primary at a radius is 1 + 55 x (the fraction of points within it) */
/* a certified point whose double matrices differ from the DD ones by more than this, relative to max(1, the largest element), is replaced
 * by its DD values and counted (the double engine is accurate to 1e-14 of that scale; CONVENTIONS.md) */
#define AIM_4C_FAST_DD_TOL 1e-11

/* When the double-double evaluator runs (CONVENTIONS.md): mode 0 never, 1 certify (a deterministic sample of the points by a hash of
 * their coordinates: every rate_far-th, every rate_near-th within near_r of a nucleus), 2 primary (every point within near_r of a
 * nucleus is evaluated in DD, the others are certified at rate_far). */
typedef struct aim_4c_fast_dd_policy {
    int32_t mode;
    uint32_t rate_far, rate_near;
    double near_r;
    int32_t n_nuc;
    double *nuc;        /* [3 n_nuc] the nuclei */
    const char *reason; /* why the DD evaluator is not available, or NULL */
} aim_4c_fast_dd_policy;

struct aim_4c_fast_plan {
    aim_4c_fast_stats *slots; /* AIM_4C_FAST_SLOTS counter slots */
    const aim_wfx_4c_density *density;
    int32_t n, mL, mS;
    int32_t max_lpair;
    int32_t *l_prim, *s_prim; /* primitive index of each local index */
    size_t n_rgpair;
    aim_4c_fast_rgpair *rgp;
    size_t n_pairs;
    aim_4c_fast_pair *pairs;
    size_t n_t16, n_t24;
    aim_4c_fast_term16 *t16;
    aim_4c_fast_term24 *t24;
    double *cstack;       /* (2 mL + 2 mS) x 2n: rows [L0 | L1 | S2 | S3], each [Re C | Im C] */
    int32_t n_rg;         /* radial groups: exact (exponent, centre) among the active primitives */
    int32_t *rg_of_prim;  /* [n_prims] group of each primitive, -1 for an inactive one */
    int32_t *rg_rep;      /* [n_rg] a primitive of each group */
    struct aim_4c_fast_dd_plan *dd; /* the double-double data (aim_4c_fast_dd_enable), NULL when not built */
    aim_4c_fast_dd_policy dd_policy;
    /* the block-structured Kramers evaluation (aim_4c_fast_fields_at_kr), when the structure of the state allows it: kr is set when the
     * structure has been verified and used; kr_n[1..4] are the numbers of primitives of the types T1..T4, kr_x[c] the rows of the
     * type of comp c of the even spinors, [Re | Im] of n/2 columns each (kr_n[c + 1] x n) */
    int32_t kr;
    int32_t kr_n[5];
    double *kr_x[4];
    struct aim_4c_fast_jet *jet; /* the order-1 J0 log-density jet of the ownership traces, or NULL */
    uint64_t plan_bytes;
    uint64_t work_bytes;
};

struct aim_4c_fast_work {
    double *chi;             /* [m] */
    double *psi;             /* [4 x 2n]: component c = [Re(n) | Im(n)] */
    double *rc, *rk;         /* R tensors of the radial-group pair in flight */
    double *kll[4], *kss[4]; /* c0, Kd_x, Kd_y, Kd_z: mL x mL, mS x mS */
    double *ksl[10];         /* c0, Kd_x..z, Kh_xx, xy, xz, yy, yz, zz: mS x mL */
    double *zall;            /* (2 mL + 2 mS) x 2n */
    double *zs[2];           /* mS x 2n each */
    double *g;               /* 2n x 2n */
    double *mre[10], *mim[10]; /* current-type accumulators, n x n */
    struct aim_4c_fast_dd_work *dd; /* the double-double workspace of a plan that has DD data */
    aim_4c_fast_stats *stats;       /* this worker's counter slot of the plan (slot 0 until bound to a worker id) */
    /* kr evaluation (plans with pl->kr): kernel blocks by type, forward and back products, class blocks */
    double *kll_t[4][3], *kss_t[4][3], *ksl_t[10][4];
    double *kf[8], *kg[8];
    double *kblk[10][4][2];
};

/* Dirac alpha tables of the generic path: component c of the left spinor couples to component alpha_row[axis][c]
 * of the right one with the factor alpha_factor_re + i alpha_factor_im. */
static const int32_t aim_4c_fast_alpha_row[3][4] = {{3, 2, 1, 0}, {3, 2, 1, 0}, {2, 3, 0, 1}};
static const int8_t aim_4c_fast_alpha_re[3][4] = {{1, 1, 1, 1}, {0, 0, 0, 0}, {1, -1, 1, -1}};
static const int8_t aim_4c_fast_alpha_im[3][4] = {{0, 0, 0, 0}, {-1, 1, -1, 1}, {0, 0, 0, 0}};

/* The terms of the current-type fields: M[K; a] = -sum_{c in {2,3}} alpha_a(c) C_c^+ K_SL C_{d(a,c)}, K one of the ten SL
 * kernels (0 c0, 1..3 Kd_b, 4..9 Kh), accumulated with a sign into one of ten outputs. Outputs 0..2 u_a (fields 8..10),
 * 3 div (14), 4..6 curl (11..13), 7..9 retardation (15..17). The signs are those of the generic path: its derivative
 * kernel is -Kd_b, its Hessian kernel Kh = 0.5 sum E Rk. */
typedef struct aim_4c_fast_cterm {
    int8_t kernel, axis, out, scale;
} aim_4c_fast_cterm;

static const aim_4c_fast_cterm aim_4c_fast_cterms[] = {
    /* u_a = A[c0; a] */
    {0, 0, 0, 1}, {0, 1, 1, 1}, {0, 2, 2, 1},
    /* div = -sum_a A[Kd_a; a] */
    {1, 0, 3, -1}, {2, 1, 3, -1}, {3, 2, 3, -1},
    /* curl_x = -A[Kd_1; 2] + A[Kd_2; 1], curl_y = -A[Kd_2; 0] + A[Kd_0; 2], curl_z = -A[Kd_0; 1] + A[Kd_1; 0] */
    {2, 2, 4, -1}, {3, 1, 4, 1},
    {3, 0, 5, -1}, {1, 2, 5, 1},
    {1, 1, 6, -1}, {2, 0, 6, 1},
    /* ell_i = sum_a A[Kh_ia; a], Kh index of the symmetric 3 x 3: xx 4, xy 5, xz 6, yy 7, yz 8, zz 9 */
    {4, 0, 7, 1}, {5, 1, 7, 1}, {6, 2, 7, 1},
    {5, 0, 8, 1}, {7, 1, 8, 1}, {8, 2, 8, 1},
    {6, 0, 9, 1}, {8, 1, 9, 1}, {9, 2, 9, 1}
};
static const size_t aim_4c_fast_n_cterms = sizeof(aim_4c_fast_cterms) / sizeof(aim_4c_fast_cterms[0]);
static const int32_t aim_4c_fast_out_field[10] = {8, 9, 10, 14, 11, 12, 13, 15, 16, 17};

static size_t aim_4c_fast_e_offset(int32_t la, int32_t lb)
{
    const size_t nt = (size_t)la + (size_t)lb + 2u;
    return ((size_t)la * ((size_t)lb + 1u) + (size_t)lb) * nt;
}

static size_t aim_4c_fast_tuv_count(int32_t order)
{
    const size_t a = (size_t)order + 1u;
    return a * (a + 1u) * (a + 2u) / 6u;
}

/* index of the unordered radial-group pair (a <= b) among g groups */
static size_t aim_4c_fast_rg_index(size_t a, size_t b, size_t g)
{
    return a * g - (a * (a - 1u) / 2u) * (a > 0u ? 1u : 0u) + (b - a);
}

struct aim_4c_fast_dd_plan;
struct aim_4c_fast_dd_work;
static void aim_4c_fast_dd_plan_free(struct aim_4c_fast_dd_plan *dp);
struct aim_4c_fast_jet;
static void aim_4c_fast_jet_free(struct aim_4c_fast_jet *jp);
static void aim_4c_fast_dd_work_free(struct aim_4c_fast_dd_work *w);
static int32_t aim_4c_fast_dd_work_create(const struct aim_4c_fast_plan *pl, struct aim_4c_fast_dd_work **out);

AIM_INTERNAL void aim_4c_fast_plan_free(struct aim_4c_fast_plan *plan)
{
    if (!plan) return;
    free(plan->l_prim);
    free(plan->s_prim);
    free(plan->rgp);
    free(plan->pairs);
    free(plan->t16);
    free(plan->t24);
    free(plan->cstack);
    free(plan->rg_of_prim);
    free(plan->rg_rep);
    for (int c = 0; c < 4; ++c) free(plan->kr_x[c]);
    aim_4c_fast_jet_free(plan->jet);
    aim_4c_fast_dd_plan_free(plan->dd);
    free(plan->slots);
    free(plan->dd_policy.nuc);
    free(plan);
}

typedef struct aim_4c_fast_tmp_pair {
    uint32_t rg;
    uint16_t row, col;
    uint8_t block;
    int8_t lpair;
} aim_4c_fast_tmp_pair;

static int aim_4c_fast_grow(void **ptr, size_t *cap, size_t need, size_t elem)
{
    if (need <= *cap) return 1;
    size_t ncap = *cap ? *cap : 4096u;
    while (ncap < need) {
        if (ncap > SIZE_MAX / 2u) return 0;
        ncap *= 2u;
    }
    if (ncap > SIZE_MAX / elem) return 0;
    void *p = realloc(*ptr, ncap * elem);
    if (!p) return 0;
    *ptr = p;
    *cap = ncap;
    return 1;
}

/* The centre of the Gaussian product of two primitives, per axis. When the two centres coincide on an axis the product
 * centre IS that coordinate; the quotient (a ca + b cb) / (a + b) can differ from it by one unit in the last place, which is
 * 1e-10 of X = P - x at a point 1e-8 bohr from the nucleus, and makes the Hermite E coefficients that vanish by parity
 * non-zero at the 1e-17 level. The legacy engine carries that rounding; this one does not, so the two differ by it. */
static double aim_4c_fast_product_center(double alpha_a, double ca, double alpha_b, double cb, double p)
{
    if (ca == cb) return ca;
    return (alpha_a * ca + alpha_b * cb) / p;
}


/* ================================================================================================================== */
/* Block-structured, Kramers-paired evaluation of the same eighteen matrices ("kr").
 *
 * The spinor coefficients of a closed-shell Dirac state exported by a Kramers-restricted program have an exact structure: the spinors
 * of even index form one class A and those of odd index a second class B (no primitive-component row carries both), every odd
 * spinor is the time-reversed partner of the even one before it, C_{2k+1} = Theta C_{2k} with Theta(c0, c1, c2, c3) = (-conj c1,
 * conj c0, -conj c3, conj c2), and each primitive of the large class is a row of comp 0 for one class and of comp 1 for the other
 * (types T1 = (A, B), T2 = (B, A)), likewise for the small class (T3, T4). Then every product of the dense transform with the
 * odd spinors is a sign change or a complex conjugate of a product with the even spinors, and the zero blocks of C are skipped:
 * only the even spinors' blocks X_c (rows of the type of comp c) are multiplied, four class blocks AA, AB, BA, BB of each matrix
 * are read off four real products per family with the extraction rules
 *     X^+ F   : re = P00 + P11, im = P01 - P10       X^+ conj(F) : re = P00 - P11, im = -P01 - P10
 *     X^T F   : re = P00 - P11, im = P01 + P10       X^T conj(F) : re = P00 + P11, im = P10 - P01
 * (P = XR^T FR, the real product of the stacked [Re | Im] columns), and the GEMM work falls to about a quarter. Nothing is
 * approximated: the structure is verified at plan time (exact zeros, Kramers pairing with phase 1 bit for bit in every coefficient)
 * and the dense path is used when it does not hold. The same matrices as aim_4c_fast_fields_at, to floating-point reassociation. */
static const int aim_4c_fast_kr_pi[4] = {1, 0, 3, 2};
static const int aim_4c_fast_kr_sign[4] = {-1, 1, -1, 1};

/* type of each primitive (1..4), 0 when the structure does not hold; counts n_t in cnt[1..4] */
static int aim_4c_fast_kr_types(const aim_wfx_4c_density *d, const aim_4c_pair_transition_basis *basis, int8_t *ptype, int32_t cnt[5])
{
    const int32_t m = d->n_prims, n = d->n_active_spinors;
    if (n < 2 || (n & 1) != 0) return 0;
    memset(cnt, 0, 5u * sizeof(int32_t));
    for (int32_t mu = 0; mu < m; ++mu) {
        int sig[4];
        for (int c = 0; c < 4; ++c) {
            int ev = 0, od = 0;
            for (int32_t p = 0; p < n; ++p) {
                const size_t i = (((size_t)mu * 4u + (size_t)c) * (size_t)n) + (size_t)p;
                if (basis->coef_re[i] != 0.0 || basis->coef_im[i] != 0.0) { if (p & 1) od = 1; else ev = 1; }
            }
            sig[c] = ev && od ? 3 : ev ? 1 : od ? 2 : 0; /* 1 even only, 2 odd only */
        }
        ptype[mu] = 0;
        const uint8_t mask = basis->prim_comp_mask[mu];
        if (mask == 0u) continue;
        if (mask == 1u && sig[2] == 0 && sig[3] == 0) {
            if (sig[0] == 1 && sig[1] == 2) ptype[mu] = 1;
            else if (sig[0] == 2 && sig[1] == 1) ptype[mu] = 2;
        } else if (mask == 2u && sig[0] == 0 && sig[1] == 0) {
            if (sig[2] == 1 && sig[3] == 2) ptype[mu] = 3;
            else if (sig[2] == 2 && sig[3] == 1) ptype[mu] = 4;
        }
        if (ptype[mu] == 0) return 0;
        ++cnt[ptype[mu]];
    }
    return cnt[1] > 0 && cnt[2] > 0 && cnt[3] > 0 && cnt[4] > 0;
}

/* Kramers pairing with phase one, exactly: C_{mu c, 2k+1} = Theta(C_{mu, 2k}) in every coefficient, bit for bit (a coefficient of any
 * size that differs, however slightly, is a refusal and the dense path serves the state). A tolerance relative to the norm of a spinor
 * would admit relative errors of 1e-8 in the diffuse coefficients that sit next to core coefficients 1e6 times larger, so none is used;
 * the exports of Kramers-restricted programs (DIRAC: AuH, Au2, H2) pair exactly. The block structure of the primitives
 * (aim_4c_fast_kr_types) and the ownership jet (aim_4c_fast_jet_build_rows) both stand on this test. */
static int aim_4c_fast_kramers_exact(const aim_4c_pair_transition_basis *basis, int32_t m, int32_t n)
{
    static const int src[4] = {1, 0, 3, 2};
    static const double sgn[4] = {-1.0, 1.0, -1.0, 1.0};
    if (n < 2 || (n & 1) != 0) return 0;
    for (int32_t k = 0; k + 1 < n; k += 2) {
        int any = 0;
        for (int32_t mu = 0; mu < m; ++mu) {
            for (int c = 0; c < 4; ++c) {
                const size_t ip = (((size_t)mu * 4u + (size_t)src[c]) * (size_t)n) + (size_t)k;
                const size_t iq = (((size_t)mu * 4u + (size_t)c) * (size_t)n) + (size_t)(k + 1);
                const double tr = sgn[c] * basis->coef_re[ip], ti = -sgn[c] * basis->coef_im[ip]; /* Theta of the even spinor */
                if (!(basis->coef_re[iq] == tr && basis->coef_im[iq] == ti)) return 0; /* also refuses a NaN */
                if (tr != 0.0 || ti != 0.0) any = 1;
            }
        }
        if (!any) return 0; /* a pair of zero spinors */
    }
    return 1;
}

/* AIM_4C_FIELD_KRAMERS and AIM_4C_FIELD_JET: off (never), on or auto (whenever the exact structure is there, the default); any other
 * value is a refusal, as for AIM_4C_FIELD_ENGINE and AIM_4C_FIELD_DD. */
static int32_t aim_4c_fast_env_switch(const char *name, int *wanted)
{
    const char *env = getenv(name);
    *wanted = 1;
    if (!env || env[0] == '\0' || strcmp(env, "on") == 0 || strcmp(env, "auto") == 0) return AIM_OK;
    if (strcmp(env, "off") == 0) { *wanted = 0; return AIM_OK; }
    aim_error_detail_set("%s must be off, on or auto, not '%s'", name, env);
    return AIM_ERR_ARG;
}

AIM_INTERNAL int32_t aim_4c_fast_plan_build(
    const aim_wfx_4c_density *d, const aim_4c_pair_transition_basis *basis, struct aim_4c_fast_plan **plan_out)
{
    if (!d || !basis || !plan_out || *plan_out) return AIM_ERR_ARG;
    if (!d->terms || !basis->coef_re || !basis->coef_im || !basis->prim_comp_mask || d->n_prims <= 0 ||
        d->n_active_spinors <= 0 || basis->density != d || basis->n_prims != d->n_prims ||
        basis->n_spinors != d->n_active_spinors) return AIM_ERR_ARG;
    const int32_t m = d->n_prims, n = d->n_active_spinors;
    if (n > 8192 || m > 65535) return AIM_ERR_UNSUPPORTED;
    struct aim_4c_fast_plan *pl = (struct aim_4c_fast_plan *)calloc(1, sizeof(*pl));
    int32_t *cls = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    int32_t *loc = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    int32_t *rg = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    int32_t *rep = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    aim_4c_fast_tmp_pair *tmp = NULL;
    int8_t *ptype = NULL;
    size_t tmp_cap = 0u, ntmp = 0u;
    double *ex[3] = {NULL, NULL, NULL};
    size_t t16_cap = 0u, t24_cap = 0u;
    int32_t rc = AIM_OK;
    if (!pl || !cls || !loc || !rg || !rep) { rc = AIM_ERR_NOMEM; goto done; }
    pl->density = d;
    pl->n = n;
    pl->slots = (aim_4c_fast_stats *)calloc(AIM_4C_FAST_SLOTS, sizeof(*pl->slots));
    if (!pl->slots) { rc = AIM_ERR_NOMEM; goto done; }
    /* 1. classes and local indices; primitives without any coefficient are inactive. When the block structure of the spinor
     * coefficients holds (aim_4c_fast_kr_types, Kramers pairing with phase one) the local indices are ordered by type, so that
     * the rows of every class and component are contiguous. */
    int32_t mL = 0, mS = 0;
    ptype = (int8_t *)calloc((size_t)m, 1u);
    int32_t tcnt[5] = {0, 0, 0, 0, 0};
    int kr_wanted = 1;
    if (aim_4c_fast_env_switch("AIM_4C_FIELD_KRAMERS", &kr_wanted) != AIM_OK) { rc = AIM_ERR_ARG; goto done; }
    int kr_ok = ptype && kr_wanted && aim_4c_fast_kr_types(d, basis, ptype, tcnt) && aim_4c_fast_kramers_exact(basis, m, n);
    for (int32_t mu = 0; mu < m; ++mu) {
        const uint8_t mask = basis->prim_comp_mask[mu];
        if (mask == 1u) { cls[mu] = 0; loc[mu] = mL++; }
        else if (mask == 2u) { cls[mu] = 1; loc[mu] = mS++; }
        else if (mask == 0u) { cls[mu] = -1; loc[mu] = -1; }
        else { rc = AIM_ERR_UNSUPPORTED; goto done; } /* a primitive that carries both classes */
    }
    if (mL <= 0 || mS <= 0) { rc = AIM_ERR_UNSUPPORTED; goto done; }
    if (kr_ok && (tcnt[1] + tcnt[2] != mL || tcnt[3] + tcnt[4] != mS)) kr_ok = 0;
    if (kr_ok) {
        int32_t pos[5] = {0, 0, 0, 0, 0};
        for (int32_t mu = 0; mu < m; ++mu) {
            const int t = ptype[mu];
            if (t == 1) loc[mu] = pos[1]++;
            else if (t == 2) loc[mu] = tcnt[1] + pos[2]++;
            else if (t == 3) loc[mu] = pos[3]++;
            else if (t == 4) loc[mu] = tcnt[3] + pos[4]++;
        }
    }
    pl->mL = mL;
    pl->mS = mS;
    {   /* the per-worker bytes depend on mL, mS, n alone: refuse before the pair tables are built */
        const uint64_t dm = (uint64_t)mL, ds = (uint64_t)mS, nn = (uint64_t)n;
        const uint64_t early = ((uint64_t)m + 8u * nn + 4u * dm * dm + 4u * ds * ds + 10u * ds * dm + (2u * dm + 2u * ds) * 2u * nn +
                                2u * ds * 2u * nn + 4u * nn * nn + 20u * nn * nn) * sizeof(double);
        if (early > AIM_4C_FAST_WORK_MAX_BYTES) {
            aim_error_detail_set("the fast four-component field engine needs at least %.1f MiB per worker, above its limit of %.0f MiB",
                                 (double)early / 1048576.0, (double)AIM_4C_FAST_WORK_MAX_BYTES / 1048576.0);
            rc = AIM_ERR_UNSUPPORTED;
            goto done;
        }
    }
    pl->l_prim = (int32_t *)malloc((size_t)mL * sizeof(int32_t));
    pl->s_prim = (int32_t *)malloc((size_t)mS * sizeof(int32_t));
    if (!pl->l_prim || !pl->s_prim) { rc = AIM_ERR_NOMEM; goto done; }
    for (int32_t mu = 0; mu < m; ++mu) {
        if (cls[mu] == 0) pl->l_prim[loc[mu]] = mu;
        else if (cls[mu] == 1) pl->s_prim[loc[mu]] = mu;
    }
    /* 2. radial groups: exact (centre, exponent) */
    int32_t n_rg = 0;
    for (int32_t mu = 0; mu < m; ++mu) {
        rg[mu] = -1;
        if (cls[mu] < 0) continue;
        const aim_prim_term *t = &d->terms[mu];
        int32_t found = n_rg;
        for (int32_t g = 0; g < n_rg; ++g) {
            const aim_prim_term *s = &d->terms[rep[g]];
            if (memcmp(&s->alpha, &t->alpha, sizeof(t->alpha)) == 0 && memcmp(s->center, t->center, sizeof(t->center)) == 0) {
                found = g;
                break;
            }
        }
        if (found == n_rg) rep[n_rg++] = mu;
        rg[mu] = found;
    }
    const size_t G = (size_t)n_rg;
    if (G == 0u || G > 4096u) { rc = AIM_ERR_UNSUPPORTED; goto done; }
    pl->n_rg = n_rg;
    pl->rg_of_prim = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    pl->rg_rep = (int32_t *)malloc((size_t)n_rg * sizeof(int32_t));
    if (!pl->rg_of_prim || !pl->rg_rep) { rc = AIM_ERR_NOMEM; goto done; }
    memcpy(pl->rg_of_prim, rg, (size_t)m * sizeof(int32_t));
    memcpy(pl->rg_rep, rep, (size_t)n_rg * sizeof(int32_t));
    pl->n_rgpair = G * (G + 1u) / 2u;
    pl->rgp = (aim_4c_fast_rgpair *)calloc(pl->n_rgpair, sizeof(*pl->rgp));
    if (!pl->rgp) { rc = AIM_ERR_NOMEM; goto done; }
    for (size_t k = 0; k < pl->n_rgpair; ++k) { pl->rgp[k].lmax = -1; pl->rgp[k].lmax_sl = -1; }
    /* 3. every unordered pair of the three blocks, with its radial-group pair and lpair */
#define AIM_4C_FAST_PUSH(RG, ROW, COL, BLK, LP) do { \
        if ((ntmp + 1u) > AIM_4C_FAST_PLAN_MAX_BYTES / (sizeof(*tmp) + sizeof(aim_4c_fast_pair))) { \
            aim_error_detail_set("the fast four-component field engine has more primitive pairs than its shared plan of %.0f MiB can hold", \
                                 (double)AIM_4C_FAST_PLAN_MAX_BYTES / 1048576.0); \
            rc = AIM_ERR_UNSUPPORTED; goto done; } \
        if (!aim_4c_fast_grow((void **)&tmp, &tmp_cap, ntmp + 1u, sizeof(*tmp))) { rc = AIM_ERR_NOMEM; goto done; } \
        tmp[ntmp].rg = (uint32_t)(RG); tmp[ntmp].row = (uint16_t)(ROW); tmp[ntmp].col = (uint16_t)(COL); \
        tmp[ntmp].block = (uint8_t)(BLK); tmp[ntmp].lpair = (int8_t)(LP); ++ntmp; } while (0)
    int32_t max_lpair = 0;
    for (int32_t blk = 0; blk < 3; ++blk) {
        const int32_t nr = blk == AIM_4C_FAST_LL ? mL : mS;
        const int32_t nc = blk == AIM_4C_FAST_SS ? mS : (blk == AIM_4C_FAST_LL ? mL : mL);
        const int32_t *rp = blk == AIM_4C_FAST_LL ? pl->l_prim : pl->s_prim;
        const int32_t *cp = blk == AIM_4C_FAST_SS ? pl->s_prim : pl->l_prim;
        for (int32_t i = 0; i < nr; ++i) {
            const int32_t j0 = blk == AIM_4C_FAST_SL ? 0 : i;
            for (int32_t j = j0; j < nc; ++j) {
                const aim_prim_term *ta = &d->terms[rp[i]], *tb = &d->terms[cp[j]];
                int32_t lp = 0;
                for (int k = 0; k < 3; ++k) {
                    if (ta->exp_xyz[k] < 0 || tb->exp_xyz[k] < 0 || ta->exp_xyz[k] > AIM_MAX_PRIM_L ||
                        tb->exp_xyz[k] > AIM_MAX_PRIM_L) { rc = AIM_ERR_RANGE; goto done; }
                    lp += ta->exp_xyz[k] + tb->exp_xyz[k];
                }
                if (lp + 2 > AIM_MAX_LPAIR + 1 || lp > 120) { rc = AIM_ERR_RANGE; goto done; }
                const size_t ga = (size_t)(rg[rp[i]] < rg[cp[j]] ? rg[rp[i]] : rg[cp[j]]);
                const size_t gb = (size_t)(rg[rp[i]] < rg[cp[j]] ? rg[cp[j]] : rg[rp[i]]);
                const size_t id = aim_4c_fast_rg_index(ga, gb, G);
                aim_4c_fast_rgpair *g = &pl->rgp[id];
                if (lp > g->lmax) g->lmax = lp;
                if (blk == AIM_4C_FAST_SL && lp > g->lmax_sl) g->lmax_sl = lp;
                if (lp > max_lpair) max_lpair = lp;
                ++g->pair_end; /* count, turned into offsets below */
                AIM_4C_FAST_PUSH(id, i, j, blk, lp);
            }
        }
    }
#undef AIM_4C_FAST_PUSH
    pl->max_lpair = max_lpair;
    pl->n_pairs = ntmp;
    /* offsets by counting sort over the radial-group pairs */
    {
        uint32_t cursor = 0u;
        for (size_t k = 0; k < pl->n_rgpair; ++k) {
            const uint32_t cnt = pl->rgp[k].pair_end;
            pl->rgp[k].pair_beg = cursor;
            pl->rgp[k].pair_end = cursor;
            cursor += cnt;
        }
        if (cursor != ntmp || ntmp > (size_t)UINT32_MAX) { rc = AIM_ERR_RANGE; goto done; }
    }
    pl->pairs = (aim_4c_fast_pair *)calloc(ntmp ? ntmp : 1u, sizeof(*pl->pairs));
    if (!pl->pairs) { rc = AIM_ERR_NOMEM; goto done; }
    /* 4. fill the pair entries in radial-group order, generate each pair's Hermite terms once */
    for (int k = 0; k < 3; ++k) {
        ex[k] = (double *)malloc((size_t)AIM_4C_FAST_E_CAP * sizeof(double));
        if (!ex[k]) { rc = AIM_ERR_NOMEM; goto done; }
    }
    /* radial-group pair data p, P (identical for every pair of the group, in either order of the two primitives) */
    for (size_t a = 0; a < G; ++a) {
        for (size_t b = a; b < G; ++b) {
            aim_4c_fast_rgpair *g = &pl->rgp[aim_4c_fast_rg_index(a, b, G)];
            const aim_prim_term *ta = &d->terms[rep[a]], *tb = &d->terms[rep[b]];
            g->p = ta->alpha + tb->alpha;
            if (!(g->p > 0.0) || !isfinite(g->p)) { rc = AIM_ERR_RANGE; goto done; }
            for (int k = 0; k < 3; ++k) {
                g->P[k] = aim_4c_fast_product_center(ta->alpha, ta->center[k], tb->alpha, tb->center[k], g->p);
                if (!isfinite(g->P[k])) { rc = AIM_ERR_RANGE; goto done; }
            }
        }
    }
    for (size_t t = 0; t < ntmp; ++t) {
        aim_4c_fast_rgpair *g = &pl->rgp[tmp[t].rg];
        aim_4c_fast_pair *pe = &pl->pairs[g->pair_end++];
        const int32_t blk = tmp[t].block;
        const int32_t mu = blk == AIM_4C_FAST_LL ? pl->l_prim[tmp[t].row] : pl->s_prim[tmp[t].row];
        const int32_t nu = blk == AIM_4C_FAST_SS ? pl->s_prim[tmp[t].col] : pl->l_prim[tmp[t].col];
        const aim_prim_term *ta = &d->terms[mu], *tb = &d->terms[nu];
        const double p = ta->alpha + tb->alpha;
        const double reduced = ta->alpha * tb->alpha / p;
        double P[3], ab2 = 0.0;
        for (int k = 0; k < 3; ++k) {
            const double ab = ta->center[k] - tb->center[k];
            ab2 += ab * ab;
            P[k] = aim_4c_fast_product_center(ta->alpha, ta->center[k], tb->alpha, tb->center[k], p);
        }
        const double kab = exp(-reduced * ab2);
        if (!isfinite(kab)) { rc = AIM_ERR_RANGE; goto done; }
        int32_t deg[3];
        size_t off[3];
        for (int k = 0; k < 3; ++k) {
            const int32_t la = ta->exp_xyz[k], lb = tb->exp_xyz[k];
            const size_t need = ((size_t)la + 1u) * ((size_t)lb + 1u) * ((size_t)la + (size_t)lb + 2u);
            if (need > (size_t)AIM_4C_FAST_E_CAP) { rc = AIM_ERR_RANGE; goto done; }
            aim_md_1d_gen_dyn(la, lb, p, P[k] - ta->center[k], P[k] - tb->center[k], k == 0 ? kab : 1.0, ex[k]);
            deg[k] = la + lb;
            off[k] = aim_4c_fast_e_offset(la, lb);
        }
        pe->row = tmp[t].row;
        pe->col = tmp[t].col;
        pe->block = (uint8_t)blk;
        const int32_t is_sl = blk == AIM_4C_FAST_SL;
        const size_t beg = is_sl ? pl->n_t24 : pl->n_t16;
        size_t cnt = 0u;
        for (int32_t tt = 0; tt <= deg[0]; ++tt) {
            const double e_x = ex[0][off[0] + (size_t)tt];
            if (e_x == 0.0) continue;
            for (int32_t uu = 0; uu <= deg[1]; ++uu) {
                const double exy = e_x * ex[1][off[1] + (size_t)uu];
                if (exy == 0.0) continue;
                for (int32_t vv = 0; vv <= deg[2]; ++vv) {
                    const double ev = exy * ex[2][off[2] + (size_t)vv];
                    if (ev == 0.0) continue;
                    const int32_t rem = uu + vv, s = tt + rem;
                    const int32_t d1 = ((s + 1) * (s + 2)) >> 1, d2 = ((s + 2) * (s + 3)) >> 1;
                    const int32_t i000 = aim_tuv_idx(tt, uu, vv);
                    const int32_t i100 = i000 + d1;
                    const int32_t i010 = i100 + rem + 1;
                    const int32_t i200 = i100 + d2;
                    const int32_t i110 = i010 + d2;
                    const int32_t i020 = i110 + rem + 2;
                    if (i020 + 2 > (int32_t)UINT16_MAX) { rc = AIM_ERR_RANGE; goto done; }
                    if ((uint64_t)pl->n_t16 * sizeof(aim_4c_fast_term16) + (uint64_t)pl->n_t24 * sizeof(aim_4c_fast_term24) +
                        (uint64_t)pl->n_pairs * sizeof(aim_4c_fast_pair) > AIM_4C_FAST_PLAN_MAX_BYTES) {
                        aim_error_detail_set("the Hermite terms of the fast four-component field engine exceed its shared plan of %.0f MiB",
                                             (double)AIM_4C_FAST_PLAN_MAX_BYTES / 1048576.0);
                        rc = AIM_ERR_UNSUPPORTED;
                        goto done;
                    }
                    if (is_sl) {
                        if (!aim_4c_fast_grow((void **)&pl->t24, &t24_cap, pl->n_t24 + 1u, sizeof(*pl->t24))) { rc = AIM_ERR_NOMEM; goto done; }
                        aim_4c_fast_term24 *tm = &pl->t24[pl->n_t24++];
                        tm->e = ev; tm->i000 = (uint16_t)i000; tm->i100 = (uint16_t)i100; tm->i010 = (uint16_t)i010;
                        tm->i200 = (uint16_t)i200; tm->i110 = (uint16_t)i110; tm->i020 = (uint16_t)i020;
                    } else {
                        if (!aim_4c_fast_grow((void **)&pl->t16, &t16_cap, pl->n_t16 + 1u, sizeof(*pl->t16))) { rc = AIM_ERR_NOMEM; goto done; }
                        aim_4c_fast_term16 *tm = &pl->t16[pl->n_t16++];
                        tm->e = ev; tm->i000 = (uint16_t)i000; tm->i100 = (uint16_t)i100; tm->i010 = (uint16_t)i010;
                    }
                    ++cnt;
                }
            }
        }
        if (cnt > UINT16_MAX || beg > (size_t)UINT32_MAX) { rc = AIM_ERR_RANGE; goto done; }
        pe->term_beg = (uint32_t)beg;
        pe->n_terms = (uint16_t)cnt;
    }
    /* the term tables as large as they are, not as the doubling left them (the bounds count what is held) */
    if (pl->n_t16 > 0u) { void *q = realloc(pl->t16, pl->n_t16 * sizeof(*pl->t16)); if (q) pl->t16 = (aim_4c_fast_term16 *)q; }
    if (pl->n_t24 > 0u) { void *q = realloc(pl->t24, pl->n_t24 * sizeof(*pl->t24)); if (q) pl->t24 = (aim_4c_fast_term24 *)q; }
    /* 5. dense coefficient blocks, row-stacked [L0 | L1 | S2 | S3], each row [Re C_{mu c .} | Im C_{mu c .}] */
    {
        const size_t n2 = 2u * (size_t)n;
        const size_t rows = 2u * (size_t)mL + 2u * (size_t)mS;
        pl->cstack = (double *)calloc(rows * n2, sizeof(double));
        if (!pl->cstack) { rc = AIM_ERR_NOMEM; goto done; }
        for (int32_t c = 0; c < 4; ++c) {
            const int32_t is_s = c >= 2;
            const int32_t cnt = is_s ? mS : mL;
            const int32_t *prim = is_s ? pl->s_prim : pl->l_prim;
            const size_t base = c == 0 ? 0u : c == 1 ? (size_t)mL : c == 2 ? 2u * (size_t)mL : 2u * (size_t)mL + (size_t)mS;
            for (int32_t i = 0; i < cnt; ++i) {
                double *row = pl->cstack + (base + (size_t)i) * n2;
                for (int32_t q = 0; q < n; ++q) {
                    const size_t idx = (((size_t)prim[i] * 4u + (size_t)c) * (size_t)n) + (size_t)q;
                    row[q] = basis->coef_re[idx];
                    row[(size_t)n + (size_t)q] = basis->coef_im[idx];
                }
            }
        }
    }
    if (kr_ok) {
        const size_t h = (size_t)n / 2u, nsz = (size_t)n;
        for (int c = 0; c < 4; ++c) {
            const size_t nc = (size_t)tcnt[c + 1];
            pl->kr_x[c] = (double *)calloc(nc * nsz, sizeof(double));
            if (!pl->kr_x[c]) { rc = AIM_ERR_NOMEM; goto done; }
            const int32_t *prim = c < 2 ? pl->l_prim : pl->s_prim;
            const size_t base = (c == 1) ? (size_t)tcnt[1] : (c == 3) ? (size_t)tcnt[3] : 0u;
            for (size_t i = 0; i < nc; ++i) {
                const int32_t mu = prim[base + i];
                for (size_t k = 0; k < h; ++k) {
                    const size_t idx = (((size_t)mu * 4u + (size_t)c) * nsz) + 2u * k;
                    pl->kr_x[c][i * nsz + k] = basis->coef_re[idx];
                    pl->kr_x[c][i * nsz + h + k] = basis->coef_im[idx];
                }
            }
        }
        memcpy(pl->kr_n, tcnt, sizeof(tcnt));
        pl->kr = 1;
    }
    /* 6. memory accounting against the two documented bounds */
    pl->plan_bytes = (uint64_t)sizeof(*pl) + (uint64_t)pl->n_rgpair * sizeof(aim_4c_fast_rgpair) +
        (uint64_t)pl->n_pairs * sizeof(aim_4c_fast_pair) + (uint64_t)pl->n_t16 * sizeof(aim_4c_fast_term16) +
        (uint64_t)pl->n_t24 * sizeof(aim_4c_fast_term24) +
        (uint64_t)(2u * (size_t)mL + 2u * (size_t)mS) * 2u * (uint64_t)n * sizeof(double) +
        (uint64_t)(mL + mS) * sizeof(int32_t);
    if (pl->kr) {
        /* the operand blocks of the even spinors, (mL + mS) x n doubles, are shared as well: they are counted, and dropped (the dense path
         * then serves the state) when the plan would exceed its bound with them */
        const uint64_t kr_x_bytes = (uint64_t)(mL + mS) * (uint64_t)n * sizeof(double);
        if (pl->plan_bytes + kr_x_bytes > AIM_4C_FAST_PLAN_MAX_BYTES) {
            for (int c = 0; c < 4; ++c) { free(pl->kr_x[c]); pl->kr_x[c] = NULL; }
            pl->kr = 0;
        } else {
            pl->plan_bytes += kr_x_bytes;
        }
    }
    {
        const uint64_t dm = (uint64_t)mL, ds = (uint64_t)mS, nn = (uint64_t)n;
        if (pl->kr) {
            /* K blocks by type (K11 K22 K12 and K33 K44 K34 per charge kernel, four blocks per SL kernel: less than the dense
             * blocks), 8 forward and 8 back products, the class blocks of ten outputs */
            const uint64_t n1 = (uint64_t)pl->kr_n[1], n2 = (uint64_t)pl->kr_n[2], n3 = (uint64_t)pl->kr_n[3], n4 = (uint64_t)pl->kr_n[4];
            const uint64_t kdoubles = 4u * (n1 * n1 + n2 * n2 + n1 * n2 + n3 * n3 + n4 * n4 + n3 * n4) + 10u * ds * dm;
            const uint64_t nmax = n1 > n2 ? (n1 > n3 ? (n1 > n4 ? n1 : n4) : (n3 > n4 ? n3 : n4)) : (n2 > n3 ? (n2 > n4 ? n2 : n4) : (n3 > n4 ? n3 : n4));
            pl->work_bytes = ((uint64_t)m + 8u * nn + 2u * (uint64_t)aim_4c_fast_tuv_count(max_lpair + 3) + kdoubles +
                              8u * nmax * nn + 8u * nn * nn + 10u * 4u * 2u * (nn / 2u) * (nn / 2u) + 4u * nn * nn) * sizeof(double);
        } else {
            pl->work_bytes = ((uint64_t)m + 8u * nn + 2u * (uint64_t)aim_4c_fast_tuv_count(max_lpair + 3) +
                              4u * dm * dm + 4u * ds * ds + 10u * ds * dm + (2u * dm + 2u * ds) * 2u * nn + 2u * ds * 2u * nn +
                              4u * nn * nn + 20u * nn * nn) * sizeof(double);
        }
    }
    if (pl->plan_bytes > AIM_4C_FAST_PLAN_MAX_BYTES || pl->work_bytes > AIM_4C_FAST_WORK_MAX_BYTES) {
        aim_error_detail_set("the fast four-component field engine needs %.1f MiB shared and %.1f MiB per worker, "
                             "above its limits of %.0f and %.0f MiB",
                             (double)pl->plan_bytes / 1048576.0, (double)pl->work_bytes / 1048576.0,
                             (double)AIM_4C_FAST_PLAN_MAX_BYTES / 1048576.0, (double)AIM_4C_FAST_WORK_MAX_BYTES / 1048576.0);
        rc = AIM_ERR_UNSUPPORTED;
        goto done;
    }
    *plan_out = pl;
    pl = NULL;
done:
    for (int k = 0; k < 3; ++k) free(ex[k]);
    free(tmp);
    free(cls);
    free(loc);
    free(rg);
    free(rep);
    free(ptype);
    aim_4c_fast_plan_free(pl);
    return rc;
}

static void aim_4c_fast_kr_free(struct aim_4c_fast_work *w);
static int32_t aim_4c_fast_kr_alloc(const struct aim_4c_fast_plan *pl, struct aim_4c_fast_work *w);

AIM_INTERNAL void aim_4c_fast_work_free(struct aim_4c_fast_work *w)
{
    if (!w) return;
    aim_4c_fast_kr_free(w);
    free(w->chi);
    free(w->psi);
    free(w->rc);
    free(w->rk);
    for (int k = 0; k < 4; ++k) { free(w->kll[k]); free(w->kss[k]); }
    for (int k = 0; k < 10; ++k) { free(w->ksl[k]); free(w->mre[k]); free(w->mim[k]); }
    free(w->zall);
    free(w->zs[0]);
    free(w->zs[1]);
    free(w->g);
    aim_4c_fast_dd_work_free(w->dd);
    free(w);
}

AIM_INTERNAL int32_t aim_4c_fast_work_create(const struct aim_4c_fast_plan *pl, struct aim_4c_fast_work **out)
{
    if (!pl || !out || *out) return AIM_ERR_ARG;
    struct aim_4c_fast_work *w = (struct aim_4c_fast_work *)calloc(1, sizeof(*w));
    if (!w) return AIM_ERR_NOMEM;
    const size_t mL = (size_t)pl->mL, mS = (size_t)pl->mS, n = (size_t)pl->n, n2 = 2u * n, nn = n * n;
    const size_t m = (size_t)pl->density->n_prims;
    const size_t rc_n = aim_4c_fast_tuv_count(pl->max_lpair + 1), rk_n = aim_4c_fast_tuv_count(pl->max_lpair + 2);
    int ok = 1;
    w->chi = (double *)calloc(m, sizeof(double));
    w->psi = (double *)calloc(4u * n2, sizeof(double));
    w->rc = (double *)calloc(rc_n + 8u, sizeof(double));
    w->rk = (double *)calloc(rk_n + 8u, sizeof(double));
    ok = w->chi && w->psi && w->rc && w->rk;
    if (pl->kr) {
        if (ok && aim_4c_fast_kr_alloc(pl, w) != AIM_OK) ok = 0;
    } else {
        w->zall = (double *)calloc((2u * mL + 2u * mS) * n2, sizeof(double));
        w->zs[0] = (double *)calloc(mS * n2, sizeof(double));
        w->zs[1] = (double *)calloc(mS * n2, sizeof(double));
        w->g = (double *)calloc(n2 * n2, sizeof(double));
        ok = ok && w->zall && w->zs[0] && w->zs[1] && w->g;
        for (int k = 0; k < 4 && ok; ++k) {
            w->kll[k] = (double *)calloc(mL * mL, sizeof(double));
            w->kss[k] = (double *)calloc(mS * mS, sizeof(double));
            ok = w->kll[k] && w->kss[k];
        }
        for (int k = 0; k < 10 && ok; ++k) {
            w->ksl[k] = (double *)calloc(mS * mL, sizeof(double));
            w->mre[k] = (double *)calloc(nn, sizeof(double));
            w->mim[k] = (double *)calloc(nn, sizeof(double));
            ok = w->ksl[k] && w->mre[k] && w->mim[k];
        }
    }
    if (!ok) { aim_4c_fast_work_free(w); return AIM_ERR_NOMEM; }
    if (pl->dd) {
        const int32_t rc = aim_4c_fast_dd_work_create(pl, &w->dd);
        if (rc != AIM_OK) { aim_4c_fast_work_free(w); return rc; }
    }
    w->stats = pl->slots;
    *out = w;
    return AIM_OK;
}

/* Give a worker's workspace its own counter slot (worker ids of the integrator, 0-based). */
AIM_INTERNAL void aim_4c_fast_work_bind(struct aim_4c_fast_work *w, const struct aim_4c_fast_plan *pl, int32_t worker_id)
{
    if (!w || !pl || !pl->slots) return;
    int32_t slot = worker_id + 1;
    if (slot < 1) slot = 1;
    if (slot > AIM_4C_FAST_SLOTS - 1) slot = AIM_4C_FAST_SLOTS - 1;
    w->stats = pl->slots + slot;
}

/* chi_mu(x) as the generic path evaluates it: one exponential per (centre, exponent) of a shell, same underflow semantics. */
static int32_t aim_4c_fast_prim_values(const aim_wfx_4c_density *d, const double xyz[3], double *prim_val)
{
    if (d->shell_off && d->n_shells > 0) {
        int have_prev_env = 0;
        double prev_cx = 0.0, prev_cy = 0.0, prev_cz = 0.0, prev_a = 0.0;
        double prev_dx = 0.0, prev_dy = 0.0, prev_dz = 0.0, prev_env = 0.0;
        for (int32_t sh = 0; sh < d->n_shells; ++sh) {
            const size_t sb = d->shell_off[sh];
            const size_t se = d->shell_off[sh + 1u];
            if (sb >= se) continue;
            const aim_prim_term *rep = &d->terms[sb];
            double dx, dy, dz, e_env;
            if (have_prev_env && rep->alpha == prev_a && rep->center[0] == prev_cx && rep->center[1] == prev_cy &&
                rep->center[2] == prev_cz) {
                dx = prev_dx; dy = prev_dy; dz = prev_dz; e_env = prev_env;
            } else {
                dx = xyz[0] - rep->center[0];
                dy = xyz[1] - rep->center[1];
                dz = xyz[2] - rep->center[2];
                const double r2 = dx * dx + dy * dy + dz * dz;
                e_env = exp(-rep->alpha * r2);
                prev_cx = rep->center[0]; prev_cy = rep->center[1]; prev_cz = rep->center[2];
                prev_a = rep->alpha;
                prev_dx = dx; prev_dy = dy; prev_dz = dz; prev_env = e_env;
                have_prev_env = 1;
            }
            for (size_t mu = sb; mu < se; ++mu) {
                const aim_prim_term *term = &d->terms[mu];
                double pv;
                if (term->alpha == rep->alpha && term->center[0] == rep->center[0] && term->center[1] == rep->center[1] &&
                    term->center[2] == rep->center[2]) {
                    pv = e_env;
                    for (int32_t p = 0; p < term->exp_xyz[0]; ++p) pv *= dx;
                    for (int32_t p = 0; p < term->exp_xyz[1]; ++p) pv *= dy;
                    for (int32_t p = 0; p < term->exp_xyz[2]; ++p) pv *= dz;
                } else {
                    const double x0 = xyz[0] - term->center[0], x1 = xyz[1] - term->center[1], x2 = xyz[2] - term->center[2];
                    pv = exp(-term->alpha * (x0 * x0 + x1 * x1 + x2 * x2));
                    for (int32_t p = 0; p < term->exp_xyz[0]; ++p) pv *= x0;
                    for (int32_t p = 0; p < term->exp_xyz[1]; ++p) pv *= x1;
                    for (int32_t p = 0; p < term->exp_xyz[2]; ++p) pv *= x2;
                }
                if (!isfinite(pv)) return AIM_ERR_RANGE;
                prim_val[mu] = pv;
            }
        }
    } else {
        for (int32_t mu = 0; mu < d->n_prims; ++mu) {
            const aim_prim_term *term = &d->terms[mu];
            const double x0 = xyz[0] - term->center[0], x1 = xyz[1] - term->center[1], x2 = xyz[2] - term->center[2];
            double pv = exp(-term->alpha * (x0 * x0 + x1 * x1 + x2 * x2));
            for (int32_t p = 0; p < term->exp_xyz[0]; ++p) pv *= x0;
            for (int32_t p = 0; p < term->exp_xyz[1]; ++p) pv *= x1;
            for (int32_t p = 0; p < term->exp_xyz[2]; ++p) pv *= x2;
            if (!isfinite(pv)) return AIM_ERR_RANGE;
            prim_val[mu] = pv;
        }
    }
    return AIM_OK;
}

/* The R tensors of one radial-group pair: Coulomb seeds to order lmax + 1, |r|-kernel seeds to order lmax_sl + 2, with the
 * seeds of aim_4c_pair_primitive_radial_ext. */
static int32_t aim_4c_fast_radial(const aim_4c_fast_rgpair *g, const double xyz[3], double *rc, double *rk)
{
    const double X[3] = {g->P[0] - xyz[0], g->P[1] - xyz[1], g->P[2] - xyz[2]};
    const double T = g->p * (X[0] * X[0] + X[1] * X[1] + X[2] * X[2]);
    if (!isfinite(T)) return AIM_ERR_RANGE;
    const int32_t l_c = g->lmax + 1;
    const int32_t l_k = g->lmax_sl >= 0 ? g->lmax_sl + 2 : 0;
    const int32_t l_b = l_k > l_c ? l_k : l_c;
    double boys[AIM_MAX_LPAIR + 4], seed[AIM_MAX_LPAIR + 4];
    aim_boys_vec(l_b, T, boys);
    {
        double m2p = 1.0;
        const double pref_c = AIM_TWO_PI / g->p;
        for (int32_t k = 0; k <= l_c; ++k) {
            seed[k] = pref_c * m2p * boys[k];
            m2p *= -2.0 * g->p;
        }
        aim_hermite_seeded_R(l_c, X[0], X[1], X[2], seed, rc);
    }
    if (g->lmax_sl >= 0) {
        const double pref_r = -AIM_PI / (g->p * g->p);
        seed[0] = pref_r * (-((2.0 * T + 1.0) * boys[0] + exp(-T)));
        double m2pk = -2.0 * g->p;
        for (int32_t k = 1; k <= l_k; ++k) {
            seed[k] = pref_r * m2pk * (boys[k - 1] - boys[k]);
            m2pk *= -2.0 * g->p;
        }
        aim_hermite_seeded_R(l_k, X[0], X[1], X[2], seed, rk);
    }
    return AIM_OK;
}

static void aim_4c_fast_add_sym_block(
    aim_4c_pair_complex *mat, size_t n, size_t p, size_t q, double re, double im)
{
    const size_t pq = p * n + q, qp = q * n + p;
    mat[pq].re += re;
    mat[pq].im += im;
    mat[qp].re += re;
    mat[qp].im -= im;
}

/* Local sources S0 (field 0) and s_a (fields 5, 6, 7) from the spinor values, with the block formulas of the dense path. */
static void aim_4c_fast_sources(const struct aim_4c_fast_plan *pl, struct aim_4c_fast_work *w, aim_4c_pair_complex *values)
{
    const size_t n = (size_t)pl->n, n2 = n * n;
    const double *psi = w->psi; /* component c: [Re(n) | Im(n)] at c * 2n */
    const double *l0r = psi, *l0i = psi + n, *l1r = psi + 2u * n, *l1i = psi + 3u * n;
    const double *s2r = psi + 4u * n, *s2i = psi + 5u * n, *s3r = psi + 6u * n, *s3i = psi + 7u * n;
    aim_4c_pair_complex *chg = values;
    for (size_t p = 0; p < n; ++p) {
        aim_4c_pair_complex *drow = chg + p * n;
        for (size_t q = 0; q < n; ++q) {
            drow[q].re = -((l0r[p] * l0r[q] + l0i[p] * l0i[q] + l1r[p] * l1r[q] + l1i[p] * l1i[q]) +
                           (s2r[p] * s2r[q] + s2i[p] * s2i[q] + s3r[p] * s3r[q] + s3i[p] * s3i[q]));
            drow[q].im = -((l0r[p] * l0i[q] - l0i[p] * l0r[q] + l1r[p] * l1i[q] - l1i[p] * l1r[q]) +
                           (s2r[p] * s2i[q] - s2i[p] * s2r[q] + s3r[p] * s3i[q] - s3i[p] * s3r[q]));
        }
    }
    aim_4c_pair_complex *src = values + (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_SOURCE_X * n2;
    memset(src, 0, 3u * n2 * sizeof(*src));
    for (size_t p = 0; p < n; ++p) {
        for (size_t q = 0; q < n; ++q) {
            const double z00r = -(s2r[p] * l0r[q] + s2i[p] * l0i[q]);
            const double z00i = -(s2r[p] * l0i[q] - s2i[p] * l0r[q]);
            const double z01r = -(s2r[p] * l1r[q] + s2i[p] * l1i[q]);
            const double z01i = -(s2r[p] * l1i[q] - s2i[p] * l1r[q]);
            const double z10r = -(s3r[p] * l0r[q] + s3i[p] * l0i[q]);
            const double z10i = -(s3r[p] * l0i[q] - s3i[p] * l0r[q]);
            const double z11r = -(s3r[p] * l1r[q] + s3i[p] * l1i[q]);
            const double z11i = -(s3r[p] * l1i[q] - s3i[p] * l1r[q]);
            aim_4c_fast_add_sym_block(src + 0u * n2, n, p, q, z01r + z10r, z01i + z10i);
            aim_4c_fast_add_sym_block(src + 1u * n2, n, p, q, z01i - z10i, -z01r + z10r);
            aim_4c_fast_add_sym_block(src + 2u * n2, n, p, q, z00r - z11r, z00i - z11i);
        }
    }
}

static int32_t aim_4c_fast_gemm(int ta, int tb, size_t m, size_t n, size_t k, const double *A, const double *B, double *C)
{
    if (m > (size_t)INT32_MAX || n > (size_t)INT32_MAX || k > (size_t)INT32_MAX) return AIM_ERR_RANGE;
    return aim_dgemm(ta, tb, (int32_t)m, (int32_t)n, (int32_t)k, 1.0, A, B, 0.0, C);
}

static int32_t aim_4c_fast_fields_at_kr(
    const struct aim_4c_fast_plan *pl, struct aim_4c_fast_work *w, const double xyz[3], aim_4c_pair_complex *values);

AIM_INTERNAL int32_t aim_4c_fast_fields_at(
    const struct aim_4c_fast_plan *pl, struct aim_4c_fast_work *w, const double xyz[3], aim_4c_pair_complex *values)
{
    if (!pl || !w || !xyz || !values) return AIM_ERR_ARG;
    if (pl->kr) return aim_4c_fast_fields_at_kr(pl, w, xyz, values);
    const aim_wfx_4c_density *d = pl->density;
    const size_t n = (size_t)pl->n, n2 = 2u * n, nn = n * n;
    const size_t mL = (size_t)pl->mL, mS = (size_t)pl->mS;
    int32_t rc = aim_4c_fast_prim_values(d, xyz, w->chi);
    if (rc != AIM_OK) return rc;
    /* psi_{c,p}(x) = sum_mu C_{mu c p} chi_mu : component c at psi + c * 2n as [Re | Im] */
    {
        double *chiL = w->zs[0], *chiS = w->zs[1]; /* borrowed scratch (mS x 2n >= mL or mS entries) */
        double *tmpL = chiL, *tmpS = chiS;
        if (mS * n2 < mL || mS * n2 < mS) return AIM_ERR_RANGE;
        for (size_t i = 0; i < mL; ++i) tmpL[i] = w->chi[pl->l_prim[i]];
        for (size_t i = 0; i < mS; ++i) tmpS[i] = w->chi[pl->s_prim[i]];
        for (int32_t c = 0; c < 4 && rc == AIM_OK; ++c) {
            const int32_t is_s = c >= 2;
            const size_t cnt = is_s ? mS : mL;
            const size_t base = c == 0 ? 0u : c == 1 ? mL : c == 2 ? 2u * mL : 2u * mL + mS;
            rc = aim_4c_fast_gemm(1, 0, n2, 1u, cnt, pl->cstack + base * n2, is_s ? tmpS : tmpL, w->psi + (size_t)c * n2);
        }
        if (rc != AIM_OK) return rc;
    }
    aim_4c_fast_sources(pl, w, values);

    /* kernel blocks: one radial-group pair at a time, R tensors in two small buffers */
    for (size_t gi = 0; gi < pl->n_rgpair; ++gi) {
        const aim_4c_fast_rgpair *g = &pl->rgp[gi];
        if (g->pair_beg == g->pair_end) continue;
        rc = aim_4c_fast_radial(g, xyz, w->rc, w->rk);
        if (rc != AIM_OK) return rc;
        const double *rcv = w->rc, *rkv = w->rk;
        for (uint32_t ip = g->pair_beg; ip < g->pair_end; ++ip) {
            const aim_4c_fast_pair *pe = &pl->pairs[ip];
            if (pe->block == AIM_4C_FAST_SL) {
                const aim_4c_fast_term24 *t = pl->t24 + pe->term_beg;
                double c0 = 0.0, d0 = 0.0, d1 = 0.0, d2 = 0.0, h00 = 0.0, h01 = 0.0, h02 = 0.0, h11 = 0.0, h12 = 0.0, h22 = 0.0;
                for (uint16_t k = 0; k < pe->n_terms; ++k) {
                    const double e = t[k].e;
                    c0 += e * rcv[t[k].i000];
                    d0 += e * rcv[t[k].i100];
                    d1 += e * rcv[t[k].i010];
                    d2 += e * rcv[t[k].i010 + 1u];
                    h00 += e * rkv[t[k].i200];
                    h01 += e * rkv[t[k].i110];
                    h02 += e * rkv[t[k].i110 + 1u];
                    h11 += e * rkv[t[k].i020];
                    h12 += e * rkv[t[k].i020 + 1u];
                    h22 += e * rkv[t[k].i020 + 2u];
                }
                const size_t at = (size_t)pe->row * mL + (size_t)pe->col;
                w->ksl[0][at] = c0; w->ksl[1][at] = d0; w->ksl[2][at] = d1; w->ksl[3][at] = d2;
                w->ksl[4][at] = 0.5 * h00; w->ksl[5][at] = 0.5 * h01; w->ksl[6][at] = 0.5 * h02;
                w->ksl[7][at] = 0.5 * h11; w->ksl[8][at] = 0.5 * h12; w->ksl[9][at] = 0.5 * h22;
            } else {
                const aim_4c_fast_term16 *t = pl->t16 + pe->term_beg;
                double c0 = 0.0, d0 = 0.0, d1 = 0.0, d2 = 0.0;
                for (uint16_t k = 0; k < pe->n_terms; ++k) {
                    const double e = t[k].e;
                    c0 += e * rcv[t[k].i000];
                    d0 += e * rcv[t[k].i100];
                    d1 += e * rcv[t[k].i010];
                    d2 += e * rcv[t[k].i010 + 1u];
                }
                double **kb = pe->block == AIM_4C_FAST_LL ? w->kll : w->kss;
                const size_t dim = pe->block == AIM_4C_FAST_LL ? mL : mS;
                const size_t a = (size_t)pe->row * dim + (size_t)pe->col, b = (size_t)pe->col * dim + (size_t)pe->row;
                kb[0][a] = c0; kb[1][a] = d0; kb[2][a] = d1; kb[3][a] = d2;
                kb[0][b] = c0; kb[1][b] = d0; kb[2][b] = d1; kb[3][b] = d2;
            }
        }
    }

    /* charge type: field 1 = -C^+ Kc C, fields 2..4 = -C^+ Kd_b C (raw, upper triangle) */
    for (int32_t k = 0; k < 4; ++k) {
        const double *cL0 = pl->cstack, *cL1 = pl->cstack + mL * n2, *cS2 = pl->cstack + 2u * mL * n2,
                     *cS3 = pl->cstack + (2u * mL + mS) * n2;
        rc = aim_4c_fast_gemm(0, 0, mL, n2, mL, w->kll[k], cL0, w->zall);
        if (rc == AIM_OK) rc = aim_4c_fast_gemm(0, 0, mL, n2, mL, w->kll[k], cL1, w->zall + mL * n2);
        if (rc == AIM_OK) rc = aim_4c_fast_gemm(0, 0, mS, n2, mS, w->kss[k], cS2, w->zall + 2u * mL * n2);
        if (rc == AIM_OK) rc = aim_4c_fast_gemm(0, 0, mS, n2, mS, w->kss[k], cS3, w->zall + (2u * mL + mS) * n2);
        if (rc == AIM_OK) rc = aim_4c_fast_gemm(1, 0, n2, n2, 2u * mL + 2u * mS, pl->cstack, w->zall, w->g);
        if (rc != AIM_OK) return rc;
        /* M = -C^+ K C from the one product; A is its Hermitian part (M + M^+)/2, upper triangle */
        aim_4c_pair_complex *mat = values + (size_t)(1 + k) * nn;
        const double *G = w->g;
        for (size_t p = 0; p < n; ++p) {
            for (size_t q = p; q < n; ++q) {
                const double re_pq = -(G[p * n2 + q] + G[(n + p) * n2 + n + q]);
                const double im_pq = -(G[p * n2 + n + q] - G[(n + p) * n2 + q]);
                const double re_qp = -(G[q * n2 + p] + G[(n + q) * n2 + n + p]);
                const double im_qp = -(G[q * n2 + n + p] - G[(n + q) * n2 + p]);
                mat[p * n + q].re = 0.5 * (re_pq + re_qp);
                mat[p * n + q].im = 0.5 * (im_pq - im_qp);
            }
        }
    }

    /* current type: M[K; a] summed into ten outputs, then A = M + M^+ on the upper triangle */
    for (int32_t o = 0; o < 10; ++o) {
        memset(w->mre[o], 0, nn * sizeof(double));
        memset(w->mim[o], 0, nn * sizeof(double));
    }
    for (int32_t kk = 0; kk < 10; ++kk) {
        int need[2][2] = {{0, 0}, {0, 0}};
        for (size_t t = 0; t < aim_4c_fast_n_cterms; ++t) {
            if (aim_4c_fast_cterms[t].kernel != kk) continue;
            for (int32_t c = 2; c <= 3; ++c) need[c - 2][aim_4c_fast_alpha_row[aim_4c_fast_cterms[t].axis][c]] = 1;
        }
        if (!(need[0][0] || need[0][1] || need[1][0] || need[1][1])) continue;
        rc = aim_4c_fast_gemm(0, 0, mS, n2, mL, w->ksl[kk], pl->cstack, w->zs[0]);
        if (rc == AIM_OK) rc = aim_4c_fast_gemm(0, 0, mS, n2, mL, w->ksl[kk], pl->cstack + mL * n2, w->zs[1]);
        if (rc != AIM_OK) return rc;
        for (int32_t c = 2; c <= 3; ++c) {
            const double *cS = pl->cstack + (2u * mL + (size_t)(c - 2) * mS) * n2;
            for (int32_t dd = 0; dd < 2; ++dd) {
                if (!need[c - 2][dd]) continue;
                rc = aim_4c_fast_gemm(1, 0, n2, n2, mS, cS, w->zs[dd], w->g);
                if (rc != AIM_OK) return rc;
                const double *G = w->g;
                for (size_t t = 0; t < aim_4c_fast_n_cterms; ++t) {
                    const aim_4c_fast_cterm *ct = &aim_4c_fast_cterms[t];
                    if (ct->kernel != kk || aim_4c_fast_alpha_row[ct->axis][c] != dd) continue;
                    const double ar = (double)aim_4c_fast_alpha_re[ct->axis][c], ai = (double)aim_4c_fast_alpha_im[ct->axis][c];
                    const double s = (double)ct->scale;
                    double *mr = w->mre[ct->out], *mi = w->mim[ct->out];
                    for (size_t p = 0; p < n; ++p) {
                        for (size_t q = 0; q < n; ++q) {
                            const double hr = G[p * n2 + q] + G[(n + p) * n2 + n + q];
                            const double hi = G[p * n2 + n + q] - G[(n + p) * n2 + q];
                            mr[p * n + q] += -s * (ar * hr - ai * hi);
                            mi[p * n + q] += -s * (ar * hi + ai * hr);
                        }
                    }
                }
            }
        }
    }
    for (int32_t o = 0; o < 10; ++o) {
        aim_4c_pair_complex *mat = values + (size_t)aim_4c_fast_out_field[o] * nn;
        const double *mr = w->mre[o], *mi = w->mim[o];
        for (size_t p = 0; p < n; ++p) {
            for (size_t q = p; q < n; ++q) {
                mat[p * n + q].re = mr[p * n + q] + mr[q * n + p];
                mat[p * n + q].im = mi[p * n + q] - mi[q * n + p];
            }
        }
    }
    return AIM_OK;
}



/* class-block extraction of a real product P = XR^T FR (n x n, rows and columns [Re | Im] of h spinors): element (k, l) */
typedef struct aim_4c_fast_kr_cplx { double re, im; } aim_4c_fast_kr_cplx;

static inline aim_4c_fast_kr_cplx aim_4c_fast_kr_ext(const double *g, size_t n, size_t h, size_t k, size_t l, int mode)
{
    const double p00 = g[k * n + l], p01 = g[k * n + h + l], p10 = g[(h + k) * n + l], p11 = g[(h + k) * n + h + l];
    aim_4c_fast_kr_cplx r;
    switch (mode) {
    case 0: r.re = p00 + p11; r.im = p01 - p10; break;  /* X^+ F */
    case 1: r.re = p00 - p11; r.im = -p01 - p10; break; /* X^+ conj(F) */
    case 2: r.re = p00 - p11; r.im = p01 + p10; break;  /* X^T F */
    default: r.re = p00 + p11; r.im = p10 - p01; break; /* X^T conj(F) */
    }
    return r;
}

/* add scale * alpha * ext(g)(k, l) to the class block (re, im) arrays; alpha = ar + i ai with ar, ai in {-1, 0, 1} */
static void aim_4c_fast_kr_accum(
    double *re, double *im, const double *g, size_t n, size_t h, int mode, double scale, int ar, int ai)
{
    for (size_t k = 0; k < h; ++k) {
        for (size_t l = 0; l < h; ++l) {
            const aim_4c_fast_kr_cplx e = aim_4c_fast_kr_ext(g, n, h, k, l, mode);
            const double xr = (double)ar * e.re - (double)ai * e.im, xi = (double)ar * e.im + (double)ai * e.re;
            re[k * h + l] += scale * xr;
            im[k * h + l] += scale * xi;
        }
    }
}

static int32_t aim_4c_fast_kr_alloc(const struct aim_4c_fast_plan *pl, struct aim_4c_fast_work *w)
{
    const size_t n = (size_t)pl->n, h = n / 2u;
    const size_t n1 = (size_t)pl->kr_n[1], n2 = (size_t)pl->kr_n[2], n3 = (size_t)pl->kr_n[3], n4 = (size_t)pl->kr_n[4];
    size_t nmax = n1;
    if (n2 > nmax) nmax = n2;
    if (n3 > nmax) nmax = n3;
    if (n4 > nmax) nmax = n4;
    int ok = 1;
    for (int k = 0; k < 4 && ok; ++k) {
        w->kll_t[k][0] = (double *)calloc(n1 * n1, sizeof(double));
        w->kll_t[k][1] = (double *)calloc(n2 * n2, sizeof(double));
        w->kll_t[k][2] = (double *)calloc(n1 * n2, sizeof(double));
        w->kss_t[k][0] = (double *)calloc(n3 * n3, sizeof(double));
        w->kss_t[k][1] = (double *)calloc(n4 * n4, sizeof(double));
        w->kss_t[k][2] = (double *)calloc(n3 * n4, sizeof(double));
        ok = w->kll_t[k][0] && w->kll_t[k][1] && w->kll_t[k][2] && w->kss_t[k][0] && w->kss_t[k][1] && w->kss_t[k][2];
    }
    for (int k = 0; k < 10 && ok; ++k) {
        w->ksl_t[k][0] = (double *)calloc(n3 * n1, sizeof(double)); /* T3 x T1 */
        w->ksl_t[k][1] = (double *)calloc(n3 * n2, sizeof(double)); /* T3 x T2 */
        w->ksl_t[k][2] = (double *)calloc(n4 * n1, sizeof(double)); /* T4 x T1 */
        w->ksl_t[k][3] = (double *)calloc(n4 * n2, sizeof(double)); /* T4 x T2 */
        ok = w->ksl_t[k][0] && w->ksl_t[k][1] && w->ksl_t[k][2] && w->ksl_t[k][3];
    }
    for (int k = 0; k < 8 && ok; ++k) {
        w->kf[k] = (double *)calloc(nmax * n, sizeof(double));
        w->kg[k] = (double *)calloc(n * n, sizeof(double));
        ok = w->kf[k] && w->kg[k];
    }
    for (int o = 0; o < 10 && ok; ++o)
        for (int b = 0; b < 4 && ok; ++b)
            for (int r = 0; r < 2 && ok; ++r) { w->kblk[o][b][r] = (double *)calloc(h * h, sizeof(double)); ok = w->kblk[o][b][r] != NULL; }
    return ok ? AIM_OK : AIM_ERR_NOMEM;
}

static void aim_4c_fast_kr_free(struct aim_4c_fast_work *w)
{
    for (int k = 0; k < 4; ++k) for (int j = 0; j < 3; ++j) { free(w->kll_t[k][j]); free(w->kss_t[k][j]); }
    for (int k = 0; k < 10; ++k) for (int j = 0; j < 4; ++j) free(w->ksl_t[k][j]);
    for (int k = 0; k < 8; ++k) { free(w->kf[k]); free(w->kg[k]); }
    for (int o = 0; o < 10; ++o) for (int b = 0; b < 4; ++b) for (int r = 0; r < 2; ++r) free(w->kblk[o][b][r]);
}

/* the kernel blocks of one radial-group pair into the typed blocks */
static void aim_4c_fast_kr_fill(
    const struct aim_4c_fast_plan *pl, struct aim_4c_fast_work *w, const aim_4c_fast_rgpair *g, const double *rcv, const double *rkv)
{
    const size_t n1 = (size_t)pl->kr_n[1], n2 = (size_t)pl->kr_n[2], n3 = (size_t)pl->kr_n[3], n4 = (size_t)pl->kr_n[4];
    for (uint32_t ip = g->pair_beg; ip < g->pair_end; ++ip) {
        const aim_4c_fast_pair *pe = &pl->pairs[ip];
        const size_t row = pe->row, col = pe->col;
        if (pe->block == AIM_4C_FAST_SL) {
            const aim_4c_fast_term24 *t = pl->t24 + pe->term_beg;
            double v[10] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            for (uint16_t k = 0; k < pe->n_terms; ++k) {
                const double e = t[k].e;
                v[0] += e * rcv[t[k].i000];
                v[1] += e * rcv[t[k].i100];
                v[2] += e * rcv[t[k].i010];
                v[3] += e * rcv[t[k].i010 + 1u];
                v[4] += e * rkv[t[k].i200];
                v[5] += e * rkv[t[k].i110];
                v[6] += e * rkv[t[k].i110 + 1u];
                v[7] += e * rkv[t[k].i020];
                v[8] += e * rkv[t[k].i020 + 1u];
                v[9] += e * rkv[t[k].i020 + 2u];
            }
            const int st = row >= n3, lt = col >= n1;
            const size_t ri = st ? row - n3 : row, ci = lt ? col - n1 : col;
            const size_t ncol = lt ? n2 : n1;
            const int blk = (st ? 2 : 0) + (lt ? 1 : 0);
            for (int k = 0; k < 10; ++k) w->ksl_t[k][blk][ri * ncol + ci] = k >= 4 ? 0.5 * v[k] : v[k];
        } else {
            const aim_4c_fast_term16 *t = pl->t16 + pe->term_beg;
            double v[4] = {0.0, 0.0, 0.0, 0.0};
            for (uint16_t k = 0; k < pe->n_terms; ++k) {
                const double e = t[k].e;
                v[0] += e * rcv[t[k].i000];
                v[1] += e * rcv[t[k].i100];
                v[2] += e * rcv[t[k].i010];
                v[3] += e * rcv[t[k].i010 + 1u];
            }
            const int ll = pe->block == AIM_4C_FAST_LL;
            const size_t na = ll ? n1 : n3, nb = ll ? n2 : n4;
            double *(*kb)[3] = ll ? w->kll_t : w->kss_t;
            if (col < na) { /* both in the first type */
                for (int k = 0; k < 4; ++k) { kb[k][0][row * na + col] = v[k]; kb[k][0][col * na + row] = v[k]; }
            } else if (row >= na) { /* both in the second type */
                for (int k = 0; k < 4; ++k) { kb[k][1][(row - na) * nb + (col - na)] = v[k]; kb[k][1][(col - na) * nb + (row - na)] = v[k]; }
            } else { /* row in the first type, column in the second (rows precede columns in the sorted order) */
                for (int k = 0; k < 4; ++k) kb[k][2][row * nb + (col - na)] = v[k];
            }
        }
    }
}

static int32_t aim_4c_fast_fields_at_kr(
    const struct aim_4c_fast_plan *pl, struct aim_4c_fast_work *w, const double xyz[3], aim_4c_pair_complex *values)
{
    const aim_wfx_4c_density *d = pl->density;
    const size_t n = (size_t)pl->n, n2 = 2u * n, nn = n * n, h = n / 2u, hh = h * h;
    const size_t mL = (size_t)pl->mL, mS = (size_t)pl->mS;
    const size_t cnt[4] = {(size_t)pl->kr_n[1], (size_t)pl->kr_n[2], (size_t)pl->kr_n[3], (size_t)pl->kr_n[4]};
    int32_t rc = aim_4c_fast_prim_values(d, xyz, w->chi);
    if (rc != AIM_OK) return rc;
    {
        double *tmpL = w->kf[0], *tmpS = w->kf[1];
        for (size_t i = 0; i < mL; ++i) tmpL[i] = w->chi[pl->l_prim[i]];
        for (size_t i = 0; i < mS; ++i) tmpS[i] = w->chi[pl->s_prim[i]];
        for (int32_t c = 0; c < 4 && rc == AIM_OK; ++c) {
            const int32_t is_s = c >= 2;
            const size_t cn = is_s ? mS : mL;
            const size_t base = c == 0 ? 0u : c == 1 ? mL : c == 2 ? 2u * mL : 2u * mL + mS;
            rc = aim_4c_fast_gemm(1, 0, n2, 1u, cn, pl->cstack + base * n2, is_s ? tmpS : tmpL, w->psi + (size_t)c * n2);
        }
        if (rc != AIM_OK) return rc;
    }
    aim_4c_fast_sources(pl, w, values);

    for (size_t gi = 0; gi < pl->n_rgpair; ++gi) {
        const aim_4c_fast_rgpair *g = &pl->rgp[gi];
        if (g->pair_beg == g->pair_end) continue;
        rc = aim_4c_fast_radial(g, xyz, w->rc, w->rk);
        if (rc != AIM_OK) return rc;
        aim_4c_fast_kr_fill(pl, w, g, w->rc, w->rk);
    }

    /* ---- charge type: fields 1..4, the Hermitian part of -C^+ K C; the two families are (comps 0, 1; blocks K11 K22 K12) and
     * (comps 2, 3; blocks K33 K44 K34); the products F(f, f') = K[T_f, T_f'] XR_f' and G(f, f') = XR_f^T F(f, f') */
    for (int32_t k = 0; k < 4; ++k) {
        for (int fam = 0; fam < 2; ++fam) {
            const size_t na = cnt[2 * fam], nb = cnt[2 * fam + 1];
            double *(*kb)[3] = fam == 0 ? w->kll_t : w->kss_t;
            const double *xa = pl->kr_x[2 * fam], *xb = pl->kr_x[2 * fam + 1];
            double **f = w->kf + 4 * fam, **gq = w->kg + 4 * fam; /* index f*2 + f' */
            rc = aim_4c_fast_gemm(0, 0, na, n, na, kb[k][0], xa, f[0]);                     /* F(0,0) = Ka  XRa  (na x n) */
            if (rc == AIM_OK) rc = aim_4c_fast_gemm(0, 0, nb, n, nb, kb[k][1], xb, f[3]);   /* F(1,1) = Kb  XRb  (nb x n) */
            if (rc == AIM_OK) rc = aim_4c_fast_gemm(0, 0, na, n, nb, kb[k][2], xb, f[1]);   /* F(0,1) = Kab XRb  (na x n) */
            if (rc == AIM_OK) rc = aim_4c_fast_gemm(1, 0, nb, n, na, kb[k][2], xa, f[2]);   /* F(1,0) = Kab^T XRa (nb x n) */
            if (rc == AIM_OK) rc = aim_4c_fast_gemm(1, 0, n, n, na, xa, f[0], gq[0]);
            if (rc == AIM_OK) rc = aim_4c_fast_gemm(1, 0, n, n, na, xa, f[1], gq[1]);
            if (rc == AIM_OK) rc = aim_4c_fast_gemm(1, 0, n, n, nb, xb, f[2], gq[2]);
            if (rc == AIM_OK) rc = aim_4c_fast_gemm(1, 0, n, n, nb, xb, f[3], gq[3]);
            if (rc != AIM_OK) return rc;
        }
        /* class blocks of M = -C^+ K C: AA, AB, BA, BB (re, im), summed over the four comps */
        for (int b = 0; b < 4; ++b) { memset(w->kblk[0][b][0], 0, hh * sizeof(double)); memset(w->kblk[0][b][1], 0, hh * sizeof(double)); }
        for (int c = 0; c < 4; ++c) {
            const int fam = c >> 1, f = c & 1, fp = f ^ 1; /* family-local index of c and of its partner */
            double **gq = w->kg + 4 * fam;
            const double sc = (double)aim_4c_fast_kr_sign[c];
            aim_4c_fast_kr_accum(w->kblk[0][0][0], w->kblk[0][0][1], gq[f * 2 + f], n, h, 0, -1.0, 1, 0);        /* AA  -X^+ K X */
            aim_4c_fast_kr_accum(w->kblk[0][1][0], w->kblk[0][1][1], gq[f * 2 + fp], n, h, 1, -sc, 1, 0);        /* AB  -s_c X^+ K conj(X') */
            aim_4c_fast_kr_accum(w->kblk[0][2][0], w->kblk[0][2][1], gq[fp * 2 + f], n, h, 2, -sc, 1, 0);        /* BA  -s_c X'^T K X */
            aim_4c_fast_kr_accum(w->kblk[0][3][0], w->kblk[0][3][1], gq[fp * 2 + fp], n, h, 3, -1.0, 1, 0);      /* BB  -X'^T K conj(X') */
        }
        aim_4c_pair_complex *mat = values + (size_t)(1 + k) * nn;
        for (size_t p = 0; p < n; ++p) {
            for (size_t q = p; q < n; ++q) {
                const size_t kk = p >> 1, a = p & 1u, ll = q >> 1, b = q & 1u;
                const size_t i1 = kk * h + ll, i2 = ll * h + kk; /* M[p,q] = block (a,b)(kk, ll); M[q,p] = block (b,a)(ll, kk) */
                const int blk1 = (int)(a * 2u + b), blk2 = (int)(b * 2u + a);
                const double re = 0.5 * (w->kblk[0][blk1][0][i1] + w->kblk[0][blk2][0][i2]);
                const double im = 0.5 * (w->kblk[0][blk1][1][i1] - w->kblk[0][blk2][1][i2]);
                mat[p * n + q].re = re;
                mat[p * n + q].im = im;
            }
        }
    }

    /* ---- current type: Fa(c, d) = K_SL[T_c, T_d] XR_d and G(c, d) = XR_c^T Fa(c, d) for c in {2, 3}, d in {0, 1} */
    for (int o = 0; o < 10; ++o)
        for (int b = 0; b < 4; ++b) { memset(w->kblk[o][b][0], 0, hh * sizeof(double)); memset(w->kblk[o][b][1], 0, hh * sizeof(double)); }
    for (int32_t kk = 0; kk < 10; ++kk) {
        int any = 0;
        for (size_t t = 0; t < aim_4c_fast_n_cterms; ++t) if (aim_4c_fast_cterms[t].kernel == kk) { any = 1; break; }
        if (!any) continue;
        for (int c = 2; c <= 3; ++c) {
            for (int dd = 0; dd < 2; ++dd) {
                const size_t nc = cnt[c], nd = cnt[dd];
                const double *kblk = w->ksl_t[kk][(c - 2) * 2 + dd];
                double *f = w->kf[(c - 2) * 2 + dd], *gg = w->kg[(c - 2) * 2 + dd];
                rc = aim_4c_fast_gemm(0, 0, nc, n, nd, kblk, pl->kr_x[dd], f);
                if (rc == AIM_OK) rc = aim_4c_fast_gemm(1, 0, n, n, nc, pl->kr_x[c], f, gg);
                if (rc != AIM_OK) return rc;
            }
        }
        for (size_t t = 0; t < aim_4c_fast_n_cterms; ++t) {
            const aim_4c_fast_cterm *ct = &aim_4c_fast_cterms[t];
            if (ct->kernel != kk) continue;
            for (int c = 2; c <= 3; ++c) {
                const int dd = aim_4c_fast_alpha_row[ct->axis][c];
                const int ar = aim_4c_fast_alpha_re[ct->axis][c], ai = aim_4c_fast_alpha_im[ct->axis][c];
                const double st = -(double)ct->scale;
                const int pc = aim_4c_fast_kr_pi[c], pd = aim_4c_fast_kr_pi[dd];
                const double sc = (double)aim_4c_fast_kr_sign[c], sd = (double)aim_4c_fast_kr_sign[dd];
                double *(*bl)[2] = w->kblk[ct->out];
                const double *g_cd = w->kg[(c - 2) * 2 + dd], *g_cpd = w->kg[(c - 2) * 2 + pd];
                const double *g_pcd = w->kg[(pc - 2) * 2 + dd], *g_pcpd = w->kg[(pc - 2) * 2 + pd];
                aim_4c_fast_kr_accum(bl[0][0], bl[0][1], g_cd, n, h, 0, st, ar, ai);          /* AA */
                aim_4c_fast_kr_accum(bl[1][0], bl[1][1], g_cpd, n, h, 1, st * sd, ar, ai);    /* AB */
                aim_4c_fast_kr_accum(bl[2][0], bl[2][1], g_pcd, n, h, 2, st * sc, ar, ai);    /* BA */
                aim_4c_fast_kr_accum(bl[3][0], bl[3][1], g_pcpd, n, h, 3, st * sc * sd, ar, ai); /* BB */
            }
        }
    }
    for (int32_t o = 0; o < 10; ++o) {
        aim_4c_pair_complex *mat = values + (size_t)aim_4c_fast_out_field[o] * nn;
        for (size_t p = 0; p < n; ++p) {
            for (size_t q = p; q < n; ++q) {
                const size_t kk = p >> 1, a = p & 1u, ll = q >> 1, b = q & 1u;
                const size_t i1 = kk * h + ll, i2 = ll * h + kk;
                const int blk1 = (int)(a * 2u + b), blk2 = (int)(b * 2u + a);
                mat[p * n + q].re = w->kblk[o][blk1][0][i1] + w->kblk[o][blk2][0][i2];
                mat[p * n + q].im = w->kblk[o][blk1][1][i1] - w->kblk[o][blk2][1][i2];
            }
        }
    }
    return AIM_OK;
}


/* 1D table of the jet: tab[k][0] = x^k, tab[k][1] = d/dx (x^k exp(-alpha x^2)) / exp(-alpha x^2), as aim_wfx_4c_fill_poly1d_upto (order 1) */
static void aim_4c_fast_poly1d(double x, double alpha, int32_t lmax, double tab[AIM_MAX_PRIM_L + 1][3])
{
    const double a2 = 2.0 * alpha;
    double xm1 = 0.0, xp = 1.0;
    for (int k = 0; k <= lmax; ++k) {
        tab[k][0] = xp;
        tab[k][1] = (k > 0 ? (double)k * xm1 : 0.0) - a2 * x * xp;
        xm1 = xp;
        xp *= x;
    }
}

/* ================================================================================================================== */
/* The order-1 J0 log-density jet of a large basis (the ownership traces of the zero-flux surfaces call it hundreds of thousands of
 * times per surface search). Same definition as aim_wfx_4c_log_density_jet: rho = sum_p |psi_p|^2 over the occupied spinors, evaluated
 * with the common exponential shift of the shell nearest to the point (ln rho = -2 shift + ln rho_scaled, grad ln rho = grad rho /
 * rho), shells whose scaled exponential underflows (exponent difference >= 746) left out. The odd spinors of a Kramers-paired set are
 * the time-reversed partners of the even ones and have the same density jets, so only the even spinors are summed, with weight 2; the
 * pairing is verified at plan time to a relative 1e-14 of each spinor's norm and the jet is refused (the legacy jet is used) when it
 * does not hold, when the density matrix is not the identity, or when the basis is small. The coefficient rows are stored densely
 * for the (primitive, component) pairs that carry an even spinor: one rank-one update of four accumulators per row. */
struct aim_4c_fast_jet {
    int32_t n_rows, nA;       /* rows, even spinors */
    int32_t *row_prim;        /* primitive of each row */
    uint8_t *row_comp;        /* component 0..3 of each row */
    int32_t *row_group;       /* radial group of the row's primitive */
    uint8_t *row_lx, *row_ly, *row_lz;
    double *w;                /* n_rows x 2 nA: Re C_{mu c, 2k}, Im C_{mu c, 2k} */
    int32_t *group_lmax;      /* largest exponent of the group's primitives */
    int32_t comp_beg[5];      /* rows are grouped by component: component c has rows comp_beg[c] .. comp_beg[c + 1] */
    int32_t w2p;              /* row length of w: 2 nA padded with zeros to a multiple of four */
    size_t scratch;           /* doubles of the per-worker scratch that a call needs */
    size_t granted;           /* doubles of per-worker scratch that the driver has granted (aim_4c_fast_jet_grant): a call refuses with less */
};

static void aim_4c_fast_jet_free(struct aim_4c_fast_jet *jp)
{
    if (!jp) return;
    free(jp->row_prim); free(jp->row_comp); free(jp->row_group); free(jp->row_lx); free(jp->row_ly); free(jp->row_lz);
    free(jp->w); free(jp->group_lmax);
    free(jp);
}

static int32_t aim_4c_fast_jet_build_rows(struct aim_4c_fast_plan *pl, const aim_4c_pair_transition_basis *basis)
{
    const aim_wfx_4c_density *d = pl->density;
    const int32_t m = d->n_prims, n = pl->n;
    if (!aim_4c_fast_kramers_exact(basis, m, n)) return AIM_ERR_UNSUPPORTED;
    /* what a call needs of the shifted evaluation: at most 512 radial groups (its per-call tables) and every exponent finite and
     * below 1e10 (a point farther than 1e5 bohr from a group goes to the legacy jet) */
    if (pl->n_rg > 512) return AIM_ERR_UNSUPPORTED;
    for (int32_t g = 0; g < pl->n_rg; ++g) {
        const double alpha = d->terms[pl->rg_rep[g]].alpha;
        if (!(alpha > 0.0 && alpha < 1e10)) return AIM_ERR_UNSUPPORTED;
    }
    const int32_t nA = n / 2;
    const size_t w2 = 2u * (size_t)nA, w2p = (w2 + 3u) & ~(size_t)3u; /* columns, padded to blocks of four */
    size_t n_rows = 0u;
    for (int32_t mu = 0; mu < m; ++mu) {
        if (pl->rg_of_prim[mu] < 0) continue;
        for (int c = 0; c < 4; ++c) {
            for (int32_t k = 0; k < nA; ++k) {
                const size_t i = (((size_t)mu * 4u + (size_t)c) * (size_t)n) + (size_t)(2 * k);
                if (basis->coef_re[i] != 0.0 || basis->coef_im[i] != 0.0) { ++n_rows; break; }
            }
        }
    }
    /* the gathered values (4 per row), the row indices (one int per row) and four accumulator rows live in the per-worker scratch of the
     * ownership field, which the regional driver raises to what the jet needs (aim_4c_fast_jet_scratch) */
    if (n_rows == 0u || n_rows > (size_t)INT32_MAX / 8u) return AIM_ERR_UNSUPPORTED;
    /* the rows are shared bytes of the plan and count against its bound; over it the legacy jet stays (the same definition) */
    const uint64_t jbytes = (uint64_t)n_rows * ((uint64_t)w2p * sizeof(double) + 12u) + (uint64_t)pl->n_rg * sizeof(int32_t) +
                            sizeof(struct aim_4c_fast_jet);
    if (pl->plan_bytes + jbytes > AIM_4C_FAST_PLAN_MAX_BYTES) return AIM_ERR_UNSUPPORTED;
    struct aim_4c_fast_jet *jp = (struct aim_4c_fast_jet *)calloc(1, sizeof(*jp));
    if (!jp) return AIM_ERR_NOMEM;
    jp->n_rows = (int32_t)n_rows;
    jp->nA = nA;
    jp->row_prim = (int32_t *)malloc(n_rows * sizeof(int32_t));
    jp->row_comp = (uint8_t *)malloc(n_rows);
    jp->row_group = (int32_t *)malloc(n_rows * sizeof(int32_t));
    jp->row_lx = (uint8_t *)malloc(n_rows);
    jp->row_ly = (uint8_t *)malloc(n_rows);
    jp->row_lz = (uint8_t *)malloc(n_rows);
    jp->w = (double *)calloc(n_rows * w2p, sizeof(double));
    jp->group_lmax = (int32_t *)calloc((size_t)pl->n_rg, sizeof(int32_t));
    if (!jp->row_prim || !jp->row_comp || !jp->row_group || !jp->row_lx || !jp->row_ly || !jp->row_lz || !jp->w || !jp->group_lmax) {
        aim_4c_fast_jet_free(jp);
        return AIM_ERR_NOMEM;
    }
    for (int32_t mu = 0; mu < m; ++mu) {
        if (pl->rg_of_prim[mu] < 0) continue;
        const aim_prim_term *t = &d->terms[mu];
        for (int k = 0; k < 3; ++k) if (t->exp_xyz[k] > jp->group_lmax[pl->rg_of_prim[mu]]) jp->group_lmax[pl->rg_of_prim[mu]] = t->exp_xyz[k];
    }
    size_t r = 0u;
    for (int c = 0; c < 4; ++c) {
        jp->comp_beg[c] = (int32_t)r;
        for (int32_t mu = 0; mu < m; ++mu) {
            if (pl->rg_of_prim[mu] < 0) continue;
            const aim_prim_term *t = &d->terms[mu];
            int any = 0;
            for (int32_t k = 0; k < nA && !any; ++k) {
                const size_t i = (((size_t)mu * 4u + (size_t)c) * (size_t)n) + (size_t)(2 * k);
                any = basis->coef_re[i] != 0.0 || basis->coef_im[i] != 0.0;
            }
            if (!any) continue;
            jp->row_prim[r] = mu; jp->row_comp[r] = (uint8_t)c; jp->row_group[r] = pl->rg_of_prim[mu];
            jp->row_lx[r] = (uint8_t)t->exp_xyz[0]; jp->row_ly[r] = (uint8_t)t->exp_xyz[1]; jp->row_lz[r] = (uint8_t)t->exp_xyz[2];
            double *wr = jp->w + r * w2p;
            for (int32_t k = 0; k < nA; ++k) {
                const size_t i = (((size_t)mu * 4u + (size_t)c) * (size_t)n) + (size_t)(2 * k);
                wr[k] = basis->coef_re[i];
                wr[(size_t)nA + (size_t)k] = basis->coef_im[i];
            }
            ++r;
        }
    }
    jp->comp_beg[4] = (int32_t)r;
    jp->w2p = (int32_t)w2p;
    jp->scratch = 4u * n_rows + (n_rows + 1u) / 2u + 4u * w2p + 16u; /* doubles: 4 jet values per row, the row indices as ints, the accumulators */
    pl->jet = jp;
    pl->plan_bytes += jbytes;
    return AIM_OK;
}

/* a[j][k] += b_a[j] w_a[k] + b_b[j] w_b[k] for the four jets j: a separate function so that its parameters, which do not alias,
 * are known not to (the loop vectorizer needs that at -O2) */
static void aim_4c_fast_jet_axpy2(
    double *restrict a0, double *restrict a1, double *restrict a2, double *restrict a3, const double *restrict w_a,
    const double *restrict w_b, size_t w2, const double *restrict ba, const double *restrict bb)
{
    const double ba0 = ba[0], ba1 = ba[1], ba2 = ba[2], ba3 = ba[3], bb0 = bb[0], bb1 = bb[1], bb2 = bb[2], bb3 = bb[3];
    for (size_t k = 0; k < w2; ++k) {
        const double ca = w_a[k], cb = w_b[k];
        a0[k] += ba0 * ca + bb0 * cb;
        a1[k] += ba1 * ca + bb1 * cb;
        a2[k] += ba2 * ca + bb2 * cb;
        a3[k] += ba3 * ca + bb3 * cb;
    }
}

static void aim_4c_fast_jet_axpy1(
    double *restrict a0, double *restrict a1, double *restrict a2, double *restrict a3, const double *restrict w_a, size_t w2,
    const double *restrict ba)
{
    const double ba0 = ba[0], ba1 = ba[1], ba2 = ba[2], ba3 = ba[3];
    for (size_t k = 0; k < w2; ++k) {
        const double ca = w_a[k];
        a0[k] += ba0 * ca; a1[k] += ba1 * ca; a2[k] += ba2 * ca; a3[k] += ba3 * ca;
    }
}

/* AIM_OK with the jet, 1 when the point is outside what the shifted evaluation covers (the caller uses the legacy jet), < 0 for errors.
 * The rows of the primitives whose shell is not negligible at the point are gathered per component with their four jet values (value
 * and gradient of the primitive times the shell envelope); then, per block of four spinor columns, four accumulators per jet stay in
 * registers over the rows of the component and are contracted at once into rho and grad rho. scratch holds the gathered values,
 * 4.5 n_rows doubles plus four accumulator rows: aim_4c_fast_jet_scratch() doubles, which the driver that calls this must have granted
 * (aim_4c_fast_jet_grant, once, before the workers start); with less, or without a grant, the call answers 1 and the legacy jet is used. */
AIM_INTERNAL int32_t aim_4c_fast_log_density_jet1(
    const struct aim_4c_fast_plan *pl, const double xyz[3], double *scratch, double *ln_rho, double grad_ln_rho[3])
{
    if (!pl || !pl->jet || !xyz || !scratch || !ln_rho || !grad_ln_rho) return AIM_ERR_ARG;
    const struct aim_4c_fast_jet *jp = pl->jet;
    const aim_wfx_4c_density *d = pl->density;
    const int32_t G = pl->n_rg;
    double gdx[512], gdy[512], gdz[512], ge[512], genv[512];
    if (G > 512 || jp->granted < jp->scratch) return 1;
    double shift = INFINITY;
    for (int32_t g = 0; g < G; ++g) {
        const aim_prim_term *t = &d->terms[pl->rg_rep[g]];
        const double dx = xyz[0] - t->center[0], dy = xyz[1] - t->center[1], dz = xyz[2] - t->center[2];
        const double r2 = dx * dx + dy * dy + dz * dz, e = t->alpha * r2;
        if (!(r2 < 1e10 && t->alpha < 1e10) || !isfinite(e)) return 1;
        gdx[g] = dx; gdy[g] = dy; gdz[g] = dz; ge[g] = e;
        if (e < shift) shift = e;
    }
    if (!isfinite(shift)) return AIM_ERR_RANGE;
    for (int32_t g = 0; g < G; ++g) {
        const double ex = ge[g] - shift;
        genv[g] = ex >= 746.0 ? 0.0 : exp(-ex);
    }
    /* gather: per component the active rows (index) and their four values */
    const int32_t nr = jp->n_rows;
    double *bv = scratch;                  /* [row][4 jets] */
    int32_t *act = (int32_t *)(void *)(scratch + 4u * (size_t)nr); /* [nr] indices; ints stored in the tail of the scratch */
    int32_t n_act[4] = {0, 0, 0, 0}, beg[4];
    double tx[AIM_MAX_PRIM_L + 1][3], ty[AIM_MAX_PRIM_L + 1][3], tz[AIM_MAX_PRIM_L + 1][3];
    size_t pos = 0u;
    for (int c = 0; c < 4; ++c) {
        beg[c] = (int32_t)pos;
        int32_t prev_g = -1;
        double env = 0.0;
        for (int32_t r = jp->comp_beg[c]; r < jp->comp_beg[c + 1]; ++r) {
            const int32_t g = jp->row_group[r];
            if (g != prev_g) {
                prev_g = g;
                env = genv[g];
                if (env != 0.0) {
                    const double alpha = d->terms[pl->rg_rep[g]].alpha;
                    aim_4c_fast_poly1d(gdx[g], alpha, jp->group_lmax[g], tx);
                    aim_4c_fast_poly1d(gdy[g], alpha, jp->group_lmax[g], ty);
                    aim_4c_fast_poly1d(gdz[g], alpha, jp->group_lmax[g], tz);
                }
            }
            if (env == 0.0) continue;
            const double *px = tx[jp->row_lx[r]], *py = ty[jp->row_ly[r]], *pz = tz[jp->row_lz[r]];
            const double pyz0 = py[0] * pz[0] * env;
            bv[4u * pos + 0u] = px[0] * pyz0;
            bv[4u * pos + 1u] = px[1] * pyz0;
            bv[4u * pos + 2u] = (px[0] * py[1] * pz[0]) * env;
            bv[4u * pos + 3u] = (px[0] * py[0] * pz[1]) * env;
            act[pos] = r;
            ++pos;
        }
        n_act[c] = (int32_t)pos - beg[c];
    }
    /* per component: rank-one updates of four accumulator rows (value and three derivatives) by two coefficient rows at a time, so that
     * every pass over the accumulators does two rows of work; the accumulators and the coefficient rows do not alias */
    const size_t w2 = (size_t)jp->w2p;
    double *const accbase = scratch + 4u * (size_t)nr + (size_t)nr / 2u + 8u;
    double *const a0 = accbase, *const a1 = accbase + w2, *const a2 = accbase + 2u * w2, *const a3 = accbase + 3u * w2;
    double rho = 0.0, g0 = 0.0, g1 = 0.0, g2 = 0.0;
    for (int c = 0; c < 4; ++c) {
        memset(a0, 0, 4u * w2 * sizeof(double));
        int32_t i = beg[c];
        const int32_t iend = beg[c] + n_act[c];
        for (; i + 1 < iend; i += 2)
            aim_4c_fast_jet_axpy2(a0, a1, a2, a3, jp->w + (size_t)act[i] * w2, jp->w + (size_t)act[i + 1] * w2, w2, bv + 4u * (size_t)i, bv + 4u * ((size_t)i + 1u));
        if (i < iend) aim_4c_fast_jet_axpy1(a0, a1, a2, a3, jp->w + (size_t)act[i] * w2, w2, bv + 4u * (size_t)i);
        for (size_t k = 0; k < w2; ++k) { rho += a0[k] * a0[k]; g0 += a0[k] * a1[k]; g1 += a0[k] * a2[k]; g2 += a0[k] * a3[k]; }
    }
    rho *= 2.0; g0 *= 4.0; g1 *= 4.0; g2 *= 4.0; /* weight 2 for the odd partners; grad rho = 2 sum a0 grad(a0) */
    if (!(rho > 1e-200 && rho < 1e200) || !isfinite(g0) || !isfinite(g1) || !isfinite(g2)) return 1;
    *ln_rho = -2.0 * shift + log(rho);
    grad_ln_rho[0] = g0 / rho; grad_ln_rho[1] = g1 / rho; grad_ln_rho[2] = g2 / rho;
    return isfinite(*ln_rho) ? AIM_OK : AIM_ERR_RANGE;
}

/* Enable the order-1 jet of a plan (large basis, closed-shell state with the identity density matrix, Kramers-paired spinors).
 * AIM_OK also when the jet is not applicable: plan->jet stays NULL and the legacy jet is used. */
AIM_INTERNAL int32_t aim_4c_fast_jet_enable(struct aim_4c_fast_plan *pl, const aim_4c_pair_transition_basis *basis, int density_is_identity)
{
    if (!pl || !basis) return AIM_ERR_ARG;
    if (pl->jet || !density_is_identity) return AIM_OK;
    int wanted = 1;
    const int32_t rc_env = aim_4c_fast_env_switch("AIM_4C_FIELD_JET", &wanted);
    if (rc_env != AIM_OK) return rc_env;
    if (!wanted) return AIM_OK;
    const int32_t rc = aim_4c_fast_jet_build_rows(pl, basis);
    return rc == AIM_ERR_UNSUPPORTED ? AIM_OK : rc;
}

/* ================================================================================================================== */
/* Double-double evaluation of the same eighteen matrices (aim_dd.h).
 *
 * It serves two purposes: the certification of the double engine (the DD value of a point is compared with the double
 * one, element by element, and the worst difference is recorded and reported with the run), and, for the points where it
 * is switched on, the evaluation itself (the DD value rounded to double, exactly Hermitian as the double engine's).
 * The structure, the index formulas and the signs are those of aim_4c_fast_fields_at; every sum is a double-double sum,
 * every product of the spinor transform a sliced DD GEMM (aim_dd_gemm: exact double GEMMs of slices of the operands,
 * summed in DD), the Hermite E terms and the R tensors are DD (aim_dd_md_1d_gen, aim_dd_pair_radial). Nothing here uses
 * long double or __float128. */

typedef struct aim_4c_fast_dd_plan {
    aim_dd *e16, *e24;                 /* the Hermite product of every term of t16 / t24 in DD (the double engine uses .e) */
    aim_dd *rg_p;                      /* [n_rgpair] exponent sum of the radial-group pair (exact in DD) */
    aim_dd *rg_P;                      /* [n_rgpair x 3] its product centre in DD */
    aim_dd_operand *c_blk[4];          /* C_L0, C_L1, C_S2, C_S3 (m_class x 2n): right operands of the forward products, and (S2, S3, used
                                        * transposed, the same slicing) left operands of the current-type back products */
    aim_dd_operand *ct_all;            /* Cstack^T (2n x (2 mL + 2 mS)): left operand of the charge-type back product */
    uint64_t bytes;
} aim_4c_fast_dd_plan;

typedef struct aim_4c_fast_dd_work {
    aim_dd *chi;                       /* [m] */
    aim_dd *psi;                       /* [4 x 2n] (component c at c * 2n: Re(n) then Im(n)) */
    aim_dd *rc, *rk;                   /* R tensors of the radial-group pair in flight */
    double *kll[2][4], *kss[2][4];     /* [0] hi, [1] lo */
    double *ksl[2][10];
    double *zall[2];                   /* (2 mL + 2 mS) x 2n */
    double *zs[2][2];                  /* [hi/lo][d]: mS x 2n */
    double *g[2];                      /* 2n x 2n */
    double *acc[2][2][10];             /* [hi/lo][re/im][output]: n x n */
    aim_dd_operand *op_kll, *op_kss, *op_ksl, *op_zall, *op_zs[2];
    aim_dd_gemm_ws *ws;
    aim_4c_pair_complex *cmp;          /* 18 n x n: the DD matrices of a certified point */
} aim_4c_fast_dd_work;

static void aim_4c_fast_dd_plan_free(aim_4c_fast_dd_plan *dp)
{
    if (!dp) return;
    free(dp->e16);
    free(dp->e24);
    free(dp->rg_p);
    free(dp->rg_P);
    for (int k = 0; k < 4; ++k) aim_dd_operand_free(dp->c_blk[k]);
    aim_dd_operand_free(dp->ct_all);
    free(dp);
}

static void aim_4c_fast_dd_work_free(aim_4c_fast_dd_work *w)
{
    if (!w) return;
    free(w->chi); free(w->psi); free(w->rc); free(w->rk);
    for (int h = 0; h < 2; ++h) {
        for (int k = 0; k < 4; ++k) { free(w->kll[h][k]); free(w->kss[h][k]); }
        for (int k = 0; k < 10; ++k) free(w->ksl[h][k]);
        free(w->zall[h]); free(w->zs[h][0]); free(w->zs[h][1]); free(w->g[h]);
        for (int r = 0; r < 2; ++r) for (int k = 0; k < 10; ++k) free(w->acc[h][r][k]);
    }
    aim_dd_operand_free(w->op_kll); aim_dd_operand_free(w->op_kss); aim_dd_operand_free(w->op_ksl);
    aim_dd_operand_free(w->op_zall); aim_dd_operand_free(w->op_zs[0]); aim_dd_operand_free(w->op_zs[1]);
    aim_dd_gemm_ws_free(w->ws);
    free(w->cmp);
    free(w);
}

static int32_t aim_4c_fast_dd_work_create(const struct aim_4c_fast_plan *pl, aim_4c_fast_dd_work **out)
{
    aim_4c_fast_dd_work *w = (aim_4c_fast_dd_work *)calloc(1, sizeof(*w));
    if (!w) return AIM_ERR_NOMEM;
    const size_t mL = (size_t)pl->mL, mS = (size_t)pl->mS, n = (size_t)pl->n, n2 = 2u * n, nn = n * n;
    const size_t m = (size_t)pl->density->n_prims;
    const size_t rc_n = aim_4c_fast_tuv_count(pl->max_lpair + 1), rk_n = aim_4c_fast_tuv_count(pl->max_lpair + 2);
    int ok = 1;
    w->chi = (aim_dd *)calloc(m, sizeof(aim_dd));
    w->psi = (aim_dd *)calloc(4u * n2, sizeof(aim_dd));
    w->rc = (aim_dd *)calloc(rc_n + 8u, sizeof(aim_dd));
    w->rk = (aim_dd *)calloc(rk_n + 8u, sizeof(aim_dd));
    w->cmp = (aim_4c_pair_complex *)calloc(18u * nn, sizeof(aim_4c_pair_complex));
    ok = w->chi && w->psi && w->rc && w->rk && w->cmp;
    for (int h = 0; h < 2 && ok; ++h) {
        for (int k = 0; k < 4 && ok; ++k) {
            w->kll[h][k] = (double *)calloc(mL * mL, sizeof(double));
            w->kss[h][k] = (double *)calloc(mS * mS, sizeof(double));
            ok = w->kll[h][k] && w->kss[h][k];
        }
        for (int k = 0; k < 10 && ok; ++k) { w->ksl[h][k] = (double *)calloc(mS * mL, sizeof(double)); ok = w->ksl[h][k] != NULL; }
        w->zall[h] = (double *)calloc((2u * mL + 2u * mS) * n2, sizeof(double));
        w->zs[h][0] = (double *)calloc(mS * n2, sizeof(double));
        w->zs[h][1] = (double *)calloc(mS * n2, sizeof(double));
        w->g[h] = (double *)calloc(n2 * n2, sizeof(double));
        ok = ok && w->zall[h] && w->zs[h][0] && w->zs[h][1] && w->g[h];
        for (int r = 0; r < 2 && ok; ++r)
            for (int k = 0; k < 10 && ok; ++k) { w->acc[h][r][k] = (double *)calloc(nn, sizeof(double)); ok = w->acc[h][r][k] != NULL; }
    }
    int32_t rc_ops = AIM_OK;
    if (ok) {
        const int32_t i_mL = (int32_t)mL, i_mS = (int32_t)mS, i_n2 = (int32_t)n2, i_st = (int32_t)(2u * mL + 2u * mS);
        int64_t max_mn = (int64_t)i_n2 * (int64_t)i_n2;
        if ((int64_t)i_mS * i_n2 > max_mn) max_mn = (int64_t)i_mS * i_n2;
        if ((int64_t)i_mL * i_n2 > max_mn) max_mn = (int64_t)i_mL * i_n2;
        int32_t rc = aim_dd_operand_create(&w->op_kll, i_mL, i_mL, i_mL, 0, 6, NULL, NULL);
        if (rc == AIM_OK) rc = aim_dd_operand_create(&w->op_kss, i_mS, i_mS, i_mS, 0, 6, NULL, NULL);
        if (rc == AIM_OK) rc = aim_dd_operand_create(&w->op_ksl, i_mS, i_mL, i_mL, 0, 6, NULL, NULL);
        if (rc == AIM_OK) rc = aim_dd_operand_create(&w->op_zall, i_st, i_n2, i_st, 1, 6, NULL, NULL);
        if (rc == AIM_OK) rc = aim_dd_operand_create(&w->op_zs[0], i_mS, i_n2, i_mS, 1, 6, NULL, NULL);
        if (rc == AIM_OK) rc = aim_dd_operand_create(&w->op_zs[1], i_mS, i_n2, i_mS, 1, 6, NULL, NULL);
        if (rc == AIM_OK) rc = aim_dd_gemm_ws_create(&w->ws, max_mn);
        if (rc != AIM_OK) { ok = 0; rc_ops = rc; }
    }
    if (!ok) { aim_4c_fast_dd_work_free(w); return rc_ops != AIM_OK ? rc_ops : AIM_ERR_NOMEM; }
    *out = w;
    return AIM_OK;
}

/* The DD product of the three 1D Hermite coefficient tables of a pair, in the order and with the zero rule of the plan builder:
 * the term set is that of the double plan (terms whose double product is exactly zero are not stored). */
static aim_dd aim_4c_fast_dd_exact_sum(double a, double b)
{
    aim_dd r;
    aim_dd_two_sum(a, b, &r.hi, &r.lo);
    return r;
}

static aim_dd aim_4c_fast_dd_exact_prod(double a, double b)
{
    aim_dd r;
    aim_dd_two_prod(a, b, &r.hi, &r.lo);
    return r;
}

/* product centre of two primitives on one axis in DD: the coordinate itself when the centres coincide */
static aim_dd aim_4c_fast_dd_center(double alpha_a, double ca, double alpha_b, double cb, aim_dd p)
{
    if (ca == cb) return aim_dd_from_double(ca);
    const aim_dd num = aim_dd_add(aim_4c_fast_dd_exact_prod(alpha_a, ca), aim_4c_fast_dd_exact_prod(alpha_b, cb));
    return aim_dd_div(num, p);
}

static int32_t aim_4c_fast_dd_plan_build(struct aim_4c_fast_plan *pl)
{
    const aim_wfx_4c_density *d = pl->density;
    aim_4c_fast_dd_plan *dp = (aim_4c_fast_dd_plan *)calloc(1, sizeof(*dp));
    if (!dp) return AIM_ERR_NOMEM;
    int32_t rc = AIM_OK;
    const size_t G = (size_t)pl->n_rg;
    const size_t n = (size_t)pl->n, n2 = 2u * n;
    aim_dd *ex[3] = {NULL, NULL, NULL};
    double *dex[3] = {NULL, NULL, NULL};
    dp->e16 = (aim_dd *)malloc((pl->n_t16 ? pl->n_t16 : 1u) * sizeof(aim_dd));
    dp->e24 = (aim_dd *)malloc((pl->n_t24 ? pl->n_t24 : 1u) * sizeof(aim_dd));
    dp->rg_p = (aim_dd *)malloc(pl->n_rgpair * sizeof(aim_dd));
    dp->rg_P = (aim_dd *)malloc(3u * pl->n_rgpair * sizeof(aim_dd));
    for (int k = 0; k < 3; ++k) {
        ex[k] = (aim_dd *)malloc((size_t)AIM_4C_FAST_E_CAP * sizeof(aim_dd));
        dex[k] = (double *)malloc((size_t)AIM_4C_FAST_E_CAP * sizeof(double));
    }
    if (!dp->e16 || !dp->e24 || !dp->rg_p || !dp->rg_P || !ex[0] || !ex[1] || !ex[2] || !dex[0] || !dex[1] || !dex[2]) {
        rc = AIM_ERR_NOMEM;
        goto done;
    }
    for (size_t a = 0; a < G; ++a) {
        for (size_t b = a; b < G; ++b) {
            const size_t id = aim_4c_fast_rg_index(a, b, G);
            const aim_prim_term *ta = &d->terms[pl->rg_rep[a]], *tb = &d->terms[pl->rg_rep[b]];
            dp->rg_p[id] = aim_4c_fast_dd_exact_sum(ta->alpha, tb->alpha);
            for (int k = 0; k < 3; ++k)
                dp->rg_P[3u * id + (size_t)k] = aim_4c_fast_dd_center(ta->alpha, ta->center[k], tb->alpha, tb->center[k], dp->rg_p[id]);
        }
    }
    for (size_t gi = 0; gi < pl->n_rgpair && rc == AIM_OK; ++gi) {
        const aim_4c_fast_rgpair *g = &pl->rgp[gi];
        for (uint32_t ip = g->pair_beg; ip < g->pair_end && rc == AIM_OK; ++ip) {
            const aim_4c_fast_pair *pe = &pl->pairs[ip];
            const int32_t blk = pe->block;
            const int32_t mu = blk == AIM_4C_FAST_LL ? pl->l_prim[pe->row] : pl->s_prim[pe->row];
            const int32_t nu = blk == AIM_4C_FAST_SS ? pl->s_prim[pe->col] : pl->l_prim[pe->col];
            const aim_prim_term *ta = &d->terms[mu], *tb = &d->terms[nu];
            const aim_dd p = aim_4c_fast_dd_exact_sum(ta->alpha, tb->alpha);
            aim_dd P[3], ab2 = {0.0, 0.0};
            for (int k = 0; k < 3; ++k) {
                const aim_dd ab = aim_4c_fast_dd_exact_sum(ta->center[k], -tb->center[k]);
                ab2 = aim_dd_add(ab2, aim_dd_mul(ab, ab));
                P[k] = aim_4c_fast_dd_center(ta->alpha, ta->center[k], tb->alpha, tb->center[k], p);
            }
            /* mu_red = alpha_a alpha_b / p ; kab = exp(-mu_red |AB|^2) */
            const aim_dd mu_red = aim_dd_div(aim_4c_fast_dd_exact_prod(ta->alpha, tb->alpha), p);
            const aim_dd kab = aim_dd_exp(aim_dd_neg(aim_dd_mul(mu_red, ab2)));
            const double pd = ta->alpha + tb->alpha;
            double Pd[3], ab2d = 0.0;
            for (int k = 0; k < 3; ++k) {
                const double ab = ta->center[k] - tb->center[k];
                ab2d += ab * ab;
                Pd[k] = aim_4c_fast_product_center(ta->alpha, ta->center[k], tb->alpha, tb->center[k], pd);
            }
            const double kabd = exp(-(ta->alpha * tb->alpha / pd) * ab2d);
            int32_t deg[3];
            size_t off[3];
            for (int k = 0; k < 3; ++k) {
                const int32_t la = ta->exp_xyz[k], lb = tb->exp_xyz[k];
                aim_md_1d_gen_dyn(la, lb, pd, Pd[k] - ta->center[k], Pd[k] - tb->center[k], k == 0 ? kabd : 1.0, dex[k]);
                const aim_dd PA = aim_dd_add(P[k], aim_dd_from_double(-ta->center[k]));
                const aim_dd PB = aim_dd_add(P[k], aim_dd_from_double(-tb->center[k]));
                aim_dd_md_1d_gen(la, lb, p, PA, PB, k == 0 ? kab : aim_dd_from_double(1.0), ex[k]);
                deg[k] = la + lb;
                off[k] = aim_4c_fast_e_offset(la, lb);
            }
            const int32_t is_sl = blk == AIM_4C_FAST_SL;
            aim_dd *dst = (is_sl ? dp->e24 : dp->e16) + pe->term_beg;
            size_t cnt = 0u;
            for (int32_t tt = 0; tt <= deg[0]; ++tt) {
                if (dex[0][off[0] + (size_t)tt] == 0.0) continue;
                for (int32_t uu = 0; uu <= deg[1]; ++uu) {
                    if (dex[0][off[0] + (size_t)tt] * dex[1][off[1] + (size_t)uu] == 0.0) continue;
                    for (int32_t vv = 0; vv <= deg[2]; ++vv) {
                        const double ev = dex[0][off[0] + (size_t)tt] * dex[1][off[1] + (size_t)uu] * dex[2][off[2] + (size_t)vv];
                        if (ev == 0.0) continue;
                        if (cnt >= (size_t)pe->n_terms) { rc = AIM_ERR_PARSE; continue; } /* the DD walk must reproduce the double one */
                        dst[cnt++] = aim_dd_mul(aim_dd_mul(ex[0][off[0] + (size_t)tt], ex[1][off[1] + (size_t)uu]),
                                                ex[2][off[2] + (size_t)vv]);
                    }
                }
            }
            if (cnt != (size_t)pe->n_terms) rc = AIM_ERR_PARSE; /* the DD term walk must reproduce the double one */
        }
    }
    if (rc != AIM_OK) goto done;
    {
        const int32_t i_mL = pl->mL, i_mS = pl->mS, i_n2 = (int32_t)n2, i_st = 2 * pl->mL + 2 * pl->mS;
        const double *cs = pl->cstack;
        const size_t mL = (size_t)pl->mL, mS = (size_t)pl->mS;
        rc = aim_dd_operand_create(&dp->c_blk[0], i_mL, i_n2, i_mL, 1, 0, cs, NULL);
        if (rc == AIM_OK) rc = aim_dd_operand_create(&dp->c_blk[1], i_mL, i_n2, i_mL, 1, 0, cs + mL * n2, NULL);
        if (rc == AIM_OK) rc = aim_dd_operand_create(&dp->c_blk[2], i_mS, i_n2, i_mS, 1, 0, cs + 2u * mL * n2, NULL);
        if (rc == AIM_OK) rc = aim_dd_operand_create(&dp->c_blk[3], i_mS, i_n2, i_mS, 1, 0, cs + (2u * mL + mS) * n2, NULL);
        if (rc == AIM_OK) rc = aim_dd_operand_create(&dp->ct_all, i_st, i_n2, i_st, 1, 0, cs, NULL);
    }
    if (rc == AIM_OK) {
        dp->bytes = (uint64_t)(pl->n_t16 + pl->n_t24) * sizeof(aim_dd) + (uint64_t)pl->n_rgpair * 4u * sizeof(aim_dd);
        for (int k = 0; k < 4; ++k) dp->bytes += (uint64_t)aim_dd_operand_bytes(dp->c_blk[k]);
        dp->bytes += (uint64_t)aim_dd_operand_bytes(dp->ct_all);
        pl->dd = dp;
        dp = NULL;
    }
done:
    for (int k = 0; k < 3; ++k) { free(ex[k]); free(dex[k]); }
    aim_4c_fast_dd_plan_free(dp);
    return rc;
}

/* chi_mu in DD: exp(-alpha r^2) once per radial group, then the Cartesian monomial */
static int32_t aim_4c_fast_dd_prim_values(const struct aim_4c_fast_plan *pl, aim_4c_fast_dd_work *w, const double xyz[3])
{
    const aim_wfx_4c_density *d = pl->density;
    for (int32_t g = 0; g < pl->n_rg; ++g) {
        const aim_prim_term *t = &d->terms[pl->rg_rep[g]];
        aim_dd dx[3], r2 = {0.0, 0.0};
        for (int k = 0; k < 3; ++k) {
            dx[k] = aim_4c_fast_dd_exact_sum(xyz[k], -t->center[k]);
            r2 = aim_dd_add(r2, aim_dd_mul(dx[k], dx[k]));
        }
        const aim_dd arg = aim_dd_mul_d(r2, t->alpha);
        aim_dd env = {0.0, 0.0};
        if (arg.hi < 746.0) env = aim_dd_exp(aim_dd_neg(arg)); /* the legacy cut: exp(-x) is +0 in binary64 for x >= 746 */
        if (!isfinite(env.hi) || !isfinite(env.lo)) return AIM_ERR_RANGE;
        for (int32_t mu = 0; mu < d->n_prims; ++mu) {
            if (pl->rg_of_prim[mu] != g) continue;
            const aim_prim_term *tm = &d->terms[mu];
            aim_dd v = env;
            if (v.hi != 0.0) {
                for (int k = 0; k < 3; ++k) for (int32_t q = 0; q < tm->exp_xyz[k]; ++q) v = aim_dd_mul(v, dx[k]);
            }
            w->chi[mu] = v;
        }
    }
    for (int32_t mu = 0; mu < d->n_prims; ++mu) if (pl->rg_of_prim[mu] < 0) w->chi[mu] = aim_dd_from_double(0.0);
    return AIM_OK;
}

static aim_dd aim_4c_fast_dd_dot_d(const double *a, const aim_dd *b, size_t n)
{
    aim_dd acc = {0.0, 0.0};
    for (size_t i = 0; i < n; ++i) acc = aim_dd_add(acc, aim_dd_mul_d(b[i], a[i]));
    return acc;
}

static aim_dd aim_4c_fast_dd_half(aim_dd a) { aim_dd r = {0.5 * a.hi, 0.5 * a.lo}; return r; }

/* element (p, q) of a (hi, lo) double-array pair */
#define AIM_4C_FDD_GET(H, L, I) ((aim_dd){(H)[(I)], (L)[(I)]})

static void aim_4c_fast_dd_put(aim_4c_pair_complex *hi, aim_4c_pair_complex *lo, size_t i, aim_dd re, aim_dd im)
{
    hi[i].re = re.hi; hi[i].im = im.hi;
    if (lo) { lo[i].re = re.lo; lo[i].im = im.lo; }
}

AIM_INTERNAL int32_t aim_4c_fast_fields_at_dd(
    const struct aim_4c_fast_plan *pl, struct aim_4c_fast_work *wd, const double xyz[3],
    aim_4c_pair_complex *values, aim_4c_pair_complex *values_lo)
{
    if (!pl || !pl->dd || !wd || !wd->dd || !xyz || !values) return AIM_ERR_ARG;
    const aim_4c_fast_dd_plan *dp = pl->dd;
    aim_4c_fast_dd_work *w = wd->dd;
    const size_t n = (size_t)pl->n, n2 = 2u * n, nn = n * n, mL = (size_t)pl->mL, mS = (size_t)pl->mS;
    const size_t stack = 2u * mL + 2u * mS;
    int32_t rc = aim_4c_fast_dd_prim_values(pl, w, xyz);
    if (rc != AIM_OK) return rc;
    /* psi_{c,p} = sum_mu C_{mu c p} chi_mu */
    for (int32_t c = 0; c < 4; ++c) {
        const int32_t is_s = c >= 2;
        const size_t cnt = is_s ? mS : mL;
        const size_t base = c == 0 ? 0u : c == 1 ? mL : c == 2 ? 2u * mL : 2u * mL + mS;
        const int32_t *prim = is_s ? pl->s_prim : pl->l_prim;
        aim_dd *out = w->psi + (size_t)c * n2;
        for (size_t j = 0; j < n2; ++j) out[j] = aim_dd_from_double(0.0);
        for (size_t i = 0; i < cnt; ++i) {
            const aim_dd x = w->chi[prim[i]];
            if (x.hi == 0.0 && x.lo == 0.0) continue;
            const double *row = pl->cstack + (base + i) * n2;
            for (size_t j = 0; j < n2; ++j) if (row[j] != 0.0) out[j] = aim_dd_add(out[j], aim_dd_mul_d(x, row[j]));
        }
    }
    /* local sources: the exactly Hermitian block formulas of the dense path, in DD */
    {
        const aim_dd *l0r = w->psi, *l0i = w->psi + n, *l1r = w->psi + 2u * n, *l1i = w->psi + 3u * n;
        const aim_dd *s2r = w->psi + 4u * n, *s2i = w->psi + 5u * n, *s3r = w->psi + 6u * n, *s3i = w->psi + 7u * n;
        aim_4c_pair_complex *src_hi = values + (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_SOURCE_X * nn;
        aim_4c_pair_complex *src_lo = values_lo ? values_lo + (size_t)AIM_4C_PAIR_TRANSITION_CURRENT_SOURCE_X * nn : NULL;
        /* accumulate the current sources in DD in acc[.][.][0..2] first */
        for (int a = 0; a < 3; ++a) for (int h = 0; h < 2; ++h) { memset(w->acc[h][0][a], 0, nn * sizeof(double)); memset(w->acc[h][1][a], 0, nn * sizeof(double)); }
        for (size_t p = 0; p < n; ++p) {
            for (size_t q = 0; q < n; ++q) {
                const size_t pq = p * n + q;
                aim_dd re = aim_dd_add(aim_dd_add(aim_dd_mul(l0r[p], l0r[q]), aim_dd_mul(l0i[p], l0i[q])),
                                       aim_dd_add(aim_dd_mul(l1r[p], l1r[q]), aim_dd_mul(l1i[p], l1i[q])));
                re = aim_dd_add(re, aim_dd_add(aim_dd_add(aim_dd_mul(s2r[p], s2r[q]), aim_dd_mul(s2i[p], s2i[q])),
                                               aim_dd_add(aim_dd_mul(s3r[p], s3r[q]), aim_dd_mul(s3i[p], s3i[q]))));
                aim_dd im = aim_dd_add(aim_dd_sub(aim_dd_mul(l0r[p], l0i[q]), aim_dd_mul(l0i[p], l0r[q])),
                                       aim_dd_sub(aim_dd_mul(l1r[p], l1i[q]), aim_dd_mul(l1i[p], l1r[q])));
                im = aim_dd_add(im, aim_dd_add(aim_dd_sub(aim_dd_mul(s2r[p], s2i[q]), aim_dd_mul(s2i[p], s2r[q])),
                                               aim_dd_sub(aim_dd_mul(s3r[p], s3i[q]), aim_dd_mul(s3i[p], s3r[q]))));
                if (p == q) im = aim_dd_from_double(0.0); /* a Hermitian diagonal: exactly zero (the antisymmetric combination of equal products) */
                aim_4c_fast_dd_put(values, values_lo, pq, aim_dd_neg(re), aim_dd_neg(im));
                /* z blocks of the current sources */
                const aim_dd z00r = aim_dd_neg(aim_dd_add(aim_dd_mul(s2r[p], l0r[q]), aim_dd_mul(s2i[p], l0i[q])));
                const aim_dd z00i = aim_dd_neg(aim_dd_sub(aim_dd_mul(s2r[p], l0i[q]), aim_dd_mul(s2i[p], l0r[q])));
                const aim_dd z01r = aim_dd_neg(aim_dd_add(aim_dd_mul(s2r[p], l1r[q]), aim_dd_mul(s2i[p], l1i[q])));
                const aim_dd z01i = aim_dd_neg(aim_dd_sub(aim_dd_mul(s2r[p], l1i[q]), aim_dd_mul(s2i[p], l1r[q])));
                const aim_dd z10r = aim_dd_neg(aim_dd_add(aim_dd_mul(s3r[p], l0r[q]), aim_dd_mul(s3i[p], l0i[q])));
                const aim_dd z10i = aim_dd_neg(aim_dd_sub(aim_dd_mul(s3r[p], l0i[q]), aim_dd_mul(s3i[p], l0r[q])));
                const aim_dd z11r = aim_dd_neg(aim_dd_add(aim_dd_mul(s3r[p], l1r[q]), aim_dd_mul(s3i[p], l1i[q])));
                const aim_dd z11i = aim_dd_neg(aim_dd_sub(aim_dd_mul(s3r[p], l1i[q]), aim_dd_mul(s3i[p], l1r[q])));
                const aim_dd rs[3] = {aim_dd_add(z01r, z10r), aim_dd_add(z01i, aim_dd_neg(z10i)), aim_dd_sub(z00r, z11r)};
                const aim_dd is[3] = {aim_dd_add(z01i, z10i), aim_dd_add(aim_dd_neg(z01r), z10r), aim_dd_sub(z00i, z11i)};
                /* add_sym_block: mat[pq] += (re, im), mat[qp] += (re, -im) */
                for (int a = 0; a < 3; ++a) {
                    const size_t qp = q * n + p;
                    aim_dd v;
                    v = aim_dd_add(AIM_4C_FDD_GET(w->acc[0][0][a], w->acc[1][0][a], pq), rs[a]); w->acc[0][0][a][pq] = v.hi; w->acc[1][0][a][pq] = v.lo;
                    v = aim_dd_add(AIM_4C_FDD_GET(w->acc[0][1][a], w->acc[1][1][a], pq), is[a]); w->acc[0][1][a][pq] = v.hi; w->acc[1][1][a][pq] = v.lo;
                    v = aim_dd_add(AIM_4C_FDD_GET(w->acc[0][0][a], w->acc[1][0][a], qp), rs[a]); w->acc[0][0][a][qp] = v.hi; w->acc[1][0][a][qp] = v.lo;
                    v = aim_dd_sub(AIM_4C_FDD_GET(w->acc[0][1][a], w->acc[1][1][a], qp), is[a]); w->acc[0][1][a][qp] = v.hi; w->acc[1][1][a][qp] = v.lo;
                }
            }
        }
        for (int a = 0; a < 3; ++a)
            for (size_t i = 0; i < nn; ++i)
                aim_4c_fast_dd_put(src_hi + (size_t)a * nn, src_lo ? src_lo + (size_t)a * nn : NULL, i,
                                   AIM_4C_FDD_GET(w->acc[0][0][a], w->acc[1][0][a], i), AIM_4C_FDD_GET(w->acc[0][1][a], w->acc[1][1][a], i));
    }

    /* kernel blocks in DD: one radial-group pair at a time */
    for (size_t gi = 0; gi < pl->n_rgpair; ++gi) {
        const aim_4c_fast_rgpair *g = &pl->rgp[gi];
        if (g->pair_beg == g->pair_end) continue;
        const int32_t l_c = g->lmax + 1, l_k = g->lmax_sl >= 0 ? g->lmax_sl + 2 : -1;
        rc = aim_dd_pair_radial(dp->rg_p[gi], &dp->rg_P[3u * gi], xyz, l_c, l_k, w->rc, w->rk);
        if (rc != AIM_OK) return rc;
        const aim_dd *rcv = w->rc, *rkv = w->rk;
        for (uint32_t ip = g->pair_beg; ip < g->pair_end; ++ip) {
            const aim_4c_fast_pair *pe = &pl->pairs[ip];
            if (pe->block == AIM_4C_FAST_SL) {
                const aim_4c_fast_term24 *t = pl->t24 + pe->term_beg;
                const aim_dd *e = dp->e24 + pe->term_beg;
                aim_dd acc[10];
                for (int k = 0; k < 10; ++k) acc[k] = aim_dd_from_double(0.0);
                for (uint16_t k = 0; k < pe->n_terms; ++k) {
                    acc[0] = aim_dd_add(acc[0], aim_dd_mul(e[k], rcv[t[k].i000]));
                    acc[1] = aim_dd_add(acc[1], aim_dd_mul(e[k], rcv[t[k].i100]));
                    acc[2] = aim_dd_add(acc[2], aim_dd_mul(e[k], rcv[t[k].i010]));
                    acc[3] = aim_dd_add(acc[3], aim_dd_mul(e[k], rcv[t[k].i010 + 1u]));
                    acc[4] = aim_dd_add(acc[4], aim_dd_mul(e[k], rkv[t[k].i200]));
                    acc[5] = aim_dd_add(acc[5], aim_dd_mul(e[k], rkv[t[k].i110]));
                    acc[6] = aim_dd_add(acc[6], aim_dd_mul(e[k], rkv[t[k].i110 + 1u]));
                    acc[7] = aim_dd_add(acc[7], aim_dd_mul(e[k], rkv[t[k].i020]));
                    acc[8] = aim_dd_add(acc[8], aim_dd_mul(e[k], rkv[t[k].i020 + 1u]));
                    acc[9] = aim_dd_add(acc[9], aim_dd_mul(e[k], rkv[t[k].i020 + 2u]));
                }
                const size_t at = (size_t)pe->row * mL + (size_t)pe->col;
                for (int k = 0; k < 10; ++k) {
                    const aim_dd v = k >= 4 ? aim_4c_fast_dd_half(acc[k]) : acc[k];
                    w->ksl[0][k][at] = v.hi; w->ksl[1][k][at] = v.lo;
                }
            } else {
                const aim_4c_fast_term16 *t = pl->t16 + pe->term_beg;
                const aim_dd *e = dp->e16 + pe->term_beg;
                aim_dd acc[4];
                for (int k = 0; k < 4; ++k) acc[k] = aim_dd_from_double(0.0);
                for (uint16_t k = 0; k < pe->n_terms; ++k) {
                    acc[0] = aim_dd_add(acc[0], aim_dd_mul(e[k], rcv[t[k].i000]));
                    acc[1] = aim_dd_add(acc[1], aim_dd_mul(e[k], rcv[t[k].i100]));
                    acc[2] = aim_dd_add(acc[2], aim_dd_mul(e[k], rcv[t[k].i010]));
                    acc[3] = aim_dd_add(acc[3], aim_dd_mul(e[k], rcv[t[k].i010 + 1u]));
                }
                double *(*kb)[4] = pe->block == AIM_4C_FAST_LL ? w->kll : w->kss;
                const size_t dim = pe->block == AIM_4C_FAST_LL ? mL : mS;
                const size_t a = (size_t)pe->row * dim + (size_t)pe->col, b = (size_t)pe->col * dim + (size_t)pe->row;
                for (int k = 0; k < 4; ++k) {
                    kb[0][k][a] = acc[k].hi; kb[1][k][a] = acc[k].lo;
                    kb[0][k][b] = acc[k].hi; kb[1][k][b] = acc[k].lo;
                }
            }
        }
    }

    const int32_t i_n2 = (int32_t)n2, i_mL = (int32_t)mL, i_mS = (int32_t)mS, i_st = (int32_t)stack;
    /* charge type: fields 1..4 = Hermitian part of -C^+ K C */
    for (int32_t k = 0; k < 4; ++k) {
        rc = aim_dd_operand_update(w->op_kll, w->kll[0][k], w->kll[1][k]);
        if (rc == AIM_OK) rc = aim_dd_gemm(w->ws, 0, 0, i_mL, i_n2, i_mL, w->op_kll, dp->c_blk[0], w->zall[0], w->zall[1]);
        if (rc == AIM_OK) rc = aim_dd_gemm(w->ws, 0, 0, i_mL, i_n2, i_mL, w->op_kll, dp->c_blk[1], w->zall[0] + mL * n2, w->zall[1] + mL * n2);
        if (rc == AIM_OK) rc = aim_dd_operand_update(w->op_kss, w->kss[0][k], w->kss[1][k]);
        if (rc == AIM_OK) rc = aim_dd_gemm(w->ws, 0, 0, i_mS, i_n2, i_mS, w->op_kss, dp->c_blk[2], w->zall[0] + 2u * mL * n2, w->zall[1] + 2u * mL * n2);
        if (rc == AIM_OK) rc = aim_dd_gemm(w->ws, 0, 0, i_mS, i_n2, i_mS, w->op_kss, dp->c_blk[3], w->zall[0] + (2u * mL + mS) * n2, w->zall[1] + (2u * mL + mS) * n2);
        if (rc == AIM_OK) rc = aim_dd_operand_update(w->op_zall, w->zall[0], w->zall[1]);
        if (rc == AIM_OK) rc = aim_dd_gemm(w->ws, 1, 0, i_n2, i_n2, i_st, dp->ct_all, w->op_zall, w->g[0], w->g[1]);
        if (rc != AIM_OK) return rc;
        const size_t fo = (size_t)(1 + k) * nn;
        for (size_t p = 0; p < n; ++p) {
            for (size_t q = p; q < n; ++q) {
                const aim_dd re_pq = aim_dd_neg(aim_dd_add(AIM_4C_FDD_GET(w->g[0], w->g[1], p * n2 + q), AIM_4C_FDD_GET(w->g[0], w->g[1], (n + p) * n2 + n + q)));
                const aim_dd im_pq = aim_dd_neg(aim_dd_sub(AIM_4C_FDD_GET(w->g[0], w->g[1], p * n2 + n + q), AIM_4C_FDD_GET(w->g[0], w->g[1], (n + p) * n2 + q)));
                const aim_dd re_qp = aim_dd_neg(aim_dd_add(AIM_4C_FDD_GET(w->g[0], w->g[1], q * n2 + p), AIM_4C_FDD_GET(w->g[0], w->g[1], (n + q) * n2 + n + p)));
                const aim_dd im_qp = aim_dd_neg(aim_dd_sub(AIM_4C_FDD_GET(w->g[0], w->g[1], q * n2 + n + p), AIM_4C_FDD_GET(w->g[0], w->g[1], (n + q) * n2 + p)));
                aim_4c_fast_dd_put(values + fo, values_lo ? values_lo + fo : NULL, p * n + q,
                                   aim_4c_fast_dd_half(aim_dd_add(re_pq, re_qp)), aim_4c_fast_dd_half(aim_dd_sub(im_pq, im_qp)));
            }
        }
    }

    /* current type */
    for (int h = 0; h < 2; ++h)
        for (int r = 0; r < 2; ++r)
            for (int32_t o = 0; o < 10; ++o) memset(w->acc[h][r][o], 0, nn * sizeof(double));
    for (int32_t kk = 0; kk < 10; ++kk) {
        int need[2][2] = {{0, 0}, {0, 0}};
        for (size_t t = 0; t < aim_4c_fast_n_cterms; ++t) {
            if (aim_4c_fast_cterms[t].kernel != kk) continue;
            for (int32_t c = 2; c <= 3; ++c) need[c - 2][aim_4c_fast_alpha_row[aim_4c_fast_cterms[t].axis][c]] = 1;
        }
        if (!(need[0][0] || need[0][1] || need[1][0] || need[1][1])) continue;
        rc = aim_dd_operand_update(w->op_ksl, w->ksl[0][kk], w->ksl[1][kk]);
        for (int32_t dd = 0; dd < 2 && rc == AIM_OK; ++dd)
            rc = aim_dd_gemm(w->ws, 0, 0, i_mS, i_n2, i_mL, w->op_ksl, dp->c_blk[dd], w->zs[0][dd], w->zs[1][dd]);
        if (rc == AIM_OK) rc = aim_dd_operand_update(w->op_zs[0], w->zs[0][0], w->zs[1][0]);
        if (rc == AIM_OK) rc = aim_dd_operand_update(w->op_zs[1], w->zs[0][1], w->zs[1][1]);
        if (rc != AIM_OK) return rc;
        for (int32_t c = 2; c <= 3; ++c) {
            for (int32_t dd = 0; dd < 2; ++dd) {
                if (!need[c - 2][dd]) continue;
                rc = aim_dd_gemm(w->ws, 1, 0, i_n2, i_n2, i_mS, dp->c_blk[c], w->op_zs[dd], w->g[0], w->g[1]);
                if (rc != AIM_OK) return rc;
                for (size_t t = 0; t < aim_4c_fast_n_cterms; ++t) {
                    const aim_4c_fast_cterm *ct = &aim_4c_fast_cterms[t];
                    if (ct->kernel != kk || aim_4c_fast_alpha_row[ct->axis][c] != dd) continue;
                    const int ar = aim_4c_fast_alpha_re[ct->axis][c], ai = aim_4c_fast_alpha_im[ct->axis][c];
                    const int s = ct->scale;
                    double *mr_h = w->acc[0][0][ct->out], *mr_l = w->acc[1][0][ct->out];
                    double *mi_h = w->acc[0][1][ct->out], *mi_l = w->acc[1][1][ct->out];
                    for (size_t p = 0; p < n; ++p) {
                        for (size_t q = 0; q < n; ++q) {
                            const aim_dd hr = aim_dd_add(AIM_4C_FDD_GET(w->g[0], w->g[1], p * n2 + q), AIM_4C_FDD_GET(w->g[0], w->g[1], (n + p) * n2 + n + q));
                            const aim_dd hi = aim_dd_sub(AIM_4C_FDD_GET(w->g[0], w->g[1], p * n2 + n + q), AIM_4C_FDD_GET(w->g[0], w->g[1], (n + p) * n2 + q));
                            /* m += -s * (ar hr - ai hi) ; mi += -s * (ar hi + ai hr), ar, ai in {-1, 0, 1} */
                            aim_dd tr = {0.0, 0.0}, ti = {0.0, 0.0};
                            if (ar > 0) { tr = aim_dd_add(tr, hr); ti = aim_dd_add(ti, hi); } else if (ar < 0) { tr = aim_dd_sub(tr, hr); ti = aim_dd_sub(ti, hi); }
                            if (ai > 0) { tr = aim_dd_sub(tr, hi); ti = aim_dd_add(ti, hr); } else if (ai < 0) { tr = aim_dd_add(tr, hi); ti = aim_dd_sub(ti, hr); }
                            const size_t pq = p * n + q;
                            aim_dd cr = AIM_4C_FDD_GET(mr_h, mr_l, pq), ci = AIM_4C_FDD_GET(mi_h, mi_l, pq);
                            cr = s > 0 ? aim_dd_sub(cr, tr) : aim_dd_add(cr, tr);
                            ci = s > 0 ? aim_dd_sub(ci, ti) : aim_dd_add(ci, ti);
                            mr_h[pq] = cr.hi; mr_l[pq] = cr.lo; mi_h[pq] = ci.hi; mi_l[pq] = ci.lo;
                        }
                    }
                }
            }
        }
    }
    for (int32_t o = 0; o < 10; ++o) {
        const size_t fo = (size_t)aim_4c_fast_out_field[o] * nn;
        for (size_t p = 0; p < n; ++p) {
            for (size_t q = p; q < n; ++q) {
                const size_t pq = p * n + q, qp = q * n + p;
                const aim_dd re = aim_dd_add(AIM_4C_FDD_GET(w->acc[0][0][o], w->acc[1][0][o], pq), AIM_4C_FDD_GET(w->acc[0][0][o], w->acc[1][0][o], qp));
                const aim_dd im = aim_dd_sub(AIM_4C_FDD_GET(w->acc[0][1][o], w->acc[1][1][o], pq), AIM_4C_FDD_GET(w->acc[0][1][o], w->acc[1][1][o], qp));
                aim_4c_fast_dd_put(values + fo, values_lo ? values_lo + fo : NULL, pq, re, im);
            }
        }
    }
    /* the lower triangles by Hermitian conjugation, hi and lo alike, so that hi + lo is exactly Hermitian */
    for (size_t f = 0; f < (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT; ++f) {
        aim_4c_pair_complex *mh = values + f * nn, *ml = values_lo ? values_lo + f * nn : NULL;
        for (size_t p = 0; p < n; ++p) {
            for (size_t q = p + 1u; q < n; ++q) {
                mh[q * n + p].re = mh[p * n + q].re; mh[q * n + p].im = -mh[p * n + q].im;
                if (ml) { ml[q * n + p].re = ml[p * n + q].re; ml[q * n + p].im = -ml[p * n + q].im; }
            }
        }
    }
    (void)aim_4c_fast_dd_dot_d;
    return AIM_OK;
}


/* Build the double-double data of a plan (once; shared, read-only). The bounds of the engine include them: checked from the dimensions
 * before anything is built, and again with the exact bytes of the operands. A refusal leaves the plan as it was. */
AIM_INTERNAL int32_t aim_4c_fast_dd_enable(struct aim_4c_fast_plan *plan)
{
    if (!plan) return AIM_ERR_ARG;
    if (plan->dd) return AIM_OK;
    /* the order range of the kit's R recursion: l_c = l_pair + 1 <= 16, l_k = l_pair + 2 <= 17 (aim_dd.h) */
    if (plan->max_lpair > 15) {
        aim_error_detail_set("the double-double evaluator covers Hermite orders up to l_pair = 15, the basis has %d", (int)plan->max_lpair);
        return AIM_ERR_UNSUPPORTED;
    }
    /* per worker: K hi/lo, the sliced K and Z operands (at most 6 slices each), Z and G hi/lo, the accumulators, the check buffer */
    const uint64_t mL = (uint64_t)plan->mL, mS = (uint64_t)plan->mS, nn = (uint64_t)plan->n, n2 = 2u * nn, st = 2u * mL + 2u * mS;
    const uint64_t k_doubles = 4u * mL * mL + 4u * mS * mS + 10u * mS * mL;
    const uint64_t op_doubles = 6u * (mL * mL + mS * mS + mS * mL + st * n2 + 2u * mS * n2);
    const uint64_t other = 2u * (st * n2 + 2u * mS * n2 + n2 * n2) + 4u * 10u * nn * nn + 8u * (uint64_t)plan->density->n_prims + 36u * nn * nn;
    const uint64_t dd_work = (2u * k_doubles + op_doubles + other) * sizeof(double);
    const uint64_t dd_shared_min = (uint64_t)(plan->n_t16 + plan->n_t24) * sizeof(aim_dd) + (uint64_t)plan->n_rgpair * 4u * sizeof(aim_dd);
    if (plan->plan_bytes + dd_shared_min > AIM_4C_FAST_PLAN_MAX_BYTES || plan->work_bytes + dd_work > AIM_4C_FAST_WORK_MAX_BYTES) {
        aim_error_detail_set("the double-double data of the fast four-component field engine would need at least %.1f MiB shared and %.1f MiB "
                             "per worker, above its limits of %.0f and %.0f MiB",
                             (double)(plan->plan_bytes + dd_shared_min) / 1048576.0, (double)(plan->work_bytes + dd_work) / 1048576.0,
                             (double)AIM_4C_FAST_PLAN_MAX_BYTES / 1048576.0, (double)AIM_4C_FAST_WORK_MAX_BYTES / 1048576.0);
        return AIM_ERR_UNSUPPORTED;
    }
    const int32_t rc = aim_4c_fast_dd_plan_build(plan);
    if (rc != AIM_OK) return rc;
    if (plan->plan_bytes + plan->dd->bytes > AIM_4C_FAST_PLAN_MAX_BYTES) {
        aim_error_detail_set("the double-double data of the fast four-component field engine would need %.1f MiB shared, above its limit of %.0f MiB",
                             (double)(plan->plan_bytes + plan->dd->bytes) / 1048576.0, (double)AIM_4C_FAST_PLAN_MAX_BYTES / 1048576.0);
        aim_4c_fast_dd_plan_free(plan->dd);
        plan->dd = NULL;
        return AIM_ERR_UNSUPPORTED;
    }
    plan->plan_bytes += plan->dd->bytes;
    plan->work_bytes += dd_work;
    return AIM_OK;
}

/* ---- when the DD evaluator runs, what it records, and how it is reported ------------------------------------------- */
static uint64_t aim_4c_fast_dd_hash(const double xyz[3])
{
    uint64_t h = UINT64_C(0xcbf29ce484222325);
    unsigned char b[3 * sizeof(double)];
    memcpy(b, xyz, sizeof(b));
    for (size_t i = 0; i < sizeof(b); ++i) { h ^= (uint64_t)b[i]; h *= UINT64_C(0x100000001b3); }
    return h ^ (h >> 29);
}

/* 0: double only; 1: double, then the point is also evaluated in DD and compared; 2: the point is evaluated in DD */
static int32_t aim_4c_fast_dd_decide(
    const struct aim_4c_fast_plan *pl, aim_4c_fast_stats *st, const double xyz[3], int32_t *near_out)
{
    static const double radii[3] = AIM_4C_FAST_POINT_RADII;
    const aim_4c_fast_dd_policy *po = &pl->dd_policy;
    if (!pl->dd || po->mode == 0) return 0;
    double d2min = INFINITY;
    for (int32_t i = 0; i < po->n_nuc; ++i) {
        const double dx = xyz[0] - po->nuc[3 * i], dy = xyz[1] - po->nuc[3 * i + 1], dz = xyz[2] - po->nuc[3 * i + 2];
        const double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < d2min) d2min = d2;
    }
    ++st->points;
    for (int32_t k = 0; k < 3; ++k) st->points_in[k] += d2min < radii[k] * radii[k] ? 1 : 0;
    const int32_t is_near = d2min < po->near_r * po->near_r;
    if (near_out) *near_out = is_near;
    if (po->mode == 2 && is_near) return 2;
    const uint32_t rate = is_near ? po->rate_near : po->rate_far;
    return rate > 0u && aim_4c_fast_dd_hash(xyz) % rate == 0u ? 1 : 0;
}

static double aim_4c_fast_dd_nearest_r(const aim_4c_fast_dd_policy *po, const double xyz[3])
{
    double best = INFINITY;
    for (int32_t i = 0; i < po->n_nuc; ++i) {
        const double dx = xyz[0] - po->nuc[3 * i], dy = xyz[1] - po->nuc[3 * i + 1], dz = xyz[2] - po->nuc[3 * i + 2];
        const double r = sqrt(dx * dx + dy * dy + dz * dz);
        if (r < best) best = r;
    }
    return best;
}

/* Evaluate the point in DD and compare its upper triangles with the double values: worst difference relative to max(1, the largest element of
 * the matrix) and in the unit of the Hermiticity gate, |difference| / (256 eps max(1, |element|)), over all eighteen matrices. A point whose
 * difference exceeds AIM_4C_FAST_DD_TOL takes the DD matrices (counted). */
AIM_INTERNAL void aim_4c_fast_dd_certify(
    const struct aim_4c_fast_plan *pl, struct aim_4c_fast_work *wd, const double xyz[3], aim_4c_pair_complex *dbl, int32_t near_nuc)
{
    aim_4c_fast_stats *st = wd->stats;
    const size_t n = (size_t)pl->n, nn = n * n;
    const int32_t rc = aim_4c_fast_fields_at_dd(pl, wd, xyz, wd->dd->cmp, NULL);
    if (rc != AIM_OK) { ++st->dd_failed; return; }
    double worst_rel = 0.0, worst_gate = 0.0;
    int32_t worst_field = -1;
    for (size_t f = 0; f < (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT; ++f) {
        const aim_4c_pair_complex *a = dbl + f * nn, *b = wd->dd->cmp + f * nn;
        double scale = 0.0, err = 0.0, gate = 0.0;
        for (size_t p = 0; p < n; ++p) {
            for (size_t q = p; q < n; ++q) {
                const size_t i = p * n + q;
                const double mag = fmax(fabs(b[i].re), fabs(b[i].im));
                if (mag > scale) scale = mag;
                const double e = fmax(fabs(a[i].re - b[i].re), fabs(a[i].im - b[i].im));
                if (e > err) err = e;
                const double g = e / (256.0 * DBL_EPSILON * fmax(1.0, mag));
                if (g > gate) gate = g;
            }
        }
        const double rel = err / fmax(scale, 1.0); /* the floor of the gate's own unit: a matrix of scale < 1 is judged by its absolute error */
        if (rel > worst_rel) worst_rel = rel;
        if (gate > worst_gate) { worst_gate = gate; worst_field = (int32_t)f; }
    }
    ++st->dd_certified;
    if (near_nuc) ++st->dd_near;
    if (worst_rel > st->dd_worst_rel) st->dd_worst_rel = worst_rel;
    if (worst_gate > st->dd_worst_gate) {
        st->dd_worst_gate = worst_gate;
        st->dd_worst_field = worst_field;
        st->dd_worst_r = aim_4c_fast_dd_nearest_r(&pl->dd_policy, xyz);
    }
    if (worst_rel > AIM_4C_FAST_DD_TOL) {
        ++st->dd_replaced;
        for (size_t f = 0; f < (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT; ++f)
            for (size_t p = 0; p < n; ++p)
                for (size_t q = p; q < n; ++q) dbl[f * nn + p * n + q] = wd->dd->cmp[f * nn + p * n + q];
    }
}

/* The DD value of a point, rounded to double, as the point's matrices (primary mode). */
static int32_t aim_4c_fast_dd_primary(
    const struct aim_4c_fast_plan *pl, struct aim_4c_fast_work *wd, const double xyz[3], aim_4c_pair_complex *values)
{
    aim_4c_fast_stats *st = wd->stats;
    const int32_t rc = aim_4c_fast_fields_at_dd(pl, wd, xyz, values, NULL);
    if (rc == AIM_OK) ++st->dd_primary; else ++st->dd_failed;
    return rc;
}

/* The double-engine entry of the field path: the matrices of a point, evaluated and certified by the policy of the plan. */
AIM_INTERNAL int32_t aim_4c_fast_fields_policy_at(
    const struct aim_4c_fast_plan *pl, struct aim_4c_fast_work *wd, const double xyz[3], aim_4c_pair_complex *values)
{
    int32_t near_nuc = 0;
    const int32_t decision = aim_4c_fast_dd_decide(pl, wd->stats, xyz, &near_nuc);
    if (decision == 2 && aim_4c_fast_dd_primary(pl, wd, xyz, values) == AIM_OK) return AIM_OK; /* a failure falls back to double, counted */
    const int32_t rc = aim_4c_fast_fields_at(pl, wd, xyz, values);
    if (rc == AIM_OK && decision == 1) aim_4c_fast_dd_certify(pl, wd, xyz, values, near_nuc);
    return rc;
}

/* the counters of all slots, summed (after the workers have finished) */
static void aim_4c_fast_stats_sum(const struct aim_4c_fast_plan *pl, aim_4c_fast_stats *tot)
{
    memset(tot, 0, sizeof(*tot));
    tot->dd_worst_field = -1;
    double best_gate = -1.0;
    for (int32_t i = 0; i < AIM_4C_FAST_SLOTS; ++i) {
        const aim_4c_fast_stats *s = &pl->slots[i];
        tot->retries += s->retries;
        tot->points += s->points;
        for (int32_t k = 0; k < 3; ++k) tot->points_in[k] += s->points_in[k];
        tot->dd_certified += s->dd_certified; tot->dd_near += s->dd_near; tot->dd_primary += s->dd_primary;
        tot->dd_failed += s->dd_failed; tot->dd_replaced += s->dd_replaced;
        if (s->dd_worst_rel > tot->dd_worst_rel) tot->dd_worst_rel = s->dd_worst_rel;
        if (s->dd_worst_gate > best_gate) {
            best_gate = s->dd_worst_gate;
            tot->dd_worst_gate = s->dd_worst_gate; tot->dd_worst_field = s->dd_worst_field; tot->dd_worst_r = s->dd_worst_r;
        }
    }
}

/* The DD events that call for attention (a point replaced by its DD values, a DD evaluation that failed), summed over the workers; the
 * driver reads it after they have finished, so that a note that cannot be stored or is cut short is still reported. */
AIM_INTERNAL int64_t aim_4c_fast_dd_events(const struct aim_4c_fast_plan *pl)
{
    if (!pl || !pl->slots) return 0;
    aim_4c_fast_stats t;
    aim_4c_fast_stats_sum(pl, &t);
    return t.dd_replaced + t.dd_failed;
}

/* Words for the run notes. Returns the number of characters written (0 when there is nothing to report). */
AIM_INTERNAL int32_t aim_4c_fast_dd_report(const struct aim_4c_fast_plan *pl, char *buf, size_t cap)
{
    if (!pl || !buf || cap == 0u) return 0;
    buf[0] = '\0';
    const aim_4c_fast_dd_policy *po = &pl->dd_policy;
    aim_4c_fast_stats t;
    aim_4c_fast_stats_sum(pl, &t);
    int w = 0;
    if (po->mode == 0 || !pl->dd) {
        w = snprintf(buf, cap, "double-double check off%s%s", po->reason ? ": " : "", po->reason ? po->reason : "");
    } else if (t.dd_certified == 0 && t.dd_primary == 0) {
        w = snprintf(buf, cap, "DD check: no point sampled%s", t.dd_failed > 0 ? ", some evaluations failed" : "");
    } else {
        if (t.dd_certified > 0)
            w = snprintf(buf, cap, "DD check: %lld points (%lld near a nucleus), worst relative |double - DD| %.1e, %.1e gate units (field %d, r = %.2g)",
                         (long long)t.dd_certified, (long long)t.dd_near, t.dd_worst_rel, t.dd_worst_gate, (int)t.dd_worst_field, t.dd_worst_r);
        if (t.dd_replaced > 0 && w > 0 && (size_t)w < cap)
            w += snprintf(buf + w, cap - (size_t)w, "; %lld above %.0e replaced by DD", (long long)t.dd_replaced, AIM_4C_FAST_DD_TOL);
        if (t.dd_primary > 0 && w >= 0 && (size_t)w < cap)
            w += snprintf(buf + w, cap - (size_t)w, "%s%lld points evaluated in DD", w > 0 ? "; " : "DD: ", (long long)t.dd_primary);
        if (t.dd_failed > 0 && w > 0 && (size_t)w < cap)
            w += snprintf(buf + w, cap - (size_t)w, "; %lld DD evaluations failed (double kept)", (long long)t.dd_failed);
    }
    return w > 0 ? (int32_t)w : 0;
}

/* Parse AIM_4C_FIELD_DD (off | certify[:far[:near]] | primary[:radius]) and set up the policy; the default is `certify` for a
 * fast-primary plan and `off` for the others. Builds the DD data when the mode needs them. */
static int32_t aim_4c_fast_dd_configure(struct aim_4c_fast_plan *pl, const aim_wfx_4c_density *d, int fast_primary)
{
    aim_4c_fast_dd_policy *po = &pl->dd_policy;
    memset(po, 0, sizeof(*po));
    po->rate_far = 4096u;
    po->rate_near = 256u;
    po->near_r = 0.1;
    po->mode = fast_primary ? 1 : 0;
    const char *env = getenv("AIM_4C_FIELD_DD");
    if (env && env[0] != '\0') {
        char word[32];
        const char *colon = strchr(env, ':');
        const size_t len = colon ? (size_t)(colon - env) : strlen(env);
        if (len == 0u || len >= sizeof(word)) { aim_error_detail_set("AIM_4C_FIELD_DD must be off, certify[:far[:near]] or primary[:radius], not '%s'", env); return AIM_ERR_ARG; }
        memcpy(word, env, len);
        word[len] = '\0';
        if (strcmp(word, "off") == 0) po->mode = 0;
        else if (strcmp(word, "certify") == 0 || strcmp(word, "primary") == 0) {
            po->mode = word[0] == 'c' ? 1 : 2;
            if (colon) {
                char *end = NULL;
                if (po->mode == 1) {
                    const unsigned long every = strtoul(colon + 1, &end, 10);
                    if (end == colon + 1 || every == 0ul || every > 100000000ul) { aim_error_detail_set("AIM_4C_FIELD_DD: bad sampling rate in '%s'", env); return AIM_ERR_ARG; }
                    po->rate_far = (uint32_t)every;
                    if (*end == ':') {
                        const unsigned long nr = strtoul(end + 1, &end, 10);
                        if (nr == 0ul || nr > 100000000ul || *end != '\0') { aim_error_detail_set("AIM_4C_FIELD_DD: bad near sampling rate in '%s'", env); return AIM_ERR_ARG; }
                        po->rate_near = (uint32_t)nr;
                    } else if (*end != '\0') { aim_error_detail_set("AIM_4C_FIELD_DD: bad value '%s'", env); return AIM_ERR_ARG; }
                } else {
                    const double r = strtod(colon + 1, &end);
                    if (end == colon + 1 || *end != '\0' || !(r > 0.0) || r > 10.0) { aim_error_detail_set("AIM_4C_FIELD_DD: bad radius in '%s'", env); return AIM_ERR_ARG; }
                    po->near_r = r;
                }
            }
        } else { aim_error_detail_set("AIM_4C_FIELD_DD must be off, certify[:far[:near]] or primary[:radius], not '%s'", env); return AIM_ERR_ARG; }
    }
    if (po->mode == 0) return AIM_OK;
    /* the nuclei: the points near them are the ones that the near-nucleus accuracy of the double engine matters for */
    po->n_nuc = 0;
    po->nuc = (double *)malloc((d->n_atoms > 0 ? (size_t)d->n_atoms : 1u) * 3u * sizeof(double));
    if (!po->nuc) { po->mode = 0; return AIM_ERR_NOMEM; }
    for (int32_t i = 0; i < d->n_atoms; ++i) {
        memcpy(&po->nuc[3 * po->n_nuc], &d->atom_xyz[3 * i], 3u * sizeof(double));
        ++po->n_nuc;
    }
    const int32_t rc = aim_4c_fast_dd_enable(pl);
    if (rc != AIM_OK) {
        /* asked for by name, it is a refusal (as the forced fast engine is); the default degrades to double and says so in the note */
        if (env && env[0] != '\0' && strcmp(env, "off") != 0) return rc;
        po->mode = 0;
        po->reason = rc == AIM_ERR_UNSUPPORTED ? "its data exceed the bounds of the engine or the orders of the kit" : "its data could not be built";
        return rc == AIM_ERR_NOMEM ? rc : AIM_OK;
    }
    return AIM_OK;
}


/* The policy in words, for the note of the start of a run. */
AIM_INTERNAL int32_t aim_4c_fast_dd_policy_text(const struct aim_4c_fast_plan *pl, char *buf, size_t cap)
{
    if (!pl || !buf || cap == 0u) return 0;
    const aim_4c_fast_dd_policy *po = &pl->dd_policy;
    int w = 0;
    if (po->mode == 0 || !pl->dd)
        w = snprintf(buf, cap, "double-double check off%s%s", po->reason ? ": " : "", po->reason ? po->reason : "");
    else if (po->mode == 1)
        w = snprintf(buf, cap, "DD check: 1 point in %u, 1 in %u within %.2g bohr of a nucleus", (unsigned)po->rate_far, (unsigned)po->rate_near, po->near_r);
    else
        w = snprintf(buf, cap, "DD evaluation within %.2g bohr of a nucleus, check of 1 point in %u elsewhere", po->near_r, (unsigned)po->rate_far);
    return w > 0 ? (int32_t)w : 0;
}

/* the scratch (doubles) that the fast ownership jet needs per worker, 0 when the plan has none */
AIM_INTERNAL size_t aim_4c_fast_jet_scratch(const struct aim_4c_fast_plan *pl)
{
    return pl && pl->jet ? pl->jet->scratch : 0u;
}

/* The driver states how many doubles of scratch each worker of its ownership field has: the jet is used only with that much (a driver
 * that never grants gets the legacy jet). Called before the workers start. */
AIM_INTERNAL void aim_4c_fast_jet_grant(struct aim_4c_fast_plan *pl, size_t doubles)
{
    if (pl && pl->jet) pl->jet->granted = doubles;
}

/* Which exact structures the plan uses: bit 0 the block-structured Kramers evaluation of the field matrices, bit 1 the fast order-1
 * ownership jet. */
AIM_INTERNAL int32_t aim_4c_fast_structure(const struct aim_4c_fast_plan *pl)
{
    return pl ? ((pl->kr ? 1 : 0) | (pl->jet ? 2 : 0)) : 0;
}

AIM_INTERNAL void aim_4c_fast_note_retry(struct aim_4c_fast_work *w)
{
    if (w && w->stats) ++w->stats->retries;
}

AIM_INTERNAL int64_t aim_4c_fast_retry_count(const struct aim_4c_fast_plan *plan)
{
    if (!plan || !plan->slots) return 0;
    int64_t n = 0;
    for (int32_t i = 0; i < AIM_4C_FAST_SLOTS; ++i) n += plan->slots[i].retries;
    return n;
}

/* The points that went through the DD policy (all of them when it is on): out[0] their number, out[1..3] those within 0.01, 0.03 and 0.1 bohr of
 * a nucleus. Returns 0 when the policy is off (nothing is counted then). Called after the workers have finished. */
AIM_INTERNAL int32_t aim_4c_fast_point_counts(const struct aim_4c_fast_plan *plan, int64_t out[4])
{
    if (!plan || !plan->slots || !out) return 0;
    aim_4c_fast_stats t;
    aim_4c_fast_stats_sum(plan, &t);
    out[0] = t.points;
    for (int32_t k = 0; k < 3; ++k) out[1 + k] = t.points_in[k];
    return t.points > 0 ? 1 : 0;
}

AIM_INTERNAL int32_t aim_4c_fast_select(const aim_wfx_4c_density *d, aim_4c_pair_transition_basis *basis)
{
    if (!d || !basis) return AIM_ERR_ARG;
    enum { ENGINE_AUTO = 0, ENGINE_LEGACY, ENGINE_FAST } mode = ENGINE_AUTO;
    const char *env = getenv("AIM_4C_FIELD_ENGINE");
    if (env && env[0] != '\0') {
        if (strcmp(env, "legacy") == 0) mode = ENGINE_LEGACY;
        else if (strcmp(env, "fast") == 0) mode = ENGINE_FAST;
        else if (strcmp(env, "auto") != 0) {
            aim_error_detail_set("AIM_4C_FIELD_ENGINE must be legacy, fast or auto, not '%s'", env);
            return AIM_ERR_ARG;
        }
    }
    basis->fast = NULL;
    basis->fast_primary = 0;
    basis->fast_reason = NULL;
    if (mode == ENGINE_LEGACY) return AIM_OK;
    {   /* a value that is not understood is a refusal in every mode, not a silent default */
        int wanted = 1;
        if (aim_4c_fast_env_switch("AIM_4C_FIELD_KRAMERS", &wanted) != AIM_OK || aim_4c_fast_env_switch("AIM_4C_FIELD_JET", &wanted) != AIM_OK)
            return AIM_ERR_ARG;
    }
    const int large = d->n_prims > 512 || d->n_active_spinors > 256;
    struct aim_4c_fast_plan *pl = NULL;
    const int32_t rc = aim_4c_fast_plan_build(d, basis, &pl);
    if (rc != AIM_OK) {
        if (mode == ENGINE_FAST) return rc; /* forced: a refusal, with the reason in aim_last_error_detail() */
        basis->fast_reason = rc == AIM_ERR_UNSUPPORTED ? "fast_plan_unsupported_or_over_bound" : "fast_plan_failed";
        return rc == AIM_ERR_NOMEM ? rc : AIM_OK; /* auto: the legacy engine stays and the reason is named */
    }
    basis->fast = pl;
    basis->fast_primary = (large || mode == ENGINE_FAST) ? 1 : 0;
    const int32_t rc_dd = aim_4c_fast_dd_configure(pl, d, basis->fast_primary);
    if (rc_dd != AIM_OK) {
        aim_4c_fast_plan_free(pl);
        basis->fast = NULL;
        basis->fast_primary = 0;
        return rc_dd;
    }
    return AIM_OK;
}

AIM_INTERNAL uint64_t aim_4c_fast_plan_bytes(const struct aim_4c_fast_plan *plan) { return plan ? plan->plan_bytes : 0u; }
AIM_INTERNAL uint64_t aim_4c_fast_work_bytes(const struct aim_4c_fast_plan *plan) { return plan ? plan->work_bytes : 0u; }
