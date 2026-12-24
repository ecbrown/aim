/*
 * aim_mc_iqa_engine.c — Pair sums of the Shahbazian MC-IQA literature comparator
 *
 * The inter-basin and intra-basin Coulomb integrals of the MC-IQA partition are six-dimensional,
 *
 *     B_m(p, q) = int_{Omega_p} dr1 int_{Omega_q} dr2  T_m(r1) S_m(r2) / |r1 - r2|,
 *
 * and this file evaluates them on the quadrature cloud of the zero-flux basins of Gamma_MC (the leaf samples of the
 * Biegler-Koenig flow: a point, a weight and the basin that owns it). The cloud is used as it is: the basin of every
 * point is the one the flow gave it, and no basin is recomputed here. A mode is one separable term of a pair density.
 *
 * The sum over pairs of cloud points is a Barnes-Hut treecode. One octree is built over the sources of each basin, so that a
 * source basin is never mixed with another; a node carries real solid-harmonic multipole moments about the weight centroid of
 * its points, up to an order that the caller sets, and a target takes the multipole potential of every node that is
 * farther than its bounding radius over theta, and the direct sum over the points of the other leaves. The coincident point
 * (a point with itself) is left out of the double sum, and the cell integral that the leaving-out misses is added back with
 * the model of a sphere of the point's own volume:  int_cell int_cell 1/|r - r'| = (6/5) w^2 / R_w,  (4 pi / 3) R_w^3 = w.
 * The error of the sum is therefore that of the cloud's quadrature (an estimate of it is the difference between two clouds),
 * and the error of the multipole expansion, which tests/test_legacy_mc_iqa.c bounds against the direct sum of the same cloud.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#ifdef AIM_ENABLE_LEGACY_LITERATURE

#define AIM_MCIQA_PMAX 8
#define AIM_MCIQA_NCOEF(p) (((p) + 1) * ((p) + 1))
#define AIM_MCIQA_BATCH 4
#define AIM_MCIQA_STACK 512

typedef struct aim_mciqa_node {
    double  c[3];      /* weight centroid of the points of the node */
    double  radius;    /* largest distance of a point of the node from c */
    int32_t lo, hi;    /* the points of the node in the sorted arrays */
    int32_t child[8];
    int32_t n_child;
} aim_mciqa_node;

typedef struct aim_mciqa_tree {
    int32_t         n;
    double         *xyz;   /* [3 n], sorted */
    int32_t        *orig;  /* [n] index in the cloud */
    aim_mciqa_node *nodes;
    int32_t         n_nodes, cap_nodes;
    double         *mom;   /* [n_nodes * AIM_MCIQA_BATCH * ncoef] */
} aim_mciqa_tree;

typedef struct aim_mciqa_kv {
    uint64_t key;
    int32_t  idx;
} aim_mciqa_kv;

static inline int aim_mciqa_pos(int l, int m, int sn)
{
    return l * l + (m == 0 ? 0 : 2 * m - 1 + sn);
}

/* Unnormalized real regular solid harmonics R_l^m (cosine and sine parts) of (x, y, z) up to order p:
 * R_l^m = Pi_l^m(z, r^2) {Re, Im}(x + i y)^m, with (l - m) Pi_l^m = (2 l - 1) z Pi_{l-1}^m - (l + m - 1) r^2 Pi_{l-2}^m and
 * Pi_m^m = (-1)^m (2 m - 1)!!. 1 / |D - y| = sum_{l,m} w_lm [R^c_lm(y) S^c_lm(D) + R^s_lm(y) S^s_lm(D)] for |y| < |D|, with
 * S = R / r^(2 l + 1) and w_lm = (2 - delta_m0) (l - m)! / (l + m)!. */
static void aim_mciqa_solid_regular(int p, double x, double y, double z, double *R)
{
    const double r2 = x * x + y * y + z * z;
    double rc[AIM_MCIQA_PMAX + 1], rs[AIM_MCIQA_PMAX + 1];
    rc[0] = 1.0;
    rs[0] = 0.0;
    for (int m = 1; m <= p; ++m) {
        rc[m] = x * rc[m - 1] - y * rs[m - 1];
        rs[m] = x * rs[m - 1] + y * rc[m - 1];
    }
    double pmm = 1.0;
    for (int m = 0; m <= p; ++m) {
        R[aim_mciqa_pos(m, m, 0)] = pmm * rc[m];
        if (m > 0) R[aim_mciqa_pos(m, m, 1)] = pmm * rs[m];
        if (m + 1 <= p) {
            const double p1 = (double)(2 * m + 1) * z * pmm;
            R[aim_mciqa_pos(m + 1, m, 0)] = p1 * rc[m];
            if (m > 0) R[aim_mciqa_pos(m + 1, m, 1)] = p1 * rs[m];
            double pa = pmm, pb = p1;
            for (int l = m + 2; l <= p; ++l) {
                const double pc = ((double)(2 * l - 1) * z * pb - (double)(l + m - 1) * r2 * pa) / (double)(l - m);
                R[aim_mciqa_pos(l, m, 0)] = pc * rc[m];
                if (m > 0) R[aim_mciqa_pos(l, m, 1)] = pc * rs[m];
                pa = pb;
                pb = pc;
            }
        }
        pmm *= -(double)(2 * m + 1);
    }
}

static void aim_mciqa_solid_irregular(int p, double x, double y, double z, double *S)
{
    aim_mciqa_solid_regular(p, x, y, z, S);
    const double invr = 1.0 / sqrt(x * x + y * y + z * z);
    const double inv2 = invr * invr;
    double f = invr;
    for (int l = 0; l <= p; ++l) {
        for (int m = 0; m <= l; ++m) {
            S[aim_mciqa_pos(l, m, 0)] *= f;
            if (m > 0) S[aim_mciqa_pos(l, m, 1)] *= f;
        }
        f *= inv2;
    }
}

static void aim_mciqa_omega(int p, double *omega)
{
    for (int l = 0; l <= p; ++l) {
        for (int m = 0; m <= l; ++m) {
            double f = (m == 0) ? 1.0 : 2.0;
            for (int k = l - m + 1; k <= l + m; ++k) f /= (double)k;
            omega[aim_mciqa_pos(l, m, 0)] = f;
            if (m > 0) omega[aim_mciqa_pos(l, m, 1)] = f;
        }
    }
}

static uint64_t aim_mciqa_spread(uint32_t v)
{
    uint64_t x = v & 0x1fffffu;
    x = (x | (x << 32)) & 0x1f00000000ffffULL;
    x = (x | (x << 16)) & 0x1f0000ff0000ffULL;
    x = (x | (x << 8)) & 0x100f00f00f00f00fULL;
    x = (x | (x << 4)) & 0x10c30c30c30c30c3ULL;
    x = (x | (x << 2)) & 0x1249249249249249ULL;
    return x;
}

static int aim_mciqa_cmp_kv(const void *a, const void *b)
{
    const aim_mciqa_kv *x = (const aim_mciqa_kv *)a, *y = (const aim_mciqa_kv *)b;
    if (x->key != y->key) return x->key < y->key ? -1 : 1;
    return (x->idx > y->idx) - (x->idx < y->idx);
}

static void aim_mciqa_tree_free(aim_mciqa_tree *t)
{
    if (!t) return;
    free(t->xyz);
    free(t->orig);
    free(t->nodes);
    free(t->mom);
    memset(t, 0, sizeof(*t));
}

static int32_t aim_mciqa_tree_new_node(aim_mciqa_tree *t)
{
    if (t->n_nodes == t->cap_nodes) {
        int32_t cap = t->cap_nodes ? 2 * t->cap_nodes : 256;
        if (cap < t->cap_nodes) return -1;
        aim_mciqa_node *nn = (aim_mciqa_node *)realloc(t->nodes, (size_t)cap * sizeof(*nn));
        if (!nn) return -1;
        t->nodes = nn;
        t->cap_nodes = cap;
    }
    return t->n_nodes++;
}

static int32_t aim_mciqa_tree_build_node(aim_mciqa_tree *t, const uint64_t *keys, const double *w, int32_t lo, int32_t hi,
                                         int level, int leaf)
{
    const int32_t id = aim_mciqa_tree_new_node(t);
    if (id < 0) return -1;
    aim_mciqa_node nd;
    memset(&nd, 0, sizeof(nd));
    nd.lo = lo;
    nd.hi = hi;
    double sw = 0.0, cc[3] = {0.0, 0.0, 0.0};
    for (int32_t i = lo; i < hi; ++i) {
        const double wi = fabs(w[t->orig[i]]);
        sw += wi;
        for (int d = 0; d < 3; ++d) cc[d] += wi * t->xyz[3 * (size_t)i + d];
    }
    if (sw > 0.0) {
        for (int d = 0; d < 3; ++d) nd.c[d] = cc[d] / sw;
    } else {
        for (int32_t i = lo; i < hi; ++i)
            for (int d = 0; d < 3; ++d) nd.c[d] += t->xyz[3 * (size_t)i + d] / (double)(hi - lo);
    }
    double r2 = 0.0;
    for (int32_t i = lo; i < hi; ++i) {
        const double dx = t->xyz[3 * (size_t)i] - nd.c[0], dy = t->xyz[3 * (size_t)i + 1] - nd.c[1],
                     dz = t->xyz[3 * (size_t)i + 2] - nd.c[2];
        const double q = dx * dx + dy * dy + dz * dz;
        if (q > r2) r2 = q;
    }
    nd.radius = sqrt(r2);
    if (hi - lo > leaf && level < 20) {
        const int shift = 3 * (20 - level);
        int32_t start = lo;
        for (int oct = 0; oct < 8; ++oct) {
            int32_t end = start;
            while (end < hi && (int)((keys[end] >> shift) & 7u) == oct) ++end;
            if (end > start) {
                const int32_t ch = aim_mciqa_tree_build_node(t, keys, w, start, end, level + 1, leaf);
                if (ch < 0) return -1;
                nd.child[nd.n_child++] = ch;
            }
            start = end;
        }
    }
    t->nodes[id] = nd;
    return id;
}

/* Octree over the points sel[0 .. n) of the cloud. */
static int32_t aim_mciqa_tree_build(aim_mciqa_tree *t, const double *xyz, const double *w, const int32_t *sel, int32_t n, int leaf)
{
    memset(t, 0, sizeof(*t));
    t->n = n;
    if (n <= 0) return AIM_OK;
    double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
    for (int32_t i = 0; i < n; ++i) {
        for (int d = 0; d < 3; ++d) {
            const double v = xyz[3 * (size_t)sel[i] + d];
            if (v < lo[d]) lo[d] = v;
            if (v > hi[d]) hi[d] = v;
        }
    }
    double size = 0.0;
    for (int d = 0; d < 3; ++d)
        if (hi[d] - lo[d] > size) size = hi[d] - lo[d];
    size = size > 0.0 ? size * 1.000001 : 1.0;
    aim_mciqa_kv *kv = (aim_mciqa_kv *)malloc((size_t)n * sizeof(*kv));
    uint64_t *keys = (uint64_t *)malloc((size_t)n * sizeof(*keys));
    t->xyz = (double *)malloc((size_t)n * 3u * sizeof(double));
    t->orig = (int32_t *)malloc((size_t)n * sizeof(int32_t));
    if (!kv || !keys || !t->xyz || !t->orig) {
        free(kv);
        free(keys);
        aim_mciqa_tree_free(t);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < n; ++i) {
        uint32_t q[3];
        for (int d = 0; d < 3; ++d) {
            double f = (xyz[3 * (size_t)sel[i] + d] - lo[d]) / size;
            if (!(f > 0.0)) f = 0.0;
            if (f > 1.0) f = 1.0;
            q[d] = (uint32_t)(f * 2097151.0);
        }
        kv[i].key = aim_mciqa_spread(q[0]) | (aim_mciqa_spread(q[1]) << 1) | (aim_mciqa_spread(q[2]) << 2);
        kv[i].idx = i;
    }
    qsort(kv, (size_t)n, sizeof(*kv), aim_mciqa_cmp_kv);
    for (int32_t i = 0; i < n; ++i) {
        const int32_t s = sel[kv[i].idx];
        t->orig[i] = s;
        keys[i] = kv[i].key;
        for (int d = 0; d < 3; ++d) t->xyz[3 * (size_t)i + d] = xyz[3 * (size_t)s + d];
    }
    free(kv);
    const int32_t root = aim_mciqa_tree_build_node(t, keys, w, 0, n, 0, leaf);
    free(keys);
    if (root < 0) {
        aim_mciqa_tree_free(t);
        return AIM_ERR_NOMEM;
    }
    return AIM_OK;
}

typedef struct aim_mciqa_moment_job {
    aim_mciqa_tree      *tree;
    int                  p, nm;
    const double *const *src; /* [nm] source factor vectors over the cloud */
} aim_mciqa_moment_job;

static void aim_mciqa_moment_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_mciqa_moment_job *jb = (aim_mciqa_moment_job *)arg;
    aim_mciqa_tree *t = jb->tree;
    const int nc = AIM_MCIQA_NCOEF(jb->p), nm = jb->nm;
    double R[AIM_MCIQA_NCOEF(AIM_MCIQA_PMAX)];
    for (aim_int k = begin; k < end; ++k) {
        const aim_mciqa_node *nd = &t->nodes[k];
        double *M = t->mom + (size_t)k * AIM_MCIQA_BATCH * (size_t)nc;
        for (size_t z = 0; z < (size_t)AIM_MCIQA_BATCH * (size_t)nc; ++z) M[z] = 0.0;
        for (int32_t i = nd->lo; i < nd->hi; ++i) {
            aim_mciqa_solid_regular(jb->p, t->xyz[3 * (size_t)i] - nd->c[0], t->xyz[3 * (size_t)i + 1] - nd->c[1],
                                    t->xyz[3 * (size_t)i + 2] - nd->c[2], R);
            const int32_t o = t->orig[i];
            for (int m = 0; m < nm; ++m) {
                const double s = jb->src[m][o];
                if (s == 0.0) continue;
                double *Mm = M + (size_t)m * (size_t)nc;
                for (int c = 0; c < nc; ++c) Mm[c] += s * R[c];
            }
        }
    }
}

typedef struct aim_mciqa_eval_job {
    int32_t              nb;
    aim_mciqa_tree      *trees; /* [nb] */
    const double        *xyz, *w;
    const int32_t       *basin;
    const int32_t       *targets; /* active target indices */
    int                  p, nm;
    double               theta2inv; /* 1 / theta^2 */
    const double *const *tgt;      /* [nm] target factors */
    const double *const *src;      /* [nm] source factors */
    double               omega[AIM_MCIQA_NCOEF(AIM_MCIQA_PMAX)];
    int32_t              n_threads;
    double              *acc;     /* [n_threads][nm][nb*nb] */
    int64_t             *n_far;   /* [n_threads] */
    int64_t             *n_near;  /* [n_threads] */
} aim_mciqa_eval_job;

static void aim_mciqa_eval_tree(const aim_mciqa_eval_job *jb, const aim_mciqa_tree *t, const double x[3], int32_t skip, double *out,
                                int64_t *n_far, int64_t *n_near)
{
    const int nc = AIM_MCIQA_NCOEF(jb->p), nm = jb->nm;
    int32_t stack[AIM_MCIQA_STACK];
    int sp = 0;
    double S[AIM_MCIQA_NCOEF(AIM_MCIQA_PMAX)];
    stack[sp++] = 0;
    while (sp > 0) {
        const int32_t id = stack[--sp];
        const aim_mciqa_node *nd = &t->nodes[id];
        const int32_t count = nd->hi - nd->lo;
        const double dx = x[0] - nd->c[0], dy = x[1] - nd->c[1], dz = x[2] - nd->c[2];
        const double d2 = dx * dx + dy * dy + dz * dz;
        if (count > 6 && d2 > 0.0 && d2 > nd->radius * nd->radius * jb->theta2inv) {
            aim_mciqa_solid_irregular(jb->p, dx, dy, dz, S);
            const double *M = t->mom + (size_t)id * AIM_MCIQA_BATCH * (size_t)nc;
            for (int m = 0; m < nm; ++m) {
                double a = 0.0;
                const double *Mm = M + (size_t)m * (size_t)nc;
                for (int c = 0; c < nc; ++c) a += jb->omega[c] * Mm[c] * S[c];
                out[m] += a;
            }
            ++*n_far;
        } else if (nd->n_child == 0 || count <= 6) {
            *n_near += count;
            for (int32_t i = nd->lo; i < nd->hi; ++i) {
                const int32_t o = t->orig[i];
                if (o == skip) continue;
                const double ex = x[0] - t->xyz[3 * (size_t)i], ey = x[1] - t->xyz[3 * (size_t)i + 1],
                             ez = x[2] - t->xyz[3 * (size_t)i + 2];
                const double r2 = ex * ex + ey * ey + ez * ez;
                if (!(r2 > 1e-24)) continue; /* coincident points are the same sample */
                const double inv = 1.0 / sqrt(r2);
                for (int m = 0; m < nm; ++m) out[m] += jb->src[m][o] * inv;
            }
        } else {
            if (sp + nd->n_child > AIM_MCIQA_STACK) {
                /* cannot happen for a tree of at most 21 levels; fall back to the direct sum of the node */
                *n_near += count;
                for (int32_t i = nd->lo; i < nd->hi; ++i) {
                    const int32_t o = t->orig[i];
                    if (o == skip) continue;
                    const double ex = x[0] - t->xyz[3 * (size_t)i], ey = x[1] - t->xyz[3 * (size_t)i + 1],
                                 ez = x[2] - t->xyz[3 * (size_t)i + 2];
                    const double r2 = ex * ex + ey * ey + ez * ez;
                    if (!(r2 > 1e-24)) continue;
                    const double inv = 1.0 / sqrt(r2);
                    for (int m = 0; m < nm; ++m) out[m] += jb->src[m][o] * inv;
                }
            } else {
                for (int c = 0; c < nd->n_child; ++c) stack[sp++] = nd->child[c];
            }
        }
    }
}

static void aim_mciqa_eval_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_mciqa_eval_job *jb = (aim_mciqa_eval_job *)arg;
    const int32_t ut = (tid >= 0 && tid < jb->n_threads) ? tid : 0;
    const int nm = jb->nm;
    const size_t nbb = (size_t)jb->nb * (size_t)jb->nb;
    double *acc = jb->acc + (size_t)ut * (size_t)nm * nbb;
    double local[AIM_MCIQA_BATCH];
    int64_t nf = 0, nn = 0;
    for (aim_int k = begin; k < end; ++k) {
        const int32_t i = jb->targets[k];
        const int32_t p = jb->basin[i];
        const double *x = jb->xyz + 3 * (size_t)i;
        const double cell = cbrt(3.0 * fabs(jb->w[i]) / (4.0 * 3.14159265358979323846264338327950288));
        for (int32_t q = 0; q < jb->nb; ++q) {
            const aim_mciqa_tree *t = &jb->trees[q];
            if (t->n_nodes == 0) continue;
            for (int m = 0; m < nm; ++m) local[m] = 0.0;
            aim_mciqa_eval_tree(jb, t, x, (q == p) ? i : -1, local, &nf, &nn);
            if (q == p && cell > 0.0) {
                for (int m = 0; m < nm; ++m) local[m] += 1.2 * jb->src[m][i] / cell;
            }
            for (int m = 0; m < nm; ++m) acc[(size_t)m * nbb + (size_t)p * (size_t)jb->nb + (size_t)q] += jb->tgt[m][i] * local[m];
        }
    }
    jb->n_far[ut] += nf;
    jb->n_near[ut] += nn;
}

/* The magnitude below which the points of a vector carry at most frac of its total mass. */
static double aim_mciqa_prune_threshold(const double *mag, aim_int n, double frac)
{
    double total = 0.0, hi = 0.0;
    for (aim_int i = 0; i < n; ++i) {
        total += mag[i];
        if (mag[i] > hi) hi = mag[i];
    }
    if (!(total > 0.0) || frac <= 0.0) return 0.0;
    double a = 0.0, b = hi;
    for (int it = 0; it < 60; ++it) {
        const double mid = 0.5 * (a + b);
        double dropped = 0.0;
        for (aim_int i = 0; i < n; ++i)
            if (mag[i] < mid) dropped += mag[i];
        if (dropped <= frac * total) a = mid;
        else b = mid;
    }
    return a;
}

int32_t aim_mciqa_pair_sums(aim_ctx *ctx, const aim_mciqa_cloud *cl, int32_t n_modes, const double *const *tgt,
                            const double *const *src, const aim_mciqa_engine_opts *opts, double *B, aim_mciqa_engine_stats *stats)
{
    if (!cl || !cl->xyz || !cl->w || !cl->basin || n_modes < 1 || !tgt || !src || !B || cl->n < 1 || cl->n > INT32_MAX ||
        cl->n_basins < 1) {
        return AIM_ERR_ARG;
    }
    int p = (opts && opts->order > 0) ? opts->order : 4;
    if (p > AIM_MCIQA_PMAX) p = AIM_MCIQA_PMAX;
    const double theta = (opts && opts->theta > 0.0 && opts->theta < 1.0) ? opts->theta : 0.6;
    const int leaf = (opts && opts->leaf > 0) ? opts->leaf : 48;
    const double prune = (opts && opts->prune >= 0.0) ? opts->prune : 1e-11;
    const int32_t n = (int32_t)cl->n, nb = cl->n_basins;
    const size_t nbb = (size_t)nb * (size_t)nb;
    for (int32_t i = 0; i < n; ++i)
        if (cl->basin[i] < 0 || cl->basin[i] >= nb) return AIM_ERR_ARG;
    int32_t n_threads = ctx ? aim_ctx_num_threads(ctx) : 1;
    if (n_threads < 1) n_threads = 1;

    double *mag_t = (double *)malloc((size_t)n * sizeof(double));
    double *mag_s = (double *)malloc((size_t)n * sizeof(double));
    int32_t *act_t = (int32_t *)malloc((size_t)n * sizeof(int32_t));
    int32_t *act_s = (int32_t *)malloc((size_t)n * sizeof(int32_t));
    int32_t *cnt = (int32_t *)calloc((size_t)nb, sizeof(int32_t));
    int32_t *sel = (int32_t *)malloc((size_t)n * sizeof(int32_t));
    aim_mciqa_tree *trees = (aim_mciqa_tree *)calloc((size_t)nb, sizeof(*trees));
    if (!mag_t || !mag_s || !act_t || !act_s || !cnt || !sel || !trees) {
        free(mag_t); free(mag_s); free(act_t); free(act_s); free(cnt); free(sel); free(trees);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < n; ++i) {
        double a = 0.0, b = 0.0;
        for (int32_t m = 0; m < n_modes; ++m) {
            a += fabs(tgt[m][i]);
            b += fabs(src[m][i]);
        }
        mag_t[i] = a;
        mag_s[i] = b;
    }
    const double thr_t = aim_mciqa_prune_threshold(mag_t, n, prune), thr_s = aim_mciqa_prune_threshold(mag_s, n, prune);
    int32_t n_t = 0, n_s = 0;
    for (int32_t i = 0; i < n; ++i) {
        if (mag_t[i] > thr_t && mag_t[i] > 0.0) act_t[n_t++] = i;
        if (mag_s[i] > thr_s && mag_s[i] > 0.0) act_s[n_s++] = i;
    }
    free(mag_t);
    free(mag_s);

    int32_t rc = AIM_OK;
    for (int32_t q = 0; q < nb && rc == AIM_OK; ++q) {
        int32_t c = 0;
        for (int32_t k = 0; k < n_s; ++k)
            if (cl->basin[act_s[k]] == q) sel[c++] = act_s[k];
        cnt[q] = c;
        rc = aim_mciqa_tree_build(&trees[q], cl->xyz, cl->w, sel, c, leaf);
    }
    free(sel);

    const int nc = AIM_MCIQA_NCOEF(p);
    double *acc = NULL;
    int64_t *nfar = (int64_t *)calloc((size_t)n_threads, sizeof(int64_t));
    int64_t *nnear = (int64_t *)calloc((size_t)n_threads, sizeof(int64_t));
    if (rc == AIM_OK) {
        for (int32_t q = 0; q < nb && rc == AIM_OK; ++q) {
            if (trees[q].n_nodes == 0) continue;
            trees[q].mom = (double *)malloc((size_t)trees[q].n_nodes * AIM_MCIQA_BATCH * (size_t)nc * sizeof(double));
            if (!trees[q].mom) rc = AIM_ERR_NOMEM;
        }
        acc = (double *)calloc((size_t)n_threads * (size_t)AIM_MCIQA_BATCH * nbb, sizeof(double));
        if (!acc || !nfar || !nnear) rc = AIM_ERR_NOMEM;
    }
    for (size_t z = 0; z < (size_t)n_modes * nbb; ++z) B[z] = 0.0;

    for (int32_t m0 = 0; m0 < n_modes && rc == AIM_OK; m0 += AIM_MCIQA_BATCH) {
        const int nm = (n_modes - m0 < AIM_MCIQA_BATCH) ? (n_modes - m0) : AIM_MCIQA_BATCH;
        const double *bt[AIM_MCIQA_BATCH], *bs[AIM_MCIQA_BATCH];
        for (int m = 0; m < nm; ++m) {
            bt[m] = tgt[m0 + m];
            bs[m] = src[m0 + m];
        }
        for (int32_t q = 0; q < nb; ++q) {
            if (trees[q].n_nodes == 0) continue;
            aim_mciqa_moment_job mj = {&trees[q], p, nm, bs};
            aim_parallel_for(ctx, trees[q].n_nodes, aim_mciqa_moment_worker, &mj);
        }
        aim_mciqa_eval_job ej;
        memset(&ej, 0, sizeof(ej));
        ej.nb = nb;
        ej.trees = trees;
        ej.xyz = cl->xyz;
        ej.w = cl->w;
        ej.basin = cl->basin;
        ej.targets = act_t;
        ej.p = p;
        ej.nm = nm;
        ej.theta2inv = 1.0 / (theta * theta);
        ej.tgt = bt;
        ej.src = bs;
        aim_mciqa_omega(p, ej.omega);
        ej.n_threads = n_threads;
        ej.acc = acc;
        ej.n_far = nfar;
        ej.n_near = nnear;
        for (size_t z = 0; z < (size_t)n_threads * (size_t)AIM_MCIQA_BATCH * nbb; ++z) acc[z] = 0.0;
        aim_parallel_for(ctx, n_t, aim_mciqa_eval_worker, &ej);
        for (int32_t th = 0; th < n_threads; ++th)
            for (int m = 0; m < nm; ++m)
                for (size_t b = 0; b < nbb; ++b)
                    B[(size_t)(m0 + m) * nbb + b] += acc[(size_t)th * (size_t)nm * nbb + (size_t)m * nbb + b];
    }

    if (stats) {
        memset(stats, 0, sizeof(*stats));
        stats->n_targets = n_t;
        stats->n_sources = n_s;
        stats->order = p;
        stats->theta = theta;
        for (int32_t th = 0; th < n_threads; ++th) {
            stats->n_far += nfar[th];
            stats->n_near += nnear[th];
        }
    }
    for (int32_t q = 0; q < nb; ++q) aim_mciqa_tree_free(&trees[q]);
    free(trees);
    free(acc);
    free(nfar);
    free(nnear);
    free(cnt);
    free(act_t);
    free(act_s);
    return rc;
}

/* The direct double sum of the same quantity, with the same coincident-point rule and the same cell correction. For tests. */
int32_t aim_mciqa_pair_sums_direct(const aim_mciqa_cloud *cl, int32_t n_modes, const double *const *tgt, const double *const *src,
                                   double *B)
{
    if (!cl || !cl->xyz || !cl->w || !cl->basin || n_modes < 1 || !tgt || !src || !B || cl->n < 1 || cl->n > INT32_MAX) {
        return AIM_ERR_ARG;
    }
    const int32_t n = (int32_t)cl->n, nb = cl->n_basins;
    const size_t nbb = (size_t)nb * (size_t)nb;
    for (size_t z = 0; z < (size_t)n_modes * nbb; ++z) B[z] = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        const int32_t p = cl->basin[i];
        const double *xi = cl->xyz + 3 * (size_t)i;
        for (int32_t j = 0; j < n; ++j) {
            const int32_t q = cl->basin[j];
            if (i == j) {
                const double cell = cbrt(3.0 * fabs(cl->w[i]) / (4.0 * 3.14159265358979323846264338327950288));
                if (cell > 0.0)
                    for (int32_t m = 0; m < n_modes; ++m) B[(size_t)m * nbb + (size_t)p * (size_t)nb + (size_t)p] += tgt[m][i] * 1.2 * src[m][i] / cell;
                continue;
            }
            const double ex = xi[0] - cl->xyz[3 * (size_t)j], ey = xi[1] - cl->xyz[3 * (size_t)j + 1], ez = xi[2] - cl->xyz[3 * (size_t)j + 2];
            const double r2 = ex * ex + ey * ey + ez * ez;
            if (!(r2 > 1e-24)) continue;
            const double inv = 1.0 / sqrt(r2);
            for (int32_t m = 0; m < n_modes; ++m)
                B[(size_t)m * nbb + (size_t)p * (size_t)nb + (size_t)q] += tgt[m][i] * src[m][j] * inv;
        }
    }
    return AIM_OK;
}

#else

typedef int aim_mc_iqa_engine_disabled_tu_anchor;

#endif /* AIM_ENABLE_LEGACY_LITERATURE */
