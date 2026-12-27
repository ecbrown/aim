/*
 * aim_energy_table.c -- The energy density of a molecule as one table of tensor Chebyshev interpolants (aim_internal.h)
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define AIM_ETAB_K      8      /* Chebyshev terms in each direction */
#define AIM_ETAB_K3     (AIM_ETAB_K * AIM_ETAB_K * AIM_ETAB_K)
#define AIM_ETAB_RMIN   1e-5   /* bohr: the balls start here */
#define AIM_ETAB_QMIN   1e-6   /* the outer region ends at R0 / QMIN */
#define AIM_ETAB_MARGIN 6.0    /* bohr between the outermost nucleus and the outer region */
#define AIM_ETAB_LEVELS 16
#define AIM_ETAB_ROOTS  12     /* of each ball and of the outer region: six faces, two radial intervals */

enum { AIM_ETAB_BALL = 0, AIM_ETAB_TREE, AIM_ETAB_OUTER };
enum { AIM_ETAB_KEEP = 0, AIM_ETAB_SPLIT, AIM_ETAB_SKIP, AIM_ETAB_BAD };

typedef struct aim_etab_node {
    int64_t kid;  /* the first of eight, or -1 */
    int64_t leaf; /* the block of coefficients, or -1 */
} aim_etab_node;

typedef struct aim_etab_box {
    int32_t kind, center, face;
    int64_t id;
    double  lo[3], hi[3];
} aim_etab_box;

struct aim_energy_table {
    int32_t        n_atoms;
    double        *atom_xyz; /* [3 * n_atoms], then the radii of the balls [n_atoms] */
    double        *ball;
    double         c0[3], r0;
    aim_etab_node *node;
    int64_t        n_node, cap_node;
    double        *coef;
    int64_t        n_leaf, cap_leaf;
};

static void aim_etab_root(const aim_energy_table *t, int64_t id, aim_etab_box *b)
{
    const int64_t n_ball = (int64_t)AIM_ETAB_ROOTS * t->n_atoms;
    memset(b, 0, sizeof(*b));
    b->id = id;
    if (id == n_ball + AIM_ETAB_ROOTS) {
        b->kind = AIM_ETAB_TREE;
        for (int q = 0; q < 3; ++q) { b->lo[q] = t->c0[q] - t->r0; b->hi[q] = t->c0[q] + t->r0; }
        return;
    }
    const int64_t k = id < n_ball ? id : id - n_ball;
    const int outer_half = (int)(k & 1);
    b->face = (int32_t)((k / 2) % 6);
    b->lo[0] = b->lo[1] = -0.25 * AIM_PI;
    b->hi[0] = b->hi[1] = 0.25 * AIM_PI;
    if (id < n_ball) {
        b->kind = AIM_ETAB_BALL;
        b->center = (int32_t)(k / AIM_ETAB_ROOTS);
        const double r = t->ball[b->center];
        b->lo[2] = outer_half ? log(0.1 * r) : log(AIM_ETAB_RMIN);
        b->hi[2] = outer_half ? log(r) : log(0.1 * r);
    } else {
        b->kind = AIM_ETAB_OUTER;
        b->lo[2] = outer_half ? 0.5 : AIM_ETAB_QMIN;
        b->hi[2] = outer_half ? 1.0 : 0.5;
    }
}

/* the point at the coordinates q of a box; *scale multiplies the energy density before it is tabulated, *weight is the volume element
 * for the scaled density */
static void aim_etab_point(const aim_energy_table *t, const aim_etab_box *b, const double q[3], double x[3], double *scale, double *weight)
{
    if (b->kind == AIM_ETAB_TREE) {
        for (int i = 0; i < 3; ++i) x[i] = q[i];
        *scale = *weight = 1.0;
        return;
    }
    const double a = tan(q[0]), e = tan(q[1]), n = sqrt(1.0 + a * a + e * e);
    const double omega = (1.0 + a * a) * (1.0 + e * e) / (n * n * n);
    const int axis = b->face / 2;
    double d[3];
    d[axis] = (b->face & 1 ? -1.0 : 1.0) / n;
    d[(axis + 1) % 3] = a / n;
    d[(axis + 2) % 3] = e / n;
    const int ball = b->kind == AIM_ETAB_BALL;
    const double r = ball ? exp(q[2]) : t->r0 / q[2];
    const double *o = ball ? &t->atom_xyz[3 * b->center] : t->c0;
    for (int i = 0; i < 3; ++i) x[i] = o[i] + r * d[i];
    if (ball) {
        *scale = r * r;
        *weight = omega * r;
    } else {
        *scale = r * r * r * r;
        *weight = omega / (q[2] * r); /* r^2 dr = r^3 dq / q */
    }
}

typedef struct aim_etab_job {
    const aim_energy_table *t;
    const aim_wfn *wfn;
    const aim_etab_box *box;
    const double (*transform)[AIM_ETAB_K];
    const double *node;
    unsigned char *state;
    double  *error, *coef; /* [n], [n * K3] */
    double  *scratch;
    size_t   n_scratch;
    double   tol;
} aim_etab_job;

static int aim_etab_tree_state(const aim_energy_table *t, const double m[3], const double h[3])
{
    double near = 0.0;
    for (int i = 0; i < 3; ++i) {
        const double u = fmax(fabs(m[i] - t->c0[i]) - h[i], 0.0);
        near += u * u;
    }
    if (near > t->r0 * t->r0) return AIM_ETAB_SKIP;
    int split = h[0] > 2.0;
    for (int32_t a = 0; a < t->n_atoms; ++a) {
        double far2 = 0.0, near2 = 0.0;
        for (int i = 0; i < 3; ++i) {
            const double d = fabs(t->atom_xyz[3 * a + i] - m[i]), u = fmax(d - h[i], 0.0);
            far2 += (d + h[i]) * (d + h[i]);
            near2 += u * u;
        }
        if (far2 < t->ball[a] * t->ball[a]) return AIM_ETAB_SKIP;
        if (near2 < 0.25 * t->ball[a] * t->ball[a]) split = 1; /* it reaches towards the nucleus, where the density of energy is infinite */
    }
    return split ? AIM_ETAB_SPLIT : AIM_ETAB_KEEP;
}

static void aim_etab_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_etab_job *j = (aim_etab_job *)arg;
    double *scratch = j->scratch + (size_t)tid * j->n_scratch;
    const int K = AIM_ETAB_K;
    for (aim_int ib = begin; ib < end; ++ib) {
        const aim_etab_box *b = &j->box[ib];
        double h[3], m[3], work[2][AIM_ETAB_K3], *f = work[0], *g = work[1], wmax = 0.0;
        for (int i = 0; i < 3; ++i) {
            h[i] = 0.5 * (b->hi[i] - b->lo[i]);
            m[i] = 0.5 * (b->hi[i] + b->lo[i]);
        }
        j->error[ib] = 0.0;
        j->state[ib] = (unsigned char)(b->kind == AIM_ETAB_TREE ? aim_etab_tree_state(j->t, m, h) : AIM_ETAB_KEEP);
        if (j->state[ib] != AIM_ETAB_KEEP) continue;
        int finite = 1;
        for (int p = 0; p < AIM_ETAB_K3 && finite; ++p) {
            const double q[3] = {m[0] + h[0] * j->node[p / (K * K)], m[1] + h[1] * j->node[(p / K) % K], m[2] + h[2] * j->node[p % K]};
            double x[3], scale, weight, u = 0.0;
            aim_etab_point(j->t, b, q, x, &scale, &weight);
            aim_eval_maxwell_point(j->wfn, x, b->kind == AIM_ETAB_BALL ? b->center : -1, scratch, NULL, NULL, NULL, NULL, &u);
            f[p] = u * scale;
            if (!isfinite(f[p])) finite = 0;
            wmax = fmax(wmax, fabs(weight));
        }
        if (!finite) { j->state[ib] = AIM_ETAB_BAD; continue; }
        /* each pass transforms the first index and moves it to the end: three passes restore the order */
        for (int pass = 0; pass < 3; ++pass) {
            for (int a = 0; a < K * K; ++a)
                for (int k = 0; k < K; ++k) {
                    double z = 0.0;
                    for (int l = 0; l < K; ++l) z += j->transform[k][l] * f[l * K * K + a];
                    g[a * K + k] = z;
                }
            double *swap = f; f = g; g = swap;
        }
        double last = 0.0;
        for (int p = 0; p < AIM_ETAB_K3; ++p)
            if (p / (K * K) == K - 1 || (p / K) % K == K - 1 || p % K == K - 1) last += f[p] * f[p];
        j->error[ib] = sqrt(last) * wmax * 8.0 * h[0] * h[1] * h[2];
        if (j->error[ib] > j->tol) j->state[ib] = AIM_ETAB_SPLIT;
        else memcpy(j->coef + (size_t)ib * AIM_ETAB_K3, f, sizeof(work[0]));
    }
}

static int32_t aim_etab_grow(aim_energy_table *t, int64_t more_nodes, int64_t more_leaves)
{
    if (t->n_node + more_nodes > t->cap_node) {
        const int64_t cap = 2 * t->cap_node + more_nodes + 256;
        aim_etab_node *p = (aim_etab_node *)realloc(t->node, (size_t)cap * sizeof(*p));
        if (!p) return AIM_ERR_NOMEM;
        t->node = p;
        t->cap_node = cap;
    }
    if (t->n_leaf + more_leaves > t->cap_leaf) {
        const int64_t cap = t->cap_leaf + t->cap_leaf / 2 + more_leaves + 16;
        double *p = (double *)realloc(t->coef, (size_t)cap * AIM_ETAB_K3 * sizeof(*p));
        if (!p) return AIM_ERR_NOMEM;
        t->coef = p;
        t->cap_leaf = cap;
    }
    return AIM_OK;
}

static int64_t aim_etab_add_nodes(aim_energy_table *t, int64_t n)
{
    const int64_t first = t->n_node;
    for (int64_t i = 0; i < n; ++i) t->node[first + i].kid = t->node[first + i].leaf = -1;
    t->n_node += n;
    return first;
}

/* one level: the boxes of *box are sampled, kept, split or dropped; *box and *n become the boxes of the next level */
static int32_t aim_etab_level(const aim_ctx *ctx, aim_energy_table *t, aim_etab_job *job, aim_etab_box **box, int64_t *n,
                              aim_energy_table_report *report)
{
    const size_t count = (size_t)*n;
    int32_t rc = AIM_OK;
    aim_etab_box *next = NULL;
    job->box = *box;
    job->state = (unsigned char *)calloc(count, 1);
    job->error = (double *)malloc(count * sizeof(double));
    job->coef = (double *)malloc(count * AIM_ETAB_K3 * sizeof(double));
    if (!job->state || !job->error || !job->coef) rc = AIM_ERR_NOMEM;
    int64_t keep = 0, split = 0;
    if (rc == AIM_OK) {
        aim_parallel_for(ctx, (aim_int)count, aim_etab_worker, job);
        for (size_t i = 0; i < count; ++i) {
            if (job->state[i] == AIM_ETAB_BAD) rc = AIM_ERR_UNSUPPORTED;
            keep += job->state[i] == AIM_ETAB_KEEP;
            split += job->state[i] == AIM_ETAB_SPLIT;
            if (job->state[i] != AIM_ETAB_SKIP && (job->state[i] == AIM_ETAB_KEEP || job->error[i] > 0.0))
                report->n_samples += AIM_ETAB_K3;
        }
    }
    if (rc == AIM_OK) rc = aim_etab_grow(t, 8 * split, keep);
    if (rc == AIM_OK && !(next = (aim_etab_box *)malloc((size_t)(8 * split + 1) * sizeof(*next)))) rc = AIM_ERR_NOMEM;
    int64_t z = 0;
    for (size_t i = 0; rc == AIM_OK && i < count; ++i) {
        const aim_etab_box *b = &(*box)[i];
        if (job->state[i] == AIM_ETAB_KEEP) {
            memcpy(t->coef + (size_t)t->n_leaf * AIM_ETAB_K3, job->coef + i * AIM_ETAB_K3, AIM_ETAB_K3 * sizeof(double));
            t->node[b->id].leaf = t->n_leaf++;
            report->error_estimate += job->error[i];
        } else if (job->state[i] == AIM_ETAB_SPLIT) {
            const int64_t kid = aim_etab_add_nodes(t, 8);
            t->node[b->id].kid = kid;
            for (int o = 0; o < 8; ++o) {
                aim_etab_box c = *b;
                c.id = kid + o;
                for (int q = 0; q < 3; ++q) {
                    const double mid = 0.5 * (b->lo[q] + b->hi[q]);
                    if ((o >> q) & 1) c.lo[q] = mid;
                    else c.hi[q] = mid;
                }
                next[z++] = c;
            }
        }
    }
    free(job->state);
    free(job->error);
    free(job->coef);
    if (rc != AIM_OK) { free(next); return rc; }
    free(*box);
    *box = next;
    *n = z;
    return AIM_OK;
}

AIM_INTERNAL void aim_energy_table_destroy(aim_energy_table *table)
{
    if (!table) return;
    free(table->atom_xyz);
    free(table->node);
    free(table->coef);
    free(table);
}

AIM_INTERNAL int32_t aim_energy_table_create(const aim_ctx *ctx, const aim_wfn *wfn, double tol_box, int64_t max_samples,
                                             aim_energy_table **out, aim_energy_table_report *report_out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    aim_energy_table_report report = {0};
    if (report_out) *report_out = report;
    if (!wfn || wfn->n_atoms < 1 || !(tol_box > 0.0) || max_samples < 0) return AIM_ERR_ARG;
    const size_t na = (size_t)wfn->n_atoms, workers = ctx && ctx->n_threads > 1 ? (size_t)ctx->n_threads : 1u;
    double charge = 0.0, node[AIM_ETAB_K], transform[AIM_ETAB_K][AIM_ETAB_K];
    for (size_t a = 0; a < na; ++a) {
        if (!(wfn->atomic_Z[a] > 0.0)) return AIM_ERR_UNSUPPORTED;
        charge += wfn->atomic_Z[a];
    }
    aim_energy_table *t = (aim_energy_table *)calloc(1, sizeof(*t));
    if (!t) return AIM_ERR_NOMEM;
    t->n_atoms = wfn->n_atoms;
    t->atom_xyz = (double *)malloc(4u * na * sizeof(double));
    int64_t n = (int64_t)AIM_ETAB_ROOTS * wfn->n_atoms + AIM_ETAB_ROOTS + 1;
    aim_etab_box *box = (aim_etab_box *)malloc((size_t)n * sizeof(*box));
    aim_etab_job job = {0};
    job.n_scratch = 10u * (size_t)wfn->nao + 8u * (size_t)(1 + wfn->n_xc_modes) + 64u;
    job.scratch = (double *)malloc(workers * job.n_scratch * sizeof(double));
    int32_t rc = !t->atom_xyz || !box || !job.scratch ? AIM_ERR_NOMEM : aim_etab_grow(t, n, 0);
    if (rc == AIM_OK) {
        memcpy(t->atom_xyz, wfn->atom_xyz, 3u * na * sizeof(double));
        t->ball = t->atom_xyz + 3u * na;
        for (size_t a = 0; a < na; ++a)
            for (int q = 0; q < 3; ++q) t->c0[q] += wfn->atomic_Z[a] * wfn->atom_xyz[3 * a + (size_t)q] / charge;
        for (size_t a = 0; a < na; ++a) {
            const double *x = &wfn->atom_xyz[3 * a];
            double nn = 2.0;
            for (size_t b = 0; b < na; ++b) {
                const double *y = &wfn->atom_xyz[3 * b];
                if (b != a) nn = fmin(nn, aim_hypot3(x[0] - y[0], x[1] - y[1], x[2] - y[2]));
            }
            t->ball[a] = 0.5 * nn;
            if (!(t->ball[a] > 100.0 * AIM_ETAB_RMIN)) rc = AIM_ERR_UNSUPPORTED;
            t->r0 = fmax(t->r0, AIM_ETAB_MARGIN + aim_hypot3(x[0] - t->c0[0], x[1] - t->c0[1], x[2] - t->c0[2]));
        }
        for (int i = 0; i < AIM_ETAB_K; ++i) node[i] = cos(AIM_PI * (i + 0.5) / AIM_ETAB_K);
        for (int m = 0; m < AIM_ETAB_K; ++m)
            for (int i = 0; i < AIM_ETAB_K; ++i)
                transform[m][i] = (m ? 2.0 : 1.0) / AIM_ETAB_K * cos(m * AIM_PI * (i + 0.5) / AIM_ETAB_K);
        (void)aim_etab_add_nodes(t, n);
        for (int64_t i = 0; i < n; ++i) aim_etab_root(t, i, &box[i]);
    }
    job.t = t;
    job.wfn = wfn;
    job.transform = (const double (*)[AIM_ETAB_K])transform;
    job.node = node;
    job.tol = tol_box;
    /* boxes left after the last level have neither children nor coefficients: the table does not reach there */
    for (int level = 0; rc == AIM_OK && n > 0 && level < AIM_ETAB_LEVELS; ++level) {
        if (max_samples > 0 && report.n_samples + n * AIM_ETAB_K3 > max_samples) rc = AIM_ERR_RANGE;
        else rc = aim_etab_level(ctx, t, &job, &box, &n, &report);
    }
    free(box);
    free(job.scratch);
    report.n_boxes = t->n_leaf;
    if (report_out) *report_out = report;
    if (rc != AIM_OK) { aim_energy_table_destroy(t); return rc; }
    *out = t;
    return AIM_OK;
}

AIM_INTERNAL int aim_energy_table_eval(const aim_energy_table *t, const double x[3], double *u_out)
{
    const int K = AIM_ETAB_K;
    const int64_t n_ball = (int64_t)AIM_ETAB_ROOTS * t->n_atoms;
    double q[3], d[3] = {0.0, 0.0, 0.0}, r = 0.0, undo = 1.0;
    int kind = AIM_ETAB_TREE;
    int64_t id = n_ball + AIM_ETAB_ROOTS;
    int32_t center = 0;
    for (int32_t a = 0; a < t->n_atoms; ++a) {
        const double *y = &t->atom_xyz[3 * a], e[3] = {x[0] - y[0], x[1] - y[1], x[2] - y[2]};
        const double r2 = e[0] * e[0] + e[1] * e[1] + e[2] * e[2];
        if (r2 < t->ball[a] * t->ball[a]) {
            kind = AIM_ETAB_BALL;
            center = a;
            r = sqrt(r2);
            memcpy(d, e, sizeof(d));
            break;
        }
    }
    if (kind == AIM_ETAB_TREE) {
        for (int i = 0; i < 3; ++i) d[i] = x[i] - t->c0[i];
        r = aim_hypot3(d[0], d[1], d[2]);
        if (!isfinite(r)) return 0;
        if (r >= t->r0) kind = AIM_ETAB_OUTER;
    }
    if (kind == AIM_ETAB_TREE) {
        for (int i = 0; i < 3; ++i) q[i] = x[i];
    } else {
        int axis = 0;
        for (int i = 1; i < 3; ++i) if (fabs(d[i]) > fabs(d[axis])) axis = i;
        const int face = 2 * axis + (d[axis] < 0.0);
        const double w = fabs(d[axis]);
        q[0] = atan2(d[(axis + 1) % 3], w);
        q[1] = atan2(d[(axis + 2) % 3], w);
        if (kind == AIM_ETAB_BALL) {
            if (r <= AIM_ETAB_RMIN * 1.0000001) return 0;
            q[2] = log(r);
            undo = 1.0 / (r * r);
            id = (int64_t)AIM_ETAB_ROOTS * center + 2 * face + (r >= 0.1 * t->ball[center]);
        } else {
            q[2] = t->r0 / r;
            if (q[2] < AIM_ETAB_QMIN) return 0;
            undo = 1.0 / (r * r * r * r);
            id = n_ball + 2 * face + (q[2] >= 0.5);
        }
    }
    aim_etab_box b;
    aim_etab_root(t, id, &b);
    int64_t node = id;
    while (t->node[node].kid >= 0) {
        int o = 0;
        for (int i = 0; i < 3; ++i) {
            const double mid = 0.5 * (b.lo[i] + b.hi[i]);
            if (q[i] >= mid) { o |= 1 << i; b.lo[i] = mid; }
            else b.hi[i] = mid;
        }
        node = t->node[node].kid + o;
    }
    if (t->node[node].leaf < 0) return 0;
    const double *c = t->coef + (size_t)t->node[node].leaf * AIM_ETAB_K3;
    double T[3][AIM_ETAB_K], sum = 0.0;
    for (int i = 0; i < 3; ++i) {
        const double y = (2.0 * q[i] - b.hi[i] - b.lo[i]) / (b.hi[i] - b.lo[i]);
        T[i][0] = 1.0;
        T[i][1] = y;
        for (int m = 2; m < K; ++m) T[i][m] = 2.0 * y * T[i][m - 1] - T[i][m - 2];
    }
    for (int i = 0; i < K; ++i) {
        double row = 0.0;
        for (int j = 0; j < K; ++j) {
            const double *p = c + (i * K + j) * K;
            double a = 0.0;
            for (int k = 0; k < K; ++k) a += p[k] * T[2][k];
            row += a * T[1][j];
        }
        sum += row * T[0][i];
    }
    *u_out = sum * undo;
    return 1;
}
