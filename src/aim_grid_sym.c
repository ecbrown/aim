/*
 * aim_grid_sym.c -- the symmetry of a density on a grid: the space group of a periodic cell, the point group of an
 * isolated box
 *
 * The periodic route (aim_solid_h5.c) and the isolated uniform-grid route (aim_uniform_grid.c) find the critical points of a
 * cubic B-spline of the grid and integrate the basins of its attractors on a cell-wise Gauss rule, classifying every
 * quadrature point by an ascent of the gradient field. When the density has a symmetry, one ascent per orbit of
 * points is enough, and one search from one seed per orbit of seeds.
 *
 * The group is that of the nuclei (the space group of the lattice and the atoms for a cell, from
 * aim_sym_crystal_space_group; the point group of the atoms for a box, from aim_sym_detect_atoms), cut to the operations that
 * map the data grid onto itself and leave the density array invariant. That test is a proof for the spline, not a sample:
 * the B-spline of a symmetric array is symmetric (its weights are), so an operation that takes every data node to a data
 * node of the same value leaves the field invariant to rounding. An operation is used only in the form the grid admits: a
 * signed permutation of the axes of the cell (or box) with a shift of a whole number of data nodes (a reflection of a box
 * about its centre), because the rule of two Gauss points per cell and axis is closed only under those: the point
 * (i + n_b) / m maps to (T - 1 - i + n_(1-b)) / m under a reflection and to (i + T + n_b) / m under a shift, and a
 * rotation by 120 degrees takes a sum of two nodes that is not one. The others are counted ("not on the grid") and not used.
 *
 * Nothing is symmetrized: an operation passes at its tolerance (sym.state_tol, relative to the largest density) or is
 * rejected and reported with its residual. Every reduction is verified: the images of the critical points found from
 * representative seeds must be critical points (the caller checks the gradient), and the attractors must form complete
 * orbits under the operations that the quadrature uses; any failure drops to the independent calculation.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_h5_internal.h"

#ifdef AIM_HAVE_HDF5

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct aim_gsym_op {
    int32_t p[3];      /* c'_k takes its coordinate from axis p[k] ... */
    int32_t s[3];      /* ... with the sign s[k] */
    double  tau[3];    /* c'_k = s_k c_(p_k) + tau_k, fractional coordinates of the cell (or box) */
    int32_t inv;       /* index of the inverse operation in the table */
    double  residual;  /* relative residual of the density array */
} aim_gsym_op;

struct aim_gsym {
    int32_t       periodic;
    int32_t       mesh[3];
    double        origin[3];
    double        span[9];      /* rows */
    double        span_inv[9];  /* inverse of span */
    int32_t       n_ops;        /* certified operations (identity first) */
    aim_gsym_op  *op;
    uint8_t      *site_ok;      /* [n_ops] operations that take the attractors onto attractors */
    int32_t       n_sites;
    int32_t      *site_perm;    /* [n_ops * n_sites] */
    /* the set of the orbits of the seeds that were run, as quantised fractional coordinates */
    uint64_t     *keys;
    size_t        key_cap, key_n;
};

/* ---------------------------------------------------------------------------------------------------------------
 * coordinates
 * ------------------------------------------------------------------------------------------------------------ */

static void qg_frac(const aim_gsym *g, const double x[3], double c[3])
{
    const double d[3] = {x[0] - g->origin[0], x[1] - g->origin[1], x[2] - g->origin[2]};
    for (int k = 0; k < 3; ++k) c[k] = d[0] * g->span_inv[0 + k] + d[1] * g->span_inv[3 + k] + d[2] * g->span_inv[6 + k];
}

static void qg_cart(const aim_gsym *g, const double c[3], double x[3])
{
    for (int j = 0; j < 3; ++j) {
        x[j] = g->origin[j] + c[0] * g->span[0 + j] + c[1] * g->span[3 + j] + c[2] * g->span[6 + j];
    }
}

static double qg_wrap01(double c)
{
    double y = c - floor(c);
    if (y >= 1.0) y -= 1.0;
    if (y < 0.0) y += 1.0;
    return y;
}

static void qg_op_frac(const aim_gsym_op *op, const double c[3], double out[3])
{
    for (int k = 0; k < 3; ++k) out[k] = (double)op->s[k] * c[op->p[k]] + op->tau[k];
}

AIM_INTERNAL void aim_gsym_apply(const aim_gsym *g, int32_t op, const double x[3], double out[3])
{
    double c[3], c2[3];
    qg_frac(g, x, c);
    if (g->periodic) { c[0] = qg_wrap01(c[0]); c[1] = qg_wrap01(c[1]); c[2] = qg_wrap01(c[2]); }
    qg_op_frac(&g->op[op], c, c2);
    if (g->periodic) { c2[0] = qg_wrap01(c2[0]); c2[1] = qg_wrap01(c2[1]); c2[2] = qg_wrap01(c2[2]); }
    qg_cart(g, c2, out);
}

AIM_INTERNAL int32_t aim_gsym_n_ops(const aim_gsym *g)
{
    return g ? g->n_ops : 0;
}

AIM_INTERNAL void aim_gsym_destroy(aim_gsym *g)
{
    if (!g) return;
    free(g->op); free(g->site_ok); free(g->site_perm); free(g->keys);
    free(g);
}

/* ---------------------------------------------------------------------------------------------------------------
 * the group of an array
 * ------------------------------------------------------------------------------------------------------------ */

static int qg_signed_perm(const double M[9], int32_t p[3], int32_t s[3])
{
    int used[3] = {0, 0, 0};
    for (int k = 0; k < 3; ++k) {
        int j = -1;
        for (int c = 0; c < 3; ++c) {
            const double v = M[3 * k + c];
            if (fabs(v) < 1e-6) continue;
            if (fabs(fabs(v) - 1.0) > 1e-6 || j >= 0) return 0;
            j = c;
            s[k] = v > 0.0 ? 1 : -1;
        }
        if (j < 0 || used[j]) return 0;
        used[j] = 1;
        p[k] = j;
    }
    return 1;
}

/* the node (i0, i1, i2) of the data goes to the node of the image: 1 and *img, or 0 when the operation does not map the
 * data nodes onto data nodes (a shift that is not a whole number of nodes, axes of different meshes) */
static int qg_node_map(const aim_gsym *g, const aim_gsym_op *op, int32_t T[3])
{
    for (int k = 0; k < 3; ++k) {
        const int32_t n = g->mesh[k];
        if (g->mesh[op->p[k]] != n) return 0;
        if (g->periodic) {
            const double t = op->tau[k] * (double)n;
            if (fabs(t - nearbyint(t)) > 1e-7) return 0;
            T[k] = (int32_t)nearbyint(t);
        } else {
            /* a box: a reflection about the centre (tau = 1) or no shift at all */
            if (op->s[k] > 0 && fabs(op->tau[k]) < 1e-7) T[k] = 0;
            else if (op->s[k] < 0 && fabs(op->tau[k] - 1.0) < 1e-7) T[k] = n - 1;
            else return 0;
        }
    }
    return 1;
}

static int32_t qg_mod(int64_t i, int32_t n)
{
    const int32_t r = (int32_t)(i % n);
    return r < 0 ? r + n : r;
}

/* image node index of (i0,i1,i2); -1 when it falls out of a box */
static int64_t qg_node_image(const aim_gsym *g, const aim_gsym_op *op, const int32_t T[3], const int32_t i[3])
{
    int32_t j[3];
    for (int k = 0; k < 3; ++k) {
        const int32_t n = g->mesh[k];
        const int64_t v = (int64_t)op->s[k] * (int64_t)i[op->p[k]] + (int64_t)T[k];
        if (g->periodic) j[k] = qg_mod(v, n);
        else if (v < 0 || v >= n) return -1;
        else j[k] = (int32_t)v;
    }
    return ((int64_t)j[0] * g->mesh[1] + j[1]) * g->mesh[2] + j[2];
}

static double qg_array_residual(const aim_gsym *g, const aim_gsym_op *op, const int32_t T[3], const double *rho,
                                double scale)
{
    double worst = 0.0;
    int32_t i[3];
    for (i[0] = 0; i[0] < g->mesh[0]; ++i[0]) {
        for (i[1] = 0; i[1] < g->mesh[1]; ++i[1]) {
            for (i[2] = 0; i[2] < g->mesh[2]; ++i[2]) {
                const int64_t src = ((int64_t)i[0] * g->mesh[1] + i[1]) * g->mesh[2] + i[2];
                const int64_t dst = qg_node_image(g, op, T, i);
                if (dst < 0) return INFINITY;
                const double d = fabs(rho[dst] - rho[src]);
                if (d > worst) worst = d;
            }
        }
    }
    return worst / scale;
}

/* index of the operation equal to c o b (composition: apply b, then c) among the certified ones, or -1 */
static int32_t qg_find_op(const aim_gsym *g, const aim_gsym_op *want)
{
    for (int32_t k = 0; k < g->n_ops; ++k) {
        const aim_gsym_op *o = &g->op[k];
        int same = 1;
        for (int a = 0; a < 3 && same; ++a) {
            if (o->p[a] != want->p[a] || o->s[a] != want->s[a]) same = 0;
            else {
                double d = o->tau[a] - want->tau[a];
                if (g->periodic) d -= nearbyint(d);
                if (fabs(d) > 1e-7) same = 0;
            }
        }
        if (same) return k;
    }
    return -1;
}

static void qg_compose(const aim_gsym_op *c, const aim_gsym_op *b, aim_gsym_op *out)
{
    /* c'_k = s^c_k c1_(p^c_k) + tau^c_k, with c1_j = s^b_j c_(p^b_j) + tau^b_j */
    for (int k = 0; k < 3; ++k) {
        const int j = c->p[k];
        out->p[k] = b->p[j];
        out->s[k] = c->s[k] * b->s[j];
        out->tau[k] = (double)c->s[k] * b->tau[j] + c->tau[k];
    }
}

/* drop operations, the worse of an offending pair first, until the rest is a group (the product of two is one of them) */
static void qg_close(aim_gsym *g, uint8_t *keep, const double *bad)
{
    for (int pass = 0; pass < 4 * g->n_ops + 4; ++pass) {
        int changed = 0;
        for (int32_t i = 1; i < g->n_ops && !changed; ++i) {
            if (!keep[i]) continue;
            for (int32_t j = 1; j < g->n_ops && !changed; ++j) {
                if (!keep[j]) continue;
                aim_gsym_op prod;
                qg_compose(&g->op[i], &g->op[j], &prod);
                const int32_t m = qg_find_op(g, &prod);
                if (m >= 0 && keep[m]) continue;
                keep[(bad[i] > bad[j]) ? i : j] = 0;
                changed = 1;
            }
        }
        if (!changed) break;
    }
}

AIM_INTERNAL aim_gsym *aim_gsym_create(const aim_ctx *ctx, const aim_gsym_field *fld, aim_gsym_report *rep)
{
    if (rep) {
        memset(rep, 0, sizeof(*rep));
        rep->mode = aim_sym_mode(ctx);
        rep->verified = -1;
        snprintf(rep->label, sizeof(rep->label), "%s", "C1");
    }
    /* off skips the analysis; report makes it, records it and hands back no group (the run is in C1) */
    if (!fld || !fld->rho || fld->n_atoms < 1 || !fld->atom_xyz || aim_sym_mode(ctx) == AIM_SYM_MODE_OFF) return NULL;
    const int report_only = (aim_sym_mode(ctx) == AIM_SYM_MODE_REPORT);
    aim_sym_tols tols;
    if (aim_sym_tolerances(ctx, 0.0, &tols) != AIM_OK) return NULL;
    if (rep) rep->state_tol = tols.state_tol;

    aim_gsym *g = (aim_gsym *)calloc(1u, sizeof(*g));
    if (!g) return NULL;
    g->periodic = fld->periodic;
    memcpy(g->mesh, fld->mesh, sizeof(g->mesh));
    memcpy(g->origin, fld->origin, sizeof(g->origin));
    memcpy(g->span, fld->span, sizeof(g->span));
    double det = 0.0;
    if (!aim_h5_solid_inv3(g->span, g->span_inv, &det)) { free(g); return NULL; }

    /* the nuclear frame */
    aim_sym_group grp;
    memset(&grp, 0, sizeof(grp));
    int32_t rc;
    double *Z = (double *)malloc((size_t)fld->n_atoms * sizeof(double));
    if (!Z) { free(g); return NULL; }
    for (int32_t a = 0; a < fld->n_atoms; ++a) Z[a] = fld->atom_charge ? fld->atom_charge[a] : 1.0;
    if (fld->periodic) {
        double *frac = (double *)malloc((size_t)fld->n_atoms * 3u * sizeof(double));
        if (!frac) { free(Z); free(g); return NULL; }
        for (int32_t a = 0; a < fld->n_atoms; ++a) {
            double c[3];
            qg_frac(g, fld->atom_xyz + 3 * a, c);
            for (int k = 0; k < 3; ++k) frac[3 * a + k] = c[k];
        }
        rc = aim_sym_crystal_space_group(g->span, fld->n_atoms, Z, frac, tols.geom_tol, &grp);
        free(frac);
    } else {
        rc = aim_sym_detect_atoms(Z, NULL, NULL, NULL, fld->n_atoms, fld->atom_xyz, tols.geom_tol, tols.field_tol, &grp);
    }
    free(Z);
    if (rc != AIM_OK || grp.n_ops < 1) { aim_sym_group_free(&grp); free(g); return NULL; }
    if (rep) rep->n_found = grp.n_ops;
    if (grp.n_ops == 1) { aim_sym_group_free(&grp); free(g); return NULL; }

    /* each operation in the fractional coordinates of the cell: c' = M c + tau, M = B^-t R B^t */
    const int32_t nf = grp.n_ops;
    aim_gsym_op *cand = (aim_gsym_op *)calloc((size_t)nf, sizeof(*cand));
    uint8_t *keep = (uint8_t *)calloc((size_t)nf, 1u);
    double *bad = (double *)calloc((size_t)nf, sizeof(double));
    if (!cand || !keep || !bad) { free(cand); free(keep); free(bad); aim_sym_group_free(&grp); free(g); return NULL; }
    double scale = fld->max_rho > 0.0 ? fld->max_rho : 1.0;
    int32_t n_grid = 0;
    double worst_kept = 0.0, best_rejected = 0.0;
    for (int32_t k = 0; k < nf; ++k) {
        const aim_sym_op *so = &grp.ops[k];
        /* x' = com + R (x - com) + t = R x + t_hat */
        double t_hat[3];
        for (int a = 0; a < 3; ++a) {
            t_hat[a] = grp.com[a] + so->t[a] -
                       (so->R[3 * a] * grp.com[0] + so->R[3 * a + 1] * grp.com[1] + so->R[3 * a + 2] * grp.com[2]);
        }
        /* B^t acts on c: x = origin + B^t c; so M = B^-t R B^t and tau = B^-t ((R - I) origin + t_hat) */
        double M[9], tau[3], w[3];
        for (int j = 0; j < 3; ++j) {
            /* column j of R B^t: R applied to the j-th lattice vector (row j of the span) */
            const double *bj = g->span + 3 * j;
            const double rb[3] = {so->R[0] * bj[0] + so->R[1] * bj[1] + so->R[2] * bj[2],
                                  so->R[3] * bj[0] + so->R[4] * bj[1] + so->R[5] * bj[2],
                                  so->R[6] * bj[0] + so->R[7] * bj[1] + so->R[8] * bj[2]};
            for (int i = 0; i < 3; ++i) {
                /* B^-t v = (v . column i of span_inv) */
                M[3 * i + j] = rb[0] * g->span_inv[0 + i] + rb[1] * g->span_inv[3 + i] + rb[2] * g->span_inv[6 + i];
            }
        }
        const double ro[3] = {so->R[0] * g->origin[0] + so->R[1] * g->origin[1] + so->R[2] * g->origin[2] - g->origin[0] + t_hat[0],
                              so->R[3] * g->origin[0] + so->R[4] * g->origin[1] + so->R[5] * g->origin[2] - g->origin[1] + t_hat[1],
                              so->R[6] * g->origin[0] + so->R[7] * g->origin[1] + so->R[8] * g->origin[2] - g->origin[2] + t_hat[2]};
        for (int i = 0; i < 3; ++i) w[i] = ro[0] * g->span_inv[0 + i] + ro[1] * g->span_inv[3 + i] + ro[2] * g->span_inv[6 + i];
        for (int i = 0; i < 3; ++i) tau[i] = w[i];
        aim_gsym_op *op = &cand[k];
        if (!qg_signed_perm(M, op->p, op->s)) continue;
        for (int i = 0; i < 3; ++i) op->tau[i] = tau[i];
        if (g->periodic) {
            for (int i = 0; i < 3; ++i) op->tau[i] -= floor(op->tau[i] + 1e-9); /* into [0, 1): the shift modulo the lattice */
        }
        int32_t T[3];
        if (!qg_node_map(g, op, T)) continue;
        ++n_grid;
        const double r = (k == 0) ? 0.0 : qg_array_residual(g, op, T, fld->rho, scale);
        op->residual = r;
        bad[k] = r;
        if (r <= tols.state_tol) {
            keep[k] = 1;
            if (r > worst_kept) worst_kept = r;
        } else if (best_rejected == 0.0 || r < best_rejected) {
            best_rejected = r;
        }
    }
    keep[0] = 1;
    g->n_ops = nf;
    g->op = cand; /* the closure below looks the products up among the candidates that are kept */
    /* closure over the kept candidates only: build the table of kept ones first */
    {
        int32_t w = 0;
        for (int32_t k = 0; k < nf; ++k) if (keep[k]) ++w;
        aim_gsym_op *tab = (aim_gsym_op *)calloc((size_t)w, sizeof(*tab));
        double *tbad = (double *)calloc((size_t)w, sizeof(double));
        uint8_t *tkeep = (uint8_t *)malloc((size_t)w);
        if (!tab || !tbad || !tkeep) {
            free(tab); free(tbad); free(tkeep); free(cand); free(keep); free(bad);
            aim_sym_group_free(&grp); free(g);
            return NULL;
        }
        int32_t m = 0;
        for (int32_t k = 0; k < nf; ++k) {
            if (!keep[k]) continue;
            tab[m] = cand[k];
            tbad[m] = bad[k];
            ++m;
        }
        free(cand);
        g->op = tab;
        g->n_ops = w;
        memset(tkeep, 1, (size_t)w);
        qg_close(g, tkeep, tbad);
        /* compact once more */
        int32_t w2 = 0;
        for (int32_t k = 0; k < w; ++k) if (tkeep[k]) tab[w2++] = tab[k];
        g->n_ops = w2;
        free(tbad); free(tkeep);
    }
    for (int32_t k = 0; k < g->n_ops; ++k) {
        aim_gsym_op want;
        /* inverse: c = s (c' - tau) per axis: p'[p[k]] = k, s' = s, tau'[p[k]] = -s[k] tau[k] */
        for (int a = 0; a < 3; ++a) {
            const int j = g->op[k].p[a];
            want.p[j] = a;
            want.s[j] = g->op[k].s[a];
            want.tau[j] = -(double)g->op[k].s[a] * g->op[k].tau[a];
        }
        if (g->periodic) for (int a = 0; a < 3; ++a) want.tau[a] -= floor(want.tau[a] + 1e-9);
        g->op[k].inv = qg_find_op(g, &want);
        if (g->op[k].inv < 0) g->op[k].inv = k; /* not a group after rounding: the sample step catches it */
    }
    if (rep) {
        rep->n_grid = n_grid;
        rep->n_state = g->n_ops;
        rep->n_used = report_only ? 1 : g->n_ops;
        rep->state_residual = worst_kept;
        rep->rejected_residual = best_rejected;
        /* the group that remains, named from the operations of the frame that it came from */
        snprintf(rep->label, sizeof(rep->label), "%d ops", (int)g->n_ops);
        if (g->n_ops < nf) {
            snprintf(rep->note, sizeof(rep->note),
                     "%d of %d operations of the nuclear frame map the grid onto itself (signed permutation of the axes, whole "
                     "node shifts) and %d leave the density invariant to %.0e", (int)n_grid, (int)nf, (int)g->n_ops, tols.state_tol);
        }
    }
    free(keep); free(bad);
    aim_sym_group_free(&grp);
    if (g->n_ops <= 1 || report_only) { aim_gsym_destroy(g); return NULL; }
    g->site_ok = (uint8_t *)malloc((size_t)g->n_ops);
    if (!g->site_ok) { aim_gsym_destroy(g); return NULL; }
    memset(g->site_ok, 1, (size_t)g->n_ops);
    return g;
}

/* ---------------------------------------------------------------------------------------------------------------
 * seeds
 * ------------------------------------------------------------------------------------------------------------ */

static uint64_t qg_key(const aim_gsym *g, const double c[3])
{
    uint64_t key = 0;
    for (int k = 0; k < 3; ++k) {
        double v = g->periodic ? qg_wrap01(c[k]) : c[k];
        if (!g->periodic) { /* a box: coordinates of the box in [0, 1], quantised on the same scale */ }
        int64_t q = (int64_t)floor(v * 2097152.0 + 0.5); /* 2^21 */
        if (g->periodic) q &= 2097151;
        else if (q < 0) q = 0;
        else if (q > 2097151) q = 2097151;
        key |= (uint64_t)q << (21 * k);
    }
    return key + 1u;
}

static int qg_set_has(const aim_gsym *g, uint64_t key)
{
    if (!g->keys) return 0;
    size_t h = (size_t)((key * 0x9E3779B97F4A7C15ull) >> 20) & (g->key_cap - 1);
    for (;;) {
        if (g->keys[h] == 0) return 0;
        if (g->keys[h] == key) return 1;
        h = (h + 1) & (g->key_cap - 1);
    }
}

static int qg_set_add(aim_gsym *g, uint64_t key)
{
    if (!g->keys || 2 * (g->key_n + 1) > g->key_cap) {
        const size_t cap = g->key_cap ? 2 * g->key_cap : 1u << 12;
        uint64_t *nk = (uint64_t *)calloc(cap, sizeof(uint64_t));
        if (!nk) return 0;
        for (size_t i = 0; i < g->key_cap; ++i) {
            if (!g->keys[i]) continue;
            size_t h = (size_t)((g->keys[i] * 0x9E3779B97F4A7C15ull) >> 20) & (cap - 1);
            while (nk[h]) h = (h + 1) & (cap - 1);
            nk[h] = g->keys[i];
        }
        free(g->keys);
        g->keys = nk;
        g->key_cap = cap;
    }
    size_t h = (size_t)((key * 0x9E3779B97F4A7C15ull) >> 20) & (g->key_cap - 1);
    for (;;) {
        if (g->keys[h] == key) return 1;
        if (g->keys[h] == 0) { g->keys[h] = key; ++g->key_n; return 1; }
        h = (h + 1) & (g->key_cap - 1);
    }
}

AIM_INTERNAL int aim_gsym_seed_visit(aim_gsym *g, const double x[3])
{
    if (!g) return 0;
    double c[3];
    qg_frac(g, x, c);
    if (qg_set_has(g, qg_key(g, c))) return 1;
    for (int32_t k = 0; k < g->n_ops; ++k) {
        double c2[3];
        qg_op_frac(&g->op[k], c, c2);
        (void)qg_set_add(g, qg_key(g, c2));
    }
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------
 * the sites: attractors form complete orbits under the operations that the quadrature uses
 * ------------------------------------------------------------------------------------------------------------ */

static double qg_site_dist(const aim_gsym *g, const double a[3], const double b[3])
{
    double ca[3], cb[3], d[3];
    qg_frac(g, a, ca);
    qg_frac(g, b, cb);
    for (int k = 0; k < 3; ++k) {
        d[k] = ca[k] - cb[k];
        if (g->periodic) d[k] -= nearbyint(d[k]);
    }
    double x[3];
    for (int j = 0; j < 3; ++j) x[j] = d[0] * g->span[0 + j] + d[1] * g->span[3 + j] + d[2] * g->span[6 + j];
    return sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
}

AIM_INTERNAL int32_t aim_gsym_set_sites(aim_gsym *g, int32_t n_sites, const double *xyz, double tol)
{
    if (!g) return 0;
    free(g->site_perm);
    g->site_perm = (int32_t *)malloc((size_t)g->n_ops * (size_t)(n_sites > 0 ? n_sites : 1) * sizeof(int32_t));
    if (!g->site_perm) { memset(g->site_ok, 0, (size_t)g->n_ops); g->site_ok[0] = 1; return 1; }
    g->n_sites = n_sites;
    double *bad = (double *)calloc((size_t)g->n_ops, sizeof(double));
    uint8_t *used = (uint8_t *)malloc((size_t)(n_sites > 0 ? n_sites : 1));
    if (!bad || !used) { free(bad); free(used); memset(g->site_ok, 0, (size_t)g->n_ops); g->site_ok[0] = 1; return 1; }
    for (int32_t k = 0; k < g->n_ops; ++k) {
        int ok = 1;
        double worst = 0.0;
        memset(used, 0, (size_t)n_sites);
        for (int32_t a = 0; a < n_sites && ok; ++a) {
            double img[3];
            aim_gsym_apply(g, k, xyz + 3 * a, img);
            int32_t best = -1;
            double bd = INFINITY;
            for (int32_t b = 0; b < n_sites; ++b) {
                const double d = qg_site_dist(g, img, xyz + 3 * b);
                if (d < bd) { bd = d; best = b; }
            }
            if (best < 0 || bd > tol || used[best]) ok = 0;
            else { used[best] = 1; g->site_perm[(size_t)k * (size_t)n_sites + (size_t)a] = best; }
            if (bd > worst) worst = bd;
        }
        g->site_ok[k] = (uint8_t)ok;
        bad[k] = ok ? 0.0 : worst;
    }
    g->site_ok[0] = 1;
    /* the operations that stay must be a group */
    for (int pass = 0; pass < 4 * g->n_ops + 4; ++pass) {
        int changed = 0;
        for (int32_t i = 1; i < g->n_ops && !changed; ++i) {
            if (!g->site_ok[i]) continue;
            for (int32_t j = 1; j < g->n_ops && !changed; ++j) {
                if (!g->site_ok[j]) continue;
                aim_gsym_op prod;
                qg_compose(&g->op[i], &g->op[j], &prod);
                const int32_t m = qg_find_op(g, &prod);
                if (m >= 0 && g->site_ok[m]) continue;
                g->site_ok[j] = 0;
                changed = 1;
            }
        }
        if (!changed) break;
    }
    int32_t n = 0;
    for (int32_t k = 0; k < g->n_ops; ++k) n += g->site_ok[k] ? 1 : 0;
    free(bad); free(used);
    return n;
}

AIM_INTERNAL int32_t aim_gsym_site_image(const aim_gsym *g, int32_t op, int32_t site)
{
    if (!g || !g->site_perm || op < 0 || op >= g->n_ops || !g->site_ok[op] || site < 0 || site >= g->n_sites) return -1;
    return g->site_perm[(size_t)op * (size_t)g->n_sites + (size_t)site];
}

/* ---------------------------------------------------------------------------------------------------------------
 * the samples of the cell-wise Gauss rule: 8 per cell, q = (((i0 m1 + i1) m2 + i2) * 8 + 4 b0 + 2 b1 + b2
 * ------------------------------------------------------------------------------------------------------------ */

typedef struct qg_sample_job {
    const aim_gsym *g;
    int32_t         m[3];
    int32_t         n_q;          /* operations in use */
    int32_t         q_op[256];    /* their indices in the table */
    int32_t         T[256][3];    /* shifts in cells */
    int64_t        *rep;
    uint8_t        *opx;
} qg_sample_job;

static void qg_sample_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qg_sample_job *jb = (qg_sample_job *)arg;
    const aim_gsym *g = jb->g;
    for (aim_int q = begin; q < end; ++q) {
        const int64_t cell = q >> 3;
        const int32_t bits = (int32_t)(q & 7);
        int32_t i[3], b[3];
        const int64_t n12 = (int64_t)jb->m[1] * jb->m[2];
        i[0] = (int32_t)(cell / n12);
        const int64_t rem = cell - (int64_t)i[0] * n12;
        i[1] = (int32_t)(rem / jb->m[2]);
        i[2] = (int32_t)(rem - (int64_t)i[1] * jb->m[2]);
        b[0] = (bits >> 2) & 1; b[1] = (bits >> 1) & 1; b[2] = bits & 1;
        int64_t best = (int64_t)q;
        int32_t best_op = 0;
        for (int32_t u = 1; u < jb->n_q; ++u) {
            const aim_gsym_op *op = &g->op[jb->q_op[u]];
            int32_t j[3], bj[3];
            int in_range = 1;
            for (int k = 0; k < 3; ++k) {
                const int32_t m = jb->m[k], src = op->p[k];
                int64_t v;
                if (op->s[k] > 0) { v = (int64_t)i[src] + jb->T[u][k]; bj[k] = b[src]; }
                else { v = (int64_t)jb->T[u][k] - 1 - i[src]; bj[k] = 1 - b[src]; }
                if (g->periodic) v = qg_mod(v, m);
                else if (v < 0 || v >= m) { in_range = 0; break; }
                j[k] = (int32_t)v;
            }
            if (!in_range) continue;
            const int64_t qi = ((((int64_t)j[0] * jb->m[1] + j[1]) * jb->m[2] + j[2]) << 3) |
                               (int64_t)((bj[0] << 2) | (bj[1] << 1) | bj[2]);
            if (qi < best) { best = qi; best_op = u; }
        }
        jb->rep[q] = best;
        /* q = image of the representative under the inverse of the operation that took q to it */
        jb->opx[q] = (uint8_t)(best == (int64_t)q ? 0 : g->op[jb->q_op[best_op]].inv);
    }
}

/* Representatives of the 8 m0 m1 m2 samples under the operations that take the attractors onto attractors and the sample
 * lattice of this mesh onto itself: rep[q] is the smallest sample of the orbit of q, and opx[q] the operation (an index in
 * the table of the group) that takes it to q; *n_reps counts the samples that are their own representative. */
AIM_INTERNAL int32_t aim_gsym_sample_orbits(
    aim_ctx *ctx, const aim_gsym *g, const int32_t m[3], int64_t *rep, uint8_t *opx, int64_t *n_reps, int32_t *n_ops_out)
{
    if (!g || !rep || !opx) return AIM_ERR_ARG;
    qg_sample_job *jb = (qg_sample_job *)calloc(1u, sizeof(*jb));
    if (!jb) return AIM_ERR_NOMEM;
    jb->g = g;
    memcpy(jb->m, m, sizeof(jb->m));
    jb->rep = rep;
    jb->opx = opx;
    jb->q_op[0] = 0;
    jb->n_q = 1;
    for (int32_t k = 1; k < g->n_ops && jb->n_q < 256; ++k) {
        if (!g->site_ok[k]) continue;
        const aim_gsym_op *op = &g->op[k];
        int ok = 1;
        int32_t T[3];
        for (int a = 0; a < 3 && ok; ++a) {
            if (m[op->p[a]] != m[a]) { ok = 0; break; }
            if (g->periodic) {
                const double t = op->tau[a] * (double)m[a];
                if (fabs(t - nearbyint(t)) > 1e-7) ok = 0;
                T[a] = (int32_t)nearbyint(t);
            } else {
                if (op->s[a] > 0 && fabs(op->tau[a]) < 1e-7) T[a] = 0;
                else if (op->s[a] < 0 && fabs(op->tau[a] - 1.0) < 1e-7) T[a] = m[a];
                else ok = 0;
            }
        }
        if (!ok) continue;
        jb->q_op[jb->n_q] = k;
        memcpy(jb->T[jb->n_q], T, sizeof(T));
        ++jb->n_q;
    }
    const aim_int n = (aim_int)(8 * (int64_t)m[0] * m[1] * m[2]);
    aim_parallel_for(ctx, n, qg_sample_worker, jb);
    int64_t reps = 0;
    for (aim_int q = 0; q < n; ++q) reps += (rep[q] == (int64_t)q) ? 1 : 0;
    if (n_reps) *n_reps = reps;
    if (n_ops_out) *n_ops_out = jb->n_q;
    free(jb);
    return AIM_OK;
}

#endif /* AIM_HAVE_HDF5 */
