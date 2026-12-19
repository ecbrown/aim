/*
 * aim_quad.c — Mandatory Centralized Adaptive Quadrature Engine
 *
 * Sole definition of embedded Gauss-Kronrod G7K15 / G15K31 1D/2D adaptive
 * integrators, monotonic left-to-right stack Kronrod integration for coupled
 * forward-state ODE integrands, adaptive probe-driven composite node/weight
 * builders on finite and semi-infinite domains, adaptive positive-weight
 * Lebedev spherical ladders honoring point-group site symmetry, and adaptive
 * atom-centered radial shell cubatures.
 *
 * Pure ISO C17: zero VLAs, zero _Complex, zero mutable globals.
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* -------------------------------------------------------------------------- *
 * 1. Embedded Gauss-Kronrod Tableaus (G7K15, G15K31) & Lebedev Ladder       *
 * -------------------------------------------------------------------------- */

static const double aim_quad_k15x[8] = {
    0.991455371120812639206854697526329,
    0.949107912342758524526189684047851,
    0.864864423359769072789712788640926,
    0.741531185599394439863864773280788,
    0.586087235467691130294144845693013,
    0.405845151377397166906606412076961,
    0.207784955007898467600689403773245,
    0.000000000000000000000000000000000
};

static const double aim_quad_k15w[8] = {
    0.022935322010529224963732008058970,
    0.063092092629978553290700663189204,
    0.104790010322250183839876322541518,
    0.140653259715525918745189590510238,
    0.169004726639267902826583426598550,
    0.190350578064785409913256402421014,
    0.204432940075298892414161999234649,
    0.209482141084727828012999174891714
};

static const double aim_quad_g7w[4] = {
    0.129484966168869693270611432679082,
    0.279705391489276667901467771423780,
    0.381830050505118944950369775488975,
    0.417959183673469387755102040816327
};

static const double aim_quad_k31x[16] = {
    0.998002298693397060285172840152271,
    0.987992518020485428489565718586613,
    0.967739075679139134257347978784337,
    0.937273392400705904307758947710209,
    0.897264532344081900882509656454496,
    0.848206583410427216200648320774217,
    0.790418501442465932967649294817947,
    0.724417731360170047416186054613938,
    0.650996741297416970533735895313275,
    0.570972172608538847537226737253911,
    0.485081863640239680693655740232351,
    0.394151347077563369897207370981045,
    0.299180007153168812166780024266389,
    0.201194093997434522300628303394596,
    0.101142066918717499027074231447392,
    0.000000000000000000000000000000000
};

static const double aim_quad_k31w[16] = {
    0.00537747987292334898779205143012765,
    0.01500794732931612253837476307580727,
    0.02546084732671532018687400101965336,
    0.03534636079137584622203794847836000,
    0.04458975132476487660822729937327969,
    0.05348152469092808726534314723943030,
    0.06200956780067064028513923096080293,
    0.06985412131872825870952007709914750,
    0.07684968075772037889443277748265901,
    0.08308050282313302103828924728610380,
    0.08856444305621177064727544369377430,
    0.09312659817082532122548687274734570,
    0.09664272698362367850517990762758934,
    0.09917359872179195933239317348460310,
    0.10076984552387559504494666261756970,
    0.10133000701479154901737479276749300
};

static const double aim_quad_g15w[8] = {
    0.0307532419961172683546283935772044,
    0.0703660474881081247092674164506673,
    0.1071592204671719350118695466858693,
    0.1395706779261543144478047945110283,
    0.1662692058169939335532008604812088,
    0.1861610000155622110268005618664228,
    0.1984314853271115764561183264438393,
    0.2025782419255612728806201999675190
};

static const int32_t aim_quad_leb_ladder[15] = {
    14, 26, 50, 110, 194, 302, 590, 974, 1454, 2030, 2702, 3470, 4334, 5294, 5810
};

/* -------------------------------------------------------------------------- *
 * 2. Context Parameter Accessors & Tableau Lookup                            *
 * -------------------------------------------------------------------------- */

double aim_quad_ctx_tol(const aim_ctx *ctx)
{
    double tol = aim_ctx_param_f64_or(ctx, "quad.tol", 1e-6);
    if (!isfinite(tol) || tol <= 0.0) tol = 1e-6;
    if (tol < 1e-13) tol = 1e-13;
    if (tol > 1e-2) tol = 1e-2;
    return tol;
}

int32_t aim_quad_ctx_max_radial_panels(const aim_ctx *ctx)
{
    int64_t n = aim_ctx_param_i64_or(ctx, "quad.max_radial_panels", 256);
    if (n < 8) n = 8;
    if (n > 65536) n = 65536;
    return (int32_t)n;
}

int32_t aim_quad_ctx_max_lebedev(const aim_ctx *ctx)
{
    int64_t n = aim_ctx_param_i64_or(ctx, "quad.max_lebedev", 1454);
    if (n < 14) n = 14;
    if (n > 5810) n = 5810;
    return aim_lebedev_select_count((int32_t)n, 1);
}

void aim_quad_g7k15_node(int32_t i, double *x_out, double *wk_out, double *wg_out)
{
    int32_t idx = (i < 0) ? 0 : (i > 14 ? 14 : i);
    int32_t m = (idx < 8) ? idx : (14 - idx);
    if (x_out) *x_out = (idx < 7) ? -aim_quad_k15x[m] : aim_quad_k15x[m];
    if (wk_out) *wk_out = aim_quad_k15w[m];
    if (wg_out) *wg_out = (m % 2) ? aim_quad_g7w[m / 2] : 0.0;
}

void aim_quad_g15k31_node(int32_t i, double *x_out, double *wk_out, double *wg_out)
{
    int32_t idx = (i < 0) ? 0 : (i > 30 ? 30 : i);
    int32_t m = (idx < 16) ? idx : (30 - idx);
    if (x_out) *x_out = (idx < 15) ? -aim_quad_k31x[m] : aim_quad_k31x[m];
    if (wk_out) *wk_out = aim_quad_k31w[m];
    if (wg_out) *wg_out = (m % 2) ? aim_quad_g15w[m / 2] : 0.0;
}

/* The n-point Gauss-Legendre rule on [-1, 1], nodes ascending, exact for polynomials of degree 2 n - 1. It is for the meshes
 * whose size is the caller's by contract (the exported patch of an interatomic surface is ias.n_polar x ias.n_azimuth
 * samples); it makes no decision about accuracy, which stays with the adaptive builders below. The arrays are allocated
 * here and are the caller's to free. */
int32_t aim_quad_sample_gauss_n(int32_t n, double **x_out, double **w_out)
{
    if (n < 1 || n > 4096 || !x_out || !w_out) return AIM_ERR_ARG;
    double *x = (double *)malloc((size_t)n * sizeof(double));
    double *w = (double *)malloc((size_t)n * sizeof(double));
    if (!x || !w) {
        free(x);
        free(w);
        return AIM_ERR_NOMEM;
    }
    const int32_t m = (n + 1) / 2;
    for (int32_t i = 0; i < m; ++i) {
        double z = cos(AIM_PI * ((double)i + 0.75) / ((double)n + 0.5)), pp = 1.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int32_t j = 1; j <= n; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * (double)j - 1.0) * z * p2 - ((double)j - 1.0) * p3) / (double)j;
            }
            pp = (double)n * (z * p1 - p2) / (z * z - 1.0);
            const double dz = p1 / pp;
            z -= dz;
            if (fabs(dz) <= 4.0 * DBL_EPSILON) break;
        }
        const double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        x[i] = -z;
        x[n - 1 - i] = z;
        w[i] = wi;
        w[n - 1 - i] = wi;
    }
    *x_out = x;
    *w_out = w;
    return AIM_OK;
}

#ifdef AIM_HAVE_HDF5
void aim_quad_unit_gauss_node(int32_t order, int32_t idx, double *u_out, double *w_out)
{
    if (order == 3) {
        static const double s35 = 0.77459666924148337703585307995648; /* sqrt(3/5) */
        const double x[3] = {-s35, 0.0, s35};
        const double w[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
        int32_t i = (idx < 0) ? 0 : (idx > 2 ? 2 : idx);
        if (u_out) *u_out = 0.5 * (1.0 + x[i]);
        if (w_out) *w_out = 0.5 * w[i];
        return;
    }
    const double s13 = 0.57735026918962576450914878050196; /* 1/sqrt(3) */
    int32_t i = (idx & 1);
    if (u_out) *u_out = 0.5 * (1.0 + (i ? s13 : -s13));
    if (w_out) *w_out = 0.5;
}
#endif

/* -------------------------------------------------------------------------- *
 * 3. Internal Panel Helpers & Priority-Heap Adaptive 1D Vector Integrator   *
 * -------------------------------------------------------------------------- */

typedef struct aim_quad_panel1d {
    double  lo;
    double  hi;
    int32_t depth;
    double  err;
    double  *val_k;
    double  *err_k;
} aim_quad_panel1d;

static int aim_quad_dbl_cmp(const void *a, const void *b)
{
    double da = *(const double *)a;
    double db = *(const double *)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

static void aim_quad_eval_panel1d(
    int32_t high_order,
    int32_t n_comp,
    aim_quad_fn1d fn,
    void *user,
    double lo,
    double hi,
    double *val_k,
    double *val_g,
    double *err_k,
    double *f_scr,
    int32_t *n_evals_io,
    int32_t *rc_io)
{
    const int32_t n_nodes = high_order ? 31 : 15;
    const double mid = 0.5 * (lo + hi);
    const double half = 0.5 * (hi - lo);
    memset(val_k, 0, (size_t)n_comp * sizeof(double));
    memset(val_g, 0, (size_t)n_comp * sizeof(double));

    for (int32_t i = 0; i < n_nodes; ++i) {
        double x = 0.0, wk = 0.0, wg = 0.0;
        if (high_order) aim_quad_g15k31_node(i, &x, &wk, &wg);
        else aim_quad_g7k15_node(i, &x, &wk, &wg);
        const double pt = mid + half * x;
        int32_t rc = fn(pt, f_scr, user);
        if (n_evals_io) ++(*n_evals_io);
        if (rc != AIM_OK) {
            if (*rc_io == AIM_OK) *rc_io = rc;
            return;
        }
        const double hk = half * wk;
        const double hg = half * wg;
        for (int32_t c = 0; c < n_comp; ++c) {
            const double fv = f_scr[c];
            if (!isfinite(fv)) {
                if (*rc_io == AIM_OK) *rc_io = AIM_ERR_RANGE;
                return;
            }
            val_k[c] += hk * fv;
            if (hg != 0.0) val_g[c] += hg * fv;
        }
    }
    for (int32_t c = 0; c < n_comp; ++c) {
        err_k[c] = fabs(val_k[c] - val_g[c]);
    }
}

static int aim_quad_panel_higher(const aim_quad_panel1d *a, const aim_quad_panel1d *b)
{
    return a->err > b->err;
}

static void aim_quad_heap_sift_up(aim_quad_panel1d *heap, int32_t idx)
{
    while (idx > 0) {
        int32_t p = (idx - 1) / 2;
        if (!aim_quad_panel_higher(&heap[idx], &heap[p])) break;
        aim_quad_panel1d tmp = heap[idx];
        heap[idx] = heap[p];
        heap[p] = tmp;
        idx = p;
    }
}

static void aim_quad_heap_sift_down(aim_quad_panel1d *heap, int32_t n, int32_t idx)
{
    for (;;) {
        int32_t l = 2 * idx + 1;
        int32_t r = l + 1;
        int32_t best = idx;
        if (l < n && aim_quad_panel_higher(&heap[l], &heap[best])) best = l;
        if (r < n && aim_quad_panel_higher(&heap[r], &heap[best])) best = r;
        if (best == idx) break;
        aim_quad_panel1d tmp = heap[idx];
        heap[idx] = heap[best];
        heap[best] = tmp;
        idx = best;
    }
}

static void aim_quad_resolve_1d_opts(
    const aim_ctx *ctx, const aim_quad_1d_opts *opts_opt,
    double *abs_tol_out, double *rel_tol_out,
    int32_t *max_panels_out, int32_t *max_depth_out, int32_t *high_order_out)
{
    const double ctx_tol = aim_quad_ctx_tol(ctx);
    const int32_t ctx_mp = aim_quad_ctx_max_radial_panels(ctx);
    *abs_tol_out = (opts_opt && opts_opt->abs_tol > 0.0) ? opts_opt->abs_tol : ctx_tol;
    *rel_tol_out = (opts_opt && opts_opt->rel_tol > 0.0) ? opts_opt->rel_tol : ctx_tol;
    *max_panels_out = (opts_opt && opts_opt->max_panels > 0) ? opts_opt->max_panels : ctx_mp;
    if (*max_panels_out < 1) *max_panels_out = 1;
    *max_depth_out = (opts_opt && opts_opt->max_depth > 0) ? opts_opt->max_depth : 42;
    *high_order_out = (opts_opt && opts_opt->high_order) ? 1 : 0;
}

static int32_t aim_quad_build_edges(
    double a, double b, int32_t n_splits, const double *splits,
    int32_t *n_edges_out, double **edges_out)
{
    int32_t cap = 2 + (n_splits > 0 ? n_splits : 0);
    double *edges = (double *)malloc((size_t)cap * sizeof(double));
    if (!edges) return AIM_ERR_NOMEM;
    edges[0] = a;
    int32_t n = 1;
    if (n_splits > 0 && splits) {
        double *sorted = (double *)malloc((size_t)n_splits * sizeof(double));
        if (!sorted) { free(edges); return AIM_ERR_NOMEM; }
        memcpy(sorted, splits, (size_t)n_splits * sizeof(double));
        qsort(sorted, (size_t)n_splits, sizeof(double), aim_quad_dbl_cmp);
        for (int32_t i = 0; i < n_splits; ++i) {
            if (isfinite(sorted[i]) && sorted[i] > edges[n - 1] && sorted[i] < b) {
                edges[n++] = sorted[i];
            }
        }
        free(sorted);
    }
    edges[n++] = b;
    *n_edges_out = n;
    *edges_out = edges;
    return AIM_OK;
}

int32_t aim_quad_1d_vec(
    const aim_ctx *ctx,
    double a,
    double b,
    int32_t n_comp,
    aim_quad_fn1d fn,
    void *user,
    const aim_quad_1d_opts *opts_opt,
    double *integral_out,
    aim_quad_1d_report *report_out)
{
    if (!fn || n_comp <= 0 || !integral_out || !isfinite(a) || !isfinite(b)) {
        return AIM_ERR_ARG;
    }
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (a == b) {
        memset(integral_out, 0, (size_t)n_comp * sizeof(double));
        return AIM_OK;
    }
    int flip = 0;
    if (b < a) {
        double t = a; a = b; b = t;
        flip = 1;
    }

    double abs_tol = 0.0, rel_tol = 0.0;
    int32_t max_panels = 0, max_depth = 0, high_order = 0;
    aim_quad_resolve_1d_opts(ctx, opts_opt, &abs_tol, &rel_tol, &max_panels, &max_depth, &high_order);

    int32_t n_edges = 0;
    double *edges = NULL;
    int32_t rc = aim_quad_build_edges(
        a, b, opts_opt ? opts_opt->n_splits : 0, opts_opt ? opts_opt->splits : NULL,
        &n_edges, &edges);
    if (rc != AIM_OK) return rc;

    int32_t n_init = n_edges - 1;
    if (max_panels < n_init) max_panels = n_init;
    if ((size_t)max_panels > SIZE_MAX / (size_t)(2 * n_comp) / sizeof(double)) {
        free(edges);
        return AIM_ERR_RANGE;
    }

    aim_quad_panel1d *heap = (aim_quad_panel1d *)calloc((size_t)max_panels, sizeof(aim_quad_panel1d));
    double *slab = (double *)calloc((size_t)max_panels * (size_t)(2 * n_comp), sizeof(double));
    double *tot_val = (double *)calloc((size_t)n_comp, sizeof(double));
    double *tot_err = (double *)calloc((size_t)n_comp, sizeof(double));
    double *val_g = (double *)malloc((size_t)n_comp * sizeof(double));
    double *f_scr = (double *)malloc((size_t)n_comp * sizeof(double));
    double *right_val = (double *)malloc((size_t)n_comp * sizeof(double));
    double *right_err = (double *)malloc((size_t)n_comp * sizeof(double));
    if (!heap || !slab || !tot_val || !tot_err || !val_g || !f_scr || !right_val || !right_err) {
        free(heap); free(slab); free(tot_val); free(tot_err);
        free(val_g); free(f_scr); free(right_val); free(right_err); free(edges);
        return AIM_ERR_NOMEM;
    }

    int32_t n_pan = 0, n_evals = 0, unconverged = 0;
    for (int32_t i = 0; i < n_init && rc == AIM_OK; ++i) {
        aim_quad_panel1d *p = &heap[n_pan];
        p->lo = edges[i];
        p->hi = edges[i + 1];
        p->depth = 0;
        p->val_k = slab + (size_t)n_pan * (size_t)(2 * n_comp);
        p->err_k = p->val_k + n_comp;
        aim_quad_eval_panel1d(
            high_order, n_comp, fn, user, p->lo, p->hi,
            p->val_k, val_g, p->err_k, f_scr, &n_evals, &rc);
        if (rc != AIM_OK) break;
        double emax = 0.0;
        for (int32_t c = 0; c < n_comp; ++c) {
            tot_val[c] += p->val_k[c];
            tot_err[c] += p->err_k[c];
            if (p->err_k[c] > emax) emax = p->err_k[c];
        }
        p->err = emax;
        aim_quad_heap_sift_up(heap, n_pan);
        ++n_pan;
    }
    free(edges);

    while (rc == AIM_OK && n_pan < max_panels) {
        int all_ok = 1;
        for (int32_t c = 0; c < n_comp; ++c) {
            double target = fmax(abs_tol, rel_tol * fabs(tot_val[c]));
            if (tot_err[c] > target) {
                all_ok = 0;
                break;
            }
        }
        if (all_ok) break;

        aim_quad_panel1d top = heap[0];
        if (top.depth >= max_depth) {
            unconverged = 1;
            break;
        }
        double mid = 0.5 * (top.lo + top.hi);
        if (!(mid > top.lo && mid < top.hi)) {
            unconverged = 1;
            break;
        }

        double *left_val = top.val_k;
        double *left_err = top.err_k;
        for (int32_t c = 0; c < n_comp; ++c) {
            tot_val[c] -= left_val[c];
            tot_err[c] -= left_err[c];
        }

        double right_lo = mid, right_hi = top.hi;
        double left_lo = top.lo, left_hi = mid;
        int32_t next_depth = top.depth + 1;

        aim_quad_eval_panel1d(
            high_order, n_comp, fn, user, left_lo, left_hi,
            left_val, val_g, left_err, f_scr, &n_evals, &rc);
        if (rc != AIM_OK) break;
        aim_quad_eval_panel1d(
            high_order, n_comp, fn, user, right_lo, right_hi,
            right_val, val_g, right_err, f_scr, &n_evals, &rc);
        if (rc != AIM_OK) break;

        double emax_l = 0.0, emax_r = 0.0;
        for (int32_t c = 0; c < n_comp; ++c) {
            tot_val[c] += left_val[c] + right_val[c];
            tot_err[c] += left_err[c] + right_err[c];
            if (left_err[c] > emax_l) emax_l = left_err[c];
            if (right_err[c] > emax_r) emax_r = right_err[c];
        }

        heap[0].lo = left_lo;
        heap[0].hi = left_hi;
        heap[0].depth = next_depth;
        heap[0].err = emax_l;
        aim_quad_heap_sift_down(heap, n_pan, 0);

        aim_quad_panel1d *rp = &heap[n_pan];
        rp->lo = right_lo;
        rp->hi = right_hi;
        rp->depth = next_depth;
        rp->err = emax_r;
        rp->val_k = slab + (size_t)n_pan * (size_t)(2 * n_comp);
        rp->err_k = rp->val_k + n_comp;
        memcpy(rp->val_k, right_val, (size_t)n_comp * sizeof(double));
        memcpy(rp->err_k, right_err, (size_t)n_comp * sizeof(double));
        aim_quad_heap_sift_up(heap, n_pan);
        ++n_pan;
    }

    if (rc == AIM_OK) {
        double max_tot_err = 0.0;
        for (int32_t c = 0; c < n_comp; ++c) {
            double target = fmax(abs_tol, rel_tol * fabs(tot_val[c]));
            if (tot_err[c] > target) unconverged = 1;
            if (tot_err[c] > max_tot_err) max_tot_err = tot_err[c];
            integral_out[c] = flip ? -tot_val[c] : tot_val[c];
        }
        if (report_out) {
            report_out->err_est = max_tot_err;
            report_out->n_panels = n_pan;
            report_out->n_evals = n_evals;
            report_out->unconverged = unconverged;
        }
        if (unconverged) rc = AIM_ERR_CONVERGE;
    }

    free(heap); free(slab); free(tot_val); free(tot_err);
    free(val_g); free(f_scr); free(right_val); free(right_err);
    return rc;
}

/* -------------------------------------------------------------------------- *
 * 4. Monotonic Left-to-Right Adaptive G7K15 Stack Integrator                 *
 * -------------------------------------------------------------------------- */

typedef struct aim_quad_mono_frame {
    double  lo;
    double  hi;
    int32_t depth;
} aim_quad_mono_frame;

int32_t aim_quad_1d_mono(
    const aim_ctx *ctx,
    double a,
    double b,
    int32_t n_comp,
    size_t state_bytes,
    aim_quad_save_fn save_state,
    aim_quad_restore_fn restore_state,
    aim_quad_fn1d fn,
    void *user,
    const aim_quad_1d_opts *opts_opt,
    double *integral_out,
    aim_quad_1d_report *report_out)
{
    if (!fn || n_comp <= 0 || !integral_out || !isfinite(a) || !isfinite(b) || b < a) {
        return AIM_ERR_ARG;
    }
    if (state_bytes > 0u && (!save_state || !restore_state)) return AIM_ERR_ARG;
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (a == b) {
        memset(integral_out, 0, (size_t)n_comp * sizeof(double));
        return AIM_OK;
    }

    double abs_tol = 0.0, rel_tol = 0.0;
    int32_t max_panels = 0, max_depth = 0, high_order = 0;
    aim_quad_resolve_1d_opts(ctx, opts_opt, &abs_tol, &rel_tol, &max_panels, &max_depth, &high_order);

    int32_t n_edges = 0;
    double *edges = NULL;
    int32_t rc = aim_quad_build_edges(
        a, b, opts_opt ? opts_opt->n_splits : 0, opts_opt ? opts_opt->splits : NULL,
        &n_edges, &edges);
    if (rc != AIM_OK) return rc;

    /* When no splits are given, seed at least 4 initial sub-panels so local
     * error allocation starts cleanly on broad infinite/prolate domains. */
    int32_t stack_cap = max_panels + max_depth + 16;
    aim_quad_mono_frame *stack = (aim_quad_mono_frame *)malloc((size_t)stack_cap * sizeof(aim_quad_mono_frame));
    void *state_buf = (state_bytes > 0u) ? malloc(state_bytes) : NULL;
    double *tot_val = (double *)calloc((size_t)n_comp, sizeof(double));
    double *tot_err = (double *)calloc((size_t)n_comp, sizeof(double));
    double *pan_val = (double *)malloc((size_t)n_comp * sizeof(double));
    double *pan_g   = (double *)malloc((size_t)n_comp * sizeof(double));
    double *pan_err = (double *)malloc((size_t)n_comp * sizeof(double));
    double *f_scr   = (double *)malloc((size_t)n_comp * sizeof(double));
    if (!stack || (state_bytes > 0u && !state_buf) ||
        !tot_val || !tot_err || !pan_val || !pan_g || !pan_err || !f_scr) {
        free(stack); free(state_buf); free(tot_val); free(tot_err);
        free(pan_val); free(pan_g); free(pan_err); free(f_scr); free(edges);
        return AIM_ERR_NOMEM;
    }

    int32_t sp = 0;
    if (n_edges == 2) {
        const int32_t n0 = (max_panels >= 8) ? 4 : 1;
        for (int32_t i = n0 - 1; i >= 0; --i) {
            stack[sp].lo = a + (b - a) * ((double)i / (double)n0);
            stack[sp].hi = a + (b - a) * ((double)(i + 1) / (double)n0);
            stack[sp].depth = 0;
            ++sp;
        }
    } else {
        for (int32_t i = n_edges - 2; i >= 0; --i) {
            stack[sp].lo = edges[i];
            stack[sp].hi = edges[i + 1];
            stack[sp].depth = 0;
            ++sp;
        }
    }
    free(edges);

    const double span_tot = b - a;
    int32_t panels_accepted = 0, n_evals = 0, unconverged = 0;
    double scale_est = 1.0;

    while (sp > 0 && rc == AIM_OK) {
        aim_quad_mono_frame fr = stack[--sp];
        if (state_bytes > 0u) {
            rc = save_state(state_buf, user);
            if (rc != AIM_OK) break;
        }
        aim_quad_eval_panel1d(
            high_order, n_comp, fn, user, fr.lo, fr.hi,
            pan_val, pan_g, pan_err, f_scr, &n_evals, &rc);
        if (rc != AIM_OK) break;

        double max_scaled_err = 0.0;
        const double frac = (fr.hi - fr.lo) / span_tot;
        for (int32_t c = 0; c < n_comp; ++c) {
            double sc_c = fmax(scale_est, fabs(tot_val[c]) + fabs(pan_val[c]));
            double tol_c = fmax(abs_tol, rel_tol * sc_c) * frac;
            if (tol_c > 0.0) {
                double ratio = pan_err[c] / tol_c;
                if (ratio > max_scaled_err) max_scaled_err = ratio;
            }
        }

        double mid = 0.5 * (fr.lo + fr.hi);
        int can_split = (panels_accepted + sp + 1 < max_panels) &&
                        (sp + 2 < stack_cap) &&
                        (fr.depth < max_depth) &&
                        (mid > fr.lo && mid < fr.hi);

        if (max_scaled_err <= 1.0 || !can_split) {
            if (max_scaled_err > 1.0) unconverged = 1;
            for (int32_t c = 0; c < n_comp; ++c) {
                tot_val[c] += pan_val[c];
                tot_err[c] += pan_err[c];
                scale_est = fmax(scale_est, fabs(tot_val[c]));
            }
            ++panels_accepted;
        } else {
            if (state_bytes > 0u) {
                rc = restore_state(state_buf, user);
                if (rc != AIM_OK) break;
            }
            stack[sp++] = (aim_quad_mono_frame){mid, fr.hi, fr.depth + 1};
            stack[sp++] = (aim_quad_mono_frame){fr.lo, mid, fr.depth + 1};
        }
    }

    if (rc == AIM_OK) {
        double max_tot_err = 0.0;
        for (int32_t c = 0; c < n_comp; ++c) {
            double target = fmax(abs_tol, rel_tol * fabs(tot_val[c]));
            if (tot_err[c] > target) unconverged = 1;
            if (tot_err[c] > max_tot_err) max_tot_err = tot_err[c];
            integral_out[c] = tot_val[c];
        }
        if (report_out) {
            report_out->err_est = max_tot_err;
            report_out->n_panels = panels_accepted;
            report_out->n_evals = n_evals;
            report_out->unconverged = unconverged;
        }
        if (unconverged) rc = AIM_ERR_CONVERGE;
    }

    free(stack); free(state_buf); free(tot_val); free(tot_err);
    free(pan_val); free(pan_g); free(pan_err); free(f_scr);
    return rc;
}

/* -------------------------------------------------------------------------- *
 * 5. Adaptive Probe-Driven Composite G7K15 Rule Builders                     *
 * -------------------------------------------------------------------------- */

static int aim_quad_panel_lo_cmp(const void *a, const void *b)
{
    const aim_quad_panel1d *pa = (const aim_quad_panel1d *)a;
    const aim_quad_panel1d *pb = (const aim_quad_panel1d *)b;
    if (pa->lo < pb->lo) return -1;
    if (pa->lo > pb->lo) return 1;
    return 0;
}

typedef struct aim_quad_default_probe_ctx {
    double a;
    double alpha;
    int    is_inf;
} aim_quad_default_probe_ctx;

static int32_t aim_quad_default_probe_1d(double x, double *f_out, void *user)
{
    (void)user;
    f_out[0] = 1.0 + x * x;
    return AIM_OK;
}

static int32_t aim_quad_default_probe_inf(double t, double *f_out, void *user)
{
    const aim_quad_default_probe_ctx *pc = (const aim_quad_default_probe_ctx *)user;
    if (t >= 1.0 - 1e-14) {
        f_out[0] = 0.0;
        f_out[1] = 0.0;
        return AIM_OK;
    }
    double r = -log(1.0 - t) / pc->alpha;
    double jac = 1.0 / (pc->alpha * (1.0 - t));
    f_out[0] = exp(-pc->alpha * r) * jac;
    f_out[1] = (1.0 + r * r) * exp(-2.0 * pc->alpha * r) * jac;
    return AIM_OK;
}

static int32_t aim_quad_build_panels_1d(
    const aim_ctx *ctx,
    double a,
    double b,
    int32_t n_probe,
    aim_quad_fn1d probe_fn,
    void *probe_user,
    const aim_quad_1d_opts *opts_opt,
    int32_t *n_panels_out,
    aim_quad_panel1d **panels_out,
    double **slab_out)
{
    if (!isfinite(a) || !isfinite(b) || b <= a) return AIM_ERR_ARG;
    int32_t eff_ncomp = (probe_fn && n_probe > 0) ? n_probe : 1;
    aim_quad_fn1d eff_fn = (probe_fn && n_probe > 0) ? probe_fn : aim_quad_default_probe_1d;
    void *eff_user = (probe_fn && n_probe > 0) ? probe_user : NULL;

    double abs_tol = 0.0, rel_tol = 0.0;
    int32_t max_panels = 0, max_depth = 0, high_order = 0;
    aim_quad_resolve_1d_opts(ctx, opts_opt, &abs_tol, &rel_tol, &max_panels, &max_depth, &high_order);

    int32_t n_edges = 0;
    double *edges = NULL;
    int32_t rc = aim_quad_build_edges(
        a, b, opts_opt ? opts_opt->n_splits : 0, opts_opt ? opts_opt->splits : NULL,
        &n_edges, &edges);
    if (rc != AIM_OK) return rc;

    int32_t n_init = n_edges - 1;
    if (max_panels < n_init) max_panels = n_init;
    if ((size_t)max_panels > SIZE_MAX / (size_t)(2 * eff_ncomp) / sizeof(double)) {
        free(edges);
        return AIM_ERR_RANGE;
    }

    aim_quad_panel1d *heap = (aim_quad_panel1d *)calloc((size_t)max_panels, sizeof(aim_quad_panel1d));
    double *slab = (double *)calloc((size_t)max_panels * (size_t)(2 * eff_ncomp), sizeof(double));
    double *tot_val = (double *)calloc((size_t)eff_ncomp, sizeof(double));
    double *tot_err = (double *)calloc((size_t)eff_ncomp, sizeof(double));
    double *val_g = (double *)malloc((size_t)eff_ncomp * sizeof(double));
    double *f_scr = (double *)malloc((size_t)eff_ncomp * sizeof(double));
    double *right_val = (double *)malloc((size_t)eff_ncomp * sizeof(double));
    double *right_err = (double *)malloc((size_t)eff_ncomp * sizeof(double));
    if (!heap || !slab || !tot_val || !tot_err || !val_g || !f_scr || !right_val || !right_err) {
        free(heap); free(slab); free(tot_val); free(tot_err);
        free(val_g); free(f_scr); free(right_val); free(right_err); free(edges);
        return AIM_ERR_NOMEM;
    }

    int32_t n_pan = 0, n_evals = 0;
    for (int32_t i = 0; i < n_init && rc == AIM_OK; ++i) {
        aim_quad_panel1d *p = &heap[n_pan];
        p->lo = edges[i];
        p->hi = edges[i + 1];
        p->depth = 0;
        p->val_k = slab + (size_t)n_pan * (size_t)(2 * eff_ncomp);
        p->err_k = p->val_k + eff_ncomp;
        aim_quad_eval_panel1d(
            high_order, eff_ncomp, eff_fn, eff_user, p->lo, p->hi,
            p->val_k, val_g, p->err_k, f_scr, &n_evals, &rc);
        if (rc != AIM_OK) break;
        double emax = 0.0;
        for (int32_t c = 0; c < eff_ncomp; ++c) {
            tot_val[c] += p->val_k[c];
            tot_err[c] += p->err_k[c];
            if (p->err_k[c] > emax) emax = p->err_k[c];
        }
        p->err = emax;
        aim_quad_heap_sift_up(heap, n_pan);
        ++n_pan;
    }
    free(edges);

    while (rc == AIM_OK && n_pan < max_panels) {
        int all_ok = 1;
        for (int32_t c = 0; c < eff_ncomp; ++c) {
            double target = fmax(abs_tol, rel_tol * fabs(tot_val[c]));
            if (tot_err[c] > target) {
                all_ok = 0;
                break;
            }
        }
        if (all_ok) break;
        aim_quad_panel1d top = heap[0];
        if (top.depth >= max_depth) break;
        double mid = 0.5 * (top.lo + top.hi);
        if (!(mid > top.lo && mid < top.hi)) break;

        double *left_val = top.val_k;
        double *left_err = top.err_k;
        for (int32_t c = 0; c < eff_ncomp; ++c) {
            tot_val[c] -= left_val[c];
            tot_err[c] -= left_err[c];
        }
        aim_quad_eval_panel1d(
            high_order, eff_ncomp, eff_fn, eff_user, top.lo, mid,
            left_val, val_g, left_err, f_scr, &n_evals, &rc);
        if (rc != AIM_OK) break;
        aim_quad_eval_panel1d(
            high_order, eff_ncomp, eff_fn, eff_user, mid, top.hi,
            right_val, val_g, right_err, f_scr, &n_evals, &rc);
        if (rc != AIM_OK) break;

        double emax_l = 0.0, emax_r = 0.0;
        for (int32_t c = 0; c < eff_ncomp; ++c) {
            tot_val[c] += left_val[c] + right_val[c];
            tot_err[c] += left_err[c] + right_err[c];
            if (left_err[c] > emax_l) emax_l = left_err[c];
            if (right_err[c] > emax_r) emax_r = right_err[c];
        }
        heap[0].lo = top.lo;
        heap[0].hi = mid;
        heap[0].depth = top.depth + 1;
        heap[0].err = emax_l;
        aim_quad_heap_sift_down(heap, n_pan, 0);

        aim_quad_panel1d *rp = &heap[n_pan];
        rp->lo = mid;
        rp->hi = top.hi;
        rp->depth = top.depth + 1;
        rp->err = emax_r;
        rp->val_k = slab + (size_t)n_pan * (size_t)(2 * eff_ncomp);
        rp->err_k = rp->val_k + eff_ncomp;
        memcpy(rp->val_k, right_val, (size_t)eff_ncomp * sizeof(double));
        memcpy(rp->err_k, right_err, (size_t)eff_ncomp * sizeof(double));
        aim_quad_heap_sift_up(heap, n_pan);
        ++n_pan;
    }

    free(tot_val); free(tot_err); free(val_g); free(f_scr); free(right_val); free(right_err);
    if (rc != AIM_OK) {
        free(heap);
        free(slab);
        return rc;
    }
    qsort(heap, (size_t)n_pan, sizeof(aim_quad_panel1d), aim_quad_panel_lo_cmp);
    *n_panels_out = n_pan;
    *panels_out = heap;
    *slab_out = slab;
    return AIM_OK;
}

int32_t aim_quad_build_rule_1d(
    const aim_ctx *ctx,
    double a,
    double b,
    int32_t n_probe,
    aim_quad_fn1d probe_fn,
    void *probe_user,
    const aim_quad_1d_opts *opts_opt,
    int32_t *n_pts_out,
    double **x_out,
    double **wk_out,
    double **wg_opt_out)
{
    if (!n_pts_out || !x_out || !wk_out || !isfinite(a) || !isfinite(b) || b <= a) {
        return AIM_ERR_ARG;
    }
    *n_pts_out = 0;
    *x_out = NULL;
    *wk_out = NULL;
    if (wg_opt_out) *wg_opt_out = NULL;

    int32_t n_pan = 0;
    aim_quad_panel1d *panels = NULL;
    double *slab = NULL;
    int32_t rc = aim_quad_build_panels_1d(ctx, a, b, n_probe, probe_fn, probe_user, opts_opt,
                                          &n_pan, &panels, &slab);
    if (rc != AIM_OK) return rc;

    const int32_t high_order = (opts_opt && opts_opt->high_order) ? 1 : 0;
    const int32_t n_per = high_order ? 31 : 15;
    if (n_pan > INT32_MAX / n_per) {
        free(panels); free(slab);
        return AIM_ERR_RANGE;
    }
    const int32_t n_pts = n_pan * n_per;
    double *xs = (double *)malloc((size_t)n_pts * sizeof(double));
    double *wks = (double *)malloc((size_t)n_pts * sizeof(double));
    double *wgs = wg_opt_out ? (double *)malloc((size_t)n_pts * sizeof(double)) : NULL;
    if (!xs || !wks || (wg_opt_out && !wgs)) {
        free(xs); free(wks); free(wgs); free(panels); free(slab);
        return AIM_ERR_NOMEM;
    }

    int32_t pos = 0;
    for (int32_t p = 0; p < n_pan; ++p) {
        const double mid = 0.5 * (panels[p].lo + panels[p].hi);
        const double half = 0.5 * (panels[p].hi - panels[p].lo);
        for (int32_t i = 0; i < n_per; ++i, ++pos) {
            double x = 0.0, wk = 0.0, wg = 0.0;
            if (high_order) aim_quad_g15k31_node(i, &x, &wk, &wg);
            else aim_quad_g7k15_node(i, &x, &wk, &wg);
            xs[pos] = mid + half * x;
            wks[pos] = half * wk;
            if (wgs) wgs[pos] = half * wg;
        }
    }
    free(panels);
    free(slab);
    *n_pts_out = n_pts;
    *x_out = xs;
    *wk_out = wks;
    if (wg_opt_out) *wg_opt_out = wgs;
    return AIM_OK;
}

typedef struct aim_quad_inf_wrap {
    double        a;
    double        alpha;
    int32_t       n_probe;
    aim_quad_fn1d fn;
    void         *user;
} aim_quad_inf_wrap;

static int32_t aim_quad_inf_probe_eval(double t, double *f_out, void *user)
{
    const aim_quad_inf_wrap *iw = (const aim_quad_inf_wrap *)user;
    if (t >= 1.0 - 1e-15) {
        memset(f_out, 0, (size_t)iw->n_probe * sizeof(double));
        return AIM_OK;
    }
    double one_m = 1.0 - t;
    double x = iw->a - log(one_m) / iw->alpha;
    double jac = 1.0 / (iw->alpha * one_m);
    int32_t rc = iw->fn(x, f_out, iw->user);
    if (rc != AIM_OK) return rc;
    for (int32_t c = 0; c < iw->n_probe; ++c) f_out[c] *= jac;
    return AIM_OK;
}

int32_t aim_quad_build_rule_inf(
    const aim_ctx *ctx,
    double a,
    double alpha_scale,
    int32_t n_probe,
    aim_quad_fn1d probe_fn,
    void *probe_user,
    const aim_quad_1d_opts *opts_opt,
    int32_t *n_pts_out,
    double **x_out,
    double **wk_out,
    double **wg_opt_out)
{
    if (!n_pts_out || !x_out || !wk_out || !isfinite(a) || !(alpha_scale > 0.0)) {
        return AIM_ERR_ARG;
    }
    double *t_splits = NULL;
    aim_quad_1d_opts local_opts;
    if (opts_opt) local_opts = *opts_opt;
    else memset(&local_opts, 0, sizeof(local_opts));

    if (local_opts.n_splits > 0 && local_opts.splits) {
        t_splits = (double *)malloc((size_t)local_opts.n_splits * sizeof(double));
        if (!t_splits) return AIM_ERR_NOMEM;
        int32_t nt = 0;
        for (int32_t i = 0; i < local_opts.n_splits; ++i) {
            if (local_opts.splits[i] > a) {
                double tv = 1.0 - exp(-alpha_scale * (local_opts.splits[i] - a));
                if (tv > 0.0 && tv < 1.0 - 1e-12) t_splits[nt++] = tv;
            }
        }
        local_opts.n_splits = nt;
        local_opts.splits = t_splits;
    }

    int32_t n_pts = 0;
    double *ts = NULL, *wtk = NULL, *wtg = NULL;
    int32_t rc;
    if (probe_fn && n_probe > 0) {
        aim_quad_inf_wrap iw = {a, alpha_scale, n_probe, probe_fn, probe_user};
        rc = aim_quad_build_rule_1d(ctx, 0.0, 1.0 - 1e-12, n_probe, aim_quad_inf_probe_eval, &iw,
                                    &local_opts, &n_pts, &ts, &wtk, wg_opt_out ? &wtg : NULL);
    } else {
        aim_quad_default_probe_ctx dc = {a, alpha_scale, 1};
        rc = aim_quad_build_rule_1d(ctx, 0.0, 1.0 - 1e-12, 2, aim_quad_default_probe_inf, &dc,
                                    &local_opts, &n_pts, &ts, &wtk, wg_opt_out ? &wtg : NULL);
    }
    free(t_splits);
    if (rc != AIM_OK) return rc;

    for (int32_t i = 0; i < n_pts; ++i) {
        double one_m = fmax(1.0 - ts[i], 1e-14);
        double jac = 1.0 / (alpha_scale * one_m);
        ts[i] = a - log(one_m) / alpha_scale;
        wtk[i] *= jac;
        if (wtg) wtg[i] *= jac;
    }
    *n_pts_out = n_pts;
    *x_out = ts;
    *wk_out = wtk;
    if (wg_opt_out) *wg_opt_out = wtg;
    return AIM_OK;
}

typedef struct aim_quad_rad_probe_ctx {
    double        R_mk;
    int32_t       map_kind;
    int32_t       n_probe;
    aim_quad_fn1d fn_r;
    void         *user;
} aim_quad_rad_probe_ctx;

static void aim_quad_rad_eval_map(
    int32_t map_kind, double R_mk, double t, double *r_out, double *jac_r2_out)
{
    double one_m = fmax(1.0 - t, 1e-12);
    double r = 0.0, dr = 0.0;
    if (map_kind == AIM_QUAD_RAD_TREUTLER) {
        r = R_mk * (t * t) / one_m;
        dr = R_mk * t * (2.0 - t) / (one_m * one_m);
    } else if (map_kind == AIM_QUAD_RAD_BECKE) {
        r = R_mk * t / one_m;
        dr = R_mk / (one_m * one_m);
    } else {
        double t3 = t * t * t;
        double d1 = fmax(1.0 - t3, 1e-14);
        r = -R_mk * log(d1);
        dr = (3.0 * R_mk * t * t) / d1;
    }
    *r_out = r;
    *jac_r2_out = dr * r * r;
}

static int32_t aim_quad_rad_probe_fn(double t, double *f_out, void *user)
{
    const aim_quad_rad_probe_ctx *pc = (const aim_quad_rad_probe_ctx *)user;
    double r = 0.0, jac = 0.0;
    aim_quad_rad_eval_map(pc->map_kind, pc->R_mk, t, &r, &jac);
    if (pc->fn_r && pc->n_probe > 0) {
        int32_t rc = pc->fn_r(r, f_out, pc->user);
        if (rc != AIM_OK) return rc;
        for (int32_t c = 0; c < pc->n_probe; ++c) f_out[c] *= jac;
        return AIM_OK;
    }
    f_out[0] = jac * (exp(-1.5 * r / pc->R_mk) + 10.0 * exp(-5.0 * r / pc->R_mk));
    return AIM_OK;
}

int32_t aim_quad_build_becke_rad_rule(
    const aim_ctx *ctx,
    int32_t map_kind,
    double R_mk,
    double cutoff_r,
    int32_t n_probe,
    aim_quad_fn1d probe_r_fn,
    void *probe_user,
    const aim_quad_1d_opts *opts_opt,
    int32_t *n_r_pts_out,
    double **r_out,
    double **w_r_k15_out,
    double **w_r_g7_out)
{
    if (!n_r_pts_out || !r_out || !w_r_k15_out || !(R_mk > 0.0)) return AIM_ERR_ARG;
    double t_max = 1.0 - 1e-4;
    if (cutoff_r > 0.0) {
        if (map_kind == AIM_QUAD_RAD_MK) {
            double e = exp(-cutoff_r / R_mk);
            double tc = cbrt(fmax(0.0, 1.0 - e));
            if (tc > 0.05 && tc < t_max) t_max = tc;
        } else if (map_kind == AIM_QUAD_RAD_BECKE) {
            double tc = cutoff_r / (cutoff_r + R_mk);
            if (tc > 0.05 && tc < t_max) t_max = tc;
        }
    }
    aim_quad_rad_probe_ctx pc = {R_mk, map_kind, n_probe, probe_r_fn, probe_user};
    int32_t eff_nprobe = (probe_r_fn && n_probe > 0) ? n_probe : 1;
    int32_t n_pts = 0;
    double *ts = NULL, *wtk = NULL, *wtg = NULL;
    int32_t rc = aim_quad_build_rule_1d(
        ctx, 0.0, t_max, eff_nprobe, aim_quad_rad_probe_fn, &pc, opts_opt,
        &n_pts, &ts, &wtk, w_r_g7_out ? &wtg : NULL);
    if (rc != AIM_OK) return rc;

    for (int32_t i = 0; i < n_pts; ++i) {
        double r = 0.0, jac = 0.0;
        aim_quad_rad_eval_map(map_kind, R_mk, ts[i], &r, &jac);
        ts[i] = r;
        wtk[i] *= jac;
        if (wtg) wtg[i] *= jac;
    }
    *n_r_pts_out = n_pts;
    *r_out = ts;
    *w_r_k15_out = wtk;
    if (w_r_g7_out) *w_r_g7_out = wtg;
    return AIM_OK;
}

/* -------------------------------------------------------------------------- *
 * 6. Anisotropic Adaptive 2D G7K15 x G7K15 Integrator                        *
 * -------------------------------------------------------------------------- */

typedef struct aim_quad_patch2d {
    double  ua, ub, va, vb;
    int32_t depth;
    double  err;
    double  err_u;
    double  err_v;
    double *val_k;
    double *err_k;
} aim_quad_patch2d;

static int aim_quad_patch2d_higher(const aim_quad_patch2d *a, const aim_quad_patch2d *b)
{
    return a->err > b->err;
}

static void aim_quad_p2d_sift_up(aim_quad_patch2d *heap, int32_t idx)
{
    while (idx > 0) {
        int32_t p = (idx - 1) / 2;
        if (!aim_quad_patch2d_higher(&heap[idx], &heap[p])) break;
        aim_quad_patch2d tmp = heap[idx];
        heap[idx] = heap[p];
        heap[p] = tmp;
        idx = p;
    }
}

static void aim_quad_p2d_sift_down(aim_quad_patch2d *heap, int32_t n, int32_t idx)
{
    for (;;) {
        int32_t l = 2 * idx + 1, r = l + 1, best = idx;
        if (l < n && aim_quad_patch2d_higher(&heap[l], &heap[best])) best = l;
        if (r < n && aim_quad_patch2d_higher(&heap[r], &heap[best])) best = r;
        if (best == idx) break;
        aim_quad_patch2d tmp = heap[idx];
        heap[idx] = heap[best];
        heap[best] = tmp;
        idx = best;
    }
}

static void aim_quad_eval_patch2d(
    int32_t n_comp,
    aim_quad_fn2d fn,
    void *user,
    double ua, double ub,
    double va, double vb,
    double *val_k,
    double *err_k,
    double *err_u_out,
    double *err_v_out,
    double *val_gu,
    double *val_gv,
    double *f_scr,
    int32_t *n_evals_io,
    int32_t *rc_io)
{
    const double umid = 0.5 * (ua + ub), uh = 0.5 * (ub - ua);
    const double vmid = 0.5 * (va + vb), vh = 0.5 * (vb - va);
    memset(val_k, 0, (size_t)n_comp * sizeof(double));
    memset(val_gu, 0, (size_t)n_comp * sizeof(double));
    memset(val_gv, 0, (size_t)n_comp * sizeof(double));

    for (int32_t iu = 0; iu < 15; ++iu) {
        double xu = 0.0, wuk = 0.0, wug = 0.0;
        aim_quad_g7k15_node(iu, &xu, &wuk, &wug);
        const double u = umid + uh * xu;
        for (int32_t iv = 0; iv < 15; ++iv) {
            double xv = 0.0, wvk = 0.0, wvg = 0.0;
            aim_quad_g7k15_node(iv, &xv, &wvk, &wvg);
            const double v = vmid + vh * xv;
            int32_t rc = fn(u, v, f_scr, user);
            if (n_evals_io) ++(*n_evals_io);
            if (rc != AIM_OK) {
                if (*rc_io == AIM_OK) *rc_io = rc;
                return;
            }
            const double wk2 = (uh * wuk) * (vh * wvk);
            const double wgu = (uh * wug) * (vh * wvk);
            const double wgv = (uh * wuk) * (vh * wvg);
            for (int32_t c = 0; c < n_comp; ++c) {
                const double fv = f_scr[c];
                if (!isfinite(fv)) {
                    if (*rc_io == AIM_OK) *rc_io = AIM_ERR_RANGE;
                    return;
                }
                val_k[c] += wk2 * fv;
                if (wgu != 0.0) val_gu[c] += wgu * fv;
                if (wgv != 0.0) val_gv[c] += wgv * fv;
            }
        }
    }

    double eu_max = 0.0, ev_max = 0.0;
    for (int32_t c = 0; c < n_comp; ++c) {
        double eu = fabs(val_k[c] - val_gu[c]);
        double ev = fabs(val_k[c] - val_gv[c]);
        err_k[c] = fmax(eu, ev);
        if (eu > eu_max) eu_max = eu;
        if (ev > ev_max) ev_max = ev;
    }
    *err_u_out = eu_max;
    *err_v_out = ev_max;
}

int32_t aim_quad_2d_vec(
    const aim_ctx *ctx,
    double ua, double ub,
    double va, double vb,
    int32_t n_comp,
    aim_quad_fn2d fn,
    void *user,
    const aim_quad_1d_opts *opts_opt,
    double *integral_out,
    aim_quad_1d_report *report_out)
{
    if (!fn || n_comp <= 0 || !integral_out ||
        !isfinite(ua) || !isfinite(ub) || !isfinite(va) || !isfinite(vb)) {
        return AIM_ERR_ARG;
    }
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (ua == ub || va == vb) {
        memset(integral_out, 0, (size_t)n_comp * sizeof(double));
        return AIM_OK;
    }
    double sign = 1.0;
    if (ub < ua) { double t = ua; ua = ub; ub = t; sign = -sign; }
    if (vb < va) { double t = va; va = vb; vb = t; sign = -sign; }

    double abs_tol = 0.0, rel_tol = 0.0;
    int32_t max_panels = 0, max_depth = 0, high_order = 0;
    aim_quad_resolve_1d_opts(ctx, opts_opt, &abs_tol, &rel_tol, &max_panels, &max_depth, &high_order);
    (void)high_order;
    if (max_panels < 4) max_panels = 4;

    aim_quad_patch2d *heap = (aim_quad_patch2d *)calloc((size_t)max_panels, sizeof(aim_quad_patch2d));
    double *slab = (double *)calloc((size_t)max_panels * (size_t)(2 * n_comp), sizeof(double));
    double *tot_val = (double *)calloc((size_t)n_comp, sizeof(double));
    double *tot_err = (double *)calloc((size_t)n_comp, sizeof(double));
    double *val_gu = (double *)malloc((size_t)n_comp * sizeof(double));
    double *val_gv = (double *)malloc((size_t)n_comp * sizeof(double));
    double *f_scr = (double *)malloc((size_t)n_comp * sizeof(double));
    double *sub_val = (double *)malloc((size_t)n_comp * sizeof(double));
    double *sub_err = (double *)malloc((size_t)n_comp * sizeof(double));
    if (!heap || !slab || !tot_val || !tot_err || !val_gu || !val_gv || !f_scr || !sub_val || !sub_err) {
        free(heap); free(slab); free(tot_val); free(tot_err);
        free(val_gu); free(val_gv); free(f_scr); free(sub_val); free(sub_err);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = AIM_OK, n_pan = 1, n_evals = 0, unconverged = 0;
    heap[0].ua = ua; heap[0].ub = ub; heap[0].va = va; heap[0].vb = vb;
    heap[0].depth = 0;
    heap[0].val_k = slab;
    heap[0].err_k = slab + n_comp;
    aim_quad_eval_patch2d(
        n_comp, fn, user, ua, ub, va, vb,
        heap[0].val_k, heap[0].err_k, &heap[0].err_u, &heap[0].err_v,
        val_gu, val_gv, f_scr, &n_evals, &rc);
    if (rc == AIM_OK) {
        double emax = 0.0;
        for (int32_t c = 0; c < n_comp; ++c) {
            tot_val[c] = heap[0].val_k[c];
            tot_err[c] = heap[0].err_k[c];
            if (heap[0].err_k[c] > emax) emax = heap[0].err_k[c];
        }
        heap[0].err = emax;
    }

    while (rc == AIM_OK && n_pan + 1 <= max_panels) {
        int all_ok = 1;
        for (int32_t c = 0; c < n_comp; ++c) {
            if (tot_err[c] > fmax(abs_tol, rel_tol * fabs(tot_val[c]))) { all_ok = 0; break; }
        }
        if (all_ok) break;
        aim_quad_patch2d top = heap[0];
        if (top.depth >= max_depth) { unconverged = 1; break; }

        double um = 0.5 * (top.ua + top.ub);
        double vm = 0.5 * (top.va + top.vb);
        int split_u = (um > top.ua && um < top.ub);
        int split_v = (vm > top.va && vm < top.vb);
        if (!split_u && !split_v) { unconverged = 1; break; }

        /* Anisotropic choice unless both directions carry comparable error */
        int do_both = 0;
        if (split_u && split_v) {
            if (top.err_u > 4.0 * top.err_v) split_v = 0;
            else if (top.err_v > 4.0 * top.err_u) split_u = 0;
            else if (n_pan + 3 <= max_panels) do_both = 1;
            else if (top.err_u >= top.err_v) split_v = 0;
            else split_u = 0;
        }
        int32_t needed_new = do_both ? 3 : 1;
        if (n_pan + needed_new > max_panels) { unconverged = 1; break; }

        for (int32_t c = 0; c < n_comp; ++c) {
            tot_val[c] -= top.val_k[c];
            tot_err[c] -= top.err_k[c];
        }

        const double boxes[4][4] = {
            {top.ua, do_both || split_u ? um : top.ub, top.va, do_both || split_v ? vm : top.vb},
            {do_both || split_u ? um : top.ua, top.ub, do_both ? vm : (split_v && !split_u ? vm : top.va), top.vb},
            {top.ua, um, vm, top.vb},
            {um, top.ub, top.va, vm}
        };
        const int32_t n_sub = do_both ? 4 : 2;
        double u_lo_arr[4], u_hi_arr[4], v_lo_arr[4], v_hi_arr[4];
        if (do_both) {
            u_lo_arr[0] = top.ua; u_hi_arr[0] = um; v_lo_arr[0] = top.va; v_hi_arr[0] = vm;
            u_lo_arr[1] = um; u_hi_arr[1] = top.ub; v_lo_arr[1] = top.va; v_hi_arr[1] = vm;
            u_lo_arr[2] = top.ua; u_hi_arr[2] = um; v_lo_arr[2] = vm; v_hi_arr[2] = top.vb;
            u_lo_arr[3] = um; u_hi_arr[3] = top.ub; v_lo_arr[3] = vm; v_hi_arr[3] = top.vb;
        } else if (split_u) {
            u_lo_arr[0] = top.ua; u_hi_arr[0] = um; v_lo_arr[0] = top.va; v_hi_arr[0] = top.vb;
            u_lo_arr[1] = um; u_hi_arr[1] = top.ub; v_lo_arr[1] = top.va; v_hi_arr[1] = top.vb;
        } else {
            u_lo_arr[0] = top.ua; u_hi_arr[0] = top.ub; v_lo_arr[0] = top.va; v_hi_arr[0] = vm;
            u_lo_arr[1] = top.ua; u_hi_arr[1] = top.ub; v_lo_arr[1] = vm; v_hi_arr[1] = top.vb;
        }
        (void)boxes;

        for (int32_t s = 0; s < n_sub && rc == AIM_OK; ++s) {
            double eu = 0.0, ev = 0.0;
            double *dst_val = (s == 0) ? top.val_k : sub_val;
            double *dst_err = (s == 0) ? top.err_k : sub_err;
            aim_quad_eval_patch2d(
                n_comp, fn, user, u_lo_arr[s], u_hi_arr[s], v_lo_arr[s], v_hi_arr[s],
                dst_val, dst_err, &eu, &ev, val_gu, val_gv, f_scr, &n_evals, &rc);
            if (rc != AIM_OK) break;
            double em = 0.0;
            for (int32_t c = 0; c < n_comp; ++c) {
                tot_val[c] += dst_val[c];
                tot_err[c] += dst_err[c];
                if (dst_err[c] > em) em = dst_err[c];
            }
            if (s == 0) {
                heap[0].ua = u_lo_arr[0]; heap[0].ub = u_hi_arr[0];
                heap[0].va = v_lo_arr[0]; heap[0].vb = v_hi_arr[0];
                heap[0].depth = top.depth + 1;
                heap[0].err = em; heap[0].err_u = eu; heap[0].err_v = ev;
                aim_quad_p2d_sift_down(heap, n_pan, 0);
            } else {
                aim_quad_patch2d *np = &heap[n_pan];
                np->ua = u_lo_arr[s]; np->ub = u_hi_arr[s];
                np->va = v_lo_arr[s]; np->vb = v_hi_arr[s];
                np->depth = top.depth + 1;
                np->err = em; np->err_u = eu; np->err_v = ev;
                np->val_k = slab + (size_t)n_pan * (size_t)(2 * n_comp);
                np->err_k = np->val_k + n_comp;
                memcpy(np->val_k, sub_val, (size_t)n_comp * sizeof(double));
                memcpy(np->err_k, sub_err, (size_t)n_comp * sizeof(double));
                aim_quad_p2d_sift_up(heap, n_pan);
                ++n_pan;
            }
        }
    }

    if (rc == AIM_OK) {
        double max_tot_err = 0.0;
        for (int32_t c = 0; c < n_comp; ++c) {
            if (tot_err[c] > fmax(abs_tol, rel_tol * fabs(tot_val[c]))) unconverged = 1;
            if (tot_err[c] > max_tot_err) max_tot_err = tot_err[c];
            integral_out[c] = sign * tot_val[c];
        }
        if (report_out) {
            report_out->err_est = max_tot_err;
            report_out->n_panels = n_pan;
            report_out->n_evals = n_evals;
            report_out->unconverged = unconverged;
        }
        if (unconverged) rc = AIM_ERR_CONVERGE;
    }

    free(heap); free(slab); free(tot_val); free(tot_err);
    free(val_gu); free(val_gv); free(f_scr); free(sub_val); free(sub_err);
    return rc;
}

/* -------------------------------------------------------------------------- *
 * 7. Spherical Lebedev Ladder + Irreducible Wedge S^2 Integrator             *
 * -------------------------------------------------------------------------- */

int32_t aim_quad_s2_next_level(int32_t current_n, int32_t max_n)
{
    int32_t cap = (max_n >= 14) ? max_n : 5810;
    const size_t n_lad = sizeof(aim_quad_leb_ladder) / sizeof(aim_quad_leb_ladder[0]);
    for (size_t i = 0; i < n_lad; ++i) {
        if (aim_quad_leb_ladder[i] > current_n && aim_quad_leb_ladder[i] <= cap) {
            return aim_quad_leb_ladder[i];
        }
    }
    return 0;
}

int32_t aim_quad_s2_rule(
    const aim_sym_site_wedge *wedge_opt,
    int32_t requested_n,
    int32_t positive_only,
    int32_t *n_pts_out,
    double **dir3_out,
    double **wts_out)
{
    if (!n_pts_out || !dir3_out || !wts_out) return AIM_ERR_ARG;
    *n_pts_out = 0;
    *dir3_out = NULL;
    *wts_out = NULL;

    double *full_d3 = NULL, *full_w = NULL;
    int32_t full_n = 0;
    int32_t rc = aim_lebedev_sphere(requested_n, positive_only, &full_d3, &full_w, &full_n);
    if (rc != AIM_OK) return rc;

    if (wedge_opt) {
        double *red_d3 = NULL, *red_w = NULL;
        int32_t red_n = 0;
        rc = aim_sym_reduce_sphere_rule(wedge_opt, full_n, full_d3, full_w, &red_n, &red_d3, &red_w);
        free(full_d3);
        free(full_w);
        if (rc != AIM_OK) return rc;
        *n_pts_out = red_n;
        *dir3_out = red_d3;
        *wts_out = red_w;
        return AIM_OK;
    }
    *n_pts_out = full_n;
    *dir3_out = full_d3;
    *wts_out = full_w;
    return AIM_OK;
}

int32_t aim_quad_s2_rule_for_degree(
    int32_t min_degree,
    int32_t shifted,
    int32_t *n_pts_out,
    double **dir3_out,
    double **wts_out)
{
    if (!n_pts_out || !dir3_out || !wts_out || min_degree < 0) return AIM_ERR_ARG;
    int32_t leb_n = aim_lebedev_select_for_degree(min_degree, 1);
    int32_t n_pts = 0;
    double *d3 = NULL, *wt = NULL;
    int32_t rc = aim_quad_s2_rule(NULL, leb_n, 1, &n_pts, &d3, &wt);
    if (rc != AIM_OK) return rc;
    if (shifted) {
        /* Deterministic proper SO(3) rotation moving off octahedral axes/nodes */
        const double R[9] = {
             0.7938239471109242, -0.5764428629980915,  0.1937967836513328,
             0.6061194059580420,  0.7139729699935728, -0.3505165810200308,
             0.0431618749413209,  0.3958906127082395,  0.9172827673464899
        };
        for (int32_t i = 0; i < n_pts; ++i) {
            const double x = d3[3 * i + 0], y = d3[3 * i + 1], z = d3[3 * i + 2];
            d3[3 * i + 0] = R[0] * x + R[1] * y + R[2] * z;
            d3[3 * i + 1] = R[3] * x + R[4] * y + R[5] * z;
            d3[3 * i + 2] = R[6] * x + R[7] * y + R[8] * z;
        }
    }
    *n_pts_out = n_pts;
    *dir3_out = d3;
    *wts_out = wt;
    return AIM_OK;
}

/* -------------------------------------------------------------------------- *
 * 8. Shared Adaptive Multi-Center Becke/Treutler + Lebedev Grid Builder      *
 * -------------------------------------------------------------------------- */

static double aim_quad_becke_weight(
    int32_t nat, const double *at_xyz, int32_t target, const double r[3])
{
    if (nat <= 1) return 1.0;
    double dist_st[256], p_st[256];
    double *dp = (nat <= 256) ? dist_st : (double *)malloc((size_t)nat * sizeof(double));
    double *p = (nat <= 256) ? p_st : (double *)malloc((size_t)nat * sizeof(double));
    if (!dp || !p) {
        if (dp != dist_st) free(dp);
        if (p != p_st) free(p);
        return NAN;
    }
    for (int32_t a = 0; a < nat; ++a) {
        const double dx = r[0] - at_xyz[3 * a + 0];
        const double dy = r[1] - at_xyz[3 * a + 1];
        const double dz = r[2] - at_xyz[3 * a + 2];
        dp[a] = sqrt(dx * dx + dy * dy + dz * dz);
        p[a] = 1.0;
    }
    for (int32_t a = 0; a < nat; ++a) {
        for (int32_t b = a + 1; b < nat; ++b) {
            const double rx = at_xyz[3 * b + 0] - at_xyz[3 * a + 0];
            const double ry = at_xyz[3 * b + 1] - at_xyz[3 * a + 1];
            const double rz = at_xyz[3 * b + 2] - at_xyz[3 * a + 2];
            const double rab = sqrt(rx * rx + ry * ry + rz * rz);
            double mu = (rab > 1e-12) ? ((dp[a] - dp[b]) / rab) : 0.0;
            if (mu > 1.0) mu = 1.0;
            if (mu < -1.0) mu = -1.0;
            for (int k = 0; k < 3; ++k) mu = 0.5 * mu * (3.0 - mu * mu);
            const double s_ab = 0.5 * (1.0 - mu);
            p[a] *= s_ab;
            p[b] *= (1.0 - s_ab);
        }
    }
    double denom = 0.0;
    for (int32_t a = 0; a < nat; ++a) denom += p[a];
    const double ans = (denom > 1e-300) ? (p[target] / denom) : (target == 0 ? 1.0 : 0.0);
    if (dp != dist_st) free(dp);
    if (p != p_st) free(p);
    return ans;
}

typedef struct aim_quad_mc_rad_probe_ctx {
    const aim_basin_field *bf;
    int32_t                n_centers;
    const double          *centers_xyz;
    int32_t                n_reps;
    const int32_t         *rep_sites;
    const int32_t         *rep_mult;
} aim_quad_mc_rad_probe_ctx;

static int32_t aim_quad_mc_rad_probe_fn(double r, double *f_out, void *user)
{
    static const double dirs[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    const aim_quad_mc_rad_probe_ctx *mc = (const aim_quad_mc_rad_probe_ctx *)user;
    double scr_st[256];
    const aim_int n_scr = (mc->bf->n_scratch > 0) ? mc->bf->n_scratch : 64;
    double *scr = (n_scr <= 256) ? scr_st : (double *)malloc((size_t)n_scr * sizeof(double));
    if (!scr) return AIM_ERR_NOMEM;

    double s_rho = 0.0;
    const int32_t n_eval_reps = (mc->n_reps < 16) ? mc->n_reps : 16;
    for (int32_t ir = 0; ir < n_eval_reps; ++ir) {
        const int32_t a = mc->rep_sites[ir];
        const double mult = (double)mc->rep_mult[ir];
        const double *ca = mc->centers_xyz + 3 * a;
        double sum_d = 0.0;
        for (int d = 0; d < 3; ++d) {
            const double pt[3] = {
                ca[0] + r * dirs[d][0],
                ca[1] + r * dirs[d][1],
                ca[2] + r * dirs[d][2]
            };
            double rho = mc->bf->density(mc->bf->user, pt, scr);
            if (isfinite(rho) && rho > 0.0) sum_d += rho;
        }
        s_rho += mult * (sum_d / 3.0);
    }
    if (scr != scr_st) free(scr);

    f_out[0] = s_rho;
    f_out[1] = r * s_rho;
    f_out[2] = r * r * s_rho;
    return AIM_OK;
}

typedef struct aim_quad_mc_leb_job {
    const aim_basin_field *bf;
    int32_t                n_centers;
    const double          *centers_xyz;
    double                 com[3];
    int32_t                n_reps;
    const int32_t         *rep_sites;
    const int32_t         *rep_mult;
    int32_t                n_r;
    const double          *rad_r;
    const double          *rad_w;
    int32_t                n_ang;
    const double          *ang_d3;
    const double          *ang_w;
    double                *row_acc;   /* [n_reps * n_r * 11] */
    unsigned char         *row_fail;
} aim_quad_mc_leb_job;

static void aim_quad_mc_leb_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const aim_quad_mc_leb_job *jb = (const aim_quad_mc_leb_job *)arg;
    const aim_int n_scr = (jb->bf->n_scratch > 0) ? jb->bf->n_scratch : 64;
    double scr_st[256];
    double *scr = (n_scr <= 256) ? scr_st : (double *)malloc((size_t)n_scr * sizeof(double));
    if (!scr) {
        for (aim_int row = begin; row < end; ++row) jb->row_fail[row] = 1;
        return;
    }

    const int32_t nr = jb->n_r;
    const int32_t na = jb->n_ang;
    for (aim_int row = begin; row < end; ++row) {
        const int32_t ir_rep = (int32_t)(row / nr);
        const int32_t ir = (int32_t)(row % nr);
        const int32_t a = jb->rep_sites[ir_rep];
        const double mult = (double)jb->rep_mult[ir_rep];
        const double *ca = jb->centers_xyz + 3 * a;
        const double r = jb->rad_r[ir];
        const double wr_shell = mult * jb->rad_w[ir];
        double *acc = jb->row_acc + (size_t)row * 11u;
        memset(acc, 0, 11u * sizeof(double));

        for (int32_t ia = 0; ia < na; ++ia) {
            const double *d3 = jb->ang_d3 + 3u * (size_t)ia;
            const double lx = r * d3[0], ly = r * d3[1], lz = r * d3[2];
            const double pt[3] = {ca[0] + lx, ca[1] + ly, ca[2] + lz};
            const double w_bk = aim_quad_becke_weight(jb->n_centers, jb->centers_xyz, a, pt);
            if (!isfinite(w_bk)) { jb->row_fail[row] = 1; break; }
            if (w_bk <= 0.0) continue;
            const double rho = jb->bf->density(jb->bf->user, pt, scr);
            if (!isfinite(rho)) { jb->row_fail[row] = 1; break; }
            if (rho == 0.0) continue;
            const double wr = wr_shell * jb->ang_w[ia] * w_bk * rho;
            const double dx = pt[0] - jb->com[0];
            const double dy = pt[1] - jb->com[1];
            const double dz = pt[2] - jb->com[2];
            acc[0] += wr;
            acc[1] += wr * dx * dx;
            acc[2] += wr * dy * dy;
            acc[3] += wr * dz * dz;
            acc[4] += wr * dx * dy;
            acc[5] += wr * dy * dz;
            acc[6] += wr * dx * dz;
            const double wb_ov = wr * (1.0 - w_bk);
            acc[7]  += wb_ov;
            acc[8]  += wb_ov * cos(2.0 * lx);
            acc[9]  += wb_ov * sin(2.0 * ly);
            acc[10] += wb_ov * cos(2.0 * lz);
        }
    }
    if (scr != scr_st) free(scr);
}

int32_t aim_quad_build_multicenter_grid_tol(
    aim_ctx *ctx,
    double tol,
    int32_t map_kind,
    double R_mk,
    double cutoff_r,
    const aim_basin_field *bf,
    int32_t n_centers,
    const double *centers_xyz,
    const aim_sym_orbits *sym_orb_opt,
    int32_t min_lebedev,
    int32_t *n_r_pts_out,
    double **rad_r_out,
    double **rad_w_out,
    int32_t *n_ang_out,
    double **ang_d3_out,
    double **ang_w_out)
{
    if (!n_r_pts_out || !rad_r_out || !rad_w_out || !n_ang_out || !ang_d3_out || !ang_w_out ||
        n_centers < 1 || !centers_xyz || !(R_mk > 0.0)) {
        return AIM_ERR_ARG;
    }
    *n_r_pts_out = 0; *rad_r_out = NULL; *rad_w_out = NULL;
    *n_ang_out = 0; *ang_d3_out = NULL; *ang_w_out = NULL;

    int32_t *rep_sites = (int32_t *)malloc((size_t)n_centers * sizeof(int32_t));
    int32_t *rep_mult = (int32_t *)malloc((size_t)n_centers * sizeof(int32_t));
    if (!rep_sites || !rep_mult) {
        free(rep_sites); free(rep_mult);
        return AIM_ERR_NOMEM;
    }
    int32_t n_reps = 0;
    if (sym_orb_opt && sym_orb_opt->n_orbits > 0 && sym_orb_opt->rep_sites &&
        sym_orb_opt->orbit_mult && sym_orb_opt->n_sites == n_centers) {
        n_reps = sym_orb_opt->n_orbits;
        for (int32_t i = 0; i < n_reps; ++i) {
            rep_sites[i] = sym_orb_opt->rep_sites[i];
            rep_mult[i] = sym_orb_opt->orbit_mult[i];
        }
    } else {
        n_reps = n_centers;
        for (int32_t i = 0; i < n_reps; ++i) {
            rep_sites[i] = i;
            rep_mult[i] = 1;
        }
    }

    const double quad_tol = (isfinite(tol) && tol > 0.0) ? fmin(fmax(tol, 1e-13), 1e-2) : aim_quad_ctx_tol(ctx);
    const int32_t max_rad_panels = aim_quad_ctx_max_radial_panels(ctx);
    const double use_cutoff = (cutoff_r > 0.0) ? cutoff_r : 80.0;
    aim_quad_mc_rad_probe_ctx rprobe = {bf, n_centers, centers_xyz, n_reps, rep_sites, rep_mult};
    aim_quad_1d_opts ropts = {
        fmax(0.1 * quad_tol, 1e-10),
        fmax(quad_tol, 1e-8),
        max_rad_panels,
        14, 0, 0, NULL
    };

    int32_t n_r = 0;
    double *rad_r = NULL, *rad_w = NULL;
    int32_t rc = aim_quad_build_becke_rad_rule(
        ctx, map_kind, R_mk, use_cutoff,
        (bf && bf->density) ? 3 : 0,
        (bf && bf->density) ? aim_quad_mc_rad_probe_fn : NULL,
        (bf && bf->density) ? &rprobe : NULL,
        &ropts, &n_r, &rad_r, &rad_w, NULL);
    if (rc != AIM_OK || n_r < 1) {
        free(rad_r); free(rad_w);
        free(rep_sites); free(rep_mult);
        return (rc != AIM_OK) ? rc : AIM_ERR_RANGE;
    }

    int32_t max_leb = aim_lebedev_select_count(aim_quad_ctx_max_lebedev(ctx), 1);
    int32_t leb_n = (quad_tol >= 1e-3)
        ? 14
        : aim_lebedev_select_count((min_lebedev >= 50) ? min_lebedev : 50, 1);
    if (leb_n > max_leb) leb_n = max_leb;

    if (!bf || !bf->density) {
        double *ang_d3 = NULL, *ang_w = NULL;
        int32_t n_ang = 0;
        rc = aim_quad_s2_rule(NULL, leb_n, 1, &n_ang, &ang_d3, &ang_w);
        free(rep_sites); free(rep_mult);
        if (rc != AIM_OK) { free(rad_r); free(rad_w); free(ang_d3); free(ang_w); return rc; }
        *n_r_pts_out = n_r; *rad_r_out = rad_r; *rad_w_out = rad_w;
        *n_ang_out = n_ang; *ang_d3_out = ang_d3; *ang_w_out = ang_w;
        return AIM_OK;
    }

    double com[3] = {0.0, 0.0, 0.0};
    for (int32_t a = 0; a < n_centers; ++a) {
        com[0] += centers_xyz[3 * a + 0];
        com[1] += centers_xyz[3 * a + 1];
        com[2] += centers_xyz[3 * a + 2];
    }
    com[0] /= (double)n_centers;
    com[1] /= (double)n_centers;
    com[2] /= (double)n_centers;

    const aim_int n_rows = (aim_int)n_reps * (aim_int)n_r;
    double *row_acc = (double *)calloc((size_t)n_rows * 11u, sizeof(double));
    unsigned char *row_fail = (unsigned char *)calloc((size_t)n_rows, 1u);
    if (!row_acc || !row_fail) {
        free(row_acc); free(row_fail);
        free(rad_r); free(rad_w); free(rep_sites); free(rep_mult);
        return AIM_ERR_NOMEM;
    }

    double prev[11] = {0.0}, curr[11] = {0.0};
    int have_prev = 0;
    const double tol_ang = (quad_tol >= 1e-3) ? quad_tol : fmax(0.5 * quad_tol, 1e-9);
    double *best_d3 = NULL, *best_w = NULL;
    int32_t best_n_ang = 0;

    for (;;) {
        double *cand_d3 = NULL, *cand_w = NULL;
        int32_t cand_n_ang = 0;
        rc = aim_quad_s2_rule(NULL, leb_n, 1, &cand_n_ang, &cand_d3, &cand_w);
        if (rc != AIM_OK) { free(cand_d3); free(cand_w); break; }

        memset(row_fail, 0, (size_t)n_rows);
        aim_quad_mc_leb_job jb = {
            bf, n_centers, centers_xyz, {com[0], com[1], com[2]},
            n_reps, rep_sites, rep_mult, n_r, rad_r, rad_w,
            cand_n_ang, cand_d3, cand_w, row_acc, row_fail
        };
        aim_parallel_for(ctx, n_rows, aim_quad_mc_leb_worker, &jb);
        for (aim_int row = 0; row < n_rows; ++row) {
            if (row_fail[row]) { rc = AIM_ERR_NOMEM; break; }
        }
        if (rc != AIM_OK) { free(cand_d3); free(cand_w); break; }

        memset(curr, 0, sizeof(curr));
        for (aim_int row = 0; row < n_rows; ++row) {
            const double *a = row_acc + (size_t)row * 11u;
            for (int c = 0; c < 11; ++c) curr[c] += a[c];
        }

        free(best_d3); free(best_w);
        best_d3 = cand_d3;
        best_w = cand_w;
        best_n_ang = cand_n_ang;

        int converged = 0;
        if (have_prev) {
            double max_rel = 0.0;
            const double trace = fmax(1.0, fabs(curr[1]) + fabs(curr[2]) + fabs(curr[3]));
            const double ov_scale = fmax(1e-2, fabs(curr[7]) + 0.1 * fabs(curr[0]));
            for (int c = 0; c < 11; ++c) {
                const double scale_c = (c == 0) ? fmax(1.0, fabs(curr[0]))
                    : (c <= 6 ? trace : ov_scale);
                const double re = fabs(curr[c] - prev[c]) / scale_c;
                if (re > max_rel) max_rel = re;
            }
            if (max_rel <= tol_ang) converged = 1;
        }
        if (converged) break;

        memcpy(prev, curr, sizeof(prev));
        have_prev = 1;
        const int32_t next_n = aim_quad_s2_next_level(leb_n, max_leb);
        if (next_n <= leb_n) break;
        leb_n = next_n;
    }

    free(row_acc); free(row_fail);
    free(rep_sites); free(rep_mult);
    if (rc != AIM_OK) {
        free(best_d3); free(best_w);
        free(rad_r); free(rad_w);
        return rc;
    }

    *n_r_pts_out = n_r;
    *rad_r_out = rad_r;
    *rad_w_out = rad_w;
    *n_ang_out = best_n_ang;
    *ang_d3_out = best_d3;
    *ang_w_out = best_w;
    return AIM_OK;
}

int32_t aim_quad_build_multicenter_grid(
    aim_ctx *ctx,
    int32_t map_kind,
    double R_mk,
    double cutoff_r,
    const aim_basin_field *bf,
    int32_t n_centers,
    const double *centers_xyz,
    const aim_sym_orbits *sym_orb_opt,
    int32_t min_lebedev,
    int32_t *n_r_pts_out,
    double **rad_r_out,
    double **rad_w_out,
    int32_t *n_ang_out,
    double **ang_d3_out,
    double **ang_w_out)
{
    return aim_quad_build_multicenter_grid_tol(ctx, 0.0, map_kind, R_mk, cutoff_r, bf, n_centers, centers_xyz,
                                               sym_orb_opt, min_lebedev, n_r_pts_out, rad_r_out, rad_w_out,
                                               n_ang_out, ang_d3_out, ang_w_out);
}
