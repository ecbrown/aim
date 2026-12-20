/*
 * aim_approx_density_persistence.c — Persistence Superbasins & Multipole Pair Operator
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

/* ------------------------------------------------------------------------------------------------------------ *
 * Persistence superbasins & multipole-multipole pair operator <Omega_A | Op | Omega_B>                              *
 * ------------------------------------------------------------------------------------------------------------ */

typedef struct aim_pers_ode_ctx {
    const aim_density_source *src;
    double                   *scratch;
} aim_pers_ode_ctx;

static int32_t aim_pers_ode_jet(
    void *user, const double xyz[3], int32_t order,
    double *val_out, double grad_out[3], double hess_out[9])
{
    const aim_pers_ode_ctx *ctx = (const aim_pers_ode_ctx *)user;
    const int32_t rc = ctx->src->eval(ctx->src->user, xyz, order, ctx->scratch, val_out, grad_out, hess_out);
    if (rc != AIM_OK) return rc < 0 ? rc : AIM_ERR_CONVERGE;
    return isfinite(*val_out) ? AIM_OK : AIM_ERR_CONVERGE;
}

static int32_t aim_pers_ascend_to_peak(
    const aim_density_source *src, double *scratch,
    const double x0[3], const double dir[3], double d0,
    int32_t nmax, const double *pk_xyz, const double *stop_rad)
{
    double x[3] = {x0[0] + d0 * dir[0], x0[1] + d0 * dir[1], x0[2] + d0 * dir[2]};
    aim_pers_ode_ctx octx = {src, scratch};
    const aim_ode3_problem prob = {aim_pers_ode_jet, NULL, &octx, +1, 1e-13};
    double rho = 0.0, g[3] = {0.0, 0.0, 0.0}, u[3] = {0.0, 0.0, 0.0}, gn = 0.0;
    double h = 0.04;
    int32_t rej = 0, rleft = 0, started = 0;

    for (int step = 0; step < 20000; ++step) {
        double dmin = 1e300;
        for (int32_t j = 0; j < nmax; ++j) {
            double dx = pk_xyz[3 * j + 0] - x[0];
            double dy = pk_xyz[3 * j + 1] - x[1];
            double dz = pk_xyz[3 * j + 2] - x[2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d <= stop_rad[j]) return j;
            if (d < dmin) dmin = d;
        }
        if (!started) {
            if (aim_ode3_eval_unit(&prob, x, u, &rho, g, &gn, NULL) != AIM_OK) return -1;
            started = 1;
        }
        const double h_max = (dmin >= 0.08) ? fmin(0.15, 0.12 * dmin) : fmax(1e-4, 0.25 * dmin);
        const aim_ode3_ctrl ctrl = {
            5e-5, 0.0, 0.0, 1e-6, fmax(1e-6, h_max),
            0.0, 1e-12, 3.0, 3, 2, 0, 1, 0
        };
        if (aim_ode3_advance(
                &prob, &ctrl, x, x, &rho, g, &gn, u, &h, &rej, &rleft, NULL, NULL, NULL, NULL) != AIM_OK) {
            return -1;
        }
    }
    return -1;
}

typedef struct aim_pers_job {
    const aim_density_source *src;
    const aim_cp             *cps;
    const int32_t              *bcp_cp;
    const double               *pk_xyz;
    int32_t                     nmax;
    size_t                      n_scr;
    double                     *scratch;
    int32_t                    *ends;
    int32_t                    *bcp_ok;
} aim_pers_job;

static void aim_pers_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    const aim_pers_job *jb = (const aim_pers_job *)arg;
    double *scr = jb->scratch + (size_t)tid * jb->n_scr;
    double stop_rad_buf[1024];
    double *stop_rad = (jb->nmax <= 1024) ? stop_rad_buf : (double *)malloc((size_t)jb->nmax * sizeof(double));
    if (!stop_rad) return;
    for (aim_int b = begin; b < end; ++b) {
        const aim_cp *bc = &jb->cps[jb->bcp_cp[b]];
        double rho_b = 0.0, g_b[3] = {0.0, 0.0, 0.0}, H_b[9] = {0.0}, e[3], V[9];
        if (jb->src->eval(jb->src->user, bc->xyz, 2, scr, &rho_b, g_b, H_b) != AIM_OK) {
            jb->ends[2 * b] = jb->ends[2 * b + 1] = -1;
            jb->bcp_ok[b] = 0;
            continue;
        }
        aim_jacobi_sym(3, H_b, e, V);
        const double v[3] = {V[2], V[5], V[8]};
        double dmin = 1e300;
        for (int32_t j = 0; j < jb->nmax; ++j) {
            double dx = jb->pk_xyz[3 * j + 0] - bc->xyz[0];
            double dy = jb->pk_xyz[3 * j + 1] - bc->xyz[1];
            double dz = jb->pk_xyz[3 * j + 2] - bc->xyz[2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            stop_rad[j] = fmax(2e-3, 0.02 * d);
            if (d < dmin) dmin = d;
        }
        double d0 = fmin(2e-3, 0.1 * dmin);
        jb->bcp_ok[b] = 1;
        for (int s = 0; s < 2; ++s) {
            const double dir[3] = {(s ? -1.0 : 1.0) * v[0], (s ? -1.0 : 1.0) * v[1], (s ? -1.0 : 1.0) * v[2]};
            jb->ends[2 * b + s] = aim_pers_ascend_to_peak(jb->src, scr, bc->xyz, dir, d0, jb->nmax, jb->pk_xyz, stop_rad);
        }
    }
    if (stop_rad != stop_rad_buf) free(stop_rad);
}

int32_t aim_persistence_superbasins(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_multipole_approx_density *approx_density,
    const aim_multipole_approx_density_options *approx_options,
    const aim_cp_search_options *cp_options,
    int32_t n_cps,
    const aim_cp *cps,
    double persistence_tol,
    double atom_capture_bohr,
    int32_t max_peaks,
    aim_persistence_peak *peaks_out,
    aim_persistence_report *report_out)
{
    if (!report_out || max_peaks < 0 || (max_peaks > 0 && !peaks_out) ||
        !isfinite(persistence_tol) || persistence_tol < 0.0 ||
        !isfinite(atom_capture_bohr) || (n_cps < 0) || (n_cps > 0 && !cps) ||
        (!approx_density && aim_mad_check_source(source) != AIM_OK)) {
        return AIM_ERR_ARG;
    }
    memset(report_out, 0, sizeof(*report_out));
    if (persistence_tol == 0.0 && ctx && aim_ctx_param_is_set_key(ctx, "cp.persistence_tol")) {
        persistence_tol = aim_ctx_param_f64_or(ctx, "cp.persistence_tol", 0.0);
    }
    if (atom_capture_bohr <= 0.0 && ctx && aim_ctx_param_is_set_key(ctx, "cp.atom_capture_bohr")) {
        atom_capture_bohr = aim_ctx_param_f64_or(ctx, "cp.atom_capture_bohr", 0.3);
    }
    report_out->persistence_tol = persistence_tol;
    report_out->atom_capture_bohr = atom_capture_bohr;

    int32_t rc = AIM_OK;
    aim_multipole_approx_density *own_c = NULL;
    const aim_multipole_approx_density *use_c = approx_density;
    if (!use_c && !source) return AIM_ERR_ARG;
    if (!use_c && ( !cps || n_cps == 0 )) {
        aim_multipole_approx_density_options def_co = {2, 0, 0.0, 0.0, 0.0};
        own_c = aim_multipole_approx_density_build_source(ctx, source, approx_options ? approx_options : &def_co, &rc);
        if (!own_c) return rc;
        use_c = own_c;
    }

    aim_density_source csrc;
    memset(&csrc, 0, sizeof(csrc));
    if (use_c) aim_multipole_approx_density_as_source(use_c, &csrc);
    const aim_density_source *trace_src = source ? source : &csrc;

    aim_cp *own_cps = NULL;
    const aim_cp *use_cps = cps;
    int32_t use_n_cps = n_cps;
    if (!use_cps || use_n_cps == 0) {
        int32_t cap_cp = trace_src->n_centers * 16 + 128;
        own_cps = (aim_cp *)malloc((size_t)cap_cp * sizeof(aim_cp));
        if (!own_cps) { if (own_c) aim_multipole_approx_density_destroy(own_c); return AIM_ERR_NOMEM; }
        aim_cp_search_report crep;
        memset(&crep, 0, sizeof(crep));
        if (source && use_c) {
            rc = aim_multipole_approx_density_search_guide(ctx, source, &csrc, cp_options, cap_cp, own_cps, &crep);
            if (rc == AIM_ERR_UNSUPPORTED) {
                rc = aim_search_critical_points_source(ctx, source, cp_options, cap_cp, own_cps, &crep);
            }
        } else {
            rc = aim_search_critical_points_source(ctx, trace_src, cp_options, cap_cp, own_cps, &crep);
        }
        if (rc != AIM_OK && rc != AIM_ERR_CONVERGE && rc != AIM_ERR_RANGE) {
            free(own_cps);
            if (own_c) aim_multipole_approx_density_destroy(own_c);
            return rc;
        }
        use_cps = own_cps;
        use_n_cps = crep.n_written;
    }

    int32_t nmax = 0, nbcp = 0;
    for (int32_t k = 0; k < use_n_cps; ++k) {
        if (use_cps[k].type == AIM_CP_ATTRACTOR) ++nmax;
        else if (use_cps[k].type == AIM_CP_BOND) ++nbcp;
    }
    report_out->n_peaks = nmax;
    if (nmax == 0) {
        free(own_cps); if (own_c) aim_multipole_approx_density_destroy(own_c);
        return AIM_OK;
    }

    int32_t *pk_cp = (int32_t *)malloc((size_t)nmax * sizeof(int32_t));
    int32_t *bcp_cp = (int32_t *)malloc((size_t)(nbcp > 0 ? nbcp : 1) * sizeof(int32_t));
    int32_t *pk_parent = (int32_t *)malloc((size_t)nmax * sizeof(int32_t));
    int32_t *pk_saddle = (int32_t *)malloc((size_t)nmax * sizeof(int32_t));
    int32_t *uf = (int32_t *)malloc((size_t)nmax * sizeof(int32_t));
    int32_t *order = (int32_t *)malloc((size_t)(nbcp > 0 ? nbcp : 1) * sizeof(int32_t));
    double *pk_pers = (double *)malloc((size_t)nmax * sizeof(double));
    double *pk_xyz = (double *)malloc((size_t)(3 * nmax) * sizeof(double));
    double *stop_rad = (double *)malloc((size_t)nmax * sizeof(double));
    double *bval = (double *)malloc((size_t)(nbcp > 0 ? nbcp : 1) * sizeof(double));
    int32_t *ends = (int32_t *)malloc((size_t)(2 * (nbcp > 0 ? nbcp : 1)) * sizeof(int32_t));
    double *scratch = (double *)malloc((size_t)(trace_src->n_scratch > 0 ? trace_src->n_scratch : 1) * sizeof(double));
    if (!pk_cp || !bcp_cp || !pk_parent || !pk_saddle || !uf || !order ||
        !pk_pers || !pk_xyz || !stop_rad || !bval || !ends || !scratch) {
        free(pk_cp); free(bcp_cp); free(pk_parent); free(pk_saddle); free(uf); free(order);
        free(pk_pers); free(pk_xyz); free(stop_rad); free(bval); free(ends); free(scratch);
        free(own_cps); if (own_c) aim_multipole_approx_density_destroy(own_c);
        return AIM_ERR_NOMEM;
    }

    int32_t ip = 0, ib = 0;
    for (int32_t k = 0; k < use_n_cps; ++k) {
        if (use_cps[k].type == AIM_CP_ATTRACTOR) {
            pk_cp[ip] = k;
            memcpy(&pk_xyz[3 * ip], use_cps[k].xyz, 3 * sizeof(double));
            pk_parent[ip] = -1;
            pk_saddle[ip] = -1;
            pk_pers[ip] = use_cps[k].rho;
            uf[ip] = ip;
            ++ip;
        } else if (use_cps[k].type == AIM_CP_BOND) {
            bcp_cp[ib] = k;
            order[ib] = ib;
            bval[ib] = use_cps[k].rho;
            ++ib;
        }
    }

    int consistent = 1;
    if (nbcp > 0) {
        const int32_t n_thr = (ctx && aim_ctx_num_threads(ctx) > 1) ? aim_ctx_num_threads(ctx) : 1;
        const size_t n_scr = (size_t)(trace_src->n_scratch > 0 ? trace_src->n_scratch : 1);
        double *par_scr = (double *)malloc((size_t)n_thr * n_scr * sizeof(double));
        int32_t *bcp_ok = (int32_t *)calloc((size_t)nbcp, sizeof(int32_t));
        if (!par_scr || !bcp_ok) {
            free(par_scr); free(bcp_ok);
            free(pk_cp); free(bcp_cp); free(pk_parent); free(pk_saddle); free(uf); free(order);
            free(pk_pers); free(pk_xyz); free(stop_rad); free(bval); free(ends); free(scratch);
            free(own_cps); if (own_c) aim_multipole_approx_density_destroy(own_c);
            return AIM_ERR_NOMEM;
        }
        aim_pers_job pjb = {trace_src, use_cps, bcp_cp, pk_xyz, nmax, n_scr, par_scr, ends, bcp_ok};
        aim_parallel_for(ctx, (aim_int)nbcp, aim_pers_worker, &pjb);
        for (int32_t b = 0; b < nbcp; ++b) {
            if (!bcp_ok[b]) consistent = 0;
        }
        free(bcp_ok);
        free(par_scr);
    }

    aim_mad_sort_idx(order, nbcp, bval, 1);
    int32_t loop_bonds = 0;
    for (int32_t q = 0; q < nbcp; ++q) {
        const int32_t b = order[q];
        const int32_t a1 = ends[2 * b], a2 = ends[2 * b + 1];
        if (a1 < 0 || a2 < 0) { consistent = 0; continue; }
        const int32_t r1 = aim_mad_uf_find(uf, a1), r2 = aim_mad_uf_find(uf, a2);
        if (r1 == r2) { ++loop_bonds; continue; }
        const int32_t el = (use_cps[pk_cp[r1]].rho >= use_cps[pk_cp[r2]].rho) ? r1 : r2;
        const int32_t yo = (el == r1) ? r2 : r1;
        uf[yo] = el;
        pk_parent[yo] = el;
        pk_saddle[yo] = bcp_cp[b];
        pk_pers[yo] = use_cps[pk_cp[yo]].rho - use_cps[bcp_cp[b]].rho;
    }
    int32_t roots = 0;
    for (int32_t j = 0; j < nmax; ++j) roots += (aim_mad_uf_find(uf, j) == j);
    if (roots != 1) consistent = 0;

    report_out->n_loop_bonds = loop_bonds;
    report_out->n_loop_rings = 0;
    report_out->graph_consistent = consistent;

    int32_t *nearest = (int32_t *)malloc((size_t)nmax * sizeof(int32_t));
    int32_t *keep = (int32_t *)calloc((size_t)nmax, sizeof(int32_t));
    double *ndist = (double *)malloc((size_t)nmax * sizeof(double));
    if (!nearest || !keep || !ndist) {
        free(nearest); free(keep); free(ndist);
        free(pk_cp); free(bcp_cp); free(pk_parent); free(pk_saddle); free(uf); free(order);
        free(pk_pers); free(pk_xyz); free(stop_rad); free(bval); free(ends); free(scratch);
        free(own_cps); if (own_c) aim_multipole_approx_density_destroy(own_c);
        return AIM_ERR_NOMEM;
    }
    const int32_t na = trace_src->n_centers;
    const double *axyz = trace_src->center_xyz;
    for (int32_t j = 0; j < nmax; ++j) {
        const double *px = use_cps[pk_cp[j]].xyz;
        double best = 1e300;
        int32_t ba = -1;
        for (int32_t a = 0; a < na; ++a) {
            double dx = px[0] - axyz[3 * a + 0], dy = px[1] - axyz[3 * a + 1], dz = px[2] - axyz[3 * a + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < best) { best = d; ba = a; }
        }
        nearest[j] = ba;
        ndist[j] = best;
    }
    if (atom_capture_bohr > 0.0) {
        for (int32_t a = 0; a < na; ++a) {
            int32_t best_j = -1;
            double best_rho = -1.0;
            for (int32_t j = 0; j < nmax; ++j) {
                if (nearest[j] == a && ndist[j] <= atom_capture_bohr && use_cps[pk_cp[j]].rho > best_rho) {
                    best_rho = use_cps[pk_cp[j]].rho;
                    best_j = j;
                }
            }
            if (best_j >= 0) keep[best_j] = 1;
        }
    }
    for (int32_t j = 0; j < nmax; ++j) {
        if (pk_parent[j] < 0 || pk_pers[j] >= persistence_tol) keep[j] = 1;
    }
    int32_t n_sbmax = 0, n_fold = 0;
    for (int32_t j = 0; j < nmax; ++j) {
        int32_t m = j;
        for (int32_t step = 0; step < nmax && !keep[m] && pk_parent[m] >= 0; ++step) m = pk_parent[m];
        if (keep[j]) ++n_sbmax; else ++n_fold;
        if (j < max_peaks && peaks_out) {
            peaks_out[j].cp_index = pk_cp[j];
            peaks_out[j].parent_peak = pk_parent[j];
            peaks_out[j].saddle_cp_index = pk_saddle[j];
            peaks_out[j].superbasin_maximum_peak = m;
            peaks_out[j].nearest_atom = (ndist[j] <= (atom_capture_bohr > 0.0 ? atom_capture_bohr : 0.5)) ? nearest[j] : -1;
            peaks_out[j].is_superbasin_maximum = keep[j];
            memcpy(peaks_out[j].xyz, use_cps[pk_cp[j]].xyz, 3 * sizeof(double));
            peaks_out[j].rho = use_cps[pk_cp[j]].rho;
            peaks_out[j].persistence = pk_pers[j];
        }
    }
    report_out->n_superbasin_maxima = n_sbmax;
    report_out->n_folded_ripples = n_fold;

    free(nearest); free(keep); free(ndist);
    free(pk_cp); free(bcp_cp); free(pk_parent); free(pk_saddle); free(uf); free(order);
    free(pk_pers); free(pk_xyz); free(stop_rad); free(bval); free(ends); free(scratch);
    free(own_cps);
    if (own_c) aim_multipole_approx_density_destroy(own_c);
    return (nmax > max_peaks) ? AIM_ERR_RANGE : AIM_OK;
}

int32_t aim_persistence_superbasins_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_multipole_approx_density_options *approx_options,
    const aim_cp_search_options *cp_options,
    double persistence_tol,
    double atom_capture_bohr,
    int32_t max_peaks,
    aim_persistence_peak *peaks_out,
    aim_persistence_report *report_out)
{
    if (!wfn || wfn->n_atoms < 1) return AIM_ERR_ARG;
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = aim_mad_wfn_eval;
    src.user = (void *)wfn;
    src.n_scratch = 10 * (aim_int)(wfn->nao > 0 ? wfn->nao : 1);
    src.n_centers = wfn->n_atoms;
    src.center_xyz = wfn->atom_xyz;
    aim_multipole_approx_density *c = NULL;
    int32_t rc = AIM_OK;
    if (approx_options) {
        c = aim_multipole_approx_density_build_wfn(ctx, wfn, approx_options, &rc);
        if (!c) return rc;
    }
    rc = aim_persistence_superbasins(
        ctx, &src, c, NULL, cp_options, 0, NULL, persistence_tol, atom_capture_bohr,
        max_peaks, peaks_out, report_out);
    if (c) aim_multipole_approx_density_destroy(c);
    return rc;
}

/* Evaluate radial multipole approximate density coefficients g_{A,lm}(r^2) at scalar radius r */
static void aim_mad_eval_rad_lm(const aim_multipole_approx_density *c, int32_t A, double r, double *g_lm)
{
    const int32_t N = c->n_node[A], nlm = c->nlm;
    const double *tn = c->t + c->t_off[A];
    const double *cf = c->coef + 4 * (aim_int)nlm * c->t_off[A];
    const double t = r * r;
    const int tail = (t >= tn[N - 1]);
    int32_t iv = N - 1;
    double dt = 0.0;
    if (!tail) {
        int32_t lo = 0, hi = N - 1;
        while (hi - lo > 1) {
            int32_t mid = (lo + hi) >> 1;
            if (tn[mid] <= t) lo = mid; else hi = mid;
        }
        iv = lo;
        dt = t - tn[iv];
    }
    const double *q0 = cf + 4 * (aim_int)iv;
    const double s0 = tail ? (q0[0] - c->kappa[A] * (t - tn[N - 1]))
                           : (q0[0] + dt * (q0[1] + dt * (q0[2] + dt * q0[3])));
    const double G0 = exp(s0);
    g_lm[0] = G0;
    for (int32_t lm = 1; lm < nlm; ++lm) {
        const double *ql = cf + 4 * ((aim_int)lm * N + iv);
        const double hv = tail ? ql[0] : (ql[0] + dt * (ql[1] + dt * (ql[2] + dt * ql[3])));
        g_lm[lm] = hv * G0;
    }
}

typedef struct aim_mad_poisson_ctr {
    int32_t N;
    double  r_last;
    double *r_nodes; /* [N] */
    double *in_tab;  /* [nlm * N] */
    double *out_tab; /* [nlm * N] */
} aim_mad_poisson_ctr;

static void aim_mad_poisson_free(aim_mad_poisson_ctr *tabs, int32_t n_atoms)
{
    if (!tabs) return;
    for (int32_t A = 0; A < n_atoms; ++A) {
        free(tabs[A].r_nodes);
        free(tabs[A].in_tab);
        free(tabs[A].out_tab);
    }
    free(tabs);
}

typedef struct aim_mad_poisson_ctx {
    const aim_multipole_approx_density *c;
    int32_t A;
    int32_t mode; /* 0 = in_tab (r^{2l+2}), 1 = out_tab (r), 2 = both */
    double *gl;
} aim_mad_poisson_ctx;

static int32_t aim_mad_poisson_fn(double u, double *f_out, void *user)
{
    aim_mad_poisson_ctx *pc = (aim_mad_poisson_ctx *)user;
    const aim_multipole_approx_density *c = pc->c;
    const int32_t nlm = c->nlm;
    aim_mad_eval_rad_lm(c, pc->A, u, pc->gl);
    if (pc->mode == 0 || pc->mode == 2) {
        double upow = u * u;
        for (int32_t l = 0, lm = 0; l <= c->lmax; ++l) {
            const int n_m = 2 * l + 1;
            for (int m = 0; m < n_m; ++m, ++lm) f_out[lm] = upow * pc->gl[lm];
            upow *= u * u;
        }
        if (pc->mode == 2) {
            for (int32_t lm = 0; lm < nlm; ++lm) f_out[nlm + lm] = u * pc->gl[lm];
        }
    } else {
        for (int32_t lm = 0; lm < nlm; ++lm) f_out[lm] = u * pc->gl[lm];
    }
    return AIM_OK;
}

static int32_t aim_mad_poisson_build(const aim_multipole_approx_density *c, aim_mad_poisson_ctr **tabs_out)
{
    const int32_t na = c->n_atoms, nlm = c->nlm;
    aim_mad_poisson_ctr *tabs = (aim_mad_poisson_ctr *)calloc((size_t)na, sizeof(*tabs));
    if (!tabs) return AIM_ERR_NOMEM;
    double *gl = (double *)malloc((size_t)nlm * sizeof(double));
    double *seg = (double *)malloc((size_t)nlm * sizeof(double));
    if (!gl || !seg) { free(gl); free(seg); free(tabs); return AIM_ERR_NOMEM; }
    const aim_quad_1d_opts popts = {1e-11, 1e-10, 64, 8, 0, 0, NULL};

    for (int32_t A = 0; A < na; ++A) {
        const int32_t N = c->n_node[A];
        const double *tn = c->t + c->t_off[A];
        tabs[A].N = N;
        tabs[A].r_nodes = (double *)malloc((size_t)N * sizeof(double));
        tabs[A].in_tab = (double *)calloc((size_t)(nlm * N), sizeof(double));
        tabs[A].out_tab = (double *)calloc((size_t)(nlm * N), sizeof(double));
        if (!tabs[A].r_nodes || !tabs[A].in_tab || !tabs[A].out_tab) {
            free(gl); free(seg); aim_mad_poisson_free(tabs, na); return AIM_ERR_NOMEM;
        }
        for (int32_t i = 0; i < N; ++i) tabs[A].r_nodes[i] = sqrt(tn[i]);
        tabs[A].r_last = tabs[A].r_nodes[N - 1];
        aim_mad_poisson_ctx pctx = {c, A, 0, gl};
        for (int32_t i = 0; i < N - 1; ++i) {
            const double ra = tabs[A].r_nodes[i], rb = tabs[A].r_nodes[i + 1];
            int32_t rc = aim_quad_1d_vec(NULL, ra, rb, nlm, aim_mad_poisson_fn, &pctx, &popts, seg, NULL);
            if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
                free(gl); free(seg); aim_mad_poisson_free(tabs, na); return rc;
            }
            for (int32_t lm = 0; lm < nlm; ++lm) {
                tabs[A].in_tab[(size_t)lm * N + (i + 1)] = tabs[A].in_tab[(size_t)lm * N + i] + seg[lm];
            }
        }
        aim_mad_eval_rad_lm(c, A, tabs[A].r_last, gl);
        const double inv2k = 0.5 / c->kappa[A];
        for (int32_t lm = 0; lm < nlm; ++lm) {
            tabs[A].out_tab[(size_t)lm * N + (N - 1)] = gl[lm] * inv2k;
        }
        pctx.mode = 1;
        for (int32_t i = N - 2; i >= 0; --i) {
            const double ra = tabs[A].r_nodes[i], rb = tabs[A].r_nodes[i + 1];
            int32_t rc = aim_quad_1d_vec(NULL, ra, rb, nlm, aim_mad_poisson_fn, &pctx, &popts, seg, NULL);
            if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
                free(gl); free(seg); aim_mad_poisson_free(tabs, na); return rc;
            }
            for (int32_t lm = 0; lm < nlm; ++lm) {
                tabs[A].out_tab[(size_t)lm * N + i] = tabs[A].out_tab[(size_t)lm * N + (i + 1)] + seg[lm];
            }
        }
    }
    free(gl);
    free(seg);
    *tabs_out = tabs;
    return AIM_OK;
}

static double aim_mad_poisson_eval_ctr(
    const aim_multipole_approx_density *c, const aim_mad_poisson_ctr *tab, int32_t A, const double xyz[3])
{
    const double *R = c->xyz + 3 * A;
    const double x[3] = {xyz[0] - R[0], xyz[1] - R[1], xyz[2] - R[2]};
    const double r = sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    const int32_t N = tab->N, nlm = c->nlm;
    double in_v[81], out_v[81], gl[81], seg2[162];
    if (nlm > 81) return 0.0;
    const aim_quad_1d_opts popts = {1e-11, 1e-10, 32, 6, 0, 0, NULL};

    if (r >= tab->r_last) {
        const double exp_tail = exp(-c->kappa[A] * (r * r - tab->r_last * tab->r_last));
        const double r_top = fmin(r, tab->r_last + 8.0 / sqrt(c->kappa[A]));
        for (int32_t lm = 0; lm < nlm; ++lm) {
            in_v[lm] = tab->in_tab[(size_t)lm * N + (N - 1)];
            out_v[lm] = tab->out_tab[(size_t)lm * N + (N - 1)] * exp_tail;
        }
        if (r_top > tab->r_last) {
            aim_mad_poisson_ctx pctx = {c, A, 0, gl};
            if (aim_quad_1d_vec(NULL, tab->r_last, r_top, nlm, aim_mad_poisson_fn, &pctx, &popts, seg2, NULL) == AIM_OK) {
                for (int32_t lm = 0; lm < nlm; ++lm) in_v[lm] += seg2[lm];
            }
        }
    } else {
        int32_t lo = 0, hi = N - 1;
        while (hi - lo > 1) {
            int32_t mid = (lo + hi) >> 1;
            if (tab->r_nodes[mid] <= r) lo = mid; else hi = mid;
        }
        const double ra = tab->r_nodes[lo];
        for (int32_t lm = 0; lm < nlm; ++lm) {
            in_v[lm] = tab->in_tab[(size_t)lm * N + lo];
            out_v[lm] = tab->out_tab[(size_t)lm * N + lo];
        }
        if (r > ra) {
            aim_mad_poisson_ctx pctx = {c, A, 2, gl};
            if (aim_quad_1d_vec(NULL, ra, r, 2 * nlm, aim_mad_poisson_fn, &pctx, &popts, seg2, NULL) == AIM_OK) {
                for (int32_t lm = 0; lm < nlm; ++lm) {
                    in_v[lm] += seg2[lm];
                    out_v[lm] -= seg2[nlm + lm];
                }
            }
        }
    }

    if (r < 1e-14) {
        const double s00 = c->cf[c->ptr[0]];
        return 4.0 * AIM_PI * s00 * out_v[0];
    }
    double mon[AIM_MAD_NMON_MAX];
    if (c->lmax == 0) {
        mon[0] = 1.0;
    } else {
        double px[3][AIM_MAD_LMAX_MAX + 1];
        for (int d = 0; d < 3; ++d) {
            px[d][0] = 1.0;
            for (int j = 1; j <= c->lmax; ++j) px[d][j] = px[d][j - 1] * x[d];
        }
        for (int32_t k = 0; k < c->nmon; ++k) {
            mon[k] = px[0][c->mon[3 * k]] * px[1][c->mon[3 * k + 1]] * px[2][c->mon[3 * k + 2]];
        }
    }
    double pot = 0.0;
    double r2l1 = r;
    for (int32_t l = 0, lm = 0; l <= c->lmax; ++l) {
        const double pre = 4.0 * AIM_PI / (double)(2 * l + 1);
        const double inv_r2l1 = 1.0 / r2l1;
        const int n_m = 2 * l + 1;
        for (int m = 0; m < n_m; ++m, ++lm) {
            const int32_t *pp = &c->ptr[10 * lm];
            double S = 0.0;
            for (int32_t u = pp[0]; u < pp[1]; ++u) S += c->cf[u] * mon[c->mi[u]];
            pot += pre * S * (in_v[lm] * inv_r2l1 + out_v[lm]);
        }
        r2l1 *= r * r;
    }
    return pot;
}

typedef struct aim_sb_bucket {
    double  *xyz;
    double  *wts;
    int32_t *basin;
    size_t   len;
    size_t   cap;
    int      oom;
} aim_sb_bucket;

typedef struct aim_sb_collector {
    aim_sb_bucket *buckets;
    int32_t          n_threads;
    int32_t          max_basins;
} aim_sb_collector;

static int32_t aim_sb_sample_sink(
    int32_t basin_idx, int32_t atom_idx, int32_t tid, aim_int n_pts,
    const double *xyz_pts, const double *weights, void *user)
{
    (void)atom_idx;
    aim_sb_collector *col = (aim_sb_collector *)user;
    if (!col || tid < 0 || tid >= col->n_threads || n_pts < 0 ||
        basin_idx < 0 || basin_idx >= col->max_basins) {
        return AIM_ERR_ARG;
    }
    if (n_pts == 0) return AIM_OK;
    aim_sb_bucket *bk = &col->buckets[tid];
    if (bk->oom) return AIM_ERR_NOMEM;
    if (bk->len + (size_t)n_pts > bk->cap) {
        size_t ncap = bk->cap ? bk->cap * 2u : 4096u;
        while (ncap < bk->len + (size_t)n_pts) ncap *= 2u;
        double *nx = (double *)realloc(bk->xyz, ncap * 3u * sizeof(double));
        if (!nx) { bk->oom = 1; return AIM_ERR_NOMEM; }
        bk->xyz = nx;
        double *nw = (double *)realloc(bk->wts, ncap * sizeof(double));
        if (!nw) { bk->oom = 1; return AIM_ERR_NOMEM; }
        bk->wts = nw;
        int32_t *nb = (int32_t *)realloc(bk->basin, ncap * sizeof(int32_t));
        if (!nb) { bk->oom = 1; return AIM_ERR_NOMEM; }
        bk->basin = nb;
        bk->cap = ncap;
    }
    for (aim_int i = 0; i < n_pts; ++i) {
        size_t pos = bk->len++;
        bk->xyz[3u * pos + 0u] = xyz_pts[3 * i + 0];
        bk->xyz[3u * pos + 1u] = xyz_pts[3 * i + 1];
        bk->xyz[3u * pos + 2u] = xyz_pts[3 * i + 2];
        bk->wts[pos] = weights[i];
        bk->basin[pos] = basin_idx;
    }
    return AIM_OK;
}

static double aim_sb_pair_kernel(double r12, int32_t op_kind, double param)
{
    if (op_kind == AIM_PAIR_OP_ERF_COULOMB && param > 0.0) {
        if (r12 == 0.0) return (1.0 / sqrt(AIM_PI)) / param;
        return erf((0.5 * r12) / param) / r12;
    }
    if (!(r12 > 1e-14)) return 0.0;
    if (op_kind == AIM_PAIR_OP_YUKAWA && param >= 0.0) {
        return exp(-param * r12) / r12;
    }
    return 1.0 / r12;
}

typedef struct aim_sb_kdnode {
    size_t  begin;
    size_t  end;
    int32_t left;
    int32_t right;
    int32_t mono_cart;
    double  q_cart;
    double  q_ex;
    double  abs_q_cart;
    double  abs_q_ex;
    double  xc_cart[3];
    double  xc_ex[3];
    double  d_cart[3];
    double  d_ex[3];
    double  m_cart[6];
    double  m_ex[6];
    double  radius_cart;
    double  radius_ex;
} aim_sb_kdnode;

typedef struct aim_sb_mode_node {
    double q;
    double abs_q;
    double xc[3];
    double d[3];
    double m[6];
    double radius;
} aim_sb_mode_node;

typedef struct aim_sb_cloud {
    size_t           n_pts;
    size_t           n_nodes;
    size_t           cap_nodes;
    double          *xyz;
    double          *wts;
    double          *rapprox;
    double          *rexact;
    int32_t          n_pair_modes;
    double          *pair_modes; /* [n_pts, n_pair_modes], reordered with xyz/wts by the KD builder */
    aim_sb_kdnode *nodes;
    aim_sb_mode_node *mode_nodes; /* [n_nodes], rebuilt one mode at a time */
} aim_sb_cloud;

static void aim_sb_cloud_free(aim_sb_cloud *cl)
{
    if (!cl) return;
    free(cl->xyz);
    free(cl->wts);
    free(cl->rapprox);
    free(cl->rexact);
    free(cl->pair_modes);
    free(cl->nodes);
    free(cl->mode_nodes);
    memset(cl, 0, sizeof(*cl));
}

static void aim_sb_swap_pt(aim_sb_cloud *cl, int32_t compute_exact, size_t a, size_t b)
{
    if (a == b) return;
    for (size_t d = 0; d < 3u; ++d) {
        double tmp = cl->xyz[3u * a + d];
        cl->xyz[3u * a + d] = cl->xyz[3u * b + d];
        cl->xyz[3u * b + d] = tmp;
    }
    double wt = cl->wts[a];
    cl->wts[a] = cl->wts[b];
    cl->wts[b] = wt;
    double rc = cl->rapprox[a];
    cl->rapprox[a] = cl->rapprox[b];
    cl->rapprox[b] = rc;
    if (compute_exact && cl->rexact) {
        double re = cl->rexact[a];
        cl->rexact[a] = cl->rexact[b];
        cl->rexact[b] = re;
    }
    if (cl->pair_modes && cl->n_pair_modes > 0) {
        for (int32_t m = 0; m < cl->n_pair_modes; ++m) {
            double *row_a = cl->pair_modes + a * (size_t)cl->n_pair_modes;
            double *row_b = cl->pair_modes + b * (size_t)cl->n_pair_modes;
            const double tmp = row_a[m];
            row_a[m] = row_b[m];
            row_b[m] = tmp;
        }
    }
}

static int32_t aim_sb_build_kd_rec(
    aim_sb_cloud *cl, int32_t compute_exact, size_t begin, size_t end, int32_t *node_out)
{
    if (cl->n_nodes >= cl->cap_nodes) return AIM_ERR_NOMEM;
    const int32_t idx = (int32_t)(cl->n_nodes++);
    aim_sb_kdnode *nd = &cl->nodes[idx];
    memset(nd, 0, sizeof(*nd));
    nd->begin = begin;
    nd->end = end;
    nd->left = -1;
    nd->right = -1;

    double bmin[3] = {cl->xyz[3u * begin + 0u], cl->xyz[3u * begin + 1u], cl->xyz[3u * begin + 2u]};
    double bmax[3] = {bmin[0], bmin[1], bmin[2]};
    double qc = 0.0, aqc = 0.0, qe = 0.0, aqe = 0.0;
    double xc[3] = {0.0, 0.0, 0.0}, xe[3] = {0.0, 0.0, 0.0}, xm[3] = {0.0, 0.0, 0.0};
    for (size_t i = begin; i < end; ++i) {
        const double *p = cl->xyz + 3u * i;
        for (int d = 0; d < 3; ++d) {
            if (p[d] < bmin[d]) bmin[d] = p[d];
            if (p[d] > bmax[d]) bmax[d] = p[d];
            xm[d] += p[d];
        }
        const double w1 = cl->wts[i] * cl->rapprox[i];
        const double aw1 = fabs(w1);
        qc += w1;
        aqc += aw1;
        for (int d = 0; d < 3; ++d) xc[d] += aw1 * p[d];
        if (compute_exact) {
            const double w2 = cl->wts[i] * cl->rexact[i];
            const double aw2 = fabs(w2);
            qe += w2;
            aqe += aw2;
            for (int d = 0; d < 3; ++d) xe[d] += aw2 * p[d];
        }
    }
    const double inv_n = 1.0 / (double)(end - begin);
    nd->q_cart = qc;
    nd->abs_q_cart = aqc;
    nd->mono_cart = (aqc <= 1.0001 * fabs(qc) + 1e-30);
    for (int d = 0; d < 3; ++d) {
        nd->xc_cart[d] = (aqc > 1e-30) ? (xc[d] / aqc) : (xm[d] * inv_n);
    }
    nd->q_ex = qe;
    nd->abs_q_ex = aqe;
    for (int d = 0; d < 3; ++d) {
        nd->xc_ex[d] = (compute_exact && aqe > 1e-30) ? (xe[d] / aqe) : (xm[d] * inv_n);
    }

    double rc2 = 0.0, re2 = 0.0;
    for (size_t i = begin; i < end; ++i) {
        const double *p = cl->xyz + 3u * i;
        const double w1 = cl->wts[i] * cl->rapprox[i];
        double dx = p[0] - nd->xc_cart[0], dy = p[1] - nd->xc_cart[1], dz = p[2] - nd->xc_cart[2];
        double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 > rc2) rc2 = d2;
        nd->d_cart[0] += w1 * dx;
        nd->d_cart[1] += w1 * dy;
        nd->d_cart[2] += w1 * dz;
        nd->m_cart[0] += w1 * dx * dx;
        nd->m_cart[1] += w1 * dx * dy;
        nd->m_cart[2] += w1 * dx * dz;
        nd->m_cart[3] += w1 * dy * dy;
        nd->m_cart[4] += w1 * dy * dz;
        nd->m_cart[5] += w1 * dz * dz;
        if (compute_exact) {
            const double w2 = cl->wts[i] * cl->rexact[i];
            double ex = p[0] - nd->xc_ex[0], ey = p[1] - nd->xc_ex[1], ez = p[2] - nd->xc_ex[2];
            double e2 = ex * ex + ey * ey + ez * ez;
            if (e2 > re2) re2 = e2;
            nd->d_ex[0] += w2 * ex;
            nd->d_ex[1] += w2 * ey;
            nd->d_ex[2] += w2 * ez;
            nd->m_ex[0] += w2 * ex * ex;
            nd->m_ex[1] += w2 * ex * ey;
            nd->m_ex[2] += w2 * ex * ez;
            nd->m_ex[3] += w2 * ey * ey;
            nd->m_ex[4] += w2 * ey * ez;
            nd->m_ex[5] += w2 * ez * ez;
        }
    }
    nd->radius_cart = sqrt(rc2);
    nd->radius_ex = compute_exact ? sqrt(re2) : 0.0;

    int axis = 0;
    double span = bmax[0] - bmin[0];
    for (int d = 1; d < 3; ++d) {
        double s = bmax[d] - bmin[d];
        if (s > span) { span = s; axis = d; }
    }
    if ((end - begin) > 16u && span > 1e-12) {
        const size_t mid = begin + ((end - begin) >> 1);
        size_t lo = begin, hi = end;
        while (lo + 1u < hi) {
            const size_t p0 = lo, p1 = lo + ((hi - lo) >> 1), p2 = hi - 1u;
            const double v0 = cl->xyz[3u * p0 + (size_t)axis];
            const double v1 = cl->xyz[3u * p1 + (size_t)axis];
            const double v2 = cl->xyz[3u * p2 + (size_t)axis];
            double piv = v1;
            if ((v0 <= v1 && v1 <= v2) || (v2 <= v1 && v1 <= v0)) piv = v1;
            else if ((v1 <= v0 && v0 <= v2) || (v2 <= v0 && v0 <= v1)) piv = v0;
            else piv = v2;
            size_t lt = lo, i = lo, gt = hi;
            while (i < gt) {
                const double v = cl->xyz[3u * i + (size_t)axis];
                if (v < piv) { aim_sb_swap_pt(cl, compute_exact, lt++, i++); }
                else if (v > piv) { aim_sb_swap_pt(cl, compute_exact, i, --gt); }
                else { ++i; }
            }
            if (mid < lt) hi = lt;
            else if (mid >= gt) lo = gt;
            else break;
        }
        int32_t l_idx = -1, r_idx = -1;
        int32_t rc_rec = aim_sb_build_kd_rec(cl, compute_exact, begin, mid, &l_idx);
        if (rc_rec != AIM_OK) return rc_rec;
        rc_rec = aim_sb_build_kd_rec(cl, compute_exact, mid, end, &r_idx);
        if (rc_rec != AIM_OK) return rc_rec;
        cl->nodes[idx].left = l_idx;
        cl->nodes[idx].right = r_idx;
    }

    *node_out = idx;
    return AIM_OK;
}

static int32_t aim_sb_cloud_build_cells(aim_sb_cloud *cl, int32_t compute_exact)
{
    const size_t n = cl->n_pts;
    if (n == 0) { cl->n_nodes = 0; return AIM_OK; }
    const size_t n_leaves_est = (n + 7u) / 8u + 4u;
    cl->cap_nodes = 2u * n_leaves_est + 8u;
    cl->nodes = (aim_sb_kdnode *)malloc(cl->cap_nodes * sizeof(aim_sb_kdnode));
    if (!cl->nodes) return AIM_ERR_NOMEM;
    cl->n_nodes = 0;
    int32_t root = -1;
    return aim_sb_build_kd_rec(cl, compute_exact, 0, n, &root);
}

typedef struct aim_sb_mode_eval_job {
    const aim_wfn *wfn;
    aim_sb_cloud *cloud;
    int32_t *point_status;
} aim_sb_mode_eval_job;

static void aim_sb_mode_eval_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const aim_sb_mode_eval_job *job = (const aim_sb_mode_eval_job *)arg;
    const aim_wfn *wfn = job->wfn;
    aim_sb_cloud *cloud = job->cloud;
    const size_t nao = (size_t)wfn->nao;
    double *chi = (double *)malloc((nao ? nao : 1u) * sizeof(double));
    double *work = (double *)malloc((nao ? nao : 1u) * sizeof(double));
    const int use_r1 = wfn->n_xc_r1_vecs > 0 && wfn->xc_r1_vecs &&
                       wfn->xc_r1_mode_a && wfn->xc_r1_mode_b;
    double *vr = use_r1 ? (double *)malloc((size_t)wfn->n_xc_r1_vecs * sizeof(double)) : NULL;
    if (!chi || !work || (use_r1 && !vr)) {
        for (aim_int i = begin; i < end; ++i) job->point_status[i] = AIM_ERR_NOMEM;
        free(chi);
        free(work);
        free(vr);
        return;
    }
    for (aim_int i = begin; i < end; ++i) {
        double *out = cloud->pair_modes + (size_t)i * (size_t)cloud->n_pair_modes;
        int32_t rc = aim_eval_ao_jet(wfn, cloud->xyz + 3u * (size_t)i, 0, chi);
        if (rc != AIM_OK) {
            job->point_status[i] = rc;
            continue;
        }
        if (vr) {
            for (int32_t k = 0; k < wfn->n_xc_r1_vecs; ++k) {
                const double *vk = wfn->xc_r1_vecs + (size_t)k * nao;
                double acc = 0.0;
                int32_t dot_rc = aim_ddot(wfn->nao, vk, chi, &acc);
                if (dot_rc != AIM_OK) {
                    job->point_status[i] = dot_rc;
                    break;
                }
                vr[k] = acc;
            }
        }
        if (job->point_status[i] != AIM_OK) continue;
        for (int32_t m = 0; m < cloud->n_pair_modes; ++m) {
            double rho_m = 0.0;
            const int32_t ia = use_r1 ? wfn->xc_r1_mode_a[m] : -1;
            const int32_t ib = use_r1 ? wfn->xc_r1_mode_b[m] : -1;
            if (vr && ia >= 0 && ia < wfn->n_xc_r1_vecs && ib >= 0 && ib < wfn->n_xc_r1_vecs) {
                const double factor = (ia == ib) ? 1.0 : 1.41421356237309504880;
                rho_m = factor * vr[ia] * vr[ib];
            } else {
                if (!wfn->xc_ao_mats) {
                    job->point_status[i] = AIM_ERR_UNSUPPORTED;
                    break;
                }
                const double *M = wfn->xc_ao_mats + (size_t)m * nao * nao;
                int32_t lrc = aim_dgemv(0, wfn->nao, wfn->nao, 1.0, M, chi, 0.0, work);
                if (lrc == AIM_OK) lrc = aim_ddot(wfn->nao, chi, work, &rho_m);
                if (lrc != AIM_OK) {
                    job->point_status[i] = lrc;
                    break;
                }
            }
            if (!isfinite(rho_m)) {
                job->point_status[i] = AIM_ERR_RANGE;
                break;
            }
            out[m] = rho_m;
        }
    }
    free(chi);
    free(work);
    free(vr);
}

static int32_t aim_sb_cloud_eval_pair_modes(aim_ctx *ctx, const aim_wfn *wfn, aim_sb_cloud *cloud)
{
    if (!cloud || !wfn || wfn->n_xc_modes < 0) return AIM_ERR_ARG;
    cloud->n_pair_modes = wfn->n_xc_modes;
    if (cloud->n_pair_modes == 0 || cloud->n_pts == 0) return AIM_OK;
    if ((!wfn->xc_ao_mats && !aim_wfn_xc_mode_r1(wfn, 0, NULL, NULL, NULL)) || wfn->nao <= 0 ||
        cloud->n_pts > SIZE_MAX / (size_t)cloud->n_pair_modes / sizeof(double) ||
        cloud->n_pts > (size_t)INT64_MAX) return AIM_ERR_RANGE;
    cloud->pair_modes = (double *)malloc(cloud->n_pts * (size_t)cloud->n_pair_modes * sizeof(double));
    int32_t *point_status = (int32_t *)calloc(cloud->n_pts, sizeof(int32_t));
    if (!cloud->pair_modes || !point_status) {
        free(point_status);
        return AIM_ERR_NOMEM;
    }
    aim_sb_mode_eval_job job = {wfn, cloud, point_status};
    aim_parallel_for(ctx, (aim_int)cloud->n_pts, aim_sb_mode_eval_worker, &job);
    int32_t rc = AIM_OK;
    for (size_t i = 0; i < cloud->n_pts; ++i) {
        if (point_status[i] != AIM_OK) {
            rc = point_status[i];
            break;
        }
    }
    free(point_status);
    return rc;
}

static int32_t aim_sb_cloud_build_mode_nodes(aim_sb_cloud *cloud, int32_t mode)
{
    if (!cloud || mode < 0 || mode >= cloud->n_pair_modes) return AIM_ERR_ARG;
    if (cloud->n_nodes == 0) return AIM_OK;
    if (!cloud->mode_nodes) {
        if (cloud->n_nodes > SIZE_MAX / sizeof(*cloud->mode_nodes)) return AIM_ERR_RANGE;
        cloud->mode_nodes = (aim_sb_mode_node *)malloc(cloud->n_nodes * sizeof(*cloud->mode_nodes));
        if (!cloud->mode_nodes) return AIM_ERR_NOMEM;
    }
    for (size_t ni = 0; ni < cloud->n_nodes; ++ni) {
        const aim_sb_kdnode *src = &cloud->nodes[ni];
        aim_sb_mode_node *dst = &cloud->mode_nodes[ni];
        memset(dst, 0, sizeof(*dst));
        double abs_center[3] = {0.0, 0.0, 0.0};
        double unweighted_center[3] = {0.0, 0.0, 0.0};
        for (size_t i = src->begin; i < src->end; ++i) {
            const double value = cloud->wts[i] * cloud->pair_modes[i * (size_t)cloud->n_pair_modes + (size_t)mode];
            const double av = fabs(value);
            const double *x = cloud->xyz + 3u * i;
            dst->q += value;
            dst->abs_q += av;
            for (int32_t d = 0; d < 3; ++d) {
                abs_center[d] += av * x[d];
                unweighted_center[d] += x[d];
            }
        }
        if (dst->abs_q > 0.0) {
            for (int32_t d = 0; d < 3; ++d) dst->xc[d] = abs_center[d] / dst->abs_q;
        } else if (src->end > src->begin) {
            const double inv_n = 1.0 / (double)(src->end - src->begin);
            for (int32_t d = 0; d < 3; ++d) dst->xc[d] = unweighted_center[d] * inv_n;
        }
        double r2_max = 0.0;
        for (size_t i = src->begin; i < src->end; ++i) {
            const double value = cloud->wts[i] * cloud->pair_modes[i * (size_t)cloud->n_pair_modes + (size_t)mode];
            const double *x = cloud->xyz + 3u * i;
            const double dx = x[0] - dst->xc[0], dy = x[1] - dst->xc[1], dz = x[2] - dst->xc[2];
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 > r2_max) r2_max = r2;
            dst->d[0] += value * dx;
            dst->d[1] += value * dy;
            dst->d[2] += value * dz;
            dst->m[0] += value * dx * dx;
            dst->m[1] += value * dx * dy;
            dst->m[2] += value * dx * dz;
            dst->m[3] += value * dy * dy;
            dst->m[4] += value * dy * dz;
            dst->m[5] += value * dz * dz;
        }
        dst->radius = sqrt(r2_max);
    }
    return AIM_OK;
}

typedef struct aim_sb_pair_task {
    int32_t ia;
    int32_t ib;
    double  mult;
} aim_sb_pair_task;

typedef struct aim_sb_pair_job {
    int32_t                   same_sb;
    int32_t                   op_kind;
    double                    op_param;
    int32_t                   compute_exact;
    double                    theta;
    double                    prune_tol;
    const aim_sb_cloud     *ca;
    const aim_sb_cloud     *cb;
    const aim_sb_pair_task *tasks;
    double                   *task_cc;
    double                   *task_ex;
} aim_sb_pair_job;

static double aim_sb_eval_mac_term(
    int32_t op_kind, double op_param, double r12,
    double dx, double dy, double dz,
    double qa, const double *da, const double *ma,
    double qb, const double *db, const double *mb)
{
    const double inv_r2 = 1.0 / (r12 * r12);
    double K = 0.0, K1 = 0.0, K2 = 0.0;
    if (op_kind == AIM_PAIR_OP_ERF_COULOMB && op_param > 0.0) {
        const double a = 0.5 / op_param;
        const double u = a * r12;
        if (u < 1e-4) {
            const double pref = (2.0 / sqrt(AIM_PI)) * a;
            const double u2 = u * u;
            K = pref * (1.0 - u2 / 3.0 + u2 * u2 / 10.0);
            K1 = pref * (a * a) * (-2.0 / 3.0 + 0.4 * u2);
            K2 = pref * (a * a) * (0.8 * u2);
        } else {
            K = erf(u) / r12;
            const double G = (2.0 / sqrt(AIM_PI)) * a * exp(-u * u);
            K1 = (G - K) * inv_r2;
            K2 = (3.0 * K - (3.0 + 2.0 * u * u) * G) * inv_r2;
        }
    } else if (op_kind == AIM_PAIR_OP_YUKAWA && op_param >= 0.0) {
        const double mu_r = op_param * r12;
        K = exp(-mu_r) / r12;
        K1 = -(1.0 + mu_r) * inv_r2 * K;
        K2 = (3.0 + 3.0 * mu_r + mu_r * mu_r) * inv_r2 * K;
    } else {
        K = 1.0 / r12;
        K1 = -K * inv_r2;
        K2 = 3.0 * K * inv_r2;
    }

    const double rd = dx * (qb * da[0] - qa * db[0]) +
                      dy * (qb * da[1] - qa * db[1]) +
                      dz * (qb * da[2] - qa * db[2]);
    const double m[6] = {
        qb * ma[0] + qa * mb[0] - 2.0 * da[0] * db[0],
        qb * ma[1] + qa * mb[1] - da[0] * db[1] - da[1] * db[0],
        qb * ma[2] + qa * mb[2] - da[0] * db[2] - da[2] * db[0],
        qb * ma[3] + qa * mb[3] - 2.0 * da[1] * db[1],
        qb * ma[4] + qa * mb[4] - da[1] * db[2] - da[2] * db[1],
        qb * ma[5] + qa * mb[5] - 2.0 * da[2] * db[2]
    };
    const double tr = m[0] + m[3] + m[5];
    const double rt_m_r = (dx * dx * m[0] + dy * dy * m[3] + dz * dz * m[5] +
                           2.0 * (dx * dy * m[1] + dx * dz * m[2] + dy * dz * m[4])) * inv_r2;
    return qa * qb * K + K1 * rd + 0.5 * (K1 * tr + K2 * rt_m_r);
}

static int aim_sb_can_mac(
    const aim_sb_pair_job *jb, const aim_sb_kdnode *A, const aim_sb_kdnode *B,
    double *r12_c_out, double *r12_e_out)
{
    const double cdx = A->xc_cart[0] - B->xc_cart[0];
    const double cdy = A->xc_cart[1] - B->xc_cart[1];
    const double cdz = A->xc_cart[2] - B->xc_cart[2];
    const double r12_c = sqrt(cdx * cdx + cdy * cdy + cdz * cdz);
    if (!(r12_c > 1e-14)) return 0;
    const double r_sum = A->radius_cart + B->radius_cart;
    if (r_sum > jb->theta * r12_c) return 0;
    if (jb->op_kind == AIM_PAIR_OP_YUKAWA && jb->op_param > 0.0 && jb->op_param * r_sum > jb->theta) {
        return 0;
    }
    if (jb->compute_exact) {
        const double edx = A->xc_ex[0] - B->xc_ex[0];
        const double edy = A->xc_ex[1] - B->xc_ex[1];
        const double edz = A->xc_ex[2] - B->xc_ex[2];
        const double r12_e = sqrt(edx * edx + edy * edy + edz * edz);
        if (!(r12_e > 1e-14)) return 0;
        const double er_sum = A->radius_ex + B->radius_ex;
        if (er_sum > jb->theta * r12_e) return 0;
        if (jb->op_kind == AIM_PAIR_OP_YUKAWA && jb->op_param > 0.0 && jb->op_param * er_sum > jb->theta) {
            return 0;
        }
        *r12_e_out = r12_e;
    }
    *r12_c_out = r12_c;
    return 1;
}

static void aim_sb_eval_pair_rec(
    const aim_sb_pair_job *jb, int32_t ia, int32_t ib, double mult, int is_diag,
    double *acc_c, double *acc_e)
{
    const aim_sb_cloud *ca = jb->ca, *cb = jb->cb;
    const aim_sb_kdnode *A = &ca->nodes[ia];
    const aim_sb_kdnode *B = &cb->nodes[ib];
    if (A->begin >= A->end || B->begin >= B->end) return;
    if (A->abs_q_cart == 0.0 && (!jb->compute_exact || A->abs_q_ex == 0.0)) return;
    if (B->abs_q_cart == 0.0 && (!jb->compute_exact || B->abs_q_ex == 0.0)) return;

    if (is_diag) {
        if (A->left >= 0 && A->right >= 0) {
            aim_sb_eval_pair_rec(jb, A->left, A->left, 1.0, 1, acc_c, acc_e);
            aim_sb_eval_pair_rec(jb, A->right, A->right, 1.0, 1, acc_c, acc_e);
            aim_sb_eval_pair_rec(jb, A->left, A->right, 2.0, 0, acc_c, acc_e);
            return;
        }
        const double diagonal_kernel = aim_sb_pair_kernel(0.0, jb->op_kind, jb->op_param);
        for (size_t i = A->begin; i < A->end; ++i) {
            const double wa = ca->wts[i] * ca->rapprox[i];
            const double wea = jb->compute_exact ? (ca->wts[i] * ca->rexact[i]) : 0.0;
            if (diagonal_kernel > 0.0) {
                *acc_c += wa * wa * diagonal_kernel;
                if (jb->compute_exact) *acc_e += wea * wea * diagonal_kernel;
            }
            const double x1 = ca->xyz[3u * i + 0u], y1 = ca->xyz[3u * i + 1u], z1 = ca->xyz[3u * i + 2u];
            for (size_t j = i + 1u; j < A->end; ++j) {
                const double dx = x1 - ca->xyz[3u * j + 0u];
                const double dy = y1 - ca->xyz[3u * j + 1u];
                const double dz = z1 - ca->xyz[3u * j + 2u];
                const double r12 = sqrt(dx * dx + dy * dy + dz * dz);
                const double ker = aim_sb_pair_kernel(r12, jb->op_kind, jb->op_param);
                *acc_c += 2.0 * wa * ca->wts[j] * ca->rapprox[j] * ker;
                if (jb->compute_exact) *acc_e += 2.0 * wea * ca->wts[j] * ca->rexact[j] * ker;
            }
        }
        return;
    }

    if (jb->prune_tol > 0.0) {
        const double dx = A->xc_cart[0] - B->xc_cart[0];
        const double dy = A->xc_cart[1] - B->xc_cart[1];
        const double dz = A->xc_cart[2] - B->xc_cart[2];
        const double dmin = sqrt(dx * dx + dy * dy + dz * dz) - (A->radius_cart + B->radius_cart);
        if (dmin > 1e-4) {
            const double kmax = aim_sb_pair_kernel(dmin, jb->op_kind, jb->op_param);
            const double ub_c = mult * A->abs_q_cart * B->abs_q_cart * kmax;
            const double ub_e = jb->compute_exact ? (mult * A->abs_q_ex * B->abs_q_ex * kmax) : 0.0;
            if (ub_c < jb->prune_tol && ub_e < jb->prune_tol) return;
        }
    }

    double r12_c = 0.0, r12_e = 0.0;
    if (aim_sb_can_mac(jb, A, B, &r12_c, &r12_e)) {
        const double cdx = A->xc_cart[0] - B->xc_cart[0];
        const double cdy = A->xc_cart[1] - B->xc_cart[1];
        const double cdz = A->xc_cart[2] - B->xc_cart[2];
        *acc_c += mult * aim_sb_eval_mac_term(
            jb->op_kind, jb->op_param, r12_c, cdx, cdy, cdz,
            A->q_cart, A->d_cart, A->m_cart, B->q_cart, B->d_cart, B->m_cart);
        if (jb->compute_exact) {
            const double edx = A->xc_ex[0] - B->xc_ex[0];
            const double edy = A->xc_ex[1] - B->xc_ex[1];
            const double edz = A->xc_ex[2] - B->xc_ex[2];
            *acc_e += mult * aim_sb_eval_mac_term(
                jb->op_kind, jb->op_param, r12_e, edx, edy, edz,
                A->q_ex, A->d_ex, A->m_ex, B->q_ex, B->d_ex, B->m_ex);
        }
        return;
    }

    const int a_int = (A->left >= 0 && A->right >= 0);
    const int b_int = (B->left >= 0 && B->right >= 0);
    if (a_int || b_int) {
        const double ra = jb->compute_exact ? fmax(A->radius_cart, A->radius_ex) : A->radius_cart;
        const double rb = jb->compute_exact ? fmax(B->radius_cart, B->radius_ex) : B->radius_cart;
        if (a_int && (!b_int || ra >= rb)) {
            aim_sb_eval_pair_rec(jb, A->left, ib, mult, 0, acc_c, acc_e);
            aim_sb_eval_pair_rec(jb, A->right, ib, mult, 0, acc_c, acc_e);
        } else {
            aim_sb_eval_pair_rec(jb, ia, B->left, mult, 0, acc_c, acc_e);
            aim_sb_eval_pair_rec(jb, ia, B->right, mult, 0, acc_c, acc_e);
        }
        return;
    }

    for (size_t i = A->begin; i < A->end; ++i) {
        const double wa = ca->wts[i] * ca->rapprox[i];
        const double wea = jb->compute_exact ? (ca->wts[i] * ca->rexact[i]) : 0.0;
        const double x1 = ca->xyz[3u * i + 0u], y1 = ca->xyz[3u * i + 1u], z1 = ca->xyz[3u * i + 2u];
        for (size_t j = B->begin; j < B->end; ++j) {
            const double dx = x1 - cb->xyz[3u * j + 0u];
            const double dy = y1 - cb->xyz[3u * j + 1u];
            const double dz = z1 - cb->xyz[3u * j + 2u];
            const double r12 = sqrt(dx * dx + dy * dy + dz * dz);
            const double ker = aim_sb_pair_kernel(r12, jb->op_kind, jb->op_param);
            *acc_c += mult * wa * cb->wts[j] * cb->rapprox[j] * ker;
            if (jb->compute_exact) *acc_e += mult * wea * cb->wts[j] * cb->rexact[j] * ker;
        }
    }
}

static int aim_sb_mode_can_mac(
    const aim_sb_pair_job *jb, const aim_sb_mode_node *A, const aim_sb_mode_node *B,
    double *r12_out, double *dx_out, double *dy_out, double *dz_out)
{
    const double dx = A->xc[0] - B->xc[0];
    const double dy = A->xc[1] - B->xc[1];
    const double dz = A->xc[2] - B->xc[2];
    const double r12 = sqrt(dx * dx + dy * dy + dz * dz);
    if (!(r12 > 1e-14) || A->radius + B->radius > jb->theta * r12) return 0;
    if (jb->op_kind == AIM_PAIR_OP_YUKAWA && jb->op_param > 0.0 &&
        jb->op_param * (A->radius + B->radius) > jb->theta) return 0;
    *r12_out = r12;
    *dx_out = dx;
    *dy_out = dy;
    *dz_out = dz;
    return 1;
}

static void aim_sb_eval_pair_mode_rec(
    const aim_sb_pair_job *jb, int32_t mode, double lambda,
    int32_t ia, int32_t ib, double mult, int is_diag, double *acc)
{
    const aim_sb_cloud *ca = jb->ca, *cb = jb->cb;
    const aim_sb_kdnode *geom_a = &ca->nodes[ia], *geom_b = &cb->nodes[ib];
    const aim_sb_mode_node *A = &ca->mode_nodes[ia], *B = &cb->mode_nodes[ib];
    if (geom_a->begin >= geom_a->end || geom_b->begin >= geom_b->end ||
        A->abs_q == 0.0 || B->abs_q == 0.0 || lambda == 0.0) return;

    if (is_diag) {
        if (geom_a->left >= 0 && geom_a->right >= 0) {
            aim_sb_eval_pair_mode_rec(jb, mode, lambda, geom_a->left, geom_a->left, 1.0, 1, acc);
            aim_sb_eval_pair_mode_rec(jb, mode, lambda, geom_a->right, geom_a->right, 1.0, 1, acc);
            aim_sb_eval_pair_mode_rec(jb, mode, lambda, geom_a->left, geom_a->right, 2.0, 0, acc);
            return;
        }
        const double diagonal_kernel = aim_sb_pair_kernel(0.0, jb->op_kind, jb->op_param);
        for (size_t i = geom_a->begin; i < geom_a->end; ++i) {
            const double wa = ca->wts[i] * ca->pair_modes[i * (size_t)ca->n_pair_modes + (size_t)mode];
            if (diagonal_kernel > 0.0) *acc += lambda * wa * wa * diagonal_kernel;
            const double x1 = ca->xyz[3u * i], y1 = ca->xyz[3u * i + 1u], z1 = ca->xyz[3u * i + 2u];
            for (size_t j = i + 1u; j < geom_a->end; ++j) {
                const double dx = x1 - ca->xyz[3u * j];
                const double dy = y1 - ca->xyz[3u * j + 1u];
                const double dz = z1 - ca->xyz[3u * j + 2u];
                const double r12 = sqrt(dx * dx + dy * dy + dz * dz);
                const double wb = ca->wts[j] * ca->pair_modes[j * (size_t)ca->n_pair_modes + (size_t)mode];
                *acc += 2.0 * lambda * wa * wb * aim_sb_pair_kernel(r12, jb->op_kind, jb->op_param);
            }
        }
        return;
    }

    if (jb->prune_tol > 0.0) {
        const double dx = A->xc[0] - B->xc[0];
        const double dy = A->xc[1] - B->xc[1];
        const double dz = A->xc[2] - B->xc[2];
        const double dmin = sqrt(dx * dx + dy * dy + dz * dz) - (A->radius + B->radius);
        if (dmin > 1e-4) {
            const double upper = fabs(lambda) * mult * A->abs_q * B->abs_q *
                                 aim_sb_pair_kernel(dmin, jb->op_kind, jb->op_param);
            if (upper < jb->prune_tol) return;
        }
    }

    double r12 = 0.0, dx = 0.0, dy = 0.0, dz = 0.0;
    if (aim_sb_mode_can_mac(jb, A, B, &r12, &dx, &dy, &dz)) {
        *acc += lambda * mult * aim_sb_eval_mac_term(
            jb->op_kind, jb->op_param, r12, dx, dy, dz,
            A->q, A->d, A->m, B->q, B->d, B->m);
        return;
    }

    const int a_int = geom_a->left >= 0 && geom_a->right >= 0;
    const int b_int = geom_b->left >= 0 && geom_b->right >= 0;
    if (a_int || b_int) {
        if (a_int && (!b_int || A->radius >= B->radius)) {
            aim_sb_eval_pair_mode_rec(jb, mode, lambda, geom_a->left, ib, mult, 0, acc);
            aim_sb_eval_pair_mode_rec(jb, mode, lambda, geom_a->right, ib, mult, 0, acc);
        } else {
            aim_sb_eval_pair_mode_rec(jb, mode, lambda, ia, geom_b->left, mult, 0, acc);
            aim_sb_eval_pair_mode_rec(jb, mode, lambda, ia, geom_b->right, mult, 0, acc);
        }
        return;
    }

    for (size_t i = geom_a->begin; i < geom_a->end; ++i) {
        const double wa = ca->wts[i] * ca->pair_modes[i * (size_t)ca->n_pair_modes + (size_t)mode];
        const double x1 = ca->xyz[3u * i], y1 = ca->xyz[3u * i + 1u], z1 = ca->xyz[3u * i + 2u];
        for (size_t j = geom_b->begin; j < geom_b->end; ++j) {
            const double dx_leaf = x1 - cb->xyz[3u * j];
            const double dy_leaf = y1 - cb->xyz[3u * j + 1u];
            const double dz_leaf = z1 - cb->xyz[3u * j + 2u];
            const double r12_leaf = sqrt(dx_leaf * dx_leaf + dy_leaf * dy_leaf + dz_leaf * dz_leaf);
            const double wb = cb->wts[j] * cb->pair_modes[j * (size_t)cb->n_pair_modes + (size_t)mode];
            *acc += lambda * mult * wa * wb * aim_sb_pair_kernel(r12_leaf, jb->op_kind, jb->op_param);
        }
    }
}

static void aim_sb_pair_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const aim_sb_pair_job *jb = (const aim_sb_pair_job *)arg;
    for (aim_int ii = begin; ii < end; ++ii) {
        const aim_sb_pair_task *t = &jb->tasks[ii];
        double ac = 0.0, ae = 0.0;
        const int is_diag = (jb->same_sb && t->ia == t->ib) ? 1 : 0;
        aim_sb_eval_pair_rec(jb, t->ia, t->ib, t->mult, is_diag, &ac, &ae);
        jb->task_cc[ii] = ac;
        if (jb->task_ex) jb->task_ex[ii] = ae;
    }
}

typedef struct aim_sb_poisson_job {
    const aim_multipole_approx_density          *c;
    const aim_mad_poisson_ctr *ptabs;
    const int32_t                *ctr_to_sb;
    const double                 *atom_xyz;
    int32_t                       n_atoms;
    int32_t                       target_sb;
    const aim_sb_cloud         *cloud;
    const int32_t                *node_ids;
    double                       *node_sums;
} aim_sb_poisson_job;

static double aim_sb_poisson_rec(const aim_sb_poisson_job *jb, int32_t nid)
{
    const aim_sb_cloud *cl = jb->cloud;
    const aim_sb_kdnode *nd = &cl->nodes[nid];
    if (nd->abs_q_cart == 0.0) return 0.0;
    double d_min = 1e300;
    for (int32_t A = 0; A < jb->n_atoms; ++A) {
        if (jb->ctr_to_sb[A] != jb->target_sb) continue;
        double dx = nd->xc_cart[0] - jb->atom_xyz[3 * A + 0];
        double dy = nd->xc_cart[1] - jb->atom_xyz[3 * A + 1];
        double dz = nd->xc_cart[2] - jb->atom_xyz[3 * A + 2];
        double d = sqrt(dx * dx + dy * dy + dz * dz);
        if (d < d_min) d_min = d;
    }
    if (nd->mono_cart && d_min > 1e-12 && nd->radius_cart <= 0.025 * d_min) {
        double v = 0.0;
        for (int32_t A = 0; A < jb->n_atoms; ++A) {
            if (jb->ctr_to_sb[A] == jb->target_sb) {
                v += aim_mad_poisson_eval_ctr(jb->c, &jb->ptabs[A], A, nd->xc_cart);
            }
        }
        return nd->q_cart * v;
    }
    if (nd->left >= 0 && nd->right >= 0) {
        return aim_sb_poisson_rec(jb, nd->left) + aim_sb_poisson_rec(jb, nd->right);
    }
    double loc = 0.0;
    for (size_t i = nd->begin; i < nd->end; ++i) {
        const double *xi = &cl->xyz[3u * i];
        double v = 0.0;
        for (int32_t A = 0; A < jb->n_atoms; ++A) {
            if (jb->ctr_to_sb[A] == jb->target_sb) {
                v += aim_mad_poisson_eval_ctr(jb->c, &jb->ptabs[A], A, xi);
            }
        }
        loc += cl->wts[i] * cl->rapprox[i] * v;
    }
    return loc;
}

static void aim_sb_poisson_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const aim_sb_poisson_job *jb = (const aim_sb_poisson_job *)arg;
    for (aim_int i = begin; i < end; ++i) {
        jb->node_sums[i] = aim_sb_poisson_rec(jb, jb->node_ids[i]);
    }
}

static double aim_sb_eval_poisson_cloud(
    aim_ctx *ctx, const aim_multipole_approx_density *c, const aim_mad_poisson_ctr *ptabs,
    const int32_t *ctr_to_sb, const double *atom_xyz, int32_t n_atoms,
    int32_t target_sb, const aim_sb_cloud *cl)
{
    if (!cl || cl->n_nodes == 0) return 0.0;
    int32_t nodes[128];
    size_t n_n = 1u;
    nodes[0] = 0;
    for (int round = 0; round < 6 && n_n < 96u; ++round) {
        size_t cur = n_n;
        int any = 0;
        for (size_t k = 0; k < cur && n_n < 128u; ++k) {
            const aim_sb_kdnode *nd = &cl->nodes[nodes[k]];
            if (nd->left >= 0 && nd->right >= 0 && (nd->end - nd->begin) > 64u) {
                nodes[k] = nd->left;
                nodes[n_n++] = nd->right;
                any = 1;
            }
        }
        if (!any) break;
    }
    double sums[128];
    memset(sums, 0, sizeof(sums));
    aim_sb_poisson_job jb = {c, ptabs, ctr_to_sb, atom_xyz, n_atoms, target_sb, cl, nodes, sums};
    aim_parallel_for(ctx, (aim_int)n_n, aim_sb_poisson_worker, &jb);
    double tot = 0.0;
    for (size_t k = 0; k < n_n; ++k) tot += sums[k];
    return tot;
}

int32_t aim_superbasin_pair_operator(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_multipole_approx_density *approx_density,
    const aim_superbasin_op_options *options,
    int32_t max_pairs,
    aim_superbasin_op_pair *pairs_out,
    int32_t *n_superbasin_maxima_out,
    int32_t *n_pairs_out)
{
    if (!wfn || wfn->n_atoms < 1 || max_pairs < 0 || (max_pairs > 0 && !pairs_out)) return AIM_ERR_ARG;
    const int32_t op_kind = options ? options->op_kind : AIM_PAIR_OP_COULOMB;
    const double op_param = options ? options->op_param : 0.0;
    const double pers_tol = (options && options->persistence_tol > 0.0) ? options->persistence_tol : 1e-3;
    const double cap_bohr = options ? options->atom_capture_bohr : 0.35;
    const int32_t compute_exact = options ? options->compute_exact : 0;
    const int32_t compute_2rdm = options ? options->compute_2rdm : 0;
    const int32_t compute_pair_nodes = compute_exact || compute_2rdm;
    if (compute_2rdm && (wfn->pair_unavailable || (wfn->nelec > 1e-12 && wfn->n_xc_modes == 0)))
        return AIM_ERR_UNSUPPORTED;

    int32_t own_ctx = 0;
    aim_ctx *use_ctx = ctx;
    if (!use_ctx) {
        use_ctx = aim_ctx_create(aim_has_openmp() ? AIM_EXEC_OPENMP : AIM_EXEC_OSTHREAD, 0);
        if (!use_ctx) return AIM_ERR_NOMEM;
        own_ctx = 1;
    }

    int32_t rc = AIM_OK;
    aim_multipole_approx_density *own_c = NULL;
    const aim_multipole_approx_density *use_c = approx_density;
    if (!use_c) {
        aim_multipole_approx_density_options def_co = {2, 0, 0.0, 0.0, 0.0};
        own_c = aim_multipole_approx_density_build_wfn(use_ctx, wfn, (options && options->approx_options) ? options->approx_options : &def_co, &rc);
        if (!own_c) { if (own_ctx) aim_ctx_destroy(use_ctx); return rc; }
        use_c = own_c;
    }

    const int32_t cap_cp = wfn->n_atoms * 16 + 128;
    aim_cp *cps = (aim_cp *)malloc((size_t)cap_cp * sizeof(aim_cp));
    aim_persistence_peak *peaks = (aim_persistence_peak *)malloc((size_t)cap_cp * sizeof(aim_persistence_peak));
    aim_density_source wsrc;
    memset(&wsrc, 0, sizeof(wsrc));
    wsrc.eval = aim_mad_wfn_eval;
    wsrc.user = (void *)wfn;
    wsrc.n_scratch = 10 * (aim_int)(wfn->nao > 0 ? wfn->nao : 1);
    wsrc.n_centers = wfn->n_atoms;
    wsrc.center_xyz = wfn->atom_xyz;
    aim_density_source csrc;
    aim_multipole_approx_density_as_source(use_c, &csrc);

    if (!cps || !peaks) {
        free(cps); free(peaks);
        if (own_c) aim_multipole_approx_density_destroy(own_c);
        if (own_ctx) aim_ctx_destroy(use_ctx);
        return AIM_ERR_NOMEM;
    }

    aim_cp_search_report crep;
    memset(&crep, 0, sizeof(crep));
    rc = aim_multipole_approx_density_search_guide(
        use_ctx, &wsrc, &csrc, options ? options->cp_options : NULL, cap_cp, cps, &crep);
    if (rc == AIM_ERR_UNSUPPORTED) {
        rc = aim_search_critical_points(use_ctx, wfn, options ? options->cp_options : NULL, cap_cp, cps, &crep);
    }
    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE && rc != AIM_ERR_RANGE) {
        free(cps); free(peaks);
        if (own_c) aim_multipole_approx_density_destroy(own_c);
        if (own_ctx) aim_ctx_destroy(use_ctx);
        return rc;
    }

    aim_persistence_report prep;
    rc = aim_persistence_superbasins(
        use_ctx, &wsrc, use_c, NULL, options ? options->cp_options : NULL,
        crep.n_written, cps, pers_tol, cap_bohr, cap_cp, peaks, &prep);
    if (rc != AIM_OK && rc != AIM_ERR_RANGE) {
        free(cps); free(peaks);
        if (own_c) aim_multipole_approx_density_destroy(own_c);
        if (own_ctx) aim_ctx_destroy(use_ctx);
        return rc;
    }
    if (prep.n_superbasin_maxima < 1) {
        free(cps); free(peaks);
        if (own_c) aim_multipole_approx_density_destroy(own_c);
        if (own_ctx) aim_ctx_destroy(use_ctx);
        return AIM_ERR_CONVERGE;
    }

    /* Compact superbasin maximum IDs 0..n_sbmax-1 */
    int32_t *pk_to_sb = (int32_t *)malloc((size_t)prep.n_peaks * sizeof(int32_t));
    int32_t *sbmax_idx  = (int32_t *)malloc((size_t)prep.n_peaks * sizeof(int32_t));
    if (!pk_to_sb || !sbmax_idx) {
        free(pk_to_sb); free(sbmax_idx); free(cps); free(peaks);
        if (own_c) aim_multipole_approx_density_destroy(own_c);
        if (own_ctx) aim_ctx_destroy(use_ctx);
        return AIM_ERR_NOMEM;
    }
    int32_t n_sb = 0;
    for (int32_t j = 0; j < prep.n_peaks; ++j) sbmax_idx[j] = peaks[j].is_superbasin_maximum ? n_sb++ : -1;
    for (int32_t j = 0; j < prep.n_peaks; ++j) pk_to_sb[j] = sbmax_idx[peaks[j].superbasin_maximum_peak];

    /* Sampled BK quadrature using multipole approximate density guide */
    aim_ctx *bk_ctx = aim_ctx_create(aim_ctx_backend(use_ctx), aim_ctx_num_threads(use_ctx));
    if (!bk_ctx) {
        free(pk_to_sb); free(sbmax_idx); free(cps); free(peaks);
        if (own_c) aim_multipole_approx_density_destroy(own_c);
        if (own_ctx) aim_ctx_destroy(use_ctx);
        return AIM_ERR_NOMEM;
    }
    bk_ctx->guide = csrc;
    bk_ctx->has_guide = 1;

    const int32_t max_basins = prep.n_peaks + wfn->n_atoms + 32;
    aim_basin_flow_result *basins = (aim_basin_flow_result *)calloc((size_t)max_basins, sizeof(*basins));
    aim_density_basins_report bk_rep;
    memset(&bk_rep, 0, sizeof(bk_rep));
    int32_t n_threads = aim_ctx_num_threads(bk_ctx);
    if (n_threads < 1) n_threads = 1;
    aim_sb_collector col = {NULL, n_threads, max_basins};
    col.buckets = (aim_sb_bucket *)calloc((size_t)n_threads, sizeof(aim_sb_bucket));
    if (!basins || !col.buckets) {
        free(col.buckets); free(basins); aim_ctx_destroy(bk_ctx);
        free(pk_to_sb); free(sbmax_idx); free(cps); free(peaks);
        if (own_c) aim_multipole_approx_density_destroy(own_c);
        if (own_ctx) aim_ctx_destroy(use_ctx);
        return AIM_ERR_NOMEM;
    }
    rc = aim_integrate_density_basins_flow_sampled(
        bk_ctx, &wsrc, options ? options->cp_options : NULL, options ? options->flow_options : NULL,
        max_basins, basins, &bk_rep, aim_sb_sample_sink, &col);
    aim_ctx_destroy(bk_ctx);

    const int32_t nb = bk_rep.n_basins;
    if ((rc != AIM_OK && rc != AIM_ERR_CONVERGE) || nb < 1 || nb > max_basins) {
        for (int32_t t = 0; t < n_threads; ++t) { free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin); }
        free(col.buckets); free(basins);
        free(pk_to_sb); free(sbmax_idx); free(cps); free(peaks);
        if (own_c) aim_multipole_approx_density_destroy(own_c);
        if (own_ctx) aim_ctx_destroy(use_ctx);
        return (rc == AIM_OK || rc == AIM_ERR_CONVERGE) ? AIM_ERR_CONVERGE : rc;
    }

    int32_t *basin_to_sb = (int32_t *)malloc((size_t)nb * sizeof(int32_t));
    size_t *sb_pos = (size_t *)calloc((size_t)n_sb, sizeof(size_t));
    double *sb_nelec = (double *)calloc((size_t)n_sb, sizeof(double));
    aim_sb_cloud *clouds = (aim_sb_cloud *)calloc((size_t)n_sb, sizeof(aim_sb_cloud));
    aim_mad_poisson_ctr *ptabs = NULL;
    int32_t *ctr_to_sb = (int32_t *)calloc((size_t)wfn->n_atoms, sizeof(int32_t));

    if (!basin_to_sb || !sb_pos || !sb_nelec || !clouds || !ctr_to_sb) {
        rc = AIM_ERR_NOMEM; goto cleanup_all;
    }
    for (int32_t b = 0; b < nb; ++b) {
        double bd = 1e300;
        int32_t bp = 0;
        for (int32_t j = 0; j < prep.n_peaks; ++j) {
            double dx = basins[b].attractor_xyz[0] - peaks[j].xyz[0];
            double dy = basins[b].attractor_xyz[1] - peaks[j].xyz[1];
            double dz = basins[b].attractor_xyz[2] - peaks[j].xyz[2];
            double d = dx * dx + dy * dy + dz * dz;
            if (d < bd) { bd = d; bp = j; }
        }
        basin_to_sb[b] = pk_to_sb[bp];
        sb_nelec[basin_to_sb[b]] += basins[b].N;
    }
    for (int32_t A = 0; A < wfn->n_atoms; ++A) {
        double bd = 1e300;
        int32_t bp = 0;
        for (int32_t j = 0; j < prep.n_peaks; ++j) {
            double dx = wfn->atom_xyz[3 * A + 0] - peaks[j].xyz[0];
            double dy = wfn->atom_xyz[3 * A + 1] - peaks[j].xyz[1];
            double dz = wfn->atom_xyz[3 * A + 2] - peaks[j].xyz[2];
            double d = dx * dx + dy * dy + dz * dz;
            if (d < bd) { bd = d; bp = j; }
        }
        ctr_to_sb[A] = pk_to_sb[bp];
    }

    for (int32_t t = 0; t < n_threads; ++t) {
        for (size_t i = 0; i < col.buckets[t].len; ++i) {
            int32_t b = col.buckets[t].basin[i];
            if (b >= 0 && b < nb) ++clouds[basin_to_sb[b]].n_pts;
        }
    }
    for (int32_t m = 0; m < n_sb; ++m) {
        size_t n = clouds[m].n_pts ? clouds[m].n_pts : 1u;
        clouds[m].xyz = (double *)malloc(n * 3u * sizeof(double));
        clouds[m].wts = (double *)malloc(n * sizeof(double));
        clouds[m].rapprox = (double *)malloc(n * sizeof(double));
        clouds[m].rexact = compute_pair_nodes ? (double *)malloc(n * sizeof(double)) : NULL;
        if (!clouds[m].xyz || !clouds[m].wts || !clouds[m].rapprox ||
            (compute_pair_nodes && !clouds[m].rexact)) {
            rc = AIM_ERR_NOMEM; goto cleanup_all;
        }
    }
    for (int32_t t = 0; t < n_threads; ++t) {
        for (size_t i = 0; i < col.buckets[t].len; ++i) {
            int32_t b = col.buckets[t].basin[i];
            if (b < 0 || b >= nb) continue;
            int32_t m = basin_to_sb[b];
            size_t pos = sb_pos[m]++;
            clouds[m].xyz[3u * pos + 0u] = col.buckets[t].xyz[3u * i + 0u];
            clouds[m].xyz[3u * pos + 1u] = col.buckets[t].xyz[3u * i + 1u];
            clouds[m].xyz[3u * pos + 2u] = col.buckets[t].xyz[3u * i + 2u];
            clouds[m].wts[pos] = col.buckets[t].wts[i];
        }
    }
    for (int32_t m = 0; m < n_sb; ++m) {
        if (clouds[m].n_pts > 0) {
            rc = aim_multipole_approx_density_eval(use_c, (aim_int)clouds[m].n_pts, clouds[m].xyz, 0, clouds[m].rapprox, NULL, NULL);
            if (rc != AIM_OK) goto cleanup_all;
            if (compute_pair_nodes) {
                rc = aim_eval_density_batch(use_ctx, wfn, (aim_int)clouds[m].n_pts, clouds[m].xyz, 0, 0,
                                              clouds[m].rexact, NULL, NULL, NULL, NULL, NULL);
                if (rc != AIM_OK) goto cleanup_all;
            }
            rc = aim_sb_cloud_build_cells(&clouds[m], compute_pair_nodes);
            if (rc != AIM_OK) goto cleanup_all;
        }
        if (compute_2rdm) {
            rc = aim_sb_cloud_eval_pair_modes(use_ctx, wfn, &clouds[m]);
            if (rc != AIM_OK) goto cleanup_all;
        }
    }

    if (op_kind == AIM_PAIR_OP_COULOMB) {
        rc = aim_mad_poisson_build(use_c, &ptabs);
        if (rc != AIM_OK) goto cleanup_all;
    }

    const int64_t total_pairs_wide = (int64_t)n_sb * ((int64_t)n_sb + 1) / 2;
    if (total_pairs_wide > INT32_MAX) {
        rc = AIM_ERR_RANGE;
        goto cleanup_all;
    }
    const int32_t total_pairs = (int32_t)total_pairs_wide;
    if (n_superbasin_maxima_out) *n_superbasin_maxima_out = n_sb;
    if (n_pairs_out) *n_pairs_out = total_pairs;

    int32_t pidx = 0;
    for (int32_t a = 0; a < n_sb; ++a) {
        for (int32_t b = a; b < n_sb; ++b, ++pidx) {
            if (pidx >= max_pairs || !pairs_out) continue;
            aim_superbasin_op_pair *pr = &pairs_out[pidx];
            memset(pr, 0, sizeof(*pr));
            pr->superbasin_maximum_a = a;
            pr->superbasin_maximum_b = b;
            pr->n_elec_a = sb_nelec[a];
            pr->n_elec_b = sb_nelec[b];
            pr->n_pts_a = (int64_t)clouds[a].n_pts;
            pr->n_pts_b = (int64_t)clouds[b].n_pts;

            double cp_val = 0.0;
            if (op_kind == AIM_PAIR_OP_COULOMB && ptabs) {
                double int_a = aim_sb_eval_poisson_cloud(
                    use_ctx, use_c, ptabs, ctr_to_sb, wfn->atom_xyz, wfn->n_atoms, b, &clouds[a]);
                if (a == b) {
                    cp_val = int_a;
                } else {
                    double int_b = aim_sb_eval_poisson_cloud(
                        use_ctx, use_c, ptabs, ctr_to_sb, wfn->atom_xyz, wfn->n_atoms, a, &clouds[b]);
                    cp_val = 0.5 * (int_a + int_b);
                }
            } else {
                cp_val = NAN;
            }
            pr->approx_poisson_val = cp_val;

            double cc = 0.0, ex = 0.0;
            if (clouds[a].n_nodes > 0 && clouds[b].n_nodes > 0) {
                aim_sb_pair_task tasks[256];
                size_t n_tasks = 1u;
                tasks[0].ia = 0;
                tasks[0].ib = 0;
                tasks[0].mult = 1.0;
                for (int round = 0; round < 6 && n_tasks < 128u; ++round) {
                    const size_t cur_n = n_tasks;
                    int split_any = 0;
                    for (size_t ti = 0; ti < cur_n && n_tasks + 2u < 256u; ++ti) {
                        const aim_sb_pair_task t = tasks[ti];
                        const aim_sb_kdnode *na = &clouds[a].nodes[t.ia];
                        const aim_sb_kdnode *node_b = &clouds[b].nodes[t.ib];
                        if (a == b && t.ia == t.ib) {
                            if (na->left >= 0 && na->right >= 0 && (na->end - na->begin) > 64u) {
                                tasks[ti].ia = na->left;
                                tasks[ti].ib = na->left;
                                tasks[ti].mult = 1.0;
                                tasks[n_tasks].ia = na->right;
                                tasks[n_tasks].ib = na->right;
                                tasks[n_tasks].mult = 1.0;
                                ++n_tasks;
                                tasks[n_tasks].ia = na->left;
                                tasks[n_tasks].ib = na->right;
                                tasks[n_tasks].mult = 2.0;
                                ++n_tasks;
                                split_any = 1;
                            }
                        } else {
                            const int a_int = (na->left >= 0 && na->right >= 0);
                            const int b_int = (node_b->left >= 0 && node_b->right >= 0);
                            if (a_int || b_int) {
                                const double ra = compute_pair_nodes ? fmax(na->radius_cart, na->radius_ex) : na->radius_cart;
                                const double rb = compute_pair_nodes ? fmax(node_b->radius_cart, node_b->radius_ex) : node_b->radius_cart;
                                const double min_r = ra + rb;
                                const double cdx = na->xc_cart[0] - node_b->xc_cart[0];
                                const double cdy = na->xc_cart[1] - node_b->xc_cart[1];
                                const double cdz = na->xc_cart[2] - node_b->xc_cart[2];
                                const double r12 = sqrt(cdx * cdx + cdy * cdy + cdz * cdz);
                                if (!(r12 > 1e-14 && min_r <= 0.68 * r12)) {
                                    if (a_int && (!b_int || ra >= rb)) {
                                        tasks[ti].ia = na->left;
                                        tasks[n_tasks].ia = na->right;
                                        tasks[n_tasks].ib = t.ib;
                                        tasks[n_tasks].mult = t.mult;
                                    } else {
                                        tasks[ti].ib = node_b->left;
                                        tasks[n_tasks].ia = t.ia;
                                        tasks[n_tasks].ib = node_b->right;
                                        tasks[n_tasks].mult = t.mult;
                                    }
                                    ++n_tasks;
                                    split_any = 1;
                                }
                            }
                        }
                    }
                    if (!split_any) break;
                }
                double *task_cc = (double *)calloc(n_tasks, sizeof(double));
                double *task_ex = compute_pair_nodes ? (double *)calloc(n_tasks, sizeof(double)) : NULL;
                if (!task_cc || (compute_pair_nodes && !task_ex)) {
                    free(task_cc); free(task_ex); rc = AIM_ERR_NOMEM; goto cleanup_all;
                }
                double scale_est = clouds[a].nodes[0].abs_q_cart * clouds[b].nodes[0].abs_q_cart;
                if (compute_pair_nodes) {
                    const double se = clouds[a].nodes[0].abs_q_ex * clouds[b].nodes[0].abs_q_ex;
                    if (se > scale_est) scale_est = se;
                }
                const double prune_tol = 1e-13 * scale_est;
                aim_sb_pair_job jb = {
                    (a == b) ? 1 : 0, op_kind, op_param, compute_pair_nodes, 0.68, prune_tol,
                    &clouds[a], &clouds[b], tasks, task_cc, task_ex
                };
                aim_parallel_for(use_ctx, (aim_int)n_tasks, aim_sb_pair_worker, &jb);
                for (size_t i = 0; i < n_tasks; ++i) {
                    cc += task_cc[i];
                    if (compute_pair_nodes) ex += task_ex[i];
                }
                free(task_cc);
                free(task_ex);
            }
            pr->approx_approx_val = cc;
            pr->exact_val = compute_exact ? ex : NAN;
            pr->pair_2rdm_val = compute_2rdm ? ex : NAN;
        }
    }

    if (compute_2rdm && pairs_out && max_pairs > 0) {
        aim_sb_pair_job mode_job = {0, op_kind, op_param, compute_pair_nodes, 0.68, 0.0,
                                    NULL, NULL, NULL, NULL, NULL};
        for (int32_t mode = 0; mode < wfn->n_xc_modes; ++mode) {
            for (int32_t m = 0; m < n_sb; ++m) {
                rc = aim_sb_cloud_build_mode_nodes(&clouds[m], mode);
                if (rc != AIM_OK) goto cleanup_all;
            }
            int32_t pair_idx_2rdm = 0;
            for (int32_t a = 0; a < n_sb; ++a) {
                for (int32_t b = a; b < n_sb; ++b, ++pair_idx_2rdm) {
                    if (pair_idx_2rdm >= max_pairs) continue;
                    if (clouds[a].n_nodes == 0 || clouds[b].n_nodes == 0) continue;
                    mode_job.ca = &clouds[a];
                    mode_job.cb = &clouds[b];
                    mode_job.prune_tol = 0.0;
                    double correction = 0.0;
                    aim_sb_eval_pair_mode_rec(&mode_job, mode, wfn->xc_lambdas[mode],
                                              0, 0, 1.0, a == b, &correction);
                    pairs_out[pair_idx_2rdm].pair_2rdm_val += correction;
                }
            }
        }
    }
    rc = (total_pairs > max_pairs) ? AIM_ERR_RANGE : AIM_OK;

cleanup_all:
    aim_mad_poisson_free(ptabs, wfn->n_atoms);
    if (clouds) {
        for (int32_t m = 0; m < n_sb; ++m) aim_sb_cloud_free(&clouds[m]);
        free(clouds);
    }
    free(ctr_to_sb);
    free(basin_to_sb); free(sb_pos); free(sb_nelec);
    for (int32_t t = 0; t < n_threads; ++t) { free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin); }
    free(col.buckets); free(basins);
    free(pk_to_sb); free(sbmax_idx); free(cps); free(peaks);
    if (own_c) aim_multipole_approx_density_destroy(own_c);
    if (own_ctx) aim_ctx_destroy(use_ctx);
    return rc;
}
