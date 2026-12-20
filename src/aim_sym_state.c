/*
 * aim_sym_state.c -- the shared symmetry state of a run: one certificate, per-operation residuals, one set of tolerances
 *
 * A run used to certify its symmetry group from scratch at every stage (the critical-point search, the bond paths, the
 * flow, the BIE, the AOM, ...), with a different tolerance in each, and rejected operations without saying so. The
 * driver now builds one state after the load, installs it on the context, and every stage takes its group from it
 * (aim_sym_get_*). The state records which operations the nuclear frame has, which of them the density certifies, the
 * residual of each against the tolerance it was held to, and where the tolerance came from. Nothing is symmetrized: an
 * operation the state does not certify within the reported tolerance is not used, and says why in the report.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/basin.h"
#include "aim/topology.h"

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------------------------------------------------------
 * groups
 * ------------------------------------------------------------------------------------------------------------ */

AIM_INTERNAL int32_t aim_sym_group_copy(const aim_sym_group *src, aim_sym_group *dst)
{
    if (!src || !dst || src == dst) return AIM_ERR_ARG;
    memset(dst, 0, sizeof(*dst));
    *dst = *src;
    dst->ops = NULL;
    dst->atom_perm_buf = NULL;
    const int32_t n = src->n_ops > 0 ? src->n_ops : 0;
    if (n == 0) return AIM_OK;
    dst->ops = (aim_sym_op *)calloc((size_t)n, sizeof(aim_sym_op));
    if (src->n_atoms > 0) {
        dst->atom_perm_buf = (int32_t *)calloc((size_t)n * (size_t)src->n_atoms, sizeof(int32_t));
    }
    if (!dst->ops || (src->n_atoms > 0 && !dst->atom_perm_buf)) {
        aim_sym_group_free(dst);
        return AIM_ERR_NOMEM;
    }
    for (int32_t k = 0; k < n; ++k) {
        dst->ops[k] = src->ops[k];
        dst->ops[k].atom_perm = NULL;
        if (src->n_atoms > 0 && src->ops[k].atom_perm) {
            dst->ops[k].atom_perm = dst->atom_perm_buf + (size_t)k * (size_t)src->n_atoms;
            memcpy(dst->ops[k].atom_perm, src->ops[k].atom_perm, (size_t)src->n_atoms * sizeof(int32_t));
        }
    }
    return AIM_OK;
}

static double sym_mat_diff_inf(const double A[9], const double B[9])
{
    double m = 0.0;
    for (int i = 0; i < 9; ++i) {
        const double d = fabs(A[i] - B[i]);
        if (d > m) m = d;
    }
    return m;
}

/* inverse links, centrosymmetry and the symbol of a group whose operations are in place */
static void sym_group_relink(aim_sym_group *grp)
{
    static const double negI[9] = {-1, 0, 0, 0, -1, 0, 0, 0, -1};
    grp->is_centrosym = 0;
    for (int32_t k = 0; k < grp->n_ops; ++k) {
        if (sym_mat_diff_inf(grp->ops[k].R, negI) < 1e-5) grp->is_centrosym = 1;
        const double *R = grp->ops[k].R;
        const double Rt[9] = {R[0], R[3], R[6], R[1], R[4], R[7], R[2], R[5], R[8]};
        grp->ops[k].inv_op = k;
        double best = 1e9;
        for (int32_t m = 0; m < grp->n_ops; ++m) {
            const double err = sym_mat_diff_inf(grp->ops[m].R, Rt);
            if (err < best) { best = err; grp->ops[k].inv_op = m; }
        }
    }
    aim_sym_assign_label(grp);
}

AIM_INTERNAL int32_t aim_sym_group_subset(const aim_sym_group *grp, const uint8_t *keep, aim_sym_group *out)
{
    if (!grp || !keep || !out || grp == out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    int32_t n_keep = 1;
    for (int32_t k = 1; k < grp->n_ops; ++k) n_keep += keep[k] ? 1 : 0;
    *out = *grp;
    out->ops = (aim_sym_op *)calloc((size_t)n_keep, sizeof(aim_sym_op));
    out->atom_perm_buf = (grp->n_atoms > 0)
        ? (int32_t *)calloc((size_t)n_keep * (size_t)grp->n_atoms, sizeof(int32_t)) : NULL;
    if (!out->ops || (grp->n_atoms > 0 && !out->atom_perm_buf)) {
        aim_sym_group_free(out);
        return AIM_ERR_NOMEM;
    }
    int32_t w = 0;
    for (int32_t k = 0; k < grp->n_ops; ++k) {
        if (k != 0 && !keep[k]) continue;
        out->ops[w] = grp->ops[k];
        out->ops[w].atom_perm = NULL;
        if (grp->n_atoms > 0 && grp->ops[k].atom_perm) {
            out->ops[w].atom_perm = out->atom_perm_buf + (size_t)w * (size_t)grp->n_atoms;
            memcpy(out->ops[w].atom_perm, grp->ops[k].atom_perm, (size_t)grp->n_atoms * sizeof(int32_t));
        }
        ++w;
    }
    out->n_ops = w;
    sym_group_relink(out);
    if (out->n_ops <= 1) {
        /* the identity alone is not linear or axial: the continuous group needs its finite operations */
        out->is_linear = 0;
        out->is_axial_exact = 0;
    }
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_group_trivial(
    int32_t n_atoms, const double *atom_xyz, double geom_tol, double state_tol, double site_tol, aim_sym_group *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    out->n_ops = 1;
    out->n_atoms = n_atoms > 0 ? n_atoms : 0;
    out->geom_tol = geom_tol;
    out->state_tol = state_tol;
    out->site_tol = site_tol;
    if (n_atoms > 0 && atom_xyz) {
        for (int32_t a = 0; a < n_atoms; ++a) {
            out->com[0] += atom_xyz[3 * a + 0];
            out->com[1] += atom_xyz[3 * a + 1];
            out->com[2] += atom_xyz[3 * a + 2];
        }
        out->com[0] /= (double)n_atoms;
        out->com[1] /= (double)n_atoms;
        out->com[2] /= (double)n_atoms;
    }
    out->ops = (aim_sym_op *)calloc(1u, sizeof(aim_sym_op));
    out->atom_perm_buf = (n_atoms > 0) ? (int32_t *)calloc((size_t)n_atoms, sizeof(int32_t)) : NULL;
    if (!out->ops || (n_atoms > 0 && !out->atom_perm_buf)) {
        aim_sym_group_free(out);
        return AIM_ERR_NOMEM;
    }
    out->ops[0].R[0] = out->ops[0].R[4] = out->ops[0].R[8] = 1.0;
    out->ops[0].det = 1.0;
    out->ops[0].is_identity = 1;
    out->ops[0].inv_op = 0;
    if (n_atoms > 0) {
        out->ops[0].atom_perm = out->atom_perm_buf;
        for (int32_t a = 0; a < n_atoms; ++a) out->ops[0].atom_perm[a] = a;
    }
    aim_sym_assign_label(out);
    return AIM_OK;
}

/* ---------------------------------------------------------------------------------------------------------------
 * mode, counters, tolerances
 * ------------------------------------------------------------------------------------------------------------ */

#ifdef AIM_HAVE_HDF5 /* the run drivers and their report live with the HDF5 code; without it these have no caller */
AIM_INTERNAL const char *aim_sym_mode_name(int32_t mode)
{
    return mode == AIM_SYM_MODE_REPORT ? "report" : (mode == AIM_SYM_MODE_OFF ? "off" : "auto");
}
#endif

/* The mode of the run: the driver's override (an explicit request in the project options), the --symmetry parameter,
 * then --c1, which is its alias for "off". */
AIM_INTERNAL int32_t aim_sym_mode(const aim_ctx *ctx)
{
    if (!ctx) return AIM_SYM_MODE_AUTO;
    if (ctx->sym_mode_override > 0) return ctx->sym_mode_override - 1;
    if (aim_ctx_param_is_set_key(ctx, "sym.mode")) {
        const int64_t m = aim_ctx_param_i64_or(ctx, "sym.mode", 0);
        if (m >= AIM_SYM_MODE_AUTO && m <= AIM_SYM_MODE_OFF) return (int32_t)m;
    }
    if (aim_ctx_param_is_set_key(ctx, "basin.c1_symmetry") && aim_ctx_param_i64_or(ctx, "basin.c1_symmetry", 0) != 0) {
        return AIM_SYM_MODE_OFF;
    }
    return AIM_SYM_MODE_AUTO;
}

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL void aim_sym_run_mode_set(aim_ctx *ctx, int32_t mode_or_minus1)
{
    if (!ctx) return;
    ctx->sym_mode_override = (mode_or_minus1 >= AIM_SYM_MODE_AUTO && mode_or_minus1 <= AIM_SYM_MODE_OFF)
        ? mode_or_minus1 + 1 : 0;
}
#endif

AIM_INTERNAL void aim_sym_count_certificate(const aim_ctx *ctx)
{
    if (ctx && ctx->sym_count) ctx->sym_count->n_certificates += 1;
}

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int64_t aim_sym_certificate_count(const aim_ctx *ctx)
{
    return (ctx && ctx->sym_count) ? ctx->sym_count->n_certificates : 0;
}
#endif

/* One tolerance set. The atoms are compared at sym.geom_tol. The density is compared at sym.state_tol, or, when the
 * state declares how well it is converged, at ten times that convergence if that is larger (a density that is symmetric
 * to its own convergence is not symmetric to anything tighter; the factor leaves room for the response of the density
 * to the residual and is not tuned to any molecule). The user's sym.state_tol overrides the declaration. The declared
 * fields are compared at the sym.state_tol value and never at the loosened one: a field is exact data. A site that is
 * found numerically (attractor, bond point) is compared at sym.site_tol, or at 10 x geom_tol and 100 x the density
 * tolerance, whichever is larger: the position of a critical point moves with the density residual. */
static void sym_tols_fill(double geom_tol, double field_tol, int explicit_state, double declared_conv, double site_user,
                          aim_sym_tols *out)
{
    memset(out, 0, sizeof(*out));
    if (!(geom_tol > 0.0) || !isfinite(geom_tol)) geom_tol = 1e-7;
    if (!(field_tol > 0.0) || !isfinite(field_tol)) field_tol = 1e-8;
    out->geom_tol = geom_tol;
    out->field_tol = field_tol;
    out->state_tol = field_tol;
    out->state_tol_source = explicit_state ? AIM_SYM_TOL_USER : AIM_SYM_TOL_DEFAULT;
    out->declared_conv = (declared_conv > 0.0 && isfinite(declared_conv)) ? declared_conv : 0.0;
    if (!explicit_state && out->declared_conv > 0.0 && 10.0 * out->declared_conv > field_tol) {
        out->state_tol = 10.0 * out->declared_conv;
        out->state_tol_source = AIM_SYM_TOL_DECLARED;
    }
    if (site_user > 0.0 && isfinite(site_user)) {
        out->site_tol = site_user;
        out->site_tol_user = 1;
    } else {
        const double a = 10.0 * geom_tol, b = 100.0 * out->state_tol;
        out->site_tol = a > b ? a : b;
    }
}

AIM_INTERNAL int32_t aim_sym_tolerances(const aim_ctx *ctx, double declared_conv, aim_sym_tols *out)
{
    if (!out) return AIM_ERR_ARG;
    double geom_tol = 1e-7, field_tol = 1e-8;
    int explicit_state = 0;
    double site_user = 0.0;
    if (ctx) {
        (void)aim_ctx_get_param_f64(ctx, "sym.geom_tol", &geom_tol);
        (void)aim_ctx_get_param_f64(ctx, "sym.state_tol", &field_tol);
        explicit_state = aim_ctx_param_is_set_key(ctx, "sym.state_tol") != 0;
        if (aim_ctx_param_is_set_key(ctx, "sym.site_tol")) site_user = aim_ctx_param_f64_or(ctx, "sym.site_tol", 0.0);
    }
    sym_tols_fill(geom_tol, field_tol, explicit_state, declared_conv, site_user, out);
    return AIM_OK;
}

/* ---------------------------------------------------------------------------------------------------------------
 * the identity of an object: geometry and a few density values
 * ------------------------------------------------------------------------------------------------------------ */

static uint64_t sym_fp_mix(uint64_t h, const void *p, size_t n)
{
    const unsigned char *b = (const unsigned char *)p;
    for (size_t i = 0; i < n; ++i) { h ^= (uint64_t)b[i]; h *= 1099511628211ull; }
    return h;
}

static uint64_t sym_fp_geometry(uint64_t h, int32_t n_atoms, const double *Z, const double *xyz)
{
    h = sym_fp_mix(h, &n_atoms, sizeof(n_atoms));
    if (n_atoms > 0 && Z) h = sym_fp_mix(h, Z, (size_t)n_atoms * sizeof(double));
    if (n_atoms > 0 && xyz) h = sym_fp_mix(h, xyz, 3u * (size_t)n_atoms * sizeof(double));
    return h;
}

static uint64_t sym_fingerprint_wfn(const aim_wfn *w)
{
    uint64_t h = 1469598103934665603ull;
    h = sym_fp_geometry(h, w->n_atoms, w->atomic_Z, w->atom_xyz);
    h = sym_fp_mix(h, &w->nao, sizeof(w->nao));
    h = sym_fp_mix(h, &w->n_no, sizeof(w->n_no));
    h = sym_fp_mix(h, &w->n_xc_modes, sizeof(w->n_xc_modes));
    h = sym_fp_mix(h, &w->nelec, sizeof(w->nelec));
    h = sym_fp_mix(h, &w->scf_conv, sizeof(w->scf_conv));
    h = sym_fp_mix(h, w->ext_efield, sizeof(w->ext_efield));
    h = sym_fp_mix(h, w->ext_bfield, sizeof(w->ext_bfield));
    if (w->dm1_ao && w->nao > 0) {
        const size_t n = (size_t)w->nao * (size_t)w->nao;
        const size_t step = n > 64u ? n / 64u : 1u;
        for (size_t i = 0; i < n; i += step) h = sym_fp_mix(h, &w->dm1_ao[i], sizeof(double));
    }
    double *scr = (double *)calloc((size_t)(w->nao > 0 ? w->nao : 1) * 10u + 256u, sizeof(double));
    if (scr && w->n_atoms > 0 && w->atom_xyz) {
        /* the density at three fixed points about the first atom and the centroid */
        for (int k = 0; k < 3; ++k) {
            const double x[3] = {w->atom_xyz[0] + 0.31 + 0.17 * (double)k, w->atom_xyz[1] - 0.23 + 0.11 * (double)k,
                                 w->atom_xyz[2] + 0.43 - 0.29 * (double)k};
            double rho = 0.0, g[3] = {0, 0, 0};
            aim_eval_density_point_buf(w, x, 1, scr, &rho, g, NULL, NULL, NULL, NULL);
            h = sym_fp_mix(h, &rho, sizeof(rho));
            h = sym_fp_mix(h, g, sizeof(g));
        }
    }
    free(scr);
    return h;
}

static uint64_t sym_fingerprint_4c(const aim_wfx_4c_density *d)
{
    uint64_t h = 1469598103934665603ull;
    h = sym_fp_geometry(h, d->n_atoms, d->atomic_Z, d->atom_xyz);
    h = sym_fp_mix(h, &d->n_spinors, sizeof(d->n_spinors));
    h = sym_fp_mix(h, &d->n_prims, sizeof(d->n_prims));
    h = sym_fp_mix(h, &d->electron_count, sizeof(d->electron_count));
    h = sym_fp_mix(h, &d->scf_conv, sizeof(d->scf_conv));
    h = sym_fp_mix(h, d->em_efield, sizeof(d->em_efield));
    h = sym_fp_mix(h, d->em_bfield, sizeof(d->em_bfield));
    if (d->n_atoms > 0 && d->atom_xyz) {
        for (int k = 0; k < 3; ++k) {
            const double x[3] = {d->atom_xyz[0] + 0.31 + 0.17 * (double)k, d->atom_xyz[1] - 0.23 + 0.11 * (double)k,
                                 d->atom_xyz[2] + 0.43 - 0.29 * (double)k};
            double rho = 0.0;
            if (aim_wfx_4c_density_eval_point(d, x, 0, &rho, NULL, NULL) == AIM_OK) h = sym_fp_mix(h, &rho, sizeof(rho));
        }
    }
    return h;
}

/* ---------------------------------------------------------------------------------------------------------------
 * the state
 * ------------------------------------------------------------------------------------------------------------ */

AIM_INTERNAL void aim_sym_state_free(aim_sym_state *st)
{
    if (!st) return;
    aim_sym_group_free(&st->found);
    aim_sym_group_free(&st->used);
    free(st->ops);
    free(st);
}

AIM_INTERNAL void aim_sym_state_install(aim_ctx *ctx, aim_sym_state *st)
{
    if (!ctx) { aim_sym_state_free(st); return; }
    if (ctx->sym_state != st) aim_sym_state_free(ctx->sym_state);
    ctx->sym_state = st;
}

AIM_INTERNAL void aim_sym_state_clear(aim_ctx *ctx)
{
    if (!ctx) return;
    aim_sym_state_free(ctx->sym_state);
    ctx->sym_state = NULL;
}

AIM_INTERNAL const aim_sym_state *aim_sym_state_installed(const aim_ctx *ctx)
{
    return ctx ? ctx->sym_state : NULL;
}

/* does the installed state describe this object under the tolerances that the context asks for now? */
static int sym_state_matches(const aim_ctx *ctx, const aim_sym_state *st, int32_t kind, const void *object,
                             uint64_t fingerprint, double declared_conv)
{
    if (!st || st->kind != kind || st->object != object || st->fingerprint != fingerprint) return 0;
    aim_sym_tols now;
    if (aim_sym_tolerances(ctx, declared_conv, &now) != AIM_OK) return 0;
    return now.geom_tol == st->tols.geom_tol && now.field_tol == st->tols.field_tol &&
           now.state_tol == st->tols.state_tol && now.site_tol == st->tols.site_tol;
}

/* an op of `grp` that equals R within the matrix tolerance: its index, or -1 */
static int32_t sym_find_op(const aim_sym_group *grp, const double R[9])
{
    const double tol = grp->op_tol > 0.0 ? grp->op_tol : 1e-5;
    for (int32_t k = 0; k < grp->n_ops; ++k) {
        if (sym_mat_diff_inf(grp->ops[k].R, R) < tol) return k;
    }
    return -1;
}

/* Shrink the kept set until it is a group: for every pair of kept operations the product is kept. In exact arithmetic
 * the set is closed already; at the edge of a tolerance it need not be, and the stages assume a group. Of a violating
 * pair the member with the larger badness goes (NULL: the later one). Returns the number of operations removed. */
AIM_INTERNAL int32_t aim_sym_keep_closure(const aim_sym_group *grp, uint8_t *keep, const double *badness)
{
    int32_t removed = 0;
    for (int pass = 0; pass < 256; ++pass) {
        int changed = 0;
        for (int32_t i = 1; i < grp->n_ops && !changed; ++i) {
            if (!keep[i]) continue;
            for (int32_t j = 1; j < grp->n_ops && !changed; ++j) {
                if (!keep[j]) continue;
                double P[9];
                for (int r = 0; r < 3; ++r) {
                    for (int c = 0; c < 3; ++c) {
                        P[3 * r + c] = grp->ops[i].R[3 * r + 0] * grp->ops[j].R[0 + c] +
                                       grp->ops[i].R[3 * r + 1] * grp->ops[j].R[3 + c] +
                                       grp->ops[i].R[3 * r + 2] * grp->ops[j].R[6 + c];
                    }
                }
                const int32_t m = sym_find_op(grp, P);
                if (m == 0) continue; /* the identity is always kept */
                if (m > 0 && keep[m]) continue;
                int32_t drop = j;
                if (badness && !(badness[i] < badness[j])) drop = i;
                keep[drop] = 0;
                ++removed;
                changed = 1;
            }
        }
        if (!changed) break;
    }
    return removed;
}

/* The site-local sentinel: eight points about the representative of every atom orbit, at 0.3 of its nearest-neighbour
 * distance, with the density and its gradient there against their images under every kept operation. The stencil of
 * the certificate probes the first 64 atoms and the centroid; this closes the gap for the others and for a region
 * between the stencil's radii. The points are fixed by the geometry alone, so the sentinel does not depend on the
 * critical points, which are found later. */
static int32_t sym_sentinel_wfn(const aim_wfn *wfn, const aim_sym_group *found, const aim_sym_tols *tols,
                                uint8_t *keep, aim_sym_op_report *rep)
{
    const int32_t nat = wfn->n_atoms;
    if (nat < 2 || found->n_ops <= 1) return AIM_OK;
    static const double dirs[8][3] = {
        { 0.71342189,  0.48219531,  0.50824792}, {-0.54192837,  0.76184215, -0.35484102},
        { 0.31827461, -0.84192734,  0.43572891}, {-0.82193451, -0.38271492,  0.42189573},
        { 0.41298374,  0.34182756, -0.84426191}, {-0.27182818, -0.51928374, -0.81021754},
        { 0.62831853, -0.61803399,  0.47360680}, {-0.35355339,  0.17320508,  0.91923882}
    };
    aim_sym_orbits orb;
    if (aim_sym_build_orbits(found, nat, wfn->atom_xyz, 10.0 * tols->geom_tol, &orb) != AIM_OK) return AIM_ERR_NOMEM;
    double *scr = (double *)calloc((size_t)(wfn->nao > 0 ? wfn->nao : 1) * 10u + 256u, sizeof(double));
    if (!scr) { aim_sym_orbits_free(&orb); return AIM_ERR_NOMEM; }
    int32_t rc = AIM_OK;
    for (int32_t o = 0; o < orb.n_orbits && rc == AIM_OK; ++o) {
        const int32_t a = orb.rep_sites[o];
        double dnn = 1e30;
        for (int32_t b = 0; b < nat; ++b) {
            if (b == a) continue;
            const double dx = wfn->atom_xyz[3 * a + 0] - wfn->atom_xyz[3 * b + 0];
            const double dy = wfn->atom_xyz[3 * a + 1] - wfn->atom_xyz[3 * b + 1];
            const double dz = wfn->atom_xyz[3 * a + 2] - wfn->atom_xyz[3 * b + 2];
            const double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < dnn) dnn = d;
        }
        double radius = 0.3 * dnn;
        if (radius < 0.05) radius = 0.05;
        if (radius > 1.0) radius = 1.0;
        double p[8][3], rho0[8], g0[8][3];
        for (int i = 0; i < 8; ++i) {
            for (int k = 0; k < 3; ++k) p[i][k] = wfn->atom_xyz[3 * a + k] + radius * dirs[i][k];
            aim_eval_density_point_buf(wfn, p[i], 1, scr, &rho0[i], g0[i], NULL, NULL, NULL, NULL);
        }
        for (int32_t k = 1; k < found->n_ops; ++k) {
            if (!keep[k]) continue;
            const aim_sym_op *op = &found->ops[k];
            double worst = 0.0, w_rho = 0.0, w_grad = 0.0;
            for (int i = 0; i < 8; ++i) {
                double q[3], rho1 = 0.0, g1[3] = {0, 0, 0}, Rg[3];
                aim_sym_apply_point(op, found->com, p[i], q);
                aim_eval_density_point_buf(wfn, q, 1, scr, &rho1, g1, NULL, NULL, NULL, NULL);
                aim_sym_apply_vec(op, g0[i], Rg);
                const double d_rho = fabs(rho1 - rho0[i]);
                const double s_rho = 1.0 + fabs(rho0[i]);
                const double gn = sqrt(g0[i][0] * g0[i][0] + g0[i][1] * g0[i][1] + g0[i][2] * g0[i][2]);
                const double d_g = sqrt((g1[0] - Rg[0]) * (g1[0] - Rg[0]) + (g1[1] - Rg[1]) * (g1[1] - Rg[1]) +
                                        (g1[2] - Rg[2]) * (g1[2] - Rg[2]));
                const double r1 = isfinite(d_rho) ? d_rho / (tols->state_tol * s_rho) : INFINITY;
                const double r2 = isfinite(d_g) ? d_g / (tols->state_tol * 10.0 * (1.0 + gn)) : INFINITY;
                if (r1 > worst) worst = r1;
                if (r2 > worst) worst = r2;
                if (d_rho / s_rho > w_rho) w_rho = d_rho / s_rho;
                if (d_g / (1.0 + gn) > w_grad) w_grad = d_g / (1.0 + gn);
            }
            if (w_rho > rep[k].res_rho) rep[k].res_rho = w_rho;
            if (w_grad > rep[k].res_grad) rep[k].res_grad = w_grad;
            if (worst > rep[k].ratio) { rep[k].ratio = worst; rep[k].worst_obs = AIM_SYM_OBS_SENTINEL; }
            if (worst > 1.0) {
                keep[k] = 0;
                rep[k].kept = 0;
                rep[k].near_miss = (worst <= 1e3);
            }
        }
    }
    free(scr);
    aim_sym_orbits_free(&orb);
    return rc;
}

static void sym_build_summary(aim_sym_state *st);

/* A stage found that the sites it works with (attractors, the centres of a partition) do not close under all of the
 * certified operations at the site tolerance and used the subgroup that does. The run's state records it, so that the
 * report says which operations the stage did not use and by how far. */
AIM_INTERNAL void aim_sym_state_note_site_closure(
    const aim_ctx *ctx, const char *stage, int32_t n_before, int32_t n_after, double worst_dev, double site_tol)
{
    aim_sym_state *st = ctx ? ctx->sym_state : NULL;
    if (!st || n_after >= n_before) return;
    const char *name = stage ? stage : "?";
    for (int32_t i = 0; i < st->n_site_notes; ++i) { /* a stage that runs again reports once: the larger miss */
        aim_sym_site_note *nt = &st->site_notes[i];
        if (strncmp(nt->stage, name, sizeof(nt->stage) - 1u) != 0) continue;
        if (worst_dev > nt->worst_dev) nt->worst_dev = worst_dev;
        if (n_after < nt->n_after) nt->n_after = n_after;
        sym_build_summary(st);
        return;
    }
    if (st->n_site_notes >= 4) return;
    aim_sym_site_note *nt = &st->site_notes[st->n_site_notes++];
    snprintf(nt->stage, sizeof(nt->stage), "%s", name);
    nt->n_before = n_before;
    nt->n_after = n_after;
    nt->worst_dev = worst_dev;
    nt->site_tol = site_tol;
    sym_build_summary(st);
}

/* A basin's wedge was reduced: streams along the images of a direction under the operations of its stabilizer did not agree.
 * Recorded as a site note with a negative tolerance, which the summary words as a relative disagreement. */
AIM_INTERNAL void aim_sym_state_note_wedge(const aim_ctx *ctx, int32_t n_before, int32_t n_after, double worst_rel)
{
    aim_sym_state *st = ctx ? ctx->sym_state : NULL;
    if (!st || n_after >= n_before) return;
    for (int32_t i = 0; i < st->n_site_notes; ++i) {
        aim_sym_site_note *nt = &st->site_notes[i];
        if (nt->site_tol >= 0.0 || strcmp(nt->stage, "flow wedge") != 0) continue;
        if (worst_rel > nt->worst_dev) nt->worst_dev = worst_rel;
        if (n_after < nt->n_after) nt->n_after = n_after;
        sym_build_summary(st);
        return;
    }
    if (st->n_site_notes >= 4) return;
    aim_sym_site_note *nt = &st->site_notes[st->n_site_notes++];
    snprintf(nt->stage, sizeof(nt->stage), "flow wedge");
    nt->n_before = n_before;
    nt->n_after = n_after;
    nt->worst_dev = worst_rel;
    nt->site_tol = -1.0;
    sym_build_summary(st);
}

AIM_INTERNAL void aim_sym_state_note_text(const aim_ctx *ctx, const char *stage, const char *text)
{
    aim_sym_state *st = ctx ? ctx->sym_state : NULL;
    if (!st || !text || !text[0]) return;
    const char *name = stage ? stage : "?";
    for (int32_t i = 0; i < st->n_site_notes; ++i) {
        aim_sym_site_note *nt = &st->site_notes[i];
        if (strncmp(nt->stage, name, sizeof(nt->stage) - 1u) != 0) continue;
        snprintf(nt->text, sizeof(nt->text), "%s", text);
        sym_build_summary(st);
        return;
    }
    if (st->n_site_notes >= 4) return;
    aim_sym_site_note *nt = &st->site_notes[st->n_site_notes++];
    memset(nt, 0, sizeof(*nt));
    snprintf(nt->stage, sizeof(nt->stage), "%s", name);
    snprintf(nt->text, sizeof(nt->text), "%s", text);
    sym_build_summary(st);
}

/* The operations of grp that take the given sites onto the sites within grp->site_tol (every image of a site is a
 * site, and no two share one), closed to a group, replace grp. A stage that builds or merges its points with the
 * operations calls this on the sites that it starts from: an operation that the state certifies at the tolerance of
 * its density but that moves one of the stage's sites by more than the site tolerance would otherwise make a second
 * point of the image of a point. The state records the operations that were left out. */
AIM_INTERNAL int32_t aim_sym_group_filter_sites(
    const aim_ctx *ctx, aim_sym_group *grp, int32_t n_sites, const double *xyz, const char *stage)
{
    if (!grp || grp->n_ops <= 1 || n_sites < 1 || !xyz || grp->n_ops > AIM_SYM_MAX_OPS) return AIM_OK;
    const double tol = grp->site_tol > 0.0 ? grp->site_tol : (grp->geom_tol > 0.0 ? 10.0 * grp->geom_tol : 1e-5);
    uint8_t keep[AIM_SYM_MAX_OPS];
    double dev[AIM_SYM_MAX_OPS];
    uint8_t *used = (uint8_t *)malloc((size_t)n_sites);
    if (!used) return AIM_ERR_NOMEM;
    memset(keep, 0, sizeof(keep));
    keep[0] = 1;
    dev[0] = 0.0;
    int32_t n_bad = 0;
    for (int32_t op = 1; op < grp->n_ops; ++op) {
        memset(used, 0, (size_t)n_sites);
        double worst = 0.0;
        int ok = 1;
        for (int32_t c = 0; c < n_sites; ++c) {
            double img[3];
            aim_sym_apply_point(&grp->ops[op], grp->com, &xyz[3 * c], img);
            int32_t best = -1;
            double best_d = INFINITY;
            for (int32_t j = 0; j < n_sites; ++j) {
                const double dx = img[0] - xyz[3 * j + 0], dy = img[1] - xyz[3 * j + 1], dz = img[2] - xyz[3 * j + 2];
                const double d = sqrt(dx * dx + dy * dy + dz * dz);
                if (d < best_d) { best_d = d; best = j; }
            }
            if (best_d > worst) worst = best_d;
            if (best < 0 || best_d > tol || used[best]) ok = 0;
            else used[best] = 1;
        }
        keep[op] = (uint8_t)(ok ? 1 : 0);
        dev[op] = worst;
        if (!ok) ++n_bad;
    }
    free(used);
    if (n_bad == 0) return AIM_OK;
    (void)aim_sym_keep_closure(grp, keep, dev);
    double worst_dev = 0.0;
    int32_t n_kept = 0;
    for (int32_t op = 0; op < grp->n_ops; ++op) {
        if (keep[op]) ++n_kept;
        else if (dev[op] > worst_dev) worst_dev = dev[op];
    }
    aim_sym_group sub;
    const int32_t rc = aim_sym_group_subset(grp, keep, &sub);
    if (rc != AIM_OK) return rc;
    const int32_t n_before = grp->n_ops;
    aim_sym_group_free(grp);
    *grp = sub;
    grp->site_tol = tol;
    aim_sym_state_note_site_closure(ctx, stage, n_before, n_kept, worst_dev, tol);
    return AIM_OK;
}

static const char *sym_obs_name(int32_t obs)
{
    static const char *const names[AIM_SYM_N_OBS] = {"frame", "rho", "grad rho", "Hessian", "G", "K", "current", "spin",
                                                     "rho1", "pair density", "site sentinel", "orbital leakage",
                                                     "orbital occupations"};
    return (obs >= 0 && obs < AIM_SYM_N_OBS) ? names[obs] : "?";
}

/* append to a line of fixed capacity: what does not fit is cut, never written past the end */
static void sym_catf(char *b, size_t cap, size_t *n, const char *fmt, ...)
{
    if (*n + 1 >= cap) return;
    va_list ap;
    va_start(ap, fmt);
    const int w = vsnprintf(b + *n, cap - *n, fmt, ap);
    va_end(ap);
    if (w > 0) *n += ((size_t)w < cap - *n) ? (size_t)w : cap - *n - 1;
}

static void sym_build_summary(aim_sym_state *st)
{
    char *b = st->summary;
    const size_t cap = sizeof(st->summary);
    size_t n = 0;
    const char *cert = st->certificate_kind == AIM_SYM_CERT_ORBITAL ? "orbital"
                     : (st->certificate_kind == AIM_SYM_CERT_SAMPLING ? "sampling" : "geometry");
    sym_catf(b, cap, &n, "%s, %d of %d operations used",
             st->used.schoenflies, (int)st->n_used, (int)st->n_found);
    if (st->n_used != st->n_found) sym_catf(b, cap, &n, " (the frame has %s)", st->found.schoenflies);
    sym_catf(b, cap, &n, "; certificate %s%s", cert, st->sentinel ? " with site sentinel" : "");
    if (st->certificate_kind == AIM_SYM_CERT_ORBITAL && st->kind == AIM_SYM_KIND_4C) {
        sym_catf(b, cap, &n, " (the occupied spinors map onto themselves under the SU(2) lift of each "
                 "operation, the small component with its parity)");
    } else if (st->certificate_kind == AIM_SYM_CERT_ORBITAL) {
        sym_catf(b, cap, &n, " (the occupied orbitals of each spin map onto themselves)");
    } else if (st->orbital_why[0]) {
        sym_catf(b, cap, &n, " (no orbital proof: %s)", st->orbital_why);
    }
    if (st->tols.state_tol_source == AIM_SYM_TOL_DECLARED) {
        sym_catf(b, cap, &n, "; state tolerance %.1e (10 x the SCF convergence %.1e that the state declares)",
             st->tols.state_tol, st->tols.declared_conv);
    } else if (st->tols.state_tol_source == AIM_SYM_TOL_USER) {
        sym_catf(b, cap, &n, "; state tolerance %.1e (set by --sym-state-tol)", st->tols.state_tol);
    } else {
        sym_catf(b, cap, &n, "; state tolerance %.1e (default, no SCF convergence declared)",
             st->tols.state_tol);
    }
    sym_catf(b, cap, &n, ", geometry %.1e bohr, sites %.1e bohr", st->tols.geom_tol, st->tols.site_tol);
    if (st->residuals && st->n_used > 1) {
        sym_catf(b, cap, &n, "; worst certified residual %.2g of its tolerance", st->worst_kept_ratio);
    }
    if (st->n_rejected > 0) {
        if (st->residuals && st->certificate_kind == AIM_SYM_CERT_ORBITAL) {
            sym_catf(b, cap, &n,
                     "; %d rejected, worst residual %.1e in the leakage of the occupied space (|U^T U - 1| "
                     "%.1e) and %.1e in the commutator with the occupations (largest over tolerance %.3g, in "
                     "%s)", (int)st->n_rejected, st->worst_rejected_leak, st->worst_rejected_unitary,
                     st->worst_rejected_occupation, st->worst_rejected_ratio,
                     sym_obs_name(st->worst_rejected_obs));
            if (st->notice_n_window > 0 && st->notice_tol > 0.0) {
                sym_catf(b, cap, &n, "; --sym-state-tol %.1e certifies %s (%d operations)", st->notice_tol,
                         st->notice_group, (int)st->notice_n_used);
            }
        } else if (st->residuals) {
            sym_catf(b, cap, &n,
                     "; %d rejected, worst residual %.1e in rho and %.1e in grad rho (largest over tolerance "
                     "%.3g, in %s)", (int)st->n_rejected, st->worst_rejected_rho, st->worst_rejected_grad,
                     st->worst_rejected_ratio, sym_obs_name(st->worst_rejected_obs));
            if (st->notice_n_window > 0 && st->notice_tol > 0.0) {
                sym_catf(b, cap, &n, "; --sym-state-tol %.1e certifies %s (%d operations)", st->notice_tol,
                         st->notice_group, (int)st->notice_n_used);
            }
        } else {
            sym_catf(b, cap, &n, "; %d rejected (the certificate of this state is pass/fail only)",
                 (int)st->n_rejected);
        }
    }
    if (st->n_antiunitary > 0) {
        sym_catf(b, cap, &n, "; %d operations hold only with time reversal (not evaluated)",
             (int)st->n_antiunitary);
    }
    if (st->hamiltonian_pv) {
        sym_catf(b, cap, &n, "; parity-violating Hamiltonian: improper operations removed");
    }
    if (st->closure_repaired) sym_catf(b, cap, &n, "; the certified set was reduced to a group");
    for (int32_t i = 0; i < st->n_site_notes && n + 1 < cap; ++i) {
        const aim_sym_site_note *nt = &st->site_notes[i];
        if (nt->text[0]) {
            n += (size_t)snprintf(b + n, cap - n, "; %s: %s", nt->stage, nt->text);
            continue;
        }
        if (nt->site_tol < 0.0) {
            sym_catf(b, cap, &n, "; %s: streams along the images of a direction under %d of %d operations of a "
                 "site's stabilizer disagree (relative, up to %.2g) and a subgroup is used there",
                 nt->stage, (int)(nt->n_before - nt->n_after), (int)nt->n_before, nt->worst_dev);
        } else {
            sym_catf(b, cap, &n, "; %s: %d of %d operations take the sites onto sites within %.1e bohr "
                 "(the others miss by up to %.2g bohr) and only those are used",
                 nt->stage, (int)nt->n_after, (int)nt->n_before, nt->site_tol, nt->worst_dev);
        }
    }
    (void)n;
}

static void sym_note(aim_sym_state *st, const char *text)
{
    const size_t used = strlen(st->not_evaluated);
    if (used + 3u >= sizeof(st->not_evaluated)) return;
    snprintf(st->not_evaluated + used, sizeof(st->not_evaluated) - used, "%s%s", used ? "; " : "", text);
}

/* operations of the frame without the field B that reverse it: det(R) R B = -B (time reversal would restore them) */
static int32_t sym_count_antiunitary(const double *Z, const double *masses, const double *efield, const double *bfield,
                                     int32_t nat, const double *xyz, const aim_sym_tols *t)
{
    if (!bfield) return 0;
    const double nb = sqrt(bfield[0] * bfield[0] + bfield[1] * bfield[1] + bfield[2] * bfield[2]);
    if (!(nb > 1e-12)) return 0;
    aim_sym_group g0;
    if (aim_sym_detect_atoms(Z, masses, efield, NULL, nat, xyz, t->geom_tol, t->field_tol, &g0) != AIM_OK) return 0;
    int32_t n = 0;
    for (int32_t k = 1; k < g0.n_ops; ++k) {
        double Rb[3];
        aim_sym_apply_axial_vec(&g0.ops[k], bfield, Rb);
        const double dm = sqrt((Rb[0] + bfield[0]) * (Rb[0] + bfield[0]) + (Rb[1] + bfield[1]) * (Rb[1] + bfield[1]) +
                               (Rb[2] + bfield[2]) * (Rb[2] + bfield[2]));
        const double dp = sqrt((Rb[0] - bfield[0]) * (Rb[0] - bfield[0]) + (Rb[1] - bfield[1]) * (Rb[1] - bfield[1]) +
                               (Rb[2] - bfield[2]) * (Rb[2] - bfield[2]));
        if (dm <= t->field_tol * (1.0 + nb) && dp > t->field_tol * (1.0 + nb)) ++n;
    }
    aim_sym_group_free(&g0);
    return n;
}

static void sym_state_finish(aim_sym_state *st, const aim_sym_op_report *rep, const uint8_t *keep)
{
    st->n_found = st->found.n_ops;
    st->n_used = st->used.n_ops;
    st->n_rejected = 0;
    st->n_near_miss = 0;
    st->worst_rejected_ratio = st->worst_rejected_rho = st->worst_rejected_grad = st->worst_kept_ratio = 0.0;
    st->worst_rejected_leak = st->worst_rejected_unitary = st->worst_rejected_occupation = 0.0;
    for (int32_t k = 1; k < st->n_found; ++k) {
        if (keep[k]) {
            if (isfinite(rep[k].ratio) && rep[k].ratio > st->worst_kept_ratio) st->worst_kept_ratio = rep[k].ratio;
        } else {
            ++st->n_rejected;
            if (rep[k].near_miss) ++st->n_near_miss;
            if (rep[k].ratio > st->worst_rejected_ratio) {
                st->worst_rejected_ratio = rep[k].ratio;
                st->worst_rejected_obs = rep[k].worst_obs;
            }
            if (rep[k].res_rho > st->worst_rejected_rho) st->worst_rejected_rho = rep[k].res_rho;
            if (rep[k].res_grad > st->worst_rejected_grad) st->worst_rejected_grad = rep[k].res_grad;
            if (rep[k].res_leak > st->worst_rejected_leak) st->worst_rejected_leak = rep[k].res_leak;
            if (rep[k].res_unitary > st->worst_rejected_unitary) st->worst_rejected_unitary = rep[k].res_unitary;
            if (rep[k].res_occupation > st->worst_rejected_occupation) st->worst_rejected_occupation = rep[k].res_occupation;
        }
    }
    st->found.site_tol = st->tols.site_tol;
    st->used.site_tol = st->tols.site_tol;
    st->used.state_tol = st->tols.state_tol;
    sym_build_summary(st);
}

/* the state of a wavefunction at the tolerances given; the context only counts the certificate (NULL: not counted) */
static int32_t sym_state_build_wfn_at(const aim_ctx *ctx, const aim_wfn *wfn, const aim_sym_tols *tols, aim_sym_state **out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!wfn) return AIM_ERR_ARG;
    aim_sym_state *st = (aim_sym_state *)calloc(1u, sizeof(*st));
    aim_sym_op_report *rep = (aim_sym_op_report *)calloc(AIM_SYM_MAX_OPS, sizeof(*rep));
    if (!st || !rep) { free(st); free(rep); return AIM_ERR_NOMEM; }
    st->kind = AIM_SYM_KIND_WFN;
    st->object = wfn;
    st->n_atoms = wfn->n_atoms;
    st->tols = *tols;
    st->fingerprint = sym_fingerprint_wfn(wfn);
    st->certificate_kind = AIM_SYM_CERT_SAMPLING;
    st->residuals = 1;
    st->sentinel = 1;

    /* where the orbitals exist the proof is the representation matrix of each operation on the occupied space
     * (aim_sym_orbital.c); the sampling stencil is for the states it does not cover, and the state says which */
    int32_t rc = aim_sym_certify_wfn_orbital(wfn, st->tols.geom_tol, st->tols.field_tol, st->tols.state_tol, &st->found,
                                             rep, st->orbital_why, sizeof(st->orbital_why));
    if (rc == AIM_OK) {
        st->certificate_kind = AIM_SYM_CERT_ORBITAL;
        st->sentinel = 0;
    } else if (rc == AIM_ERR_UNSUPPORTED) {
        rc = aim_sym_certify_wfn(wfn, st->tols.geom_tol, st->tols.field_tol, st->tols.state_tol, &st->found, rep);
    }
    if (rc != AIM_OK) { aim_sym_state_free(st); free(rep); return rc; }
    aim_sym_count_certificate(ctx);
    st->certificates = 1;
    uint8_t keep[AIM_SYM_MAX_OPS];
    memset(keep, 0, sizeof(keep));
    for (int32_t k = 0; k < st->found.n_ops; ++k) keep[k] = (uint8_t)(rep[k].kept != 0);
    keep[0] = 1;
#ifdef FE_TONEAREST
    if (fegetround() != FE_TONEAREST) sym_note(st, "rounding mode is not to-nearest: no operation certified");
#endif
    if (st->found.n_ops > 1) {
        if (st->certificate_kind != AIM_SYM_CERT_ORBITAL) {
            rc = sym_sentinel_wfn(wfn, &st->found, &st->tols, keep, rep);
            if (rc != AIM_OK) { aim_sym_state_free(st); free(rep); return rc; }
        }
        double bad[AIM_SYM_MAX_OPS];
        for (int32_t k = 0; k < st->found.n_ops; ++k) bad[k] = isfinite(rep[k].ratio) ? rep[k].ratio : 0.0;
        if (aim_sym_keep_closure(&st->found, keep, bad) > 0) {
            st->closure_repaired = 1;
            for (int32_t k = 1; k < st->found.n_ops; ++k) {
                if (!keep[k] && rep[k].kept) { rep[k].kept = 0; rep[k].near_miss = (rep[k].ratio <= 1e3); }
            }
        }
    }
    st->n_antiunitary = sym_count_antiunitary(wfn->atomic_Z, NULL, wfn->ext_efield, wfn->ext_bfield, wfn->n_atoms,
                                              wfn->atom_xyz, &st->tols);
    if (st->n_antiunitary > 0) sym_note(st, "time-reversal operations (B reverses) are not used");
    sym_note(st, "spinor double-group and time-reversal symmetry, and parity-violating terms, are not part of this certificate");
    sym_note(st, "external point charges and embedding that are not listed as centres are not visible in the metadata");
    rc = aim_sym_group_subset(&st->found, keep, &st->used);
    if (rc != AIM_OK) { aim_sym_state_free(st); free(rep); return rc; }
    st->ops = rep;
    rep = NULL;
    sym_state_finish(st, st->ops, keep);
    *out = st;
    free(rep);
    return AIM_OK;
}

/* The tolerance that admits operations whose residual is ratio times the one in use, as the user would type it: two
 * significant digits, rounded up, with one percent to spare, so that --sym-state-tol of the text certifies them. */
static double sym_notice_tolerance(double tol, double ratio)
{
    const double need = tol * ratio * 1.01;
    if (!(need > 0.0) || !isfinite(need)) return 0.0;
    const double step = pow(10.0, floor(log10(need)) - 1.0);
    char buf[32];
    snprintf(buf, sizeof(buf), "%.1e", ceil(need / step) * step);
    return strtod(buf, NULL);
}

static void sym_notice_clear(aim_sym_state *st)
{
    st->notice_n_window = st->notice_n_used = 0;
    st->notice_ratio = st->notice_rho = st->notice_grad = st->notice_tol = 0.0;
    st->notice_group[0] = '\0';
    st->notice[0] = '\0';
}

/* The certified group is a proper subgroup of the group of the nuclear frame, and some of the operations that it left
 * out miss their tolerance by less than a factor AIM_SYM_NOTICE_RATIO: a density that is symmetric to the SCF residual
 * of the host that wrote it and not to the default tolerance (a state that declares no convergence) loses the
 * operations the frame has, and the run goes on with a smaller group without anyone seeing why. The state is certified
 * again at the tolerance that admits them (the way the user would set it: sym.state_tol, two digits, rounded up), and
 * the notice says which group that gives. The residuals of the first certificate are not the whole story: an operation
 * that the sampling test passes at the larger tolerance can fail the site sentinel there, which was not evaluated for it
 * before, so the tolerance is raised again to what the operations still rejected need, up to the window, and the notice
 * names the largest group found and the smallest tolerance of the search that gave it. Nothing is symmetrized, and
 * nothing is changed: the run keeps the group it certified. */
static void sym_state_notice(const aim_ctx *ctx, const aim_wfn *wfn, aim_sym_state *st)
{
    sym_notice_clear(st);
    if (!wfn || !st->residuals || !st->ops || st->n_used >= st->n_found) return;
    for (int32_t k = 1; k < st->n_found; ++k) {
        const aim_sym_op_report *r = &st->ops[k];
        if (r->kept || r->lower_bound || !isfinite(r->ratio) || !(r->ratio > 1.0) || r->ratio > AIM_SYM_NOTICE_RATIO) continue;
        ++st->notice_n_window;
        if (r->ratio > st->notice_ratio) st->notice_ratio = r->ratio;
        /* the two residuals the notice names: rho and grad rho for the sampling certificate; the leakage of the occupied space and
         * its commutator with the occupations for the orbital one */
        const double res_a = st->certificate_kind == AIM_SYM_CERT_ORBITAL ? r->res_leak : r->res_rho;
        const double res_b = st->certificate_kind == AIM_SYM_CERT_ORBITAL ? r->res_occupation : r->res_grad;
        if (res_a > st->notice_rho) st->notice_rho = res_a;
        if (res_b > st->notice_grad) st->notice_grad = res_b;
    }
    if (st->notice_n_window == 0) return;
    const double window_tol = AIM_SYM_NOTICE_RATIO * st->tols.state_tol;
    const double max_tol = window_tol < 1e-3 ? window_tol : 1e-3; /* 1e-3 is the largest sym.state_tol */
    double tol = sym_notice_tolerance(st->tols.state_tol, st->notice_ratio);
    int32_t best_n = st->n_used;
    double best_tol = 0.0;
    char best_group[sizeof(st->notice_group)] = "";
    for (int it = 0; it < 6 && tol > st->tols.state_tol && tol <= max_tol; ++it) {
        aim_sym_tols again;
        aim_sym_state *trial = NULL;
        sym_tols_fill(st->tols.geom_tol, tol, 1, st->tols.declared_conv, st->tols.site_tol_user ? st->tols.site_tol : 0.0, &again);
        if (sym_state_build_wfn_at(NULL, wfn, &again, &trial) != AIM_OK || !trial) break;
        if (trial->n_used > best_n) {
            best_n = trial->n_used;
            best_tol = tol;
            snprintf(best_group, sizeof(best_group), "%s", trial->used.schoenflies);
        }
        double need = 0.0; /* what the operations still rejected within the window ask of the tolerance, as a ratio */
        if (trial->ops && trial->n_used < st->n_found) {
            for (int32_t k = 1; k < trial->n_found; ++k) {
                const aim_sym_op_report *r = &trial->ops[k];
                if (r->kept || r->lower_bound || !isfinite(r->ratio) || !(r->ratio > 1.0) || tol * r->ratio > max_tol) continue;
                if (r->ratio > need) need = r->ratio;
            }
        }
        aim_sym_state_free(trial);
        if (best_n == st->n_found || !(need > 1.0)) break;
        tol = sym_notice_tolerance(tol, need);
    }
    if (!(best_tol > 0.0)) { sym_notice_clear(st); return; }
    st->notice_tol = best_tol;
    st->notice_n_used = best_n;
    snprintf(st->notice_group, sizeof(st->notice_group), "%s", best_group);

    char *b = st->notice;
    const size_t cap = sizeof(st->notice);
    size_t n = 0;
    sym_catf(b, cap, &n, "the nuclear frame has group %s (%d operations) but the state is certified for %s (%d); "
             "%d of the %d rejected operations miss the tolerance %.1e by at most a factor %.3g (residual up to %.1e in %s and "
             "%.1e in %s)", st->found.schoenflies, (int)st->n_found, st->used.schoenflies, (int)st->n_used,
             (int)st->notice_n_window, (int)st->n_rejected, st->tols.state_tol, st->notice_ratio, st->notice_rho,
             st->certificate_kind == AIM_SYM_CERT_ORBITAL ? "the leakage of the occupied space" : "rho", st->notice_grad,
             st->certificate_kind == AIM_SYM_CERT_ORBITAL ? "the commutator with the occupations" : "grad rho");
    if (st->tols.state_tol_source == AIM_SYM_TOL_DECLARED) {
        sym_catf(b, cap, &n, "; the tolerance is ten times the SCF convergence %.1e that the state declares", st->tols.declared_conv);
    } else if (st->tols.state_tol_source == AIM_SYM_TOL_USER) {
        sym_catf(b, cap, &n, "; the tolerance was set by --sym-state-tol");
    } else {
        sym_catf(b, cap, &n, "; the host declares no SCF convergence, so the default tolerance applies");
    }
    sym_catf(b, cap, &n, "; --sym-state-tol %.1e certifies %s (%d operations)", st->notice_tol, st->notice_group,
             (int)st->notice_n_used);
    /* a report run computes in C1 whatever it certifies */
    if (aim_sym_mode(ctx) == AIM_SYM_MODE_AUTO) sym_catf(b, cap, &n, ", and the run then uses that group");
}

AIM_INTERNAL int32_t aim_sym_state_build_wfn(const aim_ctx *ctx, const aim_wfn *wfn, aim_sym_state **out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!wfn) return AIM_ERR_ARG;
    aim_sym_tols tols;
    (void)aim_sym_tolerances(ctx, wfn->scf_conv, &tols);
    const int32_t rc = sym_state_build_wfn_at(ctx, wfn, &tols, out);
    if (rc == AIM_OK && *out) {
        sym_state_notice(ctx, wfn, *out);
        sym_build_summary(*out);
    }
    return rc;
}

AIM_INTERNAL int32_t aim_sym_state_build_4c(const aim_ctx *ctx, const aim_wfx_4c_density *density, aim_sym_state **out)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!density) return AIM_ERR_ARG;
    aim_sym_state *st = (aim_sym_state *)calloc(1u, sizeof(*st));
    aim_sym_op_report *rep = (aim_sym_op_report *)calloc(AIM_SYM_MAX_OPS, sizeof(*rep));
    if (!st || !rep) { free(st); free(rep); return AIM_ERR_NOMEM; }
    st->kind = AIM_SYM_KIND_4C;
    st->object = density;
    st->n_atoms = density->n_atoms;
    (void)aim_sym_tolerances(ctx, density->scf_conv, &st->tols);
    st->fingerprint = sym_fingerprint_4c(density);
    st->certificate_kind = AIM_SYM_CERT_SAMPLING;
    st->residuals = 0;
    st->sentinel = 0;
    /* where the spinors and the 1-RDM are the state, the proof is the representation matrix of each operation on the occupied
     * spinors (SU(2) on the spin of both components, the parity of the small one; aim_sym_orbital.c); the stencil of
     * aim_sym_detect_4c is for the states that does not cover (a correlated pair density, a basis that is not on shells) */
    int32_t rc = aim_sym_certify_4c_orbital(density, st->tols.geom_tol, st->tols.field_tol, st->tols.state_tol, &st->found, rep,
                                            st->orbital_why, sizeof(st->orbital_why));
    uint8_t keep[AIM_SYM_MAX_OPS];
    memset(keep, 0, sizeof(keep));
    keep[0] = 1;
    if (rc == AIM_OK) {
        st->certificate_kind = AIM_SYM_CERT_ORBITAL;
        st->residuals = 1;
        aim_sym_count_certificate(ctx);
        st->certificates = 1;
        for (int32_t k = 0; k < st->found.n_ops; ++k) keep[k] = (uint8_t)(rep[k].kept != 0);
        keep[0] = 1;
    } else if (rc == AIM_ERR_UNSUPPORTED) {
        rc = aim_sym_detect_atoms(density->atomic_Z, density->nuclear_zeta, density->em_efield, density->em_bfield,
                                  density->n_atoms, density->atom_xyz, st->tols.geom_tol, st->tols.field_tol, &st->found);
        if (rc != AIM_OK) { aim_sym_state_free(st); free(rep); return rc; }
        aim_sym_group cert;
        rc = aim_sym_detect_4c(ctx, density, &cert);
        if (rc != AIM_OK) { aim_sym_state_free(st); free(rep); return rc; }
        aim_sym_count_certificate(ctx);
        st->certificates = 1;
        for (int32_t k = 0; k < st->found.n_ops; ++k) {
            memset(&rep[k], 0, sizeof(rep[k]));
            rep[k].found_index = k;
            rep[k].ratio = NAN;
            rep[k].worst_obs = AIM_SYM_OBS_RHO;
            if (k == 0) { rep[k].kept = 1; rep[k].ratio = 0.0; snprintf(rep[k].name, sizeof(rep[k].name), "E"); continue; }
            rep[k].kept = sym_find_op(&cert, st->found.ops[k].R) >= 0;
            keep[k] = (uint8_t)rep[k].kept;
            snprintf(rep[k].name, sizeof(rep[k].name), "%s",
                     st->found.ops[k].is_mirror ? "sigma" : (st->found.ops[k].det > 0.0 ? "C" : "S"));
        }
        aim_sym_group_free(&cert);
    } else {
        aim_sym_state_free(st); free(rep); return rc;
    }
    /* a parity-violating term in the declared Hamiltonian leaves the proper rotations alone */
    {
        char lab[sizeof(density->hamiltonian)];
        size_t n = 0;
        for (; n + 1 < sizeof(lab) && density->hamiltonian[n]; ++n) {
            const char c = density->hamiltonian[n];
            lab[n] = (char)((c >= 'a' && c <= 'z') ? c - 'a' + 'A' : c);
        }
        lab[n] = '\0';
        if (strstr(lab, "PV") || strstr(lab, "PARITY")) {
            st->hamiltonian_pv = 1;
            for (int32_t k = 1; k < st->found.n_ops; ++k) {
                if (st->found.ops[k].det < 0.0) { keep[k] = 0; rep[k].kept = 0; }
            }
        }
    }
    st->n_antiunitary = sym_count_antiunitary(density->atomic_Z, density->nuclear_zeta, density->em_efield,
                                              density->em_bfield, density->n_atoms, density->atom_xyz, &st->tols);
    if (st->n_antiunitary > 0) sym_note(st, "time-reversal operations (B reverses) are not used");
    if (st->certificate_kind == AIM_SYM_CERT_ORBITAL) {
        sym_note(st, "double group: the SU(2) lifts of the operations multiply as the operations do up to the sign of the group "
                     "(verified); time reversal is not used");
    } else {
        sym_note(st, "no SU(2) rotation of the spinors, double group or time reversal: the group is that of rho, j and the pair density");
    }
    sym_note(st, "parity-violating property tags are not read; only the Hamiltonian label is");
    if (st->certificate_kind != AIM_SYM_CERT_ORBITAL) {
        sym_note(st, "per-operation residuals are not measured for a four-component state (pass/fail certificate)");
    }
    (void)aim_sym_keep_closure(&st->found, keep, NULL);
    rc = aim_sym_group_subset(&st->found, keep, &st->used);
    if (rc != AIM_OK) { aim_sym_state_free(st); free(rep); return rc; }
    st->ops = rep;
    sym_state_finish(st, st->ops, keep);
    *out = st;
    return AIM_OK;
}

/* ---------------------------------------------------------------------------------------------------------------
 * what the stages ask for
 * ------------------------------------------------------------------------------------------------------------ */

static int32_t sym_group_for_mode(const aim_ctx *ctx, const aim_sym_state *st, int32_t n_atoms, const double *xyz,
                                  double declared_conv, aim_sym_group *out)
{
    aim_sym_tols t;
    if (st) t = st->tols; else (void)aim_sym_tolerances(ctx, declared_conv, &t);
    return aim_sym_group_trivial(n_atoms, xyz, t.geom_tol, t.state_tol, t.site_tol, out);
}

/* The group of a four-component state is certified on all its centres, ghost centres included. The flow's source lists
 * the real centres only; an operation matches centres of equal charge, so it carries real centres onto real centres, and
 * the group acts on them with its permutation read through the map of real centres. */
static int32_t sym_group_restrict_real(const aim_sym_group *full, const aim_wfx_4c_density *d, aim_sym_group *out)
{
    const int32_t nr = d->real_n_atoms;
    if (!d->real_atom_map || nr <= 0 || full->n_atoms != d->n_atoms || full->n_ops > AIM_SYM_MAX_OPS) return AIM_ERR_ARG;
    int32_t *inv = (int32_t *)malloc((size_t)full->n_atoms * sizeof(int32_t));
    if (!inv) return AIM_ERR_NOMEM;
    for (int32_t a = 0; a < full->n_atoms; ++a) inv[a] = -1;
    for (int32_t k = 0; k < nr; ++k) {
        if (d->real_atom_map[k] < 0 || d->real_atom_map[k] >= full->n_atoms) { free(inv); return AIM_ERR_ARG; }
        inv[d->real_atom_map[k]] = k;
    }
    uint8_t keep[AIM_SYM_MAX_OPS];
    memset(keep, 0, sizeof(keep));
    for (int32_t g = 0; g < full->n_ops; ++g) {
        int ok = full->ops[g].atom_perm != NULL;
        for (int32_t k = 0; ok && k < nr; ++k) {
            const int32_t img = full->ops[g].atom_perm[d->real_atom_map[k]];
            if (img < 0 || img >= full->n_atoms || inv[img] < 0) ok = 0;
        }
        keep[g] = (uint8_t)ok;
    }
    keep[0] = 1;
    (void)aim_sym_keep_closure(full, keep, NULL);
    aim_sym_group sub;
    int32_t rc = aim_sym_group_subset(full, keep, &sub);
    if (rc != AIM_OK) { free(inv); return rc; }
    int32_t *buf = (int32_t *)malloc((size_t)sub.n_ops * (size_t)nr * sizeof(int32_t));
    if (!buf) { aim_sym_group_free(&sub); free(inv); return AIM_ERR_NOMEM; }
    for (int32_t g = 0; g < sub.n_ops; ++g) {
        for (int32_t k = 0; k < nr; ++k) buf[(size_t)g * (size_t)nr + (size_t)k] = inv[sub.ops[g].atom_perm[d->real_atom_map[k]]];
    }
    free(sub.atom_perm_buf);
    sub.atom_perm_buf = buf;
    for (int32_t g = 0; g < sub.n_ops; ++g) sub.ops[g].atom_perm = buf + (size_t)g * (size_t)nr;
    sub.n_atoms = nr;
    free(inv);
    *out = sub;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_get_wfn(const aim_ctx *ctx, const aim_wfn *wfn, aim_sym_group *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (!wfn) return AIM_ERR_ARG;
    const int32_t mode = aim_sym_mode(ctx);
    if (mode != AIM_SYM_MODE_AUTO) return sym_group_for_mode(ctx, NULL, wfn->n_atoms, wfn->atom_xyz, wfn->scf_conv, out);
    const aim_sym_state *st = aim_sym_state_installed(ctx);
    if (st && st->kind == AIM_SYM_KIND_WFN && st->object == (const void *)wfn &&
        sym_state_matches(ctx, st, AIM_SYM_KIND_WFN, wfn, sym_fingerprint_wfn(wfn), wfn->scf_conv)) {
        return aim_sym_group_copy(&st->used, out);
    }
    aim_sym_state *fresh = NULL;
    int32_t rc = aim_sym_state_build_wfn(ctx, wfn, &fresh);
    if (rc != AIM_OK) return rc;
    rc = aim_sym_group_copy(&fresh->used, out);
    aim_sym_state_free(fresh);
    return rc;
}

/* a source whose calls are counted: the certificate of a source (aim_sym_detect_source) calls the density at its probe
 * points, and a search that asks for the group counts those calls among its own */
typedef struct sym_counted_source {
    const aim_density_source *src;
    int64_t                  *n_calls;
} sym_counted_source;

static int32_t sym_counted_eval(void *user, const double xyz[3], int32_t order, double *scratch, double *rho,
                                double grad[3], double hess[9])
{
    sym_counted_source *c = (sym_counted_source *)user;
    ++*c->n_calls;
    return c->src->eval(c->src->user, xyz, order, scratch, rho, grad, hess);
}

static int32_t sym_get_source_impl(const aim_ctx *ctx, const aim_density_source *src, aim_sym_group *out, int64_t *n_calls,
                                   int certify)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (!src || !src->eval) return AIM_ERR_ARG;
    const int32_t mode = aim_sym_mode(ctx);
    if (mode != AIM_SYM_MODE_AUTO) {
        return sym_group_for_mode(ctx, NULL, src->n_centers, src->center_xyz, 0.0, out);
    }
    const aim_sym_state *st = aim_sym_state_installed(ctx);
    if (st && src->user == st->object) {
        if (st->kind == AIM_SYM_KIND_WFN) {
            const aim_wfn *w = (const aim_wfn *)src->user;
            if (src->center_xyz == w->atom_xyz && src->n_centers == w->n_atoms &&
                sym_state_matches(ctx, st, AIM_SYM_KIND_WFN, w, sym_fingerprint_wfn(w), w->scf_conv)) {
                return aim_sym_group_copy(&st->used, out);
            }
        } else if (st->kind == AIM_SYM_KIND_4C) {
            const aim_wfx_4c_density *d = (const aim_wfx_4c_density *)src->user;
            if (src->center_xyz == d->real_atom_xyz && src->n_centers == d->real_n_atoms &&
                sym_state_matches(ctx, st, AIM_SYM_KIND_4C, d, sym_fingerprint_4c(d), d->scf_conv)) {
                /* the groups of a four-component state are built on its n_atoms centres, the source's on the real ones */
                if (d->n_atoms == d->real_n_atoms) return aim_sym_group_copy(&st->used, out);
                if (sym_group_restrict_real(&st->used, d, out) == AIM_OK) return AIM_OK;
                memset(out, 0, sizeof(*out));
            }
        }
    }
    if (!certify) return sym_group_for_mode(ctx, NULL, src->n_centers, src->center_xyz, 0.0, out);
    if (n_calls) {
        sym_counted_source cs = {src, n_calls};
        aim_density_source counted = *src;
        counted.eval = sym_counted_eval;
        counted.user = &cs;
        return aim_sym_detect_source(ctx, &counted, out);
    }
    return aim_sym_detect_source(ctx, src, out);
}

AIM_INTERNAL int32_t aim_sym_get_source_n(const aim_ctx *ctx, const aim_density_source *src, aim_sym_group *out,
                                          int64_t *n_calls)
{
    return sym_get_source_impl(ctx, src, out, n_calls, 1);
}

AIM_INTERNAL int32_t aim_sym_get_source(const aim_ctx *ctx, const aim_density_source *src, aim_sym_group *out)
{
    return sym_get_source_impl(ctx, src, out, NULL, 1);
}

/* the group of the run's state when the state describes this source, the trivial group otherwise: the density is never
 * called (a certificate probes it at points that a caller that limits where it can be asked for does not allow) */
AIM_INTERNAL int32_t aim_sym_get_source_installed(const aim_ctx *ctx, const aim_density_source *src, aim_sym_group *out)
{
    return sym_get_source_impl(ctx, src, out, NULL, 0);
}

AIM_INTERNAL int32_t aim_sym_get_4c(const aim_ctx *ctx, const aim_wfx_4c_density *density, aim_sym_group *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (!density) return AIM_ERR_ARG;
    const int32_t mode = aim_sym_mode(ctx);
    if (mode != AIM_SYM_MODE_AUTO) {
        return sym_group_for_mode(ctx, NULL, density->n_atoms, density->atom_xyz, density->scf_conv, out);
    }
    const aim_sym_state *st = aim_sym_state_installed(ctx);
    if (st && st->kind == AIM_SYM_KIND_4C && st->object == (const void *)density &&
        sym_state_matches(ctx, st, AIM_SYM_KIND_4C, density, sym_fingerprint_4c(density), density->scf_conv)) {
        return aim_sym_group_copy(&st->used, out);
    }
    return aim_sym_detect_4c(ctx, density, out);
}
